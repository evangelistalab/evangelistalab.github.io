// The electrostatic potential of a molecule, from its nuclei and the density as fitted by
// the fitting functions, and the charges of the atoms that give it best. The fit makes
// errors around 2e-4 Eh/e outside of the molecule, and takes no time.

import { COVALENT } from './elements.js';
import { fittedDensities } from './gradient.js';
import { lebedev } from './grid.js';
import { solve } from './linalg.js';
import { kernels, put64, read, scoped, zeros64 } from './native.js';
import { BOHR } from './units.js';

// Distances of an atom to point k of x, y, z, ...
const distance = (a, points, k) => Math.hypot(points[3 * k] - a.x, points[3 * k + 1] - a.y, points[3 * k + 2] - a.z);

// Potential in Eh/e at some points x, y, z, ... in bohr. The first call for a calculation
// fits its density.
export async function potentialAt(calc, points) {
    calc.fitted ??= (await fittedDensities({ ...calc, exact: false }, calc.Os, calc.D)).c;
    const count = points.length / 3;
    const electrons = scoped(() => {
        const V = zeros64(count);
        kernels.fittedPotential(put64(calc.fitted), count, put64(points), V);
        return read(V, count);
    });
    return electrons.map((v, k) => calc.atoms.reduce((sum, a) => sum + a.charge / distance(a, points, k), -v));
}

// The potential on a grid of size³ points that fills a box, x fastest, for colors
export async function potentialGrid(calc, { center, half }, size = 33) {
    const points = new Float64Array(3 * size ** 3);
    for (let k = 0, at = 0; k < size; k++) for (let j = 0; j < size; j++) for (let i = 0; i < size; i++) {
        for (const [q, m] of [i, j, k].entries()) points[at++] = center[q] + half[q] * (2 * m / (size - 1) - 1);
    }
    return { size, values: Float32Array.from(await potentialAt(calc, points)) };
}

// Van der Waals radii in bohr: they are close to the covalent ones and 0.8 Å more
const radiusOf = ({ Z }) => (COVALENT[Z - 1] + 0.8) / BOHR;

// Points around a molecule on spheres around the atoms, at some multiples of their van der
// Waals radii, but not inside the spheres of others: x, y, z, ... and the area of each
function pointsAround(atoms, scales = [1.4, 1.6, 1.8, 2]) {
    const points = [];
    const areas = [];
    for (const scale of scales) for (const atom of atoms) {
        const r = scale * radiusOf(atom);
        const sphere = lebedev(434);
        for (let k = 0; k < sphere.length; k += 4) {
            const p = [atom.x + r * sphere[k], atom.y + r * sphere[k + 1], atom.z + r * sphere[k + 2]];
            if (atoms.some(b => b !== atom && distance(b, p, 0) < scale * radiusOf(b))) continue;
            points.push(...p);
            areas.push(sphere[k + 3] * r * r);
        }
    }
    return { points: Float64Array.from(points), areas };
}

// Charges of the atoms with the least squares error of the potential around the molecule,
// as proposed by Singh and Kollman. They add up to that of the molecule.
export async function potentialCharges(calc, charge) {
    const { atoms } = calc;
    const natom = atoms.length;
    const { points, areas } = pointsAround(atoms);
    const V = await potentialAt(calc, points);
    // Normal equations: a row for each atom, and one for the sum with its multiplier
    const A = Array.from({ length: natom + 1 }, (_, i) => new Float64Array(natom + 2).fill(i < natom ? 0 : 1));
    A[natom][natom] = 0;
    A[natom][natom + 1] = charge;
    areas.forEach((area, k) => {
        const inverse = atoms.map(a => 1 / distance(a, points, k));
        for (let i = 0; i < natom; i++) {
            const x = area * inverse[i];
            for (let j = 0; j < natom; j++) A[i][j] += x * inverse[j];
            A[i][natom + 1] += x * V[k];
        }
    });
    for (let i = 0; i < natom; i++) A[i][natom] = 1;
    return solve(A)?.slice(0, natom) ?? null;
}
