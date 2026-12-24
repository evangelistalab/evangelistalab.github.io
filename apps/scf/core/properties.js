// Properties of the density, atoms and bonds of a converged calculation. calc: from
// the result of runSCF.

import { ISOTOPES } from './isotopes.js';
import { density, dot, eigh, matmul, total } from './linalg.js';
import { potentialCharges } from './potential.js';
import { massOf } from './structure.js';
import { ALPHA, BOHR, DEBYE, G_ELECTRON, MHZ } from './units.js';
import { between, norm, plus, position, times } from './vectors.js';

const PROTON = 1836.15267343;           // mass
const BARN = 234.96478;                 // MHz for a quadrupole moment of 1 barn in a field gradient of 1 atomic unit
const MOMENTS = [[0, 0], [0, 1], [0, 2], [1, 1], [1, 2], [2, 2]];       // as the kernels order them

// charges: those of the atoms by several partitions; spin: unpaired electrons on each atom,
// or null; bonds: [i, j, Mayer order, Wiberg order]; and what the functions below say
export async function properties(calc) {
    const { atoms, basis: { n }, S, Os, D, pool, free } = calc;
    const closed = Os.length === 1;
    const charge = atoms.reduce((sum, a) => sum + a.charge, 0) - Math.round(dot(D, S));
    const spinDensity = closed ? [] : [density(Os[0].O, n, Os[0].no).map((x, i) => x - (D[i] - x))];
    const points = atoms.flatMap(position);
    const parts = await pool.run('momentsAndFields', () => ({ Ds: [D, ...spinDensity], points }));
    const [electrons, spins] = [0, 1].map(k => parts[0][k] && { fields: total(parts.map(p => p[k].fields)), moments: total(parts.map(p => p[k].moments)) });
    const shares = await pool.run('hirshfeld', () => ({ Os, free }));
    const [up, down = up] = Os.map((_, s) => total(shares.map(p => p[s])));
    const { mulliken, lowdin, spin, bonds } = populations(calc);
    const hirshfeld = atoms.map((a, i) => a.charge - up[i] - down[i]);
    return {
        charges: { mulliken, lowdin, hirshfeld, potential: await potentialCharges(calc, charge) },
        spin: spin && { mulliken: spin, hirshfeld: Array.from(up, (x, i) => x - down[i]) },
        bonds, s2: spinSquared(calc), ...multipoles(calc, electrons.moments), nuclei: atNuclei(calc, electrons.fields, spins?.fields),
    };
}

// Dipole moment [x, y, z] in D; traceless quadrupole moment in D Å, 3 × 3, and extent ⟨r²⟩
// of the electrons in bohr², both from the center of mass. second: that of the electrons
function multipoles({ atoms, dipole, S, D }, second) {
    const masses = atoms.map(a => massOf(a.symbol));
    const center = times(plus(...atoms.map((a, i) => times(position(a), masses[i]))), 1 / masses.reduce((a, b) => a + b));
    const count = dot(D, S);
    const first = dipole.map(r => dot(D, r));
    const moments = new Array(9).fill(0);
    let extent = 0;
    MOMENTS.forEach(([k, l], e) => {
        const cloud = second[e] - center[k] * first[l] - center[l] * first[k] + count * center[k] * center[l];
        if (k === l) extent += cloud;
        moments[3 * k + l] = moments[3 * l + k] = atoms.reduce((sum, a) => sum + a.charge * (position(a)[k] - center[k]) * (position(a)[l] - center[l]), -cloud);
    });
    return {
        dipole: first.map((f, k) => (atoms.reduce((sum, a) => sum + a.charge * position(a)[k], 0) - f) * DEBYE),
        quadrupole: traceless(moments).map(x => 1.5 * x * DEBYE * BOHR), extent,
    };
}

function traceless(M) {
    const mean = (M[0] + M[4] + M[8]) / 3;
    return M.map((x, i) => (i % 4 ? x : x - mean));
}

// What the density does at each nucleus; null at those with a core potential, where the
// density is not the real one:
//   density in bohr⁻³, and potential of all other charges in Eh/e;
//   quadrupole { mass, coupling, asymmetry }: e²qQ/h in MHz of an isotope, from the
//     gradient of the electric field;
//   hyperfine { mass, isotropic, dipolar }: coupling to unpaired electrons in MHz, with the
//     principal values of its traceless part; needs the potentials of the spin density.
// Both are null if there is no such isotope.
function atNuclei({ atoms, Os }, fields, spins) {
    // From kernels.potentialAt: the potential of a density, its second derivatives without
    // the part at the point itself, and the density there
    const read = (values, i) => {
        const v = values.subarray(7 * i, 7 * i + 7);
        const second = new Array(9);
        MOMENTS.forEach(([k, l], e) => { second[3 * k + l] = second[3 * l + k] = v[1 + e]; });
        return { potential: v[0], second: traceless(second), density: -(v[1] + v[4] + v[6]) / (4 * Math.PI) };
    };
    return atoms.map((a, i) => {
        if (a.charge !== a.Z) return null;
        const electrons = read(fields, i);
        const others = atoms.filter(b => b !== a).map(b => ({ Z: b.charge, d: between(a, b), r: norm(between(a, b)) }));
        const gradient = electrons.second.map((x, m) => others.reduce((sum, { Z, d, r }) => {
            const [k, l] = [Math.floor(m / 3), m % 3];
            return sum + Z * (3 * d[k] * d[l] - (k === l ? r * r : 0)) / r ** 5;
        }, -x));
        const [magnetic, g, , , charged, Q] = ISOTOPES[a.symbol] ?? [];
        const [x, y, z] = principal(gradient);
        const quadrupole = Q ? { mass: charged, coupling: BARN * Q * z, asymmetry: Math.abs(z) > 1e-3 ? (x - y) / z : null } : null;
        let hyperfine = null;
        if (spins && g) {
            const own = read(spins, i);
            const scale = ALPHA ** 2 * G_ELECTRON * g / (4 * PROTON) * MHZ / (Os[0].no - Os[1].no);
            hyperfine = { mass: magnetic, isotropic: scale * 8 * Math.PI / 3 * own.density, dipolar: principal(own.second).map(v => scale * v) };
        }
        return { density: electrons.density, potential: others.reduce((sum, { Z, r }) => sum + Z / r, -electrons.potential), quadrupole, hyperfine };
    });
}

// Principal values of a symmetric 3 × 3 matrix, from the smallest to the largest size
export const principal = M => Array.from(eigh(Float64Array.from(M), 3).values).sort((a, b) => Math.abs(a) - Math.abs(b));

// ⟨S²⟩ of a spin-unrestricted determinant, or null
function spinSquared({ basis: { n }, S, Os }) {
    if (Os.length === 1) return null;
    const [a, b] = Os;
    const sz = (a.no - b.no) / 2;
    const overlap = matmul(a.O, matmul(S, b.O, n, n, b.no), a.no, n, b.no, { ta: true });
    return sz * (sz + 1) + b.no - dot(overlap, overlap);
}

// Charges of the atoms by Mulliken's partition and by Löwdin's, which uses S^½ D S^½;
// for open shells the unpaired spin on each atom (Mulliken); and bonds [i, j, Mayer order,
// Wiberg order] where the first is above 0.1. The second uses Löwdin's orbitals.
function populations({ atoms, basis, S, Os }) {
    const { n, atomOf } = basis;
    const natom = atoms.length;
    const { values, vectors } = eigh(S, n);
    const root = density(vectors.map((v, k) => v * Math.max(values[k % n], 0) ** 0.25), n, n);
    const mulliken = atoms.map(a => a.charge);
    const lowdin = atoms.map(a => a.charge);
    const spin = Os.length === 1 ? null : atoms.map(() => 0);
    const [mayer, wiberg] = [new Float64Array(natom * natom), new Float64Array(natom * natom)];
    const both = Os.length === 1 ? 2 : 1;
    Os.forEach(({ O, no }, s) => {
        const half = matmul(root, O, n, n, no);
        const P = density(half, n, no);
        const DS = matmul(O, matmul(S, O, n, n, no), n, no, n, { tb: true });
        for (let i = 0; i < n; i++) {
            const A = atomOf[i];
            mulliken[A] -= both * DS[i * n + i];
            lowdin[A] -= both * P[i * n + i];
            if (spin) spin[A] += (1 - 2 * s) * DS[i * n + i];
            for (let j = 0; j < n; j++) {
                mayer[A * natom + atomOf[j]] += 2 * both * DS[i * n + j] * DS[j * n + i];
                wiberg[A * natom + atomOf[j]] += 2 * both * P[i * n + j] ** 2;
            }
        }
    });
    const bonds = [];
    for (let j = 0; j < natom; j++) for (let i = j + 1; i < natom; i++) {
        const k = i * natom + j;
        if (mayer[k] > 0.1) bonds.push([j, i, mayer[k], wiberg[k]]);
    }
    return { mulliken, lowdin, spin, bonds };
}
