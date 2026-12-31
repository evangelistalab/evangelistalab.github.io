// Indirect couplings J between the spins of two nuclei, which split the lines of an NMR
// spectrum. The moment m of one nucleus changes the electrons, and the other one feels that. For closed
// shells, the energy has four parts that are linear in both moments (Ramsey, Phys. Rev. 91, 303),
// here with those of the electrons in matrices T, D and M, of functions of e = (r − R) / |r − R|³:
//
//   the Fermi contact (FC) with the spins of the electrons at the nucleus, T = (8π/3) δ(r − R),
//   the spin–dipole part (SD) with those around it, D_kl = ∂_k ∂_l (1 / |r − R|), without a trace,
//   the paramagnetic spin–orbit part (PSO) with currents that the moment makes, M = e × ∇, and
//   the diamagnetic one (DSO), an expectation value of the density.
//
// The first two turn some spins, which is a change of the orbitals as in a triplet, (A + B) u = T + D;
// and M is imaginary, as for an outer magnetic field in magnetic.js, with (A − B) u = M.

import { Failure } from './errors.js';
import { ISOTOPES } from './isotopes.js';
import { fromTriangles, part, stack, total } from './linalg.js';
import { OrbitalSpace } from './orbital-space.js';
import { ALPHA, HZ, PROTON } from './units.js';
import { position } from './vectors.js';

const SIX = [[0, 0], [0, 1], [0, 2], [1, 1], [1, 2], [2, 2]];           // as the kernels order them

// Can the moment of this atom couple? Not without a magnetic isotope, or with a core potential
export const canCouple = ({ symbol, charge, Z }) => Boolean(ISOTOPES[symbol]) && (charge === undefined || charge === Z);

// calc: from a well converged result of runSCF, for a closed shell. Returns, for each pair i < j of atoms
// that can couple, { atoms: [i, j], parts: { fc, sd, pso, dso } }, with isotropic parts of ∂²E/∂m_i∂m_j / α⁴
// in atomic units
export async function reducedCouplings(calc, report = () => {}) {
    const { atoms, basis: { n }, pool, Os } = calc;
    const mine = atoms.flatMap((a, i) => (canCouple(a) ? [i] : []));
    if (mine.length < 2) return [];
    const points = mine.map(i => position(atoms[i]));
    report('stage', 'Spin–spin couplings');
    const space = new OrbitalSpace({ ...calc });
    const { size } = space;
    if (!size) throw new Failure('not-possible', 'This basis set has no empty orbitals for the couplings.');
    await space.prepare({ matrices: 2 });

    // For each nucleus, vectors of T + D for the six pairs of axes, and of M
    const [spins, currents] = [[], []];
    for (const point of points) {
        const found = total(await pool.run('nuclearMoments', () => ({ point })));
        const [M, W] = [[0, 3, -1], [3, 9, 1]].map(([from, to, sign]) => fromTriangles([found.slice(from * n * n, to * n * n)], n, sign));
        const V = space.toVirtual(space.timesOccupied(W));
        // The distribution ∂_k ∂_l (1/r) has −4π/3 δ on the diagonal, and should have 8π/3 δ
        const trace = part(V, 0, size).map((x, k) => x + V[3 * size + k] + V[5 * size + k]);
        for (const e of [0, 3, 5]) for (let k = 0; k < size; k++) V[e * size + k] -= trace[k];
        spins.push(V);
        currents.push(space.toVirtual(space.timesOccupied(M)));
    }
    const [U, P] = [
        await space.solve(stack(spins), { triplet: true, progress: f => report('progress', 0.7 * f) }),
        await space.solve(stack(currents), { field: true, progress: f => report('progress', 0.7 + 0.3 * f) }),
    ];
    const products = total(await pool.run('fieldProducts', () => ({ Os, points: points.flat() })));

    const out = [];
    for (let L = 0; L < mine.length; L++) for (let K = L + 1; K < mine.length; K++) {
        const [u, p] = [part(U, L, 6 * size), part(P, L, 3 * size)];
        let [all, fc, pso] = [0, 0, 0];
        for (let k = 0; k < size; k++) {
            SIX.forEach(([a, b], e) => { all += (a === b ? 1 : 2) * spins[K][e * size + k] * u[e * size + k]; });
            fc += (spins[K][k] + spins[K][3 * size + k] + spins[K][5 * size + k]) * (u[k] + u[3 * size + k] + u[5 * size + k]) / 3;
            for (let q = 0; q < 3; q++) pso += currents[K][q * size + k] * p[q * size + k];
        }
        out.push({ atoms: [mine[L], mine[K]], parts: { fc: -fc / 3, sd: -(all - fc) / 3, pso: -4 * pso / 3, dso: 2 / 3 * products[K * mine.length + L] } });
    }
    return out;
}

// The same in Hz for the isotopes in ISOTOPES: { atoms, J, parts }. stability: that of the result
export async function couplings(calc, stability, report) {
    if (calc.Os.length > 1) throw new Failure('not-possible', 'Couplings between nuclei are only available for closed shells.');
    if (stability?.triplet?.downhill) {
        throw new Failure('not-possible', 'The spins of the electrons turn too easily here for couplings: other orbitals for ↑ and ↓ electrons have a lower energy. Try a method with less or no exact exchange.');
    }
    return (await reducedCouplings(calc, report)).map(({ atoms, parts }) => {
        // The moment of a nucleus is g I in units of e ħ / 2 m_p
        const scale = atoms.reduce((product, i) => product * ISOTOPES[calc.atoms[i].symbol][1] / (2 * PROTON), ALPHA ** 4 * HZ);
        const inHertz = Object.fromEntries(Object.entries(parts).map(([name, x]) => [name, scale * x]));
        return { atoms, J: Object.values(inHertz).reduce((a, b) => a + b), parts: inHertz };
    });
}
