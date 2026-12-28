// The orbitals of a calculation as numbers, for programs that go on with them.
//
// The functions of a shell have the order m = −l, …, l here, as in Libint, Forte2 and VibeMol:
//
//   s_l, …, s_1, c_0, c_1, …, c_l,   for p: y, z, x,   for d: xy, yz, z², xz, x² − y²,
//
// where c_m and s_m have cos mφ and sin mφ, without the Condon–Shortley phase, so that they are positive for
// small φ > 0 and θ. The kernels have them as c_0, c_1, s_1, …, with the same signs. Each function is
// normalized. All is in atomic units.

import { contractionOf } from './basis.js';
import { Failure } from './errors.js';
import { evaluateBlock } from './grid.js';
import { put64, read, scoped } from './native.js';
import { position } from './vectors.js';

// Where the functions of the basis set are in the kernels, by their number here
const orderOf = ({ groups }) => Int32Array.from(groups.flatMap(({ l, start, size }) => Array.from({ length: size }, (_, k) => {
    const first = start + k - k % (2 * l + 1);
    const m = k % (2 * l + 1) - l;
    return first + (m > 0 ? 2 * m - 1 : -2 * m);
})));

// The columns of C (n × count) as rows, in the order from here
export function rowsOfOrbitals(C, basis) {
    const order = orderOf(basis);
    const count = C.length / basis.n;
    const rows = new Float64Array(C.length);
    for (let k = 0; k < count; k++) order.forEach((i, q) => { rows[k * basis.n + q] = C[i * count + k]; });
    return rows;
}

// calc: from the result of runSCF, with its energy. orbitals: for each spin { C, eps, no }, with coefficients in columns.
// Returns
//   atoms: { symbol, number, charge, core, position }, the charge of the nucleus less the core electrons that a potential
//     replaces, and the position [x, y, z];
//   shells: { atom, l, exponents, coefficients }, of normalized primitives, one for each contracted function;
//   basisFunctions, how many functions these have, 2l + 1 each, in this order;
//   restricted: do both spins have the same orbitals? If so, there is one entry in
//   orbitals: { spin: 'both', 'alpha' or 'beta', count, energies, occupations, coefficients }, with count × basisFunctions
//     coefficients, one orbital after the other;
//   nuclearRepulsion, of the charges above; and with overlap, that matrix, basisFunctions².
export function wavefunction({ atoms, basis, set, S }, energy, orbitals, { overlap = false } = {}) {
    const restricted = orbitals.length === 1;
    const { n } = basis;
    const order = orderOf(basis);
    return {
        atoms: atoms.map(a => ({ symbol: a.symbol, number: a.Z, charge: a.charge, core: a.Z - a.charge, position: position(a) })),
        shells: basis.groups.flatMap(({ atom, l }) => set[atoms[atom].symbol].shells.filter(shell => shell[0] === l)
            .map(shell => ({ atom, l, exponents: [...shell[1]], coefficients: contractionOf(shell) }))),
        basisFunctions: n, restricted,
        orbitals: orbitals.map(({ C, eps, no }, s) => {
            const count = C.length / n;
            return {
                spin: restricted ? 'both' : ['alpha', 'beta'][s], count, energies: Float64Array.from(eps),
                occupations: Float64Array.from({ length: count }, (_, k) => (k < no ? (restricted ? 2 : 1) : 0)), coefficients: rowsOfOrbitals(C, basis),
            };
        }),
        nuclearRepulsion: energy.nuclear,
        ...(overlap && { overlap: Float64Array.from({ length: n * n }, (_, k) => S[order[Math.floor(k / n)] * n + order[k % n]]) }),
    };
}

// Values of orbitals, each the coefficients of all functions as the kernels have them, at points [x, y, z] in bohr. Unlike
// in fields.js, no function is left out because it is small.
export function valuesAt({ basis }, orbitals, points) {
    if (!points.length) return orbitals.map(() => new Float64Array(0));
    if (points.some(p => p?.length !== 3 || !Array.from(p).every(Number.isFinite))) throw new Failure('invalid-input', 'Points must be [x, y, z], in bohr.');
    const count = points.length;
    const phi = scoped(() => {
        const [x, y, z] = [0, 1, 2].map(q => put64(points.map(p => p[q])));
        const all = { n: count, x, y, z, list: Int32Array.from(basis.groups.keys()), index: Int32Array.from({ length: basis.n }, (_, i) => i) };
        return read(evaluateBlock(all, 0), basis.n * count);
    });
    return orbitals.map(c => {
        const values = new Float64Array(count);
        c.forEach((v, i) => { for (let p = 0; p < count; p++) values[p] += v * phi[i * count + p]; });
        return values;
    });
}
