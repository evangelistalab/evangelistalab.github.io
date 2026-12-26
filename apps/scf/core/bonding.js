// Atoms in molecules and bonds between them, from the occupied orbitals alone. Intrinsic atomic
// orbitals (IAOs) are those of the free atoms, polarized so that they hold the occupied orbitals
// of the molecule exactly. The electrons in them give charges that hardly depend on the basis
// set. Intrinsic bond orbitals (IBOs) are the combinations of the occupied orbitals on the fewest
// atoms, which maximize Σ_i Σ_A n_A(i)⁴ for the electrons n_A(i) of orbital i on atom A: bonds, lone
// pairs and cores, as in a Lewis structure. G. Knizia, J. Chem. Theory Comput. 9, 4834.
//
// The free atoms are those of the first guess (guess.js), in the basis set of the molecule, so
// there is no need for another, minimal one.

import { atomsGuess } from './guess.js';
import { axpy, dot, eigh, matmul } from './linalg.js';
import { inner, minus, norm, position, unit } from './vectors.js';

const CONVERGED = 1e-10;                // largest angle of a rotation in the last round
const MAX_ROUNDS = 200;
const WHOLE = 0.98;                     // the same if mixing it with others there makes no difference
const PRESENT = 0.1;                    // smallest share of an atom in an orbital to be part of it
const ALONE = 0.8;                      // smallest share of an orbital that belongs to one atom

// X (X^T S X)^−½, for the columns of X (n × m)
function orthogonalize(X, S, n, m) {
    const { values, vectors } = eigh(matmul(X, matmul(S, X, n, n, m), m, n, m, { ta: true }), m);
    if (values[0] < 1e-8) return null;
    const half = vectors.map((v, k) => v * values[k % m] ** -0.25);
    return matmul(X, matmul(half, half, m, m, m, { tb: true }), n, m, m);
}

// The IAOs (n × m) for occupied orbitals O (n × no), from free atoms A (n × m); null if these do
// not have enough functions, as for some anions
function intrinsicOrbitals(O, no, A, m, S, n) {
    if (m < no) return null;
    const SA = matmul(S, A, n, n, m);
    // The occupied orbitals as far as free atoms can describe them, Q
    const { values, vectors } = eigh(matmul(A, SA, m, n, m, { ta: true }), m);
    if (values[0] < 1e-8) return null;
    const inverse = matmul(vectors.map((v, k) => v / values[k % m]), vectors, m, m, m, { tb: true });
    const Q = orthogonalize(matmul(A, matmul(inverse, matmul(SA, O, m, n, no, { ta: true }), m, m, no), n, m, no), S, n, no);
    if (!Q) return null;
    // [P P' + (1 − P)(1 − P')] A = [1 + 2 P P' − P − P'] A, for the projectors P on O and P' on Q
    const onto = (C, SX) => matmul(C, matmul(C, SX, no, n, m, { ta: true }), n, no, m);
    const [inO, inQ] = [O, Q].map(C => onto(C, SA));
    const X = A.slice();
    axpy(2, onto(O, matmul(S, inQ, n, n, m)), X);
    for (const M of [inO, inQ]) axpy(-1, M, X);
    return orthogonalize(X, S, n, m);
}

// Rotate the orbitals c (m × no) in pairs until they are localized on groups of functions, the
// ranges [from, to] of each atom, in place, and U (rows × no) with them
function localize(c, no, ranges, U) {
    const turn = (M, i, j, cos, sin) => {
        for (let k = 0; k < M.length; k += no) {
            const [a, b] = [M[k + i], M[k + j]];
            M[k + i] = cos * a + sin * b;
            M[k + j] = cos * b - sin * a;
        }
    };
    for (let round = 0; round < MAX_ROUNDS; round++) {
        let most = 0;
        for (let i = 0; i < no; i++) for (let j = 0; j < i; j++) {
            let [A, B] = [0, 0];
            for (const [from, to] of ranges) {
                let [ii, jj, ij] = [0, 0, 0];
                for (let k = from * no; k < to * no; k += no) {
                    ii += c[k + i] ** 2;
                    jj += c[k + j] ** 2;
                    ij += c[k + i] * c[k + j];
                }
                A += 6 * (ii * ii + jj * jj) * ij * ij + ii ** 3 * jj + ii * jj ** 3 - ii ** 4 - jj ** 4;
                B += 4 * ij * (ii ** 3 - jj ** 3);
            }
            if (Math.hypot(A, B) < 1e-14) continue;         // the angle does not matter
            const angle = Math.atan2(B, -A) / 4;
            if (Math.abs(angle) < CONVERGED) continue;
            most = Math.max(most, Math.abs(angle));
            for (const M of [c, U]) turn(M, i, j, Math.cos(angle), Math.sin(angle));
        }
        if (!most) return;
    }
}

// Any mixture of orbitals that are on the same atom alone is as localized as they are: take those
// that make the Fock matrix F (no × no, of the orbitals) diagonal. Changes them all in place.
function settle(c, no, ranges, U, F) {
    for (const [from, to] of ranges) {
        const mine = Array.from({ length: no }, (_, i) => i).filter(i => {
            let share = 0;
            for (let k = from; k < to; k++) share += c[k * no + i] ** 2;
            return share > WHOLE;
        });
        const size = mine.length;
        if (size < 2) continue;
        const { vectors } = eigh(Float64Array.from(mine.flatMap(i => mine.map(j => F[i * no + j]))), size);
        for (const M of [c, U]) for (let k = 0; k < M.length; k += no) {
            const old = mine.map(i => M[k + i]);
            mine.forEach((i, b) => { M[k + i] = old.reduce((sum, x, a) => sum + x * vectors[a * size + b], 0); });
        }
    }
}

// What an orbital with coefficients c of the functions of a free atom is like there: the parts of
// its electrons in functions of each l and in the core, and the direction of the p functions
function partOnAtom(c, kinds) {
    const byL = [0, 0, 0, 0];
    const p = [0, 0, 0];
    let core = 0;
    c.forEach((x, k) => {
        const { l, m, inner: deep } = kinds[k];
        byL[l] += x * x;
        if (deep) core += x * x;
        else if (l === 1) p[(m + 2) % 3] += x;              // z, x, y
    });
    return { byL, p, core };
}

// Is an orbital on some atoms π, with its p functions across the bond, or σ?
function symmetryOf(parts, [a, b], atoms) {
    const axis = unit(minus(position(atoms[b]), position(atoms[a])));
    let [along, across] = [0, 0];
    for (const { byL, p, share } of [parts[a], parts[b]]) {
        const size = norm(p) ** 2 * share;
        const parallel = inner(p, axis) ** 2 * share;
        along += parallel + byL[0] * share;
        across += size - parallel;
    }
    return across > along ? 'π' : 'σ';
}

// calc: from the result of runSCF. Returns null if there are no such orbitals, or
//   charges, of the atoms, and spins, the unpaired electrons on each, or null;
//   orbitals: for each spin, by increasing energy, { kind: 'core', 'lone' or 'bond'; symmetry: 'σ' or
//     'π' of a bond; energy, the diagonal element of the Fock matrix in Eh; atoms: [{ atom, share, s, p, d }],
//     those that matter by decreasing share of its electrons, with the parts of it in functions of each l };
//   powers: the sum of n_A(i)⁴ for all of them;
//   Cs: the coefficients of these for each spin, n × no, to plot them.
export function bonding({ atoms, basis: { n }, S, Os, Fs, free }) {
    if (free.some(f => !f.no)) return null;
    const both = atomsGuess(free);
    const m = both.no;
    const ends = free.map((_, A) => free.slice(0, A + 1).reduce((sum, { no }) => sum + no, 0));
    const ranges = ends.map((to, A) => [to - free[A].no, to]);
    // The orbitals of a free atom have the size of their occupation
    const SA = matmul(S, both.O, n, n, m);
    const sizes = new Float64Array(m);
    both.O.forEach((x, k) => { sizes[k % m] += x * SA[k]; });
    const A = both.O.map((x, k) => x / Math.sqrt(sizes[k % m]));

    const electrons = Os.map(() => atoms.map(() => 0));
    const found = [];
    for (const [s, { O, no }] of Os.entries()) {
        if (!no) {
            found.push({ orbitals: [], C: new Float64Array(0), powers: 0 });
            continue;
        }
        const X = intrinsicOrbitals(O, no, A, m, S, n);
        if (!X) return null;
        const c = matmul(X, matmul(S, O, n, n, no), m, n, no, { ta: true });
        const L = O.slice();
        localize(c, no, ranges, L);
        settle(c, no, ranges, L, matmul(L, matmul(Fs[s], L, n, n, no), no, n, no, { ta: true }));
        ranges.forEach(([from, to], atom) => { electrons[s][atom] = dot(c.subarray(from * no, to * no), c.subarray(from * no, to * no)); });
        const FL = matmul(Fs[s], L, n, n, no);
        let powers = 0;
        const orbitals = Array.from({ length: no }, (_, i) => {
            const parts = ranges.map(([from, to], atom) => {
                const own = Array.from({ length: to - from }, (__, k) => c[(from + k) * no + i]);
                const share = own.reduce((sum, x) => sum + x * x, 0);
                return { atom, share, ...partOnAtom(own.map(x => x / Math.sqrt(share || 1)), free[atom].kinds) };
            });
            powers += parts.reduce((sum, p) => sum + p.share ** 4, 0);
            const sorted = [...parts].sort((p, q) => q.share - p.share);
            const [first] = sorted;
            const alone = first.share > ALONE || sorted.length === 1;
            const mine = alone ? [first] : sorted.filter((p, k) => k < 2 || p.share > PRESENT);
            let energy = 0;
            for (let k = i; k < L.length; k += no) energy += L[k] * FL[k];
            return {
                i, energy, kind: !alone ? 'bond' : first.core > 0.5 ? 'core' : 'lone', symmetry: alone ? null : symmetryOf(parts, mine.map(p => p.atom), atoms),
                atoms: mine.map(({ atom, share, byL: [sPart, pPart, dPart] }) => ({ atom, share, s: sPart, p: pPart, d: dPart })),
            };
        }).sort((p, q) => p.energy - q.energy);
        const C = new Float64Array(L.length);
        orbitals.forEach(({ i }, k) => { for (let row = 0; row < L.length; row += no) C[row + k] = L[row + i]; });
        found.push({ orbitals: orbitals.map(({ i, ...rest }) => rest), C, powers });
    }
    const [up, down = up] = electrons;
    return {
        powers: found.reduce((sum, f) => sum + f.powers, 0),
        charges: atoms.map((a, i) => a.charge - up[i] - down[i]), spins: Os.length === 1 ? null : atoms.map((_, i) => up[i] - down[i]),
        orbitals: found.map(f => f.orbitals), Cs: found.map(f => f.C),
    };
}
