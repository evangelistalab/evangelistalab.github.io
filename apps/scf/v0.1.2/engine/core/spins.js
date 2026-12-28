// The NMR spectrum of coupled spins ½. The levels of all spins together are the eigenvalues of
//
//   H = Σ_i ν_i I_z,i + Σ_i<j J_ij I_i · I_j   (Hz),
//
// one block for each number of spins up, and the lines are the transitions of one spin, between
// neighboring blocks. This also has what the usual rules for multiplets leave out: no splitting between
// equivalent nuclei, and stronger inner lines for close shifts.

import { ISOTOPES } from './isotopes.js';

const MAX_SPINS = 8;                    // together, 70 levels at most in a block
const COUPLED = 0.2;                    // Hz, of couplings that matter
const SAME = 0.02;                      // Hz, between lines that count as one

// Eigenvalues and eigenvectors (columns) of a small symmetric matrix, an array of rows, by Jacobi's method
function diagonalize(A) {
    const n = A.length;
    const V = A.map((_, i) => A.map((__, j) => Number(i === j)));
    for (let sweep = 0; sweep < 40; sweep++) {
        let off = 0;
        for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
            if (Math.abs(A[p][q]) < 1e-9) continue;
            off += A[p][q] ** 2;
            const theta = (A[q][q] - A[p][p]) / (2 * A[p][q]);
            const t = (theta < 0 ? -1 : 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
            const c = 1 / Math.sqrt(t * t + 1);
            const s = t * c;
            for (const row of [...A, ...V]) [row[p], row[q]] = [c * row[p] - s * row[q], s * row[p] + c * row[q]];
            const [P, Q] = [A[p], A[q]];
            for (let k = 0; k < n; k++) [P[k], Q[k]] = [c * P[k] - s * Q[k], s * P[k] + c * Q[k]];
        }
        if (!off) break;
    }
    return { values: A.map((row, i) => row[i]), vectors: V };
}

// Lines [{ at, weight }] at the same place become one
function merged(lines) {
    const out = [];
    for (const { at, weight } of [...lines].sort((a, b) => a.at - b.at)) {
        const last = out.at(-1);
        if (last && at - last.at < SAME) {
            last.at += (at - last.at) * weight / (last.weight + weight);
            last.weight += weight;
        } else out.push({ at, weight });
    }
    return out;
}

// All lines of a few spins with frequencies nu and couplings J[i][j]
function exactLines(nu, J) {
    const n = nu.length;
    const blocks = Array.from({ length: n + 1 }, () => []);
    const place = [];
    for (let state = 0; state < 2 ** n; state++) {
        const up = nu.reduce((sum, _, i) => sum + (state >> i & 1), 0);
        place[state] = blocks[up].push(state) - 1;
    }
    const solved = blocks.map(states => {
        const H = states.map(() => new Array(states.length).fill(0));
        states.forEach((state, a) => {
            const m = nu.map((_, i) => (state >> i & 1) - 0.5);
            for (let i = 0; i < n; i++) {
                H[a][a] += nu[i] * m[i];
                for (let j = 0; j < i; j++) {
                    H[a][a] += J[i][j] * m[i] * m[j];
                    if (m[i] !== m[j]) H[a][place[state ^ (1 << i) ^ (1 << j)]] += J[i][j] / 2;
                }
            }
        });
        return diagonalize(H);
    });
    const lines = [];
    for (let up = 0; up < n; up++) {
        const [low, high] = [solved[up], solved[up + 1]];
        // For the states of the upper block, the sum of those with one spin less up
        const sums = blocks[up + 1].map(state => {
            const from = nu.flatMap((_, i) => (state >> i & 1 ? [place[state ^ (1 << i)]] : []));
            return low.values.map((_, b) => from.reduce((sum, a) => sum + low.vectors[a][b], 0));
        });
        high.values.forEach((E, f) => low.values.forEach((E0, b) => {
            const amplitude = sums.reduce((sum, row, a) => sum + row[b] * high.vectors[a][f], 0);
            if (amplitude ** 2 > 1e-5) lines.push({ at: E - E0, weight: amplitude ** 2 / 2 ** (n - 1) });
        }));
    }
    return merged(lines);
}

// By the rules for multiplets: each spin is split by those with other frequencies
function multiplets(nu, J) {
    return nu.flatMap((center, i) => nu.reduce((lines, other, j) => (Math.abs(other - center) < SAME || Math.abs(J[i][j]) < COUPLED ? lines
        : merged(lines.flatMap(({ at, weight }) => [0.5, -0.5].map(m => ({ at: at + m * J[i][j], weight: weight / 2 }))))), [{ at: center, weight: 1 }]));
}

// Lines [{ at, weight }] in Hz for spins with frequencies nu and couplings J[i][j] in Hz, with a
// total weight of one for each. others: for each nucleus of another element, its couplings to all of these
export function spinLines(nu, J, others = []) {
    if (others.length) {
        const [first, ...rest] = others;
        if (first.every(j => Math.abs(j) < COUPLED)) return spinLines(nu, J, rest);
        return merged([0.5, -0.5].flatMap(m => spinLines(nu.map((v, i) => v + m * first[i]), J, rest)).map(({ at, weight }) => ({ at, weight: weight / 2 })));
    }
    const left = new Set(nu.keys());
    const lines = [];
    while (left.size) {
        // Spins that are connected by couplings
        const [start] = left;
        const some = [start];
        left.delete(start);
        for (const i of some) for (const j of [...left]) if (Math.abs(J[i][j]) >= COUPLED) {
            some.push(j);
            left.delete(j);
        }
        lines.push(...(some.length > MAX_SPINS ? multiplets : exactLines)(some.map(i => nu[i]), some.map(i => some.map(j => J[i][j]))));
    }
    return merged(lines);
}

// Couplings between spins that are the same on average: those in a group, such as a methyl group
// that turns quickly, all have the mean of its couplings to any other atom
export function averagedCouplings(J, groups) {
    const groupOf = J.map((_, i) => groups.find(g => g.includes(i)) ?? [i]);
    return J.map((row, i) => row.map((_, j) => {
        if (i === j) return 0;
        const pairs = groupOf[i].flatMap(a => groupOf[j].filter(b => b !== a).map(b => J[a][b]));
        return pairs.reduce((a, b) => a + b, 0) / pairs.length;
    }));
}

// Nuclei of spin ½ that most molecules contain, so that they split the lines of others
export const splits = ({ symbol }) => ISOTOPES[symbol]?.[2] === 0.5 && ISOTOPES[symbol][3] > 50;
// Spectra of H and F show the couplings to hydrogen: for others, it is usually decoupled
export const isDecoupled = symbol => !['H', 'F'].includes(symbol);

// The spectrum of an element with splittings: lines [{ value (ppm), weight }], for signals from spectra.js
// and couplings J[i][j] in Hz between all atoms; megahertz: the frequency of the spectrometer for ¹H
export function splitLines(atoms, signals, J, megahertz) {
    const mine = signals.flatMap(({ value, atoms: some }) => some.map(i => ({ value, i })));
    const { symbol } = atoms[mine[0].i];
    const perPpm = megahertz * Math.abs(ISOTOPES[symbol][1] / ISOTOPES.H[1]);
    const others = atoms.flatMap((a, k) => (splits(a) && a.symbol !== symbol && !(a.symbol === 'H' && isDecoupled(symbol)) ? [k] : []));
    // Two rare isotopes are hardly ever in the same molecule
    const same = splits(atoms[mine[0].i]);
    const lines = spinLines(mine.map(({ value }) => value * perPpm), mine.map(a => mine.map(b => (same ? J[a.i][b.i] : 0))), others.map(k => mine.map(({ i }) => J[i][k])));
    return lines.map(({ at, weight }) => ({ value: at / perPpm, weight }));
}
