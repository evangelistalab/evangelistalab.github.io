// How electrons move in a reaction: the bond orbitals followed along its path, where some go from one
// bond or lone pair to another, as the curly arrows of a mechanism tell. G. Knizia, J. E. M. N.
// Klein, Angew. Chem. Int. Ed. 54, 5518.
//
// The functions of the free atoms are the same all along, so orbitals c in them, as from bondOrbitals,
// can be compared between points. The orbitals of each point start as those closest to the ones of the point
// before, and are localized from there. In a ring of electrons, such as an aromatic transition state, two
// localizations are as good, so the orbitals can still change at once from a point to the next.

import { WHOLE, describeOrbital, localize } from './bonding.js';
import { eigh, matmul } from './linalg.js';

const MOVES = 0.5;                      // electrons of a pair that change atoms, and half of that for one alone

// Rotate the orbitals c (m × no), and C (n × no) with them, to be as close as possible to others there
function align(c, C, no, others) {
    const M = matmul(c, others, no, c.length / no, no, { ta: true });
    const { values, vectors } = eigh(matmul(M, M, no, no, no, { ta: true }), no);
    const half = vectors.map((v, k) => v * Math.max(values[k % no], 1e-12) ** -0.25);
    const U = matmul(M, matmul(half, half, no, no, no, { tb: true }), no, no, no);
    return [c, C].map(X => matmul(X, U, X.length / no, no, no));
}

// Put them in the order of others, with the same signs
function match(c, C, no, others) {
    const M = matmul(others, c, no, c.length / no, no, { ta: true });
    const left = Array.from(M, (x, k) => k).sort((a, b) => Math.abs(M[b]) - Math.abs(M[a]));
    const from = new Array(no).fill(null);
    const taken = new Set();
    for (const k of left) {
        const [i, j] = [Math.floor(k / no), k % no];
        if (from[i] !== null || taken.has(j)) continue;
        from[i] = { j, sign: Math.sign(M[k]) || 1 };
        taken.add(j);
    }
    return [c, C].map(X => X.map((_, k) => from[k % no].sign * X[k - k % no + from[k % no].j]));
}

// Rotate them only among those that are on one atom alone, before and now, where the localization does not tell them apart
function settle([c, C], no, others, ranges) {
    for (const [from, to] of ranges) {
        const mine = Array.from({ length: no }, (_, i) => i).filter(i => [c, others].every(M => shareOf(M, no, i, [from, to]) > WHOLE));
        if (mine.length < 2) continue;
        const pick = M => Float64Array.from({ length: M.length / no * mine.length }, (_, k) => M[Math.floor(k / mine.length) * no + mine[k % mine.length]]);
        align(pick(c), pick(C), mine.length, pick(others)).forEach((X, q) => X.forEach((x, k) => {
            [c, C][q][Math.floor(k / mine.length) * no + mine[k % mine.length]] = x;
        }));
    }
}

function shareOf(c, no, i, [from, to]) {
    let share = 0;
    for (let k = from; k < to; k++) share += c[k * no + i] ** 2;
    return share;
}

// points: { atoms, more }, with more from bondOrbitals, for each point of a path. Returns null if some have none, or
//   orbitals: for each spin and orbital, { spin, from, to: what describeOrbital returns for the start and the end;
//     moved: for each point, how many electrons are on other atoms than at the start, and back, than at the end;
//     moves, true if they end up elsewhere }; those that move most come first;
//   Cs: for each of these, the coefficients (n) at each point, to plot them.
export function electronFlow(points) {
    if (points.some(p => !p.more)) return null;
    const [{ more: { ranges, spins: first } }] = points;
    const electrons = first.length === 1 ? 2 : 1;
    const orbitals = first.flatMap(({ no }, spin) => {
        const kept = [];
        for (const { more } of points) {
            const { c, C } = more.spins[spin];
            const others = kept.at(-1)?.[0];
            if (others) {
                const near = align(c, C, no, others);
                localize(near[0], no, ranges, near[1]);
                const now = match(...near, no, others);
                settle(now, no, others, ranges);
                kept.push(now);
            } else {
                kept.push([c, C]);
            }
        }
        return Array.from({ length: no }, (_, i) => {
            const shares = kept.map(([c]) => ranges.map(range => shareOf(c, no, i, range)));
            const [moved, back] = [shares[0], shares.at(-1)].map(end => shares.map(now => electrons * now.reduce((sum, x, A) => sum + Math.abs(x - end[A]), 0) / 2));
            const at = k => describeOrbital(kept.at(k)[0], no, i, points.at(k).more, points.at(k).atoms);
            return {
                spin, from: at(0), to: at(-1), moved, back, moves: moved.at(-1) > electrons / 2 * MOVES,
                C: kept.map(([, C]) => Float64Array.from({ length: C.length / no }, (__, k) => C[k * no + i])),
            };
        });
    }).sort((a, b) => b.moved.at(-1) - a.moved.at(-1));
    return { orbitals: orbitals.map(({ C, ...rest }) => rest), Cs: orbitals.map(({ C }) => C) };
}
