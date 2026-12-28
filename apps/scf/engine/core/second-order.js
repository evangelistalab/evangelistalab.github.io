// Second-order SCF, for when DIIS does not converge, and to leave solutions that are
// not a minimum. Mixing virtual orbitals a into occupied ones i by small amounts x_ai
// changes the energy by
//
//   ΔE = w (2 g · x + x · H x),   g_ai = F_ai,   H = A + B,
//
// with A + B of the response equations (orbital-space.js), and w = 2 for closed shells
// and 1 otherwise. Each step goes to the minimum of this model within a distance where
// it can be trusted, found by conjugate gradients (Steihaug, SIAM J. Numer. Anal. 20,
// 626), so that the energy always goes down.

import { axpy, columns, dot, eigh, largest, matmul, part } from './linalg.js';
import { NO_MEMORY, describe } from './native.js';
import { OrbitalSpace } from './orbital-space.js';
import { SmallSpace, orthonormal } from './small-space.js';

const FIRST = 0.4;                      // longest step at first, and later
const LONGEST = 1;
const MIN_GAP = 0.1;                    // Eh, in the preconditioner
const FLAT = { hf: 5e-4, dft: 3e-3 };   // Eh, curvatures that may be numerical errors
const DOWNHILL = 0.3;                   // length of the first step away from a saddle point
const MAX_ITERATIONS = 20;              // for a step, and for a curvature

const norm = v => Math.sqrt(dot(v, v));

// A small grid is enough for the directions of the steps, and for the signs of curvatures,
// and the nonlocal correlation is too small to matter
const roughSpace = calc => new OrbitalSpace({ ...calc, nonlocal: false, responseGrid: calc.dft ? 'small' : null });

// Go down in energy from some orbitals { C, m } of each spin. evaluate(Os) resolves to
// the state of occupied orbitals, with its Fs and energy; system has basis, S, pool,
// exact and dft, as calc from runSCF; record({ energy, error }) is called for each step, and
// returns false to stop. Resolves to { converged, orbitals, Os, state }.
export async function descend(system, counts, start, evaluate, tolerance, record) {
    const { basis: { n }, S } = system;
    const visit = async some => {
        const Os = some.map(({ C, m }, s) => ({ O: columns(C, n, m, 0, counts[s]), no: counts[s] }));
        const state = await evaluate(Os);
        const orbitals = some.map(({ C, m }, s) => canonical(C, state.Fs[s], n, m, counts[s]));
        const canonicalOs = orbitals.map(({ C, m }, s) => ({ O: columns(C, n, m, 0, counts[s]), no: counts[s] }));
        const space = roughSpace({ ...system, orbitals, Os: canonicalOs });
        const g = space.toVirtual(space.states.map(({ O, no }, s) => matmul(state.Fs[s], O, n, n, no)));
        return { orbitals, Os: canonicalOs, state, space, g, energy: state.energy.total, error: largest(g) };
    };
    let now = await visit(start);
    let trust = FIRST;
    while (record(now) && now.error > tolerance) {
        await now.space.prepare();
        for (;;) {
            const { x, change } = await modelStep(now.space, now.g, trust);
            const length = norm(x);
            const next = await visit(now.space.mix(now.orbitals, x, S));
            const ratio = (next.energy - now.energy) / change;
            if (ratio < 0.25) trust = length / 4;
            else if (ratio > 0.75 && length > 0.9 * trust) trust = Math.min(2 * trust, LONGEST);
            // The last changes are smaller than the rounding errors of the energy
            if (ratio > 0 || Math.abs(next.energy - now.energy) < 1e-9 * Math.abs(now.energy)) {
                now = next;
                break;
            }
            if (trust < 1e-6) return { converged: false, ...now };
        }
    }
    return { converged: now.error <= tolerance, ...now };
}

// Orbitals that diagonalize the occupied and the virtual block of a Fock matrix
function canonical(C, F, n, m, no) {
    const out = { C: new Float64Array(n * m), eps: new Float64Array(m), m };
    for (const [from, to] of [[0, no], [no, m]]) {
        const size = to - from;
        if (!size) continue;
        const M = columns(C, n, m, from, to);
        const { values, vectors } = eigh(matmul(M, matmul(F, M, n, n, size), size, n, size, { ta: true }), size);
        const turned = matmul(M, vectors, n, size, size);
        out.eps.set(values, from);
        for (let i = 0; i < n; i++) out.C.set(part(turned, i, size), i * m + from);
    }
    return out;
}

// Lowest point of g · x + ½ x · H x with |x| ≤ trust, roughly. change: that of the energy
async function modelStep(space, g, trust) {
    const { gaps, closed } = space;
    const weight = closed ? 4 : 2;
    const precondition = r => r.map((v, k) => v / Math.max(Math.abs(gaps[k]), MIN_GAP));
    const x = new Float64Array(g.length);
    const Hx = new Float64Array(g.length);
    const r = g.map(v => -v);
    let p = precondition(r);
    let rz = dot(r, p);
    const enough = norm(g) * Math.min(0.1, Math.sqrt(norm(g)));
    for (let it = 0; it < MAX_ITERATIONS && norm(r) > enough; it++) {
        const [Hp] = await space.multiply(p);
        const curvature = dot(p, Hp);
        const [xx, xp, pp] = [dot(x, x), dot(x, p), dot(p, p)];
        // As far as possible along p
        const edge = (-xp + Math.sqrt(xp * xp + pp * (trust * trust - xx))) / pp;
        const a = curvature > 0 ? Math.min(rz / curvature, edge) : edge;
        axpy(a, p, x);
        axpy(a, Hp, Hx);
        axpy(-a, Hp, r);
        if (a === edge) break;
        const z = precondition(r);
        const next = dot(r, z);
        axpy(next / rz, p, z);
        p = z;
        rz = next;
    }
    return { x, change: weight * (dot(g, x) + dot(x, Hx) / 2) };
}

// Is a converged solution a minimum? Resolves to { own, triplet }, the lowest curvatures
// of the energy (or a bound) for any small change of the orbitals, and for changes that make those of
// the two spins of a closed shell different (null for open shells): each { curvature, in
// Eh; x, the direction of it; downhill, true or false }. Null if no change is possible, or
// if there is not enough memory for this. calc: from the result of runSCF.
export async function examine(calc) {
    const space = roughSpace(calc);
    if (!space.size) return null;
    try {
        await space.prepare();
        const triplet = space.closed ? await lowestCurvature(space, true) : null;
        // The Coulomb repulsion of the changes only adds to the other curvatures of a
        // closed shell, so these are not lower
        return { own: triplet && !triplet.downhill ? triplet : await lowestCurvature(space, false), triplet };
    } catch (err) {
        if (describe(err) === NO_MEMORY) return null;
        throw err;
    }
}

async function lowestCurvature(space, triplet) {
    const { gaps, size } = space;
    const flat = space.responseGrid ? FLAT.dft : FLAT.hf;
    // Start with the smallest energy differences, and a vector that is not symmetric in
    // any way
    const count = Math.min(3, size);
    const trials = new Float64Array(count * size);
    Array.from(gaps.keys()).sort((a, b) => gaps[a] - gaps[b]).slice(0, count - 1).forEach((k, y) => { trials[y * size + k] = 1; });
    const other = part(trials, count - 1, size);
    for (let k = 0; k < size; k++) other[k] = Math.sin(1 + 7.3 * k) / Math.max(gaps[k], MIN_GAP) ** 2;
    const small = new SmallSpace(size);
    let trial = orthonormal(trials, size);
    for (let it = 1; ; it++) {
        const [products] = await space.multiply(trial, { triplet });
        small.add(trial, [products]);
        const [lowest] = small.solve(1);
        const { omega: curvature, error, R: x } = lowest;
        // The true one can be lower. The sign of small ones takes longer to know.
        const known = curvature < -flat ? error < -curvature / 2 : it > 2 && error < Math.max(flat, curvature / 10);
        trial = small.newDirections([lowest], gaps);
        if (known || !trial.length || it === MAX_ITERATIONS) return { curvature, x, downhill: curvature < -flat };
    }
}

// Orbitals a step along x, to leave a saddle point
export const leave = (calc, x) => roughSpace(calc).mix(calc.orbitals, x.map(v => DOWNHILL * v), calc.S);
