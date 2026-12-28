// The nonlocal correlation VV10, a sum over pairs of grid points (native/nonlocal.hpp). The
// engines (engine-nonlocal.js) each compute the density at their points, and send it here
// for all of them to sum over all the points.

import { total } from './linalg.js';

// The points of all engines one after the other, as columns of a matrix, with some more that
// have no density for groups of four
function gather(parts) {
    const counts = parts.map(p => p.length / 6);
    const starts = counts.map((_, k) => counts.slice(0, k).reduce((a, b) => a + b, 0));
    const N = 4 * Math.ceil(counts.reduce((a, b) => a + b, 0) / 4);
    const points = new Float32Array(6 * N);
    points.fill(1, 4 * N, 5 * N);
    parts.forEach((rows, k) => {
        for (let i = 0; i < counts[k]; i++) for (let q = 0; q < 6; q++) points[q * N + starts[k] + i] = rows[6 * i + q];
    });
    return { points, starts, N };
}

// Energy, and half of a potential matrix to add to its transpose, the same for each spin, for
// occupied orbitals Os. The engines keep what they need for the derivatives, and with second,
// for the changes below, of the orbitals changing if these are not all.
export async function nonlocalPotential(pool, Os, { second = false, changing = Os } = {}) {
    const some = changing.map(({ O, no }) => ({ O, no }));
    const all = gather(await pool.run('nonlocalPoints', () => ({ Os, changing: some })));
    const parts = await pool.run('nonlocalPotential', () => ({ ...all, second }));
    return { energy: parts.reduce((sum, p) => sum + p.energy, 0), V: total(parts.map(p => p.V)) };
}

// The changes of the points, 3 × points × count from each engine, for all of them
function share(parts, count) {
    const lengths = parts.map(p => p.length / 3);
    const N = 4 * Math.ceil(lengths.reduce((a, b) => a + b, 0) / count / 4);
    const changes = new Float32Array(3 * N * count);
    for (let c = 0; c < 3; c++) {
        let at = c * N * count;
        parts.forEach((p, k) => {
            changes.set(p.subarray(c * lengths[k], (c + 1) * lengths[k]), at);
            at += lengths[k];
        });
    }
    return changes;
}

// Changes of the potential matrix times the occupied orbitals, when these change by C1s:
// count × n × no for each spin, both. Needs nonlocalPotential first, with second.
export async function nonlocalChanges(pool, C1s, count) {
    const changes = share(await pool.run('nonlocalResponse', () => ({ C1s, count })), count);
    const parts = await pool.run('nonlocalProducts', () => ({ changes, count }));
    return C1s.map((_, s) => total(parts.map(p => p.FO[s])));
}

// The parts of the second derivatives by the count nuclear coordinates, each as from the
// gridHessian of an engine
export async function nonlocalHessian(pool, Os, count) {
    await nonlocalPotential(pool, Os, { second: true });
    const fixed = await pool.run('nonlocalMotion', () => ({ Os }));
    const changes = share(fixed.map(p => p.changes), count);
    return [...fixed, ...await pool.run('nonlocalProducts', () => ({ changes, count }))];
}
