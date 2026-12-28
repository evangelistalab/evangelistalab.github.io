// The path of a reaction: the way down from a transition state to the minima on its two sides,
// along the forces in coordinates times √mass (the intrinsic reaction coordinate). Where the
// energy is E + g·q + ½ q·H q around a point, with eigenvalues λ of H, the path from there is
//
//   q_k(t) = g_k (exp(−λ_k t) − 1) / λ_k,   ds/dt = (Σ_k g_k² exp(−2 λ_k t))^½
//
// along each eigenvector, and its length s tells where to stop and calculate again (Page and
// McIver, J. Chem. Phys. 88, 922). H is updated with the forces, and exact every few steps.

import { nuclearHessian } from './hessian.js';
import { remember } from './journal.js';
import { matmul } from './linalg.js';
import { loaded } from './saved.js';
import { TIGHT, findStationaryPoint, updateBofill } from './stationary.js';
import { massOf } from './structure.js';
import { Surface, atomsAt, pointsOf, positionsOf } from './surface.js';
import { curvatures, restoreInvariance } from './vibrations.js';

// Lengths are in bohr times √u, and energies in Eh
const FIRST = 0.15;                     // step
const [SHORTEST, LONGEST] = [0.05, 0.8];
const [RIGHT, WRONG, HOPELESS] = [5e-5, 2e-4, 1e-3];    // errors of the model for longer steps, shorter ones, or a new H
const LIFETIME = 6;                     // steps between exact second derivatives
const MAX_POINTS = 40;                  // on each side
const FLAT = 5e-4;                      // Eh/bohr, largest force where a search for the minimum takes over

// input as in runSCF, for the result of findStationaryPoint at a transition state. Reports
// 'point' ({ side, s, energy, atoms }) for the top and each new one, besides 'stage' and
// 'progress'. Returns points, [{ s, energy, atoms, more }] with increasing s, which is 0 at the
// transition state, and more, what options.also(calc) returned there; and ends, for the first and the last one: { energy, atoms, modes,
// converged }. The first end is the one with the higher energy. The kernels are left at the
// last point.
export async function reactionPath(input, saddle, report = () => {}, options = {}) {
    const { atoms, energy: { total: energy }, second } = saddle;
    const { orbitals } = saddle.calc;
    const masses = atoms.map(a => massOf(a.symbol));
    const top = positionsOf(atoms);
    const H = restoreInvariance(second.hess, atoms.length);
    const sides = [];
    report('point', { side: 0, s: 0, energy, atoms });
    for (const side of [0, 1]) {
        const points = [];
        const add = (s, value, x, more) => {
            const point = { s, energy: value, atoms: atomsAt(atoms, x) };
            points.push({ ...point, more });
            report('point', { side, ...point });
        };
        const { curvature, away } = leave(H, top, masses, side ? -1 : 1);
        const surface = new Surface({ ...input, atoms }, only(report), options);
        const last = await descend(surface, { x: top, energy, g: new Float64Array(top.length), orbitals },
            { H: H.slice(), step: away, change: curvature * FIRST ** 2 / 2, masses }, add);

        // On to the minimum, by the steps of a search that lower the energy
        let { x, s } = last;
        let lowest = last.energy;
        const end = await findStationaryPoint({ ...input, atoms: atomsAt(atoms, x) }, 0, (kind, value) => {
            only(report)(kind, value);
            if (kind !== 'geometry' || value.energy > lowest - 1e-7) return;
            const next = positionsOf(value.atoms);
            s += Math.sqrt(next.reduce((sum, v, i) => sum + masses[Math.floor(i / 3)] * (v - x[i]) ** 2, 0));
            [x, lowest] = [next, value.energy];
            add(s, lowest, x, value.more);
        }, { ...options, start: last.orbitals });
        sides.push({ points, end: { energy: end.energy.total, atoms: end.atoms, modes: end.modes, converged: end.optimization.converged } });
    }
    sides.sort((a, b) => b.end.energy - a.end.energy);
    const [before, after] = sides.map(side => side.points);
    return {
        points: [...before.reverse().map(p => ({ ...p, s: -p.s })), { s: 0, energy, atoms, more: options.also?.(saddle.calc) }, ...after],
        ends: sides.map(side => side.end),
    };
}

// What the page needs to know about the calculations at the points
const only = report => (kind, value) => ['stage', 'progress'].includes(kind) && report(kind, value);

// The first step, along the only direction down from a transition state
function leave(H, x, masses, sign) {
    const { values, vectors, weights } = curvatures(H, pointsOf(x), masses);
    return { curvature: values[0], away: x.map((_, i) => sign * FIRST * vectors[i * values.length] * weights[i]) };
}

// Follow the path as long as the energy goes down, from here with a first step that should
// change the energy by some amount. Returns the last point.
async function descend(surface, here, { H, step, change, masses }, add) {
    let length = FIRST;
    let s = 0;
    let first = true;
    here = { ...here, s };
    for (let k = 1; k <= MAX_POINTS; k++) {
        const x = here.x.map((v, i) => v + step[i]);
        const { energy, g, force, result, more } = await surface.visit(x, { ...TIGHT, start: here.orbitals });
        if (energy > here.energy) {
            // The way down can bend up again close to the top: take a shorter first step
            if (!first || length < SHORTEST) break;
            length /= 2;
            step = step.map(v => v / 2);
            change /= 4;
            continue;
        }
        first = false;
        const error = Math.abs(energy - here.energy - change);
        updateBofill(H, step, g.map((v, i) => v - here.g[i]));
        s += length;
        here = { x, s, energy, g, orbitals: result.calc.orbitals };
        add(s, energy, x, more);
        if (force < FLAT) break;
        if (k % LIFETIME === 0 || error > HOPELESS) {
            await surface.timed('hessian', async () => {
                const { hess } = await remember('hessian', async () => nuclearHessian(await loaded(result), surface.report), { check: String(x) });
                H = restoreInvariance(hess, masses.length);
            }).catch(() => {});                         // the updated one will do
        }
        if (error > WRONG) length = Math.max(length / 1.5, SHORTEST);
        else if (error < RIGHT) length = Math.min(length * 1.5, LONGEST);
        const next = walk(H, here, masses, length);
        if (next.length < length) break;                // the minimum is closer than that
        ({ step, change } = next);
    }
    return here;
}

// Go down the quadratic model of the energy for some length, or to its minimum
function walk(H, { x, g }, masses, length) {
    const { values, vectors, weights } = curvatures(H, pointsOf(x), masses);
    const [n, m] = [x.length, values.length];
    const slope = matmul(g.map((v, i) => v * weights[i]), vectors, 1, n, m);
    const speed = t => Math.sqrt(values.reduce((sum, l, k) => sum + (slope[k] * Math.exp(-l * t)) ** 2, 0));
    const first = speed(0);
    const fastest = Math.max(...values.map(Math.abs));
    let t = 0;
    let done = 0;
    while (done < length) {
        const now = speed(t);
        if (values[0] > 0 && now < 0.02 * first) break;
        // Short enough for the stiffest direction and to follow the bends, by Simpson's rule
        const dt = Math.min(0.2 / fastest, length / 50 / now);
        const ds = dt * (now + 4 * speed(t + dt / 2) + speed(t + dt)) / 6;
        const part = Math.min(1, (length - done) / ds);
        t += part * dt;
        done = part < 1 ? length : done + ds;
    }
    const along = values.map((l, k) => slope[k] * (Math.abs(l * t) < 1e-9 ? -t : Math.expm1(-l * t) / l));
    return {
        length: done, step: matmul(vectors, along, n, m, 1).map((v, i) => v * weights[i]),
        change: along.reduce((sum, q, k) => sum + q * (slope[k] + values[k] * q / 2), 0),
    };
}
