// Geometry optimization in Cartesian coordinates: BFGS steps from the model
// Hessian of Lindh et al. (1995), which knows which atoms are bonded and so
// makes Cartesian coordinates converge about as fast as internal ones.

import { Clock, addTimes } from './clock.js';
import { nuclearGradient } from './gradient.js';
import { axpy, dot, eigh, largest, matmul } from './linalg.js';
import { runSCF, summary } from './scf.js';
import { examine } from './second-order.js';
import { rigidMotions, without } from './structure.js';
import { BOHR } from './units.js';
import { cross, inner, minus, norm, normalTo, plus, position, times, unit } from './vectors.js';

const MAX_STEPS = 60;
const MAX_FORCE = 3e-4;         // convergence, Eh/bohr, safely a stationary point (vibrations.js)
const MAX_CHANGE = 2e-6;        // convergence, Eh
const UPHILL = 1e-5;            // Eh, rise of the energy that rejects a step

// Like runSCF, for the nearest minimum of the energy. Also reports 'step', before
// each one, and 'geometry' ({ step, atoms, energy, change, force }) after it. The
// result is that of runSCF at the last geometry, with its atoms and the steps.
// options as in runSCF, but for tolerance and check.
export async function optimizeGeometry(input, report = () => {}, options = {}) {
    const toAtoms = x => input.atoms.map(({ symbol }, i) => {
        const [a, b, c] = times(point(x, i), BOHR);
        return { symbol, x: a, y: b, z: c };
    });
    let x = Float64Array.from(input.atoms.flatMap(position), v => v / BOHR);
    const steps = [];
    const time = {};
    let H = null;
    let best = null;                                    // lowest point so far: { x, g, energy, start }
    let { start = null } = options;                     // orbitals for the first point
    let check = false;                                  // go on to a minimum in the orbitals
    let left = false;                                   // was that done?
    let trust = 0.4;
    for (let k = 1; ; k++) {
        report('step', k);
        // No need to converge the orbitals much further than the forces
        const tolerance = Math.min(1e-4, Math.max(1e-5, 0.01 * (steps.at(-1)?.force ?? 1)));
        const result = await runSCF({ ...input, atoms: toAtoms(x) }, report, { ...options, start: best?.start ?? start, tolerance, check });
        check = false;
        if (!result.converged) throw new Error(`The SCF did not converge at step ${k} of the optimization.`);
        const clock = new Clock();
        report('stage', 'Forces');
        const g = await nuclearGradient(result.calc);
        clock.lap('gradient');
        addTimes(time, result.time);
        addTimes(time, clock.time);

        const energy = result.energy.total;
        const force = largest(g);
        const change = steps.length ? energy - steps.at(-1).energy : null;
        steps.push({ step: k, energy, change, force });
        report('geometry', { ...steps.at(-1), atoms: toAtoms(x) });
        const converged = input.atoms.length === 1
            || (force < MAX_FORCE && (change === null || Math.abs(change) < MAX_CHANGE || force < MAX_FORCE / 10));
        if (converged || k === MAX_STEPS) {
            // Are the orbitals a minimum too? Otherwise go on with those of one
            report('stage', 'Is this solution a minimum?');
            const test = new Clock();
            const stability = await examine(result.calc);
            test.lap('stability');
            addTimes(time, test.time);
            if (!stability?.own.downhill || left || k === MAX_STEPS) {
                return { ...result, time, atoms: toAtoms(x), stability: stability && summary(stability), optimization: { steps, converged } };
            }
            left = true;
            check = true;
            [start, best, H] = [result.calc.orbitals, null, null];
            continue;
        }

        H ??= modelHessian(x, result.calc.atoms.map(a => a.Z));
        if (best) {
            const step = x.map((v, i) => v - best.x[i]);
            updateBFGS(H, step, g.map((v, i) => v - best.g[i]));
            const length = Math.sqrt(dot(step, step));
            if (energy > best.energy + UPHILL) trust = length / 3;
            else if (length > 0.9 * trust) trust = Math.min(2 * trust, 0.8);
        }
        // After a step uphill, try again from the best point
        if (!best || energy <= best.energy + UPHILL) best = { x, g, energy, start: result.calc.orbitals };
        x = quasiNewton(H, best.g, best.x, trust).map((v, i) => best.x[i] + v);
    }
}

// Position of atom i in [x1, y1, z1, x2, ...]
const point = (x, i) => [x[3 * i], x[3 * i + 1], x[3 * i + 2]];

// Step to the minimum of the quadratic model, no longer than trust
function quasiNewton(H, g, x, trust) {
    const n = g.length;
    const points = Array.from({ length: n / 3 }, (_, i) => point(x, i));
    const P = without(rigidMotions(points, points.map(() => 1)), n);
    const { values, vectors } = eigh(matmul(P, matmul(H, P, n, n, n), n, n, n), n);
    const c = matmul(g, matmul(P, vectors, n, n, n), 1, n, n);
    // None along the translations and rotations
    const along = c.map((v, k) => (Math.abs(values[k]) < 1e-8 ? 0 : -v / Math.max(Math.abs(values[k]), 5e-3)));
    const step = matmul(vectors, along, n, n, 1);
    const length = Math.sqrt(dot(step, step));
    return length > trust ? step.map(s => s * trust / length) : step;
}

function updateBFGS(H, step, y) {
    const n = step.length;
    const sy = dot(step, y);
    if (sy < 1e-10) return;                             // keeps H positive definite
    const Hs = matmul(H, step, n, n, 1);
    axpy(1 / sy, matmul(y, y, n, 1, n), H);
    axpy(-1 / dot(step, Hs), matmul(Hs, Hs, n, 1, n), H);
}

// ---------------------------------------------------------------- model Hessian

const period = Z => (Z <= 2 ? 0 : Z <= 10 ? 1 : 2);
const ALPHA = [[1.0, 0.3949, 0.3949], [0.3949, 0.28, 0.28], [0.3949, 0.28, 0.28]];
const RREF = [[1.35, 2.10, 2.53], [2.10, 2.87, 3.40], [2.53, 3.40, 3.40]];
const [K_STRETCH, K_BEND, K_TORSION] = [0.45, 0.15, 0.005];

// x: positions in bohr, Z: nuclear charges
function modelHessian(x, Z) {
    const N = Z.length;
    const n = 3 * N;
    const H = new Float64Array(n * n);
    const at = Z.map((_, i) => point(x, i));
    // Add k b bᵀ for an internal coordinate with gradient b[atom]
    const add = (k, atoms, b) => {
        atoms.forEach((i, p) => atoms.forEach((j, q) => {
            for (let u = 0; u < 3; u++) for (let v = 0; v < 3; v++) H[(3 * i + u) * n + 3 * j + v] += k * b[p][u] * b[q][v];
        }));
    };
    // How much of a bond there is between two atoms
    const rho = at.map((a, i) => at.map((b, j) => {
        if (i === j) return 0;
        const [p, q] = [period(Z[i]), period(Z[j])];
        const d = minus(a, b);
        return Math.exp(ALPHA[p][q] * (RREF[p][q] ** 2 - inner(d, d)));
    }));
    for (let i = 0; i < N; i++) {
        for (let j = 0; j < i; j++) {
            const e = unit(minus(at[i], at[j]));
            add(K_STRETCH * rho[i][j], [i, j], [e, times(e, -1)]);
        }
    }
    for (let j = 0; j < N; j++) {
        for (let i = 0; i < N; i++) {
            for (let k = 0; k < i; k++) {
                if (i === j || k === j) continue;
                const f = K_BEND * rho[i][j] * rho[j][k];
                if (f > 1e-6) for (const b of bends(at[i], at[j], at[k])) add(f, [i, j, k], b);
            }
        }
    }
    for (let j = 0; j < N; j++) {
        for (let k = 0; k < j; k++) {
            for (let i = 0; i < N; i++) {
                for (let l = 0; l < N; l++) {
                    if (new Set([i, j, k, l]).size < 4) continue;
                    const f = K_TORSION * rho[i][j] * rho[j][k] * rho[k][l];
                    const b = f > 1e-7 && torsion(at[i], at[j], at[k], at[l]);
                    if (b) add(f, [i, j, k, l], b);
                }
            }
        }
    }
    return H;
}

// Gradients of the angle between three points, or of both bends if they are in line
function bends(i, j, k) {
    const [a, b] = [minus(i, j), minus(k, j)];
    const [ea, eb] = [unit(a), unit(b)];
    const inPlane = w => {                              // w: unit normal of the plane
        const da = times(cross(ea, w), 1 / norm(a));
        const db = times(cross(w, eb), 1 / norm(b));
        return [da, times(plus(da, db), -1), db];
    };
    if (Math.abs(inner(ea, eb)) < 0.995) return [inPlane(unit(cross(ea, eb)))];
    const w = normalTo(ea);
    return [inPlane(w), inPlane(cross(ea, w))];
}

// Gradient of the torsion angle of four points, or null if three are in line
function torsion(i, j, k, l) {
    const [b1, b2, b3] = [minus(j, i), minus(k, j), minus(l, k)];
    const [m, o] = [cross(b1, b2), cross(b2, b3)];
    const [m2, o2, r2] = [inner(m, m), inner(o, o), inner(b2, b2)];
    if (m2 < 0.1 * inner(b1, b1) * r2 || o2 < 0.1 * inner(b3, b3) * r2) return null;
    const di = times(m, -Math.sqrt(r2) / m2);
    const dl = times(o, Math.sqrt(r2) / o2);
    const dj = plus(times(di, -1 - inner(b1, b2) / r2), times(dl, inner(b3, b2) / r2));
    return [di, dj, times(plus(di, dj, dl), -1), dl];
}
