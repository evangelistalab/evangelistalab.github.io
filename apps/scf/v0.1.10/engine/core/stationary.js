// Search for a stationary point of the energy with a given number of directions along which it
// goes down: one for a transition state, or none for a minimum. Close to a point x, the energy is
//
//   E(x + s) ≈ E(x) + g·s + ½ s·H s,
//
// and for a transition state, each step goes up along one eigenvector v of H and down along the
// rest. That is the same as going down on the image of the surface, where g and H have the
// opposite sign along v, so that the usual step for a minimum will do: s = −(H' + μ)⁻¹ g', with
// μ large enough for a step no longer than the model can be trusted (Helgaker, Chem. Phys. Lett.
// 182, 503).
//
// The search starts from the exact H, updates it with the forces of each step (Bofill, J.
// Comput. Chem. 15, 1), and computes it again when the model turns out wrong. That is worth it
// where optimize.js, which starts from a guess for H, cannot go or would need many steps: over
// barriers, and between molecules that hardly attract each other.

import { nuclearHessian } from './hessian.js';
import { remember } from './journal.js';
import { axpy, dot, matmul } from './linalg.js';
import { MAX_FORCE } from './optimize.js';
import { loaded } from './saved.js';
import { Surface, atomsAt, pointsOf, positionsOf } from './surface.js';
import { curvatures, imaginary, normalModes, restoreInvariance } from './vibrations.js';

const MAX_STEPS = 60;
export const TIGHT = { tolerance: 1e-6 };       // for the response of the orbitals
const LONGEST = [0.8, 0.4];             // bohr, of a step to a minimum or a transition state
const NUDGE = 0.2;                      // bohr, to leave other stationary points
const LIFETIME = 4;                     // steps between exact second derivatives
const TRUSTED = [0.25, 1.75];           // change of the energy by that of the model, if this is any good
const CLOSE = [0.7, 1.3];               // the same if steps can be longer
const CURVED = -2e-3;                   // Eh/bohr², of a direction that leads over a saddle point

// Like optimizeGeometry, for a stationary point of an order: 1 for a transition state, or 0 for
// a minimum. along: the direction to go up at first, such as the displacements of a normal mode,
// or null for the one with the lowest curvature. If the search converged, the result has second,
// what nuclearHessian returns at the end, and modes, the normal modes there.
export async function findStationaryPoint(input, order, report = () => {}, { start = null, along = null, ...options } = {}) {
    const surface = new Surface(input, report, options);
    const n = 3 * input.atoms.length;
    let here = await surface.visit(positionsOf(input.atoms), { ...TIGHT, start, check: true });
    const move = (step, more = {}) => surface.visit(here.x.map((v, i) => v + step[i]), { ...TIGHT, start: here.result.calc.orbitals, ...more });
    let H = null;
    let exact = null;                                   // what nuclearHessian returned here
    let age = 0;                                        // steps since then
    const differentiate = async () => {
        exact = await surface.timed('hessian', () => remember('hessian', async () => nuclearHessian(await loaded(here.result), report), { check: String(here.x) }));
        H = restoreInvariance(exact.hess, input.atoms.length);
        age = 0;
    };
    await differentiate();
    const longest = LONGEST[order];
    let trust = longest / 2;
    let up = along;                                     // the direction of the last step up
    let left = false;                                   // did the orbitals have to change?
    for (;;) {
        let found = null;                               // the order of a stationary point here
        let modes = null;
        if (here.force < MAX_FORCE) {
            if (!exact) await differentiate();
            modes = normalModes(atomsAt(input.atoms, here.x), exact.hess, exact.dipoles);
            found = imaginary(modes).length;
        }
        const converged = found === order;
        if (converged || surface.steps.length >= MAX_STEPS) {
            const stability = await surface.examine(here);
            if (!converged || !stability?.own.downhill || left) return { ...surface.finish(here, stability, converged), second: exact, modes };
            // Go on with orbitals that have a lower energy
            left = true;
            here = await move(new Float64Array(n), { check: true });
            await differentiate();
            continue;
        }

        const { values, vectors } = curvatures(H, pointsOf(here.x));
        const m = values.length;
        const direction = k => Float64Array.from({ length: n }, (_, i) => vectors[i * m + k]);
        // Go up along the direction with the lowest curvature. While that is not over the top, or
        // if the direction was chosen, stay with the one most like that of the last step.
        let follow = order ? 0 : null;
        if (order && up && (along || values[0] > CURVED)) {
            const like = matmul(up, vectors, 1, n, m).map(Math.abs);
            follow = like.indexOf(Math.max(...like));
        }
        if (order) up = direction(follow);

        if (found !== null) {
            // Too many ways down: take another one of them. Too few: go up on the side where the
            // energy rises less.
            const nudge = (found > order ? direction(follow === 0 ? 1 : 0) : up).map(v => NUDGE * v);
            const first = await move(nudge);
            if (found > order) {
                here = first;
            } else {
                const second = await move(nudge.map(v => -v));
                here = second.energy < first.energy + 1e-6 ? second : await move(nudge);
            }
            trust = longest / 2;
            await differentiate();
            continue;
        }

        const g = matmul(here.g, vectors, 1, n, m);
        const steps = imageStep(values, g, follow, trust);
        const step = matmul(vectors, steps, n, m, 1);
        const length = Math.sqrt(dot(step, step));
        const next = await move(step);
        const expected = steps.reduce((sum, s, k) => sum + s * (g[k] + values[k] * s / 2), 0);
        const ratio = (next.energy - here.energy) / expected;
        const between = ([low, high]) => ratio > low && ratio < high;
        const good = Math.abs(expected) < 1e-6 || between(TRUSTED);
        if (!good) trust = Math.max(length / 2, 0.03);
        else if (length > 0.9 * trust && between(CLOSE)) trust = Math.min(1.5 * trust, longest);
        updateBofill(H, step, next.g.map((v, i) => v - here.g[i]));
        here = next;
        exact = null;
        age++;
        if (!good || age >= LIFETIME) {
            // Go on with the updated matrix if the response of the orbitals does not converge
            await differentiate().catch(() => {});
        }
    }
}

// The step along each eigenvector of the Hessian, for its curvatures and the gradient along
// them, that goes up along one, or none, and down along the others, and is no longer than trust
function imageStep(values, gradient, up, trust) {
    const [curvature, slope] = [values, gradient].map(list => Array.from(list, (v, k) => (k === up ? -v : v)));
    // Symmetry can forbid a direction: then there is no force along it, and no step
    const allowed = slope.map((v, k) => k === up || Math.abs(v) > 1e-7);
    const step = shift => slope.map((v, k) => (allowed[k] ? -v / (curvature[k] + shift) : 0));
    const size = shift => Math.hypot(...step(shift));
    const lowest = Math.min(...curvature.filter((_, k) => allowed[k]));
    if (lowest > 1e-4 && size(0) <= trust) return Float64Array.from(step(0));
    // The size falls with the shift: find where it is trust
    let low = Math.max(0, -lowest);
    let high = low + 1;
    while (size(high) > trust) high = low + 2 * (high - low);
    for (let i = 0; i < 60; i++) {
        const middle = (low + high) / 2;
        if (size(middle) > trust) low = middle;
        else high = middle;
    }
    return Float64Array.from(step(high));
}

// Change H so that H s is the change y of the gradient. Unlike BFGS, this leaves room for
// negative curvatures.
export function updateBofill(H, s, y) {
    const n = s.length;
    const error = matmul(H, s, n, n, 1).map((v, i) => y[i] - v);
    const [ss, ee, se] = [dot(s, s), dot(error, error), dot(s, error)];
    if (ee < 1e-20) return;
    const phi = 1 - se * se / (ss * ee);                // share of the update of Powell, the rest is that of Murtagh and Sargent
    if (Math.abs(se) > 1e-12) axpy((1 - phi) / se, matmul(error, error, n, 1, n), H);
    axpy(phi / ss, matmul(error, s, n, 1, n), H);
    axpy(phi / ss, matmul(s, error, n, 1, n), H);
    axpy(-phi * se / ss ** 2, matmul(s, s, n, 1, n), H);
}
