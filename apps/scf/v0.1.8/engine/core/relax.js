// Minimization of an energy whose second derivatives are about those of a force field: a quasi-Newton
// method that starts from these, and gets new ones every few steps. In Cartesian coordinates, a
// plain one takes many more steps along the soft turns around bonds. All in atomic units.

const EVERY = 4;                        // steps with the same second derivatives
const SHIFT = 5e-4;                     // added to them, for the motions that cost nothing
const TRUST = { start: 0.4, most: 1, least: 0.01 };     // largest change of a coordinate in a step

const dot = (a, b) => {
    let sum = 0;
    for (let i = 0; i < a.length; i++) sum += a[i] * b[i];
    return sum;
};
const largest = v => v.reduce((m, x) => Math.max(m, Math.abs(x)), 0);

// The product with the inverse of H + shift, with a shift that is large enough to make it positive
function inverse(H, n) {
    for (let shift = SHIFT; ; shift *= 2.5) {
        const L = factor(H, n, shift);
        if (L) return v => backwards(L, v, n);
    }
}

// L with L Lᵀ = H + shift, or null if that is not positive
function factor(H, n, shift) {
    const L = Float64Array.from(H);
    for (let j = 0; j < n; j++) {
        let d = L[j * n + j] + shift;
        for (let k = 0; k < j; k++) d -= L[j * n + k] ** 2;
        if (!(d > 1e-4)) return null;
        L[j * n + j] = d = Math.sqrt(d);
        for (let i = j + 1; i < n; i++) {
            let v = L[i * n + j];
            for (let k = 0; k < j; k++) v -= L[i * n + k] * L[j * n + k];
            L[i * n + j] = v / d;
        }
    }
    return L;
}

// The solution y of L Lᵀ y = v
function backwards(L, v, n) {
    const y = v.slice();
    for (let i = 0; i < n; i++) {
        for (let k = 0; k < i; k++) y[i] -= L[i * n + k] * y[k];
        y[i] /= L[i * n + i];
    }
    for (let i = n - 1; i >= 0; i--) {
        y[i] /= L[i * n + i];
        for (let k = 0; k < i; k++) y[k] -= L[i * n + k] * y[i];
    }
    return y;
}

// evaluate(x) returns { energy, gradient }, and hessian(x) about its second derivatives. It ends when
// a step would win less energy than gain, and the largest force is below force. Returns { x, energy, done }
export function relax(evaluate, hessian, x, { gain, force, steps = 200 }) {
    const n = x.length;
    let { energy, gradient } = evaluate(x);
    let pairs = [];                     // changes of the positions and gradients
    let trust = TRUST.start;
    let solve = null;
    const step = () => {
        const d = gradient.slice();
        const parts = pairs.map(() => 0);
        for (let i = pairs.length - 1; i >= 0; i--) {
            const { s, y, scale } = pairs[i];
            parts[i] = scale * dot(s, d);
            for (let q = 0; q < n; q++) d[q] -= parts[i] * y[q];
        }
        const out = solve(d);
        pairs.forEach(({ s, y, scale }, i) => {
            const b = parts[i] - scale * dot(y, out);
            for (let q = 0; q < n; q++) out[q] += b * s[q];
        });
        return out;
    };
    for (let k = 0; k < steps; k++) {
        if (k % EVERY === 0) {
            solve = inverse(hessian(x), n);
            pairs = pairs.slice(-EVERY);
        }
        let move = step();
        if (dot(move, gradient) <= 0) {
            pairs = [];
            move = step();
        }
        const win = dot(move, gradient) / 2;
        if (win < gain && largest(gradient) < force) return { x, energy, done: true };
        const size = largest(move);
        const part = Math.min(1, trust / size);
        const next = x.map((v, q) => v - part * move[q]);
        const now = evaluate(next);
        // Compare with the energy that this step should win
        const ratio = (energy - now.energy) / (win * part * (2 - part));
        if (ratio < 0.25) trust = Math.max(TRUST.least, 0.4 * Math.min(trust, part * size));
        else if (ratio > 0.7 && part < 1) trust = Math.min(TRUST.most, 1.6 * trust);
        const [s, y] = [next.map((v, q) => v - x[q]), now.gradient.map((v, q) => v - gradient[q])];
        const curvature = dot(s, y);
        if (curvature > 1e-10) pairs.push({ s, y, scale: 1 / curvature });
        if (now.energy <= energy + 1e-8) [x, energy, gradient] = [next, now.energy, now.gradient];
        else if (part * size < TRUST.least) return { x, energy, done: win < 10 * gain };       // numerical noise
    }
    return { x, energy, done: false };
}
