// The attraction between electrons that move together at a distance, which the methods here
// miss or have only at short range: the D3 correction of Grimme, Antony, Ehrlich and Krieg
// (J. Chem. Phys. 132, 154104) with the damping of Becke and Johnson (Grimme, Ehrlich and
// Goerigk, J. Comput. Chem. 32, 1456), without the term for three atoms. For atoms i, j at a
// distance r,
//
//   E = −Σ_{i<j} C_ij g(r),   g = 1/(r⁶ + R⁶) + 3 s8 Q_i Q_j / (r⁸ + R⁸),   R = a1 (3 Q_i Q_j)^½ + a2,
//
// with s8, a1 and a2 of the method. C_ij is a mean of those of molecules in which i and j
// have known coordination numbers, weighted by how close these are to the ones here,
//
//   N_i = Σ_j f(r),   f = 1/(1 + exp(−16 (4/3 (ρ_i + ρ_j)/r − 1))),
//
// for the covalent radii ρ.
//
// ωB97X-D has a simpler one (Chai and Head-Gordon, Phys. Chem. Chem. Phys. 10, 6615), with
// constants for each element from D2 (Grimme, J. Comput. Chem. 27, 1787):
//
//   E = −Σ_{i<j} (C_i C_j)^½ r⁻⁶ / (1 + 6 (r/R)⁻¹²),   R = R_i + R_j.

import { ELEMENTS } from './elements.js';
import { Failure } from './errors.js';
import { openFile, remember } from './files.js';
import { matmul } from './linalg.js';
import { BOHR, KJ } from './units.js';
import { between, norm, times } from './vectors.js';

// elements: symbol → [ρ in Å, ⟨r⁴⟩/⟨r²⟩ in bohr², coordination numbers of the references];
// c6: for each reference, those with itself and all before
const loadTable = remember(async name => {
    const { elements, c6 } = await (await openFile(`../basis/${name}.json`)).json();
    let start = 0;
    for (const [symbol, [radius, ratio, numbers]] of Object.entries(elements)) {
        elements[symbol] = { radius: radius / BOHR, ratio, numbers, start };
        start += numbers.length;
    }
    return { elements, c6 };
});

// From H to Xe, C in J nm⁶/mol and R in Å
const D2 = {
    H: [0.14, 1.001], He: [0.08, 1.012],
    Li: [1.61, 0.825], Be: [1.61, 1.408], B: [3.13, 1.485], C: [1.75, 1.452], N: [1.23, 1.397], O: [0.70, 1.342], F: [0.75, 1.287], Ne: [0.63, 1.243],
    Na: [5.71, 1.144], Mg: [5.71, 1.364], Al: [10.79, 1.639], Si: [9.23, 1.716], P: [7.84, 1.705], S: [5.57, 1.683], Cl: [5.07, 1.639], Ar: [4.61, 1.595],
    K: [10.80, 1.485], Ca: [10.80, 1.474], Ga: [16.99, 1.650], Ge: [17.10, 1.727], As: [16.37, 1.760], Se: [12.64, 1.771], Br: [12.47, 1.749], Kr: [12.01, 1.727],
    Rb: [24.67, 1.628], Sr: [24.67, 1.606], In: [37.32, 1.672], Sn: [38.71, 1.804], Sb: [38.44, 1.881], Te: [31.74, 1.892], I: [31.50, 1.892], Xe: [29.99, 1.881],
};
for (const symbol of ELEMENTS.slice(20, 30)) D2[symbol] = [10.80, 1.562];
for (const symbol of ELEMENTS.slice(38, 48)) D2[symbol] = [24.67, 1.639];

// Weights of the references with coordination numbers Ns for an atom with N, and their
// first and second derivatives by N
function weigh(Ns, N) {
    const exponents = Ns.map(k => -4 * (N - k) ** 2);
    const top = Math.max(...exponents);             // at least one weight must not vanish
    const parts = exponents.map(e => Math.exp(e - top));
    const sum = parts.reduce((a, b) => a + b);
    const w = parts.map(p => p / sum);
    const mean = of => w.reduce((s, x, a) => s + x * of[a], 0);
    const slopes = Ns.map(k => -8 * (N - k));
    const slope = mean(slopes);
    const offset = slopes.map(s => s - slope);
    const spread = mean(offset.map(o => o * o));
    return [w, w.map((x, a) => x * offset[a]), w.map((x, a) => x * (offset[a] ** 2 - spread))];
}

// Counting function f of a pair at a distance r with the sum R of the scaled radii, and its
// derivatives
function count(r, R) {
    const f = 1 / (1 + Math.exp(-16 * (R / r - 1)));
    const k = 16 * R / r ** 2;
    const slope = -k * f * (1 - f);
    return [f, slope, slope * (-2 / r - k * (1 - 2 * f))];
}

// 1/(rⁿ + Rⁿ) and its derivatives
function damped(n, r, R) {
    const h = 1 / (r ** n + R ** n);
    return [h, -n * r ** (n - 1) * h ** 2, -n * (n - 1) * r ** (n - 2) * h ** 2 + 2 * n ** 2 * r ** (2 * n - 2) * h ** 3];
}

// Add to a gradient and a Hessian the derivatives, slope and curvature, of a function
// of the distance r between atoms i and j along the unit vector axis
function addPair({ i, j, r, axis }, slope, curvature, gradient, hessian) {
    const n3 = gradient.length;
    axis.forEach((u, p) => {
        gradient[3 * i + p] += slope * u;
        gradient[3 * j + p] -= slope * u;
        axis.forEach((v, q) => {
            const x = curvature * u * v + slope / r * ((p === q ? 1 : 0) - u * v);
            for (const [k, l, sign] of [[i, i, 1], [j, j, 1], [i, j, -1], [j, i, -1]]) hessian[(3 * k + p) * n3 + 3 * l + q] += sign * x;
        });
    });
}

// The dispersion correction of a method, or null if there is none. atoms: { symbol, x, y, z }
// in bohr; optional: add one that is not part of the method. Returns { energy, gradient,
// hessian }, in Eh and bohr: a number, 3 atoms, and 3 atoms × 3 atoms numbers.
export async function dispersion(atoms, method, optional) {
    const { d2, d3 } = method;
    checkDispersion(atoms, method);
    if (d2) return dispersionD2(atoms);
    return optional && d3 ? dispersionD3(atoms, d3) : null;
}

// Complain about an element that the correction of a method lacks
export function checkDispersion(atoms, { d2 }) {
    const missing = d2 && atoms.find(({ symbol }) => !D2[symbol]);
    if (missing) throw new Failure('unsupported-element', `The dispersion energy of this method has no constants for ${missing.symbol}, only for elements up to Xe.`);
}

function dispersionD2(atoms) {
    const n3 = 3 * atoms.length;
    const [gradient, hessian] = [new Float64Array(n3), new Float64Array(n3 * n3)];
    let energy = 0;
    const constants = atoms.map(({ symbol }) => D2[symbol]);
    for (let i = 0; i < atoms.length; i++) for (let j = 0; j < i; j++) {
        const d = between(atoms[i], atoms[j]);
        const r = norm(d);
        const C = Math.sqrt(constants[i][0] * constants[j][0]) / (KJ * 1000) * (10 / BOHR) ** 6;
        const R = (constants[i][1] + constants[j][1]) / BOHR;
        // r⁻⁶/(1 + 6 R¹²/r¹²) = r⁶/(r¹² + 6 R¹²)
        const h = 1 / (r ** 12 + 6 * R ** 12);
        const slope = 6 * r ** 5 * h - 12 * r ** 17 * h ** 2;
        const curvature = 30 * r ** 4 * h - 276 * r ** 16 * h ** 2 + 288 * r ** 28 * h ** 3;
        energy -= C * r ** 6 * h;
        addPair({ i, j, r, axis: times(d, 1 / r) }, -C * slope, -C * curvature, gradient, hessian);
    }
    return { energy, gradient, hessian };
}

async function dispersionD3(atoms, { s8, a1, a2 }) {
    const { elements, c6 } = await loadTable('d3');
    const n = atoms.length;
    const n3 = 3 * n;
    const kinds = atoms.map(({ symbol }) => elements[symbol]);
    const Q = atoms.map(({ Z }, i) => Math.sqrt(0.5 * kinds[i].ratio * Math.sqrt(Z)));

    const pairs = [];
    const numbers = new Float64Array(n);
    for (let i = 0; i < n; i++) {
        for (let j = 0; j < i; j++) {
            const d = between(atoms[i], atoms[j]);
            const r = norm(d);
            const f = count(r, 4 / 3 * (kinds[i].radius + kinds[j].radius));
            numbers[i] += f[0];
            numbers[j] += f[0];
            pairs.push({ i, j, r, axis: times(d, 1 / r), f });
        }
    }
    const weights = atoms.map((_, i) => weigh(kinds[i].numbers, numbers[i]));

    // Derivatives of the energy by the coordination numbers, first and second; and for each
    // atom i the gradients of N_i, and of −Σ_j ∂C_ij/∂N_i g(r) at fixed numbers
    let energy = 0;
    const byNumber = new Float64Array(n);
    const byNumbers = new Float64Array(n * n);
    const [numberSlopes, mixed] = [new Float64Array(n * n3), new Float64Array(n * n3)];
    const spread = (M, row, { i, j, axis }, x) => axis.forEach((u, q) => {
        M[row * n3 + 3 * i + q] += x * u;
        M[row * n3 + 3 * j + q] -= x * u;
    });
    for (const pair of pairs) {
        const { i, j, r, f } = pair;
        const [a, b] = [kinds[i], kinds[j]];
        // Derivatives of C_ij, p times by N_i and q times by N_j
        const C = (p, q) => weights[i][p].reduce((sum, x, k) => sum + x * weights[j][q].reduce((s, y, l) => {
            const [big, small] = [a.start + k, b.start + l].sort((u, v) => v - u);
            return s + y * c6[big][small];
        }, 0), 0);
        const ratio = 3 * Q[i] * Q[j];
        const R = a1 * Math.sqrt(ratio) + a2;
        const [six, eight] = [6, 8].map(m => damped(m, r, R));
        const g = six.map((x, k) => x + s8 * ratio * eight[k]);
        const [c, ci, cj] = [C(0, 0), C(1, 0), C(0, 1)];
        energy -= c * g[0];
        byNumber[i] -= ci * g[0];
        byNumber[j] -= cj * g[0];
        byNumbers[i * n + i] -= C(2, 0) * g[0];
        byNumbers[j * n + j] -= C(0, 2) * g[0];
        byNumbers[i * n + j] = byNumbers[j * n + i] = -C(1, 1) * g[0];
        spread(numberSlopes, i, pair, f[1]);
        spread(numberSlopes, j, pair, f[1]);
        spread(mixed, i, pair, -ci * g[1]);
        spread(mixed, j, pair, -cj * g[1]);
        pair.slope = -c * g[1];
        pair.curvature = -c * g[2];
    }

    const gradient = new Float64Array(n3);
    const hessian = matmul(numberSlopes, matmul(byNumbers, numberSlopes, n, n, n3), n3, n, n3, { ta: true });
    const half = matmul(mixed, numberSlopes, n3, n, n3, { ta: true });
    for (let x = 0; x < n3; x++) for (let y = 0; y < n3; y++) hessian[x * n3 + y] += half[x * n3 + y] + half[y * n3 + x];
    for (const pair of pairs) {
        const { i, j, f } = pair;
        const both = byNumber[i] + byNumber[j];
        addPair(pair, pair.slope + both * f[1], pair.curvature + both * f[2], gradient, hessian);
    }
    return { energy, gradient, hessian };
}
