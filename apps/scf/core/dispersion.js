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

import { openFile, remember } from './files.js';
import { matmul } from './linalg.js';
import { BOHR } from './units.js';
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

// atoms: { symbol, x, y, z } in bohr; parameters: { s8, a1, a2 }. Returns { energy, gradient,
// hessian }, in Eh and bohr: a number, 3 atoms, and 3 atoms × 3 atoms numbers.
export async function dispersion(atoms, { s8, a1, a2 }) {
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
        const { i, j, r, axis, f } = pair;
        const both = byNumber[i] + byNumber[j];
        const slope = pair.slope + both * f[1];
        const curvature = pair.curvature + both * f[2];
        spread(gradient, 0, pair, slope);
        for (let p = 0; p < 3; p++) {
            for (let q = 0; q < 3; q++) {
                const along = axis[p] * axis[q];
                const x = curvature * along + slope / r * ((p === q ? 1 : 0) - along);
                for (const [k, l, sign] of [[i, i, 1], [j, j, 1], [i, j, -1], [j, i, -1]]) hessian[(3 * k + p) * n3 + 3 * l + q] += sign * x;
            }
        }
    }
    return { energy, gradient, hessian };
}
