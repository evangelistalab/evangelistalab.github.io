// The angular part of effective core potentials (the local part is done with the
// nuclear attraction):
//
//   Σ_C Σ_l U_l(r_C) Σ_m |lm⟩⟨lm|
//
// with projectors onto spherical harmonics around the atom C. The projection of
// every basis function is a surface integral, done numerically at each radius.
// Around C, a function on another atom depends on the angle φ about the line
// between the two only as a low-order polynomial, so a few points in φ are exact;
// in cos θ and in r it may be sharply peaked towards the other atom, so the
// points crowd there.

import { axpy, dot, matmul, part } from './linalg.js';
import { kernels, alloc64, put64, put32, f64, scoped } from './native.js';
import { between, cross, norm, normalTo, position, times } from './vectors.js';

// Gauss–Legendre points and weights on [−1, 1]
function gauss(n) {
    const out = [];
    for (let i = 0; i < n; i++) {
        let x = Math.cos(Math.PI * (i + 0.75) / (n + 0.5));
        let d;
        for (let it = 0; it < 50; it++) {
            let [p0, p1] = [1, x];
            for (let k = 2; k <= n; k++) [p0, p1] = [p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k];
            d = n * (x * p1 - p0) / (x * x - 1);
            const step = p1 / d;
            x -= step;
            if (Math.abs(step) < 1e-15) break;
        }
        out.push([x, 2 / ((1 - x * x) * d * d)]);
    }
    return out;
}
const GAUSS = gauss(8);

// Composite rule over the panels between increasing edges
const panels = edges => edges.slice(1).flatMap((b, k) => {
    const a = edges[k];
    return GAUSS.map(([x, w]) => [(a + b) / 2 + (b - a) / 2 * x, w * (b - a) / 2]);
});

// For each atom c with a core potential, calls use(projections, count, weights, c):
// projections has a row per basis function of a_k = ⟨lm|χ⟩ at the radii, weights
// r² w U_l for each column k. Derivatives up to the given order follow, as more
// blocks of rows; or, with moments, the projections of x χ, y χ and z χ.
function project(atoms, basis, set, order, use, { moments = false } = {}) {
    atoms.forEach((C, c) => {
        const potentials = set[C.symbol].ecp?.semilocal;
        if (!potentials || C.ghost) return;
        const smallest = Math.min(...potentials.flatMap(([, terms]) => terms.map(([e]) => e)));
        const range = Math.sqrt(36 / smallest);
        // Radii: dense near C and around the distance to each neighbor
        const edges = new Set([0, 0.05, 0.12, 0.25, 0.45, 0.7, 1, 1.4, 1.9, 2.5, 3.2, 4, 5, 6, range].filter(r => r <= range));
        // Small cores leave very compact functions on C: go down to their size
        const tightest = Math.max(...basis.groups.filter(g => g.atom === c).flatMap(g => g.exps));
        for (let r = 0.05 / 2.5; r > 0.4 / Math.sqrt(tightest); r /= 2.5) edges.add(r);
        for (const A of atoms) {
            const d = norm(between(A, C));
            if (d < 0.1) continue;
            for (const s of [-0.5, -0.2, -0.06, 0, 0.06, 0.2, 0.5]) if (d + s < range && d + s > 0) edges.add(d + s);
        }
        const radii = panels([...edges].sort((a, b) => a - b));
        const nr = radii.length;
        const top = Math.max(...potentials.map(p => p[0]));
        const nlm = (top + 1) ** 2;
        const quantities = moments ? 4 : [1, 4, 10][order];
        const out = new Float64Array(quantities * basis.n * nr * nlm);

        atoms.forEach((A, a) => {
            const list = basis.groups.map((g, k) => k).filter(k => basis.groups[k].atom === a);
            const nf = list.reduce((s, k) => s + basis.groups[k].size, 0);
            const start = basis.groups[list[0]].start;
            const D = between(A, C);
            const same = norm(D) < 1e-8;
            const e3 = same ? [0, 0, 1] : times(D, 1 / norm(D));
            const e1 = normalTo(e3);
            const e2 = cross(e3, e1);
            const cosines = panels(same ? [-1, 1] : [2, 1, 0.4, 0.12, 0.03, 0.006, 0.0008, 0].map(x => 1 - x));
            const nphi = top + Math.max(...list.map(k => basis.groups[k].l)) + (moments ? 1 : order) + 1;
            const sphere = cosines.flatMap(([ct, w]) => Array.from({ length: nphi }, (_, k) => {
                const st = Math.sqrt(Math.max(0, 1 - ct * ct));
                const phi = 2 * Math.PI * k / nphi;
                const [u, v] = [st * Math.cos(phi), st * Math.sin(phi)];
                return [0, 1, 2].map(q => u * e1[q] + v * e2[q] + ct * e3[q]).concat(w * 2 * Math.PI / nphi);
            }));
            const ns = sphere.length;
            scoped(() => {
                const Y = put64(harmonics(sphere, top));                    // ns × nlm, with weights
                const [x, y, z] = [0, 1, 2].map(q => alloc64(ns));
                const phi = alloc64(quantities * nf * ns);
                const result = alloc64(nf * nlm);
                const groups = put32(list);
                radii.forEach(([r], k) => {
                    [x, y, z].forEach((at, q) => {
                        const o = [C.x, C.y, C.z][q];
                        const view = f64(at, ns);
                        for (let i = 0; i < ns; i++) view[i] = o + r * sphere[i][q];
                    });
                    kernels.evaluate(list.length, groups, ns, x, y, z, order, phi, nf * ns);
                    if (moments) [x, y, z].forEach((at, q) => {
                        const [values, r, to] = [f64(phi, nf * ns), f64(at, ns), f64(phi + 8 * (q + 1) * nf * ns, nf * ns)];
                        for (let i = 0; i < nf * ns; i++) to[i] = r[i % ns] * values[i];
                    });
                    for (let q = 0; q < quantities; q++) {
                        f64(result, nf * nlm).fill(0);
                        kernels.gemm(nf, ns, nlm, 1, phi + 8 * q * nf * ns, ns, 1, Y, nlm, 1, result, nlm);
                        const a1 = f64(result, nf * nlm);
                        for (let f = 0; f < nf; f++) {
                            out.set(a1.subarray(f * nlm, (f + 1) * nlm), ((q * basis.n + start + f) * nr + k) * nlm);
                        }
                    }
                });
            });
        });

        const weights = new Float64Array(nr * nlm);
        for (const [l, terms] of potentials) {
            radii.forEach(([r, w], k) => {
                const u = terms.reduce((s, [e, coef]) => s + coef * Math.exp(-e * r * r), 0) * w * r * r;
                for (let m = l * l; m < (l + 1) ** 2; m++) weights[k * nlm + m] = u;
            });
        }
        use(out, nr * nlm, weights, c);
    });
}

// Orthonormal functions on the sphere up to degree top at each point, times its
// weight: products of Legendre functions and cos mφ, sin mφ
function harmonics(points, top) {
    const nlm = (top + 1) ** 2;
    const out = new Float64Array(points.length * nlm);
    points.forEach(([x, y, z, w], i) => {
        let [re, im, pmm] = [1, 0, 1 / Math.sqrt(4 * Math.PI)];     // (x + iy)^m, and P_mm / sin^m
        for (let m = 0; m <= top; m++) {
            let [p0, p1] = [0, pmm];
            for (let l = m; l <= top; l++) {
                const s = m ? Math.SQRT2 : 1;
                out[i * nlm + l * l + (m ? 2 * m - 1 : 0)] = w * s * p1 * re;
                if (m) out[i * nlm + l * l + 2 * m] = w * s * p1 * im;
                const a = Math.sqrt((4 * (l + 1) ** 2 - 1) / ((l + 1) ** 2 - m * m));
                const b = l > m ? Math.sqrt((l * l - m * m) / (4 * l * l - 1)) : 0;
                [p0, p1] = [p1, a * (z * p1 - b * p0)];
            }
            [re, im] = [re * x - im * y, re * y + im * x];
            pmm *= Math.sqrt((2 * m + 3) / (2 * m + 2));
        }
    });
    return out;
}

// Add the potential matrix to V (n × n)
export function addProjectors(atoms, basis, set, V) {
    const { n } = basis;
    project(atoms, basis, set, 0, (P, nk, w) => {
        axpy(1, matmul(P, P.map((x, i) => x * w[i % nk]), n, nk, n, { tb: true }), V);
    });
}

// Add what a core potential V does to the velocity of the electrons: [r, V] to the matrices
// of ∇, and C × [r, V] for the potential of atom C to those of r × ∇, for x, y and z of both
export function addProjectorVelocity(atoms, basis, set, Ms) {
    const { n } = basis;
    project(atoms, basis, set, 0, (P, nk, w, c) => {
        const wP = part(P, 0, n * nk).map((x, i) => x * w[i % nk]);
        const N = [1, 2, 3].map(q => matmul(part(P, q, n * nk), wP, n, nk, n, { tb: true }));
        for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
            const change = N.map(M => M[i * n + j] - M[j * n + i]);
            [...change, ...cross(position(atoms[c]), change)].forEach((v, q) => { Ms[q][i * n + j] += v; });
        }
    }, { moments: true });
}

// Add the derivatives by a magnetic field along x, y and z (see magnetic.js) to the
// antisymmetric matrices Hs. The potential of atom C has a phase as its functions do, so
//   V'_μν = ½ [⟨(A − C) × r χ_μ| V |χ_ν⟩ − ⟨χ_μ| V |(B − C) × r χ_ν⟩].
export function addProjectorMoments(atoms, basis, set, Hs) {
    const { n, atomOf } = basis;
    project(atoms, basis, set, 0, (P, nk, w, c) => {
        const wP = part(P, 0, n * nk).map((x, i) => x * w[i % nk]);
        const N = [1, 2, 3].map(q => matmul(part(P, q, n * nk), wP, n, nk, n, { tb: true }));
        const from = Array.from(atomOf, A => between(atoms[A], atoms[c]));
        for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
            const left = cross(from[i], N.map(M => M[i * n + j]));
            const right = cross(from[j], N.map(M => M[j * n + i]));
            Hs.forEach((H, q) => { H[i * n + j] += (left[q] - right[q]) / 2; });
        }
    }, { moments: true });
}

// Add Σ D V' to the gradient: functions move with their atoms, and the projectors
// with C
export function addProjectorGradient(atoms, basis, set, D, grad) {
    const { n, atomOf } = basis;
    project(atoms, basis, set, 1, (P, nk, w, c) => {
        const X = matmul(D, part(P, 0, n * nk), n, n, nk).map((x, i) => x * w[i % nk]);     // D P w
        for (let q = 0; q < 3; q++) {
            for (let i = 0; i < n; i++) {
                const s = 2 * dot(part(X, i, nk), part(P, (q + 1) * n + i, nk));
                grad[3 * atomOf[i] + q] -= s;                       // d/dA = −d/dr
                grad[3 * c + q] += s;
            }
        }
    });
}

// Add the second derivatives Σ D V'' to hess (3 atoms × 3 atoms), and the first
// derivatives of V times the orbitals to FO[spin], 3 atoms × n × no
export function addProjectorHessian(atoms, basis, set, D, Os, hess, FO) {
    const { n, atomOf } = basis;
    const n3 = 3 * atoms.length;
    project(atoms, basis, set, 2, (P, nk, w, c) => {
        const [values, dx, dy, dz, ...second] = Array.from({ length: 10 }, (_, q) => part(P, q, n * nk));
        const weigh = M => M.map((x, i) => x * w[i % nk]);
        const X = weigh(matmul(D, values, n, n, nk));               // D P w
        // Moving the functions of A is − d/dr, and moving C is + d/dr
        const add = (x, y, value) => { hess[x * n3 + y] += value; };
        for (let k = 0, q = 0; k < 3; k++) {
            for (let l = k; l < 3; l++, q++) {
                for (let i = 0; i < n; i++) {
                    const v = 2 * dot(part(X, i, nk), part(second[q], i, nk));
                    const A = atomOf[i];
                    for (const [u, t] of k === l ? [[k, l]] : [[k, l], [l, k]]) {
                        add(3 * A + u, 3 * A + t, v);
                        add(3 * c + u, 3 * c + t, v);
                        add(3 * A + u, 3 * c + t, -v);
                        add(3 * c + u, 3 * A + t, -v);
                    }
                }
            }
        }
        const g = [dx, dy, dz];
        const wg = g.map(weigh);
        for (let k = 0; k < 3; k++) {
            for (let l = 0; l < 3; l++) {
                const M = matmul(wg[k], g[l], n, nk, n, { tb: true });
                for (let i = 0; i < n; i++) {
                    for (let j = 0; j < n; j++) {
                        const v = 2 * D[i * n + j] * M[i * n + j];
                        const [A, B] = [atomOf[i], atomOf[j]];
                        add(3 * A + k, 3 * B + l, v);
                        add(3 * c + k, 3 * c + l, v);
                        add(3 * A + k, 3 * c + l, -v);
                        add(3 * c + k, 3 * B + l, -v);
                    }
                }
            }
        }
        const wP = weigh(values);
        Os.forEach(({ O, no }, s) => {
            if (!no) return;
            const PO = matmul(values, O, nk, n, no, { ta: true });
            for (let q = 0; q < 3; q++) {
                const left = matmul(wg[q], PO, n, nk, no);          // ⟨∇χ| U |O⟩
                atoms.forEach((_, A) => {
                    const mine = O.map((x, i) => (atomOf[Math.floor(i / no)] === A ? x : 0));
                    const right = matmul(wP, matmul(g[q], mine, nk, n, no, { ta: true }), n, nk, no);
                    for (let i = 0; i < n * no; i++) {
                        const own = atomOf[Math.floor(i / no)] === A ? left[i] : 0;
                        FO[s][(3 * A + q) * n * no + i] -= own + right[i];
                        FO[s][(3 * c + q) * n * no + i] += own + right[i];
                    }
                });
            }
        });
    });
}
