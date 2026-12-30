// Molecular orbitals: { C, eps, m }, with coefficients in the columns of C (n × m),
// where m ≤ n if some combinations of the basis functions are left out, and
// energies eps.

import { columns, eigh, largest, matmul } from './linalg.js';
import { kernels, put64, read, scoped } from './native.js';

// Orthonormal combinations X (n × m) of the basis functions, XᵀSX = 1, leaving out
// near-dependencies
export function inverseSqrt(S, n) {
    const { values, vectors } = eigh(S, n);
    const keep = Array.from(values.keys()).filter(k => values[k] > 1e-7);
    const m = keep.length;
    const X = new Float64Array(n * m);
    keep.forEach((k, j) => { for (let i = 0; i < n; i++) X[i * m + j] = vectors[i * n + k] / Math.sqrt(values[k]); });
    return { X, n, m };
}

export function diagonalize(F, { X, n, m }) {
    const { values, vectors } = eigh(matmul(X, matmul(F, X, n, n, m), m, n, m, { ta: true }), m);
    return { eps: values, C: matmul(X, vectors, n, m, m), m };
}

// Orbitals C (n × m), such as those of a nearby geometry, made orthonormal again: C L⁻ᵀ
// with L Lᵀ = Cᵀ S C. Each one only mixes with those before it, so the occupied ones
// stay occupied. Null if they have become dependent.
export function reorthonormalize(C, S, n, m = n) {
    return scoped(() => {
        const M = put64(matmul(C, matmul(S, C, n, n, m), m, n, m, { ta: true }));
        if (!kernels.cholesky(m, M)) return null;
        const c = put64(C);
        kernels.forward(n, m, M, c);
        return read(c, n * m);
    });
}

const MIN_GAP = 0.15;                   // Eh, for rotating orbitals

// Rotate the orbitals, of which no are occupied, until the occupied ones span an
// invariant space of a new Fock matrix F, with elements between occupied and
// virtual orbitals below a tolerance. This takes a few small matrix products, much
// less than a diagonalization. The virtual orbitals only stay approximate
// eigenvectors, and may no longer be the ones above the occupied in energy, so
// diagonalize at the end. Returns null if this does not converge, or if the gap is
// so small that the occupations may still change.
export function rotateOrbitals({ C, eps, m }, F, n, no, tolerance) {
    const nv = m - no;
    if (!no || !nv) return null;
    let previous = Infinity;
    for (let it = 0; it < 8; it++) {
        const O = columns(C, n, m, 0, no);
        const f = matmul(C, matmul(F, O, n, n, no), m, n, no, { ta: true });    // Cᵀ F O
        // Orbitals that diagonalize the occupied block, U, and f in terms of them
        const { values, vectors: U } = eigh(f.subarray(0, no * no), no);
        const Z = matmul(f.subarray(no * no), U, nv, no, no);
        const error = largest(Z);
        if (error < tolerance) return { C, eps, m };
        if (error > 0.7 * previous) return null;
        previous = error;
        // First-order mixing Z of virtual a into occupied i
        for (let a = 0; a < nv; a++) {
            for (let i = 0; i < no; i++) {
                const gap = eps[no + a] - values[i];
                if (gap < MIN_GAP) return null;
                Z[a * no + i] /= -gap;
            }
        }
        // Exactly unitary rotation: occupied (O + V Z) (1 + ZᵀZ)^−½ and virtual
        // (V − O Zᵀ) (1 + Z Zᵀ)^−½, from the eigenvectors W and values s of ZᵀZ
        const ZZ = matmul(Z, Z, no, nv, no, { ta: true });
        const { values: s, vectors: W } = eigh(ZZ, no);
        if (s[no - 1] > 0.3) return null;
        const scaled = h => matmul(W.map((w, k) => w * h(Math.max(s[k % no], 0))), W, no, no, no, { tb: true });    // W h(s) Wᵀ
        const V = columns(C, n, m, no, m);
        const old = matmul(O, U, n, no, no);
        const mixed = matmul(V, Z, n, nv, no);
        for (let k = 0; k < mixed.length; k++) mixed[k] += old[k];
        const newO = matmul(mixed, scaled(x => 1 / Math.sqrt(1 + x)), n, no, no);
        // (V − O Zᵀ)(1 + Z k Zᵀ), with k = ((1 + s)^−½ − 1) / s, adds R Zᵀ to V, where
        // R = −O + (V Z − O ZᵀZ) k. Here V Z = mixed − O.
        const inner = matmul(old, ZZ, n, no, no);
        for (let k = 0; k < inner.length; k++) inner[k] = mixed[k] - old[k] - inner[k];
        const R = matmul(inner, scaled(x => -1 / (1 + x + Math.sqrt(1 + x))), n, no, no);
        for (let k = 0; k < R.length; k++) R[k] -= old[k];
        const change = matmul(R, Z, n, no, nv, { tb: true });
        const next = new Float64Array(n * m);
        for (let k = 0; k < n; k++) {
            next.set(newO.subarray(k * no, (k + 1) * no), k * m);
            for (let a = 0; a < nv; a++) next[k * m + no + a] = V[k * nv + a] + change[k * nv + a];
        }
        eps = eps.slice();
        eps.set(values);
        C = next;
    }
    return null;
}
