// Dense linear algebra on flat Float64Arrays that hold matrices by rows, mostly by
// the WebAssembly kernels. n is the number of basis functions, and packed matrices
// hold the products μ ≥ ν, at μ(μ + 1)/2 + ν.

import { kernels, put64, zeros64, alloc64, read, scoped } from './native.js';

export function dot(x, y) {
    let s = 0;
    for (let k = 0; k < x.length; k++) s += x[k] * y[k];
    return s;
}

// y += a x
export function axpy(a, x, y) {
    for (let k = 0; k < x.length; k++) y[k] += a * x[k];
}

// The largest size of a number in x, or NaN if one of them is that
export function largest(x) {
    let m = 0;
    for (let k = 0; k < x.length; k++) {
        const size = Math.abs(x[k]);
        if (Number.isNaN(size)) return size;
        if (size > m) m = size;
    }
    return m;
}

// Are some arrays the same as others, up to a part of the largest number in these?
export function agree(found, right, part) {
    const most = part * Math.max(...right.map(largest));
    return right.every((its, i) => its.every((x, k) => Math.abs(x - found[i][k]) <= most));
}

// Sum of arrays, in place of the first
export function total(Ms) {
    // Some numbers at a time, which stay in the cache
    const [out, ...others] = Ms;
    for (let from = 0; from < out.length; from += 2048) {
        const to = Math.min(from + 2048, out.length);
        for (const M of others) for (let k = from; k < to; k++) out[k] += M[k];
    }
    return out;
}

// Part number i of an array of parts of a given size, such as a row of a matrix
export const part = (M, i, size) => M.subarray(i * size, (i + 1) * size);

// One array of several, one after the other
export function stack(parts) {
    const out = new Float64Array(parts.reduce((sum, p) => sum + p.length, 0));
    let at = 0;
    for (const p of parts) {
        out.set(p, at);
        at += p.length;
    }
    return out;
}

// Copy of some columns of M (n × m)
export function columns(M, n, m, from, to) {
    const out = new Float64Array(n * (to - from));
    for (let i = 0; i < n; i++) out.set(M.subarray(i * m + from, i * m + to), i * (to - from));
    return out;
}

// C = A B, with A (n × m) and B (m × p), or their transposes stored as (m × n)
// and (p × m)
export function matmul(A, B, n, m, p, { ta = false, tb = false } = {}) {
    if (!n || !m || !p) return new Float64Array(n * p);
    return scoped(() => {
        const [a, b, c] = [put64(A), put64(B), zeros64(n * p)];
        kernels.gemm(n, m, p, 1, a, ta ? 1 : m, ta ? n : 1, b, tb ? 1 : p, tb ? m : 1, c, p);
        return read(c, n * p);
    });
}

// O Oᵀ for O (n × no)
export const density = (O, n, no) => matmul(O, O, n, no, n, { tb: true });

export function transpose(A, n, m) {
    const T = new Float64Array(n * m);
    for (let i = 0; i < n; i++) for (let j = 0; j < m; j++) T[j * n + i] = A[i * m + j];
    return T;
}

// Eigenvalues (ascending) and eigenvectors (columns) of a symmetric matrix
export function eigh(A, n) {
    return scoped(() => {
        const [v, d] = [put64(A), alloc64(n)];
        kernels.eigh(n, v, d);
        return { values: read(d, n), vectors: transpose(read(v, n * n), n, n) };
    });
}

// A density as a packed matrix, where a product counts for both sides of the
// diagonal
export function packDensity(D, n) {
    const out = new Float64Array(n * (n + 1) / 2);
    for (let i = 0, k = 0; i < n; i++) for (let j = 0; j <= i; j++) out[k++] = (i === j ? 1 : 2) * D[i * n + j];
    return out;
}

export function unpack(packed, n) {
    const out = new Float64Array(n * n);
    for (let i = 0, k = 0; i < n; i++) for (let j = 0; j <= i; j++) out[i * n + j] = out[j * n + i] = packed[k++];
    return out;
}

// Symmetric matrices, one after the other, from parts of their lower triangles; or
// antisymmetric ones, with sign −1
export function fromTriangles(parts, n, sign = 1) {
    const sum = total(parts);
    return Array.from({ length: sum.length / (n * n) }, (_, q) => {
        const M = part(sum, q, n * n);
        for (let i = 0; i < n; i++) for (let j = 0; j < i; j++) M[j * n + i] = sign * M[i * n + j];
        return M;
    });
}

// Gaussian elimination on an augmented matrix, an array of rows; null if singular
export function solve(A) {
    const n = A.length;
    for (let i = 0; i < n; i++) {
        let p = i;
        for (let r = i + 1; r < n; r++) if (Math.abs(A[r][i]) > Math.abs(A[p][i])) p = r;
        if (Math.abs(A[p][i]) < 1e-14) return null;
        [A[i], A[p]] = [A[p], A[i]];
        for (let r = 0; r < n; r++) {
            if (r === i) continue;
            const f = A[r][i] / A[i][i];
            for (let c = i; c <= n; c++) A[r][c] -= f * A[i][c];
        }
    }
    return A.map((row, i) => row[n] / row[i]);
}
