// The small space in which the lowest eigenvectors of a large matrix are found
// (Davidson). It grows by the errors of the current ones, until these are small.

import { axpy, columns, dot, eigh, matmul, part, stack } from './linalg.js';
import { inverseSqrt } from './orbitals.js';

const ZERO = 1e-6;                      // Eh², for the squares of energies that vanish

const norm = v => Math.sqrt(dot(v, v));

// Orthonormal combinations of the vectors W, one after the other, without near-dependencies
export function orthonormal(W, size) {
    const k = W.length / size;
    const { X, m } = inverseSqrt(matmul(W, W, k, size, k, { tb: true }), k);
    return matmul(X, W, m, k, size, { ta: true });
}

// n orthonormal vectors V, one after the other, their products with A + B and A − B,
// or with only A, and these matrices in the space of the vectors, n × n
export class SmallSpace {
    constructor(size) {
        Object.assign(this, { size, n: 0, V: [], products: [], matrices: [] });
    }

    add(V, products) {
        const { size, n: before } = this;
        const n = before + V.length / size;
        this.V = stack([this.V, V]);
        this.matrices = products.map((more, k) => {
            const rows = matmul(more, this.V, n - before, size, n, { tb: true });
            const M = new Float64Array(n * n);
            for (let i = 0; i < n; i++) {
                for (let j = 0; j <= i; j++) M[i * n + j] = M[j * n + i] = i < before ? this.matrices[k][i * before + j] : rows[(i - before) * n + j];
            }
            return M;
        });
        this.products = products.map((more, k) => stack([this.products[k] ?? [], more]));
        this.n = n;
    }

    // Lowest solutions { omega, R, L, errors: of the two equations, or of one, error: the
    // norm of the larger }, or null if some of the two equations are not real
    solve(count) {
        const { n, size, V, products } = this;
        const found = this.matrices.length === 1 ? this.solveSymmetric(count) : this.solvePair(count);
        if (!found) return null;
        const { omega, r, l } = found;
        const f = omega.length;
        const times = (c, X) => matmul(c, X, f, n, size, { ta: true });
        const R = times(r, V);
        const L = l === r ? R : times(l, V);
        const errors = products.map((product, k) => {
            const e = times([r, l][k], product);
            const other = [L, R][k];
            for (let i = 0; i < e.length; i++) e[i] -= omega[Math.floor(i / size)] * other[i];
            return e;
        });
        return Array.from(omega, (w, y) => {
            const mine = errors.map(e => part(e, y, size));
            return { omega: w, R: part(R, y, size), L: part(L, y, size), errors: mine, error: Math.max(...mine.map(norm)) };
        });
    }

    // Energies, and R and L in terms of the vectors, by columns
    solveSymmetric(count) {
        const { n, matrices: [A] } = this;
        const { values, vectors } = eigh(A, n);
        const r = columns(vectors, n, n, 0, Math.min(count, n));
        return { omega: values.slice(0, count), r, l: r };
    }

    solvePair(count) {
        const { n, matrices: [P, M] } = this;
        const { values, vectors } = eigh(M, n);
        if (values[0] < 1e-10) return null;
        // R = (A − B)^½ T / ω^½ with (A − B)^½ (A + B) (A − B)^½ T = ω² T
        const root = matmul(vectors.map((v, k) => v * Math.sqrt(values[k % n])), vectors, n, n, n, { tb: true });
        const squares = eigh(matmul(root, matmul(P, root, n, n, n), n, n, n), n);
        if (squares.values[0] < -ZERO) return null;
        // The ground state can have others of the same energy, a rotation of the
        // orbitals away
        const from = squares.values.filter(v => v <= ZERO).length;
        const omega = squares.values.slice(from, from + count).map(Math.sqrt);
        const f = omega.length;
        const r = matmul(root, columns(squares.vectors, n, n, from, from + f), n, n, f).map((x, k) => x / Math.sqrt(omega[k % f]));
        return { omega, r, l: matmul(P, r, n, n, f).map((x, k) => x / omega[k % f]) };
    }

    // Orthonormal vectors that reduce the errors of some states
    newDirections(states, gaps) {
        const { n, size, V } = this;
        let W = stack(states.flatMap(({ omega, errors }) => errors.map(e => {
            const w = e.map((x, k) => {
                const d = omega - gaps[k];
                return x / (Math.abs(d) < 1e-2 ? Math.sign(d || 1) * 1e-2 : d);
            });
            const length = norm(w);
            return length > 1e-12 ? w.map(x => x / length) : [];
        })));
        for (let pass = 0; pass < 2; pass++) {
            const k = W.length / size;
            axpy(-1, matmul(matmul(W, V, k, size, n, { tb: true }), V, k, n, size), W);
            W = orthonormal(W, size);
        }
        return W;
    }
}
