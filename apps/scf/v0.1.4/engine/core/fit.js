// What the fit makes of the repulsion between electrons. With the metric (P|Q) = L Lᵀ, the
// Coulomb energy is a sum of squares of B^Q = Σ_P [L⁻¹]_QP (P|μν). Exact exchange can have
// another repulsion, a part x at all distances and more, y, at long ones:
//
//   x/r + y erf(ωr)/r.
//
// Fitted with the same functions, that is a matrix x + y W between the B^Q, where
// W = L⁻¹ (P|erf(ωr)/r|Q) L⁻ᵀ. In terms of its eigenvectors, the rows of V, both energies are
// sums over Q: the Coulomb energy as before, and exchange with a weight for each Q. So this
// takes no more time or memory than exchange for 1/r, and from here on
//
//   B^Q = Σ_P [V L⁻¹]_QP (P|μν),   K_μν = Σ_iQ (B O)_μi^Q w_Q (B O)_νi^Q.
//
// The errors of this fit of the long-range part are smaller than those for 1/r.

import { Failure } from './errors.js';
import { transpose } from './linalg.js';
import { alloc64, f64, kernels, put64, read, scoped } from './native.js';

// { L, V, weights, x, y, omega } for the loaded molecule, with naux fitting functions; V is
// null if there is only one repulsion. exchange: { exx: x, long: y, omega } of a method.
export function makeFit(naux, { exx = 0, long = 0, omega = 0 } = {}) {
    return scoped(() => {
        const M = alloc64(naux * naux);
        kernels.metric(0, M);
        if (!kernels.cholesky(naux, M)) throw new Failure('invalid-input', 'The fitting metric is singular. Are two atoms on top of each other?');
        const L = read(M, naux * naux);
        if (!long) return { L, V: null, weights: new Float64Array(naux).fill(exx), x: exx, y: 0, omega: 0 };
        const [W, values] = [alloc64(naux * naux), alloc64(naux)];
        kernels.metric(omega, W);
        // L⁻¹ from one side, and from the other
        for (let side = 0; side < 2; side++) {
            kernels.forward(naux, naux, M, W);
            f64(W, naux * naux).set(transpose(read(W, naux * naux), naux, naux));
        }
        kernels.eigh(naux, W, values);
        // The smallest are zero with rounding errors
        return { L, V: read(W, naux * naux), weights: read(values, naux).map(w => exx + long * Math.max(w, 0)), x: exx, y: long, omega };
    });
}

// Turn rows of integrals (P|μν) in the memory of the kernels into B
export function toFitted({ L, V }, rows, at) {
    const naux = Math.round(Math.sqrt(L.length));
    scoped(() => {
        kernels.forward(rows, naux, put64(L), at);
        if (V) kernels.rotate(rows, naux, put64(V), 1, at);
    });
}

// Turn rows of B into the coefficients of the fitting functions, J⁻¹ (P|μν)
export function toCoefficients({ L, V }, rows, at) {
    const naux = Math.round(Math.sqrt(L.length));
    scoped(() => {
        if (V) kernels.rotate(rows, naux, put64(V), 0, at);
        kernels.backward(rows, naux, put64(L), at);
    });
}
