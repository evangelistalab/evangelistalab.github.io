// Analytic derivatives of the density-fitted Hartree–Fock or DFT energy with
// respect to the nuclear positions. With the orbitals converged,
//
//   E' = Σ D (T + V)' − Σ W S' + Σ Γ_μν^P (μν|P)' − ½ Σ γ_PQ (P|Q)' + E_xc' + E_nuc',
//
// where W is the energy-weighted density and, with x the fraction of exact
// exchange, c = J⁻¹ (P|μν) D and C_ij = J⁻¹ (P|ij) for occupied orbitals i, j,
//
//   Γ_μν^P = c^P D_μν − x Σ_σ Σ_ij O_μi C_ij^P O_νj,
//   γ_PQ   = c^P c^Q − x Σ_σ Σ_ij C_ij^P C_ij^Q.
//
// Only c and the small C_ij are stored. The engines build Γ as they go.

import { addProjectorGradient } from './ecp.js';
import { axpy, matmul, packDensity, total } from './linalg.js';
import { kernels, put64, read, scoped, zeros64 } from './native.js';
import { addRepulsionGradient } from './nuclei.js';
import { join } from './share.js';

// W = Σ_σ O (Oᵀ F O) Oᵀ
export function energyWeighted({ basis: { n }, Fs }, Os) {
    return total(Os.map(({ O, no }, s) => {
        const e = matmul(O, matmul(Fs[s], O, n, n, no), no, n, no, { ta: true });
        const W = matmul(matmul(O, e, n, no, no), O, n, no, n, { tb: true });
        return Os.length === 1 ? W.map(x => 2 * x) : W;
    }));
}

// Fitted densities c and C_ij (for each spin, if there is exact exchange), and −γ
export async function fittedDensities({ basis, naux, pool, L, exx }, Os, D) {
    const spins = Os.length === 1 ? 2 : 1;
    const exchanging = exx > 0 ? Os : [];
    const packed = packDensity(D, basis.n);
    const parts = await pool.run('occupiedIntegrals', () => ({ D: packed, Os: exchanging }));
    return scoped(() => {
        const l = put64(L);
        const g = zeros64(naux * naux);
        const solve = (rows, pieces, factor) => {
            const C = put64(join(pieces, rows, naux));
            kernels.backward(rows, naux, l, C);
            kernels.gemm(naux, rows, naux, factor, C, 1, naux, C, naux, 1, g, naux);
            return read(C, rows * naux);
        };
        const c = solve(1, parts.map(p => p.d), -1);
        const Cs = exchanging.map(({ no }, s) => (no ? solve(no * no, parts.map(p => p.Bs[s]), spins * exx) : new Float64Array(0)));
        return { c, Cs, gamma: read(g, naux * naux) };
    });
}

// calc: from the result of runSCF. Returns [x1, y1, z1, x2, ...] in Eh/bohr.
export async function nuclearGradient(calc) {
    const { atoms, basis, set, pool, Os, D, exx, dispersion } = calc;
    const n3 = 3 * atoms.length;
    const W = energyWeighted(calc, Os);
    const { c, Cs, gamma } = await fittedDensities(calc, Os, D);

    // The engines work on theirs while this thread does the rest
    const working = pool.run('gradient', () => ({ D, W, c, Os, Cs, exchange: (Os.length === 1 ? 2 : 1) * exx }));
    const grad = scoped(() => {
        const g = zeros64(n3);
        kernels.metricGradient(put64(gamma), g);
        return read(g, n3);
    });
    addRepulsionGradient(atoms, grad);
    if (dispersion) axpy(1, dispersion.gradient, grad);
    addProjectorGradient(atoms, basis, set, D, grad);
    for (const g of await working) axpy(1, g, grad);

    // The finite grid leaves a small net force on the whole molecule
    for (let q = 0; q < 3; q++) {
        const net = atoms.reduce((s, _, i) => s + grad[3 * i + q], 0) / atoms.length;
        atoms.forEach((_, i) => { grad[3 * i + q] -= net; });
    }
    return grad;
}
