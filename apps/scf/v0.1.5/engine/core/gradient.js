// Analytic derivatives of the density-fitted Hartree–Fock or DFT energy with
// respect to the nuclear positions. With the orbitals converged,
//
//   E' = Σ D (T + V)' − Σ W S' + Σ Γ_μν^P (μν|P)' − ½ Σ γ_PQ (P|Q)' + E_xc' + E_nuc',
//
// where W is the energy-weighted density and, with J = (P|Q), c = J⁻¹ (P|μν) D and
// C_ij = J⁻¹ (P|ij) for occupied orbitals i, j. The repulsion in exact exchange can be another
// one (fit.js), with a matrix K = x J + y J~ where J~ = (P|erf(ωr)/r|Q). Then, with
// C~ = J⁻¹ K C,
//
//   Γ_μν^P = c^P D_μν − Σ_σ Σ_ij O_μi C~_ij^P O_νj,
//   γ      = c cᵀ − Σ_σ Σ_ij (C~_ij C_ijᵀ + C_ij C~_ijᵀ − x C_ij C_ijᵀ),
//
// and there is one more term, −½ Σ_PQ J~'_PQ y Σ_σ Σ_ij C_ij^P C_ij^Q. Only c and the small
// C_ij and C~_ij are stored. The engines build Γ as they go.
//
// With a solvent (solvent.js), its charges q have a potential that is fitted as well, with
// coefficients z = J⁻¹ (P|q). As c is also in the energy of the charges, Γ has c − z in place of
// c, and γ has c cᵀ − c zᵀ − z cᵀ.

import { addProjectorGradient } from './ecp.js';
import { toCoefficients } from './fit.js';
import { axpy, matmul, packDensity, total } from './linalg.js';
import { f64, kernels, put64, read, scoped, zeros64 } from './native.js';
import { nonlocalPotential } from './nonlocal.js';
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

// The fitted density c; field, the coefficients of the density with the Coulomb potential that
// acts on the electrons, which is c without a solvent, and then also its charges q; and for each spin, if there is exact exchange, plain: C_ij, and
// Cs: C~_ij. metrics: what to contract with half the derivatives of (P|Q), and of the
// repulsion at long range if there is one, as { omega, G }.
export async function fittedDensities({ basis, naux, pool, fit, exact, solvent }, Os, D) {
    const both = Os.length === 1 ? 2 : 1;
    const packed = packDensity(D, basis.n);
    const parts = await pool.run('occupiedIntegrals', () => ({ D: packed, Os: exact ? Os : [] }));
    return scoped(() => {
        const [g, gLong] = [0, 1].map(() => zeros64(naux * naux));
        const solve = (rows, B) => {
            const C = put64(B);
            toCoefficients(fit, rows, C);
            return C;
        };
        const add = (rows, factor, A, B, to) => kernels.gemm(naux, rows, naux, factor, A, 1, naux, B, naux, 1, to, naux);
        const d = join(parts.map(p => p.d), 1, naux);
        const c = solve(1, d);
        const { s, q } = solvent?.polarize(d) ?? { s: null, q: null };
        const field = s ? solve(1, d.map((v, k) => v + s[k])) : c;
        // c cᵀ − c zᵀ − z cᵀ = f cᵀ + c fᵀ − c cᵀ for the field f = c − z
        add(1, 1, c, c, g);
        add(1, -1, field, c, g);
        add(1, -1, c, field, g);
        const [plain, Cs] = [[], []];
        if (exact) Os.forEach(({ no }, s) => {
            const rows = no * no;
            const B = join(parts.map(p => p.Bs[s]), rows, naux);
            const C = solve(rows, B);
            const K = solve(rows, B.map((b, k) => b * fit.weights[k % naux]));
            // The term with x, split between the other two
            const rest = put64(read(K, rows * naux));
            axpy(-fit.x / 2, f64(C, rows * naux), f64(rest, rows * naux));
            if (no) {
                add(rows, both, rest, C, g);
                add(rows, both, C, rest, g);
                if (fit.y) add(rows, -both * fit.y, C, C, gLong);
            }
            plain.push(read(C, rows * naux));
            Cs.push(read(K, rows * naux));
        });
        const metrics = [{ omega: 0, G: read(g, naux * naux) }];
        if (exact && fit.y) metrics.push({ omega: fit.omega, G: read(gLong, naux * naux) });
        return { c: read(c, naux), field: read(field, naux), q, plain, Cs, metrics };
    });
}

// calc: from the result of runSCF. Returns [x1, y1, z1, x2, ...] in Eh/bohr. balanced: make
// sure that there is no force on the whole molecule
export async function nuclearGradient(calc, { balanced = true } = {}) {
    const { atoms, basis, set, pool, Os, D, nonlocal, dispersion, solvent } = calc;
    const n3 = 3 * atoms.length;
    const W = energyWeighted(calc, Os);
    const { c, field, q, Cs, metrics } = await fittedDensities(calc, Os, D);
    if (nonlocal) await nonlocalPotential(pool, Os);

    // The engines work on theirs while this thread does the rest
    const working = pool.run('gradient', () => ({ D, W, c: field, Os, Cs }));
    const grad = scoped(() => {
        const g = zeros64(n3);
        for (const { omega, G } of metrics) kernels.metricGradient(omega, put64(G), g);
        return read(g, n3);
    });
    addRepulsionGradient(atoms, grad);
    if (dispersion) axpy(1, dispersion.gradient, grad);
    if (solvent) solvent.addGradient(q, c, grad);
    addProjectorGradient(atoms, basis, set, D, grad);
    for (const g of await working) axpy(1, g, grad);

    if (!balanced) return grad;
    // The finite grid leaves a small net force on the whole molecule
    for (let k = 0; k < 3; k++) {
        const net = atoms.reduce((s, _, i) => s + grad[3 * i + k], 0) / atoms.length;
        atoms.forEach((_, i) => { grad[3 * i + k] -= net; });
    }
    return grad;
}
