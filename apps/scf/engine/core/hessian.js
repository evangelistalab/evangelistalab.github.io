// Analytic second derivatives of the density-fitted Hartree–Fock or DFT energy with
// respect to the nuclear positions. Differentiating the gradient (gradient.js) once
// more, with superscripts in parentheses for derivatives at fixed orbitals,
//
//   E^xy = E^(xy) + Σ_σ [ D^y · F^(x) − W^y · S^(x) ].
//
// E^(xy) has the second derivatives of all integrals contracted with the densities
// of the gradient, and, because the fit follows the nuclei,
//
//   Σ_Q s_Q^x s_Q^y − Σ_σ Σ_ijQ (s_ijQ^x w_Q s_ijQ^y + s_ijQ^x g_ijQ^y + g_ijQ^x s_ijQ^y)
//
// for the density and the products of occupied orbitals, where s^x are the integrals
// (P|ρ)^(x) − (P|Q)^(x) C turned into B, and w the weights and g^x another term if the
// repulsion for exchange is not 1/r (see fit.js and fitDerivatives). The orbitals change by
//
//   C^y = C_vir U^y − ½ O S_oo^(y),
//   (ε_a − ε_i) U_ai + G[D^y]_ai = −F_ai^(y) + ε_i S_ai^(y),
//
// the coupled-perturbed equations, where G is the change of the Fock matrix with
// the density. They are solved for all y together. As in the gradient, the small
// terms from the motion of the grid points are left out.
//
// With a solvent, the charges on the cavity follow as well (see solventHessian).
//
// The same equations with the dipole operator r on the right give the response to
// an electric field, for the polarizability, and D^y · r the change of the dipole
// moment that makes a vibration absorb infrared light.

import { addProjectorHessian } from './ecp.js';
import { toFitted } from './fit.js';
import { energyWeighted, fittedDensities } from './gradient.js';
import { remember } from './journal.js';
import { axpy, density, matmul, part, stack, total } from './linalg.js';
import { kernels, put64, read, scoped, zeros64 } from './native.js';
import { nonlocalHessian } from './nonlocal.js';
import { addRepulsionHessian } from './nuclei.js';
import { OrbitalSpace } from './orbital-space.js';
import { cut, join } from './share.js';

const MAX_MEMORY = 1e9;                 // bytes for derivatives of the fitted integrals, of which there are up to three copies

// calc: from a well converged result of runSCF. Returns hess, 3 atoms × 3 atoms, in
// Eh/bohr²; dipoles, derivatives of the dipole moment, 3 × 3 atoms, in e; the
// polarizability, 3 × 3, in bohr³; and vectors and turned, the U for each coordinate and for each
// component of a field. report as in runSCF.
export async function nuclearHessian(calc, report = () => {}) {
    const { atoms, basis: { n }, naux, exact } = calc;
    const n3 = 3 * atoms.length;
    const space = new OrbitalSpace(calc);
    const both = space.states.length === 1 ? 2 : 1;
    if (exact && 8 * n3 * naux * (calc.fit.y ? 2 : 1) * space.Os.reduce((sum, { no }) => sum + no * (no + 1) / 2, 0) > MAX_MEMORY) {
        throw new Error('This molecule is too large for frequencies with exact exchange in the browser. PBE, BLYP and r²SCAN need much less memory.');
    }
    report('stage', 'Second derivatives');
    const { hess, dipoles, SO, FO } = await remember('fixed', () => fixedOrbitals(calc, space.Os));

    report('stage', 'Response of the orbitals');
    await space.prepare({ matrices: 1 });
    // The arrays below have, for each spin, a part for each coordinate
    const { states } = space;
    const Soo = space.toOccupied(SO);
    // The change O s that keeps the orbitals orthonormal, and what it does to the Fock matrices
    const kept = Soo.map(S => S.map(x => -x / 2));
    const G = await space.respondWithin(kept);
    const fields = space.timesOccupied(calc.dipole);
    const rights = stack([
        space.toVirtual(states.map(({ no, eps }, s) => SO[s].map((x, k) => eps[k % no] * x - FO[s][k]))).map((x, k) => x - G.virtual[k]),
        space.toVirtual(fields).map(x => -x),
    ]);
    const U = await space.solve(rights, { progress: f => report('progress', f) });
    const changes = space.toOrbitals(U, n3 + 3);
    const C1 = states.map(({ O, no }, s) => stack(Array.from({ length: n3 }, (_, y) => matmul(O, part(kept[s], y, no * no), n, no, no))).map((x, k) => x + changes[s][k]));
    const Foo = space.toOccupied(FO);

    const polarizability = new Float64Array(9);
    states.forEach(({ no, eps }, s) => {
        // to (rows × columns) += factor A Bᵀ, for both spins if they are the same
        const add = (to, rows, factor, A, B) => {
            const columns = to.length / rows;
            axpy(both * factor, matmul(A, B, rows, B.length / columns, columns, { tb: true }), to);
        };
        add(hess, n3, 2, FO[s], C1[s]);
        add(hess, n3, -2, SO[s], C1[s].map((x, k) => x * eps[k % no]));
        add(hess, n3, -1, Soo[s], Foo[s].map((x, k) => x - Soo[s][k] * (eps[Math.floor(k / no) % no] + eps[k % no]) / 2));
        // The change of the Fock matrix with y between occupied orbitals, times O s for x, is
        // the same as that with O s for x, times the change of the orbitals with y
        add(hess, n3, 2, G.occupied[s], kept[s]);
        // Electrons have charge −1
        add(dipoles, 3, -2, fields[s], C1[s]);
        add(polarizability, 3, -2, fields[s], changes[s].subarray(C1[s].length));
    });
    axpy(2 * both, matmul(G.virtual, U.subarray(0, n3 * space.size), n3, space.size, n3, { tb: true }), hess);
    for (let x = 0; x < n3; x++) {
        for (let y = 0; y < x; y++) hess[x * n3 + y] = hess[y * n3 + x] = (hess[x * n3 + y] + hess[y * n3 + x]) / 2;
    }
    if (calc.dft) balance(hess, n3);
    return { hess, dipoles, polarizability, vectors: U.subarray(0, n3 * space.size), turned: U.subarray(n3 * space.size) };
}

// Near a nucleus, the density changes too much for the grid when this nucleus moves alone,
// which gives errors only between its own coordinates. But moving all atoms together changes
// nothing, so take these elements from those with the other atoms. What the functional gives
// for them is not even complete.
function balance(hess, n3) {
    const net = new Float64Array(3 * n3);           // 3 × n3
    for (let k = 0; k < hess.length; k++) net[Math.floor(k / n3) % 3 * n3 + k % n3] += hess[k];
    for (let x = 0; x < n3; x++) {
        const A = 3 * Math.floor(x / 3);
        for (let q = 0; q < 3; q++) hess[x * n3 + A + q] -= (net[x % 3 * n3 + A + q] + net[q * n3 + x]) / 2;
    }
}

// E^(xy) and the same derivatives of the dipole moment; and SO and FO, the derivatives
// of S and F at fixed orbitals times the orbitals, 3 atoms × n × no for each spin
async function fixedOrbitals(calc, Os) {
    const { atoms, basis, set, pool, fit, dft, nonlocal, dispersion, solvent } = calc;
    const { n } = basis;
    const n3 = 3 * atoms.length;
    const D = total(Os.map(({ O, no }) => density(O, n, no)));
    if (Os.length === 1) for (let i = 0; i < D.length; i++) D[i] *= 2;
    const W = energyWeighted(calc, Os);
    const { c, field, q, plain, Cs, metrics } = await fittedDensities(calc, Os, D);
    // First, so that the graphics processor works on this next to the rest
    const xc = dft ? pool.run('gridHessian', () => ({ Os })) : [];
    const parts = await pool.run('derivatives', () => ({ D, W, c: field, Os, Cs }));
    const d = total(parts.map(p => p.d));
    const fits = await pool.run('fitDerivatives', k => ({
        fit, c, plain, Cs, d: k === 0 ? d : null, products: parts.flatMap(p => p.products.map(({ atom, pieces }) => ({ atom, values: pieces[k] }))),
    }), { transfer: a => a.products.flatMap(p => p.values.flatMap(v => v.buffer)) });
    const { more, potentials } = solvent ? solventHessian(calc, { q, c, field }, join(fits[0].map(p => p.J), n3, calc.naux)) : {};
    potentials?.forEach((potential, k) => { fits[0][k].potential = potential; });
    const fitted = pool.run('fittedHessian', k => ({ Os, parts: fits.map(f => f[k]) }));
    const pieces = [parts, await fitted, await xc, nonlocal ? await nonlocalHessian(pool, Os, n3) : []].flat();
    const hess = total(pieces.map(p => p.hess));
    const [SO, FO] = [Os.map((_, s) => total(parts.map(p => p.SO[s]))), Os.map((_, s) => total(pieces.map(p => p.FO[s])))];
    addProjectorHessian(atoms, basis, set, D, Os, hess, FO);
    addRepulsionHessian(atoms, hess);
    if (dispersion) axpy(1, dispersion.hessian, hess);
    if (solvent) axpy(1, more, hess);
    axpy(1, scoped(() => {
        const h = zeros64(n3 * n3);
        for (const { omega, G } of metrics) kernels.metricHessian(omega, put64(G), h);
        return read(h, n3 * n3);
    }), hess);
    // Electrons have charge −1, and the nuclei move along
    const dipoles = total(parts.map(p => p.dipoles)).map(v => -v);
    for (let k = 0; k < 3; k++) atoms.forEach((a, i) => { dipoles[k * n3 + 3 * i + k] += a.charge; });
    return { hess, dipoles, SO, FO };
}

// What a solvent adds, at fixed orbitals. Its energy and that of the Coulomb repulsion, with
// J = (P|Q), γ = (P|ρ), and X the potentials of the fitting functions at the charges q, are
//
//   E = (c − z) · γ − ½ c · J c + z · J c + q · (u_nuclei − X c) + q · S q / 2f,
//
// stationary with respect to c, z and q. So the second derivatives are those at fixed c, z and
// q, and with s^x = L⁻¹ (γ^x − J^x c), t^x = L⁻¹ (J^x z − X^xᵀ q) and
// e^x = u^x + S^x q / f − X L⁻ᵀ s^x, also
//
//   s^x · s^y + t^x · s^y + s^x · t^y − f e^x · S⁻¹ e^y,
//
// of which the first is there without a solvent. The potential on the electrons changes by
// s^x + t^x + f L⁻¹ Xᵀ S⁻¹ e^x in place of s^x. Returns more, for the Hessian, and these
// potentials, cut for the engines. s: 3 atoms × naux
function solventHessian({ atoms, naux, pool, fit, solvent }, { q, c, field }, s) {
    const n3 = 3 * atoms.length;
    const { Y, count, f, first } = solvent;
    const { field: moved, fit: byFit, hess } = solvent.move(q, c, { second: true });
    const z = c.map((v, P) => v - field[P]);
    const t = byFit.map(v => -v);
    const M = scoped(() => {
        const at = zeros64(3 * naux * naux);
        kernels.metricDerivative(0, at);
        return read(at, 3 * naux * naux);
    });
    for (let k = 0; k < 3; k++) for (let A = 0; A < atoms.length; A++) {
        const row = part(t, 3 * A + k, naux);
        const [p0, p1] = [first[A], first[A + 1]];
        for (let P = 0; P < naux; P++) {
            const mine = P >= p0 && P < p1;
            const from = part(M, k * naux + P, naux);
            let sum = 0;
            for (let Q = mine ? 0 : p0; Q < (mine ? naux : p1); Q++) sum += from[Q] * z[Q];
            if (mine) for (let Q = p0; Q < p1; Q++) sum -= from[Q] * z[Q];
            row[P] += mine ? sum : -sum;
        }
    }
    const T = scoped(() => {
        const at = put64(t);
        toFitted(fit, n3, at);
        return read(at, n3 * naux);
    });
    const e = solvent.half(moved);
    axpy(-1, matmul(s, Y, n3, naux, count), e);
    const cross = matmul(T, s, n3, naux, n3, { tb: true });
    const square = matmul(e, e, n3, count, n3, { tb: true });
    for (let x = 0; x < n3; x++) for (let y = 0; y < n3; y++) hess[x * n3 + y] += cross[x * n3 + y] + cross[y * n3 + x] - f * square[x * n3 + y];
    const potential = matmul(e, Y, n3, count, naux, { tb: true });
    for (let k = 0; k < potential.length; k++) potential[k] = f * potential[k] + s[k] + T[k];
    return { more: hess, potentials: cut(potential, naux, pool.parts) };
}
