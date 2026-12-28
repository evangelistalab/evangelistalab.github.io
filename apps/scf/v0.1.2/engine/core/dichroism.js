// Vibrational circular dichroism: how differently a vibration of a chiral molecule absorbs
// left and right circularly polarized infrared light. The rotatory strength of a normal mode
// (Stephens, J. Phys. Chem. 89, 748) is
//
//   R = (Σ S ∂μ/∂X) · (Σ S M),
//
// where the sums are over the nuclear coordinates X, S tells how these move with the mode, and
// M are the atomic axial tensors: up to a factor, the magnetic moment by the velocity of each
// nucleus. Electrons only have one because their wavefunction Ψ lags behind the nuclei, and
//
//   M = Im ⟨∂Ψ/∂X|∂Ψ/∂B⟩ + ¼ Σ_γ ε_αβγ Z r_γ
//
// for the coordinate α of a nucleus with charge Z at r, and the component β of the field B. The
// overlap needs both changes of the occupied orbitals, those of a vibration (hessian.js) and of
// a magnetic field (magnetic.js). Only their parts outside the space of the occupied orbitals
// count, because any others do not change Ψ, or only its phase:
//
//   ⟨∂Ψ/∂X|∂Ψ/∂B⟩ = Σ_i ⟨∂φ_i/∂X| 1 − Σ_j |φ_j⟩⟨φ_j| |∂φ_i/∂B⟩.
//
// The basis functions move with the nuclei, χ' = −∇χ, and depend on the field, with
// χ' = −½ i (A × r) χ for one on an atom at A. So R does not depend on where the origin is.

import { fromTriangles, matmul, part } from './linalg.js';
import { magneticResponse } from './magnetic.js';
import { OrbitalSpace } from './orbital-space.js';
import { position } from './vectors.js';

// Matrices of ∇, gradient[l], and of (r_k ∇_l + ∇_l r_k) / 2, moments[3k + l]
export async function momentumMatrices({ basis, pool }) {
    const Ms = fromTriangles(await pool.run('momentum', () => null), basis.n, -1);
    return { gradient: Ms.slice(0, 3), moments: Ms.slice(3) };
}

// Atomic axial tensors in atomic units, 3 × 3 atoms, by the field and the coordinate. moved:
// the changes of the orbitals from nuclearHessian of the same calculation
export async function axialTensors(calc, moved, report) {
    const { atoms, basis: { n, atomOf }, S, dipole } = calc;
    const n3 = 3 * atoms.length;
    const { vectors: turned } = await magneticResponse(calc, report);
    const { gradient, moments } = await momentumMatrices(calc);
    const space = new OrbitalSpace(calc);
    const both = space.closed ? 2 : 1;
    const out = new Float64Array(3 * n3);
    const next = [[1, 2], [2, 0], [0, 1]];              // for cross products
    space.states.forEach(({ O, V, no, nv, start }) => {
        if (!no) return;
        // The orbitals with the coefficients of each function times a coordinate of its atom
        const placed = [0, 1, 2].map(k => O.map((x, i) => x * position(atoms[atomOf[Math.floor(i / no)]])[k]));
        const times = (M, X) => matmul(M, X, n, n, no);
        // −½ (A × r) O for a matrix of each component of r
        const turn = (rs, b) => {
            const [k, l] = next[b];
            const [plus, minus] = [times(rs[l], placed[k]), times(rs[k], placed[l])];
            return plus.map((x, i) => (minus[i] - x) / 2);
        };
        for (let b = 0; b < 3; b++) {
            const mine = part(turned, b, space.size).subarray(start, start + no * nv);
            const PO = turn(dipole, b);
            // The change with the field, between virtual and occupied orbitals
            const w = matmul(V, PO, nv, n, no, { ta: true }).map((x, k) => x + mine[k]);
            for (let x = 0; x < n3; x++) {
                const U = part(moved, x, space.size).subarray(start, start + no * nv);
                for (let k = 0; k < w.length; k++) out[b * n3 + x] += both * U[k] * w[k];
            }
            // Its coefficients, without the part of the occupied orbitals
            const Y = matmul(V, mine, n, nv, no);
            matmul(O, matmul(O, PO, no, n, no, { ta: true }), n, no, no).forEach((x, i) => { Y[i] -= x; });
            for (let a = 0; a < 3; a++) {
                // ⟨−∇χ|r|χ⟩ = ⟨χ|∇ r|χ⟩
                const rs = [0, 1, 2].map(k => (k === a ? moments[3 * k + a].map((x, i) => x + S[i] / 2) : moments[3 * k + a]));
                const [first, second] = [times(gradient[a], Y), turn(rs, b)];
                for (let i = 0; i < O.length; i++) out[b * n3 + 3 * atomOf[Math.floor(i / no)] + a] += both * O[i] * (first[i] + second[i]);
            }
        }
    });
    atoms.forEach((atom, A) => {
        const r = position(atom);
        next.forEach(([k, l], b) => {                   // ε_αβγ with β = b: α = l, γ = k, and the reverse
            out[b * n3 + 3 * A + l] += atom.charge * r[k] / 4;
            out[b * n3 + 3 * A + k] -= atom.charge * r[l] / 4;
        });
    });
    return out;
}
