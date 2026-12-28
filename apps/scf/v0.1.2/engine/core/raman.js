// How the polarizability changes when the nuclei move: a vibration scatters light with another
// frequency (Raman scattering) if it changes the polarizability. That is a third derivative of
// the energy,
//
//   ∂α_kl/∂X = −∂²(∂E/∂X) / ∂F_k ∂F_l,
//
// here from the forces in weak electric fields F, as differences. Along six directions n, the
// axes of an icosahedron, and against them, they give s_n = Σ_kl n_k n_l G_kl for the second
// derivatives G, however large the molecule is. The sums Σ_n n_k n_l n_p n_q are those of all
// directions, so that
//
//   G_kl = 5/4 Σ_n s_n n_k n_l − ¼ δ_kl Σ_n s_n.

import { momentumMatrices } from './dichroism.js';
import { nuclearGradient } from './gradient.js';
import { remember } from './journal.js';
import { axpy, dot, matmul, part } from './linalg.js';
import { OrbitalSpace } from './orbital-space.js';

const FIELD = 0.0035;                   // Eh/(e bohr)
const GOLDEN = (1 + Math.sqrt(5)) / 2;
const DIRECTIONS = [[0, 1, GOLDEN], [0, 1, -GOLDEN], [1, GOLDEN, 0], [1, -GOLDEN, 0], [GOLDEN, 0, 1], [-GOLDEN, 0, 1]].map(v => v.map(x => x / Math.hypot(1, GOLDEN)));

// ∂α/∂X in bohr², 9 × 3 atoms, by the two components of α and the coordinate. calc: from a well
// converged result of runSCF; turned: the changes of the orbitals with a field, from
// nuclearHessian. progress(fraction)
export async function polarizabilityDerivatives(calc, turned, progress = () => {}) {
    const { atoms, basis: { n, atomOf }, S, orbitals } = calc;
    const n3 = 3 * atoms.length;
    const space = new OrbitalSpace(calc);
    // ⟨−∂χ/∂a|r_k|χ⟩ = ⟨χ|∂/∂a r_k|χ⟩, by k and a
    const { moments } = await momentumMatrices(calc);
    const moved = moments.map((M, ka) => (ka % 4 ? M : M.map((x, i) => x + S[i] / 2)));

    // Forces in a field, beginning with orbitals changed by a vector x, and the final vector.
    // The force on the charges of the nuclei is linear in the field, so it does not matter.
    const slopes = async (field, x) => {
        const start = space.mix(orbitals, x, S).map((o, s) => ({ ...o, eps: orbitals[s].eps }));
        const inside = await calc.inField(field, start);
        const grad = await nuclearGradient({ ...calc, ...inside }, { balanced: false });
        for (let a = 0; a < 3; a++) {
            const M = new Float64Array(n * n);
            field.forEach((f, k) => axpy(f, moved[3 * k + a], M));
            for (let i = 0; i < n; i++) grad[3 * atomOf[i] + a] += 2 * dot(part(inside.D, i, n), part(M, i, n));
        }
        return { grad, x: space.unmix(inside.Os, S) };
    };
    const { grad: still } = await remember('still', () => slopes([0, 0, 0], new Float64Array(space.size)));
    const G = new Float64Array(9 * n3);
    for (const [d, direction] of DIRECTIONS.entries()) {
        const field = direction.map(v => FIELD * v);
        const first = matmul(Float64Array.from(field), turned, 1, 3, space.size);
        const s = await remember('direction', async () => {
            const along = await slopes(field, first);
            progress((2 * d + 1) / (2 * DIRECTIONS.length));
            // Against the field, the even orders are the same
            const against = await slopes(field.map(f => -f), along.x.map((v, k) => v - 2 * first[k]));
            return still.map((g, x) => along.grad[x] + against.grad[x] - 2 * g);
        });
        progress((d + 1) / DIRECTIONS.length);
        axpy(1, matmul(Float64Array.from({ length: 9 }, (_, kl) => {
            const [k, l] = [Math.floor(kl / 3), kl % 3];
            return -(5 / 4 * direction[k] * direction[l] - (k === l ? 1 / 4 : 0)) / FIELD ** 2;
        }), s, 9, 1, n3), G);
    }
    // Moving all atoms together changes nothing
    for (let row = 0; row < 9 * n3; row += n3) for (let a = 0; a < 3; a++) {
        let net = 0;
        for (let x = a; x < n3; x += 3) net += G[row + x] / atoms.length;
        for (let x = a; x < n3; x += 3) G[row + x] -= net;
    }
    return G;
}
