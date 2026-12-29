// A solvent as a polarizable continuum around the molecule, by the conductor-like model
// C-PCM (Barone and Cossi, J. Phys. Chem. A 102, 1995). The molecule sits in a cavity of
// spheres around the atoms, and its potential u on the surface makes charges q there:
//
//   S q = −f u,   E = ½ q · u,   f = (ε − 1)/ε,
//
// with the repulsion S between the charges. These are Gaussians at the points of a Lebedev
// grid on each sphere, and vanish smoothly where a point enters another sphere, so that the
// energy has no jumps when the atoms move: the switching/Gaussian method of Lange and
// Herbert (J. Chem. Phys. 133, 244111).
//
// The potential of the electrons is that of their fitted density, so the solvent needs no
// integrals over products of basis functions. With d and B as in scf.js, and X the
// potentials of the fitting functions at the points, turned into the same basis as B:
//
//   u = u_nuclei − X d,   ∂E/∂D_μν = Σ_Q B_μν^Q s_Q,   s = −Xᵀ q.
//
// S = l lᵀ only enters as Y = l⁻¹ X, so that s = f Yᵀ l⁻¹ u, and a change of d changes s by
// −f YᵀY times it.
//
// This leaves out what does not depend on the charges: making the cavity, dispersion, and
// hydrogen bonds beyond their electrostatic part.

import { VAN_DER_WAALS } from './elements.js';
import { Failure } from './errors.js';
import { toFitted } from './fit.js';
import { lebedev } from './grid.js';
import { axpy, dot, matmul, part, transpose } from './linalg.js';
import { alloc64, f64, kernels, put32, put64, read, scoped, zeros64 } from './native.js';
import { BOHR } from './units.js';
import { between, norm, position } from './vectors.js';

const POINTS = 194;                     // on each sphere
const SCALE = 1.2;                      // of the van der Waals radii
const SMALLEST = 1e-8;                  // of the switching function, for points to keep
// Of the exponents of the charges, for this number of points: it gives the exact energy of an
// ion in a sphere (York and Karplus, J. Phys. Chem. A 103, 11060)
const WIDTH = 4.90337644248;

const factorOf = epsilon => (epsilon - 1) / epsilon;

// The switching function of a point that is a fraction x of the way out of a sphere, and the
// first two derivatives of its logarithm
function switching(x) {
    const h = x ** 3 * (10 - 15 * x + 6 * x * x);
    const first = 30 * x * x * (1 - x) ** 2 / h;
    return { h, first, second: 60 * x * (1 - x) * (1 - 2 * x) / h - first ** 2 };
}

// The points: { at: x, y, z and exponent of each, owner: atom of its sphere, own: the
// repulsion of its charge with itself, and near: the spheres that it is about to enter, as
// { atom, slope (x, y, z), curvature (3 × 3) } of the logarithm of the switching function }
function cavity(atoms) {
    const spheres = atoms.map(({ Z }) => {
        const R = SCALE * VAN_DER_WAALS[Z - 1] / BOHR;
        const wide = Math.sqrt(POINTS / 14);                    // R over the width of the border
        return { R, width: R / wide, inner: R - (0.5 + wide - Math.sqrt(wide * wide - 1 / 28)) * R / wide };
    });
    const unit = lebedev(POINTS);
    const [at, owner, own, near] = [[], [], [], []];
    atoms.forEach((a, A) => {
        const { R } = spheres[A];
        for (let k = 0; k < unit.length; k += 4) {
            const p = position(a).map((x, q) => x + R * unit[k + q]);
            let F = 1;
            const borders = [];
            for (const [B, { inner, width }] of spheres.entries()) {
                if (B === A) continue;
                const d = position(atoms[B]).map((x, q) => p[q] - x);
                const r = norm(d);
                const x = (r - inner) / width;
                if (x >= 1) continue;
                if (x <= 0) {
                    F = 0;
                    break;
                }
                const { h, first, second } = switching(x);
                F *= h;
                const slope = first / width / r;
                const rest = (second / width ** 2 - slope) / r ** 2;
                borders.push({ atom: B, slope: d.map(v => slope * v), curvature: d.flatMap((v, i) => d.map((w, j) => rest * v * w + (i === j ? slope : 0))) });
            }
            if (F < SMALLEST) continue;
            const exponent = WIDTH / (R * Math.sqrt(4 * Math.PI * unit[k + 3]));
            at.push(...p, exponent);
            owner.push(A);
            own.push(exponent * Math.sqrt(2 / Math.PI) / F);
            near.push(borders);
        }
    });
    return { at: Float64Array.from(at), owner, own, near };
}

export class Solvent {
    // atoms and fitting functions aux as from basis.js, for the molecule that the kernels have
    // now; fit: from makeFit; solvent: { epsilon, optical }
    constructor(atoms, aux, fit, { epsilon, optical }) {
        Object.assign(this, { atoms, first: aux.first, naux: aux.n, f: factorOf(epsilon), fast: factorOf(optical), ...cavity(atoms) });
        this.count = this.owner.length;
        const { at, own, count, naux } = this;
        // Potential of the nuclei, with the charges seen as points: the overlap with a nucleus is negligible
        this.nuclei = Float64Array.from({ length: count }, (_, g) => atoms.reduce((u, a) => u + a.charge / norm(between({ x: at[4 * g], y: at[4 * g + 1], z: at[4 * g + 2] }, a)), 0));
        scoped(() => {
            const [S, X] = [alloc64(count * count), alloc64(count * naux)];
            kernels.surfaceIntegrals(count, put64(at), S, X);
            const s = f64(S, count * count);
            own.forEach((v, g) => { s[g * (count + 1)] = v; });
            toFitted(fit, count, X);
            if (!kernels.cholesky(count, S)) throw new Failure('invalid-input', 'The cavity in the solvent failed. Are two atoms on top of each other?');
            const Y = put64(transpose(read(X, count * naux), count, naux));
            kernels.forward(naux, count, S, Y);
            this.l = read(S, count * count);
            this.Y = read(Y, naux * count);                     // Yᵀ, naux × points
        });
        this.start = this.half(this.nuclei);
    }

    // l⁻¹ v for some rows v, or l⁻ᵀ v
    half(v, back = false) {
        const { count, l } = this;
        return scoped(() => {
            const to = put64(v);
            kernels[back ? 'backward' : 'forward'](v.length / count, count, put64(l), to);
            return read(to, v.length);
        });
    }

    // For the fitted density d = Σ B D: the energy, its derivatives s by d, and the charges q
    polarize(d) {
        const { Y, count, naux, f } = this;
        const u = this.start.slice();
        axpy(-1, matmul(d, Y, 1, naux, count), u);
        return { energy: -f / 2 * dot(u, u), s: matmul(Y, u, naux, count, 1).map(v => f * v), q: this.half(u, true).map(v => -f * v) };
    }

    // The changes of s for some changes of d, with the permittivity for light if fast
    respond(changes, fast = false) {
        const { Y, count, naux } = this;
        const rows = changes.length / naux;
        const f = fast ? this.fast : this.f;
        return matmul(matmul(changes, Y, rows, naux, count), Y, rows, count, naux, { tb: true }).map(v => -f * v);
    }

    // What changes when the atoms move, for charges q and the coefficients c of the density at
    // fixed values: field, the change of u + S q / f, as 3 atoms × points; fit, that of
    // X q for the fitting functions themselves, 3 atoms × naux; and hess, if wanted, the
    // second derivatives of q · u + q · S q / 2f. repulsion: how much of S to count in field
    move(q, c, { second = false, repulsion = 1 } = {}) {
        const { atoms, at, owner, own, near, count, naux, f } = this;
        const n3 = 3 * atoms.length;
        const [field, sums, hess] = scoped(() => {
            const [to, fit] = [alloc64(count * n3), alloc64(n3 * naux)];
            const h = second ? zeros64(n3 * n3) : 0;
            kernels.surfaceDerivatives(count, put64(at), put32(owner), put64(q), put64(c), repulsion / f, to, fit, h);
            return [read(to, count * n3), read(fit, n3 * naux), second ? read(h, n3 * n3) : null];
        });
        const out = new Float64Array(n3 * count);
        for (let g = 0; g < count; g++) {
            const mine = 3 * owner[g];
            for (let x = 0; x < n3; x++) {
                out[x * count + g] -= field[g * n3 + x];
                out[(mine + x % 3) * count + g] += field[g * n3 + x];
            }
            // The repulsion of a charge with itself is inverse to the switching function
            const self = repulsion * own[g] * q[g] / f;
            const change = new Float64Array(n3);                // of the logarithm of that function
            for (const { atom, slope } of near[g]) {
                slope.forEach((v, k) => {
                    change[mine + k] += v;
                    change[3 * atom + k] -= v;
                });
            }
            if (!near[g].length) continue;
            for (let x = 0; x < n3; x++) out[x * count + g] -= self * change[x];
            if (!second) continue;
            const e = self * q[g] / 2;
            const some = [mine / 3, ...near[g].map(b => b.atom)].flatMap(A => [3 * A, 3 * A + 1, 3 * A + 2]);
            for (const x of some) for (const y of some) hess[x * n3 + y] += e * change[x] * change[y];
            for (const { atom, curvature } of near[g]) {
                curvature.forEach((v, kl) => {
                    const [k, l] = [Math.floor(kl / 3), kl % 3];
                    for (const [a, b, sign] of [[mine, mine, 1], [3 * atom, 3 * atom, 1], [mine, 3 * atom, -1], [3 * atom, mine, -1]]) hess[(a + k) * n3 + b + l] -= sign * e * v;
                });
            }
        }
        return { field: out, fit: this.byAtoms(sums), hess };
    }

    // Moving an atom moves its fitting functions as well as its points, which is the same as
    // moving all points the other way
    byAtoms(sums) {
        const { naux, atoms, first } = this;
        const out = sums.slice();
        for (let k = 0; k < 3; k++) {
            const all = new Float64Array(naux);
            atoms.forEach((_, A) => axpy(1, part(sums, 3 * A + k, naux), all));
            atoms.forEach((_, A) => axpy(-1, all.subarray(first[A], first[A + 1]), part(out, 3 * A + k, naux).subarray(first[A])));
        }
        return out;
    }

    // Add the derivatives of the energy that are not in those of the fitted density
    addGradient(q, c, grad) {
        axpy(1, matmul(this.move(q, c, { repulsion: 0.5 }).field, q, grad.length, this.count, 1), grad);
    }
}
