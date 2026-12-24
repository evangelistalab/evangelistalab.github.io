// The parts of the analytic gradient and Hessian that are shared among engines (see
// gradient.js and hessian.js for the equations). x and y number the n3 = 3 atoms
// nuclear coordinates.
//
// For the Hessian, derivatives of the integrals (ij|P) with occupied orbitals i ≥ j
// change hands twice: they are computed by the basis functions that move, fitted by
// pairs ij, and used by slices of the fitting functions.

import { rowsOf } from './engine.js';
import { ResponseEngine } from './engine-response.js';
import { axpy, part as partOf } from './linalg.js';
import { alloc64, f64, kernels, put32, put64, read, scoped, zeros64 } from './native.js';
import { cut, occupiedPairs, slice } from './share.js';

export class DerivativeEngine extends ResponseEngine {
    // This part of B_ij^Q for the occupied orbitals of each spin, as no × no × nq, and
    // of d^Q = Σ B_μν^Q D_μν, for D from packDensity
    occupiedIntegrals({ D, Os }) {
        const { n } = this.basis;
        const { nq } = this;
        return scoped(() => ({
            d: read(this.fittedDensity(D), nq),
            Bs: Os.map(({ O, no }) => scoped(() => {
                const [o, Y, Bij] = [put64(O), alloc64(n * no * nq), zeros64(no * no * nq)];
                if (no) {
                    kernels.halfTransform(n, no, nq, this.B, o, Y);
                    kernels.gemm(no, n, no * nq, 1, o, 1, no, Y, no * nq, 1, Bij, no * nq);
                }
                return read(Bij, no * no * nq);
            })),
        }));
    }

    // The block of a symmetric matrix for a pair of groups, in kernel memory, doubled
    // to stand for both sides of the diagonal
    pairBlock(M, a, b) {
        const { groups, n } = this.basis;
        const [A, B] = [groups[a], groups[b]];
        const twice = a === b ? 1 : 2;
        const out = new Float64Array(A.size * B.size);
        for (let i = 0; i < A.size; i++) {
            for (let j = 0; j < B.size; j++) out[i * B.size + j] = twice * M[(A.start + i) * n + B.start + j];
        }
        return put64(out);
    }

    // What the two-electron density Γ is made of: c, and for each spin s with electrons
    // the orbitals o and Y = Σ_j O_νj C_ij^P, as n × no × naux
    densityFactors({ Os, Cs, c, exchange }) {
        const { n } = this.basis;
        const naux = this.aux.n;
        const spins = Os.map(({ O, no }, s) => ({ s, no, O })).filter(({ no }) => no && exchange).map(({ s, no, O }) => {
            const [o, Y] = [put64(O), zeros64(n * no * naux)];
            scoped(() => kernels.gemm(n, no, no * naux, 1, o, no, 1, put64(Cs[s]), no * naux, 1, Y, no * naux));
            return { s, no, o, Y };
        });
        return { c: put64(c), spins, exchange };
    }

    // Γ for a pair of groups, for both sides of the diagonal
    pairDensity(a, b, D, { c, spins, exchange }) {
        const { groups } = this.basis;
        const naux = this.aux.n;
        const [A, B] = [groups[a], groups[b]];
        const twice = a === b ? 1 : 2;
        const G = zeros64(A.size * B.size * naux);
        kernels.gemm(A.size * B.size, 1, naux, 1, this.pairBlock(D, a, b), 1, 1, c, naux, 1, G, naux);
        for (const { o, Y, no } of spins) {
            for (let j = 0; j < B.size; j++) {
                kernels.gemm(A.size, no, naux, -exchange * twice, o + 8 * A.start * no, no, 1,
                    Y + 8 * (B.start + j) * no * naux, naux, 1, G + 8 * j * naux, B.size * naux);
            }
        }
        return G;
    }

    // ---------------------------------------------------------------- gradient

    // This part of the gradient from the one-electron integrals, the three-center
    // integrals and the grid. The two-electron density
    //
    //   Γ_μν^P = c^P D_μν − x Σ_σ Σ_ij O_μi C_ij^P O_νj
    //
    // is formed for one pair of groups at a time and contracted directly with the
    // derivative integrals.
    gradient({ D, W, c, Os, Cs, exchange }) {
        const n3 = 3 * this.atoms.length;
        const grad = scoped(() => {
            const g = zeros64(n3);
            const factors = this.densityFactors({ Os, Cs, c, exchange });
            for (const [a, b] of this.pairs) {
                scoped(() => {
                    kernels.oneElectronGradient(a, b, this.pairBlock(D, a, b), this.pairBlock(W, a, b), g);
                    kernels.threeCenterGradient(a, b, this.pairDensity(a, b, D, factors), g);
                });
            }
            return read(g, n3);
        });
        this.gridGradient(Os, grad);
        return grad;
    }

    // Leaves out the small terms from the motion of the grid points
    gridGradient(Os, grad) {
        const { atomOf } = this.basis;
        const spins = Os.length === 1 ? 2 : 1;
        this.eachBlock((block, phi) => {
            const { index, n: np } = block;
            const nf = index.length;
            const o = Os.map(orbitals => rowsOf(orbitals, index));
            const { f, size } = this.potentialOnBlock(block, phi, o, Os);
            const out = zeros64(3 * nf);
            Os.forEach(({ no }, s) => kernels.potentialGradient(nf, np, no, o[s], phi, this.gga, f + 8 * s * size, out));
            f64(out, 3 * nf).forEach((g, k) => { grad[3 * atomOf[index[Math.floor(k / 3)]] + k % 3] += spins * g; });
        }, { more: 1 });
    }

    // ---------------------------------------------------------------- Hessian

    // From this part's pairs of basis functions: second derivatives contracted with
    // the densities; derivatives of the overlap and Fock matrices at fixed density,
    // times the orbitals (SO and FO, n3 × n × no for each spin); derivatives d of
    // (P|μν) D_μν (n3 × naux); and dipoles of D·(μ|r|ν). products as from
    // exchangeDerivatives.
    derivatives({ D, W, c, Os, Cs, exx }) {
        const { n } = this.basis;
        const naux = this.aux.n;
        const n3 = 3 * this.atoms.length;
        return scoped(() => {
            const [hess, dipoles, d] = [zeros64(n3 * n3), zeros64(3 * n3), zeros64(n3 * naux)];
            const matrices = Os.map(({ O, no }) => ({ no, o: put64(O), SO: zeros64(n3 * n * no), FO: zeros64(n3 * n * no) }));
            const factors = this.densityFactors({ Os, Cs, c, exchange: (Os.length === 1 ? 2 : 1) * exx });
            for (const [a, b] of this.pairs) {
                scoped(() => {
                    const dBlock = this.pairBlock(D, a, b);
                    kernels.oneElectronHessian(a, b, dBlock, this.pairBlock(W, a, b), hess);
                    kernels.dipoleDerivative(a, b, dBlock, dipoles);
                    scoped(() => kernels.threeCenterHessian(a, b, this.pairDensity(a, b, D, factors), hess));

                    const [A, B] = [this.basis.groups[a], this.basis.groups[b]];
                    const three = alloc64(6 * A.size * B.size * naux);
                    kernels.threeCenterDerivative(a, b, three);
                    this.matrixDerivatives(a, b, three, factors.c, matrices);
                    this.densityDerivatives(a, b, three, dBlock, d);
                });
            }
            const products = this.exchangeDerivatives(exx, factors.spins.map(spin => ({ ...spin, C: put64(Cs[spin.s]), FO: matrices[spin.s].FO })));
            const collect = name => matrices.map(m => read(m[name], n3 * n * m.no));
            return { hess: read(hess, n3 * n3), dipoles: read(dipoles, 3 * n3), d: read(d, n3 * naux), products, SO: collect('SO'), FO: collect('FO') };
        });
    }

    // Derivatives of the blocks of S, and of h + J at fixed density: by A directly, by B
    // as T − A, where T moves both, and by the center C of the operator as −T
    matrixDerivatives(a, b, three, c, matrices) {
        const [A, B] = [this.basis.groups[a], this.basis.groups[b]];
        const { n } = this.basis;
        const { first } = this.aux;
        const naux = this.aux.n;
        const natom = this.atoms.length;
        const n3 = 3 * natom;
        const size = A.size * B.size;
        const count = 9 + n3;
        scoped(() => {
            const one = alloc64(count * size);
            kernels.oneElectronDerivative(a, b, one);
            const coulomb = zeros64(6 * size);
            kernels.gemv(6 * size, naux, three, c, coulomb);
            const [Sx, Fx] = [zeros64(n3 * size), zeros64(n3 * size)];
            for (let k = 0; k < 3; k++) {
                for (let C = 0; C < natom; C++) {
                    kernels.gemm(size, first[C + 1] - first[C], 1, -1, three + 8 * ((3 + k) * size * naux + first[C]), naux, 1,
                        c + 8 * first[C], 1, 1, Fx + 8 * (3 * C + k) * size, 1);
                }
                const [o, S, F, J] = [f64(one, count * size), f64(Sx, n3 * size), f64(Fx, n3 * size), f64(coulomb, 6 * size)];
                const row = (M, i) => partOf(M, i, size);
                const [xA, xB] = [3 * A.atom + k, 3 * B.atom + k];
                axpy(1, row(o, k), row(S, xA));
                axpy(-1, row(o, k), row(S, xB));
                for (const byA of [row(o, 3 + k), row(o, 6 + k), row(J, k)]) {
                    axpy(1, byA, row(F, xA));
                    axpy(-1, byA, row(F, xB));
                }
                axpy(1, row(J, 3 + k), row(F, xB));
                for (let C = 0; C < natom; C++) {
                    axpy(1, row(o, 9 + 3 * C + k), row(F, xB));
                    axpy(-1, row(o, 9 + 3 * C + k), row(F, 3 * C + k));
                }
            }
            // Times the orbitals, from both sides of the diagonal
            for (const { no, o, SO, FO } of matrices) {
                if (!no) continue;
                const multiply = (M, out) => {
                    kernels.gemm(A.size, B.size, no, 1, M, B.size, 1, o + 8 * B.start * no, no, 1, out + 8 * A.start * no, no);
                    if (a !== b) kernels.gemm(B.size, A.size, no, 1, M, 1, B.size, o + 8 * A.start * no, no, 1, out + 8 * B.start * no, no);
                };
                for (let x = 0; x < n3; x++) {
                    const atom = Math.floor(x / 3);
                    if (A.atom !== B.atom && (atom === A.atom || atom === B.atom)) multiply(Sx + 8 * x * size, SO + 8 * x * n * no);
                    multiply(Fx + 8 * x * size, FO + 8 * x * n * no);
                }
            }
        });
    }

    // Add the derivatives of (P|μν) D_μν to d (n3 × naux)
    densityDerivatives(a, b, three, dBlock, d) {
        const [A, B] = [this.basis.groups[a], this.basis.groups[b]];
        const { first } = this.aux;
        const naux = this.aux.n;
        const size = A.size * B.size;
        scoped(() => {
            const sums = zeros64(6 * naux);
            for (let k = 0; k < 6; k++) kernels.gemvt(size, naux, three + 8 * k * size * naux, dBlock, sums + 8 * k * naux);
            const [s, out] = [f64(sums, 6 * naux), f64(d, 3 * this.atoms.length * naux)];
            for (let k = 0; k < 3; k++) {
                const [byA, byT] = [partOf(s, k, naux), partOf(s, 3 + k, naux)];
                axpy(1, byA, partOf(out, 3 * A.atom + k, naux));
                axpy(-1, byA, partOf(out, 3 * B.atom + k, naux));
                axpy(1, byT, partOf(out, 3 * B.atom + k, naux));
                this.atoms.forEach((_, C) => axpy(-1, byT.subarray(first[C], first[C + 1]), partOf(out, 3 * C + k, naux).subarray(first[C])));
            }
        });
    }

    // The exchange part −x Σ_νP (μν|P)^(x) Y_νi^P of FO, and derivatives of (ij|P). With μ
    // moving alone in M_μν^P = (∂μ ν|P),
    //
    //   (μν|P)^(x) = M_μν^P [μ on x] + M_νμ^P [ν on x] − (M_μν^P + M_νμ^P) [P on x],
    //
    // so this part takes some of the functions μ, with all ν. Returns for each atom of
    // theirs { atom, pieces }: Σ_μν (O_μi O_νj + O_μj O_νi) M_μν^P with μ on that atom, as
    // 3 × pairs ij × naux for each part that looks after pairs and each spin.
    exchangeDerivatives(exx, spins) {
        const { groups, n } = this.basis;
        const { first } = this.aux;
        const naux = this.aux.n;
        const n3 = 3 * this.atoms.length;
        const [from, to] = slice(n, this.part, this.parts);
        const mine = spins.length ? groups.map((g, a) => ({ ...g, a })).filter(g => g.start >= from && g.start < to) : [];
        return Array.from(new Set(mine.map(g => g.atom)), atom => scoped(() => {
            const own = mine.filter(g => g.atom === atom);
            const { start } = own[0];
            const count = own.reduce((sum, g) => sum + g.size, 0);
            // H_μj^P = Σ_ν O_νj M_μν^P along x, y, z; and E, the part of FO from moving P
            const work = spins.map(spin => ({ ...spin, H: zeros64(3 * count * spin.no * naux), E: zeros64(n3 * n * spin.no) }));
            const eachAtom = use => this.atoms.forEach((_, C) => use(first[C], first[C + 1] - first[C], 8 * 3 * C * n));
            for (const { a, size, start: mu } of own) {
                scoped(() => {
                    const M = alloc64(3 * size * n * naux);
                    kernels.firstDerivative(a, groups.length, n, M);
                    for (const { no, o, Y, H, E } of work) {
                        for (let k = 0; k < 3; k++) {
                            for (let i = 0; i < size; i++) {
                                const m = M + 8 * (k * size + i) * n * naux;
                                kernels.gemm(no, n, naux, 1, o, 1, no, m, naux, 1, H + 8 * (k * count + mu - start + i) * no * naux, naux);
                                eachAtom((p0, np, at) => kernels.gemm(n, np, no, exx, m + 8 * p0, naux, 1,
                                    Y + 8 * ((mu + i) * no * naux + p0), 1, naux, E + (at + 8 * k * n) * no, no));
                            }
                        }
                    }
                });
            }
            const pieces = Array.from({ length: this.parts }, () => []);
            for (const { s, no, o, C, H, E, FO } of work) {
                const T = zeros64(3 * no * no * naux);
                for (let k = 0; k < 3; k++) {
                    const h = H + 8 * k * count * no * naux;
                    for (let j = 0; j < no; j++) {
                        eachAtom((p0, np, at) => kernels.gemm(count, np, no, exx, h + 8 * (j * naux + p0), no * naux, 1,
                            C + 8 * (j * no * naux + p0), 1, naux, E + (at + 8 * (k * n + start)) * no, no));
                    }
                    kernels.gemm(no, count, no * naux, 1, o + 8 * start * no, 1, no, h, no * naux, 1, T + 8 * k * no * no * naux, no * naux);
                }
                const [e, fo, t] = [f64(E, n3 * n * no), f64(FO, n3 * n * no), f64(T, 3 * no * no * naux)];
                axpy(1, e, fo);
                for (let x = 0; x < n3; x++) axpy(-1, partOf(e, x, n * no), partOf(fo, 3 * atom + x % 3, n * no));
                pieces.forEach((piece, part) => {
                    const list = occupiedPairs(no, part, this.parts);
                    piece[s] = new Float64Array(3 * list.length * naux);
                    for (let k = 0, at = 0; k < 3; k++) {
                        for (const [i, j] of list) {
                            const row = partOf(piece[s], at++, naux);
                            for (const ij of [i * no + j, j * no + i]) axpy(1, partOf(t, k * no * no + ij, naux), row);
                        }
                    }
                });
            }
            return { atom, pieces };
        }));
    }

    // s = L⁻¹ (v − (P|Q)' C) with v = (ij|P)' for this part's pairs ij, from the products
    // of all engines for them, and with v = d in the first part; cut into a piece for each
    // slice of Q
    fitDerivatives({ L, c, Cs, d, products }) {
        const { atoms } = this;
        const { first } = this.aux;
        const naux = this.aux.n;
        const n3 = 3 * atoms.length;
        return scoped(() => {
            const M = alloc64(3 * naux * naux);
            kernels.metricDerivative(M);
            const l = put64(L);
            const fit = (rows, C, v) => {
                const coefs = put64(C);
                for (let x = 0; x < n3; x++) {
                    const [A, k] = [Math.floor(x / 3), x % 3];
                    const p0 = first[A];
                    const np = first[A + 1] - p0;
                    const Mk = M + 8 * k * naux * naux;
                    const to = v + 8 * x * rows * naux;
                    kernels.gemm(rows, naux, np, -1, coefs, naux, 1, Mk + 8 * p0 * naux, 1, naux, to + 8 * p0, naux);
                    kernels.gemm(rows, np, naux, 1, coefs + 8 * p0, naux, 1, Mk + 8 * p0, 1, naux, to, naux);
                }
                kernels.forward(n3 * rows, naux, l, v);
                return cut(f64(v, n3 * rows * naux), naux, this.parts);
            };
            const J = d ? scoped(() => fit(1, c, put64(d))) : null;
            const Ks = Cs.map((C, s) => scoped(() => {
                const no = Math.round(Math.sqrt(C.length / naux));
                const list = occupiedPairs(no, this.part, this.parts);
                if (!list.length) return null;
                const size = list.length * naux;
                const at = zeros64(n3 * size);
                const v = f64(at, n3 * size);
                for (const { atom, values } of products) axpy(1, values[s], v.subarray(3 * atom * size));
                // Moving P is the opposite of moving all functions
                for (let k = 0; k < 3; k++) {
                    const all = new Float64Array(size);
                    atoms.forEach((_, A) => axpy(1, partOf(v, 3 * A + k, size), all));
                    atoms.forEach((_, A) => list.forEach((__, r) => {
                        axpy(-1, all.subarray(r * naux + first[A], r * naux + first[A + 1]), partOf(v, 3 * A + k, size).subarray(r * naux + first[A]));
                    }));
                }
                const rows = new Float64Array(size);
                list.forEach(([i, j], r) => rows.set(partOf(C, i * no + j, naux), r * naux));
                return fit(list.length, rows, at);
            }));
            return Array.from({ length: this.parts }, (_, part) => ({ J: J?.[part] ?? null, Ks: Ks.map(K => K?.[part] ?? null) }));
        });
    }

    // Contributions of the fitting to the Hessian and to FO, for this slice of Q
    fittedHessian({ Os, exx, parts }) {
        const { n } = this.basis;
        const { nq } = this;
        const n3 = 3 * this.atoms.length;
        const spins = Os.length === 1 ? 2 : 1;
        return scoped(() => {
            const hess = zeros64(n3 * n3);
            const sJ = put64(parts[0].J);
            kernels.gemm(n3, nq, n3, 1, sJ, nq, 1, sJ, 1, nq, hess, n3);
            const FO = Os.map(({ O, no }, s) => scoped(() => {
                if (!no) return new Float64Array(0);
                const size = no * no * nq;
                const [out, Y] = [zeros64(n3 * n * no), alloc64(n * no * nq)];
                kernels.halfTransform(n, no, nq, this.B, put64(O), Y);
                kernels.gemm(n3, nq, n * no, 1, sJ, nq, 1, Y, 1, nq, out, n * no);
                if (exx > 0) {
                    // All s_ij^x for one x; and for all x those with i ≥ j, which count twice
                    // unless i = j
                    const half = no * (no + 1) / 2 * nq;
                    const [S, H] = [alloc64(size), alloc64(n3 * half)];
                    const lists = parts.map((_, part) => occupiedPairs(no, part, this.parts));
                    for (let x = 0; x < n3; x++) {
                        const [all, to] = [f64(S, size), f64(H + 8 * x * half, half)];
                        let at = 0;
                        lists.forEach((list, part) => list.forEach(([i, j], r) => {
                            const row = partOf(parts[part].Ks[s], x * list.length + r, nq);
                            all.set(row, (i * no + j) * nq);
                            all.set(row, (j * no + i) * nq);
                            const weight = i === j ? 1 : Math.SQRT2;
                            for (let q = 0; q < nq; q++) to[at++] = weight * row[q];
                        }));
                        kernels.gemm(n, no * nq, no, -exx, Y, no * nq, 1, S, 1, no * nq, out + 8 * x * n * no, no);
                    }
                    kernels.gemm(n3, half, n3, -spins * exx, H, half, 1, H, 1, half, hess, n3);
                }
                return read(out, n3 * n * no);
            }));
            return { hess: read(hess, n3 * n3), FO };
        });
    }

    // Exchange–correlation contributions to the Hessian and to FO. Like the
    // gradient, without those from the motion of the grid.
    gridHessian({ Os }) {
        const { n, atomOf } = this.basis;
        const n3 = 3 * this.atoms.length;
        const hess = new Float64Array(n3 * n3);
        const FO = Os.map(({ no }) => new Float64Array(n3 * n * no));
        this.eachBlock((block, phi) => {
            const { index, n: np } = block;
            const nf = index.length;
            // The functions of each atom are together
            const atoms = [];
            const from = [];
            index.forEach((i, r) => {
                if (atoms.at(-1) === atomOf[i]) return;
                atoms.push(atomOf[i]);
                from.push(r);
            });
            const coordinates = atoms.flatMap(A => [3 * A, 3 * A + 1, 3 * A + 2]);
            const nx = coordinates.length;
            const o = Os.map(orbitals => rowsOf(orbitals, index));
            const { rho, f } = this.potentialOnBlock(block, phi, o, Os);
            const second = alloc64(30 * np);
            this.secondDerivatives(block, Os.length, rho, second);
            const h = zeros64(nx * nx);
            const F = Os.map(({ no }) => zeros64(nx * nf * no));
            kernels.potentialHessian(atoms.length, put32([...from, nf]), nf, np, this.gga, Os.length, phi, put32(Os.map(({ no }) => no)), put32(o), rho, f, second, h, put32(F));
            const values = f64(h, nx * nx);
            coordinates.forEach((x, i) => coordinates.forEach((y, j) => { hess[x * n3 + y] += values[i * nx + j]; }));
            Os.forEach(({ no }, s) => coordinates.forEach((x, i) => {
                const [rows, target] = [f64(F[s] + 8 * i * nf * no, nf * no), partOf(FO[s], x, n * no)];
                index.forEach((row, r) => axpy(1, partOf(rows, r, no), partOf(target, row, no)));
            }));
        }, { more: 2 });
        return { hess, FO };
    }
}
