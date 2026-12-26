// The parts of the analytic gradient and Hessian that are shared among engines (see
// gradient.js and hessian.js for the equations). x and y number the n3 = 3 atoms
// nuclear coordinates.
//
// For the Hessian, derivatives of the integrals (ij|P) with occupied orbitals i ≥ j
// change hands twice: they are computed by the basis functions that move, fitted by
// pairs ij, and used by slices of the fitting functions.

import { addSpins } from './engine-nonlocal.js';
import { rowsOf, startGpu } from './engine.js';
import { ResponseEngine, SECOND } from './engine-response.js';
import { toFitted } from './fit.js';
import { GpuHessian } from './gpu-hessian.js';
import { PARTS, setMatrices } from './gpu-response.js';
import { axpy, part as partOf } from './linalg.js';
import { alloc32, alloc64, copy, f32, f64, kernels, put32, put64, read, scoped, zeros64 } from './native.js';
import { cut, occupiedPairs, slice } from './share.js';

// Numbers for the second derivatives, functions × points × orbitals × coordinates, that take this
// engine as long as the overhead of the graphics processor
const WORTH_GPU = 2e8;

// The atoms of some functions, { atom, from } with the place of their first one. Those of each
// atom are together.
function atomsIn(index, atomOf) {
    const atoms = [];
    index.forEach((i, from) => {
        if (atoms.at(-1)?.atom !== atomOf[i]) atoms.push({ atom: atomOf[i], from });
    });
    return atoms;
}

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

    // What the two-electron density Γ is made of: c, and for each spin s with electrons, if
    // there is exact exchange, the orbitals o and Y = Σ_j O_νj C_ij^P, as n × no × naux
    densityFactors({ Os, Cs, c }) {
        const { n } = this.basis;
        const naux = this.aux.n;
        const spins = Os.map(({ O, no }, s) => ({ s, no, O })).filter(({ no, s }) => no && Cs[s]).map(({ s, no, O }) => {
            const [o, Y] = [put64(O), zeros64(n * no * naux)];
            scoped(() => kernels.gemm(n, no, no * naux, 1, o, no, 1, put64(Cs[s]), no * naux, 1, Y, no * naux));
            return { s, no, o, Y };
        });
        return { c: put64(c), spins, both: Os.length === 1 ? 2 : 1 };
    }

    // Γ for a pair of groups, for both sides of the diagonal
    pairDensity(a, b, D, { c, spins, both }) {
        const { groups } = this.basis;
        const naux = this.aux.n;
        const [A, B] = [groups[a], groups[b]];
        const twice = a === b ? 1 : 2;
        const G = zeros64(A.size * B.size * naux);
        kernels.gemm(A.size * B.size, 1, naux, 1, this.pairBlock(D, a, b), 1, 1, c, naux, 1, G, naux);
        for (const { o, Y, no } of spins) {
            for (let j = 0; j < B.size; j++) {
                kernels.gemm(A.size, no, naux, -both * twice, o + 8 * A.start * no, no, 1,
                    Y + 8 * (B.start + j) * no * naux, naux, 1, G + 8 * j * naux, B.size * naux);
            }
        }
        return G;
    }

    // ---------------------------------------------------------------- gradient

    // This part of the gradient from the one-electron integrals, the three-center
    // integrals and the grid. The two-electron density
    //
    //   Γ_μν^P = c^P D_μν − Σ_σ Σ_ij O_μi C_ij^P O_νj
    //
    // is formed for one pair of groups at a time and contracted directly with the
    // derivative integrals.
    gradient({ D, W, c, Os, Cs }) {
        const n3 = 3 * this.atoms.length;
        const grad = scoped(() => {
            const g = zeros64(n3);
            const factors = this.densityFactors({ Os, Cs, c });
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
        const both = Os.length === 1 ? 2 : 1;
        // fOf gives the potential of each spin
        const add = ({ index, n: np }, phi, nq, o, fOf) => {
            const nf = index.length;
            const out = zeros64(3 * nf);
            Os.forEach(({ no }, s) => kernels.potentialGradient(nf, np, no, o[s], phi, nq, fOf(s), out));
            f64(out, 3 * nf).forEach((g, k) => { grad[3 * atomOf[index[Math.floor(k / 3)]] + k % 3] += both * g; });
        };
        const rows = ({ index }) => Os.map(orbitals => rowsOf(orbitals, index));
        this.eachBlock((block, phi) => {
            const o = rows(block);
            const { f, size } = this.potentialOnBlock(block, phi, o, Os);
            add(block, phi, this.components, o, s => f + 8 * s * size);
        }, { more: 1 });
        this.eachBlock((block, phi) => add(block, phi, 4, rows(block), () => block.f), { more: 1, grid: this.nonlocal?.grid ?? [] });
    }

    // ---------------------------------------------------------------- Hessian

    // From this part's pairs of basis functions: second derivatives contracted with
    // the densities; derivatives of the overlap and Fock matrices at fixed density,
    // times the orbitals (SO and FO, n3 × n × no for each spin); derivatives d of
    // (P|μν) D_μν (n3 × naux); and dipoles of D·(μ|r|ν). products as from
    // exchangeDerivatives.
    derivatives({ D, W, c, Os, Cs }) {
        const { n } = this.basis;
        const naux = this.aux.n;
        const n3 = 3 * this.atoms.length;
        return scoped(() => {
            const [hess, dipoles, d] = [zeros64(n3 * n3), zeros64(3 * n3), zeros64(n3 * naux)];
            const matrices = Os.map(({ O, no }) => ({ no, o: put64(O), SO: zeros64(n3 * n * no), FO: zeros64(n3 * n * no) }));
            const factors = this.densityFactors({ Os, Cs, c });
            for (const [a, b] of this.pairs) {
                scoped(() => {
                    const dBlock = this.pairBlock(D, a, b);
                    kernels.oneElectronHessian(a, b, dBlock, this.pairBlock(W, a, b), hess);
                    kernels.dipoleDerivative(a, b, dBlock, dipoles);
                    const [A, B] = [this.basis.groups[a], this.basis.groups[b]];
                    const [potential, sums] = [alloc64((3 + n3) * A.size * B.size), alloc64(6 * naux)];
                    scoped(() => kernels.threeCenterHessian(a, b, this.pairDensity(a, b, D, factors), dBlock, factors.c, hess, potential, sums));
                    this.matrixDerivatives(a, b, potential, matrices);
                    this.densityDerivatives(a, b, sums, d);
                });
            }
            const products = this.exchangeDerivatives(factors.spins.map(spin => ({ ...spin, C: put64(Cs[spin.s]), FO: matrices[spin.s].FO })));
            const collect = name => matrices.map(m => read(m[name], n3 * n * m.no));
            return { hess: read(hess, n3 * n3), dipoles: read(dipoles, 3 * n3), d: read(d, n3 * naux), products, SO: collect('SO'), FO: collect('FO') };
        });
    }

    // Derivatives of the blocks of S, and of h + J at fixed density: by A directly, by B
    // as T − A, where T moves both, and by the center C of the operator as −T. potential: from
    // threeCenterHessian
    matrixDerivatives(a, b, potential, matrices) {
        const [A, B] = [this.basis.groups[a], this.basis.groups[b]];
        const { n } = this.basis;
        const natom = this.atoms.length;
        const n3 = 3 * natom;
        const size = A.size * B.size;
        const count = 9 + n3;
        scoped(() => {
            const one = alloc64(count * size);
            kernels.oneElectronDerivative(a, b, one);
            const [Sx, Fx] = [zeros64(n3 * size), zeros64(n3 * size)];
            for (let k = 0; k < 3; k++) {
                const [o, S, F, J] = [f64(one, count * size), f64(Sx, n3 * size), f64(Fx, n3 * size), f64(potential, (3 + n3) * size)];
                const row = (M, i) => partOf(M, i, size);
                const [xA, xB] = [3 * A.atom + k, 3 * B.atom + k];
                axpy(1, row(o, k), row(S, xA));
                axpy(-1, row(o, k), row(S, xB));
                for (const byA of [row(o, 3 + k), row(o, 6 + k), row(J, k)]) {
                    axpy(1, byA, row(F, xA));
                    axpy(-1, byA, row(F, xB));
                }
                for (let C = 0; C < natom; C++) for (const byT of [row(o, 9 + 3 * C + k), row(J, 3 + 3 * C + k)]) {
                    axpy(1, byT, row(F, xB));
                    axpy(-1, byT, row(F, 3 * C + k));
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

    // Add the derivatives of (P|μν) D_μν to d (n3 × naux). sums: from threeCenterHessian
    densityDerivatives(a, b, sums, d) {
        const [A, B] = [this.basis.groups[a], this.basis.groups[b]];
        const { first } = this.aux;
        const naux = this.aux.n;
        const [s, out] = [f64(sums, 6 * naux), f64(d, 3 * this.atoms.length * naux)];
        for (let k = 0; k < 3; k++) {
            const [byA, byT] = [partOf(s, k, naux), partOf(s, 3 + k, naux)];
            axpy(1, byA, partOf(out, 3 * A.atom + k, naux));
            axpy(-1, byA, partOf(out, 3 * B.atom + k, naux));
            axpy(1, byT, partOf(out, 3 * B.atom + k, naux));
            this.atoms.forEach((_, C) => axpy(-1, byT.subarray(first[C], first[C + 1]), partOf(out, 3 * C + k, naux).subarray(first[C])));
        }
    }

    // The exchange part −Σ_νP (μν|P)^(x) Y_νi^P of FO, and derivatives of (ij|P). With μ
    // moving alone in M_μν^P = (∂μ ν|P),
    //
    //   (μν|P)^(x) = M_μν^P [μ on x] + M_νμ^P [ν on x] − (M_μν^P + M_νμ^P) [P on x],
    //
    // so this part takes some of the functions μ, with all ν. Returns for each atom of
    // theirs { atom, pieces }: Σ_μν (O_μi O_νj + O_μj O_νi) M_μν^P with μ on that atom, as
    // 3 × pairs ij × naux for each part that looks after pairs and each spin.
    // The products are in single precision.
    exchangeDerivatives(spins) {
        const { groups, n } = this.basis;
        const { first } = this.aux;
        const naux = this.aux.n;
        const n3 = 3 * this.atoms.length;
        const [from, to] = slice(n, this.part, this.parts);
        const single = (at, size) => {
            const to = alloc32(size);
            f32(to, size).set(f64(at, size));
            return to;
        };
        const mine = spins.length ? groups.map((g, a) => ({ ...g, a })).filter(g => g.start >= from && g.start < to) : [];
        return Array.from(new Set(mine.map(g => g.atom)), atom => scoped(() => {
            const own = mine.filter(g => g.atom === atom);
            const { start } = own[0];
            const count = own.reduce((sum, g) => sum + g.size, 0);
            // H_μj^P = Σ_ν O_νj M_μν^P along x, y, z; and E, the part of FO from moving P
            const work = spins.map(({ o, C, Y, no, ...spin }) => ({
                ...spin, no, o: single(o, n * no), C: single(C, no * no * naux), Y: single(Y + 8 * start * no * naux, count * no * naux),
                H: zeros64(3 * count * no * naux), E: zeros64(n3 * n * no),
            }));
            const eachAtom = use => this.atoms.forEach((_, C) => use(first[C], first[C + 1] - first[C], 8 * 3 * C * n));
            for (const { a, size, start: mu } of own) {
                scoped(() => {
                    const M = alloc32(3 * size * n * naux);
                    scoped(() => {
                        const exact = alloc64(3 * size * n * naux);
                        kernels.firstDerivative(a, groups.length, n, exact);
                        f32(M, 3 * size * n * naux).set(f64(exact, 3 * size * n * naux));
                    });
                    for (const { no, o, Y, H, E } of work) {
                        for (let k = 0; k < 3; k++) {
                            for (let i = 0; i < size; i++) {
                                const m = M + 4 * (k * size + i) * n * naux;
                                kernels.gemmSingle(no, n, naux, 1, o, 1, no, m, naux, 1, H + 8 * (k * count + mu - start + i) * no * naux, naux);
                                eachAtom((p0, np, at) => kernels.gemmSingle(n, np, no, 1, m + 4 * p0, naux, 1,
                                    Y + 4 * ((mu - start + i) * no * naux + p0), 1, naux, E + (at + 8 * k * n) * no, no));
                            }
                        }
                    }
                });
            }
            const pieces = Array.from({ length: this.parts }, () => []);
            for (const { s, no, o, C, H, E, FO } of work) {
                const T = zeros64(3 * no * no * naux);
                const rounded = single(H, 3 * count * no * naux);
                for (let k = 0; k < 3; k++) {
                    const h = rounded + 4 * k * count * no * naux;
                    for (let j = 0; j < no; j++) {
                        eachAtom((p0, np, at) => kernels.gemmSingle(count, np, no, 1, h + 4 * (j * naux + p0), no * naux, 1,
                            C + 4 * (j * no * naux + p0), 1, naux, E + (at + 8 * (k * n + start)) * no, no));
                    }
                    kernels.gemmSingle(no, count, no * naux, 1, o + 4 * start * no, 1, no, h, no * naux, 1, T + 8 * k * no * no * naux, no * naux);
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

    // Changes of the fitted integrals of this part's pairs ij when the atoms move: s, the
    // rows of integrals (ij|P)' − J' C_ij turned into B, where J = (P|Q) and (ij|P)' comes from
    // the products of all engines for these pairs. In the first part, also the same of the
    // density, from d and c. If the repulsion K for exchange is another one, then also g, from
    // K' C − J' C~. All are cut into a piece for each slice of Q. plain: C = J⁻¹ (P|ij) of
    // each spin, and Cs: C~ = J⁻¹ K C.
    fitDerivatives({ fit, c, plain, Cs, d, products }) {
        const { atoms } = this;
        const { first } = this.aux;
        const naux = this.aux.n;
        const n3 = 3 * atoms.length;
        return scoped(() => {
            const metrics = [0, ...(fit.V ? [fit.omega] : [])].map(omega => {
                const M = alloc64(3 * naux * naux);
                kernels.metricDerivative(omega, M);
                return M;
            });
            // v += factor M' C, for rows of coefficients C
            const add = (factor, M, rows, C, v) => {
                for (let x = 0; x < n3; x++) {
                    const [A, k] = [Math.floor(x / 3), x % 3];
                    const p0 = first[A];
                    const np = first[A + 1] - p0;
                    const Mk = M + 8 * k * naux * naux;
                    const to = v + 8 * x * rows * naux;
                    kernels.gemm(rows, naux, np, factor, C, naux, 1, Mk + 8 * p0 * naux, 1, naux, to + 8 * p0, naux);
                    kernels.gemm(rows, np, naux, -factor, C + 8 * p0, naux, 1, Mk + 8 * p0, 1, naux, to, naux);
                }
            };
            const pieces = (rows, v) => {
                toFitted(fit, n3 * rows, v);
                return cut(f64(v, n3 * rows * naux), naux, this.parts);
            };
            const J = d ? scoped(() => {
                const v = put64(d);
                add(-1, metrics[0], 1, put64(c), v);
                return pieces(1, v);
            }) : null;
            const found = plain.map((C, s) => scoped(() => {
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
                const rowsOfPairs = from => {
                    const rows = new Float64Array(size);
                    list.forEach(([i, j], r) => rows.set(partOf(from, i * no + j, naux), r * naux));
                    return rows;
                };
                const own = put64(rowsOfPairs(C));
                add(-1, metrics[0], list.length, own, at);
                const S = pieces(list.length, at);
                if (!fit.V) return { S, G: null };
                const g = zeros64(n3 * size);
                const change = rowsOfPairs(Cs[s]).map(x => -x);
                axpy(fit.x, f64(own, size), change);
                add(1, metrics[0], list.length, put64(change), g);
                add(fit.y, metrics[1], list.length, own, g);
                return { S, G: pieces(list.length, g) };
            }));
            return Array.from({ length: this.parts }, (_, part) => ({
                J: J?.[part] ?? null, S: found.map(p => p?.S[part] ?? null), G: found.map(p => p?.G?.[part] ?? null),
            }));
        });
    }

    // Contributions of the fitting to the Hessian and to FO, for this slice of Q. The second
    // derivative of the exchange energy of a pair ij is s^x w s^y + s^x g^y + g^x s^y, with the
    // weights w; and that of its potential for the orbitals has w s^x + g^x. potential, if there is
    // a solvent, takes the place of the s^x of the density in FO.
    fittedHessian({ Os, parts }) {
        const { n } = this.basis;
        const { nq } = this;
        const n3 = 3 * this.atoms.length;
        const both = Os.length === 1 ? 2 : 1;
        return scoped(() => {
            const hess = zeros64(n3 * n3);
            const sJ = put64(parts[0].J);
            const potential = parts[0].potential ? put64(parts[0].potential) : sJ;
            kernels.gemm(n3, nq, n3, 1, sJ, nq, 1, sJ, 1, nq, hess, n3);
            const w = read(this.weights, nq);
            const FO = Os.map(({ O, no }, s) => scoped(() => {
                if (!no) return new Float64Array(0);
                const size = no * no * nq;
                const [out, Y] = [zeros64(n3 * n * no), alloc64(n * no * nq)];
                kernels.halfTransform(n, no, nq, this.B, put64(O), Y);
                kernels.gemm(n3, nq, n * no, 1, potential, nq, 1, Y, 1, nq, out, n * no);
                if (parts.some(p => p.S[s])) {
                    // All w s_ij^x + g_ij^x for one x; and for all x those with i ≥ j, which
                    // count twice unless i = j
                    const half = no * (no + 1) / 2 * nq;
                    const long = parts.some(p => p.G[s]);
                    const R = alloc64(size);
                    const H = alloc64(n3 * half);
                    const H2 = long ? alloc64(n3 * half) : H;
                    const lists = parts.map((_, part) => occupiedPairs(no, part, this.parts));
                    const mixed = new Float64Array(nq);
                    for (let x = 0; x < n3; x++) {
                        const [all, to, to2] = [f64(R, size), f64(H + 8 * x * half, half), f64(H2 + 8 * x * half, half)];
                        let at = 0;
                        lists.forEach((list, part) => list.forEach(([i, j], r) => {
                            const [row, g] = [parts[part].S[s], parts[part].G[s]].map(M => M && partOf(M, x * list.length + r, nq));
                            const factor = i === j ? 1 : Math.SQRT2;
                            for (let q = 0; q < nq; q++, at++) {
                                mixed[q] = w[q] * row[q] + (long ? g[q] : 0);
                                to[at] = factor * row[q];
                                if (long) to2[at] = factor * (mixed[q] + g[q]);
                            }
                            all.set(mixed, (i * no + j) * nq);
                            all.set(mixed, (j * no + i) * nq);
                        }));
                        kernels.gemm(n, no * nq, no, -1, Y, no * nq, 1, R, 1, no * nq, out + 8 * x * n * no, no);
                    }
                    // Without another repulsion, all weights are the same. The caller adds the
                    // other half of what is not symmetric here.
                    kernels.gemm(n3, half, n3, long ? -both : -both * w[0], H, half, 1, H2, 1, half, hess, n3);
                }
                return read(out, n3 * n * no);
            }));
            return { hess: read(hess, n3 * n3), FO };
        });
    }

    // Add to hess and FO (for each spin) what a block of points gives for the potentials f of
    // the spins, of nq quantities. The change of f is up to change({ coordinates, nx, drho, psi,
    // h, F }): for the nx coordinates of the atoms with functions there, it gets the changes
    // drho of the density (nx × spins × nq × points), with the orbitals psi, and can add to
    // the parts h (nx × nx) and F[spin] (nx × functions × no), all in kernel memory.
    blockHessian(block, phi, Os, nq, f, hess, FO, change) {
        const { n, atomOf } = this.basis;
        const n3 = 3 * this.atoms.length;
        const { index, n: np } = block;
        const nf = index.length;
        const own = atomsIn(index, atomOf);
        const coordinates = own.flatMap(({ atom }) => [3 * atom, 3 * atom + 1, 3 * atom + 2]);
        const nx = coordinates.length;
        const o = Os.map(orbitals => rowsOf(orbitals, index));
        const [h, F] = [zeros64(nx * nx), Os.map(({ no }) => zeros64(nx * nf * no))];
        const [drho, psi] = [alloc64(nx * Os.length * nq * np), Os.map(({ no }) => alloc64(4 * no * np))];
        kernels.potentialHessian(own.length, put32([...own.map(({ from }) => from), nf]), nf, np, nq, Os.length, phi, put32(Os.map(({ no }) => no)), put32(o), f, h, put32(F), drho, put32(psi));
        change({ coordinates, nx, drho, psi, h, F });
        const values = f64(h, nx * nx);
        coordinates.forEach((x, i) => coordinates.forEach((y, j) => { hess[x * n3 + y] += values[i * nx + j]; }));
        Os.forEach(({ no }, s) => coordinates.forEach((x, i) => {
            const [rows, target] = [f64(F[s] + 8 * i * nf * no, nf * no), partOf(FO[s], x, n * no)];
            index.forEach((row, r) => axpy(1, partOf(rows, r, no), partOf(target, row, no)));
        }));
    }

    // Exchange–correlation contributions to the Hessian and to FO. Like the
    // gradient, without those from the motion of the grid; and without what a function adds when
    // it moves twice (see balance in hessian.js). This may return a promise.
    gridHessian({ Os }) {
        const work = this.grid.reduce((sum, { index, n }) => sum + n * index.length, 0) * 3 * this.atoms.length * Os.reduce((sum, { no }) => sum + no, 0);
        return this.mayUseGpu && work > WORTH_GPU ? this.gridHessianOnGpu(Os) : this.gridHessianHere(Os);
    }

    async gridHessianOnGpu(Os) {
        try {
            this.gpu ??= await startGpu();
            if (!this.gpu) return this.gridHessianHere(Os);
            // Both are on their way before this waits, as another task may take over then
            const check = this.gpu.hessianChecked ? null : this.checkHessian(Os);
            const [found] = await Promise.all([this.sendHessian(Os, this.grid), check]);
            this.gpu.hessianChecked = true;
            return found;
        } catch {
            return this.gridHessianHere(Os);            // go on without it
        }
    }

    // The same for some blocks. All of the work is on its way when this returns a promise
    sendHessian(Os, some) {
        const { components } = this;
        const spins = Os.length;
        const grid = some.map(block => ({ ...block, atoms: atomsIn(block.index, this.basis.atomOf) }));
        const mine = GpuHessian.make(this.gpu, this.atoms, this.basis, grid, this.parts, Os);
        if (!mine) throw new Error('not possible');
        try {
            const { points, starts } = mine;
            const potentials = mine.potentials(spins);
            const K = new Float32Array((PARTS * spins) ** 2 * points);
            let b = 0;
            this.eachBlock((block, phi) => {
                const { rho, f, size } = this.potentialOnBlock(block, phi, Os.map(orbitals => rowsOf(orbitals, block.index)), Os);
                potentials.set(b, components, f64(f, spins * size));
                const second = alloc64(SECOND * block.n);
                this.secondDerivatives(block, spins, rho, second);
                setMatrices(K, points, starts[b++], block.n, components, spins, false, rho, second);
            }, { grid });
            return mine.compute(potentials.f, K).finally(() => mine.destroy());
        } catch (err) {
            mine.destroy();
            throw err;
        }
    }

    // Compare a block with the kernels, in case the browser or a driver gets something wrong
    async checkHessian(Os) {
        const sorted = [...this.grid].sort((a, b) => a.n * a.index.length - b.n * b.index.length);
        const some = [sorted[sorted.length >> 1]];
        const doing = this.sendHessian(Os, some);
        const right = this.gridHessianHere(Os, some);
        const found = await doing;
        const same = (a, b) => {
            const most = 1e-4 * a.reduce((m, x) => Math.max(m, Math.abs(x)), 0);
            return a.every((x, k) => Math.abs(x - b[k]) <= most);
        };
        if (!same(right.hess, found.hess) || !right.FO.every((F, s) => same(F, found.FO[s]))) throw new Error('wrong results');
    }

    gridHessianHere(Os, grid = this.grid) {
        const n3 = 3 * this.atoms.length;
        const hess = new Float64Array(n3 * n3);
        const FO = Os.map(({ no }) => new Float64Array(n3 * this.basis.n * no));
        const spins = Os.length;
        this.eachBlock((block, phi) => {
            const { index, n: np } = block;
            const nf = index.length;
            const { rho, f, size } = this.potentialOnBlock(block, phi, Os.map(orbitals => rowsOf(orbitals, index)), Os);
            this.blockHessian(block, phi, Os, this.components, f, hess, FO, ({ nx, drho, psi, h, F }) => {
                const [second, df] = [alloc64(SECOND * np), alloc64(nx * spins * size)];
                this.secondDerivatives(block, spins, rho, second);
                kernels.functionalResponse(nx, np, this.components, spins, 0, rho, second, drho, df);
                kernels.gemm(nx, spins * size, nx, spins === 1 ? 2 : 1, drho, spins * size, 1, df, 1, spins * size, h, nx);
                const [all, nos] = [put32(Array.from({ length: nf }, (_, i) => i)), put32(Os.map(({ no }) => no))];
                kernels.changesOfPotential(nx, spins, nf, nf, all, np, this.components, phi, nos, put32(psi), df, put32(F));
            });
        }, { more: 1, grid });
        return { hess, FO };
    }

    // The same for the nonlocal correlation, with changes of its points for nonlocalProducts
    nonlocalMotion({ Os }) {
        const n3 = 3 * this.atoms.length;
        const hess = new Float64Array(n3 * n3);
        const FO = Os.map(({ no }) => new Float64Array(n3 * this.basis.n * no));
        const changes = this.collectChanges(n3, 1, (block, phi, d) => {
            const size = 4 * block.n;
            const f = alloc64(Os.length * size);
            Os.forEach((_, s) => copy(f + 8 * s * size, block.f, size));
            this.blockHessian(block, phi, Os, 4, f, hess, FO, ({ coordinates, nx, drho }) => {
                const total = zeros64(nx * size);
                addSpins(nx, Os.length, size, drho, total);
                coordinates.forEach((x, i) => copy(d + 8 * x * size, total + 8 * i * size, size));
            });
        });
        return { hess, FO, changes };
    }
}
