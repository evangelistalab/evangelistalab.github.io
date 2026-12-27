// The parts of properties that are shared among engines: potentials and moments of the
// density, and the response to a magnetic field (see magnetic.js). Matrices for a field
// along x, y and z are real and antisymmetric, without a factor i.

import { DerivativeEngine } from './engine-derivatives.js';
import { rowsOf } from './engine.js';
import { evaluateLayers } from './fields.js';
import { axpy, density, part as partOf, stack } from './linalg.js';
import { position } from './vectors.js';
import { alloc64, f64, kernels, put64, read, scoped, zeros64 } from './native.js';

export class PropertyEngine extends DerivativeEngine {
    // This part of ⟨μ|∇|ν⟩ and of ⟨μ|r_k ∇_l + ∇_l r_k|ν⟩ / 2, 12 × n × n with only one side of
    // the diagonal
    momentum() {
        return this.blocks(12, kernels.momentum);
    }

    // Some layers of a field to plot (see fields.js)
    field({ field, box, layers }) {
        return evaluateLayers(this, field, box, layers);
    }

    // From this part's pairs: derivatives by a magnetic field of the overlap S and of the
    // one-electron and Coulomb matrices H, 3 × n × n with only one side of the diagonal;
    // and for the exchange of each spin, X = Σ_λiP (μλ|P)' O_λi C_ij^P, 3 × n × no, and
    // A = Σ_μν O_μi (μν|P)' O_νj, 3 × no × no × naux.
    magneticMatrices({ c, Os, Cs }) {
        const { groups, n } = this.basis;
        const naux = this.aux.n;
        const [S, H] = [new Float64Array(3 * n * n), new Float64Array(3 * n * n)];
        return scoped(() => {
            const factors = this.densityFactors({ Os, Cs, c });
            const spins = factors.spins.map(({ s, no, o, Y }) => ({ s, no, o, Y, X: zeros64(3 * n * no), A: zeros64(3 * no * no * naux) }));
            for (const a of new Set(this.pairs.map(pair => pair[0]))) {
                const A = groups[a];
                scoped(() => {
                    // Σ_ν (μν|P)' O_νj for the functions μ of A
                    const halves = spins.map(({ no }) => zeros64(3 * A.size * no * naux));
                    for (const [, b] of this.pairs.filter(pair => pair[0] === a)) scoped(() => this.magneticPair(a, b, factors.c, spins, halves, S, H));
                    spins.forEach(({ no, o, A: out }, k) => {
                        for (let q = 0; q < 3; q++) {
                            kernels.gemm(no, A.size, no * naux, 1, o + 8 * A.start * no, 1, no, halves[k] + 8 * q * A.size * no * naux, no * naux, 1, out + 8 * q * no * no * naux, no * naux);
                        }
                    });
                });
            }
            const exchange = Os.map(() => null);
            for (const { s, no, X, A } of spins) {
                // This has (iμ|P)' O_μj only for the pairs on one side; the others are the negative
                const [half, all] = [f64(A, 3 * no * no * naux), new Float64Array(3 * no * no * naux)];
                for (let q = 0; q < 3; q++) for (let i = 0; i < no; i++) for (let j = 0; j < no; j++) {
                    const [ij, ji, out] = [[i, j], [j, i], [i, j]].map(([u, v], k) => partOf(k === 2 ? all : half, (q * no + u) * no + v, naux));
                    for (let p = 0; p < naux; p++) out[p] = ij[p] - ji[p];
                }
                exchange[s] = { X: read(X, 3 * n * no), A: all };
            }
            return { S, H, exchange };
        });
    }

    magneticPair(a, b, c, spins, halves, S, H) {
        const { groups, n } = this.basis;
        const naux = this.aux.n;
        const [A, B] = [groups[a], groups[b]];
        const size = A.size * B.size;
        const one = alloc64(6 * size);
        kernels.magneticOneElectron(a, b, one);
        if (A.atom !== B.atom) {
            const three = alloc64(3 * size * naux);
            kernels.magneticThreeCenter(a, b, three);
            kernels.gemv(3 * size, naux, three, c, one + 8 * 3 * size);
            spins.forEach(({ no, o, Y, X }, s) => {
                for (let q = 0; q < 3; q++) {
                    const T = three + 8 * q * size * naux;
                    // X from both sides of the diagonal
                    for (let j = 0; j < B.size; j++) {
                        kernels.gemm(A.size, naux, no, 1, T + 8 * j * naux, B.size * naux, 1, Y + 8 * (B.start + j) * no * naux, 1, naux, X + 8 * (q * n + A.start) * no, no);
                    }
                    for (let i = 0; i < A.size; i++) {
                        kernels.gemm(B.size, naux, no, -1, T + 8 * i * B.size * naux, naux, 1, Y + 8 * (A.start + i) * no * naux, 1, naux, X + 8 * (q * n + B.start) * no, no);
                        kernels.gemm(no, B.size, naux, 1, o + 8 * B.start * no, 1, no, T + 8 * i * B.size * naux, naux, 1, halves[s] + 8 * (q * A.size + i) * no * naux, naux);
                    }
                }
            });
        }
        const values = f64(one, 6 * size);
        [S, H].forEach((M, m) => {
            for (let q = 0; q < 3; q++) {
                for (let i = 0; i < A.size; i++) M.set(partOf(values, (3 * m + q) * A.size + i, B.size), (q * n + A.start + i) * n + B.start);
            }
        });
    }

    // For each spin, matrices of the exchange–correlation potential for a magnetic field, 3 ×
    // n × n: half of the potential times each coordinate, with its action on the coordinate
    // itself, to add to its transpose; and turning, from kernels.kineticMoments, or null if the
    // functional does not depend on the density of the kinetic energy
    potentialMoments({ Os }) {
        const { n } = this.basis;
        const Ms = Os.map(() => ({ moments: new Float64Array(3 * n * n), turning: this.components > 4 ? new Float64Array(3 * n * n) : null }));
        const add = (block, phi, nq, fOf) => {
            const { index, n: np } = block;
            const nf = index.length;
            const size = nq * np;
            const own = alloc64(size);
            Ms.forEach(({ moments, turning }, s) => {
                ['x', 'y', 'z'].forEach((axis, q) => scoped(() => {
                    const v = zeros64(nf * nf);
                    const [from, to, r] = [f64(fOf(s), size), f64(own, size), f64(block[axis], np)];
                    for (let k = 0; k < size; k++) to[k] = r[k % np] * from[k];
                    for (let k = 0; k < np; k++) to[k] += from[(q + 1) * np + k];
                    kernels.potentialMatrix(0, nf, np, phi, nq, own, v);
                    this.addBlock(v, index, partOf(moments, q, n * n));
                }));
                if (turning && nq > 4) scoped(() => {
                    const N = zeros64(3 * nf * nf);
                    kernels.kineticMoments(nf, np, phi, this.pointsOf(block), this.centersOf(index), fOf(s) + 8 * 4 * np, N);
                    for (let q = 0; q < 3; q++) this.addBlock(N + 8 * q * nf * nf, index, partOf(turning, q, n * n));
                });
            });
        };
        this.eachBlock((block, phi) => {
            const { f, size } = this.potentialOnBlock(block, phi, Os.map(orbitals => rowsOf(orbitals, block.index)), Os);
            add(block, phi, this.components, s => f + 8 * s * size);
        });
        if (this.nonlocal) this.eachBlock((block, phi) => add(block, phi, 4, () => block.f), { grid: this.nonlocal.grid });
        return Ms;
    }

    // x, y, z of the points of a block, 3 × points, and the places of some functions
    pointsOf({ x, y, z, n }) {
        return put64(Float64Array.from([x, y, z].flatMap(at => Array.from(f64(at, n)))));
    }

    centersOf(index) {
        return put64(Float64Array.from(Array.from(index).flatMap(i => position(this.atoms[this.basis.atomOf[i]]))));
    }

    // What the density of the kinetic energy adds to the magnetic shielding tensors at some
    // points, [x, y, z, ...]: 9 numbers for each, from kernels.currentMoments, for orbitals Os
    // and changes D1s of the density of each spin by the field, 3 × n × n
    currentMoments({ Os, D1s, points }) {
        const { n } = this.basis;
        const out = new Float64Array(3 * points.length);
        if (this.components < 5) return out;
        const both = Os.length === 1 ? 2 : 1;
        const Ds = Os.map(({ O, no }) => density(O, n, no));
        this.eachBlock((block, phi) => {
            const { index, n: np } = block;
            const nf = index.length;
            const { f, size } = this.potentialOnBlock(block, phi, Os.map(orbitals => rowsOf(orbitals, index)), Os);
            const [at, centers, places, sums] = [this.pointsOf(block), this.centersOf(index), put64(points), zeros64(out.length)];
            const between = M => {
                const some = new Float64Array(nf * nf);
                for (let i = 0; i < nf; i++) for (let j = 0; j < nf; j++) some[i * nf + j] = M[index[i] * n + index[j]];
                return some;
            };
            Ds.forEach((D, s) => scoped(() => {
                const D1 = put64(stack([0, 1, 2].map(q => between(partOf(D1s[s], q, n * n)))));
                kernels.currentMoments(nf, np, phi, at, centers, put64(between(D)), D1, f + 8 * (s * size + 4 * np), points.length / 3, places, sums);
            }));
            axpy(both, f64(sums, out.length), out);
        });
        return out;
    }

    // This part of the magnetic shielding tensors at some points, [x, y, z, ...]: from
    // kernels.shielding, for the density D and its derivatives D1 by the field, 3 × n × n
    shielding({ D, D1, points }) {
        const { n } = this.basis;
        const count = points.length / 3;
        return scoped(() => {
            const [at, out] = [put64(points), zeros64(18 * count)];
            for (const [a, b] of this.pairs) {
                scoped(() => {
                    const d = this.pairBlock(D, a, b);
                    const size = this.basis.groups[a].size * this.basis.groups[b].size;
                    const d1 = alloc64(3 * size);
                    for (let q = 0; q < 3; q++) scoped(() => f64(d1 + 8 * q * size, size).set(f64(this.pairBlock(partOf(D1, q, n * n), a, b), size)));
                    kernels.shielding(a, b, d, d1, count, at, out);
                });
            }
            return read(out, 18 * count);
        });
    }

    // This part of the matrices of kernels.nuclearMoments for a point [x, y, z], 9 × n × n with
    // only one side of the diagonal
    nuclearMoments({ point }) {
        return scoped(() => {
            const at = put64(point);
            return this.blocks(9, (a, b, out) => kernels.nuclearMoments(a, b, 1, at, out));
        });
    }

    // This part of ∫ρ e_K · e_L for all pairs of some points, points × points, with e = (r − R) / |r − R|³
    fieldProducts({ Os, points }) {
        const count = points.length / 3;
        const out = new Float64Array(count * count);
        const both = Os.length === 1 ? 2 : 1;
        this.eachBlock((block, phi) => {
            const { index, n: np } = block;
            const rho = Os.map(orbitals => {
                const at = alloc64(np);
                kernels.density(index.length, np, orbitals.no, rowsOf(orbitals, index), phi, 1, at);
                return read(at, np);
            });
            const [x, y, z, w] = [block.x, block.y, block.z, block.w].map(at => f64(at, np));
            const e = new Float64Array(3 * count);
            for (let k = 0; k < np; k++) {
                const weight = w[k] * both * rho.reduce((sum, r) => sum + r[k], 0);
                for (let K = 0; K < count; K++) {
                    const d = [x[k] - points[3 * K], y[k] - points[3 * K + 1], z[k] - points[3 * K + 2]];
                    const r3 = Math.hypot(...d) ** 3;
                    for (let q = 0; q < 3; q++) e[3 * K + q] = d[q] / r3;
                }
                for (let K = 0; K < count; K++) for (let L = 0; L < K; L++) {
                    out[K * count + L] += weight * (e[3 * K] * e[3 * L] + e[3 * K + 1] * e[3 * L + 1] + e[3 * K + 2] * e[3 * L + 2]);
                }
            }
        }, { grid: this.grid ?? this.blocksOf('medium').grid });
        return out;
    }

    // This part, for some densities, of their potential at some points with its second
    // derivatives there, 7 numbers for each point, and of their second moments, 6
    momentsAndFields({ Ds, points }) {
        const count = points.length / 3;
        return scoped(() => {
            const at = put64(points);
            return Ds.map(D => {
                const [fields, moments] = [zeros64(7 * count), zeros64(6)];
                for (const [a, b] of this.pairs) {
                    scoped(() => {
                        const d = this.pairBlock(D, a, b);
                        kernels.potentialAt(a, b, d, count, at, fields);
                        kernels.secondMoments(a, b, d, moments);
                    });
                }
                return { fields: read(fields, 7 * count), moments: read(moments, 6) };
            });
        });
    }

    // This part of the electrons of each spin that belong to each atom by Hirshfeld's
    // partition, natom for each spin: at every point, the density is shared in proportion to
    // those of the free atoms, { O, n, no } for each
    hirshfeld({ Os, free }) {
        const starts = free.map((_, A) => free.slice(0, A).reduce((sum, { n }) => sum + n, 0));
        const electrons = Os.map(() => new Float64Array(free.length));
        const { atomOf } = this.basis;
        scoped(() => this.eachBlock((block, phi) => {
            const { n: np, index } = block;
            const values = orbitals => {
                const rho = alloc64(np);
                kernels.density(orbitals.rows.length, np, orbitals.no, rowsOf(orbitals, orbitals.rows), orbitals.phi, 1, rho);
                return read(rho, np);
            };
            const weighted = Os.map(({ O, no }) => values({ O, no, rows: index, phi }));
            const w = f64(block.w, np);
            // The functions of an atom are next to each other
            const atoms = [...new Set(Array.from(index, i => atomOf[i]))].map(A => {
                const first = index.findIndex(i => atomOf[i] === A);
                const rows = index.filter(i => atomOf[i] === A).map(i => i - starts[A]);
                return { A, rho: values({ ...free[A], rows, phi: phi + 8 * first * np }) };
            });
            for (let k = 0; k < np; k++) {
                const sum = atoms.reduce((s, { rho }) => s + rho[k], 0);
                if (sum < 1e-20) continue;
                weighted.forEach((rho, s) => { for (const { A, rho: own } of atoms) electrons[s][A] += w[k] * rho[k] * own[k] / sum; });
            }
        }, { grid: this.grid ?? this.blocksOf('coarse').grid }));
        return electrons;
    }
}
