// The parts of the response of the orbitals that are shared among engines (see
// orbital-space.js). Vectors mix virtual orbitals V into the occupied ones O, by
// C1 = V x, which changes the density by C1 Oᵀ + O C1ᵀ and so the Fock matrix. All that
// is needed of this are the elements between a virtual and an occupied orbital.
//
// Exact exchange would dominate the cost. With enough memory, the integrals that give
// it are computed only once, (ab|ij) and (aj|ib) for all pairs of virtual and of
// occupied orbitals.

import { NonlocalEngine } from './engine-nonlocal.js';
import { rowsOf } from './engine.js';
import { alloc64, alloc32, copy, f32, f64, kernels, put32, put64, putSingle, read, scoped, zeros64, zerosSingle } from './native.js';
import { balance, slice } from './share.js';

const BLOCK = 64;                       // rows of a stored block, at least about
export const SECOND = 56;               // numbers per point of kernels.functionalSecond

// The pairs a ≥ b of virtual orbitals in blocks from ≤ a < to, b < to, each with the part
// that stores its integrals
function virtualBlocks(no, nv, parts) {
    const size = Math.max(1, Math.min(Math.round(BLOCK / no), Math.ceil(nv / (4 * parts))));
    const blocks = Array.from({ length: Math.ceil(nv / size) }, (_, k) => ({ from: k * size, to: Math.min((k + 1) * size, nv) }));
    const owner = balance(blocks.map(({ from, to }) => (to - from) * to), parts);
    return blocks.map((block, k) => ({ ...block, owner: owner[k] }));
}

export class ResponseEngine extends NonlocalEngine {
    // What the response needs over and over, for the occupied orbitals O that change and the
    // virtual ones V of each spin, with all occupied ones Os for the density, and with a grid of some level, if there is a functional; stays
    // until this is called again. exact: is there exact exchange? stored: how many matrices
    // to keep for it, 0, 1 (for A + B) or 2 (and A − B). If not 0, storeExchange has to follow.
    prepareResponse({ orbitals, Os, exact, level, stored }) {
        if (this.responseMemory !== null) kernels.release(this.responseMemory);
        const grid = level && (this.responseGrids[level] ??= this.blocksOf(level).grid);
        this.responseGrid = grid;
        this.responseMemory = kernels.mark();
        const { n } = this.basis;
        const { nq } = this;
        this.exact = exact;
        this.vectorSize = 0;
        this.reference = orbitals.map(({ O, V, no, nv }) => {
            const [o, v, Bij, Bai] = [put64(O), put64(V), alloc32(no * no * nq), alloc32(nv * no * nq)];
            if (no) kernels.orbitalPairs(n, no, nv, nq, this.B, o, v, Bij, Bai);
            const blocks = stored && no ? virtualBlocks(no, nv, this.parts).map(block => {
                const size = (block.to - block.from) * block.to * no * no;
                return block.owner === this.part ? { ...block, size, matrices: Array.from({ length: stored }, () => zerosSingle(size)) } : block;
            }) : null;
            const start = this.vectorSize;
            this.vectorSize += no * nv;
            return { o, v, no, nv, start, Bij, Bai, blocks };
        });
        for (const block of grid ?? []) {
            const size = this.components * block.n;
            block.response = { rho: alloc64(orbitals.length * size), second: alloc64(SECOND * block.n), psi: orbitals.map(({ no }) => alloc64(4 * no * block.n)) };
        }
        this.eachBlock((block, phi) => {
            const { index, n: np, response } = block;
            const o = orbitals.map(orbital => rowsOf(orbital, index));
            const { rho, size } = this.potentialOnBlock(block, phi, Os.map(all => rowsOf(all, index)), Os);
            copy(response.rho, rho, orbitals.length * size);
            this.secondDerivatives(block, orbitals.length, rho, response.second);
            orbitals.forEach(({ no }, s) => copy(response.psi[s], this.orbitalValues(index.length, np, no, o[s], phi), 4 * no * np));
        }, { grid });
    }

    // The fitted integrals of this engine for the matrices of all, in several rounds to
    // save memory: for each spin some of its fitting functions, width, with those for
    // everybody, and those for the blocks of each part
    exchangePieces({ round, rounds }) {
        const { n } = this.basis;
        const { nq } = this;
        const [first, last] = slice(nq, round, rounds);
        const width = last - first;
        return this.reference.map(({ v, no, nv, Bij, Bai, blocks }) => scoped(() => {
            const rows = (from, list) => {
                const out = new Float32Array(list.length * width);
                const all = f32(from, (Math.max(-1, ...list) + 1) * nq);
                list.forEach((row, r) => out.set(all.subarray(row * nq + first, row * nq + last), r * width));
                return out;
            };
            const pairs = Array.from({ length: no }, (_, i) => Array.from({ length: i + 1 }, (__, j) => i * no + j)).flat();
            // Each with the root of the weights for exchange
            const weigh = (count, at) => kernels.weighSingle(count, width, this.weights + 8 * first, 1, at);
            const [ij, ai] = [rows(Bij, pairs), rows(Bai, Array.from({ length: nv * no }, (_, k) => k))].map(all => scoped(() => {
                const at = putSingle(all);
                weigh(all.length / width, at);
                return f32(at, all.length).slice();
            }));
            const shared = { width, Bij: ij, Bai: ai };
            const Y = alloc32(n * nv * width);
            if (no) kernels.halfTransformSingle(n, nv, width, this.B + 8 * first, nq, v, Y);
            weigh(n * nv, Y);
            const own = Array.from({ length: this.parts }, (_, part) => (blocks ?? []).filter(b => b.owner === part).map(({ from, to }) => scoped(() => {
                const size = (to - from) * to * width;
                const Bab = alloc32(size);
                kernels.virtualPairs(n, nv, width, from, to, v, Y, Bab);
                return f32(Bab, size).slice();
            })));
            return { shared, own };
        }));
    }

    // Add what these give to the blocks of this engine. pieces: for each spin and part
    // { width, Bij, Bai, own }
    storeExchange({ pieces }) {
        this.reference.forEach(({ no, blocks }, s) => scoped(() => {
            const parts = pieces[s].map(({ width, Bij, Bai, own }) => ({ width, Bij: putSingle(Bij), Bai: putSingle(Bai), own: own.map(putSingle) }));
            (blocks ?? []).filter(b => b.matrices).forEach(({ from, to, size, matrices }, k) => scoped(() => {
                const [parallel, crossed] = [zerosSingle((to - from) * to * no * (no + 1) / 2), zerosSingle(size)];
                for (const { width, Bij, Bai, own } of parts) kernels.addPairs(no, from, to, width, own[k], Bij, Bai, parallel, crossed);
                kernels.storePairs(no, from, to, parallel, crossed, matrices[0], matrices[1] ?? 0);
            }));
        }));
    }

    // Weighted second derivatives of the functional on a block, out (SECOND × points)
    secondDerivatives({ n: np, w }, spins, rho, out) {
        scoped(() => kernels.functionalSecond(np, put64(this.method.terms), this.components, spins, w, rho, out));
    }

    // Change of the Fock matrices for count vectors X, as such vectors. For triplet, the
    // two spins of a closed shell change in opposite ways. With antisymmetric, there is a
    // second result, for density changes C1 Oᵀ − O C1ᵀ, which only exchange sees,
    // or this is the only one, without symmetric. rough: without the functional.
    response({ X, count, triplet = false, symmetric = true, antisymmetric = false, rough = false }) {
        const { n } = this.basis;
        const { exact, nq, reference, vectorSize: size } = this;
        return scoped(() => {
            const [x, single] = [put64(X), putSingle(X)];
            const results = [symmetric, antisymmetric].map(wanted => (wanted ? zeros64(X.length) : 0));
            const useGrid = this.responseGrid && symmetric && !rough;
            const C1s = reference.map(({ v, no, nv, start, blocks }) => {
                if (!useGrid && (!exact || blocks)) return 0;
                const C1 = zeros64(count * n * no);
                for (let y = 0; y < count && no; y++) kernels.gemm(n, nv, no, 1, v, nv, 1, x + 8 * (y * size + start), no, 1, C1 + 8 * y * n * no, no);
                return C1;
            });
            if (symmetric && !triplet) {
                const spins = reference.map(({ no, nv, start, Bai }) => ({ pairs: no * nv, B: Bai, x: single + 4 * start, outs: [{ pairs: no * nv, B: Bai, to: results[0] + 8 * start }] }));
                this.coulombResponse(count, size, spins);
            }
            if (exact) reference.forEach(({ o, v, no, nv, start, Bij, Bai, blocks }, s) => {
                if (!no) return;
                if (blocks) {
                    for (const { from, to, matrices } of blocks) {
                        results.forEach((result, k) => matrices && result && kernels.applyPairs(count, size, no, from, to, matrices[k], single + 4 * start, result + 8 * start));
                    }
                } else {
                    for (let y = 0; y < count; y++) {
                        const [sum, difference] = results.map(result => result && result + 8 * (y * size + start));
                        kernels.exchangeResponse(n, no, nv, nq, this.weights, this.B, o, v, C1s[s] + 8 * y * n * no, Bij, Bai, sum, difference);
                    }
                }
            });
            if (useGrid) this.gridChange(count, C1s, triplet).forEach((change, s) => {
                const { v, no, nv, start } = reference[s];
                for (let y = 0; y < count && no; y++) kernels.gemm(nv, n, no, 1, v, 1, nv, change + 8 * y * n * no, no, 1, results[0] + 8 * (y * size + start), no);
            });
            return results.filter(Boolean).map(result => read(result, X.length));
        });
    }

    // The same for changes C1 = O s of the occupied orbitals among each other, with count
    // symmetric matrices s for each spin. Returns { virtual: vectors, occupied: matrices as
    // Ss, between two occupied orbitals }. antisymmetric: for such matrices instead, which
    // only exchange sees.
    responseWithin({ Ss, count, antisymmetric = false }) {
        const { n } = this.basis;
        const { exact, nq, reference, vectorSize: size } = this;
        return scoped(() => {
            const virtual = zeros64(count * size);
            const spins = reference.map(({ o, no, nv, start, Bij, Bai }, s) => {
                const [S, occupied, C1] = [put64(Ss[s]), zeros64(count * no * no), zeros64(count * n * no)];
                for (let y = 0; y < count && no; y++) {
                    const at = 8 * y * no * no;
                    kernels.gemm(n, no, no, 1, o, no, 1, S + at, no, 1, C1 + 8 * y * n * no, no);
                    if (exact) kernels.exchangeWithin(no, nv, nq, this.weights, S + at, Bij, Bai, occupied + at, virtual + 8 * (y * size + start));
                }
                return { occupied, C1, pairs: no * no, B: Bij, x: putSingle(Ss[s]), outs: [
                    { pairs: no * no, B: Bij, to: occupied, ld: no * no }, { pairs: nv * no, B: Bai, to: virtual + 8 * start },
                ] };
            });
            if (!antisymmetric) this.coulombResponse(count, size, spins.map(spin => ({ ...spin, ld: spin.pairs })));
            if (!antisymmetric) this.gridChange(count, spins.map(({ C1 }) => C1)).forEach((change, s) => {
                const { o, v, no, nv, start } = reference[s];
                for (let y = 0; y < count && no; y++) {
                    const from = change + 8 * y * n * no;
                    kernels.gemm(no, n, no, 1, o, 1, no, from, no, 1, spins[s].occupied + 8 * y * no * no, no);
                    kernels.gemm(nv, n, no, 1, v, 1, nv, from, no, 1, virtual + 8 * (y * size + start), no);
                }
            });
            return { virtual: read(virtual, count * size), occupied: spins.map(({ occupied, pairs }) => read(occupied, count * pairs)) };
        });
    }

    // Vectors Σ_iQ B_ai^Q w_Q Z_ij^Q for count matrices Z, no × no × nq, of each spin, and the
    // weights w for exchange
    exchangeOfPairs({ Zs, count }) {
        const { nq, reference, vectorSize: size } = this;
        return scoped(() => {
            const out = zeros64(count * size);
            reference.forEach(({ no, nv, start, Bai }, s) => {
                if (!no) return;
                const Z = putSingle(Zs[s]);
                kernels.weighSingle(count * no * no, nq, this.weights, 0, Z);
                for (let y = 0; y < count; y++) for (let j = 0; j < no; j++) scoped(() => {
                    // Z_ij for all i and one j
                    const column = alloc32(no * nq);
                    const [from, to] = [f32(Z + 4 * y * no * no * nq, no * no * nq), f32(column, no * nq)];
                    for (let i = 0; i < no; i++) to.set(from.subarray((i * no + j) * nq, (i * no + j + 1) * nq), i * nq);
                    kernels.gemmSingle(nv, no * nq, 1, 1, Bai, no * nq, 1, column, 1, 1, out + 8 * (y * size + start + j), no);
                });
            });
            return read(out, count * size);
        });
    }

    // Coulomb part: d^Q = Σ x_p B_p^Q over the pairs p of orbitals of all spins, and the
    // products of d with the integrals of other pairs. Rows of x and of the results are
    // ld apart.
    coulombResponse(count, size, spins) {
        scoped(() => this.fitProducts(count, size, this.fitChange(count, size, spins), spins.flatMap(({ outs }) => outs)));
    }

    fitChange(count, size, spins) {
        const { nq } = this;
        return scoped(() => {
            const sum = zeros64(count * nq);
            const both = spins.length === 1 ? 4 : 2;
            for (const { pairs, B, x, ld = size } of spins) kernels.gemmSingle(count, pairs, nq, both, x, ld, 1, B, nq, 1, sum, nq);
            return read(sum, count * nq);
        });
    }

    fitProducts(count, size, d, outs) {
        const { nq } = this;
        const from = putSingle(d);
        for (const { pairs, B, to, ld = size } of outs) kernels.gemmSingle(count, nq, pairs, 1, from, nq, 1, B, 1, nq, to, ld);
    }

    // The two halves of this for a solvent, which connects the d of all engines in between:
    // changes of d for vectors X, or for matrices Ss as in responseWithin, count × nq;
    changesOfFit({ X = null, Ss = null, count }) {
        return scoped(() => {
            const x = X && putSingle(X);
            return this.fitChange(count, this.vectorSize, this.reference.map(({ no, nv, start, Bij, Bai }, s) => (X
                ? { pairs: no * nv, B: Bai, x: x + 4 * start } : { pairs: no * no, B: Bij, x: putSingle(Ss[s]), ld: no * no })));
        });
    }

    // and results as from responseWithin for changes ds of s, with occupied only if within
    potentialsOfFit({ ds, count, within = false }) {
        const { reference, vectorSize: size } = this;
        return scoped(() => {
            const virtual = zeros64(count * size);
            const occupied = within ? reference.map(({ no }) => zeros64(count * no * no)) : [];
            this.fitProducts(count, size, ds, reference.flatMap(({ no, nv, start, Bij, Bai }, s) => [
                { pairs: nv * no, B: Bai, to: virtual + 8 * start }, ...(within ? [{ pairs: no * no, B: Bij, to: occupied[s], ld: no * no }] : []),
            ]));
            return { virtual: read(virtual, count * size), occupied: occupied.map((at, s) => read(at, count * reference[s].no ** 2)) };
        });
    }

    // Exchange–correlation part, times the occupied orbitals, for changes C1s of these:
    // count × n × no for each spin, in kernel memory
    gridChange(count, C1s, triplet = false) {
        const { n } = this.basis;
        const { reference, components } = this;
        if (!this.responseGrid) return [];
        const out = reference.map(({ no }) => zeros64(count * n * no));
        const spins = reference.length;
        const [nos, from, to] = [reference.map(({ no }) => no), C1s, out].map(put32);
        this.eachBlock((block, phi) => {
            const { index, n: np } = block;
            const { rho, second, psi } = block.response;
            const size = count * spins * components * np;
            const [drho, df, list, orbitals] = [alloc64(size), alloc64(size), put32(index), put32(psi)];
            kernels.changesOfDensity(count, spins, n, index.length, list, np, components, phi, nos, orbitals, from, drho);
            kernels.functionalResponse(count, np, components, spins, triplet ? 1 : 0, rho, second, drho, df);
            kernels.changesOfPotential(count, spins, n, index.length, list, np, components, phi, nos, orbitals, df, to);
        }, { grid: this.responseGrid });
        return out;
    }
}
