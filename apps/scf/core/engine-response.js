// The parts of the response of the orbitals that are shared among engines (see
// orbital-space.js). Vectors mix virtual orbitals V into the occupied ones O, by
// C1 = V x, which changes the density by C1 Oᵀ + O C1ᵀ and so the Fock matrix. All that
// is needed of this are the elements between a virtual and an occupied orbital.
//
// Exact exchange would dominate the cost. With enough memory, the integrals that give
// it are computed only once, (ab|ij) and (aj|ib) for all pairs of virtual and of
// occupied orbitals.

import { NonlocalEngine } from './engine-nonlocal.js';
import { rowsOf, startGpu } from './engine.js';
import { GpuPairs } from './gpu-pairs.js';
import { GpuResponse } from './gpu-response.js';
import { GpuSolver } from './gpu-solver.js';
import { largest } from './linalg.js';
import { alloc64, alloc32, copy, f32, f64, kernels, put32, put64, putSingle, read, scoped, zeros64, zerosSingle } from './native.js';
import { balance, slice } from './share.js';

// Products of numbers for the density, points × functions × orbitals, that take this engine as long
// as the overhead of the graphics processor
const WORTH_GPU = 2e8;
// and the same for the integrals of pairs
const WORTH_GPU_PAIRS = 2e8;
// and for the equations of the response, vectors × their elements², that take all engines as long
const WORTH_GPU_SOLVER = 3e8;
const MOST_FOR_SOLVER = 6e8;            // bytes there
const BLOCK = 64;                       // rows of a stored block, at least about
const ROWS = 48;                        // virtual orbitals to compute pairs for at a time
export const SECOND = 56;               // numbers per point of kernels.functionalSecond

// The pairs a ≥ b of virtual orbitals in blocks from ≤ a < to, b < to, each with the part
// that stores its integrals
function virtualBlocks(no, nv, parts) {
    const size = Math.max(1, Math.min(Math.round(BLOCK / no), Math.ceil(nv / (4 * parts))));
    const blocks = Array.from({ length: Math.ceil(nv / size) }, (_, k) => ({ from: k * size, to: Math.min((k + 1) * size, nv) }));
    const owner = balance(blocks.map(({ from, to }) => (to - from) * to), parts);
    return blocks.map((block, k) => ({ ...block, owner: owner[k] }));
}

// Neighbors among these with about ROWS rows, as products of matrices with few rows are slow
function together(blocks) {
    const out = [];
    for (const block of blocks) {
        if (out.length && block.to - out.at(-1)[0].from <= ROWS) out.at(-1).push(block);
        else out.push([block]);
    }
    return out;
}

export class ResponseEngine extends NonlocalEngine {
    // What the response needs over and over, for the occupied orbitals O that change and the
    // virtual ones V of each spin, with all occupied ones Os for the density, and with a grid of some level, if there is a functional; stays
    // until this is called again. exact: is there exact exchange? stored: how many matrices
    // to keep for it, 0, 1 (for A + B) or 2 (and A − B). If not 0, storeExchange has to follow.
    prepareResponse({ orbitals, Os, exact, level, stored }) {
        if (this.responseMemory !== null) kernels.release(this.responseMemory);
        this.responseOnGpu?.destroy();
        this.responseOnGpu = null;
        this.stopSolver();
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
        const changing = orbitals.reduce((sum, { no }) => sum + no, 0);
        this.gridWork = changing * (grid ?? []).reduce((sum, block) => sum + block.n * block.index.length, 0);
    }

    // Is it worth sending that many changes to the graphics processor?
    worthGpu(count) {
        return this.mayUseGpu && count * this.gridWork > WORTH_GPU;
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
            const own = Array.from({ length: this.parts }, () => []);
            for (const some of together(blocks ?? [])) scoped(() => {
                const [start, end] = [some[0].from, some.at(-1).to];
                const Bab = alloc32((end - start) * end * width);
                kernels.virtualPairs(n, nv, width, start, end, v, Y, Bab);
                for (const { from, to, owner } of some) {
                    const block = new Float32Array((to - from) * to * width);
                    for (let a = from; a < to; a++) block.set(f32(Bab + 4 * (a - start) * end * width, to * width), (a - from) * to * width);
                    own[owner].push(block);
                }
            });
            return { shared, own };
        }));
    }

    // Add what these give to the blocks of this engine. pieces: for each spin and part
    // { width, Bij, Bai, own }. This may return a promise.
    storeExchange({ pieces }) {
        const jobs = this.reference.map(({ no, blocks }, s) => ({ no, blocks: (blocks ?? []).filter(b => b.matrices), parts: pieces[s] })).filter(({ blocks }) => blocks.length);
        const work = jobs.reduce((sum, { blocks, parts }) => sum + blocks.reduce((all, { size }) => all + 1.5 * size, 0) * parts.reduce((all, { width }) => all + width, 0), 0);
        if (this.mayUseGpu && work > WORTH_GPU_PAIRS) return this.storeOnGpu(jobs);
        jobs.forEach(job => this.storeHere(job));
        return null;
    }

    storeHere({ no, blocks, parts }) {
        scoped(() => {
            const all = parts.map(({ width, Bij, Bai, own }) => ({ width, Bij: putSingle(Bij), Bai: putSingle(Bai), own: own.map(putSingle) }));
            blocks.forEach((block, k) => scoped(() => {
                const { from, to } = block;
                const [parallel, crossed] = [zerosSingle((to - from) * to * no * (no + 1) / 2), zerosSingle(block.size)];
                for (const { width, Bij, Bai, own } of all) kernels.addPairs(no, from, to, width, own[k], Bij, Bai, parallel, crossed);
                this.storeBlock(no, block, parallel, crossed);
            }));
        });
    }

    storeBlock(no, { from, to, matrices }, parallel, crossed) {
        kernels.storePairs(no, from, to, parallel, crossed, matrices[0], matrices[1] ?? 0);
    }

    // The main processor does what is left if the graphics processor fails
    async storeOnGpu(jobs) {
        for (const { no, blocks, parts } of jobs) {
            const left = new Set(blocks.keys());
            let mine = null;
            try {
                this.gpu ??= await startGpu();
                if (!this.gpu) throw new Error('no graphics processor');
                mine = new GpuPairs(this.gpu, no, blocks, parts);
                for (const some of mine.batches()) {
                    const found = await mine.compute(some);
                    if (!this.gpu.pairsChecked) this.checkPairs(no, blocks[some[0]], some[0], parts, found[0]);
                    this.gpu.pairsChecked = true;
                    some.forEach((k, i) => scoped(() => {
                        this.storeBlock(no, blocks[k], ...found[i].map(putSingle));
                        left.delete(k);
                    }));
                }
            } catch {
                this.mayUseGpu = false;                 // go on without it
                const rest = [...left];
                this.storeHere({ no, blocks: rest.map(k => blocks[k]), parts: parts.map(part => ({ ...part, own: rest.map(k => part.own[k]) })) });
            } finally {
                mine?.destroy();
            }
        }
    }

    // Compare a block with the kernels, in case the browser or a driver gets something wrong
    checkPairs(no, { from, to }, k, parts, found) {
        const right = scoped(() => {
            const at = found.map(({ length }) => zerosSingle(length));
            for (const { width, Bij, Bai, own } of parts) scoped(() => kernels.addPairs(no, from, to, width, putSingle(own[k]), putSingle(Bij), putSingle(Bai), ...at));
            return at.map((to, i) => f32(to, found[i].length).slice());
        });
        const most = 1e-4 * Math.max(...right.map(largest));
        if (!right.every((its, i) => its.every((x, e) => Math.abs(x - found[i][e]) <= most))) throw new Error('wrong results');
    }

    // The first engine can solve the equations of the response without the functional on the
    // graphics processor, for all engines. Is it worth it for count vectors, and does it work?
    // gaps: as in orbital-space.js
    async startSolver({ gaps, count, naux }) {
        const { exact, reference, vectorSize: size } = this;
        if (this.part || !this.mayUseGpu || count * size * ((exact ? size : 0) + 4 * naux) < WORTH_GPU_SOLVER) return false;
        if (GpuSolver.bytes(reference, naux, exact) > MOST_FOR_SOLVER) return false;
        return await this.withSolver(async () => {
            this.gpu ??= await startGpu();
            this.solverOnGpu = new GpuSolver(this.gpu, reference, gaps, naux, exact);
            return true;
        }) ?? false;
    }

    // work(), or null if it fails, and then the solver is gone
    async withSolver(work) {
        try {
            return await work();
        } catch {
            this.stopSolver();
            return null;
        }
    }

    stopSolver() {
        this.solverOnGpu?.destroy();
        this.solverOnGpu = null;
    }

    // What it needs from each engine: the integrals of the fit, and some of the exchange integrals
    piecesOfSolver({ round, rounds }) {
        const { nq, reference } = this;
        return {
            Bais: round ? null : reference.map(({ no, nv, Bai }) => f32(Bai, no * nv * nq).slice()),
            blocks: reference.flatMap(({ blocks }, s) => (blocks ?? []).filter(b => b.matrices).filter((_, k) => k % rounds === round)
                .map(({ from, to, size, matrices }) => ({ s, from, to, matrix: f32(matrices[0], size).slice() }))),
        };
    }

    async addToSolver({ pieces = [] }) {
        if (!this.solverOnGpu) return false;
        return await this.withSolver(async () => {
            const blocks = pieces.flatMap(p => p.blocks);
            if (pieces[0].Bais) this.solverOnGpu.addFit(pieces.map(({ Bais }) => Bais));
            if (blocks.length) await this.solverOnGpu.addExchange(blocks);
            return true;
        }) ?? false;
    }

    // Solutions of (A + B) U = R without the functional, or null
    async solveRoughly({ R = null, count, triplet, within }) {
        if (!this.solverOnGpu) return null;
        const factor = triplet ? 0 : this.reference.length === 1 ? 4 : 2;
        return await this.withSolver(() => this.solverOnGpu.solve(R, count, factor, within));
    }

    // Weighted second derivatives of the functional on a block, out (SECOND × points)
    secondDerivatives({ n: np, w }, spins, rho, out) {
        scoped(() => kernels.functionalSecond(np, put64(this.method.terms), this.components, spins, w, rho, out));
    }

    // Change of the Fock matrices for count vectors X, as such vectors. For triplet, the
    // two spins of a closed shell change in opposite ways. With antisymmetric, there is a
    // second result, for density changes C1 Oᵀ − O C1ᵀ, which only exchange sees,
    // or this is the only one, without symmetric. rough: without the functional. Returns
    // a promise if the graphics processor does the functional, while this thread does the rest.
    response(options) {
        const { X, count, triplet = false, symmetric = true, rough = false } = options;
        if (!symmetric || rough || !this.worthGpu(count)) return this.responseHere(options);
        const C1s = scoped(() => {
            const x = put64(X);
            return this.changesFrom(x, count).map((C1, s) => read(C1, count * this.basis.n * this.reference[s].no));
        });
        return this.withGrid(C1s, count, triplet, () => this.responseHere({ ...options, rough: true }), ([sum], changes) => this.addVirtual(sum, changes, count));
    }

    // rest() without the functional, and add(result of that, changes) with what it gives, in kernel memory
    async withGrid(C1s, count, triplet, rest, add) {
        const doing = this.gridChangeOnGpu(C1s, count, triplet);
        const found = rest();
        const changes = await doing;
        scoped(() => add(found, changes ? changes.map(put64) : this.gridChange(count, C1s.map(put64), triplet)));
        return found;
    }

    // As gridChange, but not in kernel memory; or null if it fails
    async gridChangeOnGpu(C1s, count, triplet) {
        const { reference, components, responseGrid, basis } = this;
        let mine = null;
        try {
            this.gpu ??= await startGpu();
            if (!this.gpu) this.mayUseGpu = false;
            if (!this.mayUseGpu) return null;
            this.responseOnGpu ??= GpuResponse.make(this.gpu, this.atoms, basis, responseGrid, this.parts, components, reference.map(({ no }) => no));
            mine = this.responseOnGpu;
            if (!mine) return null;
            if (!this.gpu.responseChecked) await this.checkResponse(mine, C1s, triplet);
            this.gpu.responseChecked = true;
            return await mine.change(C1s, count, triplet);
        } catch {
            this.mayUseGpu = false;                     // go on without it
            mine?.destroy();
            this.responseOnGpu = null;
            return null;
        }
    }

    // Compare the first change with the kernels, in case the browser or a driver gets something wrong
    async checkResponse(mine, C1s, triplet) {
        const first = C1s.map((C1, s) => C1.slice(0, this.basis.n * this.reference[s].no));
        const right = scoped(() => this.gridChange(1, first.map(put64), triplet).map((change, s) => read(change, first[s].length)));
        const found = await mine.change(first, 1, triplet);
        const largest = Math.max(...right.map(its => its.reduce((m, x) => Math.max(m, Math.abs(x)), 0)));
        if (!right.every((its, s) => its.every((x, k) => Math.abs(x - found[s][k]) <= 1e-4 * largest))) throw new Error('wrong results');
    }

    // C1 = V x for each spin, count × n × no, in kernel memory as x
    changesFrom(x, count) {
        const { basis: { n }, vectorSize: size } = this;
        return this.reference.map(({ v, no, nv, start }) => {
            const C1 = zeros64(count * n * no);
            for (let y = 0; y < count && no; y++) kernels.gemm(n, nv, no, 1, v, nv, 1, x + 8 * (y * size + start), no, 1, C1 + 8 * y * n * no, no);
            return C1;
        });
    }

    // Add Vᵀ changes to vectors
    addVirtual(vectors, changes, count) {
        const to = put64(vectors);
        this.projectChanges(changes, count, to);
        vectors.set(f64(to, vectors.length));
    }

    // The same in kernel memory, and with occupied, Oᵀ changes for matrices of each spin
    projectChanges(changes, count, virtual, occupied = null) {
        const { basis: { n }, reference, vectorSize: size } = this;
        reference.forEach(({ o, v, no, nv, start }, s) => {
            for (let y = 0; y < count && no; y++) {
                const from = changes[s] + 8 * y * n * no;
                if (occupied) kernels.gemm(no, n, no, 1, o, 1, no, from, no, 1, occupied[s] + 8 * y * no * no, no);
                kernels.gemm(nv, n, no, 1, v, 1, nv, from, no, 1, virtual + 8 * (y * size + start), no);
            }
        });
    }

    responseHere({ X, count, triplet = false, symmetric = true, antisymmetric = false, rough = false }) {
        const { n } = this.basis;
        const { exact, nq, reference, vectorSize: size } = this;
        return scoped(() => {
            const [x, single] = [put64(X), putSingle(X)];
            const results = [symmetric, antisymmetric].map(wanted => (wanted ? zeros64(X.length) : 0));
            const useGrid = this.responseGrid && symmetric && !rough;
            const C1s = useGrid || (exact && reference.some(({ no, blocks }) => no && !blocks)) ? this.changesFrom(x, count) : [];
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
            if (useGrid) this.projectChanges(this.gridChange(count, C1s, triplet), count, results[0]);
            return results.filter(Boolean).map(result => read(result, X.length));
        });
    }

    // The same for changes C1 = O s of the occupied orbitals among each other, with count
    // symmetric matrices s for each spin. Returns { virtual: vectors, occupied: matrices as
    // Ss, between two occupied orbitals }. antisymmetric: for such matrices instead, which
    // only exchange sees. This may also return a promise.
    responseWithin(options) {
        const { Ss, count, antisymmetric = false } = options;
        if (antisymmetric || !this.worthGpu(count)) return this.responseWithinHere(options);
        const C1s = scoped(() => this.changesWithin(Ss.map(put64), count).map((C1, s) => read(C1, count * this.basis.n * this.reference[s].no)));
        return this.withGrid(C1s, count, false, () => this.responseWithinHere({ ...options, rough: true }), ({ virtual, occupied }, changes) => {
            const to = [virtual, ...occupied].map(put64);
            this.projectChanges(changes, count, to[0], to.slice(1));
            [virtual, ...occupied].forEach((M, k) => M.set(f64(to[k], M.length)));
        });
    }

    // C1 = O s for each spin, in kernel memory as s
    changesWithin(ss, count) {
        const { n } = this.basis;
        return this.reference.map(({ o, no }, s) => {
            const C1 = zeros64(count * n * no);
            for (let y = 0; y < count && no; y++) kernels.gemm(n, no, no, 1, o, no, 1, ss[s] + 8 * y * no * no, no, 1, C1 + 8 * y * n * no, no);
            return C1;
        });
    }

    responseWithinHere({ Ss, count, antisymmetric = false, rough = false }) {
        const { exact, nq, reference, vectorSize: size } = this;
        return scoped(() => {
            const virtual = zeros64(count * size);
            const ss = Ss.map(put64);
            const spins = reference.map(({ no, nv, start, Bij, Bai }, s) => {
                const occupied = zeros64(count * no * no);
                for (let y = 0; y < count && no; y++) {
                    const at = 8 * y * no * no;
                    if (exact) kernels.exchangeWithin(no, nv, nq, this.weights, ss[s] + at, Bij, Bai, occupied + at, virtual + 8 * (y * size + start));
                }
                return { occupied, pairs: no * no, B: Bij, x: putSingle(Ss[s]), outs: [
                    { pairs: no * no, B: Bij, to: occupied, ld: no * no }, { pairs: nv * no, B: Bai, to: virtual + 8 * start },
                ] };
            });
            if (!antisymmetric) this.coulombResponse(count, size, spins.map(spin => ({ ...spin, ld: spin.pairs })));
            if (this.responseGrid && !antisymmetric && !rough) {
                this.projectChanges(this.gridChange(count, this.changesWithin(ss, count)), count, virtual, spins.map(({ occupied }) => occupied));
            }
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
