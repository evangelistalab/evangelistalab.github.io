// The heavy work of a calculation: integrals, Coulomb and exchange matrices, and
// the exchange–correlation potential. An Engine does one part of each, so the work
// can be split among several workers (pool.js); with a single part it does
// everything. Matrices are n × n, orbitals { O, no } have coefficients O (n × no).
//
// Three-center integrals are computed pair by pair of groups of functions, and
// each engine owns some pairs. After fitting, each keeps instead a slice of the
// fitting functions Q for all pairs, so that J and K are sums over engines.
//
// engine-response.js and engine-derivatives.js add what follows an SCF calculation.

import { loadMolecule, makeBasis, makeFitting } from './basis.js';
import { toFitted } from './fit.js';
import { METHODS } from './functionals.js';
import { evaluateBlock, makeGrid, reach } from './grid.js';
import { loadGpu } from './gpu.js';
import { EXCHANGE_SHADERS, GpuExchange, checkExchange } from './gpu-exchange.js';
import { GRID_SHADERS, GpuGrid } from './gpu-grid.js';
import { HESSIAN_SHADERS } from './gpu-hessian.js';
import { PAIR_SHADERS } from './gpu-pairs.js';
import { RESPONSE_SHADERS } from './gpu-response.js';
import { SOLVER_SHADERS } from './gpu-solver.js';
import { alloc64, f64, kernels, put64, read, scoped, zeros64 } from './native.js';
import { balance, cut, slice } from './share.js';

// Rows of a matrix with no columns for the functions of a block, for the kernels
export function rowsOf({ O, no }, index) {
    const out = new Float64Array(index.length * no);
    for (let i = 0; i < index.length; i++) out.set(O.subarray(index[i] * no, (index[i] + 1) * no), i * no);
    return put64(out);
}

// Products of numbers for exchange, n² no nq, that take this engine as long as the overhead of the
// graphics processor
const WORTH_GPU = 5e7;
const WORTH_GPU_GRID = 5e7;             // and those for the potential, points × functions²
const SMALL_CHANGE = 0.03;

export const startGpu = () => loadGpu({ ...EXCHANGE_SHADERS, ...GRID_SHADERS, ...RESPONSE_SHADERS, ...HESSIAN_SHADERS, ...PAIR_SHADERS, ...SOLVER_SHADERS }, checkExchange);

export class Engine {
    constructor(part = 0, parts = 1) {
        this.part = part;
        this.parts = parts;
        this.gpu = null;                                // from loadGpu
        this.onGpu = null;                              // B there, if it is used for this molecule
        this.gridOnGpu = null;                          // and the grid
        this.responseOnGpu = null;                      // and what gives its response
        this.solverOnGpu = null;                        // and solves its equations, for all engines
    }

    // Returns this part of S, T, V and the dipole x, y, z, each n × n with only
    // the blocks of its pairs filled, on one side of the diagonal. gpu: may it use the graphics
    // processor? occupied: the number of orbitals if there is exact exchange, or 0
    setup({ atoms, set, fitting, gpu = false, occupied = 0 }) {
        for (const held of [...this.gpu?.owners ?? []]) held.destroy();     // also what failed halfway
        this.onGpu = null;
        this.gridOnGpu = null;
        this.responseOnGpu = null;
        this.solverOnGpu = null;
        this.mayUseGpu = gpu;
        this.atoms = atoms;
        this.set = set;
        this.basis = makeBasis(atoms, set);
        this.aux = makeFitting(atoms, fitting);
        this.method = null;                             // only with a functional
        this.grid = null;
        this.nonlocal = null;
        this.components = 1;
        this.responseGrids = {};
        this.responseMemory = null;
        const { groups, n } = this.basis;
        this.loaded = loadMolecule(atoms, this.basis, this.aux, set);
        const all = groups.flatMap((_, a) => groups.slice(0, a + 1).map((__, b) => [a, b]));
        const owner = balance(all.map(([a, b]) => {
            const L = groups[a].l + groups[b].l;
            return 1 + kernels.countPrimitives(a, b) * (L + 2) * (L + 3) * (L + 4);
        }), this.parts);
        this.pairs = all.filter((_, k) => owner[k] === this.part);
        const [first, last] = slice(this.aux.n, this.part, this.parts);
        this.nq = last - first;
        this.B = alloc64(n * (n + 1) / 2 * this.nq);
        this.weights = alloc64(this.nq);
        this.wantsGpu = gpu && n * n * this.nq * occupied > WORTH_GPU;
        if (this.wantsGpu) startGpu();                  // which takes a moment
        return this.blocks(6, kernels.oneElectron);
    }

    // This part of V for the same atoms, of which some are ghosts now
    attraction({ atoms }) {
        const { n } = this.basis;
        try {
            return scoped(() => {
                loadMolecule(atoms, this.basis, this.aux, this.set);
                return this.blocks(6, kernels.oneElectron).slice(2 * n * n, 3 * n * n);
            });
        } finally {
            kernels.setMolecule(...this.loaded);
        }
    }

    // Matrices from kernel(a, b, out), which gives their blocks for a pair of groups
    blocks(count, kernel) {
        const { groups, n } = this.basis;
        const out = new Float64Array(count * n * n);
        scoped(() => {
            const block = alloc64(count * Math.max(...groups.map(g => g.size)) ** 2);
            for (const [a, b] of this.pairs) {
                const [A, B] = [groups[a], groups[b]];
                kernel(a, b, block);
                const values = f64(block, count * A.size * B.size);
                for (let k = 0, at = 0; k < count; k++) {
                    for (let i = 0; i < A.size; i++, at += B.size) {
                        out.set(values.subarray(at, at + B.size), (k * n + A.start + i) * n + B.start);
                    }
                }
            }
        });
        return out;
    }

    // This part of the repulsion from Gaussian charges: atom, exponent, charge, ...
    screening({ charges }) {
        return scoped(() => {
            const list = put64(charges);
            return this.blocks(1, (a, b, out) => kernels.screening(a, b, charges.length / 3, list, out));
        });
    }

    // Three-center integrals (P|μν) of this part's pairs, a row per product μ ≥ ν
    integrals(_, progress) {
        const { groups } = this.basis;
        const naux = this.aux.n;
        const rows = [];
        const start = this.pairs.map(([a, b]) => {
            const first = rows.length;
            for (let i = 0; i < groups[a].size; i++) {
                for (let j = 0; j < (a === b ? i + 1 : groups[b].size); j++) {
                    const mu = groups[a].start + i;
                    rows.push(mu * (mu + 1) / 2 + groups[b].start + j);
                }
            }
            return first;
        });
        this.mark = kernels.mark();
        this.rows = rows;
        this.raw = alloc64(rows.length * naux);
        this.pairs.forEach(([a, b], k) => {
            const at = this.raw + 8 * start[k] * naux;
            if (a !== b) {
                kernels.threeCenter(a, b, at);
            } else {
                scoped(() => {
                    const s = groups[a].size;
                    const block = alloc64(s * s * naux);
                    kernels.threeCenter(a, a, block);
                    const from = f64(block, s * s * naux);
                    const to = f64(at, s * (s + 1) / 2 * naux);
                    for (let i = 0, r = 0; i < s; r += ++i) to.set(from.subarray(i * s * naux, (i * s + i + 1) * naux), r * naux);
                });
            }
            if (k % 16 === 0) progress?.(k / this.pairs.length);
        });
    }

    // Turn them into B, and cut them into a piece for every engine. fit: from makeFit
    fit({ fit }) {
        const naux = this.aux.n;
        const nr = this.rows.length;
        f64(this.weights, this.nq).set(fit.weights.subarray(...slice(naux, this.part, this.parts)));
        toFitted(fit, nr, this.raw);
        const pieces = cut(f64(this.raw, nr * naux), naux, this.parts);
        kernels.release(this.mark);
        return { rows: Int32Array.from(this.rows), pieces };
    }

    // Collect this engine's slice of B from the pieces of all of them
    async collect(parts) {
        const { nq, basis } = this;
        const n = this.basis.n;
        const B = f64(this.B, n * (n + 1) / 2 * nq);
        for (const { rows, piece } of parts) {
            for (let r = 0; r < rows.length; r++) B.set(piece.subarray(r * nq, (r + 1) * nq), rows[r] * nq);
        }
        if (!this.wantsGpu) return;
        this.gpu = await startGpu();
        if (this.basis === basis) this.sendToGpu();     // there may be another molecule by now
    }

    // B for the graphics processor, unless it is there
    sendToGpu() {
        if (this.onGpu || !this.gpu || !this.wantsGpu) return;
        try {
            this.onGpu = GpuExchange.make(this.gpu, this.basis.n, this.nq, this.B, this.weights);
        } catch {
            // Not enough memory
        }
        this.wantsGpu = Boolean(this.onGpu);
    }

    // Free it, until it is needed again
    freeGpu() {
        this.onGpu?.destroy();
        this.responseOnGpu?.destroy();
        this.solverOnGpu?.destroy();
        this.onGpu = null;
        this.responseOnGpu = null;
        this.solverOnGpu = null;
    }

    // Contributions to J (packed) of the density D, from packDensity, and to K of each
    // O Oᵀ, with its weights. In single precision, K takes half the time. The graphics processor
    // works on K while this thread goes on with J, and then with the next task: this returns a
    // promise only in that case.
    coulombExchange({ D, Os, single = false }) {
        const { n } = this.basis;
        const { nq } = this;
        const np = n * (n + 1) / 2;
        this.sendToGpu();
        const Ks = this.onGpu ? Promise.all(Os.map(orbitals => this.exchangeOnGpu(orbitals, single))) : Os.map(orbitals => this.exchange(orbitals, single));
        const J = scoped(() => {
            const [d, j] = [this.fittedDensity(D), zeros64(np)];
            kernels.gemv(np, nq, this.B, d, j);
            return read(j, np);
        });
        return this.onGpu ? Ks.then(found => ({ J, Ks: found })) : { J, Ks };
    }

    exchange({ O, no }, single) {
        const { n } = this.basis;
        return scoped(() => {
            const K = zeros64(n * n);
            if (no) kernels.exchange(single ? 1 : 0, n, no, this.nq, this.B, this.weights, put64(O), K);
            return read(K, n * n);
        });
    }

    async exchangeOnGpu(orbitals, single) {
        const { onGpu } = this;
        try {
            if (orbitals.no) return await onGpu.exchange(orbitals.O, orbitals.no, single);
        } catch {
            onGpu.destroy();                            // go on without it
            if (this.onGpu === onGpu) this.onGpu = null;
            this.wantsGpu = false;
        }
        return this.exchange(orbitals, single);
    }

    // What the solvent needs of the density: this part of d^Q
    densityOfFit({ D }) {
        return scoped(() => read(this.fittedDensity(D), this.nq));
    }

    // and what it adds to J: Σ_Q B_μν^Q s_Q for this part of s, packed
    potentialOfFit({ s }) {
        const np = this.basis.n * (this.basis.n + 1) / 2;
        return scoped(() => {
            const j = zeros64(np);
            kernels.gemv(np, this.nq, this.B, put64(s), j);
            return read(j, np);
        });
    }

    // This part of d^Q = Σ B_μν^Q D_μν, in kernel memory
    fittedDensity(D) {
        const d = zeros64(this.nq);
        scoped(() => kernels.gemvt(D.length, this.nq, this.B, put64(D), d));
        return d;
    }

    // Resolves to the number of points in this part
    async makeGrid({ method, level }) {
        this.method = METHODS[method];
        this.components = this.method.tau ? 5 : 4;      // the density, its gradient, and that of the kinetic energy
        const { grid, total } = this.blocksOf(level);
        this.grid = grid;
        this.responseGrids[level] = grid;
        const { basis } = this;
        const work = grid.reduce((sum, b) => sum + b.n * b.index.length ** 2, 0);
        if (this.mayUseGpu && work > WORTH_GPU_GRID) {
            this.gpu = await startGpu();
            if (this.gpu && this.basis === basis) {     // there may be another molecule by now
                try {
                    this.gridOnGpu = GpuGrid.make(this.gpu, this.atoms, basis, grid, this.parts);
                } catch {
                    this.gridOnGpu = null;              // not enough memory
                }
            }
        }
        return total;
    }

    // The blocks of this part of a grid, with the functions that reach them, and the
    // number of points
    blocksOf(level) {
        const { blocks, total } = makeGrid(this.atoms, level, { accuracy: this.method?.grid, part: this.part, parts: this.parts });
        const grid = blocks.map(block => ({ ...block, ...reach(this.atoms, this.basis, block.range) })).filter(b => b.index.length);
        return { grid, total };
    }

    // use(block, phi) for every block of a grid, with the functions and their gradients in
    // kernel memory, and more orders of derivatives. The functions are evaluated each time:
    // that is quick next to what follows, and to keep them would take most of the memory.
    eachBlock(use, { more = 0, grid = this.grid } = {}) {
        for (const block of grid ?? []) {
            scoped(() => use(block, evaluateBlock(block, 1 + more)));
        }
    }

    // Densities rho of the orbitals of each spin on a block, from their rows o[spin],
    // the weighted derivatives f of the energy with respect to them (both spins ×
    // components × points, in kernel memory), and the energy and number of electrons
    potentialOnBlock(block, phi, o, Os) {
        const { n: np, index } = block;
        const size = np * this.components;
        const rho = alloc64(Os.length * size);
        Os.forEach(({ no }, s) => kernels.density(index.length, np, no, o[s], phi, this.components, rho + 8 * s * size));
        return { rho, ...this.functionalOnBlock(block, rho, Os.length) };
    }

    // f, energy and electrons from these densities
    functionalOnBlock(block, rho, spins) {
        const size = block.n * this.components;
        const f = alloc64(spins * size);
        const sums = zeros64(2);
        kernels.functional(block.n, put64(this.method.terms), this.components, spins, block.w, rho, f, sums);
        const [energy, electrons] = read(sums, 2);
        return { f, size, energy, electrons };
    }

    // Values of orbitals with coefficients C (nf × no) and their gradients, from those of
    // the functions phi: 4 × no × points, in kernel memory
    orbitalValues(nf, np, no, C, phi) {
        const psi = zeros64(4 * no * np);
        for (let c = 0; c < 4 && no; c++) kernels.gemm(no, nf, np, 1, C, 1, no, phi + 8 * c * nf * np, np, 1, psi + 8 * c * no * np, np);
        return psi;
    }

    // Add a matrix v between the functions index, in kernel memory, to V, n × n
    addBlock(v, index, V) {
        const from = f64(v, index.length ** 2);
        for (let i = 0, at = 0; i < index.length; i++) {
            const row = index[i] * this.basis.n;
            for (let j = 0; j < index.length; j++, at++) V[row + index[j]] += from[at];
        }
    }

    // Exchange–correlation energy, electrons, and half of a potential matrix for each
    // spin, to add to its transpose, from one set of orbitals (restricted) or two. single: is
    // single precision enough for the matrices? The graphics processor always uses that, but its errors are
    // small unless roughMatrix; and with roughDensity, it also computes the densities, with errors
    // around 1e-7 of the energy. Then this returns a promise, with rough: true for such densities.
    exchangeCorrelation({ Os, single = false, roughMatrix = false, roughDensity = false }) {
        return this.gridOnGpu ? this.exchangeCorrelationOnGpu(Os, roughMatrix, roughDensity) : this.exchangeCorrelationHere(Os, single);
    }

    async exchangeCorrelationOnGpu(Os, roughMatrix, roughDensity) {
        const { gridOnGpu, components, grid } = this;
        try {
            const spins = Os.length;
            if (!this.gpu.gridChecked) await this.checkGrid(Os);
            this.gpu.gridChecked = true;
            const found = roughDensity ? await gridOnGpu.density(Os) : null;
            const potentials = gridOnGpu.potentials(spins);
            let [energy, electrons] = [0, 0];
            const add = (block, b, xc) => {
                energy += xc.energy;
                electrons += xc.electrons;
                potentials.set(b, components, f64(xc.f, spins * xc.size));
            };
            if (found) {
                grid.forEach((block, b) => scoped(() => add(block, b, this.functionalOnBlock(block, put64(found(b, components)), spins))));
            } else {
                let b = 0;
                this.eachBlock((block, phi) => add(block, b++, this.potentialOnBlock(block, phi, Os.map(orbitals => rowsOf(orbitals, block.index)), Os)));
            }
            const matrices = f => gridOnGpu.matrices(f, spins, components > 4);
            const Vs = roughMatrix ? await matrices(potentials.f) : await this.matricesFromChange(potentials.f, spins, matrices);
            return { energy, electrons, Vs, rough: roughDensity };
        } catch {
            gridOnGpu.destroy();                        // go on without it
            if (this.gridOnGpu === gridOnGpu) this.gridOnGpu = null;
        }
        return this.exchangeCorrelationHere(Os, true);
    }

    // The matrices are linear in the potentials f, so this does some f in double precision, and then only
    // needs matrices(change of f), with errors that are as much smaller as the change is
    async matricesFromChange(f, spins, matrices) {
        const { gridOnGpu, grid, components } = this;
        const { n } = this.basis;
        const { reference } = gridOnGpu;
        const size = array => array.reduce((sum, x) => sum + Math.abs(x), 0);
        if (reference?.f.length === f.length) {
            const change = f.map((x, k) => x - reference.f[k]);
            if (size(change) < SMALL_CHANGE * size(f)) return (await matrices(change)).map((V, s) => V.map((x, k) => x + reference.Vs[s][k]));
        }
        const Vs = Array.from({ length: spins }, () => new Float64Array(n * n));
        let b = 0;
        this.eachBlock((block, phi) => {
            const { index, n: np } = block;
            const nf = index.length;
            const own = put64(gridOnGpu.potentialsOf(f, b++, components, spins));
            Vs.forEach((V, s) => {
                const v = zeros64(nf * nf);
                kernels.potentialMatrix(0, nf, np, phi, components, own + 8 * s * components * np, v);
                this.addBlock(v, index, V);
            });
        });
        gridOnGpu.reference = { f, Vs: Vs.map(V => V.slice()) };        // a worker gives its results away
        return Vs;
    }

    // Compare the densities and the matrix for a block with the kernels, in case the browser or a driver gets
    // something wrong
    async checkGrid(Os) {
        const { gridOnGpu, components, grid } = this;
        const { n } = this.basis;
        const b = grid.reduce((most, { n: np, index }, k) => (np * index.length > grid[most].n * grid[most].index.length ? k : most), 0);
        const block = grid[b];
        const found = (await gridOnGpu.density(Os))(b, components);
        const potentials = gridOnGpu.potentials(Os.length);
        const right = scoped(() => {
            const phi = evaluateBlock(block, 1);
            const xc = this.potentialOnBlock(block, phi, Os.map(orbitals => rowsOf(orbitals, block.index)), Os);
            potentials.set(b, components, f64(xc.f, Os.length * xc.size));
            const V = new Float64Array(n * n);
            const nf = block.index.length;
            const v = zeros64(nf * nf);
            kernels.potentialMatrix(0, nf, block.n, phi, components, xc.f, v);
            this.addBlock(v, block.index, V);
            return { rho: read(xc.rho, Os.length * xc.size), V };
        });
        const [V] = await gridOnGpu.matrices(potentials.f, Os.length, components > 4);
        const whole = (M, k) => M[k] + M[k % n * n + Math.floor(k / n)];
        const close = (mine, its) => {
            const largest = its.reduce((m, x) => Math.max(m, Math.abs(x)), 0);
            return its.every((x, k) => Math.abs(x - mine[k]) <= 1e-4 * largest);
        };
        if (!close(found, right.rho) || !close(V.map((_, k) => whole(V, k)), right.V.map((_, k) => whole(right.V, k)))) throw new Error('wrong results');
    }

    exchangeCorrelationHere(Os, single) {
        const { n } = this.basis;
        const Vs = Os.map(() => new Float64Array(n * n));
        let [energy, electrons] = [0, 0];
        this.eachBlock((block, phi) => {
            const { index, n: np } = block;
            const nf = index.length;
            const xc = this.potentialOnBlock(block, phi, Os.map(orbitals => rowsOf(orbitals, index)), Os);
            energy += xc.energy;
            electrons += xc.electrons;
            Vs.forEach((V, s) => {
                const v = zeros64(nf * nf);
                kernels.potentialMatrix(single ? 1 : 0, nf, np, phi, this.components, xc.f + 8 * s * xc.size, v);
                this.addBlock(v, index, V);
            });
        });
        return { energy, electrons, Vs };
    }
}
