// Occupied and virtual orbitals of a converged calculation, and the change of its
// Fock matrices when the orbitals change: what the equations for vibrations
// (hessian.js) and for excited states (excited.js) have in common.
//
// For core excitations, it can have only some of the occupied orbitals: the others keep
// still.
//
// Two kinds of arrays hold several changes, one after the other:
//   vectors, with an element for each virtual (row) and occupied orbital, first of one
//     spin and then of the other;
//   changes C1 of the occupied orbitals, or matrices times these, n × no, as an array
//     for each spin.

import { Failure, lacksMemory } from './errors.js';
import { note, noted, remember } from './journal.js';
import { axpy, columns, dot, eigh, largest, matmul, part, stack, total } from './linalg.js';
import { nonlocalChanges, nonlocalPotential } from './nonlocal.js';
import { reorthonormalize } from './orbitals.js';
import { cut, join } from './share.js';

const BATCH_BYTES = 6e7;                // of changes in an engine at a time
const MAX_STORED = 5e8;                 // bytes for the exchange integrals of all engines together,
const MAX_PIECES = 2e8;                 // and of what they exchange at a time to compute them
const MAX_MOVED = 6e7;                  // and of these integrals on their way to the graphics processor
const CONVERGED = 1e-6;                 // largest error of the response equations
const ROUGH = 1e-2;                     // the same relative to the right-hand side, for approximate solutions

export class OrbitalSpace {
    // calc: from the result of runSCF. fast: does a solvent only have the time for its electrons
    // to follow? among: lists of the occupied orbitals of each spin that can change, or null for
    // all of them
    constructor({ basis: { n }, naux, orbitals, Os, pool, exact, nonlocal, responseGrid, solvent }, { fast = false, among = null } = {}) {
        Object.assign(this, { n, naux, pool, exact, solvent, fast, nonlocal: nonlocal && Boolean(responseGrid), responseGrid, closed: Os.length === 1, size: 0 });
        // O and V, coefficients of the no occupied and nv virtual orbitals of each spin, where
        // its part of a vector starts, and the numbers of these orbitals among all
        this.states = orbitals.map(({ C, eps, m }, s) => {
            const filled = Os[s].no;
            const occupied = among?.[s] ?? Array.from({ length: filled }, (_, k) => k);
            const [no, nv] = [occupied.length, m - filled];
            const start = this.size;
            this.size += no * nv;
            const O = Float64Array.from({ length: n * no }, (_, k) => C[Math.floor(k / no) * m + occupied[k % no]]);
            return { O, V: columns(C, n, m, filled, m), no, nv, eps, start, occupied, virtual: Array.from({ length: nv }, (_, a) => filled + a) };
        });
        // All occupied orbitals, for the density
        this.Os = among ? Os : this.states.map(({ O, no }) => ({ O, no }));
        // Energy differences ε_a − ε_i
        this.gaps = stack(this.states.map(({ no, nv, eps, occupied, virtual }) => Float64Array.from({ length: nv * no },
            (_, k) => eps[virtual[Math.floor(k / no)]] - eps[occupied[k % no]])));
    }

    // Has to come before the response. For many vectors, matrices can be how many to
    // store for exact exchange, if there is enough memory: one for A + B, or two for
    // A − B as well
    async prepare({ matrices = 0 } = {}) {
        const { exact, pool, states } = this;
        const orbitals = states.map(({ O, V, no, nv }) => ({ O, V, no, nv }));
        const start = stored => pool.run('prepareResponse', () => ({ orbitals, Os: this.Os, exact, level: this.responseGrid, stored }));
        const bytes = states.reduce((sum, { no, nv }) => sum + 4 * matrices * no * no * nv * (nv + 1) / 2, 0);
        this.stored = false;
        // For the changes of the nonlocal correlation
        if (this.nonlocal) await nonlocalPotential(pool, this.Os, { second: true, changing: states });
        if (exact && bytes > 0 && bytes < MAX_STORED) {
            try {
                await start(matrices);
                await this.storeExchange();
                this.stored = true;
                return;
            } catch (err) {
                if (!lacksMemory(err)) throw err;
            }
        }
        await start(0);
    }

    // Each engine has a slice of the fitting functions for all pairs of orbitals, but
    // stores the integrals of some pairs, with contributions from all fitting functions
    async storeExchange() {
        const { naux, pool, states } = this;
        const bytes = states.reduce((sum, { no, nv }) => sum + 4 * naux * (pool.parts * no * (nv + no / 2) + nv * nv / 2), 0);
        const rounds = Math.ceil(bytes / MAX_PIECES);
        for (let round = 0; round < rounds; round++) {
            const found = await pool.run('exchangePieces', () => ({ round, rounds }));
            const piecesOf = part => states.map((_, s) => found.map(spins => ({ ...spins[s].shared, own: spins[s].own[part] })));
            await pool.run('storeExchange', part => ({ pieces: piecesOf(part) }), {
                transfer: ({ pieces }) => pieces.flat().flatMap(({ own }) => own.map(({ buffer }) => buffer)),
            });
        }
    }

    // The part of each spin of a vector
    split(x) {
        return this.states.map(({ no, nv, start }) => x.subarray(start, start + no * nv));
    }

    // Changes V x for vectors x
    toOrbitals(X, count = X.length / this.size) {
        const vectors = Array.from({ length: count }, (_, y) => this.split(part(X, y, this.size)));
        return this.states.map(({ V, nv, no }, s) => stack(vectors.map(x => matmul(V, x[s], this.n, nv, no))));
    }

    // Orthonormal orbitals { C, m } of each spin, with the occupied ones O + V x and the
    // virtual ones V − O xᵀ, for a vector x and the overlap S
    mix(orbitals, x, S) {
        const { n } = this;
        return this.split(x).map((x_, s) => {
            const { O, V, no, nv } = this.states[s];
            const { m } = orbitals[s];
            const [up, down] = [matmul(V, x_, n, nv, no), matmul(O, x_, n, no, nv, { tb: true })];
            const C = new Float64Array(n * m);
            for (let i = 0; i < n; i++) {
                for (let k = 0; k < no; k++) C[i * m + k] = O[i * no + k] + up[i * no + k];
                for (let a = 0; a < nv; a++) C[i * m + no + a] = V[i * nv + a] - down[i * nv + a];
            }
            return { C: reorthonormalize(C, S, n, m), m };
        });
    }

    // The vector x that gives the same occupied orbitals as others, Os, for the overlap S
    unmix(Os, S) {
        const { n } = this;
        return stack(this.states.map(({ O, V, no, nv }, s) => {
            if (!no) return new Float64Array(0);
            const SO = matmul(S, Os[s].O, n, n, no);
            // x = B A⁻¹ = B Aᵀ (A Aᵀ)⁻¹ for the parts A = Oᵀ S O' and B = Vᵀ S O'
            const [A, B] = [matmul(O, SO, no, n, no, { ta: true }), matmul(V, SO, nv, n, no, { ta: true })];
            const { values, vectors } = eigh(matmul(A, A, no, no, no, { tb: true }), no);
            const inverse = matmul(vectors.map((v, k) => v / values[k % no]), vectors, no, no, no, { tb: true });
            return matmul(matmul(B, A, nv, no, no, { tb: true }), inverse, nv, no, no);
        }));
    }

    // Vectors Vᵀ M for changes M
    toVirtual(Ms) {
        return stack(this.each(Ms, ({ V, nv, no }, M) => matmul(V, M, nv, this.n, no, { ta: true })).flat());
    }

    // Matrices Oᵀ M for changes M: no × no, one after the other, for each spin
    toOccupied(Ms) {
        const found = this.each(Ms, ({ O, no }, M) => matmul(O, M, no, this.n, no, { ta: true }));
        return this.states.map((_, s) => stack(found.map(f => f[s])));
    }

    // Results of f(state, M) for the M of each change and spin
    each(Ms, f) {
        const sizes = this.states.map(({ no }) => this.n * no);
        return Array.from({ length: Ms[0].length / sizes[0] }, (_, y) => this.states.map((state, s) => f(state, part(Ms[s], y, sizes[s]))));
    }

    // Products M O with some matrices M (n × n)
    timesOccupied(Ms) {
        return this.states.map(({ O, no }) => stack(Ms.map(M => matmul(M, O, this.n, this.n, no))));
    }

    // Vectors (A + B) X, where the first term is (ε_a − ε_i) X and the second the change
    // of the Fock matrices; and with antisymmetric, also (A − B) X. triplet: for opposite
    // changes of the two spins of a closed shell; rough: without the functional; symmetric:
    // set to false for only (A − B) X; inSolvent: set to false to leave out the solvent
    async multiply(X, { inSolvent = true, ...options } = {}) {
        const { gaps, size } = this;
        const products = await this.inBatches(X.length / size, async (from, to) => {
            const some = X.slice(from * size, to * size);
            const parts = await this.pool.run('response', () => ({ X: some, count: to - from, ...options }));
            const found = parts[0].map((_, k) => total(parts.map(p => p[k])));
            // This depends on the total density, which does not change in a triplet
            if (this.nonlocal && !options.rough && !options.triplet && options.symmetric !== false) {
                axpy(1, this.toVirtual(await nonlocalChanges(this.pool, this.toOrbitals(some), to - from)), found[0]);
            }
            if (this.solvent && inSolvent && !options.triplet && options.symmetric !== false) axpy(1, (await this.solventChanges({ X: some }, to - from)).virtual, found[0]);
            return found;
        });
        for (const Y of products) {
            for (let k = 0; k < Y.length;) for (let p = 0; p < size; p++, k++) Y[k] += gaps[p] * X[k];
        }
        return products;
    }

    // Changes of the Fock matrices when the occupied orbitals change by O s, for symmetric
    // matrices Ss as from toOccupied: { virtual: vectors, occupied: as Ss }; or for
    // antisymmetric ones, from exchange alone
    async respondWithin(Ss, { antisymmetric = false } = {}) {
        const sizes = this.states.map(({ no }) => no * no);
        const s = sizes.findIndex(Boolean);
        const [virtual, ...occupied] = await this.inBatches(Ss[s].length / sizes[s], async (from, to) => {
            const some = Ss.map((S, k) => S.slice(from * sizes[k], to * sizes[k]));
            const parts = await this.pool.run('responseWithin', () => ({ Ss: some, count: to - from, antisymmetric }));
            const found = [total(parts.map(p => p.virtual)), ...sizes.map((_, k) => total(parts.map(p => p.occupied[k])))];
            if (this.nonlocal && !antisymmetric) {
                const C1s = this.states.map(({ O, no }, k) => stack(Array.from({ length: to - from }, (_, y) => matmul(O, part(some[k], y, no * no), this.n, no, no))));
                const changes = await nonlocalChanges(this.pool, C1s, to - from);
                axpy(1, this.toVirtual(changes), found[0]);
                this.toOccupied(changes).forEach((M, k) => axpy(1, M, found[k + 1]));
            }
            if (this.solvent && !antisymmetric) {
                const { virtual: more, occupied: among } = await this.solventChanges({ Ss: some }, to - from, true);
                [more, ...among].forEach((M, k) => axpy(1, M, found[k]));
            }
            return found;
        });
        return { virtual, occupied };
    }

    // What the solvent adds to the changes of the Fock matrices, as respondWithin, for vectors X
    // or matrices Ss; occupied is only there with within
    async solventChanges(changes, count, within = false) {
        const { naux, pool, solvent } = this;
        const d = join(await pool.run('changesOfFit', () => ({ ...changes, count })), count, naux);
        const ds = cut(solvent.respond(d, this.fast), naux, pool.parts);
        const parts = await pool.run('potentialsOfFit', part => ({ ds: ds[part], count, within }));
        return { virtual: total(parts.map(p => p.virtual)), occupied: parts[0].occupied.map((_, s) => total(parts.map(p => p.occupied[s]))) };
    }

    // Arrays of all results of work(from, to), which gives some for a batch of count changes
    async inBatches(count, work) {
        const batch = Math.max(1, Math.floor(BATCH_BYTES / (8 * this.states.reduce((sum, { no }) => sum + this.n * no, 0))));
        const found = [];
        for (let from = 0; from < count; from += batch) found.push(await work(from, Math.min(from + batch, count)));
        return found[0].map((_, k) => stack(found.map(f => f[k])));
    }

    // Solve (A + B) U = R for all vectors R together. A functional takes most of the time,
    // so start by leaving out its part, and use this as the preconditioner as well, unless
    // the exchange is as slow. field: solve (A − B) U = R instead, which has no such part;
    // triplet: for opposite changes of the two spins of a closed shell.
    // progress(fraction)
    solve(R, options = {}) {
        const check = `${R.length} ${Boolean(options.field)} ${Boolean(options.triplet)}`;
        return remember('response', async () => {
            // Go on from the last approximation, if this stopped before
            const U = await noted('approximation', check);
            const save = found => note('approximation', () => (U ? found.map((u, k) => u + U[k]) : found.slice()), check);
            if (!U) return this.solveFor(R, { ...options, save });
            const [before] = await this.multiply(U, options.field ? { symmetric: false, antisymmetric: true } : { triplet: options.triplet });
            const more = await this.solveFor(R.map((r, k) => r - before[k]), { ...options, save });
            axpy(1, U, more);
            return more;
        }, { check });
    }

    async solveFor(R, { field = false, triplet = false, progress = () => {}, save }) {
        const target = new Float64Array(R.length / this.size).fill(CONVERGED);
        const count = target.length;
        const byGaps = async r => {
            const out = new Float64Array(r.length);
            for (let k = 0; k < r.length;) for (let p = 0; p < this.size; p++, k++) out[k] = r[k] / this.gaps[p];
            return out;
        };
        if (field) {
            if (!this.exact) return byGaps(R);
            return this.conjugateGradients(R, target, async X => (await this.multiply(X, { symmetric: false, antisymmetric: true }))[0], byGaps, progress, save);
        }
        const full = async X => (await this.multiply(X, { triplet }))[0];
        if (this.exact && !this.stored) return this.conjugateGradients(R, target, full, byGaps, progress, save);
        const rough = async X => (await this.multiply(X, { rough: true, triplet }))[0];
        const nearly = r => this.conjugateGradients(r, Array.from({ length: r.length / this.size }, (_, y) => ROUGH * largest(part(r, y, this.size))), rough, byGaps);
        const here = this.responseGrid ? nearly : byGaps;
        if (!await this.startSolver(count)) return this.conjugateGradients(R, target, full, here, progress, save);
        try {
            return await this.conjugateGradients(R, target, full, async r => await this.solveOnGpu(r, triplet) ?? here(r), progress, save);
        } finally {
            await this.pool.run('stopSolver', () => null);
        }
    }

    // Prepare the graphics processor for solveOnGpu, if there is one and it is worth it
    async startSolver(count) {
        const { gaps, naux, pool, states } = this;
        if (!(await pool.run('startSolver', () => ({ gaps, count, naux })))[0]) return false;
        const bytes = this.exact ? states.reduce((sum, { no, nv }) => sum + 2 * (no * nv) ** 2, 0) : 0;
        const rounds = Math.max(1, Math.ceil(bytes / MAX_MOVED));
        for (let round = 0; round < rounds; round++) {
            const pieces = await pool.run('piecesOfSolver', () => ({ round, rounds }));
            const added = await pool.run('addToSolver', part => (part ? {} : { pieces }), { transfer: arg => (arg.pieces ?? []).flatMap(p => [...p.Bais ?? [], ...p.blocks.map(b => b.matrix)].map(a => a.buffer)) });
            if (!added[0]) return false;
        }
        return true;
    }

    // Approximate solutions of (A + B) U = R from there, without the functional and the solvent, or null
    async solveOnGpu(R, triplet) {
        const { pool, size } = this;
        const [U] = await pool.run('solveRoughly', part => (part ? {} : { R, count: R.length / size, triplet, within: ROUGH }));
        if (!U || pool.solverChecked) return U;
        // In case the browser or a driver gets something wrong
        const [found] = await this.multiply(U, { rough: true, triplet, inSolvent: false });
        for (let y = 0; y < R.length / size; y++) {
            const right = part(R, y, size);
            const error = part(found, y, size).map((x, k) => x - right[k]);
            if (!(largest(error) <= 2 * ROUGH * largest(right))) {
                await pool.run('stopSolver', () => null);
                return null;
            }
        }
        pool.solverChecked = true;
        return U;
    }

    // The same for some symmetric product multiply(X), until no error of vector y is larger
    // than target[y]. precondition(R) gives approximate solutions, not always the same ones.
    async conjugateGradients(R, target, multiply, precondition, progress = () => {}, save = () => {}) {
        const { size } = this;
        const U = new Float64Array(R.length);
        let left = Array.from(target, (_, y) => ({ y, r: part(R, y, size).slice(), u: part(U, y, size), p: null, rz: 0 }));
        const excess = ({ r, y }) => largest(r) / target[y];
        const unsolved = () => left.filter(q => excess(q) > 1);
        left = unsolved();
        const start = Math.max(1, ...left.map(excess));
        for (let it = 0; left.length; it++) {
            if (it === 60) throw new Failure('not-converged', 'The response of the orbitals did not converge.');
            const z = await precondition(stack(left.map(q => q.r)));
            left.forEach((q, k) => {
                const mine = part(z, k, size);
                const rz = dot(q.r, mine);
                if (q.p) axpy((rz - dot(q.before, mine)) / q.rz, q.p, mine);
                Object.assign(q, { p: mine, rz, before: q.r.slice() });
            });
            const products = await multiply(stack(left.map(q => q.p)));
            left.forEach((q, k) => {
                const Ap = part(products, k, size);
                const a = q.rz / dot(q.p, Ap);
                axpy(a, q.p, q.u);
                axpy(-a, Ap, q.r);
            });
            left = unsolved();
            if (left.length) save(U);
            progress(1 - Math.log(Math.max(1, ...left.map(excess))) / Math.log(start));
        }
        return U;
    }
}
