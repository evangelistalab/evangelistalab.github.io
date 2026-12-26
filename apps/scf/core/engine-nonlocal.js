// The parts of the nonlocal correlation VV10 that are shared among engines (nonlocal.js).
// Each has some points of a grid, smaller than that of the rest of the functional, and sums
// for them over the points of all engines.

import { Engine, rowsOf } from './engine.js';
import { alloc32, alloc64, copy, f32, f64, kernels, put32, put64, putSingle, read, scoped, zeros64, zerosSingle } from './native.js';

const GRIDS = { coarse: 'small', medium: 'small', fine: 'coarse' };

// d with the changes of the total density, count × 4 × points, from those of each spin
export function addSpins(count, spins, size, drho, d) {
    const [from, to] = [f64(drho, count * spins * size), f64(d, count * size)];
    for (let y = 0, at = 0; y < count; y++) {
        for (let s = 0; s < spins; s++) for (let k = 0; k < size; k++) to[y * size + k] += (spins === 1 ? 2 : 1) * from[at++];
    }
}

export class NonlocalEngine extends Engine {
    async makeGrid({ method, level }) {
        const total = await super.makeGrid({ method, level });
        this.nonlocal = null;
        if (this.method.vv10) {
            const { grid } = this.blocksOf(GRIDS[level]);
            // Total density and gradient, the potential, and the number of each point
            for (const block of grid) Object.assign(block, { rho: alloc64(4 * block.n), f: alloc64(4 * block.n), slot: alloc32(block.n) });
            this.nonlocal = { ...this.method.vv10, grid };
        }
        return total;
    }

    // Set the density, and return x, y, z, ω, κ and a of the points where there is some.
    // changing: the orbitals that the changes below are of
    nonlocalPoints({ Os, changing }) {
        const { grid, b, C } = this.nonlocal;
        const pieces = [];
        let count = 0;
        this.eachBlock((block, phi) => {
            const { index, n: np } = block;
            const [rho, out] = [alloc64(Os.length * 4 * np), alloc32(6 * np)];
            Os.forEach((orbitals, s) => kernels.density(index.length, np, orbitals.no, rowsOf(orbitals, index), phi, 4, rho + 8 * s * 4 * np));
            f64(block.rho, 4 * np).fill(0);
            addSpins(1, Os.length, 4 * np, rho, block.rho);
            const n = kernels.nonlocalPoints(np, block.x, block.y, block.z, b, C, block.w, block.rho, count, block.slot, out);
            pieces.push(f32(out, 6 * n).slice());
            count += n;
        }, { grid });
        const points = new Float32Array(6 * count);
        pieces.reduce((at, piece) => (points.set(piece, at), at + piece.length), 0);
        Object.assign(this.nonlocal, { Os: changing, count });
        return points;
    }

    // Energy, and half of the matrix of the potential, which stays in the blocks. points: N of
    // all engines, by columns; starts: the first one of each engine; second: keep what the
    // changes below need
    nonlocalPotential({ points, starts, N, second }) {
        const { n } = this.basis;
        const { grid, b, C, count } = this.nonlocal;
        const first = starts[this.part];
        Object.assign(this.nonlocal, { points, first, N });
        return scoped(() => {
            const sums = zeros64((second ? 6 : 3) * count);
            kernels.nonlocalSums(first, first + count, N, putSingle(points), second ? 1 : 0, sums);
            if (second) this.nonlocal.sums = read(sums, 6 * count);
            const V = new Float64Array(n * n);
            let energy = 0;
            this.eachBlock((block, phi) => {
                const { index, n: np } = block;
                const nf = index.length;
                energy += kernels.nonlocalPotential(np, b, C, block.w, block.rho, count, block.slot, sums, block.f);
                const v = zeros64(nf * nf);
                kernels.potentialMatrix(0, nf, np, phi, 4, block.f, v);
                this.addBlock(v, index, V);
            }, { grid });
            return { energy, V };
        });
    }

    // Values and gradients of the orbitals that change, of each spin, at a block
    nonlocalOrbitals({ index, n: np }, phi) {
        return this.nonlocal.Os.map(orbitals => this.orbitalValues(index.length, np, orbitals.no, rowsOf(orbitals, index), phi));
    }

    // Changes of a, aκ and aω of the points, 3 × points × count, from those of the total
    // density and its gradient, which changesOf(block, phi, d) adds to d, count × 4 × points of
    // the block
    collectChanges(count, more, changesOf) {
        const { grid, b, C, count: points } = this.nonlocal;
        return scoped(() => {
            const out = zerosSingle(3 * points * count);
            this.eachBlock((block, phi) => {
                const size = count * 4 * block.n;
                const d = zeros64(size);
                changesOf(block, phi, d);
                kernels.nonlocalChanges(block.n, b, C, block.w, block.rho, points, block.slot, count, d, out);
                block.changes = read(d, size);
            }, { grid, more });
            return f32(out, 3 * points * count).slice();
        });
    }

    // The same for count changes C1s of the occupied orbitals of each spin
    nonlocalResponse({ C1s, count }) {
        const { n } = this.basis;
        const spins = C1s.length;
        return scoped(() => {
            const [from, nos] = [put32(C1s.map(put64)), put32(this.nonlocal.Os.map(({ no }) => no))];
            return this.collectChanges(count, 0, (block, phi, d) => {
                const { index, n: np } = block;
                const drho = alloc64(count * spins * 4 * np);
                kernels.changesOfDensity(count, spins, n, index.length, put32(index), np, 4, phi, nos, put32(this.nonlocalOrbitals(block, phi)), from, drho);
                addSpins(count, spins, 4 * np, drho, d);
            });
        });
    }

    // Next, from the changes of the points of all engines: changes of the matrices of the
    // potential times the orbitals, count × n × no for each spin; and hess, the products of the
    // changes of the density with those of the potential, count × count
    nonlocalProducts({ changes, count }) {
        const { n } = this.basis;
        const { grid, b, C, count: points, first, N, points: all, sums, Os } = this.nonlocal;
        const spins = Os.length;
        return scoped(() => {
            const out = Os.map(({ no }) => zeros64(count * n * no));
            const [to, nos, hess] = [put32(out), put32(Os.map(({ no }) => no)), zeros64(count * count)];
            const [products, s] = [zeros64(3 * points * count), put64(sums)];
            scoped(() => kernels.nonlocalProducts(first, first + points, N, putSingle(all), count, putSingle(changes), products));
            this.eachBlock((block, phi) => {
                const { index, n: np } = block;
                const size = 4 * np;
                const [d, df] = [put64(block.changes), alloc64(count * size)];
                kernels.nonlocalResponse(np, b, C, block.w, block.rho, points, block.slot, s, count, d, products, df);
                kernels.gemm(count, size, count, 1, d, size, 1, df, 1, size, hess, count);
                const each = alloc64(count * spins * size);
                for (let y = 0; y < count; y++) for (let k = 0; k < spins; k++) copy(each + 8 * (y * spins + k) * size, df + 8 * y * size, size);
                kernels.changesOfPotential(count, spins, n, index.length, put32(index), np, 4, phi, nos, put32(this.nonlocalOrbitals(block, phi)), each, to);
                block.changes = null;
            }, { grid });
            return { FO: out.map((M, k) => read(M, count * n * Os[k].no)), hess: read(hess, count * count) };
        });
    }
}
