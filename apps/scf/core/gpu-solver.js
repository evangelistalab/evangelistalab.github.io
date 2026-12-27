// Approximate solutions of the equations for the response of the orbitals (see orbital-space.js) on
// the graphics processor, in single precision, without the part of the functional:
//
//   (ε_a − ε_i) u_ai + Σ_bj (M_ai,bj + c Σ_Q B_ai^Q B_bj^Q) u_bj = r_ai
//
// with M from exact exchange, if there is any. All conjugate gradient steps for many vectors
// are there, so that nothing has to come back before the solution.

import { OnGpu } from './gpu.js';

const TILE = 32;                        // rows of a workgroup, and rows and columns of a tile of M
const [FIRST, MORE, MOST] = [4, 2, 30]; // steps before looking at the errors, then between looks, and in all

// A workgroup of a product A X: 32 rows of the result for 32 vectors, with 4 rows and 4 vectors for
// each invocation, from 8 columns of A at a time. at is the first of these, i and g the 4 rows and
// the column to load, and j 4 vectors
const product = ({ declare, columns, loadA, loadX, store }) => `
${declare}
var<workgroup> a: array<array<vec4f, 8>, 8>;
var<workgroup> x: array<array<vec4f, 8>, 8>;
@compute @workgroup_size(8, 8)
fn main(@builtin(workgroup_id) id: vec3u, @builtin(local_invocation_id) own: vec3u) {
    let rows = ${TILE} * id.x + 4 * own.x;
    let vectors = 8 * id.y;
    var sum: mat4x4f;
    for (var at = 0u; at < ${columns}; at += 8) {
        {
            let i = own.x;
            let g = own.y;
            var v = vec4f(0);
            ${loadA}
            a[i][g] = v;
        }
        {
            let g = own.x;
            let j = vectors + own.y;
            var v = vec4f(0);
            if (j < sizes.wide) { ${loadX} }
            x[g][own.y] = v;
        }
        workgroupBarrier();
        for (var g = 0u; g < 8; g++) {
            let v = a[own.x][g];
            let w = x[g][own.y];
            sum[0] += v.x * w;
            sum[1] += v.y * w;
            sum[2] += v.z * w;
            sum[3] += v.w * w;
        }
        workgroupBarrier();
    }
    let j = vectors + own.y;
    if (j >= sizes.wide) { return; }
    for (var k = 0u; k < 4; k++) {
        let row = rows + k;
        ${store}
    }
}`;

// d^Q = Σ_p B_p^Q p_p
const FIT = product({
    declare: `
struct Sizes { wide: u32, rows: u32, naux4: u32 }
@group(0) @binding(0) var<uniform> sizes: Sizes;
@group(0) @binding(1) var<storage, read> B: array<vec4f>;
@group(0) @binding(2) var<storage, read> P: array<vec4f>;
@group(0) @binding(3) var<storage, read_write> D: array<vec4f>;`,
    columns: 'sizes.rows',
    loadA: 'if (rows / 4 < sizes.naux4) { v = B[(at + g) * sizes.naux4 + rows / 4]; }',
    loadX: 'v = P[(at + g) * sizes.wide + j];',
    store: 'if (row < 4 * sizes.naux4) { D[row * sizes.wide + j] = sum[k]; }',
});

// Y = gaps P + c B d
const SPREAD = product({
    declare: `
struct Sizes { wide: u32, rows: u32, naux4: u32, factor: u32 }
@group(0) @binding(0) var<uniform> sizes: Sizes;
@group(0) @binding(1) var<storage, read> B: array<vec4f>;
@group(0) @binding(2) var<storage, read> D: array<vec4f>;
@group(0) @binding(3) var<storage, read> gaps: array<f32>;
@group(0) @binding(4) var<storage, read> P: array<vec4f>;
@group(0) @binding(5) var<storage, read_write> Y: array<vec4f>;`,
    columns: 'select(4 * sizes.naux4, 0, sizes.factor == 0)',
    loadA: `let q = (at + g) / 4;
            if (q < sizes.naux4) { for (var k = 0u; k < 4; k++) { v[k] = B[(rows + k) * sizes.naux4 + q][g & 3]; } }`,
    loadX: 'if (at + g < 4 * sizes.naux4) { v = D[(at + g) * sizes.wide + j]; }',
    store: 'Y[row * sizes.wide + j] = gaps[row] * P[row * sizes.wide + j] + f32(sizes.factor) * sum[k];',
});

// Y += M P for one spin, whose rows start at first and whose tiles start at base. Tile (t, u ≤ t) has
// number t (t + 1) / 2 + u, and its 32 rows for each column in turn
const EXCHANGE = product({
    declare: `
struct Sizes { wide: u32, rows: u32, first: u32, base: u32 }
@group(0) @binding(0) var<uniform> sizes: Sizes;
@group(0) @binding(1) var<storage, read> M: array<vec4f>;
@group(0) @binding(2) var<storage, read> P: array<vec4f>;
@group(0) @binding(3) var<storage, read_write> Y: array<vec4f>;`,
    columns: 'sizes.rows',
    loadA: `let t = id.x;
            let u = at / ${TILE};
            let c = at % ${TILE} + g;
            if (u <= t) {
                v = M[(sizes.base + t * (t + 1) / 2 + u) * ${TILE * TILE / 4} + c * ${TILE / 4} + i];
            } else {
                let tile = (sizes.base + u * (u + 1) / 2 + t) * ${TILE * TILE / 4} + c / 4;
                for (var k = 0u; k < 4; k++) { v[k] = M[tile + (4 * i + k) * ${TILE / 4}][c & 3]; }
            }`,
    loadX: 'v = P[(sizes.first + at + g) * sizes.wide + j];',
    store: 'Y[(sizes.first + row) * sizes.wide + j] += sum[k];',
});

// Put a block of M, rows from first on and columns from 0 on, in the tiles
const TILES = `
struct Sizes { first: u32, rows: u32, columns: u32, base: u32 }
@group(0) @binding(0) var<uniform> sizes: Sizes;
@group(0) @binding(1) var<storage, read> block: array<f32>;
@group(0) @binding(2) var<storage, read_write> M: array<f32>;
fn place(row: u32, column: u32) -> u32 {
    let t = row / ${TILE};
    return ((sizes.base + t * (t + 1) / 2 + column / ${TILE}) * ${TILE} + column % ${TILE}) * ${TILE} + row % ${TILE};
}
@compute @workgroup_size(8, 8)
fn main(@builtin(global_invocation_id) id: vec3u) {
    if (id.x >= sizes.columns || id.y >= sizes.rows) { return; }
    let row = sizes.first + id.y;
    let value = block[id.y * sizes.columns + id.x];
    if (id.x <= row) {
        M[place(row, id.x)] = value;
        // Tiles on the diagonal have both sides
        if (id.x < row && id.x / ${TILE} == row / ${TILE}) { M[place(id.x, row)] = value; }
    }
}`;

// A step for 4 vectors, after Y = A P; or with begin, only the first P from R
const ADVANCE = `
struct Sizes { wide: u32, rows: u32, begin: u32 }
@group(0) @binding(0) var<uniform> sizes: Sizes;
@group(0) @binding(1) var<storage, read> gaps: array<f32>;
@group(0) @binding(2) var<storage, read> Y: array<vec4f>;
@group(0) @binding(3) var<storage, read_write> P: array<vec4f>;
@group(0) @binding(4) var<storage, read_write> R: array<vec4f>;
@group(0) @binding(5) var<storage, read_write> U: array<vec4f>;
@group(0) @binding(6) var<storage, read_write> state: array<vec4f>;     // r · r / gaps, then the largest errors
var<workgroup> sums: array<vec4f, 64>;
var<workgroup> errors: array<vec4f, 64>;
var<workgroup> factor: vec4f;
fn ratio(a: vec4f, b: vec4f) -> vec4f { return select(vec4f(0), a / b, b > vec4f(0)); }
@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) id: vec3u, @builtin(local_invocation_index) own: u32) {
    let j = id.x;
    var sum = vec4f(0);
    if (sizes.begin == 0) {
        for (var row = own; row < sizes.rows; row += 64) { sum += P[row * sizes.wide + j] * Y[row * sizes.wide + j]; }
    }
    sums[own] = sum;
    workgroupBarrier();
    if (own == 0) {
        var all = vec4f(0);
        for (var k = 0u; k < 64; k++) { all += sums[k]; }
        factor = ratio(state[j], all);
    }
    workgroupBarrier();
    sum = vec4f(0);
    var most = vec4f(0);
    for (var row = own; row < sizes.rows; row += 64) {
        let at = row * sizes.wide + j;
        if (sizes.begin == 0) {
            U[at] += factor * P[at];
            R[at] -= factor * Y[at];
        }
        let r = R[at];
        sum += r * r / gaps[row];
        most = max(most, abs(r));
    }
    workgroupBarrier();
    sums[own] = sum;
    errors[own] = most;
    workgroupBarrier();
    if (own == 0) {
        var all = vec4f(0);
        for (var k = 0u; k < 64; k++) {
            all += sums[k];
            most = max(most, errors[k]);
        }
        factor = select(ratio(all, state[j]), vec4f(0), sizes.begin == 1);
        state[j] = all;
        state[sizes.wide + j] = most;
    }
    workgroupBarrier();
    for (var row = own; row < sizes.rows; row += 64) {
        let at = row * sizes.wide + j;
        P[at] = R[at] / gaps[row] + factor * P[at];
    }
}`;

export const SOLVER_SHADERS = { fit: FIT, spread: SPREAD, exchangeTiles: EXCHANGE, tiles: TILES, advance: ADVANCE };

const upTo = (x, size) => Math.ceil(x / size) * size;

export class GpuSolver extends OnGpu {
    // Bytes that this takes for no occupied and nv virtual orbitals of each spin
    static bytes(spins, naux, exact) {
        return spins.reduce((sum, { no, nv }) => {
            const tiles = Math.ceil(no * nv / TILE);
            return sum + 4 * TILE * tiles * upTo(naux, 4) + (exact ? 2 * TILE * TILE * tiles * (tiles + 1) : 0);
        }, 0);
    }

    // gaps: ε_a − ε_i for the elements of a vector. Call addFit and addExchange before solve
    constructor(gpu, spins, gaps, naux, exact) {
        super(gpu);
        const { limits } = gpu.device;
        this.naux4 = Math.ceil(naux / 4);
        this.rows = 0;                                  // each spin starts at a multiple of TILE
        this.size = 0;
        let tiles = 0;
        this.spins = spins.map(({ no, nv }) => {
            const spin = { no, size: no * nv, start: this.size, first: this.rows, base: tiles };
            const count = Math.ceil(spin.size / TILE);
            this.size += spin.size;
            this.rows += count * TILE;
            tiles += count * (count + 1) / 2;
            return spin;
        });
        const sizes = [16 * this.rows * this.naux4, exact ? 4 * TILE * TILE * tiles : 0];
        if (Math.max(...sizes) > Math.min(limits.maxStorageBufferBindingSize, limits.maxBufferSize)) throw new Error('too large');
        const { STORAGE, COPY_DST } = GPUBufferUsage;
        this.B = this.buffer(sizes[0], STORAGE | COPY_DST);
        this.M = exact ? this.buffer(sizes[1]) : null;
        const all = new Float32Array(this.rows).fill(1);
        this.spins.forEach(({ size, start, first }) => all.set(gaps.subarray(start, start + size), first));
        this.gaps = this.filled(all);
    }

    // Integrals B_ai^Q of each spin, from parts with nq fitting functions each
    addFit(parts) {
        const { naux4, spins, gpu: { device } } = this;
        spins.forEach(({ size, first }, s) => {
            if (!size) return;
            const all = new Float32Array(4 * naux4 * size);
            let at = 0;
            for (const Bais of parts) {
                const nq = Bais[s].length / size;
                for (let p = 0; p < size; p++) for (let q = 0, from = p * nq, to = p * 4 * naux4 + at; q < nq; q++) all[to++] = Bais[s][from++];
                at += nq;
            }
            device.queue.writeBuffer(this.B, 16 * first * naux4, all);
        });
    }

    // Blocks { s, from, to, matrix } of the exchange integrals of spin s for virtual orbitals from ≤ a < to and b < to
    addExchange(blocks) {
        return this.run(() => ({
            steps: blocks.map(({ s, from, to, matrix }) => {
                const { no, base } = this.spins[s];
                const [rows, columns] = [(to - from) * no, to * no];
                return ['tiles', [from * no, rows, columns, base], [this.filled(matrix), this.M], [Math.ceil(columns / 8), Math.ceil(rows / 8)]];
            }),
            results: [],
        }), () => null);
    }

    // Solutions for count vectors, one after the other in right, until the largest error of each is less than
    // that part of its largest element. factor: c above, a whole number
    async solve(right, count, factor, within) {
        const { rows, size, spins, naux4, B, M, gaps } = this;
        const wide = Math.ceil(count / 4);
        const [scale, all] = [new Float64Array(count), new Float32Array(4 * wide * rows)];
        for (let y = 0; y < count; y++) {
            for (let k = y * size; k < (y + 1) * size; k++) scale[y] = Math.max(scale[y], Math.abs(right[k]));
            scale[y] ||= 1;
            for (const { size: its, start, first } of spins) {
                for (let k = 0, from = y * size + start, to = first * 4 * wide + y; k < its; k++, to += 4 * wide) all[to] = right[from++] / scale[y];
            }
        }
        const before = this.held.length;
        try {
            const R = this.filled(all);
            const { STORAGE, COPY_SRC } = GPUBufferUsage;
            const [P, Y, D] = [16 * wide * rows, 16 * wide * rows, 64 * wide * naux4].map(bytes => this.buffer(bytes));
            const [U, state] = [16 * wide * rows, 32 * wide].map(bytes => this.buffer(bytes, STORAGE | COPY_SRC));
            const advance = begin => ['advance', [wide, rows, begin], [gaps, Y, P, R, U, state], [wide]];
            const groups = Math.ceil(wide / 8);
            const step = [
                ...(factor ? [['fit', [wide, rows, naux4], [B, P, D], [Math.ceil(naux4 / 8), groups]]] : []),
                ['spread', [wide, rows, naux4, factor], [B, D, gaps, P, Y], [rows / TILE, groups]],
                ...(M ? spins.filter(spin => spin.size).map(spin => {
                    const its = upTo(spin.size, TILE);
                    return ['exchangeTiles', [wide, its, spin.first, spin.base], [M, P, Y], [its / TILE, groups]];
                }) : []),
                advance(0),
            ];
            for (let done = 0; done < MOST;) {
                const steps = done ? MORE : FIRST;
                const [errors, found] = await this.run(() => ({
                    steps: [...(done ? [] : [advance(1)]), ...Array.from({ length: steps }, () => step).flat()], results: [state, U],
                }), (...bytes) => bytes.map(b => new Float32Array(b)));
                done += steps;
                const largest = errors.subarray(4 * wide, 4 * wide + count);
                if (!largest.every(Number.isFinite)) break;
                if (!largest.every(e => e <= within)) continue;
                const out = new Float64Array(count * size);
                for (let y = 0; y < count; y++) for (const { size: its, start, first } of spins) {
                    for (let k = 0, to = y * size + start, from = first * 4 * wide + y; k < its; k++, from += 4 * wide) out[to++] = scale[y] * found[from];
                }
                return out;
            }
            throw new Error('no solution');
        } finally {
            this.destroy(this.held.slice(before));
        }
    }
}
