// Integrals of pairs of orbitals on the graphics processor, in single precision as on the main
// processor: products of matrices with fitting functions,
//
//   parallel (ab|ij) = Σ_Q B_ab^Q B_ij^Q   and   crossed (aj|bi) = Σ_Q B_aj^Q B_bi^Q,
//
// for blocks of virtual orbitals a and b (see engine-response.js).

import { OnGpu } from './gpu.js';

const TILE = 16;                        // rows and columns that a workgroup computes
const MOST_BYTES = 12e6;                // of results at a time, for each thread

// Tiles of many products C = A Bᵀ, where A and B are some rows of the same large matrix
const PRODUCTS = `
struct Sizes { wide: u32 }
struct Product { a: u32, b: u32, rows: u32, columns: u32, to: u32 }
@group(0) @binding(0) var<uniform> sizes: Sizes;
@group(0) @binding(1) var<storage, read> tasks: array<vec2u>;
@group(0) @binding(2) var<storage, read> products: array<Product>;
@group(0) @binding(3) var<storage, read> B: array<vec4f>;
@group(0) @binding(4) var<storage, read_write> C: array<f32>;
var<workgroup> x: array<array<vec4f, 16>, ${TILE}>;
var<workgroup> y: array<array<vec4f, 16>, ${TILE}>;
@compute @workgroup_size(8, 8)
fn main(@builtin(workgroup_id) id: vec3u, @builtin(local_invocation_id) own: vec3u, @builtin(local_invocation_index) me: u32) {
    let task = tasks[id.x];
    let p = products[task.x];
    let r = ${TILE} * (task.y >> 16);
    let s = ${TILE} * (task.y & 65535);
    var sum: vec4f;
    for (var start = 0u; start < sizes.wide; start += 16) {
        for (var e = me; e < 256; e += 64) {
            let k = start + (e & 15);
            let row = e >> 4;
            var v = vec4f(0);
            var w = vec4f(0);
            if (k < sizes.wide) {
                if (r + row < p.rows) { v = B[(p.a + r + row) * sizes.wide + k]; }
                if (s + row < p.columns) { w = B[(p.b + s + row) * sizes.wide + k]; }
            }
            x[row][e & 15] = v;
            y[row][e & 15] = w;
        }
        workgroupBarrier();
        for (var k = 0u; k < 16; k++) {
            let v0 = x[2 * own.x][k];
            let v1 = x[2 * own.x + 1][k];
            let w0 = y[2 * own.y][k];
            let w1 = y[2 * own.y + 1][k];
            sum += vec4f(dot(v0, w0), dot(v0, w1), dot(v1, w0), dot(v1, w1));
        }
        workgroupBarrier();
    }
    for (var c = 0u; c < 4; c++) {
        let row = r + 2 * own.x + (c >> 1);
        let column = s + 2 * own.y + (c & 1);
        if (row < p.rows && column < p.columns) { C[p.to + row * p.columns + column] = sum[c]; }
    }
}`;

export const PAIR_SHADERS = { products: PRODUCTS };

export class GpuPairs extends OnGpu {
    // blocks: { from, to } of this engine, and parts: { width, Bij, Bai, own } with some fitting functions
    // each, as for storeExchange, for no occupied orbitals
    constructor(gpu, no, blocks, parts) {
        super(gpu);
        Object.assign(this, { no, blocks, wide: Math.ceil(parts.reduce((sum, { width }) => sum + width, 0) / 4) });
        this.pairs = no * (no + 1) / 2;
        // Rows with all of the fitting functions: ij, then ai, then ab of each block
        const lists = parts.map(({ Bij, Bai, own }) => [Bij, Bai, ...own]);
        const counts = lists[0].map(list => list.length / parts[0].width);
        this.starts = [];
        let rows = 0;
        for (const count of counts) {
            this.starts.push(rows);
            rows += count;
        }
        const row = 4 * this.wide;
        this.B = this.buffer(Math.max(16, 4 * rows * row), GPUBufferUsage.STORAGE, true);
        const all = new Float32Array(this.B.getMappedRange());
        let at = 0;
        parts.forEach(({ width }, part) => {
            lists[part].forEach((list, k) => {
                for (let r = 0; r < counts[k]; r++) all.set(list.subarray(r * width, (r + 1) * width), (this.starts[k] + r) * row + at);
            });
            at += width;
        });
        this.B.unmap();
    }

    // Blocks, as their numbers, whose results fit together
    batches() {
        const out = [];
        let bytes = 0;
        this.blocks.forEach((block, k) => {
            const size = 4 * this.sizesOf(block).reduce((a, b) => a + b);
            if (!out.length || bytes + size > MOST_BYTES) {
                out.push([]);
                bytes = 0;
            }
            out.at(-1).push(k);
            bytes += size;
        });
        return out;
    }

    // Numbers in parallel and in crossed
    sizesOf({ from, to }) {
        const { no, pairs } = this;
        return [(to - from) * to * pairs, (to - from) * no * to * no];
    }

    // Resolves to [parallel, crossed] for each of some blocks
    compute(some) {
        const { no, blocks, pairs, starts, wide, B } = this;
        const [products, tasks, places] = [[], [], []];
        let size = 0;
        for (const k of some) {
            const { from, to } = blocks[k];
            const own = [[starts[2 + k], starts[0], (to - from) * to, pairs], [starts[1] + from * no, starts[1], (to - from) * no, to * no]];
            places.push(own.map(([a, b, rows, columns]) => {
                for (let r = 0; r < rows / TILE; r++) for (let s = 0; s < columns / TILE; s++) tasks.push(products.length / 5, 65536 * r + s);
                products.push(a, b, rows, columns, size);
                size += rows * columns;
                return [size - rows * columns, size];
            }));
        }
        return this.run(() => {
            const C = this.buffer(4 * size, GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_SRC);
            return { steps: [['products', [wide], [this.filled(Uint32Array.from(tasks)), this.filled(Uint32Array.from(products)), B, C], [tasks.length / 2]]], results: [C] };
        }, found => {
            const all = new Float32Array(found);
            return places.map(both => both.map(([start, end]) => all.subarray(start, end)));
        });
    }
}
