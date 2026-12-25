// Exact exchange on the graphics processor, with WebGPU, which only has numbers of 32 bits. In
//
//   K_μν = Σ_iQ W_μ,iQ W_ν,iQ,   W_μ,iQ = Σ_ν B_μν^Q w_Q^½ O_νi,
//
// both steps are products of matrices, whatever the angular momentum of the functions. To get
// (almost) double precision, each matrix is split as in the scheme of Ozaki, Ogita, Oishi and Rump
// (Numer. Algorithms 59, 95) into A = u (A₁ + A₂), with integers A₁ of 18 bits and a unit u that is
// a power of two. The rest, A₂, is below one, so that single precision is enough for all products
// with it. The large part A₁ B₁ᵀ comes from two products:
//
//   with integers, which wrap around: exact, but for a multiple of 2³²;
//   in single precision: with errors below 2³¹ for sums of 256 terms, enough to find that multiple.
//
// Compilers for graphics processors may change the order of additions, which ruins the usual ways
// to emulate double precision, but not this one: integers do not depend on it, and the bound of the
// error holds for any order.

import { alloc32, alloc64, f32, f64, i32, kernels, put64, read, scoped, zeros64 } from './native.js';

const BITS = 18;                        // of the integers, with a sign on top
const TILE = 32;                        // rows, columns and terms that a workgroup shares
const EXACT = 256;                      // terms in a sum before the multiple of 2³² is needed
const MAX_HALF = 32e6;                  // bytes of W at a time
const AT_ONCE = 1e6;                    // integrals to split at a time

// Sums of up to EXACT products, for 4 rows a and 4 columns b: lo, the exact ones modulo 2³²;
// near, those in single precision; and rest, the products with A₂ or B₂. In single precision, near
// adds up to rest.
const SUMS = `
struct Sums { lo: mat4i, near: mat4x4f, rest: mat4x4f }
fn highPart(near: vec4f, lo: vec4i) -> vec4i {
    return vec4i(round((near - vec4f(lo)) * ${2 ** -32})) - select(vec4i(0), vec4i(1), lo < vec4i(0));
}`.replace('mat4i', 'array<vec4i, 4>');

// In single precision, a2 and b2 have all of A and B
const TILES = single => ['a', 'b'].map(name => `${single ? '' : `
var<workgroup> ${name}1: array<array<vec4i, ${TILE}>, 8>;`}
var<workgroup> ${name}2: array<array<vec4f, ${TILE}>, 8>;`).join('');
const load = (single, name, inside, first, second) => (single
    ? `if (${inside}) { ${name}2[row][k] = ${first ? `vec4f(${first}) + ` : ''}${second}; } else { ${name}2[row][k] = vec4f(0); }`
    : `if (${inside}) { ${name}1[row][k] = ${first}; ${name}2[row][k] = ${second}; } else { ${name}1[row][k] = vec4i(0); ${name}2[row][k] = vec4f(0); }`);

// The end of a sum of EXACT products, or of all count
const collect = (single, count) => `if ((start + ${TILE}) % ${EXACT} == 0 || start + ${TILE} >= ${count}) {
            for (var c = 0; c < 4; c++) {
${single ? '                s.rest[c] += s.near[c];' : `                let more = bitcast<vec4u>(s.lo[c]);
                lo[c] += more;
                hi[c] += highPart(s.near[c], s.lo[c]) + select(vec4i(0), vec4i(1), lo[c] < more);
                s.lo[c] = vec4i(0);`}
                s.near[c] = vec4f(0);
            }
        }`;

// W for the functions μ (z), 4 fitting functions (x) and 4 orbitals (y)
const HALF = single => `
struct Sizes { n: u32, nq4: u32, no4: u32, stride: u32, shift: u32, first: u32 }
@group(0) @binding(0) var<uniform> sizes: Sizes;
@group(0) @binding(1) var<storage, read> B1: array<vec4i>;
@group(0) @binding(2) var<storage, read> B2: array<vec4f>;
@group(0) @binding(3) var<storage, read> O1: array<vec4i>;
@group(0) @binding(4) var<storage, read> O2: array<vec4f>;
@group(0) @binding(5) var<storage, read_write> W1: array<i32>;
@group(0) @binding(6) var<storage, read_write> W2: array<f32>;
${TILES(single)}${SUMS}
@compute @workgroup_size(8, 8)
fn main(@builtin(workgroup_id) group: vec3u, @builtin(local_invocation_id) own: vec3u, @builtin(local_invocation_index) id: u32) {
    let mu = group.z;
    let q4 = 8 * group.x + own.x;
    let i4 = 8 * group.y + own.y;
    var s: Sums;
    var lo: array<vec4u, 4>;
    var hi: array<vec4i, 4>;
    for (var start = 0u; start < sizes.n; start += ${TILE}) {
        for (var part = 0u; part < 4; part++) {
            let row = id >> 3;
            let k = 4 * (id & 7) + part;
            let nu = start + k;
            let inside = nu < sizes.n;
            let q = 8 * group.x + row;
            let i = 8 * group.y + row;
            let top = max(mu, nu);
            let at = (top * (top + 1) / 2 + min(mu, nu)) * sizes.nq4 + q;
            let first = inside && q < sizes.nq4;
            let second = inside && i < sizes.no4;
            let there = (sizes.first + i) * sizes.n + nu;
            ${load(single, 'a', 'first', 'B1[at]', 'B2[at]')}
            ${load(single, 'b', 'second', 'O1[there]', 'O2[there]')}
        }
        workgroupBarrier();
        for (var k = 0u; k < ${TILE}; k++) {
${single ? `            for (var c = 0; c < 4; c++) { s.near[c] += a2[own.x][k] * b2[own.y][k][c]; }` : `            let a = a1[own.x][k];
            let af = vec4f(a);
            let ar = a2[own.x][k];
            let b = b1[own.y][k];
            let bf = vec4f(b);
            let br = b2[own.y][k];
            for (var c = 0; c < 4; c++) {
                s.lo[c] += a * b[c];
                s.near[c] += af * bf[c];
                s.rest[c] += af * br[c] + ar * (bf[c] + br[c]);
            }`}
        }
        workgroupBarrier();
        ${collect(single, 'sizes.n')}
    }
    if (q4 >= sizes.nq4 || i4 >= sizes.no4) { return; }
    for (var c = 0u; c < 4; c++) {
        let at = 4 * ((mu >> 2) * sizes.stride + (4 * i4 + c) * 4 * sizes.nq4 + 4 * q4) + (mu & 3);
        for (var q = 0u; q < 4; q++) {
${single ? `            W2[at + 4 * q] = s.rest[c][q] * exp2(-f32(sizes.shift));` : `            // The sum in units 2^shift as large: the nearest integer, and the rest
            let half = 1u << (sizes.shift - 1);
            let low = lo[c][q] + half;
            let high = hi[c][q] + select(0, 1, low < half);
            W1[at + 4 * q] = i32((bitcast<u32>(high) << (32 - sizes.shift)) | (low >> sizes.shift));
            W2[at + 4 * q] = (f32(i32(low & ((1u << sizes.shift) - 1)) - i32(half)) + s.rest[c][q]) * exp2(-f32(sizes.shift));`}
        }
    }
}`;

// Add W Wᵀ for 4 rows (x) and 4 columns (y) of the lower triangle, from count terms
const SQUARE = single => `
struct Sizes { n4: u32, count: u32, stride: u32 }
@group(0) @binding(0) var<uniform> sizes: Sizes;
@group(0) @binding(1) var<storage, read> W1: array<vec4i>;
@group(0) @binding(2) var<storage, read> W2: array<vec4f>;
@group(0) @binding(3) var<storage, read_write> low: array<vec4u>;
@group(0) @binding(4) var<storage, read_write> high: array<vec4i>;
@group(0) @binding(5) var<storage, read_write> rest: array<vec4f>;
${TILES(single)}${SUMS}
@compute @workgroup_size(8, 8)
fn main(@builtin(workgroup_id) group: vec3u, @builtin(local_invocation_id) own: vec3u, @builtin(local_invocation_index) id: u32) {
    if (group.y > group.x) { return; }
    var s: Sums;
    var lo: array<vec4u, 4>;
    var hi: array<vec4i, 4>;
    for (var start = 0u; start < sizes.count; start += ${TILE}) {
        for (var part = 0u; part < 4; part++) {
            let row = id >> 3;
            let k = 4 * (id & 7) + part;
            let mu = 8 * group.x + row;
            let nu = 8 * group.y + row;
            let inside = start + k < sizes.count;
            let at_a = mu * sizes.stride + start + k;
            ${load(single, 'a', 'inside && mu < sizes.n4', single ? null : 'W1[at_a]', 'W2[at_a]')}
            let at_b = nu * sizes.stride + start + k;
            ${load(single, 'b', 'inside && nu < sizes.n4', single ? null : 'W1[at_b]', 'W2[at_b]')}
        }
        workgroupBarrier();
        for (var k = 0u; k < ${TILE}; k++) {
${single ? `            for (var c = 0; c < 4; c++) { s.near[c] += a2[own.x][k] * b2[own.y][k][c]; }` : `            let a = a1[own.x][k];
            let ar = a2[own.x][k];
            let b = b1[own.y][k];
            let br = b2[own.y][k];
            let af = vec4f(a);
            let bf = vec4f(b);
            let am = af + 0.5 * ar;
            let bm = bf + 0.5 * br;
            for (var c = 0; c < 4; c++) {
                s.lo[c] += a * b[c];
                s.near[c] += af * bf[c];
                s.rest[c] += am * br[c] + ar * bm[c];
            }`}
        }
        workgroupBarrier();
        ${collect(single, 'sizes.count')}
    }
    let x = 8 * group.x + own.x;
    let y = 8 * group.y + own.y;
    if (x >= sizes.n4 || y >= sizes.n4) { return; }
    for (var c = 0u; c < 4; c++) {
        let at = 4 * (y * sizes.n4 + x) + c;
        rest[at] += s.rest[c];
${single ? '' : `        let sum = low[at] + lo[c];
        high[at] += hi[c] + select(vec4i(0), vec4i(1), sum < lo[c]);
        low[at] = sum;`}
    }
}`;

let found;                              // the promise of a device with its pipelines, or of null

async function findDevice() {
    const adapter = await globalThis.navigator?.gpu?.requestAdapter({ powerPreference: 'high-performance' });
    if (!adapter || adapter.info?.isFallbackAdapter) return null;           // that would be the main processor
    const { maxBufferSize, maxStorageBufferBindingSize } = adapter.limits;
    const timed = adapter.features.has('timestamp-query');
    const device = await adapter.requestDevice({ requiredFeatures: timed ? ['timestamp-query'] : [], requiredLimits: { maxBufferSize, maxStorageBufferBindingSize } });
    const compile = code => device.createComputePipelineAsync({
        layout: 'auto', compute: { module: device.createShaderModule({ code }), entryPoint: 'main' },
    });
    const [half, square, halfSingle, squareSingle] = await Promise.all([HALF(false), SQUARE(false), HALF(true), SQUARE(true)].map(compile));
    const gpu = { device, timed, half: [half, halfSingle], square: [square, squareSingle], held: 0, busy: [] };
    device.lost.then(() => {
        gpu.lost = true;
        found = Promise.resolve(null);
    });
    if (await isExact(gpu)) return gpu;
    device.destroy();
    return null;
}

// Compare with the kernels for a small case, in case the browser or a driver gets something wrong
async function isExact(gpu) {
    const [n, no, nq] = [37, 5, 51];
    const some = (count, most) => Float64Array.from({ length: count }, (_, k) => most * Math.sin(k * k + 1) ** 3);
    const O = some(n * no, 0.9);
    const { mine, K } = scoped(() => {
        const B = put64(some(n * (n + 1) / 2 * nq, 3));
        const w = put64(some(nq, 1).map(Math.abs));
        const at = zeros64(n * n);
        kernels.exchange(0, n, no, nq, B, w, put64(O), at);
        return { mine: GpuExchange.make(gpu, n, nq, B, w), K: read(at, n * n) };
    });
    const largest = K.reduce((m, x) => Math.max(m, Math.abs(x)), 0);
    const close = async (single, limit) => (await mine.exchange(O, no, single)).every((x, k) => Math.abs(x - K[k]) < limit * largest);
    try {
        return await close(false, 1e-10) && await close(true, 1e-5);
    } finally {
        mine.destroy();
    }
}

// Resolves to what GpuExchange needs, or to null if there is no graphics processor to use:
// { device, timed, half, square, held, busy }, with the bytes that it holds and, if timed, [start, end] in
// ms on its own clock when it worked for this thread, for someone to collect. Call loadKernels first.
export const loadGpu = () => {
    found ??= findDevice().catch(() => null);
    return found;
};

const unitFor = most => 2 ** (Math.ceil(Math.log2(most || 1)) - BITS);

export class GpuExchange {
    // B: address of the integrals, a row of nq fitting functions for each of n (n + 1) / 2 pairs,
    // with the weights w (kernels exchange). Returns null if they are too large.
    static make(gpu, n, nq, B, weights) {
        const nq4 = Math.ceil(nq / 4);
        const bytes = n * (n + 1) / 2 * nq4 * 16;
        return bytes <= gpu.device.limits.maxStorageBufferBindingSize ? new GpuExchange(gpu, n, nq, nq4, bytes, B, weights) : null;
    }

    constructor(gpu, n, nq, nq4, bytes, B, weights) {
        Object.assign(this, { gpu, n, nq, nq4, n4: Math.ceil(n / 4), held: [] });
        scoped(() => {
            const squares = alloc64(n * nq);
            this.unit = unitFor(kernels.sizeOfIntegrals(n, nq, B, weights, squares));
            this.norm = Math.sqrt(f64(squares, n * nq).reduce((m, x) => Math.max(m, x), 0));
        });
        this.B = [0, 1].map(() => this.buffer(bytes, GPUBufferUsage.STORAGE, true));
        const [B1, B2] = [Int32Array, Float32Array].map((Kind, k) => new Kind(this.B[k].getMappedRange()));
        const pairs = n * (n + 1) / 2;
        const stride = 4 * nq4;
        const rows = Math.min(pairs, Math.ceil(AT_ONCE / stride));
        scoped(() => {
            const [whole, rest] = [alloc32(rows * stride), alloc32(rows * stride)];
            for (let first = 0; first < pairs; first += rows) {
                const some = Math.min(rows, pairs - first);
                kernels.splitIntegrals(some, nq, stride, B + 8 * first * nq, weights, this.unit, whole, rest);
                B1.set(i32(whole, some * stride), first * stride);
                B2.set(f32(rest, some * stride), first * stride);
            }
        });
        for (const buffer of this.B) buffer.unmap();
    }

    buffer(size, usage, mappedAtCreation = false) {
        const buffer = this.gpu.device.createBuffer({ size, usage, mappedAtCreation });
        this.held.push(buffer);
        this.gpu.held += size;
        return buffer;
    }

    // The same with some numbers in it
    filled(array) {
        const buffer = this.buffer(array.byteLength, GPUBufferUsage.STORAGE, true);
        new array.constructor(buffer.getMappedRange()).set(array);
        buffer.unmap();
        return buffer;
    }

    // Free buffers, or all memory of the graphics processor
    destroy(buffers = this.held) {
        for (const buffer of buffers) {
            buffer.destroy();
            this.gpu.held -= buffer.size;
        }
        this.held = this.held.filter(b => !buffers.includes(b));
    }

    // K, n × n, for orbitals O, n × no. Single precision takes less time.
    async exchange(O, no, single) {
        const { gpu, gpu: { device }, n } = this;
        const before = this.held.length;
        // Without these, a lack of memory would only give wrong numbers
        for (const kind of ['validation', 'out-of-memory']) device.pushErrorScope(kind);
        const { read, size, scale } = this.submit(O, no, single);
        const mine = this.held.slice(before);
        const errors = [device.popErrorScope(), device.popErrorScope()];
        try {
            await read.mapAsync(GPUMapMode.READ);
            const error = (await Promise.all(errors)).find(Boolean);
            if (error) throw new Error(error.message);
            const bytes = read.getMappedRange();
            if (gpu.timed) gpu.busy.push([...new BigUint64Array(bytes, read.size - 16)].map(t => Number(t) / 1e6));
            const K = new Float64Array(n * n);
            const count = size / 4;
            const [low, high] = single ? [] : [new Uint32Array(bytes, 0, count), new Int32Array(bytes, size, count)];
            const rest = new Float32Array(bytes, single ? 0 : 2 * size, count);
            for (let mu = 0; mu < n; mu++) for (let nu = 0; nu <= mu; nu++) {
                const at = 4 * (4 * ((nu >> 2) * this.n4 + (mu >> 2)) + (nu & 3)) + (mu & 3);
                K[mu * n + nu] = K[nu * n + mu] = scale * (single ? rest[at] : high[at] * 2 ** 32 + low[at] + rest[at]);
            }
            return K;
        } finally {
            this.destroy(mine);
        }
    }

    // Start the work. Returns the buffer that will have the sums, of size bytes each, with the times at the end, and
    // their unit.
    submit(O, no, single) {
        const { gpu: { device, timed, half, square }, n, n4, nq4 } = this;
        const kind = single ? 1 : 0;
        const no4 = Math.ceil(no / 4);
        const { STORAGE, COPY_SRC, COPY_DST, MAP_READ, UNIFORM, QUERY_RESOLVE } = GPUBufferUsage;
        // Every element of W is at most the norm of a row of B times that of an orbital
        const orbitals = new Float64Array(no);
        O.forEach((x, k) => { orbitals[k % no] += x * x; });
        const unitO = unitFor(O.reduce((m, x) => Math.max(m, Math.abs(x)), 0));
        const unit = this.unit * unitO;
        const shift = Math.max(1, Math.log2(unitFor(1.001 * this.norm * Math.sqrt(Math.max(...orbitals))) / unit));
        const [O1, O2] = [new Int32Array(4 * no4 * n), new Float32Array(4 * no4 * n)];
        for (let mu = 0, k = 0; mu < n; mu++) for (let i = 0; i < no; i++, k++) {
            const at = 4 * ((i >> 2) * n + mu) + (i & 3);
            const x = O[k] / unitO;
            O1[at] = Math.round(x);
            O2[at] = x - O1[at];
        }
        const orbitalsAt = [O1, O2].map(array => this.filled(array));

        const each = Math.min(no4, 8 * Math.ceil(MAX_HALF / (n4 * 4 * 16 * nq4 * 8 * 8)));     // of 4 orbitals, a multiple of a tile
        const stride = 16 * nq4 * each;
        const W = [0, 1].map(k => (k || !single ? this.buffer(16 * n4 * stride, STORAGE) : null));
        const size = 64 * n4 * n4;
        const sums = [0, 1, 2].map(k => (k === 2 || !single ? this.buffer(size, STORAGE | COPY_SRC) : null));
        const encoder = device.createCommandEncoder();
        const times = timed && device.createQuerySet({ type: 'timestamp', count: 2 });
        for (let first = 0; first < no4; first += each) {
            const some = Math.min(each, no4 - first);
            const pass = encoder.beginComputePass(!timed ? {} : {
                timestampWrites: {
                    querySet: times, ...(first === 0 ? { beginningOfPassWriteIndex: 0 } : {}), ...(first + each >= no4 ? { endOfPassWriteIndex: 1 } : {}),
                },
            });
            const run = (pipeline, sizes, buffers, groups) => {
                const uniform = this.buffer(32, UNIFORM | COPY_DST);
                device.queue.writeBuffer(uniform, 0, Uint32Array.from(sizes));
                pass.setPipeline(pipeline);
                // A pipeline leaves out what it does not use
                pass.setBindGroup(0, device.createBindGroup({
                    layout: pipeline.getBindGroupLayout(0),
                    entries: [uniform, ...buffers].flatMap((buffer, binding) => (buffer ? [{ binding, resource: { buffer } }] : [])),
                }));
                pass.dispatchWorkgroups(...groups);
            };
            run(half[kind], [n, nq4, some, stride, shift, first], [...this.B, ...orbitalsAt, ...W], [Math.ceil(nq4 / 8), Math.ceil(some / 8), n]);
            const tiles = Math.ceil(n4 / 8);
            run(square[kind], [n4, 16 * nq4 * some, stride], [...W, ...sums], [tiles, tiles, 1]);
            pass.end();
        }
        const from = sums.filter(Boolean);
        const read = this.buffer(size * from.length + 16, MAP_READ | COPY_DST);
        from.forEach((buffer, k) => encoder.copyBufferToBuffer(buffer, 0, read, k * size, size));
        if (timed) {
            const resolved = this.buffer(16, QUERY_RESOLVE | COPY_SRC);
            encoder.resolveQuerySet(times, 0, 2, resolved, 0);
            encoder.copyBufferToBuffer(resolved, 0, read, read.size - 16, 16);
        }
        device.queue.submit([encoder.finish()]);
        if (timed) times.destroy();
        return { read, size, scale: (unit * 2 ** shift) ** 2 };
    }
}
