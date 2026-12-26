// Exact exchange matrices on the graphics processor, with WebGPU, which only has numbers
// of 32 bits. In
//
//   K_μν = Σ_iQ W_μ,iQ W_ν,iQ,   W_μ,iQ = Σ_ν A_μν^Q O_νi,   A_μν^Q = B_μν^Q w_Q^½.
//
// Both steps are products of matrices, whatever the angular momentum of the functions. To get
// (almost) double precision, each matrix is split as in the scheme of Ozaki, Ogita, Oishi and Rump
// (Numer. Algorithms 59, 95) into A = u (A₁ + A₂), with integers A₁ of 18 bits and a unit u that is
// a power of two. The rest, A₂, is below one, so that single precision is enough for all products
// with it. The integrals A are kept as integers of 31 bits, in smaller units, to save memory, and split when they
// are used. The large part A₁ B₁ᵀ comes from two products:
//
//   with integers, which wrap around: exact, but for a multiple of 2³²;
//   in single precision: with errors below 2³¹ for sums of 256 terms, enough to find that multiple.
//
// Compilers for graphics processors may change the order of additions, which ruins the usual ways
// to emulate double precision, but not this one: integers do not depend on it, and the bound of the
// error holds for any order. The Coulomb matrix stays on the main processor: its products of a matrix and a
// vector take less time there than to send the results.

import { OnGpu } from './gpu.js';
import { alloc32, alloc64, f64, i32, kernels, put64, read, scoped, zeros64 } from './native.js';

const BITS = 18;                        // of the integers, with a sign on top
const MORE = 12;                        // bits of A beyond these, in the same number
const TILE = 32;                        // rows, columns and terms that a workgroup shares
const EXACT = 256;                      // terms in a sum before the multiple of 2³² is needed
const MAX_HALF = 32e6;                  // bytes of W at a time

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
@group(0) @binding(1) var<storage, read> A: array<vec4i>;
@group(0) @binding(2) var<storage, read> O1: array<vec4i>;
@group(0) @binding(3) var<storage, read> O2: array<vec4f>;
@group(0) @binding(4) var<storage, read_write> W1: array<i32>;
@group(0) @binding(5) var<storage, read_write> W2: array<f32>;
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
            if (first) {
                let x = A[at];
${single ? `                a2[row][k] = vec4f(x) * ${2 ** -MORE};` : `                let whole = (x + ${2 ** (MORE - 1)}) >> vec4u(${MORE});
                a1[row][k] = whole;
                a2[row][k] = vec4f(x - (whole << vec4u(${MORE}))) * ${2 ** -MORE};`}
            } else {${single ? '' : ' a1[row][k] = vec4i(0);'} a2[row][k] = vec4f(0); }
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
    let shift = sizes.shift;
    for (var c = 0u; c < 4; c++) {
        let at = 4 * ((mu >> 2) * sizes.stride + (4 * i4 + c) * 4 * sizes.nq4 + 4 * q4) + (mu & 3);
        for (var q = 0u; q < 4; q++) {
${single ? `            W2[at + 4 * q] = s.rest[c][q] * exp2(-f32(shift));` : `            // The sum in units 2^shift as large: the nearest integer, and the rest
            let half = 1u << (shift - 1);
            let low = lo[c][q] + half;
            let high = hi[c][q] + select(0, 1, low < half);
            W1[at + 4 * q] = i32((bitcast<u32>(high) << (32 - shift)) | (low >> shift));
            W2[at + 4 * q] = (f32(i32(low & ((1u << shift) - 1)) - i32(half)) + s.rest[c][q]) * exp2(-f32(shift));`}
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

export const EXCHANGE_SHADERS = {
    half: HALF(false), square: SQUARE(false), halfSingle: HALF(true), squareSingle: SQUARE(true),
};

// Compare with the kernels for a small case
export async function checkExchange(gpu) {
    const [n, no, nq] = [37, 5, 51];
    const some = (count, most) => Float64Array.from({ length: count }, (_, k) => most * Math.sin(k * k + 1) ** 3);
    const O = some(n * no, 0.9);
    const { mine, K } = scoped(() => {
        const B = put64(some(n * (n + 1) / 2 * nq, 3));
        const w = put64(some(nq, 1).map(Math.abs));
        const k = zeros64(n * n);
        kernels.exchange(0, n, no, nq, B, w, put64(O), k);
        return { mine: GpuExchange.make(gpu, n, nq, B, w), K: read(k, n * n) };
    });
    const close = (found, right, limit) => {
        const largest = right.reduce((m, x) => Math.max(m, Math.abs(x)), 0);
        return found.every((x, k) => Math.abs(x - right[k]) < limit * largest);
    };
    try {
        return close(await mine.exchange(O, no, false), K, 1e-9) && close(await mine.exchange(O, no, true), K, 1e-5);
    } finally {
        mine.destroy();
    }
}

const largestOf = array => array.reduce((m, x) => Math.max(m, Math.abs(x)), 0);
const unitFor = most => 2 ** (Math.ceil(Math.log2(most || 1)) - BITS);

// Integers and rests in a unit
function split(array, unit) {
    const whole = Int32Array.from(array, x => Math.round(x / unit));
    return [whole, Float32Array.from(array, (x, k) => x / unit - whole[k])];
}

export class GpuExchange extends OnGpu {
    // B: address of the integrals, a row of nq fitting functions for each of n (n + 1) / 2 pairs,
    // with the weights w for exchange (kernels exchange). Returns null if they are too large.
    static make(gpu, n, nq, B, weights) {
        const nq4 = Math.ceil(nq / 4);
        const bytes = n * (n + 1) / 2 * nq4 * 16;               // the half of B in double precision
        return bytes <= gpu.device.limits.maxStorageBufferBindingSize ? new GpuExchange(gpu, n, nq, nq4, bytes, B, weights) : null;
    }

    constructor(gpu, n, nq, nq4, bytes, B, weights) {
        super(gpu);
        Object.assign(this, { n, nq, nq4, n4: Math.ceil(n / 4) });
        const stride = 4 * nq4;
        this.A = this.buffer(bytes, GPUBufferUsage.STORAGE, true);
        const A = new Int32Array(this.A.getMappedRange());
        scoped(() => {
            scoped(() => {
                const at = alloc64(n * nq);
                this.unit = unitFor(kernels.sizeOfIntegrals(n, nq, B, weights, at));
                this.norm = Math.sqrt(largestOf(f64(at, n * nq)));      // of A^Q_μν over ν
            });
            const row = alloc32(n * stride);
            for (let mu = 0, first = 0; mu < n; first += ++mu) {
                kernels.wholeIntegrals(mu, nq, stride, B + 8 * first * nq, weights, this.unit * 2 ** -MORE, row);
                A.set(i32(row, (mu + 1) * stride), first * stride);
            }
        });
        this.A.unmap();
    }

    // K, n × n, for orbitals O, n × no. Single precision takes less time.
    exchange(O, no, single) {
        const { n, n4, nq4 } = this;
        const no4 = Math.ceil(no / 4);
        // Every element of W is at most the norm of a row of A times that of an orbital
        const orbitals = new Float64Array(no);
        O.forEach((x, k) => { orbitals[k % no] += x * x; });
        const unitO = unitFor(largestOf(O));
        const unit = this.unit * unitO;
        const shift = Math.max(1, Math.log2(unitFor(1.001 * this.norm * Math.sqrt(Math.max(...orbitals))) / unit));
        const each = Math.min(no4, 8 * Math.ceil(MAX_HALF / (n4 * 4 * 16 * nq4 * 8 * 8)));     // of 4 orbitals, a multiple of a tile
        const stride = 16 * nq4 * each;
        const size = 64 * n4 * n4;
        return this.run(() => {
            const sorted = new Float64Array(4 * no4 * n);
            for (let mu = 0, k = 0; mu < n; mu++) for (let i = 0; i < no; i++, k++) sorted[4 * ((i >> 2) * n + mu) + (i & 3)] = O[k];
            const orbitalsAt = split(sorted, unitO).map(array => this.filled(array));
            const W = [0, 1].map(k => (k || !single ? this.buffer(16 * n4 * stride) : null));
            const sums = [0, 1, 2].map(k => (k === 2 || !single ? this.buffer(size, GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_SRC) : null));
            const steps = [];
            const tiles = Math.ceil(n4 / 8);
            const kind = single ? 'Single' : '';
            for (let first = 0; first < no4; first += each) {
                const some = Math.min(each, no4 - first);
                steps.push([`half${kind}`, [n, nq4, some, stride, shift, first], [this.A, ...orbitalsAt, ...W], [Math.ceil(nq4 / 8), Math.ceil(some / 8), n]]);
                steps.push([`square${kind}`, [n4, 16 * nq4 * some, stride], [...W, ...sums], [tiles, tiles, 1]]);
            }
            return { steps, results: sums.filter(Boolean) };
        }, (...found) => {
            const rest = new Float32Array(found.at(-1));
            const [low, high] = single ? [] : [new Uint32Array(found[0]), new Int32Array(found[1])];
            const K = new Float64Array(n * n);
            const scale = (unit * 2 ** shift) ** 2;
            for (let mu = 0; mu < n; mu++) for (let nu = 0; nu <= mu; nu++) {
                const at = 4 * (4 * ((nu >> 2) * n4 + (mu >> 2)) + (nu & 3)) + (mu & 3);
                K[mu * n + nu] = K[nu * n + mu] = scale * (single ? rest[at] : high[at] * 2 ** 32 + low[at] + rest[at]);
            }
            return K;
        });
    }
}
