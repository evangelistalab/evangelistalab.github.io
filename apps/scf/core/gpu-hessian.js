// What the exchange–correlation potential adds to the second derivatives by the positions of the
// atoms (see hessian.js and potentialHessian in native/grid.hpp), on the graphics processor, in
// single precision. With V the potential and V^x its change as the density follows the
// functions that move with x, and ψ^x = −Σ_μ (∂φ_μ)^x O_μ the change of the orbitals ψ,
//
//   FO^x = <φ|V|ψ^x> + <φ|V^x|ψ> − <∂φ|V|ψ>, the last one for the functions that move, and
//   E^xy = 2 Σ_i <ψ_i^y| V |ψ_i^x> + 2 Σ_i <ψ_i^y| V^x |ψ_i>, for each spin,
//
// up to what belongs to a single atom. So each block of points takes these steps:
//
//   the functions with first and second derivatives;
//   ψ^x and ψ, with their gradients;
//   Z^x = V ψ^x + V^x ψ, 4 numbers for the function and its gradient that it is multiplied by,
//   and as one more x, V ψ;
//   products of Z^x with ψ^y, and with the functions.

import { BLOCK, GpuGrid, TILE, stepsFor } from './gpu-grid.js';
import { PARTS } from './gpu-response.js';

const MOST_WORK = 5e9;                  // functions × points × orbitals in a submission, to keep these short
const [HIGH, LOW] = [14, 32];           // binary digits after the point: elements may be large next to a heavy nucleus

// Orbitals of all spins are in groups of 4: all4 of them, with split of the first spin. For a block and
// each x, there are 4 quantities for the groups of a spin, and then those of the next one. lists
// has for each block the number of atoms with functions there, na, a place for its results,
// where the functions of each atom start (na + 1), and the atoms.
const COMMON = `${BLOCK}
fn place(i: u32, split: u32, all4: u32, q: u32) -> u32 {
    if (i < split) { return q * split + i; }
    return 4 * split + q * (all4 - split) + i - split;
}`;

// For 32 points and 8 orbitals, of the 3 coordinates of an atom, or of ψ itself after the last one
const SHIFT = `
struct Sizes { first: u32, all4: u32, split: u32 }
@group(0) @binding(0) var<uniform> sizes: Sizes;
@group(0) @binding(1) var<storage, read> tasks: array<vec2u>;
@group(0) @binding(2) var<storage, read> blocks: array<Block>;
@group(0) @binding(3) var<storage, read> lists: array<u32>;
@group(0) @binding(4) var<storage, read> index: array<u32>;
@group(0) @binding(5) var<storage, read> O: array<vec4f>;
@group(0) @binding(6) var<storage, read> phi: array<vec4f>;
@group(0) @binding(7) var<storage, read_write> psi: array<vec4f>;
${COMMON}
@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) id: vec3u, @builtin(local_invocation_index) own: u32) {
    let task = tasks[sizes.first + id.x];
    let block = blocks[task.x];
    let i = 2 * id.y + (own >> 5);
    if (i >= sizes.all4) { return; }
    let point = (task.y & 7) * ${TILE} + (own & 31);
    let atom = task.y >> 3;
    let na = lists[block.a];
    let step = (block.nf + 3) / 4 * block.np;
    let wide = 4 * sizes.all4;
    var sum: array<vec4f, 9>;
    if (atom == na) {
        for (var f = 0u; f < block.nf; f++) {
            let o = O[index[block.index + f] * sizes.all4 + i];
            let at = block.phi + (f >> 2) * block.np + point;
            for (var q = 0u; q < 4; q++) { sum[q] += o * phi[at + q * step][f & 3]; }
        }
        for (var q = 0u; q < 4; q++) { psi[block.b + (3 * na * wide + place(i, sizes.split, sizes.all4, q)) * block.np + point] = sum[q]; }
        return;
    }
    let end = lists[block.a + 3 + atom];
    for (var f = lists[block.a + 2 + atom]; f < end; f++) {
        let o = O[index[block.index + f] * sizes.all4 + i];
        let at = block.phi + (f >> 2) * block.np + point;
        for (var q = 0u; q < 9; q++) { sum[q] -= o * phi[at + (q + 1) * step][f & 3]; }
    }
    var pairs = array<vec3u, 3>(vec3u(3, 4, 5), vec3u(4, 6, 7), vec3u(5, 7, 8));
    for (var k = 0u; k < 3; k++) {
        for (var q = 0u; q < 4; q++) {
            var part = k;
            if (q > 0) { part = pairs[k][q - 1]; }
            psi[block.b + ((3 * atom + k) * wide + place(i, sizes.split, sizes.all4, q)) * block.np + point] = sum[part];
        }
    }
}`;

// For 32 points of one x
const COMBINE = `
struct Sizes { first: u32, all4: u32, split: u32, points: u32, spins: u32 }
@group(0) @binding(0) var<uniform> sizes: Sizes;
@group(0) @binding(1) var<storage, read> tasks: array<vec2u>;
@group(0) @binding(2) var<storage, read> blocks: array<Block>;
@group(0) @binding(3) var<storage, read> lists: array<u32>;
@group(0) @binding(4) var<storage, read> potential: array<vec4f>;
@group(0) @binding(5) var<storage, read> K: array<f32>;
@group(0) @binding(6) var<storage, read> psi: array<vec4f>;
@group(0) @binding(7) var<storage, read_write> Z: array<vec4f>;
${COMMON}
@compute @workgroup_size(${TILE})
fn main(@builtin(workgroup_id) id: vec3u, @builtin(local_invocation_index) own: u32) {
    let task = tasks[sizes.first + id.x];
    let block = blocks[task.x];
    let point = (task.y & 7) * ${TILE} + own;
    let x = task.y >> 3;
    let last = 3 * lists[block.a];
    let wide = 4 * sizes.all4;
    let mine = block.b + x * wide * block.np + point;
    let still = block.b + last * wide * block.np + point;
    let dim = ${PARTS} * sizes.spins;
    var change: array<f32, ${2 * PARTS}>;       // of the density, and then of the potential
    if (x < last) {
        var rho: array<f32, ${2 * PARTS}>;
        for (var i = 0u; i < sizes.all4; i++) {
            let s = select(${PARTS}u, 0u, i < sizes.split);
            let p0 = psi[still + place(i, sizes.split, sizes.all4, 0) * block.np];
            let m0 = psi[mine + place(i, sizes.split, sizes.all4, 0) * block.np];
            rho[s] += 2 * dot(p0, m0);
            for (var q = 1u; q < 4; q++) {
                let at = place(i, sizes.split, sizes.all4, q) * block.np;
                let p = psi[still + at];
                let m = psi[mine + at];
                rho[s + q] += 2 * (dot(p0, m) + dot(p, m0));
                rho[s + 4] += dot(p, m);
            }
        }
        for (var r = 0u; r < dim; r++) {
            for (var q = 0u; q < dim; q++) { change[r] += K[(r * dim + q) * sizes.points + block.points + point] * rho[q]; }
        }
    }
    for (var i = 0u; i < sizes.all4; i++) {
        let spin = select(1u, 0u, i < sizes.split);
        let s = ${PARTS} * spin;
        let at = 2 * (spin * sizes.points + block.points + point);
        let f = potential[at];
        let tau = 0.5 * potential[at + 1].x;
        let d = vec4f(change[s], change[s + 1], change[s + 2], change[s + 3]);
        let dtau = 0.5 * change[s + 4];
        var p: mat4x4f;
        var m: mat4x4f;
        for (var q = 0u; q < 4; q++) {
            let at = place(i, sizes.split, sizes.all4, q) * block.np;
            p[q] = psi[still + at];
            m[q] = psi[mine + at];
        }
        Z[mine + place(i, sizes.split, sizes.all4, 0) * block.np] = m * f + p * d;
        for (var q = 1u; q < 4; q++) {
            Z[mine + place(i, sizes.split, sizes.all4, q) * block.np] = f[q] * m[0] + tau * m[q] + d[q] * p[0] + dtau * p[q];
        }
    }
}`;

// Products of ψ^x with Z^y for 8 x and 8 y
const INNER = `
struct Sizes { first: u32, all4: u32 }
@group(0) @binding(0) var<uniform> sizes: Sizes;
@group(0) @binding(1) var<storage, read> tasks: array<vec2u>;
@group(0) @binding(2) var<storage, read> blocks: array<Block>;
@group(0) @binding(3) var<storage, read> lists: array<u32>;
@group(0) @binding(4) var<storage, read> psi: array<vec4f>;
@group(0) @binding(5) var<storage, read> Z: array<vec4f>;
@group(0) @binding(6) var<storage, read_write> h: array<f32>;
${BLOCK}
var<workgroup> a: array<array<vec4f, 64>, 8>;
var<workgroup> b: array<array<vec4f, 64>, 8>;
@compute @workgroup_size(8, 8)
fn main(@builtin(workgroup_id) id: vec3u, @builtin(local_invocation_id) own: vec3u, @builtin(local_invocation_index) me: u32) {
    let task = tasks[sizes.first + id.x];
    let block = blocks[task.x];
    let nx = 3 * lists[block.a];
    let x = 8 * (task.y >> 16);
    let y = 8 * (task.y & 65535);
    let size = 4 * sizes.all4 * block.np;
    var sum = 0f;
    for (var start = 0u; start < size; start += 64) {
        for (var k = 0u; k < 8; k++) {
            var v = vec4f(0);
            var w = vec4f(0);
            if (x + k < nx) { v = psi[block.b + (x + k) * size + start + me]; }
            if (y + k < nx) { w = Z[block.b + (y + k) * size + start + me]; }
            a[k][me] = v;
            b[k][me] = w;
        }
        workgroupBarrier();
        for (var g = 0u; g < 64; g++) { sum += dot(a[own.x][g], b[own.y][g]); }
        workgroupBarrier();
    }
    if (x + own.x < nx && y + own.y < nx) { h[lists[block.a + 1] + (x + own.x) * nx + y + own.y] = sum; }
}`;

// Add the products of 32 functions with 32 columns of Z, orbitals of some x; or for kind 1 to 3 those of
// their derivatives along one axis with V ψ
const ATTACH = `
struct Sizes { first: u32, all4: u32, split: u32, n3: u32 }
@group(0) @binding(0) var<uniform> sizes: Sizes;
@group(0) @binding(1) var<storage, read> tasks: array<vec2u>;
@group(0) @binding(2) var<storage, read> blocks: array<Block>;
@group(0) @binding(3) var<storage, read> lists: array<u32>;
@group(0) @binding(4) var<storage, read> index: array<u32>;
@group(0) @binding(5) var<storage, read> phi: array<vec4f>;
@group(0) @binding(6) var<storage, read> Z: array<vec4f>;
@group(0) @binding(7) var<storage, read_write> F: array<atomic<i32>>;
${COMMON}
var<workgroup> a1: array<array<vec4f, 8>, 8>;
var<workgroup> a2: array<array<vec4f, 8>, 8>;
var<workgroup> b1: array<array<vec4f, 8>, 8>;
var<workgroup> b2: array<array<vec4f, 8>, 8>;
@compute @workgroup_size(8, 8)
fn main(@builtin(workgroup_id) id: vec3u, @builtin(local_invocation_id) own: vec3u) {
    let task = tasks[sizes.first + id.x];
    let block = blocks[task.x >> 2];
    let kind = task.x & 3;
    let rows = 8 * (task.y >> 16);
    let columns = 8 * (task.y & 65535);
    let na = lists[block.a];
    let nf4 = (block.nf + 3) / 4;
    let step = nf4 * block.np;
    var parts = array<vec4u, 4>(vec4u(0, 1, 2, 3), vec4u(1, 4, 5, 6), vec4u(2, 5, 7, 8), vec4u(3, 6, 8, 9));
    let part = parts[kind];
    let start_x = select(3 * na, 0u, kind == 0);
    let count = select(1u, 3 * na, kind == 0) * sizes.all4;
    var sum: mat4x4f;
    for (var round = 0u; round < 2; round++) {
        for (var start = 0u; start < block.np; start += 8) {
            let c4 = own.y;
            let g = own.x;                  // one of 8 points, for 4 functions and for 4 orbitals
            var x1 = vec4f(0);
            var x2 = vec4f(0);
            if (rows + c4 < nf4) {
                let at = block.phi + (rows + c4) * block.np + start + g;
                x1 = phi[at + part[2 * round] * step];
                x2 = phi[at + part[2 * round + 1] * step];
            }
            a1[c4][g] = x1;
            a2[c4][g] = x2;
            x1 = vec4f(0);
            x2 = vec4f(0);
            let column = columns + c4;
            if (column < count) {
                let at = block.b + (start_x + column / sizes.all4) * 4 * sizes.all4 * block.np + start + g;
                let i = column % sizes.all4;
                x1 = Z[at + place(i, sizes.split, sizes.all4, 2 * round) * block.np];
                x2 = Z[at + place(i, sizes.split, sizes.all4, 2 * round + 1) * block.np];
            }
            b1[c4][g] = x1;
            b2[c4][g] = x2;
            workgroupBarrier();
            for (var g = 0u; g < 8; g++) {
                let x1 = a1[own.x][g];
                let x2 = a2[own.x][g];
                let y1 = b1[own.y][g];
                let y2 = b2[own.y][g];
                sum[0] += x1 * y1.x + x2 * y2.x;
                sum[1] += x1 * y1.y + x2 * y2.y;
                sum[2] += x1 * y1.z + x2 * y2.z;
                sum[3] += x1 * y1.w + x2 * y2.w;
            }
            workgroupBarrier();
        }
    }
    let column = columns + own.y;
    if (column >= count) { return; }
    var x = sizes.n3 + kind - 1;
    if (kind == 0) {
        let mine = column / sizes.all4;
        x = 3 * lists[block.a + 3 + na + mine / 3] + mine % 3;
    }
    for (var c = 0u; c < 4; c++) {
        let high = round(sum[c] * ${2 ** HIGH});
        let low = vec4i(round((sum[c] - high * ${2 ** -HIGH}) * ${2 ** LOW}));
        for (var r = 0u; r < 4; r++) {
            let row = 4 * (rows + own.x) + r;
            if (row >= block.nf) { continue; }
            let at = 2 * (4 * ((index[block.index + row] * (sizes.n3 + 3) + x) * sizes.all4 + column % sizes.all4) + c);
            atomicAdd(&F[at], i32(high[r]));
            atomicAdd(&F[at + 1], low[r]);
        }
    }
}`;

export const HESSIAN_SHADERS = { shift: SHIFT, combine: COMBINE, inner: INNER, attach: ATTACH };

export class GpuHessian extends GpuGrid {
    // grid: blocks, each with atoms, { atom, from } for those with functions there; Os: the orbitals of
    // each spin. Returns null if this cannot do it.
    static make(gpu, atoms, basis, grid, parts, Os) {
        if (!GpuGrid.fits(basis, grid)) return null;
        const all4 = Os.reduce((sum, { no }) => sum + Math.ceil(no / 4), 0);
        const lists = [];
        const places = [];
        let results = 0;
        for (const { atoms: own, index } of grid) {
            places.push(lists.length);
            lists.push(own.length, results, ...own.map(a => a.from), index.length, ...own.map(a => a.atom));
            results += (3 * own.length) ** 2;
        }
        const mine = new GpuHessian(gpu, atoms, basis, grid, parts, { quantities: 10, places, room: (block, np) => (3 * block.atoms.length + 1) * 4 * all4 * np });
        Object.assign(mine, { Os, atomOf: basis.atomOf, all4, results, n3: 3 * atoms.length, lists: mine.filled(Uint32Array.from(lists)) });
        mine.prepare();
        return mine;
    }

    prepare() {
        const { grid, all4, Os, n, batches } = this;
        const tasks = { shift: [], combine: [], inner: [], attach: [] };
        let b = 0;
        batches.forEach((batch, k) => {
            const before = Object.values(tasks).map(list => list.length / 2);
            batch.work = 0;
            for (; b < grid.length && this.starts[b] < batch.points[1]; b++) {
                const { atoms: { length: na }, index: { length: nf }, n: np } = grid[b];
                const nx = 3 * na;
                const tiles = Math.ceil(np / TILE);
                for (let t = 0; t < tiles; t++) {
                    for (let a = 0; a <= na; a++) tasks.shift.push(b, 8 * a + t);
                    for (let x = 0; x <= nx; x++) tasks.combine.push(b, 8 * x + t);
                }
                for (let x = 0; x < nx / 8; x++) for (let y = 0; y <= x; y++) tasks.inner.push(b, 65536 * x + y);
                for (let kind = 0; kind < 4; kind++) {
                    const count = (kind ? 1 : nx) * all4;
                    for (let row = 0; row < nf / TILE; row++) for (let column = 0; column < count / 8; column++) tasks.attach.push(4 * b + kind, 65536 * row + column);
                }
                batch.work += nf * np * nx * 4 * all4;
            }
            Object.keys(tasks).forEach((name, i) => { batches[k][name] = [before[i], tasks[name].length / 2]; });
        });
        for (const [name, list] of Object.entries(tasks)) this.tasks[name] = this.filled(Uint32Array.from(list));
        const orbitals = new Float32Array(4 * n * all4);
        for (let mu = 0, to = 0; mu < n; mu++) {
            for (const { O, no } of Os) {
                orbitals.set(O.subarray(mu * no, (mu + 1) * no), to);
                to += 4 * Math.ceil(no / 4);
            }
        }
        this.orbitals = this.filled(orbitals);
    }

    // f: from potentials, and K: dim × dim × points numbers from setMatrices. Resolves to { hess, FO } for the points here
    async compute(f, K) {
        const { grid, tasks, batches, blocks, lists, index, groups, at, data, orbitals, points, all4, Os, n, n3 } = this;
        const split = Math.ceil(Os[0].no / 4);
        const [phi, psi, Z] = [this.most, this.mostOwn, this.mostOwn].map(size => this.buffer(16 * size));
        const { STORAGE, COPY_SRC } = GPUBufferUsage;
        const h = this.buffer(4 * this.results, STORAGE | COPY_SRC);
        const F = this.buffer(32 * n * (n3 + 3) * all4, STORAGE | COPY_SRC);
        const [potential, matrices] = [this.filled(Float32Array.from(f)), this.filled(K)];
        const stepsOf = batch => [
            ...stepsFor('evaluateSecond', batch.evaluate, [this.terms], [tasks.evaluate, groups, blocks, at, data, phi]),
            ...stepsFor('shift', batch.shift, [all4, split], [tasks.shift, blocks, lists, index, orbitals, phi, psi], Math.ceil(all4 / 2)),
            ...stepsFor('combine', batch.combine, [all4, split, points, Os.length], [tasks.combine, blocks, lists, potential, matrices, psi, Z]),
            ...stepsFor('inner', batch.inner, [all4], [tasks.inner, blocks, lists, psi, Z, h]),
            ...stepsFor('attach', batch.attach, [all4, split, n3], [tasks.attach, blocks, lists, index, phi, Z, F]),
        ];
        // All are submitted right away, so that this thread can do something else
        const runs = [];
        for (let k = 0; k < batches.length;) {
            const some = [];
            for (let work = 0; k < batches.length && (!some.length || work + batches[k].work <= MOST_WORK); k++) {
                some.push(batches[k]);
                work += batches[k].work;
            }
            const last = k === batches.length;
            runs.push(this.run(() => ({ steps: some.flatMap(stepsOf), results: last ? [h, F] : [] }), (...found) => found));
        }
        const [products, matrix] = (await Promise.all(runs)).at(-1);

        const hess = new Float64Array(n3 * n3);
        const both = Os.length === 1 ? 2 : 1;
        const own = new Float32Array(products);
        let from = 0;
        for (const { atoms } of grid) {
            const nx = 3 * atoms.length;
            const place = x => 3 * atoms[Math.floor(x / 3)].atom + x % 3;
            for (let x = 0; x < nx; x++) for (let y = 0; y <= x; y++) {
                const value = 2 * both * own[from + x * nx + y];
                hess[place(x) * n3 + place(y)] += value;
                if (x !== y) hess[place(y) * n3 + place(x)] += value;
            }
            from += nx * nx;
        }
        const all = new Int32Array(matrix);
        const wide = (n3 + 3) * all4;
        let first = 0;
        const FO = Os.map(({ no }) => {
            const out = new Float64Array(n3 * n * no);
            const add = (x, mu, factor, column) => {
                for (let i = 0, k = 8 * (mu * wide + column * all4 + first), to = (x * n + mu) * no; i < no; i++, k += 2) {
                    out[to + i] += factor * (all[k] * 2 ** -HIGH + all[k + 1] * 2 ** -LOW);
                }
            };
            for (let mu = 0; mu < n; mu++) {
                for (let x = 0; x < n3; x++) add(x, mu, 1, x);
                for (let q = 0; q < 3; q++) add(3 * this.atomOf[mu] + q, mu, -1, n3 + q);
            }
            first += Math.ceil(no / 4);
            return out;
        });
        return { hess, FO };
    }
}
