// The response of an exchange–correlation potential to changes C1 of the occupied orbitals (see
// engine-response.js) on the graphics processor, in single precision, as in the kernels. Four steps,
// for many changes at a time:
//
//   the functions of a batch of blocks, as for the density (gpu-grid.js);
//   changes of the density, its gradient and tau, 5 numbers per point and spin, from C1;
//   changes of the potential from these, with a matrix for each point: the functional is
//   only needed for that, once, on the main processor;
//   V1 O, for the functions and occupied orbitals, as sums over blocks in two integers.

import { BLOCK, GpuGrid, HIGH, LOW, TILE, stepsFor } from './gpu-grid.js';
import { f64, kernels, put64, scoped, zeros64 } from './native.js';

const MOST_WORK = 5e9;                  // functions × points × orbitals in a submission, to keep these short
const MOST_CHANGES = 64e6;              // bytes of a buffer for some changes
export const PARTS = 5;                        // numbers per point and spin

// Orbitals are in groups of 4, with no4 for each change. 32 points and 32 orbitals at a time, for changes
// that belong to this workgroup alone
const CHANGES = `
struct Sizes { first: u32, no4: u32, points: u32, spin: u32, dim: u32, each: u32, count: u32 }
@group(0) @binding(0) var<uniform> sizes: Sizes;
@group(0) @binding(1) var<storage, read> tasks: array<u32>;
@group(0) @binding(2) var<storage, read> blocks: array<Block>;
@group(0) @binding(3) var<storage, read> index: array<u32>;
@group(0) @binding(4) var<storage, read> C1: array<vec4f>;
@group(0) @binding(5) var<storage, read> phi: array<vec4f>;
@group(0) @binding(6) var<storage, read> psi: array<vec4f>;
@group(0) @binding(7) var<storage, read_write> rho: array<vec4f>;
${BLOCK}
// 8 functions at a time; and then what 4 orbitals add to the first 4 numbers, and to the last
var<workgroup> a: array<array<array<vec4f, 8>, 8>, 4>;      // quantity, function, 4 points
var<workgroup> b: array<array<vec4f, 8>, 8>;                // 4 orbitals, function
@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) id: vec3u, @builtin(local_invocation_index) own: u32) {
    let task = tasks[sizes.first + id.x];
    let block = blocks[task >> 3];
    let start = (task & 7) * ${TILE};
    let step = (block.nf + 3) / 4 * block.np;
    let wide = sizes.count * sizes.no4;
    let g = own & 7;
    let i = own >> 3;
    let end = min((id.y + 1) * sizes.each, sizes.count) * sizes.no4;
    for (var orbitals = id.y * sizes.each * sizes.no4; orbitals < end; orbitals += 8) {
        var psi1: array<mat4x4f, 4>;
        for (var first = 0u; first < block.nf; first += 8) {
            let f4 = (own >> 3) & 1;
            let q = own >> 4;
            var v: mat4x4f;
            if (first + 4 * f4 < block.nf) {
                let at = block.phi + q * step + (first / 4 + f4) * block.np + start + 4 * g;
                v = transpose(mat4x4f(phi[at], phi[at + 1], phi[at + 2], phi[at + 3]));
            }
            for (var c = 0u; c < 4; c++) { a[q][4 * f4 + c][g] = v[c]; }
            var o = vec4f(0);
            if (first + g < block.nf && orbitals + i < end) { o = C1[index[block.index + first + g] * wide + orbitals + i]; }
            b[i][g] = o;
            workgroupBarrier();
            for (var f = 0u; f < 8; f++) {
                let o = b[i][f];
${[0, 1, 2, 3].map(q => `                let v${q} = a[${q}][f][g];
                psi1[${q}][0] += o.x * v${q};
                psi1[${q}][1] += o.y * v${q};
                psi1[${q}][2] += o.z * v${q};
                psi1[${q}][3] += o.w * v${q};`).join('\n')}
            }
            workgroupBarrier();
        }
        var sum: array<vec4f, ${PARTS}>;
        if (orbitals + i < end) {
            var psi0: array<mat4x4f, 4>;
            for (var q = 0u; q < 4; q++) {
                let at = (q * sizes.no4 + (orbitals + i) % sizes.no4) * sizes.points + block.points + start + 4 * g;
                psi0[q] = transpose(mat4x4f(psi[at], psi[at + 1], psi[at + 2], psi[at + 3]));
            }
            for (var c = 0u; c < 4; c++) {
                sum[0] += 2 * psi0[0][c] * psi1[0][c];
                for (var q = 1u; q < 4; q++) {
                    sum[q] += 2 * (psi0[0][c] * psi1[q][c] + psi0[q][c] * psi1[0][c]);
                    sum[4] += psi0[q][c] * psi1[q][c];
                }
            }
        }
        for (var q = 0u; q < 4; q++) { a[q][i][g] = sum[q]; }
        b[i][g] = sum[4];
        workgroupBarrier();
        // One invocation for each of the 4 points
        for (var k = 0u; k < 8 && i == 0 && orbitals + k < end; k++) {
            let change = (orbitals + k) / sizes.no4;
            let to = ((change * sizes.dim + sizes.spin * ${PARTS}) * sizes.points + block.points + start) / 4 + g;
            for (var q = 0u; q < 4; q++) { rho[to + q * sizes.points / 4] += a[q][k][g]; }
            rho[to + sizes.points] += b[k][g];
        }
        workgroupBarrier();
    }
}`;

// From changes of the density to those of the potential, in place, for 4 points and a change
const RESPOND = `
struct Sizes { first: u32, end: u32, points4: u32, dim: u32 }
@group(0) @binding(0) var<uniform> sizes: Sizes;
@group(0) @binding(1) var<storage, read> K: array<vec4f>;
@group(0) @binding(2) var<storage, read_write> rho: array<vec4f>;
@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) id: vec3u) {
    let at = sizes.first + id.x;
    if (at >= sizes.end) { return; }
    var x: array<vec4f, ${2 * PARTS}>;
    for (var q = 0u; q < sizes.dim; q++) { x[q] = rho[(id.y * sizes.dim + q) * sizes.points4 + at]; }
    for (var r = 0u; r < sizes.dim; r++) {
        var sum = vec4f(0);
        for (var q = 0u; q < sizes.dim; q++) { sum += K[(r * sizes.dim + q) * sizes.points4 + at] * x[q]; }
        rho[(id.y * sizes.dim + r) * sizes.points4 + at] = sum;
    }
}`;

// Add sum_g phi (f0 psi + f . grad psi) + grad phi . (f psi + 1/2 f4 grad psi) for 32 functions (x) and
// 32 orbitals of some changes (y)
const PROJECT = `
struct Sizes { first: u32, no4: u32, points: u32, spin: u32, dim: u32, wide: u32 }
@group(0) @binding(0) var<uniform> sizes: Sizes;
@group(0) @binding(1) var<storage, read> tasks: array<u32>;
@group(0) @binding(2) var<storage, read> blocks: array<Block>;
@group(0) @binding(3) var<storage, read> index: array<u32>;
@group(0) @binding(4) var<storage, read> f: array<vec4f>;
@group(0) @binding(5) var<storage, read> phi: array<vec4f>;
@group(0) @binding(6) var<storage, read> psi: array<vec4f>;
@group(0) @binding(7) var<storage, read_write> V: array<atomic<i32>>;
${BLOCK}
var<workgroup> a1: array<array<vec4f, 8>, 8>;
var<workgroup> a2: array<array<vec4f, 8>, 8>;
var<workgroup> b1: array<array<vec4f, 8>, 8>;
var<workgroup> b2: array<array<vec4f, 8>, 8>;
@compute @workgroup_size(8, 8)
fn main(@builtin(workgroup_id) id: vec3u, @builtin(local_invocation_id) own: vec3u, @builtin(local_invocation_index) me: u32) {
    let task = tasks[sizes.first + id.x];
    let block = blocks[task >> 6];
    let rows = 8 * (task & 63);
    let columns = 8 * id.y;
    let nf4 = (block.nf + 3) / 4;
    let step = nf4 * block.np;
    var sum: mat4x4f;
    for (var round = 0u; round < 2; round++) {
        for (var start = 0u; start < block.np; start += 8) {
            let c4 = own.y;
            let g = own.x;                  // one of 8 points, for 4 functions and for 4 orbitals
            let point = block.points + start + g;
            var x1 = vec4f(0);
            var x2 = vec4f(0);
            if (rows + c4 < nf4) {
                let at = block.phi + (rows + c4) * block.np + start + g + 2 * round * step;
                x1 = phi[at];
                x2 = phi[at + step];
            }
            a1[c4][g] = x1;
            a2[c4][g] = x2;
            x1 = vec4f(0);
            x2 = vec4f(0);
            let column = columns + c4;
            if (column < sizes.wide) {
                let at_f = ((column / sizes.no4 * sizes.dim + sizes.spin * ${PARTS}) * sizes.points + point) >> 2;
                let more = sizes.points / 4;
                let own4 = point & 3;
                let d = vec4f(f[at_f][own4], f[at_f + more][own4], f[at_f + 2 * more][own4], f[at_f + 3 * more][own4]);
                let tau = 0.5 * f[at_f + 4 * more][own4];
                let at = column % sizes.no4 * sizes.points + point;
                let row = sizes.no4 * sizes.points;
                let p0 = psi[at];
                if (round == 0) {
                    let p1 = psi[at + row];
                    x1 = d.x * p0 + d.y * p1 + d.z * psi[at + 2 * row] + d.w * psi[at + 3 * row];
                    x2 = d.y * p0 + tau * p1;
                } else {
                    x1 = d.z * p0 + tau * psi[at + 2 * row];
                    x2 = d.w * p0 + tau * psi[at + 3 * row];
                }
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
    if (column >= sizes.wide) { return; }
    for (var c = 0u; c < 4; c++) {
        let high = round(sum[c] * ${2 ** HIGH});
        let low = vec4i(round((sum[c] - high * ${2 ** -HIGH}) * ${2 ** LOW}));
        for (var r = 0u; r < 4; r++) {
            let row = 4 * (rows + own.x) + r;
            if (row >= block.nf) { continue; }
            let at = 2 * (4 * (index[block.index + row] * sizes.wide + column) + c);
            atomicAdd(&V[at], i32(high[r]));
            atomicAdd(&V[at + 1], low[r]);
        }
    }
}`;

export const RESPONSE_SHADERS = { changes: CHANGES, respond: RESPOND, project: PROJECT };

// Set those of a block with np points from start on, in all, which has dim × dim × points numbers
export function setMatrices(all, points, start, np, components, spins, triplet, rho, second) {
    const dim = PARTS * spins;
    scoped(() => {
        const count = spins * components;
        const size = count * count * np;
        const [drho, df] = [zeros64(size), zeros64(size)];
        const unit = f64(drho, size);
        for (let x = 0; x < count; x++) unit.fill(1, (x * count + x) * np, (x * count + x + 1) * np);
        kernels.functionalResponse(count, np, components, spins, triplet ? 1 : 0, rho, second, drho, df);
        const from = f64(df, size);
        const place = x => Math.floor(x / components) * PARTS + x % components;
        for (let x = 0; x < count; x++) for (let y = 0; y < count; y++) {
            const at = (x * count + y) * np;
            all.set(from.subarray(at, at + np), (place(y) * dim + place(x)) * points + start);
        }
    });
}

export class GpuResponse extends GpuGrid {
    // grid: blocks with their response, from prepareResponse, with components numbers for each point
    // and spin; nos: how many orbitals of each spin change. Returns null if this cannot do it.
    static make(gpu, atoms, basis, grid, parts, components, nos) {
        if (!GpuGrid.fits(basis, grid)) return null;
        const mine = new GpuResponse(gpu, atoms, basis, grid, parts);
        mine.prepare(components, nos);
        return mine;
    }

    prepare(components, nos) {
        const { points, starts, grid, gpu: { device: { limits } } } = this;
        Object.assign(this, { components, nos, dim: PARTS * nos.length, matrices: [] });
        this.psi = nos.map((no, s) => {
            const no4 = Math.ceil(no / 4);
            const all = new Float32Array(16 * no4 * points);
            grid.forEach(({ n: np, response }, b) => {
                const from = f64(response.psi[s], 4 * no * np);
                for (let q = 0, k = 0; q < 4; q++) for (let i = 0; i < no; i++) {
                    const to = 4 * ((q * no4 + (i >> 2)) * points + starts[b]) + (i & 3);
                    for (let g = 0; g < np; g++, k++) all[to + 4 * g] = from[k];
                }
            });
            return this.filled(all);
        });
        const wide = nos.reduce((sum, no) => sum + 4 * Math.ceil(no / 4), 0);
        const work = wide * grid.reduce((sum, { n: np, index }) => sum + np * index.length, 0);
        const bytes = Math.max(8 * this.n * wide, 4 * this.dim * points);
        this.together = Math.max(1, Math.floor(Math.min(MOST_WORK / work, Math.min(MOST_CHANGES, limits.maxStorageBufferBindingSize) / bytes)));
    }

    // Changes of the potential for those of the density, a matrix for each point: symmetric, and for
    // a closed shell different for opposite changes of the two spins
    matrixFor(triplet) {
        return this.matrices[triplet ? 1 : 0] ??= this.filled(this.pointMatrices(triplet));
    }

    pointMatrices(triplet) {
        const { points, starts, grid, components, dim } = this;
        const all = new Float32Array(dim * dim * points);
        grid.forEach(({ n: np, response: { rho, second } }, b) => setMatrices(all, points, starts[b], np, components, dim / PARTS, triplet, rho, second));
        return all;
    }

    // V1 O, count × n × no for each spin, as C1s
    async change(C1s, count, triplet) {
        const out = C1s.map(C1 => new Float64Array(C1.length));
        for (let from = 0; from < count; from += this.together) await this.changeSome(C1s, from, Math.min(this.together, count - from), triplet, out);
        return out;
    }

    changeSome(C1s, from, count, triplet, out) {
        const { n, nos, dim, points, tasks, blocks, index, psi } = this;
        const matrix = this.matrixFor(triplet);
        // The largest element of each change is 1, for the range of the integers
        const scale = Array.from({ length: count }, (_, y) => Math.max(...C1s.map((C1, s) => {
            const size = n * nos[s];
            return C1.subarray((from + y) * size, (from + y + 1) * size).reduce((m, x) => Math.max(m, Math.abs(x)), 0);
        })) || 1);
        const spins = nos.flatMap((no, s) => (no ? [{ s, no, no4: Math.ceil(no / 4), wide: count * Math.ceil(no / 4) }] : []));
        return this.run(() => {
            const rho = this.buffer(4 * count * dim * points);
            const changed = spins.map(({ s, no, no4, wide }) => {
                const all = new Float32Array(4 * n * wide);
                for (let y = 0; y < count; y++) for (let mu = 0, k = (from + y) * n * no; mu < n; mu++) {
                    for (let i = 0, to = 4 * (mu * wide + y * no4); i < no; i++) all[to + i] = C1s[s][k++] / scale[y];
                }
                return this.filled(all);
            });
            const sums = spins.map(({ wide }) => this.buffer(32 * n * wide, GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_SRC));
            const steps = this.eachBatch((batch, phi) => {
                const [first4, end4] = batch.points.map(p => p / 4);
                return [
                    ...spins.flatMap(({ s, no4 }, k) => {
                        // With the changes of a workgroup, 32 orbitals at a time have no gaps
                        const each = no4 % 8 === 0 ? 1 : no4 % 4 === 0 ? 2 : no4 % 2 === 0 ? 4 : 8;
                        return stepsFor('changes', batch.density, [no4, points, s, dim, each, count], [tasks.density, blocks, index, changed[k], phi, psi[s], rho], Math.ceil(count / each));
                    }),
                    ['respond', [first4, end4, points / 4, dim], [matrix, rho], [Math.ceil((end4 - first4) / 64), count]],
                    ...spins.flatMap(({ s, no4, wide }, k) => (
                        stepsFor('project', batch.rows, [no4, points, s, dim, wide], [tasks.rows, blocks, index, rho, phi, psi[s], sums[k]], Math.ceil(wide / 8)))),
                ];
            });
            return { steps, results: sums };
        }, (...found) => found.forEach((bytes, k) => {
            const { s, no, no4, wide } = spins[k];
            const all = new Int32Array(bytes);
            for (let y = 0; y < count; y++) for (let mu = 0, to = (from + y) * n * no; mu < n; mu++) {
                for (let i = 0, at = 8 * (mu * wide + y * no4); i < no; i++, at += 2) out[s][to++] = scale[y] * (all[at] * 2 ** -HIGH + all[at + 1] * 2 ** -LOW);
            }
        }));
    }
}
