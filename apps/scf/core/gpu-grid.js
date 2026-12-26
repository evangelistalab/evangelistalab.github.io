// The density on the grid and the matrix of an exchange–correlation potential, on the graphics
// processor, in single precision. The functional itself is for the main processor, in between.
//
// The functions of a block of points and their gradients are evaluated each time they are needed,
// for any angular momentum, from distances to the atoms that lose no digits: from the middle of
// the block. Matrices between functions add up over blocks in integers of 64 bits (in two parts), so
// that only the products within a block are rounded.

import { OnGpu } from './gpu.js';
import { alloc64, f64, kernels, read, scoped } from './native.js';

export const TILE = 32;                        // points, functions or orbitals that a workgroup shares
const MOST_PRIMITIVES = 32;
const MOST_L = 6;
const MOST_CONTRACTIONS = 16;
const MAX_FUNCTIONS = 128e6;            // bytes of functions at a time, for all threads
const MAX_GROUPS = 65535;               // workgroups in a step
export const [HIGH, LOW] = [20, 38];           // binary digits after the point, of the two parts of a sum

// A block has functions in rows of 4, padded, for value, x, y and z derivatives
export const BLOCK = `
struct Block { points: u32, np: u32, nf: u32, index: u32, phi: u32, a: u32, b: u32, c: u32 }`;

// For the points (32 in a workgroup) and functions of a group of an atom. second: also the second
// derivatives, for xx, xy, xz, yy, yz, zz
const evaluate = second => `
struct Sizes { first: u32, terms: u32 }
struct Group { block: u32, row: u32, l: u32, contractions: u32, primitives: u32, data: u32, x: f32, y: f32, z: f32, a: u32, b: u32, c: u32 }
@group(0) @binding(0) var<uniform> sizes: Sizes;
@group(0) @binding(1) var<storage, read> tasks: array<u32>;
@group(0) @binding(2) var<storage, read> groups: array<Group>;
@group(0) @binding(3) var<storage, read> blocks: array<Block>;
@group(0) @binding(4) var<storage, read> points: array<vec4f>;
@group(0) @binding(5) var<storage, read> data: array<f32>;
@group(0) @binding(6) var<storage, read_write> phi: array<f32>;
${BLOCK}
// exp(-x - more) for 0 <= x <= 50 and a tiny more
fn decay(x: f32, more: f32) -> f32 {
    let k = round(x * -1.44269504);
    let r = (-x - k * 0.693359375) + (k * 0.000212194440 - more);
    let e = 1 + r * (1 + r * (0.5 + r * (0.166666667 + r * (0.0416666667 + r * (0.00833333333 + r * (0.00138888889 + r * (0.000198412698 + r * 0.0000248015873)))))));
    return ldexp(e, i32(k));
}
@compute @workgroup_size(${TILE})
fn main(@builtin(workgroup_id) id: vec3u, @builtin(local_invocation_index) own: u32) {
    let task = tasks[sizes.first + id.x];
    let g = groups[task >> 3];
    let block = blocks[g.block];
    let point = (task & 7) * ${TILE} + own;
    let d = points[block.points + point].xyz + vec3f(g.x, g.y, g.z);
    let r2 = dot(d, d);
    // Radial parts, and (1/r) d/dr of them
    var radial: array<vec3f, ${MOST_CONTRACTIONS}>;
    for (var k = 0u; k < g.primitives; k++) {
        let a = data[g.data + k];
        if (a * r2 > 50) { continue; }
        let e = decay(a * r2, data[g.data + g.primitives + k] * r2);
        for (var c = 0u; c < g.contractions; c++) {
            radial[c] += data[g.data + g.primitives * (c + 2) + k] * e * vec3f(1, -2 * a, 4 * a * a);
        }
    }
    var power: array<vec3f, ${MOST_L + 1}>;
    power[0] = vec3f(1);
    for (var k = 0u; k < g.l; k++) { power[k + 1] = power[k] * d; }
    let size = 2 * g.l + 1;
    let step = 4 * ((block.nf + 3) / 4) * block.np;
    for (var m = 0u; m < size; m++) {
        var value = 0f;
        var slope = vec3f(0);
${second ? `        var same = vec3f(0);
        var mixed = vec3f(0);           // xy, xz, yz
` : ''}        let at = u32(data[sizes.terms + g.l * g.l + m]);
        let end = u32(data[sizes.terms + g.l * g.l + m + 1]);
        for (var t = at; t < end; t += 4) {
            let c = data[sizes.terms + t];
            let p = vec3u(vec3f(data[sizes.terms + t + 1], data[sizes.terms + t + 2], data[sizes.terms + t + 3]));
            let v = vec3f(power[p.x].x, power[p.y].y, power[p.z].z);
            let less = max(p, vec3u(1)) - 1;
            let s = vec3f(p) * vec3f(power[less.x].x, power[less.y].y, power[less.z].z);
            value += c * v.x * v.y * v.z;
            slope += c * vec3f(s.x * v.y * v.z, v.x * s.y * v.z, v.x * v.y * s.z);
${second ? `            let least = max(p, vec3u(2)) - 2;
            let u = vec3f(p * less) * vec3f(power[least.x].x, power[least.y].y, power[least.z].z);
            same += c * vec3f(u.x * v.y * v.z, v.x * u.y * v.z, v.x * v.y * u.z);
            mixed += c * vec3f(s.x * s.y * v.z, s.x * v.y * s.z, v.x * s.y * s.z);
` : ''}        }
        for (var c = 0u; c < g.contractions; c++) {
            let row = g.row + c * size + m;
            let to = 4 * (block.phi + (row >> 2) * block.np + point) + (row & 3);
            let s = slope * radial[c].x + value * d * radial[c].y;
            phi[to] = value * radial[c].x;
            phi[to + step] = s.x;
            phi[to + 2 * step] = s.y;
            phi[to + 3 * step] = s.z;
${second ? `            let r = radial[c];
            let w = same * r.x + (2 * slope * d + value) * r.y + value * d * d * r.z;
            let m = mixed * r.x + (slope.xxy * d.yzz + slope.yzz * d.xxy) * r.y + value * d.xxy * d.yzz * r.z;
            phi[to + 4 * step] = w.x;
            phi[to + 5 * step] = m.x;
            phi[to + 6 * step] = m.y;
            phi[to + 7 * step] = w.y;
            phi[to + 8 * step] = m.z;
            phi[to + 9 * step] = w.z;
` : ''}        }
    }
}`;

// The density of one spin, its gradient and tau, 5 numbers for each point, from the orbitals:
// for 32 points
const DENSITY = `
struct Sizes { first: u32, no: u32, points: u32, spin: u32 }
@group(0) @binding(0) var<uniform> sizes: Sizes;
@group(0) @binding(1) var<storage, read> tasks: array<u32>;
@group(0) @binding(2) var<storage, read> blocks: array<Block>;
@group(0) @binding(3) var<storage, read> index: array<u32>;
@group(0) @binding(4) var<storage, read> O: array<vec4f>;
@group(0) @binding(5) var<storage, read> phi: array<vec4f>;
@group(0) @binding(6) var<storage, read_write> rho: array<vec4f>;
${BLOCK}
var<workgroup> a: array<array<array<vec4f, 8>, 16>, 4>;     // quantity, function, 4 points
var<workgroup> b: array<array<vec4f, 16>, 8>;               // 4 orbitals, function
var<workgroup> parts: array<array<array<vec4f, 5>, 8>, 8>;
@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) id: vec3u, @builtin(local_invocation_index) own: u32) {
    let task = tasks[sizes.first + id.x];
    let block = blocks[task >> 3];
    let start = (task & 7) * ${TILE};
    let step = (block.nf + 3) / 4 * block.np;
    let no4 = (sizes.no + 3) / 4;
    let g = own & 7;
    let i = own >> 3;
    var sum: array<vec4f, 5>;
    for (var orbitals = 0u; orbitals < no4; orbitals += 8) {
        var psi0: mat4x4f;
        var psi1: mat4x4f;
        var psi2: mat4x4f;
        var psi3: mat4x4f;
        for (var first = 0u; first < block.nf; first += 16) {
            {
                let f4 = own & 3;
                let g4 = (own >> 2) & 7;
                for (var q = 2 * (own >> 5); q < 2 * (own >> 5) + 2; q++) {
                    var v: mat4x4f;
                    if (first + 4 * f4 < block.nf) {
                        let at = block.phi + q * step + (first / 4 + f4) * block.np + start + 4 * g4;
                        v = transpose(mat4x4f(phi[at], phi[at + 1], phi[at + 2], phi[at + 3]));
                    }
                    for (var c = 0u; c < 4; c++) { a[q][4 * f4 + c][g4] = v[c]; }
                }
                for (var k = own; k < 128; k += 64) {
                    let f = first + (k & 15);
                    let i4 = orbitals + (k >> 4);
                    var v = vec4f(0);
                    if (f < block.nf && i4 < no4) { v = O[index[block.index + f] * no4 + i4]; }
                    b[k >> 4][k & 15] = v;
                }
            }
            workgroupBarrier();
            for (var f = 0u; f < 16; f++) {
                let o = b[i][f];
                let v0 = a[0][f][g];
                psi0[0] += o.x * v0;
                psi0[1] += o.y * v0;
                psi0[2] += o.z * v0;
                psi0[3] += o.w * v0;
                let v1 = a[1][f][g];
                psi1[0] += o.x * v1;
                psi1[1] += o.y * v1;
                psi1[2] += o.z * v1;
                psi1[3] += o.w * v1;
                let v2 = a[2][f][g];
                psi2[0] += o.x * v2;
                psi2[1] += o.y * v2;
                psi2[2] += o.z * v2;
                psi2[3] += o.w * v2;
                let v3 = a[3][f][g];
                psi3[0] += o.x * v3;
                psi3[1] += o.y * v3;
                psi3[2] += o.z * v3;
                psi3[3] += o.w * v3;
            }
            workgroupBarrier();
        }
        for (var c = 0u; c < 4; c++) {
            sum[0] += psi0[c] * psi0[c];
            sum[1] += 2 * psi0[c] * psi1[c];
            sum[2] += 2 * psi0[c] * psi2[c];
            sum[3] += 2 * psi0[c] * psi3[c];
            sum[4] += 0.5 * (psi1[c] * psi1[c] + psi2[c] * psi2[c] + psi3[c] * psi3[c]);
        }
    }
    parts[g][i] = sum;
    workgroupBarrier();
    if (i > 0) { return; }
    for (var q = 0u; q < 5; q++) {
        var all = vec4f(0);
        for (var k = 0u; k < 8; k++) { all += parts[g][k][q]; }
        rho[((sizes.spin * 5 + q) * sizes.points + block.points + start) / 4 + g] = all;
    }
}`;

// Add the matrix between 32 functions and 32 others, sum_g (Z phi' + phi Z'), with Z = 1/2 f0 phi + f . grad phi,
// and with tau also 1/2 f4 grad phi . grad phi'. f has (f0, f) and (f4) for each point
const MATRIX = `
struct Sizes { first: u32, rounds: u32, points: u32, spin: u32, pairs: u32 }
@group(0) @binding(0) var<uniform> sizes: Sizes;
@group(0) @binding(1) var<storage, read> tasks: array<u32>;
@group(0) @binding(2) var<storage, read> blocks: array<Block>;
@group(0) @binding(3) var<storage, read> index: array<u32>;
@group(0) @binding(4) var<storage, read> f: array<vec4f>;
@group(0) @binding(5) var<storage, read> phi: array<vec4f>;
@group(0) @binding(6) var<storage, read_write> V: array<atomic<i32>>;
${BLOCK}
var<workgroup> a1: array<array<vec4f, ${TILE}>, 8>;
var<workgroup> a2: array<array<vec4f, ${TILE}>, 8>;
var<workgroup> b1: array<array<vec4f, ${TILE}>, 8>;
var<workgroup> b2: array<array<vec4f, ${TILE}>, 8>;
@compute @workgroup_size(8, 8)
fn main(@builtin(workgroup_id) id: vec3u, @builtin(local_invocation_id) own: vec3u, @builtin(local_invocation_index) me: u32) {
    let task = tasks[sizes.first + id.x];
    let block = blocks[task >> 12];
    let rows = 8 * ((task >> 6) & 63);
    let columns = 8 * (task & 63);
    let nf4 = (block.nf + 3) / 4;
    let step = nf4 * block.np;
    var sum: mat4x4f;
    for (var round = 0u; round < sizes.rounds; round++) {
        for (var start = 0u; start < block.np; start += ${TILE}) {
            for (var k = me; k < 256; k += 64) {
                let f4 = k >> 5;
                let g = k & 31;
                let point = 2 * (sizes.spin * sizes.points + block.points + start + g);
                let v = f[point];
                let tau = 0.5 * f[point + 1].x;
                for (var side = 0; side < 2; side++) {
                    let row = select(columns, rows, side == 0) + f4;
                    var x1 = vec4f(0);
                    var x2 = vec4f(0);
                    if (row < nf4) {
                        let at = block.phi + row * block.np + start + g;
                        if (round == 0) {
                            x1 = phi[at];
                            x2 = 0.5 * v.x * x1 + v.y * phi[at + step] + v.z * phi[at + 2 * step] + v.w * phi[at + 3 * step];
                        } else if (round == 1) {
                            x1 = phi[at + step];
                            x2 = phi[at + 2 * step];
                        } else {
                            x1 = phi[at + 3 * step];
                        }
                    }
                    if (side == 0) {
                        a1[f4][g] = select(tau * x1, x1, round == 0);
                        a2[f4][g] = select(tau * x2, x2, round == 0);
                    } else {
                        b1[f4][g] = select(x1, x2, round == 0);
                        b2[f4][g] = select(x2, x1, round == 0);
                    }
                }
            }
            workgroupBarrier();
            for (var g = 0u; g < ${TILE}; g++) {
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
    for (var c = 0u; c < 4; c++) {
        let column = 4 * (columns + own.y) + c;
        let high = round(sum[c] * ${2 ** HIGH});
        let low = vec4i(round((sum[c] - high * ${2 ** -HIGH}) * ${2 ** LOW}));
        for (var r = 0u; r < 4; r++) {
            let row = 4 * (rows + own.x) + r;
            if (row >= block.nf || column > row) { continue; }
            let mu = index[block.index + row];
            let at = 2 * (sizes.spin * sizes.pairs + mu * (mu + 1) / 2 + index[block.index + column]);
            atomicAdd(&V[at], i32(high[r]));
            atomicAdd(&V[at + 1], low[r]);
        }
    }
}`;

export const GRID_SHADERS = { evaluate: evaluate(false), evaluateSecond: evaluate(true), density: DENSITY, matrix: MATRIX };

const asBits = x => new Uint32Array(Float32Array.of(x).buffer)[0];

// Angular parts for every l and m: where the terms of each begin, and these
function angularData() {
    const count = (MOST_L + 1) ** 2;
    const starts = [];
    const terms = [];
    scoped(() => {
        const at = alloc64(4 * 28);
        for (let l = 0; l <= MOST_L; l++) for (let m = 0; m < 2 * l + 1; m++) {
            starts.push(count + 1 + terms.length);
            terms.push(...read(at, 4 * kernels.angularTerms(l, m, at)));
        }
    });
    return [...starts, count + 1 + terms.length, ...terms];
}

// Steps of at most MAX_GROUPS workgroups for tasks number first to last, with some for each
export const stepsFor = (name, [first, last], numbers, buffers, each = 1) => Array.from({ length: Math.ceil((last - first) / MAX_GROUPS) }, (_, k) => {
    const from = first + k * MAX_GROUPS;
    return [name, [from, ...numbers], buffers, [Math.min(MAX_GROUPS, last - from), each]];
});

export class GpuGrid extends OnGpu {
    // grid: from blocksOf of an Engine, parts: how many of these share the work. Returns null if
    // the functions are not what this can do.
    static make(gpu, atoms, basis, grid, parts) {
        return GpuGrid.fits(basis, grid) ? new GpuGrid(gpu, atoms, basis, grid, parts) : null;
    }

    static fits(basis, grid) {
        return grid.length > 0 && basis.groups.every(g => g.l <= MOST_L && g.exps.length <= MOST_PRIMITIVES && g.coefs.length <= MOST_CONTRACTIONS);
    }

    // With quantities of the functions in place of 4; the place of each block among other data, for a;
    // and room(block, np) in two more buffers for its own numbers, in units of 16 bytes, where they start at b
    constructor(gpu, atoms, basis, grid, parts, { quantities = 4, places = [], room = () => 0 } = {}) {
        super(gpu);
        this.n = basis.n;
        this.pairs = basis.n * (basis.n + 1) / 2;
        this.grid = grid;
        // Exponents of the groups, what these lose in single precision, coefficients, and the angular
        // parts. The loss would change all values of a function in the same direction.
        const data = [];
        const dataOf = basis.groups.map(g => {
            const at = data.length;
            data.push(...g.exps, ...g.exps.map(a => a - Math.fround(a)), ...g.coefs.flat());
            return at;
        });
        this.terms = data.length;
        data.push(...angularData());

        const blocks = new Uint32Array(8 * grid.length);
        const index = [];
        const groups = [];
        const tasks = { evaluate: [], density: [], matrix: [], rows: [] };
        const starts = () => Object.values(tasks).map(list => list.length);
        this.batches = [];                              // the tasks of each, by name, and its points
        let before = starts();
        let firstPoint = 0;
        const endBatch = () => {
            const after = starts();
            this.batches.push({ ...Object.fromEntries(Object.keys(tasks).map((name, k) => [name, [before[k], after[k]]])), points: [firstPoint, this.points] });
            before = after;
            firstPoint = this.points;
        };
        let used = 0;                                   // functions of this batch, 4 at a time
        let own = 0;                                    // and its own numbers
        this.most = 0;
        this.mostOwn = 0;
        this.points = 0;                                // with those that fill up tiles
        this.starts = [];                               // of the blocks
        grid.forEach((block, b) => {
            const nf = block.index.length;
            const tiles = Math.ceil(block.n / TILE);
            const np = tiles * TILE;
            const size = quantities * Math.ceil(nf / 4) * np;
            const ownSize = room(block, np);
            if (used && 16 * (used + size + 2 * (own + ownSize)) > MAX_FUNCTIONS / parts) {
                endBatch();
                used = 0;
                own = 0;
            }
            blocks.set([this.points, np, nf, index.length, used, places[b] ?? 0, own], 8 * b);
            let row = 0;
            const middle = block.range.map(([lo, hi]) => (lo + hi) / 2);
            for (const k of block.list) {
                const g = basis.groups[k];
                const atom = atoms[g.atom];
                const away = [atom.x, atom.y, atom.z].map((x, q) => asBits(middle[q] - x));
                for (let t = 0; t < tiles; t++) tasks.evaluate.push(8 * (groups.length / 12) + t);
                groups.push(b, row, g.l, g.coefs.length, g.exps.length, dataOf[k], ...away, 0, 0, 0);
                row += g.size;
            }
            index.push(...block.index);
            for (let t = 0; t < tiles; t++) tasks.density.push(8 * b + t);
            const wide = Math.ceil(nf / TILE);
            for (let i = 0; i < wide; i++) tasks.rows.push(64 * b + i);
            for (let i = 0; i < wide; i++) for (let j = 0; j <= i; j++) tasks.matrix.push(4096 * b + 64 * i + j);
            this.starts.push(this.points);
            this.points += np;
            used += size;
            own += ownSize;
            this.most = Math.max(this.most, used);
            this.mostOwn = Math.max(this.mostOwn, own);
        });
        endBatch();
        const points = new Float32Array(4 * this.points);
        grid.forEach((block, b) => {
            const middle = block.range.map(([lo, hi]) => (lo + hi) / 2);
            [block.x, block.y, block.z].forEach((at, q) => f64(at, block.n).forEach((x, k) => { points[4 * (this.starts[b] + k) + q] = x - middle[q]; }));
        });
        this.data = this.filled(Float32Array.from(data));
        this.blocks = this.filled(blocks);
        this.index = this.filled(Uint32Array.from(index));
        this.groups = this.filled(Uint32Array.from(groups));
        this.at = this.filled(points);
        this.tasks = Object.fromEntries(Object.entries(tasks).map(([name, list]) => [name, this.filled(Uint32Array.from(list))]));
    }

    // Steps for all batches: evaluate the functions, and then what more(batch, phi) needs
    eachBatch(more) {
        const phi = this.buffer(16 * this.most);
        const { tasks, groups, blocks, at, data } = this;
        return this.batches.flatMap(batch => [
            ...stepsFor('evaluate', batch.evaluate, [this.terms], [tasks.evaluate, groups, blocks, at, data, phi]), ...more(batch, phi),
        ]);
    }

    // Densities of the orbitals of each spin, as a function (b, nq) that returns those of block b as in the
    // kernel density: spins × nq × points
    density(Os) {
        const { n, points, starts, tasks, blocks, index, grid } = this;
        return this.run(() => {
            const rho = this.buffer(4 * 5 * Os.length * points, GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_SRC);
            const orbitals = Os.map(({ O, no }) => {
                const wide = 4 * Math.ceil(no / 4);
                const all = new Float32Array(wide * n);
                for (let mu = 0; mu < n; mu++) all.set(O.subarray(mu * no, (mu + 1) * no), mu * wide);
                return this.filled(all);
            });
            return {
                steps: this.eachBatch((batch, phi) => Os.flatMap(({ no }, s) => (
                    stepsFor('density', batch.density, [no, points, s], [tasks.density, blocks, index, orbitals[s], phi, rho])))),
                results: [rho],
            };
        }, bytes => {
            const all = new Float32Array(bytes);
            return (b, nq) => {
                const { n: np } = grid[b];
                const out = new Float64Array(Os.length * nq * np);
                for (let s = 0; s < Os.length; s++) for (let q = 0; q < nq; q++) {
                    const at = (5 * s + q) * points + starts[b];
                    out.set(all.subarray(at, at + np), (s * nq + q) * np);
                }
                return out;
            };
        });
    }

    // Room for potentials: { f, set(b, nq, values) } for those of a block, spins × nq × points
    potentials(spins) {
        const { points, starts, grid } = this;
        const f = new Float64Array(8 * spins * points);
        const set = (b, nq, values) => {
            const { n: np } = grid[b];
            for (let s = 0, from = 0; s < spins; s++) for (let q = 0; q < nq; q++) {
                const at = 8 * (s * points + starts[b]) + q;
                for (let k = 0; k < np; k++, from++) f[at + 8 * k] = values[from];
            }
        };
        return { f, set };
    }

    // Those of a block, as they were given to set
    potentialsOf(f, b, nq, spins) {
        const { points, starts, grid } = this;
        const { n: np } = grid[b];
        const out = new Float64Array(spins * nq * np);
        for (let s = 0, to = 0; s < spins; s++) for (let q = 0; q < nq; q++) {
            const at = 8 * (s * points + starts[b]) + q;
            for (let k = 0; k < np; k++, to++) out[to] = f[at + 8 * k];
        }
        return out;
    }

    // Half of the potential matrix for each spin, to add to its transpose
    matrices(f, spins, tau) {
        const { n, pairs, points, tasks, blocks, index } = this;
        return this.run(() => {
            const V = this.buffer(8 * spins * pairs, GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_SRC);
            const potential = this.filled(Float32Array.from(f));
            return {
                steps: this.eachBatch((batch, phi) => Array.from({ length: spins }, (_, s) => (
                    stepsFor('matrix', batch.matrix, [tau ? 3 : 1, points, s, pairs], [tasks.matrix, blocks, index, potential, phi, V]))).flat()),
                results: [V],
            };
        }, bytes => {
            const all = new Int32Array(bytes);
            return Array.from({ length: spins }, (_, s) => {
                const out = new Float64Array(n * n);
                for (let mu = 0, k = 2 * s * pairs; mu < n; mu++) for (let nu = 0; nu <= mu; nu++, k += 2) {
                    out[mu * n + nu] = (all[k] * 2 ** -HIGH + all[k + 1] * 2 ** -LOW) * (mu === nu ? 0.5 : 1);
                }
                return out;
            });
        });
    }
}
