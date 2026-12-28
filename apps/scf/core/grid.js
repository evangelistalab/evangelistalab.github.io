// Molecular integration grids: Becke's partition of space into atoms, with the
// radial grids of Treutler and Ahlrichs and Lebedev's angular ones.

import { BRAGG, GRID_SCALE } from './elements.js';
import { LEBEDEV } from './lebedev-data.js';
import { kernels, put64, put32, alloc64, read, scoped } from './native.js';
import { balance } from './share.js';
import { between, norm, position } from './vectors.js';

// [radial points, angular points near the nucleus, in between, in the valence]
const GRIDS = {
    small: [25, 50, 50, 50],                    // only for rough answers
    coarse: [35, 50, 50, 110],
    medium: [50, 50, 110, 194],
    fine: [75, 50, 194, 302],
};
const LARGER = { 50: 50, 110: 194, 194: 302, 302: 434, 434: 434 };

// Points on a sphere of radius 1, as x, y, z, weight, ...
const spheres = new Map();
export function lebedev(n) {
    if (!spheres.has(n)) {
        const points = new Map();
        for (const [a, b, c, w] of LEBEDEV[n]) {
            for (const p of [[a, b, c], [a, c, b], [b, a, c], [b, c, a], [c, a, b], [c, b, a]]) {
                for (let s = 0; s < 8; s++) {
                    const q = p.map((x, k) => (x === 0 ? 0 : s >> k & 1 ? -x : x));
                    points.set(q.map(x => x.toFixed(8)).join(), [...q, w]);
                }
            }
        }
        spheres.set(n, Float64Array.from([...points.values()].flat()));
    }
    return spheres.get(n);
}

const BLOCK = 256;          // most points in a block
const TILE = 32;            // points that the kernels and the graphics processor like to have together

// The points on each sphere around an atom, from the outside in
function spheresOf(Z, level, { shells = 1, larger = false } = {}) {
    const heavy = Z > 18;
    let [nr, ...sizes] = GRIDS[level];
    nr = Math.round(shells * (nr + (Z > 54 ? 20 : Z > 36 ? 15 : heavy ? 10 : 0)));
    if (heavy) sizes = sizes.map(n => LARGER[n]);
    if (larger) sizes = sizes.map(n => LARGER[n]);
    return Array.from({ length: nr }, (_, i) => {
        const f = (i + 1) / nr;
        return sizes[f > 2 / 3 ? 0 : f > 1 / 2 ? 1 : 2];
    });
}

// The number of shells around an atom, the points on the largest of them, and those on all.
// accuracy: as for makeGrid
export function shapeOf(Z, level, accuracy) {
    const sizes = spheresOf(Z, level, accuracy);
    return { shells: sizes.length, largest: Math.max(...sizes), points: sizes.reduce((a, b) => a + b) };
}

// The points around an atom, as [x, y, z, weight]
function atomicPoints(atom, level, accuracy) {
    const sizes = spheresOf(atom.Z, level, accuracy);
    const nr = sizes.length;
    const scale0 = GRID_SCALE[atom.Z - 1] / Math.LN2;
    const points = [];
    for (let i = 1; i <= nr; i++) {
        const t = i * Math.PI / (nr + 1);
        const x = Math.cos(t);
        const scale = scale0 * (1 + x) ** 0.6;
        const lg = Math.log(2 / (1 - x));
        const r = scale * lg;
        const wr = Math.PI / (nr + 1) * Math.sin(t) * scale * (0.6 / (1 + x) * lg + 1 / (1 - x)) * r * r * 4 * Math.PI;
        const sphere = lebedev(sizes[i - 1]);
        for (let k = 0; k < sphere.length; k += 4) {
            points.push([atom.x + r * sphere[k], atom.y + r * sphere[k + 1], atom.z + r * sphere[k + 2], wr * sphere[k + 3]]);
        }
    }
    return points;
}

// What the Becke partition needs: for each pair of atoms, the inverse distance and
// the shift of the border, from radii adjusted to the square root of the
// Bragg–Slater ones
function partition(atoms) {
    const n = atoms.length;
    const inverse = new Float64Array(n * n);
    const adjust = new Float64Array(n * n);
    atoms.forEach((a, i) => atoms.forEach((b, j) => {
        if (i === j) return;
        inverse[i * n + j] = 1 / norm(between(a, b));
        const chi = Math.sqrt(BRAGG[a.Z - 1] / BRAGG[b.Z - 1]);
        const u = (chi - 1) / (chi + 1);
        adjust[i * n + j] = Math.max(-0.5, Math.min(0.5, u / (u * u - 1)));
    }));
    return { inverse, adjust };
}

// Put the elements of ids from first to last in order by value[id], as far as the one at k:
// none before it is larger, and none after it is smaller
function select(ids, value, first, last, k) {
    let [lo, hi] = [first, last - 1];
    while (lo < hi) {
        const pivot = value[ids[(lo + hi) >> 1]];
        let [i, j] = [lo, hi];
        while (i <= j) {
            while (value[ids[i]] < pivot) i++;
            while (value[ids[j]] > pivot) j--;
            if (i <= j) {
                [ids[i], ids[j]] = [ids[j], ids[i]];
                i++;
                j--;
            }
        }
        if (k <= j) hi = j;
        else if (k >= i) lo = i;
        else return;
    }
}

// Lists of the numbers of at most BLOCK points that are close together: cut in half along the longest side
// until they are small enough. Boxes of the same size would have few points far from the atoms.
function gather(points) {
    const at = [0, 1, 2].map(q => new Float64Array(points.map(p => p[q])));
    const ids = new Uint32Array(points.length).map((_, k) => k);
    const found = [];
    const cut = (first, last) => {
        const some = ids.subarray(first, last);
        if (some.length <= BLOCK) {
            found.push(some);
            return;
        }
        const sides = at.map(value => {
            let [lo, hi] = [Infinity, -Infinity];
            for (let k = first; k < last; k++) {
                const x = value[ids[k]];
                if (x < lo) lo = x;
                if (x > hi) hi = x;
            }
            return hi - lo;
        });
        const middle = first + TILE * Math.round(some.length / (2 * TILE));
        select(ids, at[sides.indexOf(Math.max(...sides))], first, last, middle);
        cut(first, middle);
        cut(middle, last);
    };
    if (points.length) cut(0, points.length);
    return found;
}

// Grid points gathered into compact blocks in the memory of the kernels:
// [{ n, range, x, y, z, w }], with the range of each coordinate, and x, y, z, w
// addresses. accuracy: { shells, larger }, how many times as many radial points as usual, and
// true for more angular ones. With several parts, only the share of one of them. The molecule
// must be loaded.
export function makeGrid(atoms, level, { accuracy, part = 0, parts = 1 } = {}) {
    const everywhere = atoms.flatMap((atom, A) => {
        const its = atomicPoints(atom, level, accuracy);
        for (const point of its) point.push(A);
        return its;
    });
    const all = gather(everywhere);
    const owner = balance(all.map(b => b.length), parts);
    const mine = all.filter((_, b) => owner[b] === part).map(ids => Array.from(ids, id => everywhere[id]));

    const points = mine.flat();
    const { inverse, adjust } = partition(atoms);
    const column = (list, q) => put64(new Float64Array(list.map(p => p[q])));
    if (points.length) {
        const weights = scoped(() => {
            const w = column(points, 3);
            kernels.becke(points.length, column(points, 0), column(points, 1), column(points, 2), put32(points.map(p => p[4])), w, put64(adjust), put64(inverse));
            return read(w, points.length);
        });
        points.forEach((p, k) => { p[3] = weights[k]; });
    }

    const blocks = [];
    let total = 0;
    for (const box of mine) {
        const keep = box.filter(p => p[3] >= 1e-14);
        total += keep.length;
        if (!keep.length) continue;
        const range = [0, 1, 2].map(q => keep.reduce(([lo, hi], p) => [Math.min(lo, p[q]), Math.max(hi, p[q])], [Infinity, -Infinity]));
        const [x, y, z, w] = [0, 1, 2, 3].map(q => column(keep, q));
        blocks.push({ n: keep.length, range, x, y, z, w });
    }
    return { blocks, total };
}

// Distance beyond which all functions of a group are negligible
function extent(g) {
    const most = g.exps.map((_, i) => Math.max(...g.coefs.map(c => Math.abs(c[i]))));
    const value = r => g.exps.reduce((s, a, i) => s + most[i] * Math.exp(-a * r * r), 0) * r ** g.l;
    let r = 1;
    while (value(r) > 1e-7) r += 0.25;
    return r;
}

// The groups that reach a box [[x0, x1], [y0, y1], [z0, z1]]: their numbers, and
// the indices of their functions. only: the number of an atom, to leave out the others
export function reach(atoms, basis, range, only = null) {
    const list = [];
    const index = [];
    basis.groups.forEach((g, k) => {
        if (only !== null && g.atom !== only) return;
        g.extent ??= extent(g);
        const away = position(atoms[g.atom]).map((c, q) => Math.max(range[q][0] - c, 0, c - range[q][1]));
        if (norm(away) > g.extent) return;
        list.push(k);
        for (let i = 0; i < g.size; i++) index.push(g.start + i);
    });
    return { list: Int32Array.from(list), index: Int32Array.from(index) };
}

// Values of the functions of a block, and their derivatives up to an order (see
// native/grid.hpp), in the memory of the kernels
export function evaluateBlock(block, order) {
    const nf = block.index.length;
    const phi = alloc64([1, 4, 10, 20][order] * nf * block.n);
    scoped(() => kernels.evaluate(block.list.length, put32(block.list), block.n, block.x, block.y, block.z, order, phi, nf * block.n));
    return phi;
}
