// Core of the Hückel playground, with no page code: the honeycomb lattice,
// example molecules, and the Hückel solver.
//
// Lattice units: one C–C bond = 1. Hexagons are pointy-top, so acenes run
// left to right. The Hückel matrix is the adjacency matrix of the placed
// carbons (α = 0, β = 1); its eigenvalues are the x in E = α + xβ, and
// since β < 0, larger x means lower energy.

export const SQ3 = Math.sqrt(3);
export const HALF_W = 4.5 * SQ3;   // lattice half-width
export const HALF_H = 5.6;         // lattice half-height
const DEGENERATE = 1e-6;           // eigenvalues closer than this count as one level

const rad = deg => (deg * Math.PI) / 180;
export const unit = deg => [Math.cos(rad(deg)), Math.sin(rad(deg))];
export const key = (x, y) => `${Math.round(x * 1000)},${Math.round(y * 1000)}`;

// ---------------------------------------------------------------- lattice

const HEX_VERTICES = [90, 30, -30, -90, -150, 150];
const hexCenter = (q, r) => [q * SQ3 + (r * SQ3) / 2, 1.5 * r];

// Every honeycomb vertex inside the rectangle. Each vertex has three bond
// directions: 90/210/330° for the top/lower-right/lower-left hexagon corners,
// 270/30/150° for the others. Missing neighbors become hydrogens in 3D.
function buildLattice() {
    const sites = [];
    const index = new Map();
    for (let r = -6; r <= 6; r++) {
        for (let q = -10; q <= 10; q++) {
            const [cx, cy] = hexCenter(q, r);
            HEX_VERTICES.forEach((deg, k) => {
                const [ux, uy] = unit(deg);
                const x = cx + ux;
                const y = cy + uy;
                if (Math.abs(x) > HALF_W + 1e-6 || Math.abs(y) > HALF_H + 1e-6) return;
                const id = key(x, y);
                if (index.has(id)) return;
                index.set(id, sites.length);
                sites.push({ x, y, dirs: k % 2 === 0 ? [90, 210, 330] : [270, 30, 150] });
            });
        }
    }
    for (const site of sites) {
        site.nbs = site.dirs.map(deg => {
            const [ux, uy] = unit(deg);
            return index.get(key(site.x + ux, site.y + uy)) ?? -1;
        });
    }
    return { sites, index };
}

export const lattice = buildLattice();

// ---------------------------------------------------------------- examples

const ring = (q, r) => {
    const [cx, cy] = hexCenter(q, r);
    return HEX_VERTICES.map(deg => {
        const [ux, uy] = unit(deg);
        return [cx + ux, cy + uy];
    });
};
const rings = (...qr) => qr.flatMap(([q, r]) => ring(q, r));
// All-trans zigzag chain of n carbons
const chain = n => Array.from({ length: n }, (_, k) => [-SQ3 / 2 + (k * SQ3) / 2, k % 2 === 0 ? -0.5 : -1]);

export const EXAMPLES = [
    { name: 'Ethylene', points: chain(2) },
    { name: 'Allyl', points: chain(3) },
    { name: 'Butadiene', points: chain(4) },
    { name: 'Hexatriene', points: chain(6) },
    { name: 'Trimethylenemethane', points: [[0, 1], [0, 2], [-SQ3 / 2, 0.5], [SQ3 / 2, 0.5]] },
    { name: 'Benzene', points: rings([0, 0]) },
    { name: 'Benzyl', points: [...rings([0, 0]), [SQ3, 1]] },
    { name: 'Naphthalene', points: rings([0, 0], [1, 0]) },
    { name: 'Anthracene', points: rings([0, 0], [1, 0], [2, 0]) },
    { name: 'Phenanthrene', points: rings([0, 0], [1, 0], [1, 1]) },
    { name: 'Phenalenyl', points: rings([0, 0], [1, 0], [0, 1]) },
    { name: 'Pyrene', points: rings([0, 0], [1, 0], [0, 1], [1, -1]) },
    { name: 'Coronene', points: rings([0, 0], [1, 0], [-1, 0], [0, 1], [0, -1], [1, -1], [-1, 1]) },
];

// Shift a set of points by the lattice translation that best centers them
export function placeOnLattice(points) {
    const cx = points.reduce((s, p) => s + p[0], 0) / points.length;
    const cy = points.reduce((s, p) => s + p[1], 0) / points.length;
    const nShift = Math.round(-cy / 1.5);
    const mShift = Math.round((-cx - (nShift * SQ3) / 2) / SQ3);
    const [tx, ty] = [mShift * SQ3 + (nShift * SQ3) / 2, 1.5 * nShift];
    const ids = new Set();
    for (const [x, y] of points) {
        const id = lattice.index.get(key(x + tx, y + ty));
        if (id !== undefined) ids.add(id);
    }
    return ids;
}

// ---------------------------------------------------------------- Hückel

// Eigenvalues and eigenvectors (columns of `vectors`) of a symmetric matrix
// by cyclic Jacobi rotations
export function jacobi(matrix) {
    const n = matrix.length;
    const a = matrix.map(row => row.slice());
    const v = Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) => (i === j ? 1 : 0)));
    for (let sweep = 0; sweep < 100; sweep++) {
        let off = 0;
        for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) off += a[p][q] * a[p][q];
        if (off < 1e-22) break;
        for (let p = 0; p < n; p++) {
            for (let q = p + 1; q < n; q++) {
                if (Math.abs(a[p][q]) < 1e-15) continue;
                const theta = (a[q][q] - a[p][p]) / (2 * a[p][q]);
                const t = (theta >= 0 ? 1 : -1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
                const c = 1 / Math.sqrt(t * t + 1);
                const s = t * c;
                for (let k = 0; k < n; k++) {
                    const akp = a[k][p];
                    const akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for (let k = 0; k < n; k++) {
                    const apk = a[p][k];
                    const aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for (let k = 0; k < n; k++) {
                    const vkp = v[k][p];
                    const vkq = v[k][q];
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    return { values: a.map((row, i) => row[i]), vectors: v };
}

export function solve(atomSet, charge) {
    const ids = [...atomSet].sort((a, b) => a - b);
    const n = ids.length;
    const electrons = n - charge;
    const local = new Map(ids.map((s, i) => [s, i]));
    const A = Array.from({ length: n }, () => new Array(n).fill(0));
    const bonds = [];
    ids.forEach((s, i) => {
        for (const nb of lattice.sites[s].nbs) {
            const j = local.get(nb);
            if (j === undefined) continue;
            A[i][j] = 1;
            if (j > i) bonds.push([i, j]);
        }
    });

    const { values, vectors } = jacobi(A);
    const orbitals = values
        .map((x, k) => ({ x, c: vectors.map(row => row[k]) }))
        .sort((a, b) => b.x - a.x);
    // Fix each orbital's overall sign (largest coefficient positive) so colors
    // don't flip at random as the molecule is edited
    for (const o of orbitals) {
        let m = 0;
        o.c.forEach((v, i) => { if (Math.abs(v) > Math.abs(o.c[m]) + 1e-9) m = i; });
        if (o.c[m] < 0) o.c = o.c.map(v => -v);
    }

    // Degenerate levels, then aufbau filling with Hund's rule within each level
    const levels = [];
    orbitals.forEach((o, i) => {
        const last = levels.at(-1);
        if (last && Math.abs(orbitals[last[0]].x - o.x) < DEGENERATE) last.push(i);
        else levels.push([i]);
    });
    let left = electrons;
    for (const level of levels) {
        const d = level.length;
        const m = Math.min(left, 2 * d);
        level.forEach((i, k) => {
            orbitals[i].occ = m > d ? (k < m - d ? 2 : 1) : (k < m ? 1 : 0);
        });
        left -= m;
    }

    // HOMO/SOMO in the highest occupied level, LUMO in the next empty one
    let top = -1;
    levels.forEach((level, l) => { if (level.some(i => orbitals[i].occ > 0)) top = l; });
    if (top >= 0) {
        for (const i of levels[top]) {
            if (orbitals[i].occ === 2) orbitals[i].tag = 'HOMO';
            if (orbitals[i].occ === 1) orbitals[i].tag = 'SOMO';
        }
    }
    const lumoLevel = levels.findIndex((level, l) => l > top && level.every(i => orbitals[i].occ === 0));
    if (lumoLevel >= 0) for (const i of levels[lumoLevel]) orbitals[i].tag = 'LUMO';

    const homo = top >= 0 ? levels[top].find(i => orbitals[i].occ > 0) : 0;
    const lumo = lumoLevel >= 0 ? levels[lumoLevel][0] : -1;
    const sumX = orbitals.reduce((s, o) => s + o.occ * o.x, 0);
    return { ids, bonds, orbitals, levels, electrons, homo, lumo, sumX };
}

// ---------------------------------------------------------------- formatting

export const fmt = v => v.toFixed(3);

// "α", "α + β", "α − 2β", "α + 1.618β"
export function energyLabel(x) {
    if (Math.abs(x) < 5e-4) return 'α';
    const a = Math.abs(x);
    const whole = Math.round(a);
    const coef = Math.abs(a - whole) < 5e-4 ? (whole === 1 ? '' : String(whole)) : fmt(a);
    return `α ${x > 0 ? '+' : '−'} ${coef}β`;
}

// "α", "2α", "−α"... for the α part of the total energy
export function multipleOf(symbol, count) {
    if (count === 1) return symbol;
    if (count === -1) return `−${symbol}`;
    return `${count < 0 ? '−' : ''}${Math.abs(count)}${symbol}`;
}
