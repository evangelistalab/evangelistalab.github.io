// Core of the Hückel playground, with no page code: atom types, the
// honeycomb lattice, example molecules, and the Hückel solver.
//
// Lattice units: one bond = 1. Hexagons are pointy-top, so acenes run left to
// right. The Hückel Hamiltonian is H = α·1 + β·M: the diagonal of M holds h
// (α_X = α + hβ) and the off-diagonal entries hold k for bonded atoms
// (β_XY = kβ). The eigenvalues x of M give the energies E = α + xβ; since
// β < 0, larger x means lower energy.

export const SQ3 = Math.sqrt(3);
export const HALF_W = 3.5 * SQ3;   // lattice half-width
export const HALF_H = 4.6;         // lattice half-height
const DEGENERATE = 1e-6;           // eigenvalues closer than this count as one level

// ---------------------------------------------------------------- atom types

// Each atom is sp² hybridized: its three in-plane directions hold σ bonds
// (to π neighbors or hydrogens) and in-plane lone pairs, so sigma + lonePairs
// = 3, and its p orbital holds `electrons` π electrons (2 = a π lone pair).
// The types differ only in this structure: an N with two σ bonds and an
// in-plane lone pair (as in pyridine) gives one π electron, an N with three σ
// bonds (as in pyrrole or aniline) gives its lone pair to the π system.
//
// h and k from A. Streitwieser, Molecular Orbital Theory for Organic Chemists
// (Wiley, 1961). A bond between two heteroatoms uses k = k_X·k_Y. zeta is the
// atom's 2p Slater exponent, for the 3D view.
export const ATOM_TYPES = {
    C: { symbol: 'C', sigma: 3, lonePairs: 0, electrons: 1, h: 0, k: 1, zeta: 1.625,
        structure: '3 σ bonds', example: 'hydrocarbons' },
    N1: { symbol: 'N', sigma: 2, lonePairs: 1, electrons: 1, h: 0.5, k: 1, zeta: 1.95,
        structure: '2 σ bonds and an in-plane lone pair', example: 'pyridine, imines' },
    N2: { symbol: 'N', sigma: 3, lonePairs: 0, electrons: 2, h: 1.5, k: 0.8, zeta: 1.95,
        structure: '3 σ bonds and a lone pair in the p orbital', example: 'pyrrole, aniline' },
    O1: { symbol: 'O', sigma: 1, lonePairs: 2, electrons: 1, h: 1, k: 1, zeta: 2.275,
        structure: '1 σ bond and two in-plane lone pairs', example: 'carbonyl groups' },
    O2: { symbol: 'O', sigma: 2, lonePairs: 1, electrons: 2, h: 2, k: 0.8, zeta: 2.275,
        structure: '2 σ bonds, an in-plane lone pair, and a lone pair in the p orbital', example: 'phenol, ethers' },
    B: { symbol: 'B', sigma: 3, lonePairs: 0, electrons: 0, h: -1, k: 0.7, zeta: 1.3,
        structure: '3 σ bonds and an empty p orbital', example: 'boranes, borazine' },
    F: { symbol: 'F', sigma: 1, lonePairs: 2, electrons: 2, h: 3, k: 0.7, zeta: 2.6,
        structure: '1 σ bond, two in-plane lone pairs, and a lone pair in the p orbital', example: 'fluoroarenes' },
};

// One-line description, e.g. for tooltips and exports
export function describeType(type) {
    const p = ATOM_TYPES[type];
    const pi = p.electrons === 1 ? '1 π electron' : `${p.electrons} π electrons`;
    const h = String(p.h).replace('-', '−');
    return `${p.symbol} with ${p.structure} (${pi}; h = ${h}, k = ${p.k})`;
}

// Atom names used in exports and the numbering view: C1, N2, ...
export const atomName = (type, i) => `${ATOM_TYPES[type].symbol}${i + 1}`;

// ---------------------------------------------------------------- lattice

const rad = deg => (deg * Math.PI) / 180;
export const unit = deg => [Math.cos(rad(deg)), Math.sin(rad(deg))];
export const key = (x, y) => `${Math.round(x * 1000)},${Math.round(y * 1000)}`;

const HEX_VERTICES = [90, 30, -30, -90, -150, 150];
const hexCenter = (q, r) => [q * SQ3 + (r * SQ3) / 2, 1.5 * r];

// Every honeycomb vertex inside the rectangle. Each vertex has three bond
// directions: 90/210/330° for the top/lower-right/lower-left hexagon corners,
// 270/30/150° for the others. Free directions get hydrogens in 3D.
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

// Points are [x, y] or [x, y, type]; the order sets the atom numbering
const ring = (q, r) => {
    const [cx, cy] = hexCenter(q, r);
    return HEX_VERTICES.map(deg => {
        const [ux, uy] = unit(deg);
        return [cx + ux, cy + uy];
    });
};
const rings = (...qr) => qr.flatMap(([q, r]) => ring(q, r));
// All-trans zigzag chain of n atoms
const chain = n => Array.from({ length: n }, (_, k) => [-SQ3 / 2 + (k * SQ3) / 2, k % 2 === 0 ? -0.5 : -1]);
// Give the atoms at the listed positions of a point list a type
const withTypes = (points, types) => points.map((p, i) => (types[i] ? [p[0], p[1], types[i]] : p));
// Benzene ring numbered from the top carbon, with a substituent chain above it
const benzeneWith = (...subst) => [...rings([0, 0]), ...subst];

export const EXAMPLES = [
    { group: 'Hydrocarbons', name: 'Ethylene', points: chain(2) },
    { group: 'Hydrocarbons', name: 'Allyl', points: chain(3) },
    { group: 'Hydrocarbons', name: 'Butadiene', points: chain(4) },
    { group: 'Hydrocarbons', name: 'Hexatriene', points: chain(6) },
    { group: 'Hydrocarbons', name: 'Trimethylenemethane', points: [[0, 1], [0, 2], [-SQ3 / 2, 0.5], [SQ3 / 2, 0.5]] },
    { group: 'Hydrocarbons', name: 'Benzene', points: rings([0, 0]) },
    { group: 'Hydrocarbons', name: 'Benzyl', points: [...rings([0, 0]), [SQ3, 1]] },
    { group: 'Hydrocarbons', name: 'Naphthalene', points: rings([0, 0], [1, 0]) },
    { group: 'Hydrocarbons', name: 'Anthracene', points: rings([0, 0], [1, 0], [2, 0]) },
    { group: 'Hydrocarbons', name: 'Phenanthrene', points: rings([0, 0], [1, 0], [1, 1]) },
    { group: 'Hydrocarbons', name: 'Phenalenyl', points: rings([0, 0], [1, 0], [0, 1]) },
    { group: 'Hydrocarbons', name: 'Pyrene', points: rings([0, 0], [1, 0], [0, 1], [1, -1]) },
    { group: 'Hydrocarbons', name: 'Coronene', points: rings([0, 0], [1, 0], [-1, 0], [0, 1], [0, -1], [1, -1], [-1, 1]) },
    { group: 'Heteroatoms', name: 'Formaldehyde', points: withTypes(chain(2), [, 'O1']) },
    { group: 'Heteroatoms', name: 'Acrolein', points: withTypes(chain(4), [, , , 'O1']) },
    { group: 'Heteroatoms', name: 'Pyridine', points: withTypes(rings([0, 0]), ['N1']) },
    { group: 'Heteroatoms', name: 'Pyrimidine', points: withTypes(rings([0, 0]), ['N1', , 'N1']) },
    { group: 'Heteroatoms', name: 'Pyrazine', points: withTypes(rings([0, 0]), ['N1', , , 'N1']) },
    { group: 'Heteroatoms', name: 'Aniline', points: benzeneWith([0, 2, 'N2']) },
    { group: 'Heteroatoms', name: 'Phenol', points: benzeneWith([0, 2, 'O2']) },
    { group: 'Heteroatoms', name: 'Fluorobenzene', points: benzeneWith([0, 2, 'F']) },
    { group: 'Heteroatoms', name: 'Benzaldehyde', points: benzeneWith([0, 2], [SQ3 / 2, 2.5, 'O1']) },
    { group: 'Heteroatoms', name: 'Borazine', points: withTypes(rings([0, 0]), ['B', 'N2', 'B', 'N2', 'B', 'N2']) },
];

// Place a list of points on the lattice, shifted by the lattice translation
// that best centers them. Returns a Map from site index to atom type, in the
// order of the points.
export function placeOnLattice(points) {
    const cx = points.reduce((s, p) => s + p[0], 0) / points.length;
    const cy = points.reduce((s, p) => s + p[1], 0) / points.length;
    const nShift = Math.round(-cy / 1.5);
    const mShift = Math.round((-cx - (nShift * SQ3) / 2) / SQ3);
    const [tx, ty] = [mShift * SQ3 + (nShift * SQ3) / 2, 1.5 * nShift];
    const atoms = new Map();
    for (const [x, y, type = 'C'] of points) {
        const id = lattice.index.get(key(x + tx, y + ty));
        if (id !== undefined && !atoms.has(id)) atoms.set(id, type);
    }
    return atoms;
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

// Allowed total charges: from every orbital full to every orbital empty
export function chargeRange(atoms) {
    const supplied = [...atoms.values()].reduce((s, t) => s + ATOM_TYPES[t].electrons, 0);
    return { min: supplied - 2 * atoms.size, max: supplied };
}

// atoms: Map from site index to atom type; its order numbers the atoms
export function solve(atoms, charge) {
    const ids = [...atoms.keys()];
    const types = ids.map(s => atoms.get(s));
    const params = types.map(t => ATOM_TYPES[t]);
    const n = ids.length;
    const Z = params.map(p => p.electrons);
    const electrons = Z.reduce((s, z) => s + z, 0) - charge;

    const local = new Map(ids.map((s, i) => [s, i]));
    const M = Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) => (i === j ? params[i].h : 0)));
    const bonds = [];
    ids.forEach((s, i) => {
        for (const nb of lattice.sites[s].nbs) {
            const j = local.get(nb);
            if (j === undefined) continue;
            M[i][j] = params[i].k * params[j].k;
            if (j > i) bonds.push([i, j]);
        }
    });

    const { values, vectors } = jacobi(M);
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

    // Degenerate levels, then aufbau filling. `occ` follows Hund's rule within
    // a level (for drawing electrons); `n` shares a partly filled level's
    // electrons evenly among its orbitals, so charges and bond orders don't
    // depend on the arbitrary choice of orbitals within a degenerate level.
    const levels = [];
    orbitals.forEach((o, i) => {
        const last = levels.at(-1);
        if (last && Math.abs(orbitals[last[0]].x - o.x) < DEGENERATE) last.push(i);
        else levels.push([i]);
    });
    let left = electrons;
    for (const level of levels) {
        const d = level.length;
        const m = Math.max(0, Math.min(left, 2 * d));
        level.forEach((i, k) => {
            orbitals[i].occ = m > d ? (k < m - d ? 2 : 1) : (k < m ? 1 : 0);
            orbitals[i].n = m / d;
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

    // Charge and bond-order matrix P_ij = Σ n_k c_ik c_jk
    const P = Array.from({ length: n }, () => new Array(n).fill(0));
    for (const o of orbitals) {
        if (!o.n) continue;
        for (let i = 0; i < n; i++) {
            for (let j = 0; j < n; j++) P[i][j] += o.n * o.c[i] * o.c[j];
        }
    }
    const populations = P.map((row, i) => row[i]);
    const charges = populations.map((q, i) => Z[i] - q);
    const bondOrders = bonds.map(([i, j]) => P[i][j]);

    const homo = top >= 0 ? levels[top].find(i => orbitals[i].occ > 0) : 0;
    const lumo = lumoLevel >= 0 ? levels[lumoLevel][0] : -1;
    const sumX = orbitals.reduce((s, o) => s + o.n * o.x, 0);
    return {
        ids, types, Z, M, bonds, orbitals, levels, electrons, charge, homo, lumo, sumX,
        populations, charges, bondOrders,
    };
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

// Signed number with a real minus sign: "+0.25", "−0.25", "0.00"
export function signed(v, digits = 2) {
    const s = Math.abs(v).toFixed(digits);
    if (Number(s) === 0) return (0).toFixed(digits);
    return `${v > 0 ? '+' : '−'}${s}`;
}
