// The structure of a molecule: atoms { symbol, x, y, z } in Å.

import { COVALENT, ELEMENTS, MASSES } from './elements.js';
import { AXES, between, cross, inner, minus, norm, plus, position, times, unit } from './vectors.js';

export const massOf = symbol => MASSES[ELEMENTS.indexOf(symbol)];

// A molecule counts as linear if its atoms are closer to a line than this, as a
// fraction of its size. An optimization can end a little off the line, and all
// functions here must agree.
const LINEAR = 0.01;

const radius = symbol => COVALENT[ELEMENTS.indexOf(symbol)];

// Longest distance (Å) at which two atoms count as bonded
export const bondLimit = (a, b) => 1.25 * (radius(a.symbol) + radius(b.symbol));

// Pairs of bonded atoms [i, j, distance]
export function findBonds(atoms) {
    const bonds = [];
    atoms.forEach((a, i) => atoms.slice(i + 1).forEach((b, k) => {
        const d = norm(between(a, b));
        if (d > 0.01 && d < bondLimit(a, b)) bonds.push([i, i + 1 + k, d]);
    }));
    return bonds;
}

// The molecules among some atoms: lists of the numbers of those held together by bonds
export function findFragments(atoms) {
    const label = atoms.map((_, i) => i);
    for (const [i, j] of findBonds(atoms)) {
        const [from, to] = [label[j], label[i]];
        label.forEach((l, k) => { if (l === from) label[k] = to; });
    }
    return [...new Set(label)].map(l => label.flatMap((own, k) => (own === l ? [k] : [])));
}

// The same as lists of atoms
export const findMolecules = atoms => findFragments(atoms).map(some => some.map(i => atoms[i]));

// Angles between bonds [i, j, k, degrees] at the atom j
export function findAngles(atoms, bonds) {
    return atoms.flatMap((c, j) => {
        const ends = bonds.filter(b => b[0] === j || b[1] === j).map(b => (b[0] === j ? b[1] : b[0]));
        return ends.flatMap((i, p) => ends.slice(p + 1).map(k => {
            const cos = inner(unit(between(atoms[i], c)), unit(between(atoms[k], c)));
            return [i, j, k, Math.acos(Math.max(-1, Math.min(1, cos))) * 180 / Math.PI];
        }));
    });
}

// Dihedral angles [i, j, k, l, degrees] of three bonds in a row: how far the last is turned
// against the first, seen along the one in the middle
export function findDihedrals(atoms, bonds) {
    const next = atoms.map((_, i) => bonds.filter(b => b[0] === i || b[1] === i).map(b => (b[0] === i ? b[1] : b[0])));
    const at = atoms.map(position);
    return bonds.flatMap(([j, k]) => next[j].filter(i => i !== k).flatMap(i => next[k].filter(l => l !== j && l !== i).flatMap(l => {
        const axis = minus(at[k], at[j]);
        const [u, v] = [cross(minus(at[i], at[j]), axis), cross(minus(at[l], at[k]), axis)];
        // Not defined if an angle is straight
        if (Math.min(norm(u), norm(v)) < 0.05 * norm(axis)) return [];
        const angle = Math.atan2(inner(cross(u, v), unit(axis)), inner(u, v)) * 180 / Math.PI;
        return [[i, j, k, l, angle <= -179.95 ? 180 : angle]];
    })));
}

// The same ring from its lowest atom on, towards the lower one of its neighbors
function fromLowest(ring) {
    const at = ring.indexOf(Math.min(...ring));
    const turned = [...ring.slice(at), ...ring.slice(0, at)];
    return turned[1] < turned.at(-1) ? turned : [turned[0], ...turned.slice(1).reverse()];
}

// Rings of up to 8 bonded atoms, as lists of these in order: the smallest through each bond
export function findRings(atoms, bonds) {
    const next = atoms.map((_, i) => bonds.filter(b => b[0] === i || b[1] === i).map(b => (b[0] === i ? b[1] : b[0])));
    const found = new Map();
    for (const [first, last] of bonds) {
        // Paths from one end of the bond to the other, not along it
        let paths = [[first]];
        const seen = new Set([first]);
        for (let size = 2; size <= 8 && paths.length; size++) {
            paths = paths.flatMap(path => next[path.at(-1)].filter(i => !seen.has(i) && !(size === 2 && i === last)).map(i => [...path, i]));
            const rings = paths.filter(path => path.at(-1) === last);
            for (const ring of rings) found.set([...ring].sort((a, b) => a - b).join(), fromLowest(ring));
            if (rings.length) break;
            for (const path of paths) seen.add(path.at(-1));
        }
    }
    return [...found.values()];
}

// Positions of points relative to their center of mass
function centered(points, masses) {
    const total = masses.reduce((a, b) => a + b);
    const center = times(plus(...points.map((p, i) => times(p, masses[i]))), 1 / total);
    return points.map(p => minus(p, center));
}

// Orthonormal translations and rotations of points as a whole, in coordinates times
// √mass: 6 vectors with 3 numbers per point, or 5 if linear, or 3 for a single point
export function rigidMotions(points, masses) {
    const at = centered(points, masses);
    const weighted = move => Float64Array.from(at.flatMap((r, i) => times(move(r), Math.sqrt(masses[i]))));
    const rotations = AXES.map(e => weighted(r => cross(e, r)));
    const size = Math.max(...rotations.map(v => Math.hypot(...v)));
    const kept = [];
    for (const v of [...AXES.map(e => weighted(() => e)), ...rotations]) {
        for (let pass = 0; pass < 2; pass++) {
            for (const u of kept) {
                const s = u.reduce((sum, x, i) => sum + x * v[i], 0);
                u.forEach((x, i) => { v[i] -= s * x; });
            }
        }
        const left = Math.hypot(...v);
        if (left > LINEAR * size && left > 1e-6) kept.push(v.map(x => x / left));
    }
    return kept;
}

// Matrix 1 − Σ u uᵀ that removes some orthonormal vectors of n numbers
export function without(vectors, n) {
    const P = new Float64Array(n * n);
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) P[i * n + j] = (i === j ? 1 : 0) - vectors.reduce((s, u) => s + u[i] * u[j], 0);
    return P;
}

const massesOf = atoms => atoms.map(a => massOf(a.symbol));

// Moments of inertia (u Å²), increasing; the first is 0 if linear
export function momentsOfInertia(atoms) {
    const masses = massesOf(atoms);
    const I = new Array(9).fill(0);
    centered(atoms.map(position), masses).forEach((r, i) => {
        for (let k = 0; k < 3; k++) for (let l = 0; l < 3; l++) I[3 * k + l] += masses[i] * ((k === l ? inner(r, r) : 0) - r[k] * r[l]);
    });
    // Closed form for the eigenvalues of a symmetric 3 × 3 matrix
    const q = (I[0] + I[4] + I[8]) / 3;
    const p = Math.sqrt(((I[0] - q) ** 2 + (I[4] - q) ** 2 + (I[8] - q) ** 2 + 2 * (I[1] ** 2 + I[2] ** 2 + I[5] ** 2)) / 6);
    if (p < 1e-12) return [q, q, q];
    const B = I.map((v, k) => (v - (k % 4 === 0 ? q : 0)) / p);
    const det = inner(B.slice(0, 3), cross(B.slice(3, 6), B.slice(6)));
    const angle = Math.acos(Math.max(-1, Math.min(1, det / 2))) / 3;
    const high = q + 2 * p * Math.cos(angle);
    const low = q + 2 * p * Math.cos(angle + 2 * Math.PI / 3);
    return [low, 3 * q - high - low, high].map(v => (v < LINEAR ** 2 * high ? 0 : v));
}

// Those that are not zero: three, two if linear, or none for an atom
export const rotorMoments = atoms => momentsOfInertia(atoms).filter(I => I > 0);

// Rotational constants in GHz: h / (8π² I)
export const rotationalConstants = atoms => rotorMoments(atoms).map(I => 505.379009 / I);

// Number of rotations that leave a molecule unchanged, within a tolerance (Å)
export const symmetryNumber = (atoms, tolerance) => Math.max(countSymmetries(atoms, 1, tolerance), 1);

// Does a molecule differ from its mirror image?
export const isChiral = (atoms, tolerance) => countSymmetries(atoms, -1, tolerance) === 0;

// How many rotations leave a molecule unchanged; or with sign −1, how many rotations
// followed by an inversion, which are all the ways to turn its mirror image into it. For a
// linear molecule, only those that matter for these questions.
function countSymmetries(atoms, sign, tolerance = 0.03) {
    if (atoms.length < 2) return 1;
    const at = centered(atoms.map(position), massesOf(atoms));
    const unchanged = move => atoms.every((a, i) => {
        const p = move(at[i]);
        return atoms.some((b, j) => b.symbol === a.symbol && norm(minus(p, at[j])) < tolerance);
    });
    if (rotorMoments(atoms).length < 3) return sign > 0 && unchanged(r => times(r, -1)) ? 2 : 1;
    // A rotation is known from where it takes two atoms not in line with the center
    const best = value => at.reduce((m, r, i) => (value(r) > value(at[m]) + 1e-9 ? i : m), 0);
    const first = best(norm);
    const second = best(r => norm(cross(r, at[first])));
    const frame = (u, v) => {
        const x = unit(u);
        const z = unit(cross(u, v));
        return [x, cross(z, x), z];
    };
    const from = frame(at[first], at[second]);
    const like = (i, j) => atoms[i].symbol === atoms[j].symbol && Math.abs(norm(at[i]) - norm(at[j])) < tolerance;
    let count = 0;
    at.forEach((u, i) => at.forEach((v, j) => {
        if (i === j || !like(i, first) || !like(j, second) || Math.abs(inner(u, v) - inner(at[first], at[second])) > 0.1) return;
        if (norm(cross(u, v)) < 1e-2) return;
        const to = frame(times(u, sign), times(v, sign));
        if (unchanged(r => times(plus(...to.map((e, k) => times(e, inner(from[k], r)))), sign))) count++;
    }));
    return count;
}
