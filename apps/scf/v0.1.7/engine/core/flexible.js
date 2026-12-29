// How a molecule can change its shape without breaking bonds: which parts turn around which bonds, and
// which rings can pucker. Positions x are x, y, z of all atoms in one list, in bohr.

import { bondLimit, findBonds } from './structure.js';
import { BOHR } from './units.js';
import { cross, inner, minus, norm, plus, times, unit } from './vectors.js';

const TURNS = 1.3;                      // bonds of a lower order turn easily
const DOUBLE = 1.5;                     // and higher ones hold what is next to them, as in an amide
const PUCKER = 1;                       // bohr, how far atoms of a ring go up and down
const NEAR = { H: 1.5, other: 2.2 };    // Å, atoms that are closer are on top of each other
const SAME = { energy: 1.6e-4, distance: 0.1 };         // Eh and bohr, differences between equal shapes
const PYRAMIDS = ['P', 'S', 'As', 'Se', 'Sb', 'Te'];    // three bonds that do not flip

const at = (x, i) => [x[3 * i], x[3 * i + 1], x[3 * i + 2]];
const put = (x, i, r) => r.forEach((v, q) => { x[3 * i + q] = v; });

export const flat = atoms => Float64Array.from(atoms.flatMap(a => [a.x / BOHR, a.y / BOHR, a.z / BOHR]));
export const withPositions = (atoms, x) => atoms.map(({ symbol }, i) => {
    const [a, b, c] = times(at(x, i), BOHR);
    return { symbol, x: a, y: b, z: c };
});
const bondsText = atoms => findBonds(atoms).map(([i, j]) => `${i} ${j}`).join();
export const sameBonds = (a, b) => bondsText(a) === bondsText(b);

// Numbers between 0 and 1 that are the same for the same seed
export function randomFrom(seed) {
    let state = seed;
    return () => {
        state = (state + 0x6D2B79F5) | 0;
        let t = Math.imul(state ^ (state >>> 15), 1 | state);
        t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
        return ((t ^ (t >>> 14)) >>> 0) / 2 ** 32;
    };
}

export class Flexible {
    // orders: bond orders at the geometry atoms, whose configuration it keeps
    constructor(atoms, orders) {
        const n = atoms.length;
        this.atoms = atoms;
        this.bonds = findBonds(atoms).map(([i, j]) => [i, j]);
        this.next = atoms.map((_, i) => this.bonds.filter(b => b.includes(i)).map(([a, b]) => (a === i ? b : a)));
        const { next } = this;
        const start = flat(atoms);
        const order = (i, j) => orders[i * n + j];
        const inRing = ([i, j]) => this.side(i, j).includes(i);
        const rings = this.bonds.filter(inRing);
        // C–N next to a double bond, as in an amide, stays as it is
        const amide = (i, j) => atoms[i].symbol === 'C' && atoms[j].symbol === 'N' && next[i].some(k => k !== j && atoms[k].symbol !== 'C' && order(i, k) > DOUBLE);
        const turns = ([i, j]) => order(i, j) < TURNS && !amide(i, j) && !amide(j, i);
        const inside = this.bonds.filter(b => b.every(i => next[i].length > 1));

        // Bonds [i, j] with the atoms that turn, on the side with fewer
        this.turning = inside.filter(b => !rings.includes(b) && turns(b) && !this.isTop(...b) && !this.isTop(b[1], b[0])).map(([i, j]) => {
            const sides = [{ from: i, to: j, atoms: this.side(i, j) }, { from: j, to: i, atoms: this.side(j, i) }];
            return sides[0].atoms.length <= sides[1].atoms.length ? sides[0] : sides[1];
        }).filter(({ from, to, atoms: some }) => [some, atoms.map((_, i) => i).filter(i => !some.includes(i))].every(part => !this.inLine(start, from, to, part)));

        // Rings that share atoms, with what hangs on each atom
        const systems = [];
        for (const bond of rings) {
            const touching = systems.filter(s => bond.some(i => s.has(i)));
            for (const s of touching) systems.splice(systems.indexOf(s), 1);
            systems.push(new Set([...bond, ...touching.flatMap(s => [...s])]));
        }
        this.puckering = systems.filter(s => s.size > 3 && [...s].some(i => next[i].length === 4)).map(s => [...s].map(i => ({
            atom: i, ring: next[i].filter(j => s.has(j)), hanging: next[i].filter(j => !s.has(j)).flatMap(j => this.side(i, j)),
        })));

        // What must stay: the sense of four neighbors of an atom, and the sides of a double bond
        this.centers = atoms.flatMap(({ symbol }, i) => {
            const some = next[i].length === 4 || (next[i].length === 3 && PYRAMIDS.includes(symbol)) ? next[i].slice(0, 3) : null;
            const sense = some && this.senseOf(start, i, some);
            return Math.abs(sense) > 0.2 ? [{ atom: i, some, sign: Math.sign(sense) }] : [];
        });
        this.planes = inside.filter(b => !turns(b)).flatMap(([i, j]) => {
            const ends = [next[i].find(k => k !== j), i, j, next[j].find(k => k !== i)];
            const cos = this.cosine(start, ends);
            return Math.abs(cos) > 0.5 ? [{ ends, sign: Math.sign(cos) }] : [];
        });
        // Two double bonds in a row, as in an allene, hold the ends at a right angle, which can be chiral
        this.axes = atoms.flatMap((_, i) => {
            if (next[i].length !== 2 || next[i].some(j => order(i, j) < DOUBLE)) return [];
            const ends = next[i].flatMap(j => next[j].filter(k => k !== i));
            const twist = ends.length === 4 && next[i].every(j => next[j].length === 3) ? this.twist(start, ends) : 0;
            return Math.abs(twist) > 0.2 ? [{ ends, sign: Math.sign(twist) }] : [];
        });
        this.close = new Set(next.flatMap((some, i) => some.flatMap(j => [j, ...next[j]].map(k => i * n + k))));
        this.kinds = [...new Set(atoms.map(a => a.symbol))].sort();
    }

    // How many different motions there are
    get freedom() {
        return this.turning.length + this.puckering.length;
    }

    // The atoms on the side of j of a bond i–j, with i if this is in a ring
    side(i, j) {
        const found = new Set([j]);
        for (const k of found) for (const l of this.next[k]) if (!(k === j && l === i)) found.add(l);
        return [...found];
    }

    // Is j, seen from i, a group with three equal atoms such as CH₃, which has one position?
    isTop(i, j) {
        const rest = this.next[j].filter(k => k !== i);
        return rest.length === 3 && rest.every(k => this.next[k].length === 1 && this.atoms[k].symbol === this.atoms[rest[0]].symbol);
    }

    // Are some atoms all on the line through i and j?
    inLine(x, i, j, some) {
        const axis = unit(minus(at(x, j), at(x, i)));
        return some.every(k => norm(cross(minus(at(x, k), at(x, i)), axis)) < 0.3);
    }

    senseOf(x, i, some) {
        const [a, b, c] = some.map(j => unit(minus(at(x, j), at(x, i))));
        return inner(a, cross(b, c));
    }

    cosine(x, ends) {
        const [a, b, c, d] = ends.map(i => at(x, i));
        const axis = minus(c, b);
        const [u, v] = [cross(minus(a, b), axis), cross(minus(d, c), axis)];
        return inner(u, v) / (norm(u) * norm(v) || Infinity);
    }

    // How two atoms at one end of a line are turned against two at the other
    twist(x, ends) {
        const [a, b, c, d] = ends.map(i => at(x, i));
        return inner(unit(cross(unit(minus(b, a)), unit(minus(d, c)))), unit(minus(plus(c, d), plus(a, b)))) || 0;
    }

    // Is this still the same molecule, and not another isomer?
    isSame(x) {
        const atoms = withPositions(this.atoms, x);
        return sameBonds(atoms, this.atoms)
            && this.centers.every(({ atom, some, sign }) => this.senseOf(x, atom, some) * sign > 0)
            && this.planes.every(({ ends, sign }) => this.cosine(x, ends) * sign > 0)
            && this.axes.every(({ ends, sign }) => this.twist(x, ends) * sign > 0);
    }

    // Do atoms that are not close along the bonds come too close?
    isCrowded(x) {
        const { atoms, close } = this;
        const n = atoms.length;
        return atoms.some((a, i) => {
            for (let j = 0; j < i; j++) {
                if (close.has(i * n + j)) continue;
                const near = Math.max(a.symbol === 'H' || atoms[j].symbol === 'H' ? NEAR.H : NEAR.other, bondLimit(a, atoms[j])) / BOHR;
                if (norm(minus(at(x, i), at(x, j))) < near) return true;
            }
            return false;
        });
    }

    turned(x, { from, to, atoms }, angle) {
        const [origin, end] = [at(x, from), at(x, to)];
        const axis = unit(minus(end, origin));
        const [cos, sin] = [Math.cos(angle), Math.sin(angle)];
        const y = x.slice();
        for (const i of atoms) {
            const r = minus(at(x, i), origin);
            put(y, i, plus(origin, times(r, cos), times(cross(axis, r), sin), times(axis, inner(axis, r) * (1 - cos))));
        }
        return y;
    }

    // Move the atoms of rings up and down, and what hangs on them along with the bonds of the ring there
    puckered(x, system, random) {
        const points = system.map(({ atom }) => at(x, atom));
        const middle = times(plus(...points), 1 / points.length);
        const normal = normalOf(points.map(p => minus(p, middle)));
        const y = x.slice();
        for (const { atom } of system) {
            const height = PUCKER * Math.sqrt(-2 * Math.log(1 - random())) * Math.cos(2 * Math.PI * random());
            const r = at(x, atom);
            put(y, atom, plus(r, times(normal, height - inner(minus(r, middle), normal))));
        }
        for (const { atom, ring, hanging } of system) {
            const [before, after] = [x, y].map(z => {
                const [u, v] = ring.slice(0, 2).map(j => unit(minus(at(z, j), at(z, atom))));
                const axis = unit(plus(u, v));
                const up = unit(cross(u, v));
                return [axis, up, cross(axis, up)];
            });
            for (const i of hanging) {
                const r = minus(at(x, i), at(x, atom));
                put(y, i, plus(at(y, atom), ...after.map((e, q) => times(e, inner(before[q], r)))));
            }
        }
        return y;
    }

    // Another shape: all bonds turned, or with few only one or two motions; null if atoms are too close
    changed(x, random, few) {
        const all = [...this.turning, ...this.puckering];
        const some = few ? Array.from({ length: random() < 0.5 ? 1 : 2 }, () => all[Math.floor(random() * all.length)]) : all;
        let y = x;
        for (const motion of new Set(some)) {
            if (motion.atoms) y = this.turned(y, motion, 2 * Math.PI * random());
            else if (few || random() < 0.5) y = this.puckered(y, motion, random);
        }
        return y.every(Number.isFinite) && !this.isCrowded(y) ? y : null;
    }

    // Distances between the atoms, sorted for each two elements: the same for mirror images and for equal
    // atoms that trade places
    distances(x) {
        const { atoms, kinds } = this;
        const lists = new Map();
        atoms.forEach((a, i) => {
            for (let j = 0; j < i; j++) {
                const key = [kinds.indexOf(a.symbol), kinds.indexOf(atoms[j].symbol)].sort((p, q) => p - q).join();
                if (!lists.has(key)) lists.set(key, []);
                lists.get(key).push(norm(minus(at(x, i), at(x, j))));
            }
        });
        return Float64Array.from([...lists.keys()].sort().flatMap(key => lists.get(key).sort((p, q) => p - q)));
    }

    // Are two shapes { x, energy } the same, but for the tolerance of the minimization?
    alike(a, b) {
        if (Math.abs(a.energy - b.energy) >= SAME.energy) return false;
        const [p, q] = [a, b].map(shape => (shape.distances ??= this.distances(shape.x)));
        return Math.sqrt(p.reduce((sum, d, i) => sum + (d - q[i]) ** 2, 0) / Math.max(1, p.length)) < SAME.distance;
    }

    // One of each shape in a list, from the lowest energy on
    distinct(list) {
        const kept = [];
        for (const shape of [...list].sort((a, b) => a.energy - b.energy)) {
            const from = kept.findLastIndex(k => shape.energy - k.energy >= SAME.energy) + 1;
            if (!kept.slice(from).some(k => this.alike(k, shape))) kept.push(shape);
        }
        return kept;
    }
}

// Direction in which some points around the origin extend least
function normalOf(points) {
    const size = points.reduce((sum, p) => sum + inner(p, p), 0);
    let v = unit([0.36, 0.48, 0.8]);
    for (let k = 0; k < 100; k++) v = unit(minus(times(v, size), plus(...points.map(p => times(p, inner(p, v))))));
    return v;
}

// Positions y, moved and turned as a whole to be as close as possible to x, for some atoms
export function laidOver(y, x, some) {
    const [from, to] = [y, x].map(z => times(plus(...some.map(i => at(z, i))), 1 / some.length));
    const S = [0, 1, 2].map(p => [0, 1, 2].map(q => some.reduce((sum, i) => sum + (y[3 * i + p] - from[p]) * (x[3 * i + q] - to[q]), 0)));
    // The best rotation is the quaternion for the largest eigenvalue of this matrix (Horn)
    const [[a, b, c], [d, e, f], [g, h, k]] = S;
    const N = [[a + e + k, f - h, g - c, b - d], [f - h, a - e - k, b + d, g + c], [g - c, b + d, e - a - k, f + h], [b - d, g + c, f + h, k - a - e]];
    const shift = 2 * Math.sqrt(S.flat().reduce((sum, v) => sum + v * v, 0)) + 1e-9;
    let q = [0.5, 0.5, 0.5, 0.5];
    for (let i = 0; i < 2000; i++) {
        const next = N.map((row, p) => row.reduce((sum, v, r) => sum + v * q[r], shift * q[p]));
        const length = Math.hypot(...next);
        q = next.map(v => v / length);
    }
    const [w, ...axis] = q;
    const z = y.slice();
    for (let i = 0; i < y.length / 3; i++) {
        const r = minus(at(y, i), from);
        const t = times(cross(axis, r), 2);
        put(z, i, plus(to, r, times(t, w), cross(axis, t)));
    }
    return z;
}

// A function that tells if other atoms, in the same order, are the same isomer as these: with the same bonds
// and configuration, in any conformation. orders: those of the bonds, as an n × n list, or null if not known
export function isomerOf(atoms, orders = null) {
    const isomer = new Flexible(atoms, orders ?? new Float64Array(atoms.length ** 2).fill(1));
    return others => isomer.isSame(flat(others));
}
