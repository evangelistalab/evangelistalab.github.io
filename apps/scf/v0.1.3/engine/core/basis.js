// Basis sets (basis/*.json, from the Basis Set Exchange) and their layout for
// the kernels. In a file, each element has its shells as [l, exponents,
// coefficients of normalized primitives] and, for the heavier elements of the
// def2 sets, an effective core potential.

import { Failure } from './errors.js';
import { kernels, put64, put32 } from './native.js';
import { openFile, remember } from './files.js';
import { BASES, ELEMENTS } from './elements.js';
import { BOHR } from './units.js';

export const FITTING = 'def2-universal-jkfit';

export const loadSet = remember(async name => (await openFile(`../basis/${name}.json`)).json());

export const basisName = key => BASES[key]?.name ?? key;

// The symbol of an element that a set lacks for some atoms, if any
export const missingFrom = (set, atoms) => atoms.find(a => !set[a.symbol])?.symbol;

export const countFunctions = (set, atoms) => atoms.flatMap(a => set[a.symbol].shells).reduce((n, [l]) => n + 2 * l + 1, 0);

// The entries of a set for the elements of a molecule
export async function loadElements(name, atoms) {
    const set = await loadSet(name);
    const missing = missingFrom(set, atoms);
    if (missing) throw new Failure('unsupported-element', `${basisName(name)} has no basis functions for ${missing}. def2-SVP, def2-TZVP and def2-TZVPP cover H to Rn.`);
    return Object.fromEntries(atoms.map(({ symbol }) => [symbol, set[symbol]]));
}

// Atoms with atomic number Z, and charge less the core electrons of a core potential;
// from coordinates in Å to bohr. One that is a ghost only has its functions and grid points.
export const makeAtoms = (atoms, set) => atoms.map(({ symbol, x, y, z }) => {
    const Z = ELEMENTS.indexOf(symbol) + 1;
    return { symbol, Z, charge: Z - (set[symbol].ecp?.core ?? 0), x: x / BOHR, y: y / BOHR, z: z / BOHR };
});

const gammaHalf = l => (l === 0 ? Math.sqrt(Math.PI) / 2 : (l + 0.5) * gammaHalf(l - 1));   // Γ(l + 3/2)
const radial = (l, p) => gammaHalf(l) / (2 * p ** (l + 1.5));

// Coefficients of a shell for a normalized function r^l Y_lm Σ c exp(−a r²)
function normalize([l, exps, coefs]) {
    const c = coefs.map((x, i) => x / Math.sqrt(radial(l, 2 * exps[i])));
    let s = 0;
    c.forEach((ci, i) => c.forEach((cj, j) => { s += ci * cj * radial(l, exps[i] + exps[j]); }));
    return c.map(x => x / Math.sqrt(s));
}

// The same for normalized primitives, as in most files
export const contractionOf = shell => normalize(shell).map((c, i) => c * Math.sqrt(radial(shell[0], 2 * shell[1][i])));

// Orbital basis. All shells with the same l on an atom form a group that shares
// its primitives: coefs is contraction × primitive. Functions are ordered by
// group, contraction, and m; atomOf has the atom of each.
export function makeBasis(atoms, set) {
    const groups = [];
    let n = 0;
    atoms.forEach((atom, A) => {
        const { shells } = set[atom.symbol];
        for (const l of new Set(shells.map(s => s[0]))) {
            const mine = shells.filter(s => s[0] === l);
            const exps = [...new Set(mine.flatMap(s => s[1]))].sort((a, b) => b - a);
            const coefs = mine.map(s => {
                const c = normalize(s);
                return exps.map(e => (s[1].includes(e) ? c[s[1].indexOf(e)] : 0));
            });
            const size = mine.length * (2 * l + 1);
            groups.push({ atom: A, l, exps, coefs, start: n, size });
            n += size;
        }
    });
    return { groups, n, atomOf: Int32Array.from(groups.flatMap(g => new Array(g.size).fill(g.atom))) };
}

// Fitting basis: primitives in pairs with the same l and atom, as the kernels
// evaluate two at a time. first has the first function of each atom, and the end.
export function makeFitting(atoms, set) {
    const fits = [];
    const values = [];
    const first = [];
    let n = 0;
    atoms.forEach((atom, A) => {
        first.push(n);
        const byL = new Map();
        for (const shell of set[atom.symbol].shells) {
            const l = shell[0];
            const c = normalize(shell);
            if (!byL.has(l)) byL.set(l, []);
            shell[1].forEach((q, i) => byL.get(l).push([q, c[i], n]));
            n += 2 * l + 1;
        }
        for (const [l, list] of byL) {
            for (let k = 0; k < list.length; k += 2) {
                const [q0, c0, s0] = list[k];
                const [q1, c1, s1] = list[k + 1] ?? [q0, 0, s0];
                fits.push(A, l, s0, s1);
                values.push(q0, q1, c0, c1);
            }
        }
    });
    first.push(n);
    return { n, fits, values, first };
}

export const makeGhost = atom => ({ ...atom, charge: 0, ghost: true });

// Copy a molecule to the kernels, which work on it from then on. Returns what to give to
// setMolecule to go back to it.
export function loadMolecule(atoms, basis, aux, set) {
    const ints = [];
    const data = [];
    for (const g of basis.groups) {
        ints.push(g.atom, g.l, g.exps.length, g.coefs.length, g.start, data.length, data.length + g.exps.length, 0);
        data.push(...g.exps, ...g.coefs.flat());
    }
    const local = atoms.flatMap((a, A) => ((!a.ghost && set[a.symbol].ecp?.local) || []).flatMap(([e, c]) => [A, e, c]));
    const molecule = [
        atoms.length, put64(atoms.flatMap(a => [a.x, a.y, a.z, a.charge])), put32(ints), put64(data),
        aux.n, aux.fits.length / 4, put32(aux.fits), put64(aux.values), put32(aux.first), local.length / 3, put64(local),
    ];
    kernels.setMolecule(...molecule);
    return molecule;
}
