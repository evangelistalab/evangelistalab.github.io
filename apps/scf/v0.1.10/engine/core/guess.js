// Starting guesses. SAD is a superposition of the densities of spherically averaged
// Hartree–Fock atoms with fractional occupations. SAP is a superposition of the
// potentials of atoms: S. Lehtola, L. Visscher, E. Engel, J. Chem. Phys. 152,
// 144105 (2020). The nuclei are screened by Gaussian charges fitted to accurate
// potentials (sap_helfem_large in the Basis Set Exchange), so it needs no
// calculations on atoms and no Fock matrix.

import { loadSet } from './basis.js';
import { addProjectors } from './ecp.js';
import { CONFIGURATION } from './elements.js';
import { Engine } from './engine.js';
import { makeFit } from './fit.js';
import { METHODS } from './functionals.js';
import { axpy, density, fromTriangles, packDensity, unpack } from './linalg.js';
import { scoped } from './native.js';
import { diagonalize, inverseSqrt } from './orbitals.js';

// The charges that screen the nuclei for the SAP guess, as atom, exponent, charge;
// or null if there is a core potential, for which there are no fits. Ghosts have none.
export async function screeningCharges(atoms) {
    const real = atoms.filter(a => !a.ghost);
    if (real.some(a => a.charge !== a.Z)) return null;
    const fits = await loadSet('sap');
    if (real.some(a => !fits[a.symbol])) return null;
    return Float64Array.from(atoms.flatMap((a, i) => {
        const list = (a.ghost ? [] : fits[a.symbol]).map(([e, q]) => [i, e, q]);
        if (list.length % 2) list.push([i, 1, 0]);              // the kernel takes them in pairs
        return list.flat();
    }));
}

// Electrons in the s, p, d and f orbitals of a core of 28, 46 or 60 electrons
const CORES = { 0: [0, 0, 0, 0], 28: [6, 12, 10, 0], 46: [8, 18, 20, 0], 60: [8, 18, 20, 14] };

// Shells of each l below the valence: those of the noble gas before the element, and d and f shells
// that are full with p electrons above
function innerShells(Z) {
    const before = [2, 10, 18, 36, 54].findLast(noble => noble < Z);
    const shells = before ? CONFIGURATION[before - 1].map((count, l) => count / (4 * l + 2)) : [0, 0, 0, 0];
    const [, p, d, f] = CONFIGURATION[Z - 1];
    if (p % 6 || [36, 54, 86].includes(Z)) [shells[2], shells[3]] = [Math.floor(d / 10), Math.floor(f / 14)];
    return shells;
}

// Orbitals of one atom scaled by the square root of half their occupation (n × no), and kinds, for each { l, m,
// inner }, with the number m of the function and true if it is below the valence
function atomOrbitals({ symbol, Z, charge }, set, fitting) {
    const atoms = [{ symbol, Z, charge, x: 0, y: 0, z: 0 }];
    return scoped(() => {
        const engine = new Engine();
        const oneElectron = engine.setup({ atoms, set, fitting });
        const { groups, n } = engine.basis;
        const [S, H, V] = fromTriangles([oneElectron], n);
        addProjectors(atoms, engine.basis, set, V);
        axpy(1, V, H);
        engine.integrals();
        const { rows, pieces } = engine.fit({ fit: makeFit(engine.aux.n, METHODS.hf) });
        engine.collect([{ rows, piece: pieces[0] }]);

        // Half occupations of the shells of each l. All functions with the same l
        // have the same radial Fock matrix: use that of the first m.
        const shells = groups.map(({ l, coefs, start }) => {
            let left = (CONFIGURATION[Z - 1][l] ?? 0) - (CORES[Z - charge][l] ?? 0);
            const occupations = [];
            while (left > 0) {
                const e = Math.min(left, 4 * l + 2);
                occupations.push(e / (4 * l + 2));
                left -= e;
            }
            const first = coefs.map((_, c) => start + c * (2 * l + 1));
            const block = M => Float64Array.from(first.flatMap(i => first.map(j => M[i * n + j])));
            const inner = innerShells(Z)[l] - (CORES[Z - charge][l] ?? 0) / (4 * l + 2);
            return { l, inner, first, block, X: inverseSqrt(block(S), first.length), occupations: occupations.slice(0, first.length) };
        }).filter(s => s.occupations.length);
        const no = shells.reduce((sum, { l, occupations }) => sum + (2 * l + 1) * occupations.length, 0);

        const kinds = shells.flatMap(({ l, inner, occupations }) => occupations.flatMap((_, k) => Array.from({ length: 2 * l + 1 }, (__, m) => ({ l, m, inner: k < inner }))));

        let F = H;
        let old = null;
        for (let it = 0; ; it++) {
            const O = new Float64Array(n * no);
            let column = 0;
            for (const { l, first, block, X, occupations } of shells) {
                const { C, m } = diagonalize(block(F), X);
                occupations.forEach((occupation, k) => {
                    for (let q = 0; q < 2 * l + 1; q++, column++) {
                        first.forEach((i, a) => { O[(i + q) * no + column] = Math.sqrt(occupation) * C[a * m + k]; });
                    }
                });
            }
            const D = density(O, n, no);
            // One electron does not repel itself
            if (it === 60 || Z === 1 || (old && D.every((d, i) => Math.abs(d - old[i]) < 1e-4))) return { O, n, no, kinds };
            const { J, Ks } = engine.coulombExchange({ D: packDensity(D, n), Os: [{ O, no }] });
            const next = unpack(J, n).map((j, k) => H[k] + 2 * j - Ks[0][k]);
            F = old ? next.map((f, i) => 0.7 * f + 0.3 * F[i]) : next;
            old = D;
        }
    });
}

const cache = new Map();

// Orbitals { O, n, no, kinds } of the free atoms of a molecule, with O Oᵀ half the density of each.
// Uses the kernels for other molecules, so call it before loading the one of interest.
// name: that of set
export const freeAtoms = (atoms, set, fitting, name) => atoms.map(a => {
    const key = `${name} ${a.symbol}`;
    if (!cache.has(key)) cache.set(key, atomOrbitals(a, set, fitting));
    return cache.get(key);
});

// The same for all of them together, as { O, no }
export function atomsGuess(parts) {
    const no = parts.reduce((s, p) => s + p.no, 0);
    const O = new Float64Array(parts.reduce((s, p) => s + p.n, 0) * no);
    let [row, column] = [0, 0];
    for (const p of parts) {
        for (let i = 0; i < p.n; i++) O.set(p.O.subarray(i * p.no, (i + 1) * p.no), (row + i) * no + column);
        row += p.n;
        column += p.no;
    }
    return { O, no };
}
