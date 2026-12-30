// What the 3D view can show, and the names of orbitals, states and methods.

import { fixed, listOf, signed, subscript, superscript } from './dom.js';
import { BASES, CM, EV, METHODS, SOLVENTS } from '../engine/index.js';

// Something to show is { orbital, spin }, { local, spin } for a bond orbital, { density: 'total', 'spin' or 'potential' },
// { mode }, { state, pair }, { state, change: true } or { point } of a reaction path, with flow, the number of an orbital
// that moves along it, or null. The key
// marks the buttons and lines that stand for it; all views of a state have the same.
export function keyOf(what) {
    if (what.orbital !== undefined) return `orbital-${what.spin}-${what.orbital}`;
    if (what.local !== undefined) return `local-${what.spin}-${what.local}`;
    if (what.density) return `density-${what.density}`;
    if (what.point !== undefined) return `point-${what.point}`;
    return what.mode !== undefined ? `mode-${what.mode}` : `state-${what.state}`;
}

// Such as C1, and C1–O2 for several
export const atomName = (atoms, i) => `${atoms[i].symbol}${i + 1}`;
export const atomNames = (atoms, list) => list.map(i => atomName(atoms, i)).join('–');

// Orbital k of a spin with no occupied ones, counted from the gap
export function orbitalName(k, no) {
    const [d, name, sign] = k < no ? [no - 1 - k, 'HOMO', '−'] : [k - no, 'LUMO', '+'];
    return d === 0 ? name : `${name}${sign}${d}`;
}

// A bond orbital from bonding.js, such as 'σ bond C1–O2'
export function bondName({ kind, symmetry, atoms: on }, atoms) {
    const name = { core: 'Core', lone: 'Lone pair', bond: `${symmetry} bond` }[kind];
    return `${name} ${atomNames(atoms, on.map(({ atom }) => atom))}`;
}

// What becomes of an orbital from flow.js along a path, such as 'π bond C1–C2 → σ bond C1–C6'
export const flowName = ({ from, to }, atoms) => [...new Set([from, to].map(o => bondName({ ...o, atoms: [...o.atoms].sort((a, b) => a.atom - b.atom) }, atoms)))].join(' → ');

// Its mixture of s, p and d functions on an atom, such as sp²·⁸
export function hybridName({ s, p, d }) {
    const letters = [['s', s], ['p', p], ['d', d]].filter(([, x]) => x > 0.03);
    const [[, first], ...rest] = letters;
    return letters[0][0] + rest.map(([letter, x]) => {
        const ratio = fixed(x / first, 1);
        return letter + (ratio === '1.0' ? '' : superscript(ratio.replace('.0', '')).replace('.', '·'));
    }).join('');
}

export const spinName = (spin, restricted) => (restricted ? '' : spin === 0 ? ' α' : ' β');

// S₁, T₁, ... of the excited states, or just a number for open shells and an edge, where the
// first states are not the lowest ones of the molecule
export function stateName({ states, edge }, k) {
    const { spin } = states[k];
    if (edge) return `${k + 1}${spin === 'triplet' ? ' T' : ''}`;
    if (!spin) return String(k + 1);
    return (spin === 'singlet' ? 'S' : 'T') + subscript(states.slice(0, k + 1).filter(s => s.spin === spin).length);
}

// What a calculation of these excited states was asked for
export const optionsOf = ({ count, spins, tamm, edge }) => ({ count, spins, tamm, edge });

// Charges and multiplicities of the molecules in an interaction energy, such as 'charges 0 and 0, multiplicities 1 and 1'
export const describeParts = parts => ['charge', 'multiplicity'].map(key => `${{ charge: 'charges', multiplicity: 'multiplicities' }[key]} ${
    listOf(parts.map(p => (key === 'charge' ? signed(p[key], 0) : String(p[key]))))}`).join(', ');

// Such as B3LYP/def2-SVP, or B3LYP/def2-SVP in water
export const levelOf = ({ method, dispersion, basis, solvent }) => {
    const { name } = SOLVENTS[solvent] ?? {};
    const place = name ? ` in ${/[a-z]/.test(name) ? name.toLowerCase() : name}` : '';
    return `${METHODS[method].name}${dispersion ? '-D3(BJ)' : ''}/${BASES[basis].name}${place}`;
};

// Such as C₂H₆O: carbon, hydrogen, and the rest in alphabetical order
// Without carbon, elements are in the usual order, as in NH₃ and H₂O: metals first, and then these
const ORDER = ['B', 'Si', 'As', 'P', 'N', 'H', 'Te', 'Se', 'S', 'I', 'Br', 'Cl', 'O', 'F'];
export function formulaOf(atoms) {
    const counts = new Map();
    for (const { symbol } of atoms) counts.set(symbol, (counts.get(symbol) ?? 0) + 1);
    const first = counts.has('C') ? ['C', 'H'].filter(s => counts.has(s)) : [];
    const rest = [...counts.keys()].filter(s => !first.includes(s)).sort();
    if (!first.length) rest.sort((a, b) => ORDER.indexOf(a) - ORDER.indexOf(b));
    return [...first, ...rest].map(s => s + (counts.get(s) > 1 ? subscript(counts.get(s)) : '')).join('');
}

// Wavelength in nm of light, or of X-rays
export function nanometers(energy) {
    const nm = 1e7 / (energy * CM);
    return fixed(nm, nm < 10 ? 2 : 0);
}
export const electronvolts = energy => fixed(energy * EV, 2);

// The main changes of orbitals in a state, such as HOMO → LUMO, or C1 1s → LUMO at an edge. There,
// atoms that share their orbitals have the same name.
export function transitionNames({ transitions }, { atoms, excited: { edge }, orbitals, restricted }) {
    const weights = new Map();
    for (const { spin, from, to, weight, atoms: on } of transitions) {
        const [hole, electron] = [from, to].map(k => orbitalName(k, orbitals[spin].no) + spinName(spin, restricted));
        const start = !edge ? hole : `${on.length === 1 ? atomName(atoms, on[0]) : edge} 1s`;
        const name = `${start} → ${electron}`;
        weights.set(name, (weights.get(name) ?? 0) + weight);
    }
    return [...weights].map(([name, weight]) => ({ name, weight })).sort((a, b) => b.weight - a.weight);
}
