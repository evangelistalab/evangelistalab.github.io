// What the 3D view can show, and the names of orbitals, states and methods.

import { fixed, subscript } from './dom.js';
import { BASES } from '../core/elements.js';
import { METHODS } from '../core/functionals.js';
import { SOLVENTS } from '../core/solvents.js';
import { CM, EV } from '../core/units.js';

// Something to show is { orbital, spin }, { density: 'total', 'spin' or 'potential' },
// { mode }, { state, pair }, { state, change: true } or { point } of a reaction path. The key
// marks the buttons and lines that stand for it; all views of a state have the same.
export function keyOf(what) {
    if (what.orbital !== undefined) return `orbital-${what.spin}-${what.orbital}`;
    if (what.density) return `density-${what.density}`;
    if (what.point !== undefined) return `point-${what.point}`;
    return what.mode !== undefined ? `mode-${what.mode}` : `state-${what.state}`;
}

// Orbital k of a spin with no occupied ones, counted from the gap
export function orbitalName(k, no) {
    const [d, name, sign] = k < no ? [no - 1 - k, 'HOMO', '−'] : [k - no, 'LUMO', '+'];
    return d === 0 ? name : `${name}${sign}${d}`;
}

export const spinName = (spin, restricted) => (restricted ? '' : spin === 0 ? ' α' : ' β');

// S₁, T₁, ..., or just a number for open shells
export function stateName(states, k) {
    const { spin } = states[k];
    if (!spin) return String(k + 1);
    return (spin === 'singlet' ? 'S' : 'T') + subscript(states.slice(0, k + 1).filter(s => s.spin === spin).length);
}

// Such as B3LYP/def2-SVP, or B3LYP/def2-SVP in water
export const levelOf = ({ method, dispersion, basis, solvent }) => {
    const { name } = SOLVENTS[solvent] ?? {};
    const place = name ? ` in ${/[a-z]/.test(name) ? name.toLowerCase() : name}` : '';
    return `${METHODS[method].name}${dispersion ? '-D3(BJ)' : ''}/${BASES[basis].name}${place}`;
};

// Such as C₂H₆O: carbon, hydrogen, and the rest in alphabetical order
export function formulaOf(atoms) {
    const counts = new Map();
    for (const { symbol } of atoms) counts.set(symbol, (counts.get(symbol) ?? 0) + 1);
    const first = counts.has('C') ? ['C', 'H'].filter(s => counts.has(s)) : [];
    const rest = [...counts.keys()].filter(s => !first.includes(s)).sort();
    return [...first, ...rest].map(s => s + (counts.get(s) > 1 ? subscript(counts.get(s)) : '')).join('');
}

export const nanometers = energy => 1e7 / (energy * CM);
export const electronvolts = energy => fixed(energy * EV, 2);

// The main changes of orbitals in a state, such as HOMO → LUMO
export const transitionNames = ({ transitions }, { orbitals, restricted }) => transitions.map(({ spin, from, to, weight }) => {
    const [a, b] = [from, to].map(k => orbitalName(k, orbitals[spin].no) + spinName(spin, restricted));
    return { name: `${a} → ${b}`, weight };
});
