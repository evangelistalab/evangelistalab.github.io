// Lines of the spectra of nuclear and electron spins, from shieldings and hyperfine
// couplings. atoms: { symbol, x, y, z } in Å; bonds from findBonds.

import { ISOTOPES } from './isotopes.js';
import { REFERENCES } from './references.js';
import { G_ELECTRON } from './units.js';

const FIELD = 28.0249514;               // MHz of a free electron in a field of 1 mT

// The compound that sets the zero of the chemical shifts of an element, or what is known
// relative to it, and the shift of a shielding (ppm); null if there is none.
// level: { method, basis }
export function chemicalShift(symbol, shielding, { method, basis }) {
    const reference = REFERENCES[symbol];
    const zero = reference?.shieldings[method]?.[basis];
    return zero === undefined ? null : (zero - shielding) / (1 - 1e-6 * zero) + reference.shift;
}

// Hydrogens of groups like CH₃ and NH₃⁺, which turn so quickly that a spectrum only shows
// their mean: lists of three atoms
export const rotors = (atoms, bonds) => atoms.flatMap((_, i) => {
    const ends = bonds.filter(b => b[0] === i || b[1] === i).map(b => (b[0] === i ? b[1] : b[0]));
    const hydrogens = ends.filter(j => atoms[j].symbol === 'H');
    return ends.length === 4 && hydrogens.length === 3 ? [hydrogens] : [];
});

// Values of the atoms, with those of rotors replaced by their mean
export function averaged(values, groups) {
    const out = [...values];
    for (const group of groups) {
        const mean = group.reduce((sum, i) => sum + values[i], 0) / group.length;
        for (const i of group) out[i] = mean;
    }
    return out;
}

// Signals { value, atoms } of some atoms, with those together that are closer than a
// tolerance; from the lowest value to the highest
export function signals(values, some, tolerance) {
    const groups = [];
    for (const i of [...some].sort((a, b) => values[a] - values[b])) {
        const last = groups.at(-1);
        if (last && values[i] - values[last.at(-1)] < tolerance) last.push(i);
        else groups.push([i]);
    }
    return groups.map(group => ({ value: group.reduce((sum, i) => sum + values[i], 0) / group.length, atoms: group }));
}

// Lines { at, weight } of the EPR spectrum of a radical that turns quickly in solution, by
// the field in mT from the center; couplings: isotropic ones in MHz of all atoms, null if
// not known. Only of isotopes that most molecules have.
export function hyperfineLines(atoms, couplings, g) {
    const STEP = 1e-3;                  // mT, to put lines together
    let lines = new Map([[0, 1]]);
    atoms.forEach(({ symbol }, i) => {
        const [, , spin, abundance] = ISOTOPES[symbol] ?? [];
        if (!(abundance > 50) || couplings[i] === null) return;
        const split = couplings[i] / (FIELD * g / G_ELECTRON) / STEP;
        const next = new Map();
        for (const [at, weight] of lines) for (let m = -spin; m <= spin; m++) {
            const to = Math.round(at + m * split);
            next.set(to, (next.get(to) ?? 0) + weight / (2 * spin + 1));
        }
        lines = next;
    });
    return [...lines].filter(([, weight]) => weight > 1e-6).map(([at, weight]) => ({ at: at * STEP, weight })).sort((a, b) => a.at - b.at);
}
