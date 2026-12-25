// The electrons of a molecule, and of the molecules that a geometry is made of. atoms: with a
// symbol, and x, y, z in Å.

import { ELEMENTS } from './elements.js';
import { findFragments } from './structure.js';

const sum = values => values.reduce((a, b) => a + b, 0);

export const electronsOf = (atoms, charge) => atoms.reduce((s, a) => s + ELEMENTS.indexOf(a.symbol) + 1, 0) - charge;

// Number of α and β electrons, or an error in words
export function countElectrons(atoms, charge, multiplicity) {
    const electrons = electronsOf(atoms, charge);
    const unpaired = multiplicity - 1;
    if (electrons < 1) throw new Error('There are no electrons left: lower the charge.');
    if (unpaired > electrons || (electrons - unpaired) % 2) {
        throw new Error(`${electrons} electron${electrons === 1 ? '' : 's'} cannot have multiplicity ${multiplicity}.`);
    }
    return { electrons, nAlpha: (electrons + unpaired) / 2, nBeta: (electrons - unpaired) / 2 };
}

// The charge and multiplicity of each molecule in the result of a calculation, from the
// Hirshfeld charges and spins: [{ atoms, charge, multiplicity }], with the numbers of the atoms.
// Or those chosen before, if they are for the same molecules
export function findParts({ atoms, properties: { charges, spin } }, charge, chosen = null) {
    const molecules = findFragments(atoms);
    if (chosen && JSON.stringify(chosen.map(p => p.atoms)) === JSON.stringify(molecules) && sum(chosen.map(p => p.charge)) === charge) return chosen;
    const parts = molecules.map(some => {
        const exact = sum(some.map(i => charges.hirshfeld[i]));
        return { atoms: some, exact, charge: Math.round(exact) || 0 };
    });
    // Together they must have the charge of all
    for (let left = charge - sum(parts.map(p => p.charge)); left; left -= Math.sign(left)) {
        const sign = Math.sign(left);
        const lacks = p => sign * (p.exact - p.charge);
        parts.reduce((a, b) => (lacks(b) > lacks(a) ? b : a)).charge += sign;
    }
    return parts.map(({ atoms: some, charge: own }) => {
        const odd = electronsOf(some.map(i => atoms[i]), own) % 2;
        const unpaired = spin ? Math.abs(sum(some.map(i => spin.hirshfeld[i]))) : 0;
        return { atoms: some, charge: own, multiplicity: 1 + odd + 2 * Math.max(0, Math.round((unpaired - odd) / 2)) };
    });
}

// Complain about parts that cannot be right for some atoms with a charge
export function checkParts(atoms, parts, charge) {
    if (parts.length < 2) throw new Error('This needs at least two molecules that are not bonded to each other.');
    if (parts.some(p => !Number.isInteger(p.charge) || !Number.isInteger(p.multiplicity) || p.multiplicity < 1)) {
        throw new Error('Charges must be whole numbers, and multiplicities 1 or more.');
    }
    const all = sum(parts.map(p => p.charge));
    if (all !== charge) throw new Error(`The charges of the molecules add up to ${all}, not to ${charge}.`);
    for (const p of parts) countElectrons(p.atoms.map(i => atoms[i]), p.charge, p.multiplicity);
}
