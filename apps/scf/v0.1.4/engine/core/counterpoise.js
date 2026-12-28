// How strongly molecules next to each other attract: the energy of all of them together, less
// that of each on its own at the same geometry. In a finite basis set, each molecule also uses
// the functions of the others to lower its energy, which makes the attraction look stronger. The
// counterpoise correction of Boys and Bernardi (Mol. Phys. 19, 553) gives every molecule the
// functions of all of them, those of the others without their nuclei and electrons:
//
//   ΔE = E(AB) − E(A in the basis of AB) − E(B in the basis of AB).
//
// That needs no new integrals over three functions.

import { Failure } from './errors.js';
import { remember } from './journal.js';
import { runSCF } from './scf.js';

const sum = values => values.reduce((a, b) => a + b, 0);

// input and result: of the calculation for all, which the engines have now; parts: as from
// findParts. Returns { parts, energy, uncorrected, dispersion } in Eh: the interaction energy with
// and without the counterpoise correction, and what the dispersion correction adds to both, or
// null; each part also has alone and inside, its energy with its own functions and with all.
// The engines have another molecule afterwards.
export async function interactionEnergy(input, { atoms, energy, calc }, parts, report = () => {}) {
    const found = parts.map(part => ({ ...part }));
    const dispersions = [];
    const begin = (text, k) => {
        report('stage', text);
        report('progress', k / (2 * parts.length));
    };
    for (const [k, part] of found.entries()) {
        begin(`Molecule ${k + 1} with the functions of all`, k);
        const { total, dispersion } = await remember('inside', () => calc.within(part));
        part.inside = total;
        dispersions.push(dispersion);
    }
    for (const [k, part] of found.entries()) {
        begin(`Molecule ${k + 1} on its own`, parts.length + k);
        const own = { ...input, atoms: part.atoms.map(i => atoms[i]), charge: part.charge, multiplicity: part.multiplicity };
        part.alone = await remember('alone', async () => {
            const { converged, energy: { total } } = await runSCF(own, () => {}, { check: true });
            if (!converged) throw new Failure('not-converged', `The calculation of molecule ${k + 1} on its own did not converge.`);
            return total;
        });
    }
    return {
        parts: found, energy: energy.total - sum(found.map(p => p.inside)), uncorrected: energy.total - sum(found.map(p => p.alone)),
        dispersion: energy.dispersion === undefined ? null : energy.dispersion - sum(dispersions),
    };
}
