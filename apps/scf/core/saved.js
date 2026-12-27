// Results of runSCF for the journal, without calc, which has functions and belongs to what the engines
// hold. In its place, a result from there has a calc with only
//
//   atoms, orbitals and Os, as in calc, where the last two are null if they were too old; and
//   load(), which brings the molecule back to the engines and resolves to the full calc.
//
// That has the same orbitals as before, with the same signs, which other saved numbers depend on.

import { runSCF } from './scf.js';

const SAME = 1e-5;                      // Eh, change of the energy when it comes back

// Results do not fit any more: forget them, and begin again
export class Outdated extends Error {}

// Options for remember, for a result at some atoms (in Å). input and tolerance as for runSCF
export const asResult = (input, atoms, tolerance) => ({
    check: JSON.stringify(atoms),
    pack: ({ calc, ...value }) => ({ value: { ...value, nuclei: calc.atoms }, heavy: calc.orbitals && { orbitals: calc.orbitals, Os: calc.Os } }),
    unpack: ({ value: { nuclei, ...value }, heavy }) => {
        const { orbitals, Os } = heavy ?? { orbitals: null, Os: null };
        const load = async () => {
            const { converged, energy, calc } = await runSCF({ ...input, atoms: value.atoms ?? atoms }, () => {}, { tolerance, start: orbitals, same: true });
            if (!converged || Math.abs(energy.total - value.energy.total) > SAME) throw new Outdated('The saved results do not fit any more.');
            return orbitals ? { ...calc, orbitals, Os } : calc;
        };
        return { ...value, calc: { atoms: nuclei, orbitals, Os, load } };
    },
});

// Make sure that a result has its full calc, and return that
export async function loaded(result) {
    if (result.calc.load) result.calc = await result.calc.load();
    return result.calc;
}
