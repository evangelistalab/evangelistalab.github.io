// The energies of some conformers with the method of the calculation, at the geometries that they have

import { calculate } from './calculate.js';
import { Failure } from './errors.js';
import { remember } from './journal.js';
import { runSCF } from './scf.js';

// The energies in Eh of input.conformers, a list of { atoms, known }, where known is the energy if it is known;
// null for those that did not converge
export async function energiesOf(input, report) {
    const { conformers } = input;
    const energies = [];
    for (const [index, { atoms, known = null }] of conformers.entries()) {
        if (known !== null) {
            energies.push(known);
            continue;
        }
        report('conformer', { index, count: conformers.length });
        energies.push(await remember('conformer', async () => {
            const { converged, energy } = await runSCF({ ...input, atoms }, report);
            return converged ? energy.total : null;
        }));
        report('compared', [...energies]);
    }
    if (energies.every(e => e === null)) throw new Failure('not-converged', 'The SCF did not converge for any of these conformers.');
    return energies;
}

// input: as for calculate, with conformers as above. Returns what calculate does, for the one of
// lowest energy, where the result also has conformers, their energies
export async function compareConformers(input, report) {
    const energies = await energiesOf(input, report);
    report('conformer', null);
    const lowest = Math.min(...energies.filter(e => e !== null));
    const last = await calculate({ ...input, conformers: null, atoms: input.conformers[energies.indexOf(lowest)].atoms }, report);
    last.result.conformers = energies;
    return last;
}
