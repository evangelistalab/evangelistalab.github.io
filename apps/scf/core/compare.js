// The energies of some conformers with the method of the calculation, at the geometries that they have

import { calculate } from './calculate.js';
import { remember } from './journal.js';
import { runSCF } from './scf.js';

// input: as for calculate, with conformers, a list of { atoms }. Returns what calculate does, for the one of
// lowest energy, where the result also has conformers, the energies in Eh, or null if one did not converge
export async function compareConformers(input, report) {
    const energies = [];
    for (const [k, { atoms }] of input.conformers.entries()) {
        report('conformer', k);
        energies.push(await remember('conformer', async () => {
            const { converged, energy } = await runSCF({ ...input, atoms }, report);
            return converged ? energy.total : null;
        }));
        report('compared', [...energies]);
    }
    const lowest = Math.min(...energies.filter(e => e !== null));
    if (!Number.isFinite(lowest)) throw new Error('The SCF did not converge for any of these conformers.');
    report('conformer', null);
    const last = await calculate({ ...input, atoms: input.conformers[energies.indexOf(lowest)].atoms }, report);
    last.result.conformers = energies;
    return last;
}
