// The interaction energy of molecules, with boxes for the charge and multiplicity of each.

import { $, all, el, fixed } from './dom.js';
import { describeParts, formulaOf } from './names.js';
import { KJ } from '../engine/index.js';

const kj = x => fixed(x * KJ, 2);
const isSame = (some, others) => some.every((p, k) => p.charge === others[k].charge && p.multiplicity === others[k].multiplicity);

// now: as in results.js; onParts(parts) is called when the user edits the charges and multiplicities. What is in their boxes can be
// wrong, or other than for the numbers on the page
export function createInteraction(now, { fillTable, onParts }) {
    const readParts = () => now.result.interaction.parts.map(({ atoms }, k) => {
        const [charge, multiplicity] = [...$('parts').rows[k].querySelectorAll('input')].map(box => (box.value === '' ? NaN : Number(box.value)));
        return { atoms, charge, multiplicity };
    });

    // wanted: the charges and multiplicities that the user wants, as from readParts, or null for those that the program found
    function show(wanted) {
        const { result: { interaction: { parts, energy, uncorrected, dispersion } }, atoms } = now;
        fillTable('interactions', [
            ['Interaction energy', kj(energy), { strong: true }],
            ['Without the counterpoise correction', kj(uncorrected)],
            ['Basis set superposition error', kj(uncorrected - energy)],
            ...(dispersion === null ? [] : [['Part of the dispersion correction', kj(dispersion)]]),
        ]);
        const box = (value, k, label, more) => el('input', { type: 'number', step: 1, value, ariaLabel: `${label} of molecule ${k + 1}`, ...more });
        fillTable('parts', parts.map((p, k) => {
            const { charge, multiplicity } = wanted?.[k] ?? p;
            return [`${k + 1}: ${formulaOf(p.atoms.map(i => atoms[i]))}`,
                [box(charge, k, 'Charge'), box(multiplicity, k, 'Multiplicity', { min: 1 }), kj(p.alone - p.inside)], { atoms: p.atoms }];
        }));
        for (const input of all('#qc-parts input')) input.addEventListener('input', () => now.result && onParts(readParts()));
    }

    // Is this other than what the numbers are for?
    const isOther = wanted => Boolean(wanted) && !isSame(wanted, now.result.interaction.parts);

    return { show, isOther, describe: () => `This interaction energy is from before, for ${describeParts(now.result.interaction.parts)}. Calculate again to update it.` };
}
