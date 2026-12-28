// The interaction energy of molecules, with boxes for the charge and multiplicity of each.

import { $, el, fixed } from './dom.js';
import { formulaOf } from './names.js';
import { KJ } from '../engine/index.js';

const kj = x => fixed(x * KJ, 2);

// now: as in results.js
export function showInteraction({ result: { interaction: { parts, energy, uncorrected, dispersion } }, atoms }, { fillTable }) {
    fillTable('interactions', [
        ['Interaction energy', kj(energy), { strong: true }],
        ['Without the counterpoise correction', kj(uncorrected)],
        ['Basis set superposition error', kj(uncorrected - energy)],
        ...(dispersion === null ? [] : [['Part of the dispersion correction', kj(dispersion)]]),
    ]);
    const box = (value, k, label, more) => el('input', { type: 'number', step: 1, value, ariaLabel: `${label} of molecule ${k + 1}`, ...more });
    fillTable('parts', parts.map((p, k) => [`${k + 1}: ${formulaOf(p.atoms.map(i => atoms[i]))}`,
        [box(p.charge, k, 'Charge'), box(p.multiplicity, k, 'Multiplicity', { min: 1 }), kj(p.alone - p.inside)], { atoms: p.atoms }]));
    $('parts-error').textContent = '';
}

// The molecules, with what the user made of their charges and multiplicities
export const readParts = ({ result }) => result.interaction.parts.map(({ atoms }, k) => {
    const [charge, multiplicity] = [...$('parts').rows[k].querySelectorAll('input')].map(box => (box.value === '' ? NaN : Number(box.value)));
    return { atoms, charge, multiplicity };
});
