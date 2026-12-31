// Vibrations: the list of normal modes, their spectra, and thermochemistry.

import { $, choose, fixed, isPressed, pickList, plural, signed, tellValue, wavenumber } from './dom.js';
import { drawVibrations } from './charts.js';
import { RULES, createFields } from './fields.js';
import { describePoint, imaginaryOf } from './point.js';
import { ATM, KJ, crossSection, symmetryNumber, thermochemistry } from '../engine/index.js';

const ROOM = 298.15;            // K
const FINGERPRINT = [600, 1800]; // cm⁻¹, where most vibrations are of many atoms

// The spectra, with what the list has next to each mode
const SPECTRA = {
    infrared: { button: 'infrared-ir', name: 'infrared', head: 'IR, km/mol', title: 'Intensity of the infrared absorption' },
    raman: { button: 'infrared-raman', name: 'Raman', head: 'Raman, Å⁴/u', title: 'Raman activity' },
    dichroism: { button: 'infrared-cd', name: 'vibrational circular dichroism', head: 'R', title: 'Rotatory strength (10⁻⁴⁴ esu² cm²)' },
};

// now: as in results.js; show(what) puts something in the 3D view; showBarriers as in reaction.js
export function createVibrations(now, { fillTable, show, showBarriers }) {
    const pick = key => show({ mode: Number(key.split('-')[1]) });
    const kindNow = () => Object.keys(SPECTRA).find(kind => isPressed(SPECTRA[kind].button));

    // What the list has for a mode
    const cellsOf = {
        infrared: m => [fixed(m.intensity, 1)],
        raman: ({ scattering: s }) => (s ? [fixed(s.activity, 1), s.activity > 0.05 ? fixed(s.depolarization, 2) : '–'] : ['–', '–']),
        dichroism: m => [signed(m.rotation ?? 0, 1)],
    };
    // The strength of its line, and what to say about it
    const lineOf = {
        infrared: m => [m.intensity, `${fixed(m.intensity, 1)} km/mol`],
        raman: ({ frequency, scattering: { activity } }) => [crossSection(frequency, activity, Number($('laser').value), ROOM), `${fixed(activity, 1)} Å⁴/u`],
        dichroism: m => [m.rotation, `R = ${signed(m.rotation ?? 0, 1)}`],
    };

    function showModes() {
        const { result, input } = now;
        const { modes } = result.vibrations;
        const kind = kindNow();
        const point = describePoint(result, input).kind;
        $('modes-warning').textContent = point === 'slope' ? 'The forces do not vanish at this geometry. Optimize it first for meaningful frequencies.'
            : point === 'saddle' ? `${plural(imaginaryOf(modes).length, 'imaginary frequency', 'imaginary frequencies')}: the energy can still go down along those modes.` : '';
        $('mode-strength').textContent = SPECTRA[kind].head;
        $('mode-strength').title = SPECTRA[kind].title;
        $('mode-ratio').hidden = kind !== 'raman';
        $('pane-vibrations').classList.toggle('qc-raman', kind === 'raman');
        $('modes').replaceChildren(...pickList(modes.map((mode, k) => (
            { key: `mode-${k}`, className: 'qc-row qc-mode', cells: [k + 1, wavenumber(mode.frequency), ...cellsOf[kind](mode)] })), pick));
        if (!modes.length) $('modes').textContent = 'An atom has no vibrations.';
        drawSpectrum();
    }

    function drawSpectrum() {
        const { modes, raman } = now.result?.vibrations ?? {};
        if (!modes) return;
        const kind = kindNow();
        const missing = kind === 'raman' && modes.length > 0 && !modes[0].scattering;
        // Rotatory strengths are only there if the molecule is chiral
        const nothing = kind === 'dichroism' && !modes.some(m => m.rotation !== null);
        $('no-raman').hidden = !missing;
        $('raman-error').textContent = raman?.error ?? '';
        $('modes-not-chiral').hidden = !nothing;
        $('infrared-plot').hidden = nothing || missing;
        $('about-vcd').hidden = kind !== 'dichroism';
        for (const id of ['about-raman', 'laser-label']) $(id).hidden = kind !== 'raman';
        if (nothing || missing) return;
        const lines = modes.map((m, k) => ({ m, k })).filter(({ m }) => m.frequency > 0).map(({ m, k }) => {
            const [strength, about] = lineOf[kind](m);
            return { at: m.frequency, strength, key: `mode-${k}`, title: `Mode ${k + 1}: ${fixed(m.frequency, 1)} cm⁻¹, ${about}` };
        });
        $('infrared').setAttribute('aria-label', `Calculated ${SPECTRA[kind].name} spectrum`);
        const width = Number($('infrared-width').value);
        tellValue('infrared-width', `${width} cm⁻¹`);
        drawVibrations($('infrared'), lines, { width, dichroism: kind === 'dichroism', raman: kind === 'raman', range: isPressed('fingerprint') ? FINGERPRINT : null }, pick);
    }
    for (const id of ['infrared-width', 'laser']) $(id).addEventListener('input', drawSpectrum);
    choose(['infrared-all', 'fingerprint'], drawSpectrum);
    choose(Object.values(SPECTRA).map(({ button }) => button), () => now.result?.vibrations?.modes && showModes());

    // In K and atm, with the number of rotations that leave the molecule unchanged
    const conditions = createFields(RULES, {
        error: 'thermo-error', describe: ({ temperature, pressure, symmetry }) => `${temperature} K, ${pressure} atm and symmetry number ${symmetry}`,
        act: showThermochemistry, onTell: offerSymmetry,
    });

    // Offer to go back to the symmetry number of the geometry
    function offerSymmetry() {
        const found = now.atoms ? symmetryNumber(now.atoms) : null;
        $('symmetry-found').hidden = !found || Number($('symmetry').value) === found;
        $('symmetry-found').textContent = `Use detected value (${found})`;
    }
    $('symmetry-found').addEventListener('click', () => {
        $('symmetry').value = symmetryNumber(now.atoms);
        for (const type of ['input', 'change']) $('symmetry').dispatchEvent(new Event(type));
        $('symmetry').focus();
    });

    function showThermochemistry() {
        const { result, atoms } = now;
        if (!result?.vibrations?.modes) return;
        const { temperature, pressure, symmetry } = conditions.get();
        const contributions = (molecule, modes, rotations) => thermochemistry(molecule, modes.map(m => m.frequency), Math.round(result.nAlpha - result.nBeta) + 1,
            { temperature, pressure: pressure * ATM, symmetry: rotations });
        const t = contributions(atoms, result.vibrations.modes, symmetry);
        const E = result.energy.total;
        if (result.path?.points) {
            // The modes at an end are not known if the search did not get there
            const [start, end] = result.path.ends.map(e => ({ energy: e.energy, ...(e.modes && contributions(e.atoms, e.modes, symmetryNumber(e.atoms))) }));
            showBarriers(temperature, pressure, [start, { energy: E, ...t }, end]);
        }
        fillTable('thermo', [
            ['Zero-point energy', `${fixed(t.zpe * KJ, 2)} kJ/mol`],
            ['Electronic + zero-point energy', `${fixed(E + t.zpe, 6)} Eh`],
            ['Internal energy U', `${fixed(E + t.thermal, 6)} Eh`],
            ['Enthalpy H', `${fixed(E + t.enthalpy, 6)} Eh`, { strong: true }],
            ['Gibbs energy G', `${fixed(E + t.gibbs, 6)} Eh`, { strong: true }],
            ['Entropy S', `${fixed(t.entropy, 2)} J/(mol K)`],
        ]);
    }

    return {
        // symmetry: the number that somebody has set for these results, or null for that of the geometry
        show(symmetry) {
            conditions.set({ symmetry: symmetryNumber(now.atoms) });
            if (symmetry) conditions.set({ symmetry });
            showModes();
            showThermochemistry();
        },
        showThermochemistry, getConditions: conditions.get, setConditions: conditions.set,
    };
}
