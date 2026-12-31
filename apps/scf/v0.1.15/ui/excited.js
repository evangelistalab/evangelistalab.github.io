// Excited states: their list, and their spectrum.

import { $, choose, fixed, isPressed, listOf, percent, pickList, plural, signed, tellValue } from './dom.js';
import { drawElectronic } from './charts.js';
import { electronvolts, nanometers, stateName, transitionNames } from './names.js';
import { EV, ROTATORY, isChiral } from '../engine/index.js';

// What to be careful with in the excited states of a result, or ''
export function warnExcited({ restricted, excited: { states, unstable, tamm } }, { method }) {
    const other = tamm ? '' : ` Try ${method === 'hf' ? 'CIS' : 'the Tamm–Dancoff approximation'}.`;
    return [
        ...unstable.map(kind => `The ground state is not stable towards ${kind ? `${kind} ` : ''}excitations, so they have no meaningful energy.${other}`),
        ...(!restricted && states.some(s => s.energy * EV < 0.1) ? ['Another state has nearly the same energy as the ground state, so these energies are only a rough guide.'] : []),
    ].join(' ');
}

// Why there are more or fewer states than somebody asked for, or ''. The engine keeps all that have the same energy as the last one
export function explainCount(excited) {
    const { states, count } = excited;
    const nameOf = k => `${states[k].spin && !excited.edge ? '' : 'state '}${stateName(excited, k)}`;
    const why = [...new Set(states.map(s => s.spin))].flatMap(spin => {
        const mine = [...states.keys()].filter(k => states[k].spin === spin);
        if (mine.length < count) return [`There are no more than ${plural(mine.length, spin ?? 'state')} in this basis set.`];
        const more = mine.slice(count).map(nameOf);
        if (!more.length) return [];
        const text = `${listOf(more)} ${more.length > 1 ? 'have' : 'has'} the same energy as ${nameOf(mine[count - 1])}, so ${more.length > 1 ? 'they are' : 'it is'} included.`;
        return [text[0].toUpperCase() + text.slice(1)];
    });
    return why.length ? `Requested: ${plural(count, 'state')}${excited.spins === 'both' && states.some(s => s.spin) ? ' of each spin' : ''}. ${why.join(' ')}` : '';
}

// The equations that states come from, in full, given the method
export const theoryOf = (method, tamm) => (method === 'hf' ? ['full TDHF (linear response)', 'CIS (TDHF in the Tamm–Dancoff approximation)']
    : ['full TDDFT (linear response)', 'TDDFT in the Tamm–Dancoff approximation (TDA)'])[Number(tamm)];

// What the states on the page are, if there are other options now
export function describeStates({ result: { restricted, excited: { count, spins, tamm, edge } }, input: { method } }) {
    const theory = method === 'hf' ? ['full TDHF', 'CIS'] : ['full TDDFT', 'the Tamm–Dancoff approximation'];
    const what = !restricted ? plural(count, 'state') : spins === 'both' ? `${plural(count, 'singlet')} and ${plural(count, 'triplet')}` : plural(count, spins);
    return `${what}${edge ? ` from ${edge} 1s` : ''} with ${theory[Number(tamm)]}`;
}

// now: as in results.js; show(what) puts something in the 3D view. Returns what shows the states of a new result
export function createExcited(now, { show }) {
    const pick = key => show({ state: Number(key.split('-')[1]), pair: 0 });
    // The spectrum, and the strengths next to the states, can be those of circular dichroism
    const isDichroism = edge => !edge && isPressed('spectrum-cd');
    const strengthOf = ({ rotation, strength }, edge) => (isDichroism(edge) ? signed(rotation * ROTATORY, 1) : fixed(strength, edge ? 4 : 3));

    function showStates() {
        const { result } = now;
        const { states, unstable, edge } = result.excited;
        const dichroism = isDichroism(edge);
        $('excited-warning').textContent = warnExcited(result, now.input);
        $('excited-count').textContent = explainCount(result.excited);
        $('strength').textContent = dichroism ? 'R' : 'f';
        $('strength').title = dichroism ? 'Rotatory strength (10⁻⁴⁰ esu² cm²)' : 'Oscillator strength';
        $('pane-excited').classList.toggle('qc-edge', Boolean(edge));
        $('states').replaceChildren(...pickList(states.map((state, k) => {
            const transitions = transitionNames(state, result);
            return {
                key: `state-${k}`, className: 'qc-row qc-state', title: transitions.map(t => `${t.name}: ${percent(t.weight)}`).join('\n'),
                cells: [stateName(result.excited, k), electronvolts(state.energy), nanometers(state.energy),
                    state.spin === 'triplet' ? '–' : strengthOf(state, edge), transitions[0]?.name ?? 'many'],
            };
        }), pick));
        if (!states.length && !unstable.length) $('states').textContent = 'There are no empty orbitals to excite electrons to in this basis set.';
        $('triplets').hidden = !states.some(s => s.spin === 'triplet');
        drawSpectrum();
    }

    function drawSpectrum() {
        const { states, edge } = now.result?.excited ?? {};
        if (!states) return;
        const dichroism = isDichroism(edge);
        const lines = states.map((s, k) => ({
            energy: s.energy, strength: dichroism ? 8 / 3 * s.energy * s.rotation : s.strength, key: `state-${k}`, spin: s.spin,
            title: `${stateName(now.result.excited, k)}: ${electronvolts(s.energy)} eV, ${nanometers(s.energy)} nm, ${dichroism ? 'R' : 'f'} = ${strengthOf(s, edge)}`,
        })).filter(l => l.spin !== 'triplet');
        $('spectrum-panel').hidden = !lines.length;
        if (!lines.length) return;
        const nothing = dichroism && !isChiral(now.atoms);
        $('not-chiral').hidden = !nothing;
        $('spectrum-plot').hidden = nothing;
        $('about-cd').hidden = !dichroism;
        for (const id of ['spectrum-kinds', 'units']) $(id).hidden = Boolean(edge);
        for (const id of ['shift-label', 'about-edge']) $(id).hidden = !edge;
        if (edge) {
            $('about-edge').textContent = `X-ray absorption by the 1s electrons of ${edge} (K-edge). The energies are off by many eV, but by about the same for all peaks: `
                + 'enter a shift to compare them with a measured spectrum.';
        }
        if (nothing) return;
        $('spectrum').setAttribute('aria-label', `Calculated ${dichroism ? 'circular dichroism' : edge ? 'X-ray absorption' : 'absorption'} spectrum`);
        const width = Number($('width').value);
        tellValue('width', `${width.toFixed(2)} eV`);
        drawElectronic($('spectrum'), lines, {
            unit: !edge && isPressed('unit-nm') ? 'nm' : 'eV', width, dichroism, end: Math.max(...lines.map(l => l.energy)),
            edge: Boolean(edge), shift: edge ? Number($('shift').value) || 0 : 0,
        }, pick);
    }
    for (const id of ['width', 'shift']) $(id).addEventListener('input', drawSpectrum);
    choose(['unit-nm', 'unit-ev'], drawSpectrum);
    choose(['spectrum-uv', 'spectrum-cd'], () => now.result?.excited?.states && showStates());
    return showStates;
}
