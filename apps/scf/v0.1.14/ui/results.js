// The results of the last calculation: this puts them on their panes, and tells the tiles about them.

import { $, all, wavenumber } from './dom.js';
import { drawConvergence } from './charts.js';
import { createExcited, describeStates } from './excited.js';
import { createInteraction } from './interaction.js';
import { createMagnetic } from './magnetic.js';
import { describePoint } from './point.js';
import { centerOrbitals, clearProperties, showProperties } from './properties.js';
import { createReaction, drawProfile } from './reaction.js';
import { describeGroups, showSummary } from './summary.js';
import { tableWriter } from './tables.js';
import { createTiles } from './tiles.js';
import { createVibrations } from './vibrations.js';
import { canCouple, findBonds } from '../engine/index.js';

// show(what) puts something in the 3D view, getPoint() tells which point of a path is there,
// highlight(atoms) marks some atoms, onOpen() is called when other results come up, and onParts as for createInteraction
export function createResults({ show, getPoint, highlight, onOpen, onParts }) {
    // What is on the page, for all parts: the result, the input of its calculation, its atoms, after any optimization, and
    // the bonds between these. Without a result, the numbers stay on the page, but there is nothing behind them to show
    const now = { result: null, input: null, atoms: null, bonds: null };
    const tools = { fillTable: tableWriter(highlight), show: what => now.result && show(what), getPoint, highlight };

    const tiles = createTiles(name => {
        if (name === 'levels') centerOrbitals();
        onOpen();
    });
    const magnetic = createMagnetic(now, tools);
    const showExcited = createExcited(now, tools);
    const interaction = createInteraction(now, { ...tools, onParts });
    const reaction = createReaction(now, { ...tools, onTurn });
    const vibrations = createVibrations(now, { ...tools, showBarriers: reaction.showBarriers });

    let values = {};            // what the tiles say: by group, [text, kind]
    // The conformers do not go with the other results: [text, kind] for their tile or null, and how many are
    // worth a calculation with the method of the input
    let shapes = { value: null, worth: 0 };

    let state = { current: false };             // the latest one, for setState

    // The path goes in the other direction, so its barrier is another one
    function onTurn() {
        vibrations.showThermochemistry();
        values = describeGroups(now);
        setState(state);
    }

    const kindOfPoint = () => describePoint(now.result, now.input).kind;

    // Are there shieldings, so that couplings are next, and at least two nuclei for them?
    function canSplit() {
        const { shieldings } = now.result.magnetic ?? {};
        return Boolean(shieldings) && now.atoms.filter((a, i) => shieldings[i] && canCouple(a)).length > 1;
    }

    // What those of excited and interaction are for that do not belong to the input, while the other results do: { name: text }
    function describeOld() {
        const { current, old = [] } = state;
        const describe = { excited: () => describeStates(now), interaction: interaction.describe };
        return Object.fromEntries(current ? old.map(name => [name, describe[name]()]) : []);
    }

    // current: do the results belong to the input? running: the task that runs now, or null; old: those of excited and
    // interaction that do not, while the others do
    function setState({ current, running = null, old = [] }) {
        state = { current, running, old };
        const { result } = now;
        if (!running && !result) values = {};
        const top = current && kindOfPoint() === 'transition';
        const done = current ? {
            ...Object.fromEntries(Object.keys(values).map(key => [key, true])),
            energy: Boolean(values.energy) && result.converged && !result.stability?.own.downhill,
            optimize: !['slope', 'unknown'].includes(kindOfPoint()),
            magnetic: Boolean(result.magnetic?.shieldings || result.magnetic?.g),       // more than what comes with the energy
            couplings: !canSplit() || Boolean(result.magnetic?.couplings?.list),
            transition: top, path: Boolean(result.path?.points), ...Object.fromEntries(old.map(key => [key, false])),
        } : { couplings: true };
        const before = describeOld();
        for (const [name, begin, them] of [['excited', 'These states are', 'them'], ['interaction', 'This interaction energy is', 'it']]) {
            $(`pane-${name}`).classList.toggle('qc-old', Boolean(before[name]));
            $(`${name}-old`).textContent = before[name] ? `${begin} from before, for ${before[name]}. Calculate again to update ${them}.` : '';
        }
        $('follow').classList.toggle('qc-second', !top);
        tiles.setState({ values, lasting: { conformers: shapes.value }, current, running, old, nothingLeft: { ...done, conformers: Boolean(shapes.value), compare: shapes.worth < 2 } });
    }

    // Parts of the page that need some results, or that offer to compute them
    function updateNeeds() {
        const { result } = now;
        for (const name of ['vibrations', 'excited', 'magnetic', 'interaction', 'path']) {
            const value = result?.[name];
            for (const node of all(`[data-with="${name}"]`)) node.hidden = !value || Boolean(value.error);
            for (const node of all(`[data-without="${name}"]`)) node.hidden = Boolean(value) && !value.error;
            for (const node of all(`[data-error="${name}"]`)) node.textContent = value?.error ?? '';
        }
        $('path-plot').hidden = !result?.path?.points;
        $('pane-path').classList.remove('qc-live');
        const [mode] = result && kindOfPoint() === 'transition' ? result.vibrations.modes : [];
        $('no-top').hidden = Boolean(mode);
        $('top').hidden = !mode;
        if (mode) {
            $('top').textContent = `This geometry is a transition state. The energy goes down on both sides along its vibration of ${wavenumber(mode.frequency)} cm⁻¹: `
                + 'the path from there leads to the two minima that the reaction connects.';
        }
    }

    updateNeeds();
    return {
        openTab: tiles.openTab,
        isOpen: names => names.some(name => !$(`pane-${name}`).hidden),
        offer: tiles.offer,
        nameMagnetic: tiles.nameMagnetic,
        focus: tiles.focus,
        getConditions: vibrations.getConditions,
        setConditions: vibrations.setConditions,
        drawProfile,
        setState, describeOld,
        setConformers(value) {
            shapes = value;
        },

        // input: that of the calculation; atoms: after any optimization; wanted: as for interaction.js; symmetry: as for vibrations.js
        setResult(result, input, atoms, { wanted, symmetry }) {
            Object.assign(now, { result, input, atoms, bonds: findBonds(atoms) });
            showProperties(now, tools);
            magnetic.show();
            if (result.excited?.states) showExcited();
            if (result.interaction?.parts) interaction.show(wanted);
            if (result.path?.points) reaction.show();
            if (result.vibrations?.modes) vibrations.show(symmetry);
            showSummary(now);
            updateNeeds();
            values = describeGroups(now);
        },

        clear() {
            now.result = null;
            $('solution').textContent = '';         // next to the iterations, which begin again
            magnetic.clear();
            clearProperties();
        },

        // Is the interaction energy for other charges and multiplicities of the molecules than these?
        isForOthers: wanted => interaction.isOther(wanted),

        // The mode in the 3D view, or undefined: offer to go uphill along it
        setMode(mode) {
            const { modes = [] } = now.result?.vibrations ?? {};
            $('climb').hidden = mode === undefined || modes.length < 3 || kindOfPoint() === 'transition';
            $('climb').textContent = `Find a transition state along mode ${mode + 1}`;
        },

        // SCF iterations, and steps of a geometry optimization
        drawProgress(history, steps) {
            drawConvergence($('convergence'), 'Iteration', history.map(h => [h.iteration, h.change, h.error]));
            drawConvergence($('steps'), 'Step', steps.map(s => [s.step, s.change, s.force]));
        },
    };
}
