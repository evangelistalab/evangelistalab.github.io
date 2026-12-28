// Page code for the SCF app: what happens before, during and after a calculation.

import { $, all, fixed, plural, seconds } from './dom.js';
import { createAverages } from './averages.js';
import { createConformers } from './conformers.js';
import { createDownloads } from './download.js';
import { EXAMPLES, createExamples } from './examples.js';
import { formatGeometry, parseGeometry, sameGeometry } from './geometry.js';
import { dressMenu } from './menu.js';
import { showBuild, showMemory, showUsage } from './meters.js';
import { formulaOf, levelOf } from './names.js';
import { createPanel } from './panel.js';
import { describePoint, largestForce, showPoint } from './point.js';
import { createResults } from './results.js';
import { describeOutcome } from './summary.js';
import { createView } from './view.js';
import { BASES, Engine, KJ, Stopped, checkParts, configure, findFragments, forget, listSaved, savedId } from '../engine/index.js';

// What the buttons calculate, at the geometry in the box: the name of each task, the tab with its results, and what it asks
// the engine for. Those with a warning depend on the geometry being a stationary point.
const TASKS = {
    energy: { title: 'Energy' },
    restore: { asks: { restore: true } },
    optimize: { title: 'Optimization', tab: 'structure', asks: { optimize: true } },
    transition: { title: 'Search for the transition state', tab: 'path', asks: { transition: true, vibrations: true } },
    path: { title: 'Reaction path', tab: 'path', asks: { transition: true, vibrations: true, path: true } },
    compare: { title: 'Energies of the conformers', tab: 'conformers', asks: { compare: true } },
    average: { title: 'Average over the conformers', tab: 'averages' },        // and what the task of its spectrum asks for
    interaction: { title: 'Interaction energy', tab: 'interaction', asks: { interaction: true } },
    excited: {
        title: 'Excited states', tab: 'excited', asks: { excited: true },
        warning: 'Excitation energies change with the geometry, so these may not be the ones of the molecule at equilibrium.',
    },
    magnetic: {
        title: 'Magnetic properties', tab: 'magnetic', asks: { magnetic: true },
        warning: 'Magnetic fields at the nuclei are sensitive to bond lengths, so these may not be the values of the molecule at equilibrium.',
    },
    couplings: {
        title: 'Spin–spin couplings', tab: 'magnetic', asks: { magnetic: true, couplings: true },
        warning: 'Couplings change with bond lengths and angles, so these may not be the values of the molecule at equilibrium.',
    },
    raman: {
        title: 'Raman spectrum', tab: 'vibrations', asks: { vibrations: true, raman: true },
        warning: 'Frequencies and Raman intensities are only meaningful at a stationary point.',
    },
    vibrations: {
        title: 'Vibrations', tab: 'vibrations', asks: { vibrations: true },
        warning: 'Frequencies and thermochemistry are only meaningful at a stationary point.',
    },
};
const KEPT = ['charge', 'multiplicity', 'method', 'dispersion', 'solvent', 'basis', 'grid', 'guess'];      // results are for these, and the atoms

let run = 0;                    // id of the latest calculation
let task = null;                // that it does
let opens = null;               // tab to open at its end
let started = 0;                // when, in ms
let written = '';               // geometry text at its start
let input = null;               // of the latest calculation
let molecule = [];              // its atoms, now
let result = null;              // null while it runs
let history = [];               // SCF iterations at the latest geometry
let steps = [];                 // steps of the latest geometry optimization
let optimizing = false;         // is it taking steps?
let passed = [];                // points of the latest reaction path
let saved = null;               // record of a calculation to go on with, from listSaved
let one = null;                 // { index, count } of the conformer that has its turn
let recovered = false;          // does this one go on with such a calculation?
let chosen = null;              // charge and multiplicity of each molecule, if not found by the program
let original = null;            // geometry text before the program changed it, to go back
let averaging = null;           // { what, optimize } of the latest average, as for averages.js
let compared = null;            // conformers with an energy from the latest calculation

// The database has had this name from the start: with another one, visitors would lose their saved calculations
configure({ program: 'Evangelista Lab SCF app', database: 'scf-app' });
const panel = createPanel();
const engine = new Engine({ onMemory: showMemory, onUsage: showUsage });
const view = createView(evaluate, what => results.setMode(what?.mode));
const results = createResults({ show: what => view.pick(what), getPoint: () => view.getPoint(), highlight: atoms => view.highlight(atoms) });
const getTemperature = () => Number($('shares-temperature').value);
const conformers = createConformers({ pick: takeConformer, getTemperature });
const averages = createAverages({
    calculate: (what, optimize) => start('average', { open: 'averages', average: { what, optimize } }),
    pick: k => takeConformer(conformers.get().list.findIndex(c => c.k === k)), getTemperature, highlight: atoms => view.highlight(atoms),
});

// Files for other programs, of the last result if it belongs to the input
createDownloads({
    getState() {
        const current = isCurrent();
        const now = readInput({ excited: true });
        return {
            input: { ...now, excited: null }, excited: now.excited, result: current ? result : null, formula: formulaOf(now.atoms),
            conformers: conformers.fits(now) ? conformers.get() : null, conditions: results.getConditions(), date: new Date(),
        };
    },
    // The input may have changed since then
    getOrigin(node) {
        const { atoms, level, temperature = null } = node.closest('#qc-pane-averages') ? averages.getOrigin() : { atoms: input.atoms, level: levelOf(input) };
        return { formula: formulaOf(atoms), level, temperature };
    },
    view,
    getMolden: bonds => engine.molden({ bonds }),
});

// ---------------------------------------------------------------- input

function readInput(options = {}) {
    const { excited, ...settings } = panel.read(options);
    const { atoms } = settings;
    return {
        // The box has rounded numbers: go on with those of the calculation
        ...settings, atoms: sameGeometry(atoms, molecule) ? molecule : atoms,
        optimize: Boolean(options.optimize), transition: Boolean(options.transition), along: options.along ?? null, path: Boolean(options.path),
        vibrations: Boolean(options.vibrations), raman: Boolean(options.raman), magnetic: Boolean(options.magnetic), couplings: Boolean(options.couplings),
        excited, interaction: options.interaction ? { chosen } : null, restore: Boolean(options.restore),
        conformers: options.compare ? conformers.worth(settings) : options.average ? conformers.chosen(settings).list : null,
        average: options.average ? { orders: conformers.orders(), optimize: options.average.optimize, optimized: conformers.chosen(settings).optimized } : null,
    };
}

// The same, or null if something is wrong: the next calculation tells what
function peekInput() {
    try {
        return readInput();
    } catch {
        return null;
    }
}

// Does the last result belong to what is in the input panel now?
function isCurrent() {
    const now = result && peekInput();
    return Boolean(now) && now.atoms === molecule && KEPT.every(key => now[key] === input[key]);
}

// Tell what is known about the geometry, and if the results are of something else
function compare() {
    offerInteraction();
    panel.showBrief();
    showConformers();
    if (isRunning()) return;
    const current = isCurrent();
    showPoint(describePoint(current ? result : null, input));
    $('results').classList.toggle('qc-stale', !current);
    results.setState({ current });
}

// ---------------------------------------------------------------- the calculation

function setStatus(text, isError = false) {
    $('status').textContent = text;
    $('status').classList.toggle('qc-error', isError);
}

const isRunning = () => $('tasks').classList.contains('qc-running');

function setRunning(running) {
    $('tasks').classList.toggle('qc-running', running);
    $('results').classList.toggle('qc-stale', running);
    $('progress').removeAttribute('value');
    showConformers();
    if (running) results.setState({ current: false, running: task });
}

// Forget the last result: its orbitals go with the next calculation
function clear() {
    result = null;
    results.clear();
    view.clear();
}

function stopEngine() {
    engine.stop();
    run++;
}

// Offer the latest calculation that did not end, or with results, else the latest that did, unless its
// results are the ones here
async function offerSaved({ results: ended = false } = {}) {
    // Not those with a basis set that is no longer here
    const all = (await listSaved()).filter(({ input: its }) => BASES[its.basis]);
    saved = all.find(({ kind, about }) => kind === 'run' && about) ?? (ended ? all.find(({ kind, about }) => kind === 'result' && about) : null) ?? null;
    $('saved').hidden = !saved;
    if (!saved) return;
    const { kind, about, input: its, when, spent } = saved;
    const what = `${TASKS[about.task]?.title ?? 'Calculation'} of ${formulaOf(its.atoms)}, ${levelOf(its)}`;
    const date = new Date(when);
    const time = date.toLocaleString([], { timeStyle: 'short', ...(date.toDateString() === new Date().toDateString() ? {} : { dateStyle: 'medium' }) });
    $('saved').querySelector('p').textContent = kind === 'run' ? `Not finished: ${what}. The first ${seconds(spent)} are saved (${time}).` : `Your last results are saved: ${what} (${time}).`;
    $('continue').textContent = kind === 'run' ? 'Continue' : 'Show';
}

// Go on with it, with its input in the panel
function goOn() {
    const { kind, input: its, about } = saved;
    markExample(null);
    molecule = its.atoms;
    panel.write(its);
    chosen = its.interaction?.chosen ?? null;
    compared = its.conformers ?? null;
    averaging = about.averaging ?? null;
    averages.clear();
    if (compared) conformers.set({ list: compared, motions: null, orders: ordersOf(its), complete: true, charge: its.charge, multiplicity: its.multiplicity, solvent: its.solvent, energies: null });
    updateControls();
    const open = about.opens ?? TASKS[about.task]?.tab ?? null;
    if (kind === 'run') start(about.task, { resetView: true, open, exactly: its });
    else start('restore', { resetView: true, open });
}

// The orders of the bonds in the input of an average, as a matrix, or null
function ordersOf({ atoms: { length: n }, average }) {
    if (!average) return null;
    const matrix = new Float64Array(n * n);
    for (const [i, j, order] of average.orders) matrix[i * n + j] = matrix[j * n + i] = order;
    return matrix;
}

function fail(message) {
    clear();
    setRunning(false);
    compare();
    setStatus(message, true);
}

// Is the geometry in the box known to be a stationary point?
const isStationary = () => isCurrent() && !['slope', 'unknown'].includes(describePoint(result, input).kind);

// Start what a button asks for, but first ask what to do about a geometry that may not
// be a stationary point
function press({ dataset: { task: name, open } }) {
    const { warning } = TASKS[name];
    const { atoms = [] } = peekInput() ?? {};
    if (!warning || atoms.length < 2 || isStationary()) {
        start(name, { open });
        return;
    }
    const forces = isCurrent() && result.force !== null ? `The forces do not vanish: the largest is ${largestForce(result.force)}.` : 'The forces at this geometry are not known yet.';
    $('ask-text').textContent = `${forces} ${warning}`;
    $('ask').returnValue = '';
    $('ask').onclose = () => {
        const answer = $('ask').returnValue;
        if (['ignore', 'optimize'].includes(answer)) start(name, { open, optimize: answer === 'optimize' });
    };
    $('ask').showModal();
}

// optimize: before the task, unless the forces vanish; along: the direction in which to look for
// a transition state, or null; exactly: the input, if it is that of a saved calculation; average: { what, optimize } for
// a spectrum of all conformers
function start(name, { resetView = false, open = null, optimize = false, along = null, exactly = null, average = null } = {}) {
    panel.tidyGeometry();
    if (name === 'optimize' && isStationary()) {
        setStatus('The forces already vanish at this geometry: there is nothing to optimize.');
        return;
    }
    if (name === 'transition' && isCurrent() && describePoint(result, input).kind === 'transition') {
        setStatus('This geometry is a transition state already.');
        if (open) results.openTab(open);
        return;
    }
    const left = isRunning() && !isSearching() ? input : null;
    if (isSearching()) stopSearch();
    if (left) stopEngine();
    run++;
    [task, opens] = [name, open];
    if (average) averaging = average;
    clear();
    try {
        input = exactly ? { ...exactly, gpu: readInput().gpu } : readInput({ optimize, along, ...TASKS[task].asks, ...(average && { ...TASKS[average.what].asks, average }) });
    } catch (err) {
        fail(err.message);
        return;
    }
    compared = input.conformers ?? (task === 'restore' ? compared : null);
    if (left && savedId(left) !== savedId(input)) forget(savedId(left));         // nobody wants to go on with that
    if (input.atoms !== molecule) setOriginal(null);
    molecule = input.atoms;
    view.setMolecule(molecule, { resetView });
    [history, steps, passed, optimizing] = [[], [], [], input.optimize || input.transition];
    [started, written] = [performance.now(), $('geometry').value];
    $('steps-panel').hidden = !optimizing;
    results.drawProgress(history, steps);
    setRunning(true);
    setStatus('Starting…');
    recovered = false;
    one = null;
    $('saved').hidden = true;
    showPoint({ kind: 'unknown', name: 'Calculating…', detail: '' });
    const about = { task, opens, averaging: task === 'average' ? averaging : null };
    follow(engine.calculate(input, { about, onProgress: follower() }), value => {
        result = value;
        setRunning(false);
        finish();
    }, message => {
        fail(message);
        offerSaved();
    });
}

// What to do with the progress of the calculation that starts now, and with its outcome, unless another one follows
function follower() {
    const id = run;
    return (kind, value) => id === run && receive(kind, value);
}

async function follow(promise, end, failed) {
    const id = run;
    let value;
    try {
        value = await promise;
    } catch (err) {
        if (id === run && !(err instanceof Stopped)) failed(err.message);
        return;
    }
    if (id === run) end(value);
}

// ---------------------------------------------------------------- conformers

const isSearching = () => isRunning() && task === 'conformers';

// Look for the conformers of the molecule in the box. The last result stays, if it belongs to that.
function search() {
    panel.tidyGeometry();
    let its;
    try {
        its = readInput();
    } catch (err) {
        setStatus(err.message, true);
        return;
    }
    if (isSearching()) stopSearch();
    else if (isRunning()) stopEngine();
    if (!isCurrent()) {
        clear();
        molecule = its.atoms;
        view.setMolecule(molecule);
    }
    run++;
    [task, started, steps] = ['conformers', performance.now(), []];
    $('saved').hidden = true;
    setRunning(true);
    setStatus('Starting…');
    results.openTab('conformers');
    const { atoms, charge, multiplicity, solvent } = its;
    follow(engine.findConformers({ atoms, charge, multiplicity, solvent }, { onProgress: follower() }), value => {
        averages.clear();
        conformers.set({ ...value, charge, multiplicity, solvent, energies: null });
        endSearch(`Found ${plural(value.list.length, 'conformer')} (${seconds(performance.now() - started)}).`);
    }, message => endSearch(message, true));
}

function stopSearch() {
    engine.stopSearch();
    run++;
    setRunning(false);
}

function endSearch(message, isError = false) {
    setRunning(false);
    compare();
    setStatus(message, isError);
}

// Put a conformer in the box
function takeConformer(k) {
    if (isRunning()) return;
    const { energy, k: number } = conformers.get().list[k];
    const atoms = conformers.shapeOf(k);
    const now = readInput().atoms;
    if (!sameGeometry(now, atoms)) {
        if (conformers.mark(now) === undefined) setOriginal($('geometry').value, 'Back to the geometry before');
        clear();
        markExample(null);
        molecule = atoms;
        view.setMolecule(molecule);
        panel.writeGeometry(molecule);
    }
    compare();
    const above = (energy - conformers.get().list[0].energy) * KJ;
    setStatus(`Conformer ${number + 1}${k ? `, ${fixed(above, 1)} kJ/mol above the first with GFN2-xTB` : ''}. Its geometry is in the box for other calculations.`);
}

// Tell results about them, if they belong to the molecule in the box
function showConformers() {
    const now = peekInput();
    const fits = Boolean(now) && conformers.fits(now);
    const found = conformers.get();
    $('pane-conformers').classList.toggle('qc-other', Boolean(found) && !fits);
    $('conformers-other').hidden = !found || fits;
    if (fits) conformers.mark(now.atoms);
    const worth = fits ? conformers.worth(now).length : 0;
    results.setConformers({ value: fits ? [found.list.length > 1 ? `${found.list.length} found` : 'Only one', found.complete ? 'done' : 'warning'] : null, worth });
    if (worth) $('compare').textContent = `Compare the lowest ${worth} with ${levelOf(now)}`;
    $('conformers-warning').textContent = worth ? conformers.warn(now) : '';
    const { list, optimized } = fits ? conformers.chosen(now) : { list: [], optimized: false };
    averages.show(fits ? { count: list.length, optimized, level: levelOf(now), closed: now.multiplicity === 1, running: isRunning() } : null);
}

// Values of an orbital or density for the 3D view, or none if that failed
async function evaluate(what, box) {
    try {
        return await engine.evaluate(what, box);
    } catch (err) {
        if (!(err instanceof Stopped)) setStatus(err.message, true);
        return { fields: [], potential: null };
    }
}

// Progress of a calculation or a search
function receive(kind, value) {
    const prefix = (one ? `Conformer ${one.index + 1} of ${one.count}. ` : '') + (optimizing && steps.length ? `Step ${steps.length + 1}. ` : '');
    const handlers = {
        recovered() {
            recovered = true;
            setStatus('Going on from where this stopped…');
        },
        step() {
            history = [];
            optimizing = value !== null;
        },
        geometry() {
            steps.push(value);
            molecule = value.atoms;
            view.setMolecule(molecule);
            results.drawProgress(history, steps);
            const name = input.transition ? 'Searching for a transition state…' : 'Optimizing…';
            showPoint({ kind: 'slope', name, detail: `Step ${value.step}: largest force ${largestForce(value.force)}.` });
        },
        point() {
            passed.push(value);
            optimizing = false;
            view.setMolecule(value.atoms);
            if (passed.length === 1) results.openTab('path');
            results.drawProfile(passed);
            const down = (value.energy - passed[0].energy) * KJ;
            if (down) setStatus(`Going down ${value.side ? 'the other side' : 'one side'}: ${fixed(down, 1)} kJ/mol`);
        },
        stage() {
            if (!passed.length) setStatus(`${prefix}${value}…`);
            $('progress').removeAttribute('value');
        },
        progress() {
            $('progress').value = value;
        },
        iteration() {
            history.push(value);
            setStatus(`${prefix}SCF iteration ${value.iteration}: ${fixed(value.energy, 6)} Eh`);
            results.drawProgress(history, steps);
        },
        conformer() {
            one = value;
            [history, steps, optimizing] = [[], [], false];
        },
        compared() {
            conformers.compare(compared, value, input);
        },
    };
    handlers[kind]();
}

function finish() {
    const { optimization, vibrations, excited } = result;
    molecule = result.atoms;
    // The steps can all be from before, if it went on after the last one
    if (!steps.length && optimization && !sameGeometry(result.atoms, input.atoms)) steps = optimization.steps;
    const moved = steps.length > 1 && !input.conformers;
    if (moved && $('geometry').value === written) {             // not edited in the meantime
        panel.writeGeometry(molecule);
        setOriginal(written, input.transition ? 'Undo search' : 'Undo optimization');
    }
    if (compared && result.conformers) {
        const { average } = result;
        panel.writeGeometry(molecule);
        view.setMolecule(molecule);
        conformers.compare(compared, result.conformers, input, average?.optimized ? Object.fromEntries(average.members.map(m => [m.k, m.atoms])) : null);
        if (average) averages.add(averaging.what, average, { input, level: levelOf(input), total: conformers.get().motions && conformers.get().list });
    }
    if (passed.length) view.setMolecule(molecule);
    setStatus(...describeOutcome(result, input, { moved, steps, spent: `${seconds(performance.now() - started)}${recovered ? ' since it went on' : ''}` }));
    results.setResult(result, input, molecule);
    results.drawProgress(result.history, optimization?.steps ?? []);
    $('steps-panel').hidden = !optimization;
    view.setResult(result);
    compare();

    const [vibrating, exciting] = [input.vibrations && vibrations.modes?.length, input.excited && excited.states?.length];
    if (input.path && result.path.points) view.show({ point: 0, playing: true });
    else if (vibrating) view.show({ mode: 0 });
    else if (exciting) view.show({ state: 0, pair: 0 });
    else if (!view.isPlain()) view.show({ orbital: Math.max(result.orbitals[0].no - 1, 0), spin: 0 });
    if (opens) results.openTab(opens);
}

function setOriginal(text, label = '') {
    original = text;
    $('restore').hidden = text === null;
    $('restore').textContent = label;
}

// ---------------------------------------------------------------- controls

function load(example) {
    markExample(example);
    panel.setOpen(false);
    $('geometry').value = example.xyz;
    $('charge').value = example.charge ?? 0;
    $('multiplicity').value = example.multiplicity ?? 1;
    chosen = null;
    updateControls();
    start('energy', { resetView: true });
}

$('shares-temperature').addEventListener('input', () => takeTemperature($('shares-temperature'), $('mean-temperature')));
$('mean-temperature').addEventListener('input', () => takeTemperature($('mean-temperature'), $('shares-temperature')));

// The temperature is in two places
function takeTemperature(from, to) {
    if (!(Number(from.value) > 0)) return;
    to.value = from.value;
    conformers.draw();
    compare();
}

// A new setting repeats what runs now, or else the energy and any excited states,
// magnetic properties or interaction energy of the last calculation. It never moves the atoms.
function restart({ target }) {
    updateControls();
    if (isSearching()) {
        if (target === $('solvent')) search();
        return;
    }
    if (isRunning()) start(task, { open: opens, optimize: input.optimize, average: task === 'average' ? averaging : null });
    else start(['excited', 'magnetic', 'couplings', 'interaction'].includes(task) ? task : 'energy');
}

// Show the controls that matter for the method and the molecule
function updateControls() {
    panel.update();
    offerInteraction();
    const closed = Number($('multiplicity').value) === 1;
    const [button] = all('.qc-task[data-task="magnetic"]');
    results.nameMagnetic(closed ? 'NMR' : 'EPR');
    button.textContent = closed ? 'Calculate NMR shifts' : 'Calculate g-tensor';
    button.title = closed ? 'Magnetic shielding of the nuclei and chemical shifts at this geometry' : 'Coupling of the unpaired electrons to magnetic fields and nuclei at this geometry';
}

// Offer the interaction energy if there is more than one molecule
function offerInteraction() {
    const several = findFragments(panel.getAtoms() ?? []).length > 1;
    results.offer('interaction', several);
    $('one-molecule').hidden = several;
}

const markExample = createExamples(load);
showBuild();
for (const select of all('select[hidden]:not(:has(+ button))')) dressMenu(select);
for (const id of ['method', 'dispersion', 'solvent', 'basis', 'guess', 'grid', 'gpu']) $(id).addEventListener('change', restart);
for (const id of ['edge', 'spins', 'theory', 'count']) {
    $(id).addEventListener('change', () => {
        if (result?.excited || (isRunning() && task === 'excited')) start('excited');
    });
}
for (const id of ['charge', 'multiplicity']) {
    $(id).addEventListener('input', () => {
        updateControls();
        compare();
    });
}
for (const button of all('[data-task]')) {
    button.addEventListener('click', () => (button.dataset.task === 'conformers' ? search() : press(button)));
}
$('again').addEventListener('click', () => {
    const parts = results.readParts();
    try {
        checkParts(molecule, parts, input.charge);
    } catch (err) {
        $('parts-error').textContent = err.message;
        return;
    }
    chosen = parts;
    start('interaction', { open: 'interaction' });
});
$('stop').addEventListener('click', () => {
    if (isSearching()) {
        stopSearch();
        endSearch('Stopped.');
        return;
    }
    stopEngine();
    fail('Stopped.');
    offerSaved();
});
$('geometry').addEventListener('keydown', e => {
    if (e.key === 'Enter' && (e.metaKey || e.ctrlKey)) start('energy');
});
$('geometry').addEventListener('input', () => {
    markExample(null);
    compare();
});
$('restore').addEventListener('click', () => {
    $('geometry').value = original;
    // After looking at a point of a path, the results are still those of the geometry before
    if (isCurrent()) {
        setOriginal(null);
        compare();
    } else {
        start('energy');
    }
});
$('climb').addEventListener('click', () => {
    const mode = view.getMode();
    if (!isCurrent()) setStatus('The geometry has changed since these vibrations: compute them again.', true);
    else if (mode !== undefined) start('transition', { open: 'path', along: result.vibrations.modes[mode].displacements });
});
$('use').addEventListener('click', () => {
    const { atoms } = result.path.points[view.getPoint()];
    if (isCurrent()) setOriginal($('geometry').value, 'Back to the transition state');
    panel.writeGeometry(atoms);
    compare();
});

// Copy the geometry in the text box as an xyz file
$('copy').addEventListener('click', async () => {
    let atoms;
    try {
        atoms = parseGeometry($('geometry').value);
    } catch (err) {
        setStatus(err.message, true);
        return;
    }
    const about = isCurrent() ? `${levelOf(input)} energy ${result.energy.total.toFixed(8)} Eh` : 'Evangelista Lab SCF app';
    try {
        await navigator.clipboard.writeText(`${atoms.length}\n${about}\n${formatGeometry(atoms)}\n`);
    } catch {
        $('geometry').select();
        setStatus('Press ⌘C or Ctrl+C to copy the geometry.');
        return;
    }
    $('copy').classList.add('qc-copied');
    $('copy').ariaLabel = 'Copied';
    setTimeout(() => {
        $('copy').classList.remove('qc-copied');
        $('copy').ariaLabel = $('copy').title;
    }, 1500);
});

$('continue').addEventListener('click', goOn);
$('forget').addEventListener('click', async () => {
    $('saved').hidden = true;
    await forget(saved.id);
});

load(EXAMPLES[0]);
// Again a bit later, as after a crash the browser may still think that a calculation runs
await offerSaved({ results: true });
setTimeout(() => {
    if (saved?.kind !== 'run' && !isRunning()) offerSaved({ results: !$('saved').hidden });
}, 1500);
