// Page code for the SCF app: the input, and the worker that does the calculations.

import { $, all, el, fixed, plural, seconds } from './dom.js';
import { EXAMPLES, REACTIONS } from './examples.js';
import { formatGeometry, parseGeometry, sameGeometry } from './geometry.js';
import { createMenu, dressMenu } from './menu.js';
import { formulaOf, levelOf } from './names.js';
import { describePoint, largestForce, showPoint } from './point.js';
import { createAverages } from './averages.js';
import { createConformers } from './conformers.js';
import { createDownloads } from './download.js';
import { createGridMenu } from './grids.js';
import { createResults } from './results.js';
import { createView } from './view.js';
import { countFunctions, loadSet, missingFrom } from '../core/basis.js';
import { BASES, ELEMENTS } from '../core/elements.js';
import { METHODS } from '../core/functionals.js';
import { forget, idOf, listSaved } from '../core/journal.js';
import { buildOfKernels } from '../core/native.js';
import { checkParts } from '../core/parts.js';
import { SOLVENTS } from '../core/solvents.js';
import { findFragments } from '../core/structure.js';
import { KJ } from '../core/units.js';

const DECIMALS = 5;             // of optimized geometries
const FIRST = ['H₂O', 'NH₃', 'H₂CO', 'C₂H₄', 'C₄H₁₀', 'C₆H₆', '(H₂O)₂'];      // examples that are always there
const EDGES = [3, 36];          // atomic numbers with 1s electrons below the valence, and in all basis sets

// What the buttons calculate, at the geometry in the box. Those with a warning depend on
// it being a stationary point.
const TASKS = {
    energy: {},
    compare: { compare: true },
    average: {},                // what depends on the spectrum
    restore: { restore: true },
    optimize: { optimize: true },
    transition: { transition: true, vibrations: true },
    path: { transition: true, vibrations: true, path: true },
    excited: { excited: true, warning: 'Excitation energies change with the geometry, so these may not be the ones of the molecule at equilibrium.' },
    interaction: { interaction: true },
    magnetic: { magnetic: true, warning: 'Magnetic fields at the nuclei are sensitive to bond lengths, so these may not be the values of the molecule at equilibrium.' },
    couplings: { magnetic: true, couplings: true, warning: 'Couplings change with bond lengths and angles, so these may not be the values of the molecule at equilibrium.' },
    raman: { vibrations: true, raman: true, warning: 'Frequencies and Raman intensities are only meaningful at a stationary point.' },
    vibrations: { vibrations: true, warning: 'Frequencies and thermochemistry are only meaningful at a stationary point.' },
};

// The same for the spectra of all conformers
const SPECTRA = {
    magnetic: { magnetic: true }, couplings: { magnetic: true, couplings: true }, vibrations: { vibrations: true }, raman: { vibrations: true, raman: true },
    excited: { excited: true },
};

let worker = null;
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

const counts = { valence: 10, edge: 30 };       // of excited states: X-rays need more, with some for each atom
let correction = 'none';        // the dispersion correction, for methods without their own

// The methods are on the rungs of Jacob's ladder, with the simplest at the bottom
const methodMenu = createMenu($('method'), $('method-button'), $('methods'), METHODS, { groupOf: method => method.rung, initial: 'b3lyp', upward: true });
const basisMenu = createMenu($('basis'), $('basis-button'), $('bases'), BASES,
    { groupOf: basis => basis.zeta, initial: 'def2-svp', onOpen: () => loadSets(Object.keys(BASES)) });
const updateGrids = createGridMenu({ onOpen: () => showGrids(true) });
const sets = {};                // basis sets that the page knows
const view = createView(message => worker.postMessage({ type: 'field', ...message }), what => results.setMode(what?.mode));
const results = createResults({ show: what => view.show(what), getPoint: () => view.getPoint(), highlight: atoms => view.highlight(atoms) });
const getTemperature = () => Number($('shares-temperature').value);
const conformers = createConformers({ pick: takeConformer, getTemperature });
const averages = createAverages({
    calculate: (what, optimize) => start('average', { open: 'averages', average: { what, optimize } }),
    pick: k => takeConformer(conformers.get().list.findIndex(c => c.k === k)), getTemperature, highlight: atoms => view.highlight(atoms),
});

// Files for other programs, of the last result if it belongs to the input
let moldenReady = null;         // { resolve, reject } for the one that the worker makes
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
    ask: what => new Promise((resolve, reject) => {
        moldenReady = { resolve, reject };
        worker.postMessage({ type: 'molden', what });
    }),
});

// ---------------------------------------------------------------- input

// Line up the geometry, if it is valid, and leave the cursor on its line
function tidyGeometry() {
    const box = $('geometry');
    let text;
    try {
        text = formatGeometry(parseGeometry(box.value));
    } catch {
        return;         // the next calculation tells what is wrong
    }
    if (text === box.value) return;
    const below = box.value.slice(box.selectionEnd).trimEnd().split('\n').length - 1;
    box.value = text;
    if (document.activeElement !== box) return;
    const at = text.split('\n').slice(0, below ? -below : undefined).join('\n').length;
    box.setSelectionRange(at, at);
}

function readInput(options = {}) {
    const [charge, multiplicity, count] = ['charge', 'multiplicity', 'count'].map(id => Number($(id).value));
    if (!Number.isInteger(charge)) throw new Error('The charge must be a whole number.');
    if (!Number.isInteger(multiplicity) || multiplicity < 1) throw new Error('The multiplicity must be 1 or more.');
    if (options.excited && !(Number.isInteger(count) && count >= 1 && count <= 100)) throw new Error('Ask for 1 to 100 excited states.');
    const atoms = parseGeometry($('geometry').value);
    const method = $('method').value;
    const level = { method, dispersion: $('dispersion').value === 'd3', basis: $('basis').value, solvent: $('solvent').value || null };
    return {
        // The box has rounded numbers: go on with those of the calculation
        atoms: sameGeometry(atoms, molecule) ? molecule : atoms, charge, multiplicity,
        ...level, grid: $('grid').value, guess: $('guess').value,
        gpu: $('gpu').value === 'use',
        optimize: Boolean(options.optimize), transition: Boolean(options.transition), along: options.along ?? null, path: Boolean(options.path),
        vibrations: Boolean(options.vibrations), raman: Boolean(options.raman), magnetic: Boolean(options.magnetic), couplings: Boolean(options.couplings),
        excited: options.excited ? { count, spins: $('spins').value, tamm: $('theory').value === 'tamm', edge: $('edge').value || null } : null,
        interaction: options.interaction ? { chosen } : null, restore: Boolean(options.restore),
        conformers: options.compare ? conformers.worth(level) : options.average ? conformers.chosen(level).list : null,
        average: options.average ? { orders: conformers.orders(), optimize: options.average.optimize, optimized: conformers.chosen(level).optimized } : null,
    };
}

// Does the last result belong to what is in the input panel now?
function isCurrent() {
    if (!result) return false;
    try {
        const now = readInput();
        return now.atoms === molecule && ['charge', 'multiplicity', 'method', 'dispersion', 'solvent', 'basis', 'grid', 'guess'].every(key => now[key] === input[key]);
    } catch {
        return false;
    }
}

// Tell what is known about the geometry, and if the results are of something else
function compare() {
    offerInteraction();
    showBrief();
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
    view.clear({ stopped: !worker });
}

function stopWorker() {
    worker?.terminate();
    worker = null;
    showMemory();
    showUsage();
    run++;
}

// What a calculation is, in words, and the tab with its results
const TABS = {
    optimize: 'structure', compare: 'conformers', average: 'averages', transition: 'path', path: 'path', excited: 'excited', interaction: 'interaction', magnetic: 'magnetic', couplings: 'magnetic', raman: 'vibrations', vibrations: 'vibrations',
};
const TITLES = {
    energy: 'Energy', optimize: 'Optimization', compare: 'Energies of the conformers', average: 'Average over the conformers', transition: 'Search for the transition state', path: 'Reaction path', excited: 'Excited states', interaction: 'Interaction energy',
    magnetic: 'Magnetic properties', couplings: 'Spin–spin couplings', raman: 'Raman spectrum', vibrations: 'Vibrations',
};

// Offer the latest calculation that did not end, or with results, else the latest that did, unless its
// results are the ones here
async function offerSaved({ results: ended = false } = {}) {
    // Not those with a basis set that is no longer here
    const all = (await listSaved()).filter(({ input: its }) => BASES[its.basis]);
    saved = all.find(({ kind, about }) => kind === 'run' && about) ?? (ended ? all.find(({ kind, about }) => kind === 'result' && about) : null) ?? null;
    $('saved').hidden = !saved;
    if (!saved) return;
    const { kind, about, input: its, when, spent } = saved;
    const what = `${TITLES[about.task] ?? 'Calculation'} of ${formulaOf(its.atoms)}, ${levelOf(its)}`;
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
    $('geometry').value = formatGeometry(molecule, DECIMALS);
    for (const id of ['charge', 'multiplicity', 'method', 'basis', 'grid', 'guess']) $(id).value = its[id];
    $('solvent').value = its.solvent ?? '';
    if (METHODS[its.method].d3) {
        $('dispersion').disabled = false;
        $('dispersion').value = its.dispersion ? 'd3' : 'none';
    }
    if (its.excited) {
        updateEdges();
        [$('edge').value, $('count').value, $('spins').value, $('theory').value] = [its.excited.edge ?? '', its.excited.count, its.excited.spins, its.excited.tamm ? 'tamm' : 'full'];
    }
    chosen = its.interaction?.chosen ?? null;
    compared = its.conformers ?? null;
    averaging = about.averaging ?? null;
    averages.clear();
    if (compared) conformers.set({ list: compared, motions: null, orders: ordersOf(its), complete: true, charge: its.charge, multiplicity: its.multiplicity, solvent: its.solvent, energies: null });
    updateControls();
    const open = about.opens ?? TABS[about.task] ?? null;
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
    let atoms = [];
    try {
        ({ atoms } = readInput());
    } catch {
        // start tells what is wrong
    }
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
    tidyGeometry();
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
    if (left) stopWorker();             // an idle worker is kept, along with its helpers
    run++;
    [task, opens] = [name, open];
    if (average) averaging = average;
    clear();
    try {
        input = exactly ? { ...exactly, gpu: readInput().gpu } : readInput({ optimize, along, ...TASKS[task], ...(average && { ...SPECTRA[average.what], average }) });
    } catch (err) {
        fail(err.message);
        return;
    }
    compared = input.conformers ?? (task === 'restore' ? compared : null);
    if (left && idOf(left) !== idOf(input)) forget(idOf(left));         // nobody wants to go on with that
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
    startWorker();
    worker.postMessage({ type: 'run', id: run, input, about: { task, opens, averaging: task === 'average' ? averaging : null } });
}

function startWorker() {
    if (worker) return;
    worker = new Worker(new URL('../core/worker.js', import.meta.url), { type: 'module' });
    worker.onmessage = ({ data }) => receive(data);
    worker.onerror = e => {
        stopWorker();
        fail(e.message || 'The calculation could not start.');
        offerSaved();
    };
}

// ---------------------------------------------------------------- conformers

const isSearching = () => isRunning() && task === 'conformers';

// Look for the conformers of the molecule in the box. The last result stays, if it belongs to that.
function search() {
    tidyGeometry();
    let its;
    try {
        its = readInput();
    } catch (err) {
        setStatus(err.message, true);
        return;
    }
    if (isSearching()) stopSearch();
    else if (isRunning()) stopWorker();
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
    startWorker();
    const { atoms, charge, multiplicity, solvent } = its;
    sought = { atoms, charge, multiplicity, solvent };
    worker.postMessage({ type: 'search', id: run, input: sought });
}

let sought = null;              // the input of the latest search

function stopSearch() {
    worker.postMessage({ type: 'stop' });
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
        $('geometry').value = formatGeometry(molecule, DECIMALS);
    }
    compare();
    const above = (energy - conformers.get().list[0].energy) * KJ;
    setStatus(`Conformer ${number + 1}${k ? `, ${fixed(above, 1)} kJ/mol above the first with GFN2-xTB` : ''}. Its geometry is in the box for other calculations.`);
}

// Tell results about them, if they belong to the molecule in the box
function showConformers() {
    let now = null;
    try {
        now = readInput();
    } catch {
        // the next calculation tells what is wrong
    }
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

function receive({ type, id, value, ...data }) {
    if (type === 'molden') return moldenReady?.resolve(data.text);
    if (type === 'field') return view.receive({ id, ...data });
    if (type === 'memory') return showMemory(value);
    if (type === 'usage') return showUsage(value);
    if (type === 'error' && data.during === 'molden') return moldenReady?.reject(new Error(data.message));
    if (type === 'error' && data.during === 'field') {
        setStatus(data.message, true);
        return view.receive({ id, fields: [] });
    }
    if (id !== run) return undefined;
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
        conformers() {
            averages.clear();
            conformers.set({ ...value, charge: sought.charge, multiplicity: sought.multiplicity, solvent: sought.solvent, energies: null });
            endSearch(`Found ${plural(value.list.length, 'conformer')} (${seconds(performance.now() - started)}).`);
        },
        conformer() {
            one = value;
            [history, steps, optimizing] = [[], [], false];
        },
        compared() {
            conformers.compare(compared, value, input);
        },
        error() {
            if (data.during === 'search') {
                endSearch(data.message, true);
                return;
            }
            fail(data.message);
            offerSaved();
        },
        result() {
            result = data.result;
            setRunning(false);
            finish();
        },
    };
    handlers[type]();
    return undefined;
}

function finish() {
    const { optimization, vibrations, excited } = result;
    molecule = result.atoms;
    const moved = steps.length > 1 && !input.conformers;
    if (moved && $('geometry').value === written) {             // not edited in the meantime
        $('geometry').value = formatGeometry(molecule, DECIMALS);
        setOriginal(written, input.transition ? 'Undo search' : 'Undo optimization');
    }
    if (compared && result.conformers) {
        const { average } = result;
        $('geometry').value = formatGeometry(molecule, DECIMALS);
        view.setMolecule(molecule);
        conformers.compare(compared, result.conformers, input, average?.optimized ? Object.fromEntries(average.members.map(m => [m.k, m.atoms])) : null);
        if (average) averages.add(averaging.what, average, { input, level: levelOf(input), total: conformers.get().motions && conformers.get().list });
    }
    if (passed.length) view.setMolecule(molecule);
    setStatus(...summarize(moved));
    results.setResult(result, input, molecule);
    results.drawProgress(result.history, optimization?.steps ?? []);
    $('steps-panel').hidden = !optimization;
    view.setResult(result);
    compare();

    const [vibrating, exciting] = [input.vibrations && vibrations.modes?.length, input.excited && excited.states?.length];
    if (input.path && result.path.points) view.show({ point: 0, playing: true });
    else if (vibrating) view.show({ mode: 0 });
    else if (exciting) view.show({ state: 0, pair: 0 });
    else view.show({ orbital: Math.max(result.orbitals[0].no - 1, 0), spin: 0 });
    if (opens) results.openTab(opens);
}

// What the last calculation did, and if something went wrong
function summarize(moved) {
    const { converged, history: iterations, optimization, vibrations, excited, magnetic, interaction, path } = result;
    if (input.restore && result.converged) return ['These are the saved results.'];
    if (input.average) return [`Averaged over ${plural(result.average.members.length, 'conformer')} and loaded the one of lowest energy (${seconds(performance.now() - started)}${recovered ? ' since it went on' : ''}).`];
    if (!converged) return [`Not converged after ${iterations.length} iterations. The numbers below are not reliable.`, true];
    if (moved && !optimization.converged) return [`The forces do not vanish yet after ${steps.length} steps. Optimize again to go on from here.`, true];
    const error = (input.vibrations && vibrations.error) || (input.raman && vibrations.raman?.error) || (input.excited && excited.error)
        || (input.magnetic && (magnetic.error || magnetic.couplings?.error)) || (input.interaction && interaction.error) || (input.path && path.error);
    if (error) return [error, true];
    const done = [
        ...(moved ? [`${input.transition ? 'found the transition state' : 'optimized the geometry'} in ${plural(steps.length, 'step')}`] : []),
        ...(input.path ? [`followed the path to both sides in ${plural(path.points.length - 1, 'point')}`] : []),
        ...(input.vibrations && !input.transition ? [`computed ${plural(vibrations.modes.length, 'vibration')}${input.raman ? ' and their Raman intensities' : ''}`] : []),
        ...(input.excited ? [`found ${plural(excited.states.length, 'excited state')}`] : []),
        ...(input.magnetic ? [input.couplings ? 'computed the spin–spin couplings' : magnetic.g ? 'computed the g-tensor' : 'computed the magnetic shieldings'] : []),
        ...(input.interaction ? ['computed the interaction energy'] : []),
        ...(input.conformers ? [`compared ${plural(input.conformers.length, 'conformer')} and loaded the one of lowest energy`] : []),
    ];
    const text = done.join(' and ') || (input.optimize ? 'the forces vanish already'
        : input.transition ? 'this geometry is a transition state' : `converged in ${plural(iterations.length, 'iteration')}`);
    return [`${text[0].toUpperCase()}${text.slice(1)} (${seconds(performance.now() - started)}${recovered ? ' since it went on' : ''}).`];
}

function setOriginal(text, label = '') {
    original = text;
    $('restore').hidden = text === null;
    $('restore').textContent = label;
}

// ---------------------------------------------------------------- controls

// Mark the button of an example, or none
function markExample(example) {
    for (const button of all('.qc-example')) button.setAttribute('aria-pressed', button.title === example?.name);
}

// The input in a few words, for narrow screens
function showBrief() {
    try {
        $('formula').textContent = formulaOf(parseGeometry($('geometry').value));
    } catch {
        $('formula').textContent = 'Molecule';
    }
    $('level').textContent = levelOf({ method: $('method').value, dispersion: $('dispersion').value === 'd3', basis: $('basis').value, solvent: $('solvent').value });
}

function setOpen(open) {
    $('change').closest('.qc-input').classList.toggle('qc-open', open);
    $('change').setAttribute('aria-expanded', open);
    $('change').textContent = open ? 'Done' : 'Change';
}

function load(example) {
    markExample(example);
    setOpen(false);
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

// Show the controls that matter for the method
function updateControls() {
    const { terms, d3 } = METHODS[$('method').value];
    const dft = Boolean(terms);
    $('grid').disabled = !dft;
    // Some methods have their own: then the menu says so, and later goes back to the last choice
    if (!$('dispersion').disabled) correction = $('dispersion').value === 'd3' ? 'd3' : 'none';
    $('dispersion').disabled = !d3;
    $('dispersion').value = d3 ? correction : 'own';
    updateEdges();
    offerInteraction();
    showBrief();
    // What is not as usual, in case the list is closed
    const special = [
        ...($('dispersion').value === 'd3' ? ['D3(BJ)'] : []), ...($('guess').value === 'sap' ? [] : ['SAD guess']),
        ...(!dft || $('grid').value === 'medium' ? [] : [`${$('grid').value} grid`]), ...(!navigator.gpu || $('gpu').value === 'use' ? [] : ['no GPU']),
    ];
    $('advanced').textContent = special.join(', ') || 'dispersion, guess, grid, GPU';
    showGrids();
    loadSets([$('basis').value]);
    const closed = Number($('multiplicity').value) === 1;
    $('spins').disabled = !closed;
    const [button] = all('.qc-task[data-task="magnetic"]');
    results.nameMagnetic(closed ? 'NMR' : 'EPR');
    button.textContent = closed ? 'Calculate NMR shifts' : 'Calculate g-tensor';
    button.title = closed ? 'Magnetic shielding of the nuclei and chemical shifts at this geometry' : 'Coupling of the unpaired electrons to magnetic fields and nuclei at this geometry';
    const [full, tamm] = $('theory').options;
    [full.textContent, tamm.textContent] = dft ? ['Full TDDFT', 'Tamm–Dancoff (TDA)'] : ['Full TDHF', 'CIS'];
}

// Offer the interaction energy if there is more than one molecule
function offerInteraction() {
    let several = false;
    try {
        several = findFragments(parseGeometry($('geometry').value)).length > 1;
    } catch {
        // the next calculation tells what is wrong
    }
    results.offer('interaction', several);
    $('one-molecule').hidden = several;
}

// Offer the 1s electrons of the elements in the geometry
function updateEdges() {
    let atoms;
    try {
        atoms = parseGeometry($('geometry').value);
    } catch {
        return;
    }
    const numbers = [...new Set(atoms.map(a => ELEMENTS.indexOf(a.symbol) + 1))].filter(Z => Z >= EDGES[0] && Z <= EDGES[1]).sort((a, b) => a - b);
    const known = numbers.map(Z => ELEMENTS[Z - 1]);
    const { value, options: [valence] } = $('edge');
    $('edge').replaceChildren(valence, ...known.map(symbol => el('option', { value: symbol, dataset: { note: 'X-rays' } }, `${symbol} 1s`)));
    $('edge').value = known.includes(value) ? value : '';
    if (value && !$('edge').value) $('count').value = counts.valence;
}

// Tell in the menu how many functions each basis set has for this molecule. The files of all
// sets are only needed when it opens.
async function loadSets(names) {
    await Promise.all(names.map(async name => {
        sets[name] ??= await loadSet(name).catch(() => null);
    }));
    showCounts();
}

// The same for the points of the grids. They are only counted exactly where somebody sees them.
function showGrids(opening = false) {
    let atoms = null;
    try {
        atoms = parseGeometry($('geometry').value);
    } catch {
        // the next calculation tells what is wrong
    }
    updateGrids(atoms, METHODS[$('method').value], opening || $('advanced').closest('details').open);
}

function showCounts() {
    showGrids();
    let atoms;
    try {
        atoms = parseGeometry($('geometry').value);
    } catch {
        basisMenu.setNotes({});
        $('electrons').textContent = '–';
        return;
    }
    const electrons = atoms.reduce((sum, a) => sum + ELEMENTS.indexOf(a.symbol) + 1, -Number($('charge').value));
    $('electrons').textContent = Number.isInteger(electrons) && electrons >= 0 ? electrons.toLocaleString('en-US') : '–';
    basisMenu.setNotes(Object.fromEntries(Object.entries(sets).filter(([, set]) => set).map(([name, set]) => {
        const missing = missingFrom(set, atoms);
        return [name, missing ? `not for ${missing}` : plural(countFunctions(set, atoms), 'function')];
    })));
}

// The build of the kernels depends on the browser
const BUILDS = {
    'kernels-fma': ['WASM relaxed SIMD', 'The calculations run as WebAssembly. This browser has relaxed SIMD, so they use the faster build, with fused multiply-add where the processor has it.'],
    kernels: ['WASM SIMD', 'The calculations run as WebAssembly. This browser does not have relaxed SIMD, so they use the build without fused multiply-add, which is slower but as accurate.'],
    null: ['No WASM SIMD', 'The calculations need WebAssembly with SIMD, which this browser does not have.'],
};
[$('build').textContent, $('build').title] = BUILDS[buildOfKernels()];

// Without WebGPU there is no choice
$('gpu').disabled = !navigator.gpu;
if (!navigator.gpu) $('gpu').value = 'no';

// Memory that the workers hold, in bytes
function showMemory({ memory = 0, gpuMemory = 0 } = {}) {
    for (const [name, bytes] of [['cpu', memory], ['gpu', gpuMemory]]) {
        $(`load-${name}`).querySelector('.qc-held').textContent = `${Math.round(bytes / 1e6).toLocaleString('en-US')} MB`;
    }
}

// The parts of the processors at work, now or, when done, on average over the calculation; null
// if that is not known
function showUsage(value) {
    for (const name of ['cpu', 'gpu']) {
        const busy = value?.[name] ?? null;
        const row = $(`load-${name}`);
        row.style.setProperty('--busy', busy ?? 0);
        row.querySelector('.qc-busy').textContent = busy === null ? '–' : `${Math.round(100 * busy)}%`;
    }
}

const isFirst = example => FIRST.includes(example.formula);
for (const [id, list] of [['examples', EXAMPLES.filter(isFirst)], ['more-examples', EXAMPLES.filter(e => !isFirst(e))], ['reactions', REACTIONS]]) {
    $(id).append(...list.map(example => {
        const button = el('button', { type: 'button', className: 'qc-chip qc-example', title: example.name, ariaLabel: example.name }, example.formula);
        button.addEventListener('click', () => load(example));
        return button;
    }));
}
const more = el('button', { type: 'button', className: 'qc-chip', ariaExpanded: 'false' }, 'More…');
more.addEventListener('click', () => {
    $('more').hidden = !$('more').hidden;
    more.ariaExpanded = String(!$('more').hidden);
    more.textContent = $('more').hidden ? 'More…' : 'Fewer';
});
$('examples').append(more);
$('advanced').closest('details').addEventListener('toggle', () => showGrids());
$('change').addEventListener('click', () => setOpen($('change').ariaExpanded !== 'true'));
$('solvent').append(...Object.entries(SOLVENTS).map(([key, { name, epsilon }]) => el('option', { value: key, dataset: { note: `ε = ${epsilon.toFixed(1)}` } }, name)));
for (const select of all('select[hidden]:not(:has(+ button))')) dressMenu(select);
for (const id of ['method', 'dispersion', 'solvent', 'basis', 'guess', 'grid', 'gpu']) $(id).addEventListener('change', restart);
for (const id of ['edge', 'spins', 'theory', 'count']) {
    $(id).addEventListener('change', () => {
        if (id === 'edge') $('count').value = counts[$('edge').value ? 'edge' : 'valence'];
        if (id === 'count') counts[$('edge').value ? 'edge' : 'valence'] = $('count').value;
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
    stopWorker();
    fail('Stopped.');
    offerSaved();
});
$('geometry').addEventListener('keydown', e => {
    if (e.key === 'Enter' && (e.metaKey || e.ctrlKey)) start('energy');
});
$('geometry').addEventListener('change', tidyGeometry);         // on leaving the box
$('geometry').addEventListener('input', e => {
    if (e.inputType === 'insertFromPaste') tidyGeometry();
    markExample(null);
    updateEdges();
    showCounts();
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
    $('geometry').value = formatGeometry(atoms, DECIMALS);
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
