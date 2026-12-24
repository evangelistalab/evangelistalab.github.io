// Page code for the SCF app: the input, and the worker that does the calculations.

import { $, all, el, fixed, plural, seconds } from './dom.js';
import { EXAMPLES } from './examples.js';
import { formatGeometry, parseGeometry, sameGeometry } from './geometry.js';
import { createLadder } from './ladder.js';
import { levelOf } from './names.js';
import { describePoint, largestForce, showPoint } from './point.js';
import { createResults } from './results.js';
import { createView } from './view.js';
import { BASES } from '../core/elements.js';
import { METHODS } from '../core/functionals.js';

const DECIMALS = 5;             // of optimized geometries

// What the buttons calculate, at the geometry in the box. Those with a warning depend on
// it being a stationary point.
const TASKS = {
    energy: {},
    optimize: { optimize: true },
    excited: { excited: true, warning: 'Excitation energies change with the geometry, so these may not be the ones of the molecule at equilibrium.' },
    magnetic: { magnetic: true, warning: 'Magnetic fields at the nuclei are sensitive to bond lengths, so these may not be the values of the molecule at equilibrium.' },
    vibrations: { vibrations: true, warning: 'Frequencies and thermochemistry are only meaningful at a stationary point.' },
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
let original = null;            // geometry text before the last optimization, to undo it

let correction = 'none';        // the dispersion correction, for methods without their own

const showMethod = createLadder($('method'), $('method-button'), $('methods'), METHODS);
const view = createView(message => worker.postMessage({ type: 'field', ...message }));
const results = createResults({ show: what => view.show(what), highlight: atoms => view.highlight(atoms) });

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
    if (options.excited && !(Number.isInteger(count) && count >= 1 && count <= 50)) throw new Error('Ask for 1 to 50 excited states.');
    const atoms = parseGeometry($('geometry').value);
    const method = $('method').value;
    return {
        // The box has rounded numbers: go on with those of the calculation
        atoms: sameGeometry(atoms, molecule) ? molecule : atoms, charge, multiplicity,
        method, basis: $('basis').value, dispersion: $('dispersion').value === 'd3', grid: $('grid').value, guess: $('guess').value,
        optimize: Boolean(options.optimize), vibrations: Boolean(options.vibrations), magnetic: Boolean(options.magnetic),
        excited: options.excited ? { count, spins: $('spins').value, tamm: $('theory').value === 'tamm' } : null,
    };
}

// Does the last result belong to what is in the input panel now?
function isCurrent() {
    if (!result) return false;
    try {
        const now = readInput();
        return now.atoms === molecule && ['charge', 'multiplicity', 'method', 'dispersion', 'basis', 'grid', 'guess'].every(key => now[key] === input[key]);
    } catch {
        return false;
    }
}

// Tell what is known about the geometry, and if the results are of something else
function compare() {
    if (isRunning()) return;
    const current = isCurrent();
    showPoint(describePoint(current ? result : null, input));
    $('results').classList.toggle('qc-stale', !current);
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
    for (const button of all('.qc-task')) button.classList.toggle('qc-busy', running && button.dataset.task === task);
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
    run++;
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

// optimize: before the task, unless the forces vanish
function start(name, { resetView = false, open = null, optimize = false } = {}) {
    tidyGeometry();
    if (name === 'optimize' && isStationary()) {
        setStatus('The forces already vanish at this geometry: there is nothing to optimize.');
        return;
    }
    if (isRunning()) stopWorker();      // an idle worker is kept, along with its helpers
    run++;
    [task, opens] = [name, open];
    clear();
    try {
        input = readInput({ optimize, ...TASKS[task] });
    } catch (err) {
        fail(err.message);
        return;
    }
    if (input.atoms !== molecule) setOriginal(null);
    molecule = input.atoms;
    view.setMolecule(molecule, { resetView });
    [history, steps, optimizing] = [[], [], input.optimize];
    [started, written] = [performance.now(), $('geometry').value];
    $('steps-panel').hidden = !input.optimize;
    results.drawProgress(history, steps);
    setRunning(true);
    setStatus('Starting…');
    showPoint({ kind: 'unknown', name: 'Calculating…', detail: '' });
    if (!worker) {
        worker = new Worker(new URL('../core/worker.js', import.meta.url), { type: 'module' });
        worker.onmessage = ({ data }) => receive(data);
        worker.onerror = e => {
            stopWorker();
            fail(e.message || 'The calculation could not start.');
        };
    }
    worker.postMessage({ type: 'run', id: run, input });
}

function receive({ type, id, value, ...data }) {
    if (type === 'field') return view.receive({ id, ...data });
    if (type === 'error' && data.during === 'field') {
        setStatus(data.message, true);
        return view.receive({ id, fields: [] });
    }
    if (id !== run) return undefined;
    const prefix = optimizing && steps.length ? `Step ${steps.length + 1}. ` : '';
    const handlers = {
        step() {
            history = [];
            optimizing = value !== null;
        },
        geometry() {
            steps.push(value);
            molecule = value.atoms;
            view.setMolecule(molecule);
            results.drawProgress(history, steps);
            showPoint({ kind: 'slope', name: 'Optimizing…', detail: `Step ${value.step}: largest force ${largestForce(value.force)}.` });
        },
        stage() {
            setStatus(`${prefix}${value}…`);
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
        error() {
            fail(data.message);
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
    const moved = steps.length > 1;
    if (moved && $('geometry').value === written) {             // not edited in the meantime
        $('geometry').value = formatGeometry(molecule, DECIMALS);
        setOriginal(written);
    }
    setStatus(...summarize(moved));
    results.setResult(result, input, molecule);
    results.drawProgress(result.history, optimization?.steps ?? []);
    $('steps-panel').hidden = !optimization;
    view.setResult(result);
    compare();

    const [vibrating, exciting] = [input.vibrations && vibrations.modes?.length, input.excited && excited.states?.length];
    if (vibrating) view.show({ mode: 0 });
    else if (exciting) view.show({ state: 0, pair: 0 });
    else view.show({ orbital: Math.max(result.orbitals[0].no - 1, 0), spin: 0 });
    if (opens) results.openTab(opens);
}

// What the last calculation did, and if something went wrong
function summarize(moved) {
    const { converged, history: iterations, optimization, vibrations, excited, magnetic } = result;
    if (!converged) return [`Not converged after ${iterations.length} iterations. The numbers below are not reliable.`, true];
    if (moved && !optimization.converged) return [`The forces do not vanish yet after ${steps.length} steps. Optimize again to go on from here.`, true];
    const error = (input.vibrations && vibrations.error) || (input.excited && excited.error) || (input.magnetic && magnetic.error);
    if (error) return [error, true];
    const done = [
        ...(moved ? [`optimized the geometry in ${plural(steps.length, 'step')}`] : []),
        ...(input.vibrations ? [`computed ${plural(vibrations.modes.length, 'vibration')}`] : []),
        ...(input.excited ? [`found ${plural(excited.states.length, 'excited state')}`] : []),
        ...(input.magnetic ? [magnetic.g ? 'computed the g-tensor' : 'computed the magnetic shieldings'] : []),
    ];
    const text = done.join(' and ') || (input.optimize ? 'the forces vanish already' : `converged in ${plural(iterations.length, 'iteration')}`);
    return [`${text[0].toUpperCase()}${text.slice(1)} (${seconds(performance.now() - started)}).`];
}

function setOriginal(text) {
    original = text;
    $('restore').hidden = text === null;
}

// ---------------------------------------------------------------- controls

function load(example) {
    $('geometry').value = example.xyz;
    $('charge').value = 0;
    $('multiplicity').value = example.multiplicity ?? 1;
    updateControls();
    start('energy', { resetView: true });
}

// A new setting repeats what runs now, or else the energy and any excited states or
// magnetic properties of the last calculation. It never moves the atoms.
function restart() {
    updateControls();
    if (isRunning()) start(task, { open: opens, optimize: input.optimize });
    else start(['excited', 'magnetic'].includes(task) ? task : 'energy');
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
    showMethod();
    const closed = Number($('multiplicity').value) === 1;
    $('spins').disabled = !closed;
    const [button] = all('.qc-task[data-task="magnetic"]');
    button.textContent = closed ? 'NMR' : 'EPR';
    button.title = closed ? 'Magnetic shielding of the nuclei and chemical shifts at this geometry' : 'Coupling of the unpaired electrons to magnetic fields and nuclei at this geometry';
    const [full, tamm] = $('theory').options;
    [full.textContent, tamm.textContent] = dft ? ['Full TDDFT', 'Tamm–Dancoff (TDA)'] : ['Full TDHF', 'CIS'];
}

$('examples').append(...EXAMPLES.map(example => {
    const button = el('button', { type: 'button', className: 'qc-chip', title: example.name, ariaLabel: example.name }, example.formula);
    button.addEventListener('click', () => load(example));
    return button;
}));
for (const [key, name] of Object.entries(BASES)) $('basis').add(new Option(name, key));
for (const id of ['method', 'dispersion', 'basis', 'guess', 'grid']) $(id).addEventListener('change', restart);
for (const id of ['spins', 'theory', 'count']) {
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
    button.addEventListener('click', () => press(button));
}
$('stop').addEventListener('click', () => {
    stopWorker();
    fail('Stopped.');
});
$('geometry').addEventListener('keydown', e => {
    if (e.key === 'Enter' && (e.metaKey || e.ctrlKey)) start('energy');
});
$('geometry').addEventListener('change', tidyGeometry);         // on leaving the box
$('geometry').addEventListener('input', e => {
    if (e.inputType === 'insertFromPaste') tidyGeometry();
    compare();
});
$('restore').addEventListener('click', () => {
    $('geometry').value = original;
    start('energy');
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

load(EXAMPLES[0]);
