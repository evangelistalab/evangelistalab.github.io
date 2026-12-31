// Page code for the SCF app: what happens before, during and after a calculation.

import { $, all, fixed, plural, seconds } from './dom.js';
import { createAverages } from './averages.js';
import { keep, newKey, recall } from './conditions.js';
import { createConformers } from './conformers.js';
import { createDownloads } from './download.js';
import { EXAMPLES, createExamples } from './examples.js';
import { PAUSE, RULES, createFields } from './fields.js';
import { Mistake, canDraw, formatGeometry, parseGeometry, sameGeometry } from './geometry.js';
import { dressMenu } from './menu.js';
import { showBuild, showMemory, showUsage } from './meters.js';
import { formulaOf, levelOf, optionsOf } from './names.js';
import { createPanel } from './panel.js';
import { describePoint, largestForce, showPoint } from './point.js';
import { turnPath } from './reaction.js';
import { writeRecord } from './record.js';
import { createResults } from './results.js';
import { describeOutcome, describeSource } from './summary.js';
import { createView } from './view.js';
import { BASES, Engine, KJ, Stopped, checkInput, checkParts, configure, findFragments, forget, listSaved, savedId } from '../engine/index.js';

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
const SAME = 1e-5;              // Eh, between energies of the same solution
const PATIENCE = 1000;          // ms
const KEEPS = ' The results from before are still here.';
const KEPT = ['charge', 'multiplicity', 'method', 'dispersion', 'solvent', 'basis', 'grid', 'guess'];      // results are for these, and the atoms

let run = 0;                    // id of the latest calculation
let asked = 0;                  // the same, also of those that did not start
let edits = 0;                  // the latest check of an edit
let task = null;                // that it does
let opens = null;               // tab to open at its end
let started = 0;                // when, in ms
let written = '';               // geometry text at its start
let input = null;               // of the latest calculation
let molecule = [];              // its atoms, now
let result = null;              // null while it runs
let key = null;                 // of what goes with its results in conditions.js
// The last one that ended, which the numbers and plots on the page are of: { input, result, task, status, key, when }, where
// status is the text at its end
let done = null;
let away = false;               // does the engine not have its orbitals any more?
let coming = null;              // a promise while they come back
let isOld = false;              // are the results in the 3D view of something else than what is in the box?
let wrong = null;               // the mistake in the input that the page tells about
let history = [];               // SCF iterations at the latest geometry
let steps = [];                 // steps of the latest geometry optimization
let optimizing = false;         // is it taking steps?
let passed = [];                // points of the latest reaction path
let made = null;                // the date of the results that come back, or null for new ones
let saved = null;               // record of a calculation to go on with, from listSaved
let one = null;                 // { index, count } of the conformer that has its turn
let recovered = false;          // does this one go on with such a calculation?
let chosen = null;              // what the user made of the charge and multiplicity of each molecule: { parts, charge }, with the charge of all
let original = null;            // geometry text before the program changed it, to go back
let averaging = null;           // { what, optimize } of the latest average, as for averages.js
let compared = null;            // conformers with an energy from the latest calculation
let picked = null;              // atoms of the conformer that the user has put in the box
const shared = new Set();       // keys, as above, of the averages and energies of conformers on the page

// The database has had this name from the start: with another one, visitors would lose their saved calculations
configure({ program: 'Evangelista Lab SCF app', database: 'scf-app' });
const panel = createPanel();
const engine = new Engine({ onMemory: showMemory, onUsage: showUsage });
const view = createView(evaluate, what => {
    results.setMode(what?.mode);
    nameView();
});
const results = createResults({ show: what => view.pick(what), getPoint: () => view.getPoint(), highlight: atoms => view.highlight(atoms), onOpen: calmDown, onParts });
// The temperature in K for the shares of conformers, which is in two places
const warmths = ['shares-temperature', 'mean-temperature'].map(id => createFields({ [id]: RULES.temperature }, {
    error: `${id}-error`, describe: values => `${values[id]} K`,
    act(values) {
        setWarmth(values[id]);
        conformers.draw();
        compare();
    },
}));
const getTemperature = () => Object.values(warmths[0].get())[0];
const conformers = createConformers({ pick: takeConformer, getTemperature });
const averages = createAverages({
    calculate: (what, optimize) => start('average', { open: 'averages', average: { what, optimize } }),
    pick: k => takeConformer(conformers.get().list.findIndex(c => c.k === k)), getTemperature, highlight: atoms => view.highlight(atoms),
});

createDownloads({
    async getState() {
        const now = peekInput();
        const conformersOf = its => (its && conformers.fits(its) ? conformers.get() : null);
        const last = done && { ...done, input: { ...done.input, atoms: done.result.atoms } };
        return {
            now, problem: (await findProblem(now ?? readInput))?.message, conformers: conformersOf(now) ?? conformersOf(last?.input),
            last: last && { ...last, conformers: conformersOf(last.input), source: isCurrent() ? null : describeSource(done, now), old: results.describeOld(), hasOrbitals: Boolean(result) },
            seen: { atoms: view.getDraft() ?? molecule, input }, conditions: results.getConditions(), date: new Date(),
        };
    },
    // What a plot is of, and if that is the last calculation that ended
    getOrigin(node) {
        const { atoms, level, temperature = null } = node.closest('#qc-pane-averages') ? averages.getOrigin() : { atoms: input.atoms, level: levelOf(input) };
        const isLast = !node.closest('#qc-pane-averages') && !(isRunning() && node.closest('#qc-pane-convergence, .qc-live'));
        const its = isLast && done ? { atoms: done.result.atoms, level: levelOf(done.input) } : { atoms, level };
        return { formula: formulaOf(its.atoms), level: its.level, temperature, isLast };
    },
    view,
    async getMolden(bonds) {
        if (away) await bringOrbitals();
        return engine.molden({ bonds });
    },
});

// ---------------------------------------------------------------- input

function readInput(options = {}) {
    const { excited, ...settings } = panel.read(options);
    const { atoms } = settings;
    return {
        // The box has rounded numbers: go on with those of the calculation or the conformer
        ...settings, atoms: [molecule, picked ?? []].find(its => sameGeometry(atoms, its)) ?? atoms,
        optimize: Boolean(options.optimize), transition: Boolean(options.transition), along: options.along ?? null, path: Boolean(options.path),
        vibrations: Boolean(options.vibrations), raman: Boolean(options.raman), magnetic: Boolean(options.magnetic), couplings: Boolean(options.couplings),
        excited, interaction: options.interaction ? { chosen: findChosen(settings) } : null, restore: Boolean(options.restore),
        conformers: options.compare ? conformers.worth(settings) : options.average ? conformers.chosen(settings).list : null,
        average: options.average ? { orders: conformers.orders(), optimize: options.average.optimize, optimized: conformers.chosen(settings).optimized } : null,
    };
}

// The charge and multiplicity of each molecule that the user wants, if these are the molecules, or null: then the program finds them
function findChosen({ atoms, charge }) {
    if (chosen?.charge !== charge) return null;
    return JSON.stringify(chosen.parts.map(p => p.atoms)) === JSON.stringify(findFragments(atoms)) ? chosen.parts : null;
}

// What is wrong with them, as a Mistake, or null
function findWrongPart({ atoms, charge }, parts) {
    const isWhole = parts.every(p => Number.isInteger(p.charge) && Number.isInteger(p.multiplicity) && p.multiplicity > 0);
    for (const [k, p] of isWhole ? parts.entries() : []) {
        const mistake = panel.findMistake({ ...p, atoms: p.atoms.map(i => atoms[i]) });
        if (mistake) return new Mistake(`Molecule ${k + 1}: ${mistake.message}`, 'parts');
    }
    try {
        checkParts(atoms, parts, charge);
    } catch (err) {
        return new Mistake(err.message, 'parts');
    }
    return null;
}

function onParts(parts) {
    chosen = { parts, charge: input.charge };
    compare();
    checkEdits(false, { interaction: true });
}

// The same, or null if something is wrong: the next calculation tells what
function peekInput() {
    try {
        return readInput();
    } catch {
        return null;
    }
}

// What is wrong with an input, or with what a function returns as one, as { message, field, line, repair }, where only the
// first is sure to be there; or null
async function findProblem(some) {
    let its;
    try {
        its = typeof some === 'function' ? some() : some;
    } catch (err) {
        return err;
    }
    // If the basis sets do not load, the calculation tells
    const { problems } = await checkInput(its).catch(() => ({ problems: [] }));
    const together = problems.find(p => /on top of each other/.test(p.message));
    if (together) return { message: together.message, field: 'geometry', line: null };
    return panel.findMistake(its) ?? problems[0] ?? (its.interaction?.chosen ? findWrongPart(its, its.interaction.chosen) : null);
}

// Tell what is wrong with the input, or that nothing is, with null
function setProblem(problem) {
    wrong = problem;
    panel.mark(problem);
    $('parts-error').textContent = problem?.field === 'parts' ? problem.message : '';
    if (problem) setStatus(problem.message, true);
}

// Nothing goes on moving in the 3D view next to other results, or when the input is another one
function calmDown() {
    view.rest(!isCurrent() || !results.isOpen(view.getPoint() !== undefined ? ['path'] : ['vibrations', 'thermo', 'path']));
}

// Does the last result belong to what is in the input panel now?
function isCurrent() {
    const now = result && peekInput();
    return Boolean(now) && now.atoms === molecule && KEPT.every(key => now[key] === input[key]);
}

// Results that are not for the settings next to them, which the others do not depend on
function findOld() {
    const { excited, interaction } = result ?? {};
    const now = panel.getStates();
    const others = !excited?.states ? [] : Object.entries(optionsOf(excited)).filter(([key, value]) => value !== now[key] && !(key === 'spins' && !result.restricted));
    return [
        ...(others.length ? ['excited'] : []),
        ...(interaction?.parts && results.isForOthers(findChosen({ atoms: molecule, charge: input.charge })) ? ['interaction'] : []),
    ];
}

// Tell what is known about the geometry, and if the results are of something else
function compare() {
    offerInteraction();
    panel.showBrief();
    showConformers();
    showSource();
    if (isRunning()) return;
    const current = isCurrent();
    showPoint(describePoint(current ? result : null, input));
    $('results').classList.toggle('qc-stale', !current);
    results.setState({ current, old: findOld() });
    offerRecord();
    calmDown();
}

// Tell what the numbers on the page are of, if that is not what is in the input panel
function showSource() {
    // Most calculations take only a moment
    const old = Boolean(done) && !isCurrent() && (!isRunning() || performance.now() - started >= PATIENCE);
    $('source').hidden = !old;
    labelRecord(old);
    $('back').hidden = isRunning();
    isOld = Boolean(old && result);
    nameView();
    if (!old) return;
    $('source').querySelector('p').textContent = `These results are from before: ${describeSource(done, peekInput())}.`;
}

// Tell if the 3D view has a molecule from before. The atoms that somebody writes are new.
function nameView() {
    const old = isOld && !view.getDraft();
    $('view-source').hidden = !old;
    // Screen readers read hidden text too in the name of the view while it is folded
    $('view-source').textContent = old ? `${formulaOf(done.result.atoms)}, from before` : '';
}

// Show the atoms in the box, or the last ones that could be drawn while somebody writes them. A calculation shows its own.
// name: what they are, if they are not new
function showEdits(name) {
    const atoms = isRunning() ? null : panel.getAtoms();
    if (atoms && canDraw(atoms)) view.preview(sameGeometry(atoms, molecule) ? null : atoms, name);
}

// The input was edited: tell what is wrong with it, at once if tell, else only if something was wrong at the same place
// before. asks: as for readInput
async function checkEdits(tell, asks = {}) {
    if (isRunning()) return;
    const [mine, before] = [++edits, asked];
    const problem = await findProblem(() => readInput(asks));
    if (mine !== edits || before !== asked || isRunning()) return;
    const isNew = problem && !tell && !(wrong && wrong.field === problem.field && wrong.line === problem.line);
    setProblem(isNew ? null : problem);
    if (problem && !isNew) return;
    if (isCurrent() && !findOld().length) setStatus(...done.status);
    else setStatus(done ? 'The input has changed: calculate again to update the results.' : '');
}

// ---------------------------------------------------------------- the calculation

function setStatus(text, isError = false) {
    $('status').textContent = text;
    $('status').classList.toggle('qc-error', isError);
}

const isRunning = () => $('tasks').classList.contains('qc-running');

function setRunning(running) {
    if (!running && document.activeElement === $('stop')) results.focus();
    $('tasks').classList.toggle('qc-running', running);
    $('results').classList.toggle('qc-stale', running);
    $('results').classList.toggle('qc-working', running);
    offerRecord();
    $('progress').removeAttribute('value');
    showConformers();
    if (!running) return;
    results.setState({ current: false, running: task });
    showSource();
    setTimeout(showSource, PATIENCE + 10);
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
    asked++;
}

// The temperature and the like of the results on the page, or of those that the calculation which runs will have. An average
// stays there while other calculations follow, so what belongs to it is kept for it too
function keepConditions() {
    const shares = { warmth: getTemperature(), weights: averages.getWeights() };
    for (const its of shared) keep(its, { ...recall(its), ...shares });
    if (!result && !(isRunning() && !['restore', 'conformers'].includes(task))) return;
    const { symmetry, ...others } = results.getConditions();
    keep(key, { ...others, symmetry: result && symmetry, ...shares, turned: Boolean(result?.path?.turned) });
}

// Put them on the page before the results that they belong to come back
function bringConditions({ temperature, pressure, warmth: other, weights }) {
    results.setConditions({ temperature, pressure });
    setWarmth(other);
    averages.setWeights(weights);
}

function setWarmth(value) {
    for (const field of warmths) field.set(Object.fromEntries(Object.keys(field.get()).map(id => [id, value])));
}

// again: is it one from before? Then its molecules can have charges that the program would not find, and somebody may have
// changed its symmetry number
function showResult(again) {
    const its = { atoms: molecule, charge: input.charge };
    const { interaction } = result;
    if (again && interaction?.parts && !findChosen(its)) {
        chosen = { parts: interaction.parts.map(({ atoms, charge, multiplicity }) => ({ atoms, charge, multiplicity })), charge: its.charge };
    }
    results.setResult(result, input, molecule, { wanted: findChosen(its), symmetry: again ? recall(key)?.symmetry : null });
}

// After a calculation that did not end, go back to the results of the last one that did
function goBack() {
    if (!done) {
        clear();
        return;
    }
    const other = formulaOf(molecule) !== formulaOf(done.result.atoms);
    ({ result, input, task, key } = done);
    [molecule, away, one, passed] = [result.atoms, true, null, []];
    [history, steps] = [result.history, result.optimization?.steps ?? []];
    view.setMolecule(molecule, { resetView: other });
    showResult(true);
    results.drawProgress(history, steps);
    $('steps-panel').hidden = !result.optimization;
    view.setResult(result);
}

// Bring the orbitals of these results back to the engine, once for all that ask for them
function bringOrbitals() {
    if (isRunning()) return Promise.reject(new Error('The orbitals of these results can come back when nothing else runs.'));
    coming ??= findOrbitals().finally(() => {
        coming = null;
    });
    return coming;
}

async function findOrbitals() {
    const text = 'Bringing back the orbitals…';
    const status = [$('status').textContent, $('status').classList.contains('qc-error')];
    setStatus(text);
    const { atoms, energy, excited, path } = result;
    const only = {
        ...input, atoms, gpu: $('gpu').value === 'use', optimize: false, transition: false, along: null, vibrations: false, raman: false, path: false,
        excited: null, magnetic: false, couplings: false, interaction: null, conformers: null, average: null, restore: true,
    };
    try {
        // From the disk, or if they are not there, because all of it took less than two seconds, by the same calculation again
        let found = await engine.calculate(only);
        const [states, points] = [excited?.states && !found.excited?.states, path?.points && !found.path?.points];
        if (states || points) found = await engine.calculate({ ...only, excited: states ? optionsOf(excited) : null, ...(points && { transition: true, vibrations: true, path: true }) });
        if (Math.abs(found.energy.total - energy.total) > SAME) throw new Error('The orbitals of these results did not come back. Calculate again to see them.');
        away = false;
    } finally {
        if ($('status').textContent === text) setStatus(...status);
    }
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
    $('saved').querySelector('p').textContent = kind === 'run' ? `Not finished: ${what}. The first ${seconds(spent)} are saved (${time}).` : `Saved calculation: ${what} (${time}).`;
    $('continue').textContent = kind === 'run' ? 'Continue' : 'Show';
}

function hideSaved() {
    if ($('saved').contains(document.activeElement)) results.focus();
    $('saved').hidden = true;
}

// Go on with it, with its input in the panel
function goOn() {
    const { kind, input: its, about } = saved;
    markExample(null);
    molecule = its.atoms;
    panel.write(its);
    chosen = its.interaction?.chosen ? { parts: its.interaction.chosen, charge: its.charge } : null;
    compared = its.conformers ?? null;
    averaging = about.averaging ?? null;
    averages.clear();
    shared.clear();
    const before = recall(about.key);
    if (before) bringConditions(before);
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
    goBack();
    setRunning(false);
    compare();
    setStatus(message, true);
}

// Do not even start, and leave the results as they are. visit: go to where the mistake is?
function refuse(problem, visit) {
    if (isSearching()) {
        stopSearch();
    } else if (isRunning()) {
        stopEngine();
        goBack();
        setRunning(false);
    }
    if (!done) {
        const atoms = panel.getAtoms();
        if (atoms) view.setMolecule(molecule = atoms);
    }
    compare();
    setProblem(problem);
    if (visit && problem.field === 'parts') results.openTab('interaction');
    else if (visit) panel.visit(problem);
}

// Is the geometry in the box known to be a stationary point?
const isStationary = () => isCurrent() && !['slope', 'unknown'].includes(describePoint(result, input).kind);

// Start what a button asks for, but first ask what to do about a geometry that may not
// be a stationary point
async function press({ dataset: { task: name, open } }) {
    const { warning, asks } = TASKS[name];
    const { atoms = [] } = peekInput() ?? {};
    if (!warning || atoms.length < 2 || isStationary()) {
        start(name, { open, visit: true });
        return;
    }
    const mine = ++asked;
    const problem = await findProblem(() => readInput(asks));
    if (mine !== asked) return;
    if (problem) {
        refuse(problem, true);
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
// a spectrum of all conformers; visit: go to where a mistake is?
async function start(name, { resetView = false, open = null, optimize = false, along = null, exactly = null, average = null, visit = false } = {}) {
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
    let next = null;
    const mine = ++asked;
    const problem = await findProblem(() => {
        next = exactly ? { ...exactly, gpu: readInput().gpu } : readInput({ optimize, along, ...TASKS[name].asks, ...(average && { ...TASKS[average.what].asks, average }) });
        return next;
    });
    if (mine !== asked) return;             // something else came in between
    if (problem) {
        refuse(problem, visit);
        return;
    }
    const left = isRunning() && !isSearching() ? input : null;
    if (isSearching()) stopSearch();
    if (left) stopEngine();
    run++;
    [task, opens, input] = [name, open, next];
    made = name === 'restore' && saved ? new Date(saved.when) : null;
    key = ((made || exactly) && saved?.about.key) || newKey();
    setProblem(null);
    if (average) averaging = average;
    clear();
    compared = input.conformers ?? (task === 'restore' ? compared : null);
    if (left && savedId(left) !== savedId(input)) forget(savedId(left));         // nobody wants to go on with that
    if (![molecule, picked].includes(input.atoms)) setOriginal(null);
    molecule = input.atoms;
    view.setMolecule(molecule, { resetView });
    [history, steps, passed, optimizing] = [[], [], [], input.optimize || input.transition];
    [started, written] = [performance.now(), $('geometry').value];
    $('steps-panel').hidden = !optimizing;
    results.drawProgress(history, steps);
    setRunning(true);
    keepConditions();
    setStatus('Starting…');
    recovered = false;
    one = null;
    hideSaved();
    showPoint({ kind: 'unknown', name: 'Calculating…', detail: '' });
    const about = { task, opens, key, averaging: task === 'average' ? averaging : null };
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

// Look for the conformers of the molecule in the box. The last result stays, as for other edits.
function search(visit = false) {
    panel.tidyGeometry();
    let its;
    try {
        its = readInput();
    } catch (err) {
        refuse(err, visit);
        return;
    }
    const mistake = panel.findMistake(its);
    if (mistake) {
        refuse(mistake, visit);
        return;
    }
    if (isSearching()) {
        stopSearch();
    } else if (isRunning()) {
        stopEngine();
        goBack();
        setRunning(false);
    }
    asked++;
    setProblem(null);
    showEdits();
    run++;
    [task, started, steps] = ['conformers', performance.now(), []];
    $('saved').hidden = true;
    setRunning(true);
    setStatus('Starting…');
    results.openTab('conformers');
    const { atoms, charge, multiplicity, solvent } = its;
    follow(engine.findConformers({ atoms, charge, multiplicity, solvent }, { onProgress: follower() }), value => {
        averages.clear();
        shared.clear();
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

// Put a conformer in the box. The last result stays, as for other edits
function takeConformer(k) {
    if (isRunning()) return;
    const { energy, k: number } = conformers.get().list[k];
    const atoms = conformers.shapeOf(k);
    const now = panel.getAtoms();           // null if there is a mistake in the box
    if (!now || !sameGeometry(now, atoms)) {
        if (!now || conformers.mark(now) === undefined) setOriginal($('geometry').value, 'Back to the geometry before');
        markExample(null);
        picked = atoms;
        panel.writeGeometry(atoms);
        if (wrong?.field === 'geometry') setProblem(null);
        showEdits(`Conformer ${number + 1}`);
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
        if (away) await bringOrbitals();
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
    const { optimization, vibrations, excited, interaction } = result;
    if (input.restore && excited?.states) panel.writeStates(optionsOf(excited));
    // Without an energy there are no boxes to change them: next time, the program finds them
    if (interaction?.error) chosen = null;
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
        shared.add(key);
        if (average) averages.add(averaging.what, average, { input, level: levelOf(input), total: conformers.get().motions && conformers.get().list });
    }
    if (passed.length) view.setMolecule(molecule);
    if (input.restore && result.path?.points && recall(key)?.turned) result.path = turnPath(result.path);
    const status = describeOutcome(result, input, { moved, steps, spent: `${seconds(performance.now() - started)}${recovered ? ' since it went on' : ''}` });
    done = { input, result, task, status, key, when: made ?? new Date() };
    away = false;
    setStatus(...status);
    showResult(input.restore);
    keepConditions();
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

// After those that change what is on the page
for (const id of ['temperature', 'pressure', 'symmetry', 'shares-temperature', 'mean-temperature', 'mean-weights']) $(id).addEventListener('input', keepConditions);
$('turn').addEventListener('click', keepConditions);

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
        checkEdits(false);
    });
}
for (const id of ['charge', 'multiplicity', 'geometry']) $(id).addEventListener('change', () => checkEdits(true));
for (const button of all('[data-task]')) {
    button.addEventListener('click', () => (button.dataset.task === 'conformers' ? search(true) : press(button)));
}
$('again').addEventListener('click', () => start('interaction', { open: 'interaction', visit: true }));
$('stop').addEventListener('click', () => {
    if (!isRunning()) return;
    if (isSearching()) {
        stopSearch();
        endSearch(`Stopped.${done ? KEEPS : ''}`);
        return;
    }
    stopEngine();
    fail(`Stopped.${done ? KEEPS : ''}`);
    offerSaved();
});
$('geometry').addEventListener('keydown', e => {
    if (e.key === 'Enter' && (e.metaKey || e.ctrlKey)) start('energy', { visit: true });
});
// Half a line is no mistake: tell only after a pause, unless this line was wrong already
let pause = 0;
$('geometry').addEventListener('input', e => {
    markExample(null);
    compare();
    showEdits();
    checkEdits(e.inputType === 'insertFromPaste');
    clearTimeout(pause);
    pause = setTimeout(() => checkEdits(true), PAUSE);
});
// Put the input of the results in the panel again, but keep what was in the box for the geometry
$('back').addEventListener('click', () => {
    const { input: its, result: { atoms, excited }, status } = done;
    const [now, text] = [panel.getAtoms(), $('geometry').value];
    asked++;
    setProblem(null);
    markExample(null);
    panel.write({ ...its, atoms });
    if (excited?.states) panel.writeStates(optionsOf(excited));
    if (!result) goBack();
    else view.preview(null);
    updateControls();
    setOriginal(now && sameGeometry(now, atoms) ? null : text, 'Back to the geometry before');
    results.focus();
    compare();
    setStatus(...status);
});
$('restore').addEventListener('click', () => {
    $('geometry').value = original;
    // After looking at a point of a path, the results are still those of the geometry before
    if (isCurrent()) {
        setOriginal(null);
        compare();
        showEdits();
        checkEdits(true);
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

// Is there a calculation to copy, whose results are on the page?
function offerRecord() {
    $('record').disabled = !(done && (result || (isRunning() && !isSearching())));
}

// before: are the results from before?
let label = '';
function labelRecord(before) {
    const text = before ? 'Copy previous' : 'Copy summary';
    if (text === label) return;
    label = text;
    if (!copied) $('record').textContent = label;
}

let copied = 0;                 // a timer, while the button tells that
$('record').addEventListener('click', async () => {
    const program = `Evangelista Lab SCF app ${all('.qc-version')[0].textContent}`;
    try {
        const theirs = conformers.fits({ ...done.input, atoms: done.result.atoms }) ? averages.collect() : [];
        await navigator.clipboard.writeText(writeRecord(done, { conditions: results.getConditions(), averages: theirs, program }));
    } catch {
        $('record').textContent = label;
        setStatus('This browser did not let the page copy the summary. The report under Export… has most of these numbers.', true);
        return;
    }
    $('record').textContent = 'Copied';
    clearTimeout(copied);
    copied = setTimeout(() => {
        copied = 0;
        $('record').textContent = label;
    }, 1500);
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
    hideSaved();
    await forget(saved.id);
});

load(EXAMPLES[0]);
// Again a bit later, as after a crash the browser may still think that a calculation runs
await offerSaved({ results: true });
setTimeout(() => {
    if (saved?.kind !== 'run' && !isRunning()) offerSaved({ results: !$('saved').hidden });
}, 1500);
