// The input panel: the geometry and the settings, and what their menus tell about them.

import { $, el, plural, signed } from './dom.js';
import { Mistake, findOddComment, formatGeometry, parseGeometry } from './geometry.js';
import { createGridMenu } from './grids.js';
import { createMenu } from './menu.js';
import { formulaOf, levelOf } from './names.js';
import { BASES, ELEMENTS, METHODS, SOLVENTS, countFunctions, loadSet, missingFrom } from '../engine/index.js';

const DECIMALS = 5;             // of geometries from a calculation
const EDGES = [3, 36];          // atomic numbers with 1s electrons below the valence, and in all basis sets

export function createPanel() {
    const counts = { valence: 10, edge: 30 };       // of excited states: X-rays need more, with some for each atom
    const sets = {};                // basis sets that the page knows
    let correction = 'none';        // the dispersion correction, for methods without their own

    // The methods are on the rungs of Jacob's ladder, with the simplest at the bottom
    createMenu($('method'), $('method-button'), $('methods'), METHODS, { groupOf: method => method.rung, initial: 'b3lyp', upward: true });
    const basisMenu = createMenu($('basis'), $('basis-button'), $('bases'), BASES,
        { groupOf: basis => basis.zeta, initial: 'def2-svp', onOpen: () => loadSets(Object.keys(BASES)) });
    const updateGrids = createGridMenu({ onOpen: () => showGrids(true) });
    $('solvent').append(...Object.entries(SOLVENTS).map(([key, { name, epsilon }]) => el('option', { value: key, dataset: { note: `ε = ${epsilon.toFixed(1)}` } }, name)));
    // Without WebGPU there is no choice
    $('gpu').disabled = !navigator.gpu;
    if (!navigator.gpu) $('gpu').value = 'no';

    // ------------------------------------------------------------ the geometry

    // The atoms in the box, or null if something is wrong: the next calculation tells what
    function getAtoms() {
        try {
            return parseGeometry($('geometry').value);
        } catch {
            return null;
        }
    }

    function writeGeometry(atoms) {
        $('geometry').value = formatGeometry(atoms, DECIMALS);
    }

    // Line up the geometry, if it is valid, and leave the cursor on its line. This removes the comment of a file, but not
    // one that may be an atom
    function tidyGeometry() {
        const box = $('geometry');
        if (findOddComment(box.value)) return;
        const atoms = getAtoms();
        const text = atoms ? formatGeometry(atoms) : box.value;
        if (text === box.value) return;
        const below = box.value.slice(box.selectionEnd).trimEnd().split('\n').length - 1;
        box.value = text;
        if (document.activeElement !== box) return;
        const at = text.split('\n').slice(0, below ? -below : undefined).join('\n').length;
        box.setSelectionRange(at, at);
    }

    // ------------------------------------------------------------ the settings

    const getLevel = () => ({ method: $('method').value, dispersion: $('dispersion').value === 'd3', basis: $('basis').value, solvent: $('solvent').value || null });

    // The fields of an input for the engine, in its order, or an error if something is wrong. With excited, those for
    // excited states are not null
    function read({ excited = false } = {}) {
        const [charge, multiplicity] = ['charge', 'multiplicity'].map(id => Number($(id).value));
        const { count } = getStates();
        if (!Number.isInteger(charge)) throw new Mistake('The charge must be a whole number.', 'charge');
        if (!Number.isInteger(multiplicity) || multiplicity < 1) throw new Mistake('The multiplicity must be a whole number, 1 or more.', 'multiplicity');
        if (excited && !(Number.isInteger(count) && count >= 1 && count <= 100)) throw new Mistake('Excited states: enter a whole number from 1 to 100.', 'count');
        return {
            atoms: parseGeometry($('geometry').value), charge, multiplicity, ...getLevel(), grid: $('grid').value, guess: $('guess').value, gpu: $('gpu').value === 'use',
            excited: excited ? getStates() : null,
        };
    }

    // The options of the excited states on the page now, even if they are wrong
    const getStates = () => ({ count: Number($('count').value), spins: $('spins').value, tamm: $('theory').value === 'tamm', edge: $('edge').value || null });

    // What is wrong with the electrons of an input, as a Mistake, or null
    function findMistake({ atoms, charge, multiplicity }) {
        const electrons = atoms.reduce((sum, a) => sum + ELEMENTS.indexOf(a.symbol) + 1, -charge);
        if (electrons < 1) return new Mistake('There are no electrons left: lower the charge.', 'charge');
        const odd = electrons % 2 === 1;
        if ((multiplicity % 2 === 0) === odd && multiplicity <= electrons + 1) return null;
        const choice = electrons === 1 ? '2' : odd ? '2 for one unpaired electron' : electrons === 2 ? '1 or 3' : '1 if all are in pairs, or 3 for two unpaired ones';
        return new Mistake(`${plural(electrons, 'electron')} ${electrons === 1 ? 'needs' : 'need'} an ${odd ? 'even' : 'odd'} multiplicity: ${choice}. Or check the charge.`, 'multiplicity');
    }

    // Show what is wrong with the input, { message, field, line, repair }, next to its field; or that nothing is, with null
    let marked = null;
    let repair = null;
    function mark(problem) {
        marked = problem?.field ?? null;
        for (const id of ['geometry', 'charge', 'multiplicity', 'count']) {
            if (id === marked) $(id).setAttribute('aria-invalid', 'true');
            else $(id).removeAttribute('aria-invalid');
        }
        $('geometry-error').textContent = marked === 'geometry' ? problem.message : '';
        $('electrons-error').textContent = ['charge', 'multiplicity'].includes(marked) ? problem.message : '';
        repair = problem?.repair ?? null;
        $('repair').hidden = !repair;
        $('repair').textContent = repair?.label ?? '';
    }

    // Go to the field with the mistake
    function visit({ field, line }) {
        if (!field) return;
        if (field !== 'count') setOpen(true);
        $(field).focus();
        if (field !== 'geometry' || !Number.isInteger(line)) return;
        const lines = $(field).value.split('\n');
        const from = lines.slice(0, line).join('\n').length + (line ? 1 : 0);
        $(field).setSelectionRange(from, from + lines[line].length);
    }

    // Put an input for the engine in the panel
    function write(input) {
        writeGeometry(input.atoms);
        for (const id of ['charge', 'multiplicity', 'method', 'basis', 'grid', 'guess']) $(id).value = input[id];
        $('solvent').value = input.solvent ?? '';
        if (METHODS[input.method].d3) {
            $('dispersion').disabled = false;
            $('dispersion').value = input.dispersion ? 'd3' : 'none';
        }
        if (input.excited) writeStates(input.excited);
    }

    // Put the options of excited states there
    function writeStates({ edge, count, spins, tamm }) {
        updateEdges();
        [$('edge').value, $('count').value, $('spins').value, $('theory').value] = [edge ?? '', count, spins, tamm ? 'tamm' : 'full'];
    }

    // Show the controls that matter for the method
    function update() {
        const { terms, d3 } = METHODS[$('method').value];
        const dft = Boolean(terms);
        $('grid').disabled = !dft;
        // Some methods have their own: then the menu says so, and later goes back to the last choice
        if (!$('dispersion').disabled) correction = $('dispersion').value === 'd3' ? 'd3' : 'none';
        $('dispersion').disabled = !d3;
        $('dispersion').value = d3 ? correction : 'own';
        updateEdges();
        showBrief();
        // What is not as usual, in case the list is closed
        const special = [
            ...($('dispersion').value === 'd3' ? ['D3(BJ)'] : []), ...($('guess').value === 'sap' ? [] : ['SAD guess']),
            ...(!dft || $('grid').value === 'medium' ? [] : [`${$('grid').value} grid`]), ...(!navigator.gpu || $('gpu').value === 'use' ? [] : ['no GPU']),
        ];
        $('advanced').textContent = special.join(', ') || 'dispersion, guess, grid, GPU';
        showGrids();
        loadSets([$('basis').value]);
        $('spins').disabled = Number($('multiplicity').value) !== 1;
        const [full, tamm] = $('theory').options;
        [full.textContent, tamm.textContent] = dft ? ['Full TDDFT', 'Tamm–Dancoff (TDA)'] : ['Full TDHF', 'CIS'];
    }

    // Offer the 1s electrons of the elements in the geometry
    function updateEdges() {
        const atoms = getAtoms();
        if (!atoms) return;
        const numbers = [...new Set(atoms.map(a => ELEMENTS.indexOf(a.symbol) + 1))].filter(Z => Z >= EDGES[0] && Z <= EDGES[1]).sort((a, b) => a - b);
        const known = numbers.map(Z => ELEMENTS[Z - 1]);
        const { value, options: [valence] } = $('edge');
        $('edge').replaceChildren(valence, ...known.map(symbol => el('option', { value: symbol, dataset: { note: 'X-rays' } }, `${symbol} 1s`)));
        $('edge').value = known.includes(value) ? value : '';
        if (value && !$('edge').value) $('count').value = counts.valence;
    }

    // ------------------------------------------------------------ what the menus tell

    // How many functions each basis set has for this molecule. The files of all sets are only needed when the menu opens.
    async function loadSets(names) {
        await Promise.all(names.map(async name => {
            sets[name] ??= await loadSet(name).catch(() => null);
        }));
        showCounts();
    }

    function showCounts() {
        showGrids();
        const atoms = getAtoms();
        const electrons = atoms?.reduce((sum, a) => sum + ELEMENTS.indexOf(a.symbol) + 1, -Number($('charge').value));
        $('electrons').textContent = Number.isInteger(electrons) && electrons >= 0 ? electrons.toLocaleString('en-US') : '–';
        basisMenu.setNotes(Object.fromEntries(Object.entries(sets).filter(([, set]) => set && atoms).map(([name, set]) => {
            const missing = missingFrom(set, atoms);
            return [name, missing ? `not for ${missing}` : plural(countFunctions(set, atoms), 'function')];
        })));
    }

    // The same for the points of the grids. They are only counted exactly where somebody sees them.
    function showGrids(opening = false) {
        updateGrids(getAtoms(), $('method').value, opening || $('advanced').closest('details').open);
    }

    // ------------------------------------------------------------ on narrow screens

    // The input in a few words
    function showBrief() {
        const atoms = getAtoms();
        $('formula').textContent = atoms ? formulaOf(atoms) : 'Molecule';
        const odd = atoms && findOddComment($('geometry').value);
        $('geometry-note').textContent = odd ? `Reading ${formulaOf(atoms)}, ${plural(atoms.length, 'atom')}: line ${odd} is taken as the comment of the file. If it is an atom, correct the number above it.` : '';
        const [charge, multiplicity] = ['charge', 'multiplicity'].map(id => Number($(id).value));
        const usual = charge === 0 && multiplicity === 1;
        $('level').textContent = `${levelOf(getLevel())}${usual ? '' : `, charge ${signed(charge, 0)}, multiplicity ${multiplicity}`}`;
    }

    function setOpen(open) {
        $('change').closest('.qc-input').classList.toggle('qc-open', open);
        $('change').setAttribute('aria-expanded', open);
        $('change').textContent = open ? 'Done' : 'Change';
    }

    // ------------------------------------------------------------ events

    $('change').addEventListener('click', () => setOpen($('change').ariaExpanded !== 'true'));
    $('advanced').closest('details').addEventListener('toggle', () => showGrids());
    $('geometry').addEventListener('change', tidyGeometry);         // on leaving the box
    $('geometry').addEventListener('input', e => {
        if (e.inputType === 'insertFromPaste') tidyGeometry();
        updateEdges();
        showCounts();
    });
    // As if somebody had written it
    $('repair').addEventListener('click', () => {
        const box = $('geometry');
        box.value = repair.text;
        box.focus();
        for (const type of ['input', 'change']) box.dispatchEvent(new Event(type, { bubbles: true }));
    });
    // The number of states, for each kind of electrons
    const electrons = () => ($('edge').value ? 'edge' : 'valence');
    $('edge').addEventListener('change', () => { $('count').value = counts[electrons()]; });
    $('count').addEventListener('change', () => { counts[electrons()] = $('count').value; });
    $('count').addEventListener('input', () => marked === 'count' && mark(null));

    return { getAtoms, writeGeometry, tidyGeometry, getLevel, getStates, read, write, writeStates, findMistake, mark, visit, update, showBrief, setOpen };
}
