// The dialog that saves results as files for other programs, and the buttons that save plots.

import { $, all, el, svg } from './dom.js';
import { numbersOf } from './charts.js';
import { levelOf } from './names.js';
import { titleOf, toPdf, toPng, toSvg } from './plot-files.js';
import { collectResults, csv, cube, manyXyz, psi4Input, pyscfInput, report, resultsJson } from '../engine/index.js';

// Letters and numbers for the name of a file
const plain = text => text.normalize('NFKD').replaceAll('ω', 'w').replace(/[^\w.+-]+/g, '-').replace(/^-+|-+$/g, '');

function save(content, name, type = 'text/plain') {
    const url = URL.createObjectURL(content instanceof Blob ? content : new Blob([content], { type }));
    el('a', { href: url, download: name }).click();
    setTimeout(() => URL.revokeObjectURL(url), 10000);
}

// A button that makes a file, and tells if that failed
function fileButton(label, title, act) {
    const node = el('button', { type: 'button', className: 'qc-chip', title }, label);
    node.addEventListener('click', async () => {
        try {
            $('export-error').textContent = '';
            await act();
        } catch (err) {
            $('export-error').textContent = err.message;
        }
    });
    return node;
}
const section = (name, about, ...buttons) => el('section', {}, el('h3', {}, name), el('div', { className: 'qc-chips' }, ...buttons), el('p', { className: 'qc-small' }, about));

// getState() returns { input, result, excited, formula, conformers, conditions }: what an input file is for, the result that belongs to it
// or null, and the conformers or null; getOrigin(plot) has the { formula, level, temperature } of what a plot shows, with null
// if there is no temperature; view is the 3D view, and getMolden(bonds) gets a Molden file from the engine
export function createDownloads({ getState, getOrigin, view, getMolden }) {
    // ------------------------------------------------------------ sections of the dialog
    // Each has the state, and the start of the names of its files, and returns the sections that make sense

    function forResults({ input, result, ...state }, name) {
        if (!result) return [];
        return [section('Results', 'Energies, geometry, orbital energies, properties, and spectra as lists of lines, all with their units.',
            fileButton('Report (text)', 'To read and print', () => save(report(collectResults(input, result, state), { formula: state.formula, level: levelOf(input) }), `${name}.txt`)),
            fileButton('Results (JSON)', 'For Python and other programs', () => save(resultsJson(input, result, state), `${name}.json`, 'application/json')))];
    }

    function forPrograms({ input, result, excited }, name) {
        const wants = { vibrations: Boolean(result?.vibrations?.modes), excited: result?.excited?.states ? input.excited ?? excited : null };
        const more = [...(wants.vibrations ? ['vibrations'] : []), ...(wants.excited ? ['excited states'] : [])].join(' and ');
        return [section('The same calculation in another program', `The energy at this geometry${more ? `, and the ${more},` : ''} with the same method and basis sets. The grids of DFT differ, which changes the last digits.`,
            fileButton('Psi4 input', 'Input file for Psi4', () => save(psi4Input(input, wants), `${name}.dat`)),
            fileButton('PySCF input', 'Python script for PySCF', () => save(pyscfInput(input, wants), `${name}.py`)))];
    }

    function forOrbitals({ result }, name) {
        if (!result) return [];
        return [section('Orbitals', 'Molden files have the geometry, the basis set and all orbitals, for programs such as Jmol, IboView or Multiwfn.',
            fileButton('Molden file', 'Canonical orbitals', async () => save(await getMolden(false), `${name}.molden`)),
            ...(result.bonding ? [fileButton('Molden file of the bond orbitals', 'Intrinsic bond orbitals', async () => save(await getMolden(true), `${name}_bonds.molden`))] : []))];
    }

    function forConformers({ conformers, formula }) {
        if (!conformers) return [];
        const { list, energies, level } = conformers;
        const about = (c, k) => `${k + 1}: GFN2-xTB ${c.energy.toFixed(8)} Eh${typeof energies?.[k] === 'number' ? `, ${level} ${energies[k].toFixed(8)} Eh` : ''}`;
        return [section('Conformers', 'All geometries in one file, with their energies, from the lowest one on.',
            fileButton('Geometries (xyz)', 'A file with several geometries, for programs such as Jmol or VMD',
                () => save(manyXyz(list.map((c, k) => ({ atoms: c.atoms, about: about(c, k) }))), `${plain(formula)}_conformers.xyz`)))];
    }

    function forView({ input: { atoms } }, name) {
        const shown = view.getFields();
        return [section('3D view', shown ? `A picture as the view is now, without a background, or the numbers behind it: ${shown.caption}.` : 'A picture as the view is now, without a background.',
            fileButton('Picture (PNG)', 'As large as on the screen', async () => save(await view.takePicture(), `${name}.png`)),
            ...(shown ? cubeButtons(shown, atoms, name) : []))];
    }

    function cubeButtons({ fields, box, caption, potential }, atoms, name) {
        const buttons = fields.map((values, k) => {
            const part = fields.length > 1 ? ['hole', 'electron'][k] : '';
            return fileButton(`Cube file${part ? ` of the ${part}` : potential ? ' of the density' : ''}`, 'Values on a grid of 64 × 64 × 64 points',
                () => save(cube(atoms, values, box, plain(`${caption} ${part}`)), `${name}_${plain(part || (potential ? 'density' : caption.split(' · ')[0]))}.cube`));
        });
        if (!potential) return buttons;
        // This grid has points at both ends of the box
        const { size, values } = potential;
        const half = box.half.map(h => h * size / (size - 1));
        return [...buttons, fileButton('Cube file of the potential', `Values on a grid of ${size} × ${size} × ${size} points`,
            () => save(cube(atoms, values, { size, half, center: box.center.map((c, q) => c - box.half[q] + half[q]) }, 'Electrostatic potential'), `${name}_potential.cube`))];
    }

    // Plots on the open pane
    function forPlots() {
        const plots = all('.qc-pane:not([hidden]) .qc-plot').filter(node => node.getBoundingClientRect().width && numbersOf(node));
        return plots.map(node => {
            const { curve, lines } = numbersOf(node);
            const file = nameOf(node);
            return section(titleOf(node), 'As it is on the page now, with its range and line width.',
                fileButton('Curve (CSV)', 'A table to open in a spreadsheet', () => save(csv(curve.names, curve.rows), `${file}.csv`, 'text/csv')),
                ...(lines ? [fileButton('Lines (CSV)', 'Positions and strengths without a width', () => save(csv(lines.names, lines.rows), `${file}_lines.csv`, 'text/csv'))] : []),
                fileButton('Document (PDF)', 'Stays sharp at any size', () => savePdf(node)),
                fileButton('Picture (PNG)', 'With a white background', async () => save(await toPng(node), `${file}.png`)),
                fileButton('Drawing (SVG)', 'To edit and enlarge', () => save(toSvg(node), `${file}.svg`, 'image/svg+xml')));
        });
    }

    const PARTS = [forResults, forPrograms, forOrbitals, forConformers, forView, forPlots];

    function open() {
        $('export-error').textContent = '';
        let sections;
        try {
            const state = getState();
            const name = `${plain(state.formula)}_${plain(levelOf(state.input))}`;
            sections = PARTS.flatMap(part => part(state, name));
        } catch (err) {
            sections = [el('p', { className: 'qc-error' }, err.message)];
        }
        $('export-items').replaceChildren(...sections);
        $('export').showModal();
    }
    $('save').addEventListener('click', open);

    // ------------------------------------------------------------ plots

    const nameOf = node => {
        const { formula, level, temperature } = getOrigin(node);
        return `${plain(formula)}_${plain(level)}_${plain(titleOf(node))}${temperature ? `_${temperature}K` : ''}`;
    };
    const savePdf = node => {
        const { formula, level, temperature } = getOrigin(node);
        save(toPdf(node, `${titleOf(node)} of ${formula}, ${level}${temperature ? ` at ${temperature} K` : ''}`), `${nameOf(node)}.pdf`, 'application/pdf');
    };
    // A button in the corner of each
    for (const node of all('.qc-plot')) {
        const figure = el('div', { className: 'qc-figure' });
        const corner = el('button', { type: 'button', className: 'qc-icon qc-pdf', title: 'Download as a PDF file', ariaLabel: 'Download this plot as a PDF file' },
            svg('svg', { viewBox: '0 0 24 24', 'aria-hidden': 'true' }, svg('path', { d: 'M12 3v12M7 10l5 5 5-5M4 20h16' })), 'PDF');
        corner.addEventListener('click', () => numbersOf(node) && savePdf(node));
        node.replaceWith(figure);
        figure.append(node, corner);
    }
}
