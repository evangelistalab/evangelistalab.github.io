// The dialog that saves results as files for other programs, and the buttons that save plots.

import { $, all, el, svg } from './dom.js';
import { numbersOf, withCopy } from './charts.js';
import { levelOf } from './names.js';
import { csv, cube, manyXyz, psi4Input, pyscfInput } from '../core/export.js';
import { pdf } from '../core/pdf.js';
import { report } from '../core/report.js';
import { collectResults, resultsJson } from '../core/results-file.js';

const STYLES = ['fill', 'fill-opacity', 'stroke', 'stroke-width', 'stroke-dasharray', 'stroke-linejoin', 'opacity', 'font-family', 'font-size', 'font-weight', 'text-anchor'];

const PAGE = { width: 640, height: 320, margin: 8 };    // of a plot in a PDF file, in pixels, on any screen
const THINNER = 0.6;                    // lines there than on the page

// Letters and numbers for the name of a file
const plain = text => text.normalize('NFKD').replaceAll('ω', 'w').replace(/[^\w.+-]+/g, '-').replace(/^-+|-+$/g, '');

function save(content, name, type = 'text/plain') {
    const url = URL.createObjectURL(content instanceof Blob ? content : new Blob([content], { type }));
    el('a', { href: url, download: name }).click();
    setTimeout(() => URL.revokeObjectURL(url), 10000);
}

// A plot of the page as a file of its own, with the styles that it has here
function standalone(node) {
    const { width, height } = node.getBoundingClientRect();
    const copy = node.cloneNode(true);
    const [from, to] = [node, copy].map(root => [root, ...root.querySelectorAll('*')]);
    from.forEach((part, k) => {
        const style = getComputedStyle(part);
        to[k].setAttribute('style', STYLES.map(name => `${name}: ${style.getPropertyValue(name)}`).join('; '));
        for (const name of ['class', 'id', 'data-key']) to[k].removeAttribute(name);
    });
    // What is only there to be clicked
    from.forEach((part, k) => part.classList.contains('qc-near') && to[k].remove());
    for (const [name, value] of Object.entries({ xmlns: 'http://www.w3.org/2000/svg', width, height, viewBox: `0 0 ${width} ${height}` })) copy.setAttribute(name, value);
    return new XMLSerializer().serializeToString(copy);
}

// A color of the page as numbers from 0 to 1, or null if there is nothing to see
function colorOf(text) {
    const [r, g, b, alpha = 1] = (text.match(/[\d.]+/g) ?? []).map(Number);
    return b === undefined || !alpha ? null : [r, g, b].map(v => v / 255);
}

// The shapes of a plot, as pdf wants them
function shapesOf(node) {
    const shapes = [];
    for (const part of node.querySelectorAll('line, polyline, circle, rect, text')) {
        const style = getComputedStyle(part);
        const value = name => Number(part.getAttribute(name));
        const look = { fill: colorOf(style.fill), stroke: colorOf(style.stroke), width: THINNER * parseFloat(style.strokeWidth), dash: (style.strokeDasharray.match(/[\d.]+/g) ?? []).map(Number) };
        const [x, y, w, h] = ['x', 'y', 'width', 'height'].map(value);
        if (part.tagName === 'text') shapes.push({ text: part.textContent, x, y, size: parseFloat(style.fontSize), bold: Number(style.fontWeight) >= 600, anchor: style.textAnchor, fill: look.fill });
        else if (part.tagName === 'circle') shapes.push({ ...look, circle: ['cx', 'cy', 'r'].map(value) });
        else if (part.tagName === 'rect') shapes.push({ ...look, points: [[x, y], [x + w, y], [x + w, y + h], [x, y + h]], closed: true });
        else if (part.tagName === 'line') shapes.push({ ...look, fill: null, points: [['x1', 'y1'], ['x2', 'y2']].map(ends => ends.map(value)) });
        else shapes.push({ ...look, points: part.getAttribute('points').split(' ').map(p => p.split(',').map(Number)) });
    }
    return shapes;
}

// What a plot is, such as 'Infrared spectrum'
function titleOf(node) {
    const title = node.getAttribute('aria-label').replace('Calculated ', '').split(' at every ')[0];
    return `${title[0].toUpperCase()}${title.slice(1)}`;
}

async function toPicture(text, { width, height }, scale = 3) {
    const picture = new Image();
    picture.src = URL.createObjectURL(new Blob([text], { type: 'image/svg+xml' }));
    await picture.decode();
    URL.revokeObjectURL(picture.src);
    const canvas = el('canvas', { width: Math.round(scale * width), height: Math.round(scale * height) });
    const context = canvas.getContext('2d');
    context.fillStyle = '#ffffff';
    context.fillRect(0, 0, canvas.width, canvas.height);
    context.drawImage(picture, 0, 0, canvas.width, canvas.height);
    return new Promise(resolve => { canvas.toBlob(resolve, 'image/png'); });
}

// getState() returns { input, result, excited, formula, conformers, conditions }: what an input file is for, the result that belongs to it
// or null, and the conformers or null; getOrigin(plot) has the { formula, level, temperature } of what a plot shows, with null
// if there is no temperature; view is the 3D view, and ask(what) gets a Molden file from the worker
export function createDownloads({ getState, getOrigin, view, ask }) {
    const button = (label, title, act) => {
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
    };
    const section = (name, about, ...buttons) => el('section', {}, el('h3', {}, name), el('div', { className: 'qc-chips' }, ...buttons), el('p', { className: 'qc-small' }, about));

    const nameOf = node => {
        const { formula, level, temperature } = getOrigin(node);
        return `${plain(formula)}_${plain(level)}_${plain(titleOf(node))}${temperature ? `_${temperature}K` : ''}`;
    };
    const savePdf = node => {
        const { formula, level, temperature } = getOrigin(node);
        const title = `${titleOf(node)} of ${formula}, ${level}${temperature ? ` at ${temperature} K` : ''}`;
        save(withCopy(node, PAGE, copy => pdf(shapesOf(copy), { ...PAGE, title })), `${nameOf(node)}.pdf`, 'application/pdf');
    };
    // A button in the corner of each plot
    for (const node of all('.qc-plot')) {
        const figure = el('div', { className: 'qc-figure' });
        const corner = el('button', { type: 'button', className: 'qc-icon qc-pdf', title: 'Download as a PDF file', ariaLabel: 'Download this plot as a PDF file' },
            svg('svg', { viewBox: '0 0 24 24', 'aria-hidden': 'true' }, svg('path', { d: 'M12 3v12M7 10l5 5 5-5M4 20h16' })), 'PDF');
        corner.addEventListener('click', () => numbersOf(node) && savePdf(node));
        node.replaceWith(figure);
        figure.append(node, corner);
    }

    // Plots on the open pane
    const plots = () => all('.qc-pane:not([hidden]) .qc-plot').filter(node => node.getBoundingClientRect().width && numbersOf(node));

    function open() {
        $('export-error').textContent = '';
        let state;
        try {
            state = getState();
        } catch (err) {
            $('export-items').replaceChildren(el('p', { className: 'qc-error' }, err.message));
            $('export').showModal();
            return;
        }
        const { input, result } = state;
        const name = `${plain(state.formula)}_${plain(levelOf(input))}`;
        const wants = { vibrations: Boolean(result?.vibrations?.modes), excited: result?.excited?.states ? input.excited ?? state.excited : null };
        const more = [...(wants.vibrations ? ['vibrations'] : []), ...(wants.excited ? ['excited states'] : [])].join(' and ');
        const fields = view.getFields();
        const sections = [];
        if (result) {
            sections.push(section('Results', 'Energies, geometry, orbital energies, properties, and spectra as lists of lines, all with their units.',
                button('Report (text)', 'To read and print', () => save(report(collectResults(input, result, state), { formula: state.formula, level: levelOf(input) }), `${name}.txt`)),
                button('Results (JSON)', 'For Python and other programs', () => save(resultsJson(input, result, state), `${name}.json`, 'application/json'))));
        }
        sections.push(section('The same calculation in another program', `The energy at this geometry${more ? `, and the ${more},` : ''} with the same method and basis sets. The grids of DFT differ, which changes the last digits.`,
            button('Psi4 input', 'Input file for Psi4', () => save(psi4Input(input, wants), `${name}.dat`)),
            button('PySCF input', 'Python script for PySCF', () => save(pyscfInput(input, wants), `${name}.py`))));
        if (result) {
            sections.push(section('Orbitals', 'Molden files have the geometry, the basis set and all orbitals, for programs such as Jmol, IboView or Multiwfn.',
                button('Molden file', 'Canonical orbitals', async () => save(await ask('canonical'), `${name}.molden`)),
                ...(result.bonding ? [button('Molden file of the bond orbitals', 'Intrinsic bond orbitals', async () => save(await ask('bonding'), `${name}_bonds.molden`))] : [])));
        }
        if (state.conformers) {
            const { list, energies, level } = state.conformers;
            sections.push(section('Conformers', 'All geometries in one file, with their energies, from the lowest one on.', button('Geometries (xyz)', 'A file with several geometries, for programs such as Jmol or VMD', () => {
                save(manyXyz(list.map((c, k) => ({ atoms: c.atoms, about: `${k + 1}: GFN2-xTB ${c.energy.toFixed(8)} Eh${typeof energies?.[k] === 'number' ? `, ${level} ${energies[k].toFixed(8)} Eh` : ''}` }))), `${plain(state.formula)}_conformers.xyz`);
            })));
        }
        const cubes = [];
        if (fields) {
            const { box, caption, potential } = fields;
            const both = fields.fields.length > 1;
            fields.fields.forEach((values, k) => {
                const part = both ? ['hole', 'electron'][k] : '';
                cubes.push(button(`Cube file${part ? ` of the ${part}` : potential ? ' of the density' : ''}`, 'Values on a grid of 64 × 64 × 64 points', () => {
                    save(cube(input.atoms, values, box, plain(`${caption} ${part}`)), `${name}_${plain(part || potential ? part || 'density' : caption.split(' · ')[0])}.cube`);
                }));
            });
            if (potential) {
                // This grid has points at both ends of the box
                const { size, values } = potential;
                const half = box.half.map(h => h * size / (size - 1));
                cubes.push(button('Cube file of the potential', `Values on a grid of ${size} × ${size} × ${size} points`, () => {
                    save(cube(input.atoms, values, { size, half, center: box.center.map((c, q) => c - box.half[q] + half[q]) }, 'Electrostatic potential'), `${name}_potential.cube`);
                }));
            }
        }
        sections.push(section('3D view', fields ? `A picture as the view is now, without a background, or the numbers behind it: ${fields.caption}.` : 'A picture as the view is now, without a background.',
            button('Picture (PNG)', 'As large as on the screen', async () => save(await view.takePicture(), `${name}.png`)), ...cubes));
        for (const node of plots()) {
            const { curve, lines } = numbersOf(node);
            const file = nameOf(node);
            sections.push(section(titleOf(node), 'As it is on the page now, with its range and line width.',
                button('Curve (CSV)', 'A table to open in a spreadsheet', () => save(csv(curve.names, curve.rows), `${file}.csv`, 'text/csv')),
                ...(lines ? [button('Lines (CSV)', 'Positions and strengths without a width', () => save(csv(lines.names, lines.rows), `${file}_lines.csv`, 'text/csv'))] : []),
                button('Document (PDF)', 'Stays sharp at any size', () => savePdf(node)),
                button('Picture (PNG)', 'With a white background', async () => save(await toPicture(standalone(node), node.getBoundingClientRect()), `${file}.png`)),
                button('Drawing (SVG)', 'To edit and enlarge', () => save(standalone(node), `${file}.svg`, 'image/svg+xml'))));
        }
        $('export-items').replaceChildren(...sections);
        $('export').showModal();
    }
    $('save').addEventListener('click', open);
}
