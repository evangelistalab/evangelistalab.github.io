// An NMR spectrum on the page, with buttons for its elements, and a closer look at each signal.

import { $, el, fixed, plural, superscript } from './dom.js';
import { drawResonances } from './charts.js';
import { atomName } from './names.js';
import { ISOTOPES, REFERENCES, isDecoupled, signals, splitLines, splits } from '../engine/index.js';

// What splits the signal of some nuclei, by couplings J[i][j] in Hz: groups { size, atoms } with the largest first, where
// size is |J|. As in most spectra, hydrogen only splits lines of itself
const partnersOf = (atoms, mine) => [...atoms.keys()].filter(j => !mine.includes(j) && splits(atoms[j]) && !(atoms[j].symbol === 'H' && isDecoupled(atoms[mine[0]].symbol)));
export function findSplitting(atoms, matrix, mine) {
    const groups = [];
    const partners = partnersOf(atoms, mine).map(j => ({ j, size: Math.abs(matrix[mine[0]][j]) }));
    for (const { j, size } of partners.filter(p => p.size >= 0.5).sort((a, b) => b.size - a.size)) {
        const same = groups.find(g => Math.abs(g.size - size) < 0.1);
        if (same) same.atoms.push(j);
        else groups.push({ size, atoms: [j] });
    }
    return groups;
}

// prefix: of the ids of its parts on the page; highlight(atoms) marks some atoms in the 3D view. show takes
// atoms, their shifts in ppm, null if not known, couplings J[i][j] in Hz or null, and more to say about hydrogen
export function createNMR(prefix, highlight) {
    const part = name => $(`${prefix}${name}`);
    let shown = null;
    let zoomed = null;          // the atoms of a signal, to show only that
    let element = null;

    function draw() {
        const { atoms, shifts, matrix, about } = shown;
        const known = [...new Set(atoms.filter((_, i) => shifts[i] !== null).map(a => a.symbol))].sort((a, b) => ['C', 'H'].indexOf(b) - ['C', 'H'].indexOf(a));
        if (!known.includes(element)) [element = null] = known;
        part('elements').replaceChildren(...known.map(symbol => {
            const button = el('button', { type: 'button', className: 'qc-chip' }, `${superscript(ISOTOPES[symbol][0])}${symbol}`);
            button.setAttribute('aria-pressed', symbol === element);
            button.addEventListener('click', () => {
                [element, zoomed] = [symbol, null];
                draw();
                part('elements').querySelector('[aria-pressed="true"]').focus();
            });
            return button;
        }));
        part('nmr-panel').hidden = !element;
        if (!element) return;
        part('resonances').setAttribute('aria-label', `Calculated ${prefix ? 'average ' : ''}${superscript(ISOTOPES[element][0])}${element} NMR spectrum`);
        const mine = atoms.map((_, i) => i).filter(i => atoms[i].symbol === element);
        const lines = signals(shifts, mine, element === 'H' ? 0.03 : 0.3).map(({ value, atoms: some }) => {
            const name = some.map(i => atomName(atoms, i)).join(', ');
            return { value, atoms: some, name, title: `${name}: ${fixed(value, 2)} ppm` };
        });
        const megahertz = Number(part('spectrometer').value);
        for (const id of ['spectrometer-label', 'zoom-note']) part(id).hidden = !matrix;
        const hertz = Math.abs(ISOTOPES.H[1] / ISOTOPES[element][1]) / megahertz;         // in ppm
        const one = matrix && lines.find(l => zoomed?.join() === l.atoms.join());
        const reach = one && Math.max(12, ...one.atoms.map(i => 6 + 0.7 * partnersOf(atoms, one.atoms).reduce((sum, j) => sum + Math.abs(matrix[i][j]), 0)));
        drawResonances(part('resonances'), lines, matrix ? splitLines(atoms, lines, matrix, megahertz) : lines.map(l => ({ value: l.value, weight: l.atoms.length })), {
            usual: { H: [0, 10], C: [0, 200] }[element], highlight, zoom: one ? { range: [-1, 1].map(s => one.value + s * reach * hertz), width: 0.8 * hertz } : null,
            pick: signal => {
                if (!matrix) return;
                zoomed = signal.atoms;
                draw();
            },
        });
        part('whole').hidden = !one;
        part('zoom-note').textContent = one ? describe(one) : 'Click a signal to see how it is split.';
        const { name, note = '' } = REFERENCES[element];
        part('nmr-note').textContent = `Relative to ${name}, calculated with the same method and basis set.${note} In vacuum${matrix ? '' : ', and without the splitting by couplings between nuclei'}.`
            + (matrix && isDecoupled(element) ? ' As in most spectra, hydrogen is decoupled, so it does not split the lines.' : '')
            + (element === 'H' && about ? ` ${about}` : '');
    }

    // What splits a signal, in words
    function describe({ atoms: mine, title }) {
        const { atoms, matrix } = shown;
        const groups = findSplitting(atoms, matrix, mine);
        return `${title}, ${plural(mine.length, 'nucleus', 'nuclei')}. ${groups.length ? `Split by ${groups.map(g => `${g.atoms.map(j => atomName(atoms, j)).join(', ')} (${fixed(g.size, 1)} Hz)`).join(', ')}.` : 'Not split.'}`;
    }

    part('spectrometer').addEventListener('change', () => shown && draw());
    part('whole').addEventListener('click', () => {
        zoomed = null;
        if (shown) draw();
    });
    return {
        show(value) {
            shown = value;
            draw();
        },
        // Nothing to draw again, and the whole spectrum next time
        clear() {
            [shown, zoomed] = [null, null];
        },
    };
}
