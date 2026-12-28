// An NMR spectrum on the page, with buttons for its elements, and a closer look at each signal.

import { $, el, fixed, plural, superscript } from './dom.js';
import { drawResonances } from './charts.js';
import { ISOTOPES } from '../core/isotopes.js';
import { REFERENCES } from '../core/references.js';
import { signals } from '../core/spectra.js';
import { isDecoupled, splitLines, splits } from '../core/spins.js';

// prefix: of the ids of its parts on the page; highlight(atoms) marks some atoms in the 3D view. show takes
// atoms, their shifts in ppm, null if not known, couplings J[i][j] in Hz or null, and more to say about hydrogen
export function createNMR(prefix, highlight) {
    const part = name => $(`${prefix}${name}`);
    let shown = null;
    let zoomed = null;          // the atoms of a signal, to show only that
    let element = null;

    function draw() {
        const { atoms, shifts, matrix, about } = shown;
        const nameOf = i => `${atoms[i].symbol}${i + 1}`;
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
        const lines = signals(shifts, mine, element === 'H' ? 0.03 : 0.3).map(({ value, atoms: some }) => ({ value, atoms: some, name: some.map(nameOf).join(', '), title: `${some.map(nameOf).join(', ')}: ${fixed(value, 2)} ppm` }));
        const megahertz = Number(part('spectrometer').value);
        for (const id of ['spectrometer-label', 'zoom-note']) part(id).hidden = !matrix;
        const hertz = Math.abs(ISOTOPES.H[1] / ISOTOPES[element][1]) / megahertz;         // in ppm
        const one = matrix && lines.find(l => zoomed?.join() === l.atoms.join());
        const reach = one && Math.max(12, ...one.atoms.map(i => 6 + 0.7 * atoms.reduce((sum, a, j) => sum + (one.atoms.includes(j) || !splits(a) || (a.symbol === 'H' && isDecoupled(element)) ? 0 : Math.abs(matrix[i][j])), 0)));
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
        const [first] = mine;
        const partners = atoms.flatMap((a, j) => (!mine.includes(j) && Math.abs(matrix[first][j]) >= 0.5 && splits(a) && !(a.symbol === 'H' && isDecoupled(element))
            ? [{ j, size: Math.abs(matrix[first][j]) }] : [])).sort((a, b) => b.size - a.size);
        const groups = [];
        for (const { j, size } of partners) {
            const same = groups.find(g => Math.abs(g.size - size) < 0.1);
            if (same) same.atoms.push(j);
            else groups.push({ size, atoms: [j] });
        }
        return `${title}, ${plural(mine.length, 'nucleus', 'nuclei')}. ${groups.length ? `Split by ${groups.map(g => `${g.atoms.map(j => `${atoms[j].symbol}${j + 1}`).join(', ')} (${fixed(g.size, 1)} Hz)`).join(', ')}.` : 'Not split.'}`;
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
