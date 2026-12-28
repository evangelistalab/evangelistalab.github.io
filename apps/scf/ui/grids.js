// The menu of integration grids, with the number of points that each has for the molecule and
// functional of the input.

import { $, svg } from './dom.js';
import { createMenu } from './menu.js';
import { shapeOf } from '../core/grid.js';
import { ELEMENTS } from '../core/elements.js';
import { BOHR } from '../core/units.js';

const LARGEST = 60;             // atoms, to count exactly: that takes the cube of their number
const PAUSE = 300;              // ms without changes before it starts

// Points on circles around an atom, as few as fit in a picture
function drawGrid(circles, most) {
    const picture = svg('svg', { viewBox: '-16 -16 32 32', class: 'qc-dots', 'aria-hidden': 'true' }, svg('circle', { r: 1.8, class: 'qc-nucleus' }));
    for (let k = 1; k <= circles; k++) {
        const points = Math.round(most * Math.min(1, 0.4 + 0.6 * k / circles));
        for (let i = 0; i < points; i++) {
            const [angle, r] = [(i + (k % 2) / 2) * 2 * Math.PI / points, 2 + 12.5 * k / circles];
            picture.append(svg('circle', { cx: (r * Math.cos(angle)).toFixed(2), cy: (r * Math.sin(angle)).toFixed(2), r: 0.8 }));
        }
    }
    return picture;
}

const GRIDS = {
    coarse: { name: 'Coarse', about: 'For a quick look', picture: drawGrid(2, 10) },
    medium: { name: 'Medium', about: 'The usual choice', picture: drawGrid(3, 15) },
    fine: { name: 'Fine', about: 'To check the others', picture: drawGrid(4, 22) },
};
const LEVELS = Object.keys(GRIDS);
const number = k => k.toLocaleString('en-US');
const range = values => [...new Set([Math.min(...values), Math.max(...values)])].map(number).join('–');

// Returns update(atoms, method, exactly): atoms of the input, or null if they are not valid; an
// entry of METHODS; and whether to go on and count exactly. At first there are all points
// around the atoms, and then only those that matter, as in the calculation.
export function createGridMenu({ onOpen }) {
    const menu = createMenu($('grid'), $('grid-button'), $('grids'), GRIDS, { initial: 'medium', onOpen });
    let worker = null;
    let timer = null;
    let known = { key: null, counts: {} };

    function count(atoms, accuracy) {
        worker = new Worker(new URL('../core/grid-worker.js', import.meta.url), { type: 'module' });
        const { counts } = known;
        worker.onmessage = ({ data: { level, count: found } }) => {
            counts[level] = found;
            menu.setNotes({ ...menu.getNotes(), [level]: `${number(found)} points` });
            if (level === LEVELS.at(-1)) stop();
        };
        worker.postMessage({ atoms: atoms.map(({ symbol, x, y, z }) => ({ Z: ELEMENTS.indexOf(symbol) + 1, x: x / BOHR, y: y / BOHR, z: z / BOHR })), levels: LEVELS.filter(level => !counts[level]), accuracy });
    }

    function stop() {
        clearTimeout(timer);
        worker?.terminate();
        worker = timer = null;
    }

    return function update(atoms, { terms, grid: accuracy }, exactly) {
        if (!terms || !atoms) {
            stop();
            known = { key: null, counts: {} };
            menu.setNotes(terms ? {} : Object.fromEntries(LEVELS.map(level => [level, 'not used by HF'])));
            menu.setDetails({});
            return;
        }
        const key = JSON.stringify([atoms, accuracy]);
        if (key !== known.key) {
            stop();
            known = { key, counts: {} };
        }
        const shapes = LEVELS.map(level => [level, atoms.map(a => shapeOf(ELEMENTS.indexOf(a.symbol) + 1, level, accuracy))]);
        menu.setNotes(Object.fromEntries(shapes.map(([level, its]) => [level, known.counts[level] ? `${number(known.counts[level])} points` : `up to ${number(its.reduce((sum, s) => sum + s.points, 0))}`])));
        menu.setDetails(Object.fromEntries(shapes.map(([level, its]) => [level, `${range(its.map(s => s.shells))} shells, up to ${number(Math.max(...its.map(s => s.largest)))} points each`])));
        if (exactly && !worker && !timer && atoms.length <= LARGEST && LEVELS.some(level => !known.counts[level])) {
            timer = setTimeout(() => {
                timer = null;
                count(atoms, accuracy);
            }, PAUSE);
        }
    };
}
