// The list of conformers, and which of them is in the box for the geometry.

import { $, all, el, fixed, percent, plural } from './dom.js';
import { sameGeometry } from './geometry.js';
import { levelOf } from './names.js';
import { populations } from '../core/conformers.js';
import { Flexible, flat } from '../core/flexible.js';
import { METHODS } from '../core/functionals.js';
import { findBonds } from '../core/structure.js';
import { KJ } from '../core/units.js';

const WORTH = { above: 12, most: 10 };  // kJ/mol, and how many to calculate again with another method

// pick(k) is called for a conformer that the user selects, getTemperature() is in K
export function createConformers({ pick, getTemperature }) {
    // { list, motions, orders, complete, charge, multiplicity, solvent } from searchConformers and its input, with
    // energies, those with another method, or null, level, its name, and shapes, the geometries that belong to them
    // or null for those of the list. Each in the list also has k, its number.
    let found = null;
    let isomer = null;                  // a Flexible, to tell it from others

    const relative = list => {
        const lowest = Math.min(...list.filter(e => e !== null));
        return list.map(e => (e === null ? null : (e - lowest) * KJ));
    };

    // Rows from the lowest energy on, with those of the other method first
    function rows() {
        const { list, energies } = found;
        const first = relative(list.map(c => c.energy));
        const second = energies ? relative(energies) : list.map(() => null);
        const some = energies ? list.map((_, k) => k).filter(k => energies[k] !== null) : list.map((_, k) => k);
        const parts = populations(some.map(k => ({ ways: list[k].ways, energy: energies ? energies[k] : list[k].energy })), getTemperature());
        return list.map((c, k) => ({ k, ways: c.ways, first: first[k], second: second[k], part: some.includes(k) ? parts[some.indexOf(k)] : null }))
            .sort((a, b) => (a.second ?? Infinity) - (b.second ?? Infinity) || a.first - b.first);
    }

    function draw() {
        for (const node of all('[data-with="conformers"]')) node.hidden = !found;
        for (const node of all('[data-without="conformers"]')) node.hidden = Boolean(found);
        if (!found) return;
        const { energies, level, motions, complete, solvent } = found;
        const cells = ({ k, first, second, part, ways }) => [
            String(found.list[k].k + 1), fixed(first, 1), ...(energies ? [second === null ? '–' : fixed(second, 1)] : []), `× ${Number(ways.toFixed(2))}`, part === null ? '–' : part > 0 && part < 0.005 ? '< 1%' : percent(part),
        ];
        $('conformer-list').classList.toggle('qc-compared', Boolean(energies));
        $('conformer-list').replaceChildren(
            el('div', { className: 'qc-row qc-conformer qc-head', ariaHidden: 'true' }, ...['', 'GFN2-xTB', ...(energies ? [level] : []), 'Ways', 'Share'].map(text => el('span', {}, text))),
            ...rows().map(row => {
                const button = el('button', { type: 'button', className: 'qc-row qc-conformer', dataset: { conformer: row.k } }, ...cells(row).map(text => el('span', {}, text)));
                button.style.setProperty('--part', row.part ?? 0);
                button.addEventListener('click', () => pick(row.k));
                button.addEventListener('keydown', e => {
                    const next = { ArrowDown: button.nextElementSibling, ArrowUp: button.previousElementSibling }[e.key];
                    if (next?.dataset.conformer === undefined) return;
                    e.preventDefault();
                    next.focus();
                    next.click();
                });
                return button;
            }));
        const moving = motions && [...(motions.bonds ? [`${plural(motions.bonds, 'bond')} can turn`] : []), ...(motions.rings ? [`${plural(motions.rings, 'ring system')} can change shape`] : [])];
        $('conformers-note').textContent = [
            !moving ? '' : moving.length ? `${moving.join(' and ')}.` : 'No bond can turn and no ring can change its shape, so this is the only conformer.',
            complete ? '' : 'The search ended while it still found new shapes, so there may be more.',
            solvent && !energies ? 'The energies are for the molecule in the solvent.' : '',
        ].filter(Boolean).join(' ');
    }

    // Are there all energies with the method of an input?
    const isKnown = input => Boolean(found.energies) && !found.partial && found.level === levelOf(input);

    draw();
    return {
        get: () => found,
        draw,
        // The geometry of one, with the method of the latest energies if it was optimized with that
        shapeOf: k => found.shapes?.[k] ?? found.list[k].atoms,
        set(value) {
            found = { ...value, list: value.list.map((c, k) => ({ k, ...c })) };
            const { atoms } = found.list[0];
            isomer = new Flexible(atoms, found.orders ?? new Float64Array(atoms.length ** 2).fill(1));
            draw();
        },

        // Are the conformers those of the molecule in an input, with the same configuration?
        fits: ({ atoms, charge, multiplicity, solvent }) => Boolean(found) && charge === found.charge && multiplicity === found.multiplicity && solvent === found.solvent
            && atoms.length === found.list[0].atoms.length && atoms.every((a, i) => a.symbol === found.list[0].atoms[i].symbol) && isomer.isSame(flat(atoms)),

        // Mark the one with these atoms, and return its number or undefined
        mark(atoms) {
            const k = found?.list.findIndex((c, q) => sameGeometry(found.shapes?.[q] ?? c.atoms, atoms)) ?? -1;
            for (const button of all('[data-conformer]')) button.setAttribute('aria-pressed', Number(button.dataset.conformer) === k);
            return k < 0 ? undefined : k;
        },

        // Those worth a calculation with another method, for its input, or [] if there is nothing to compare
        worth(input) {
            if (!found || isKnown(input)) return [];
            const some = found.list.filter(c => (c.energy - found.list[0].energy) * KJ < WORTH.above).slice(0, WORTH.most);
            return some.length > 1 ? some : [];
        },

        // Those to average spectra over, for averageConformers, and if their geometries are optimized with the method
        // of the input. From the energies with that method if they are known
        chosen(input) {
            if (!found) return { list: [], optimized: false };
            const known = isKnown(input);
            const energies = known ? found.energies : found.list.map(c => c.energy);
            const lowest = Math.min(...energies.filter(e => e !== null));
            const list = found.list.map((_, q) => q).filter(q => energies[q] !== null && (energies[q] - lowest) * KJ < WORTH.above)
                .sort((p, q) => energies[p] - energies[q]).slice(0, WORTH.most)
                .map(q => ({ ...found.list[q], atoms: (known && found.shapes?.[q]) || found.list[q].atoms, known: known ? energies[q] : null }));
            return { list, optimized: known && Boolean(found.shapes) };
        },

        // The bonds of the first one with their orders, as numbers for averageConformers
        orders() {
            const { atoms } = found.list[0];
            return findBonds(atoms).map(([i, j]) => [i, j, found.orders ? Number(found.orders[i * atoms.length + j].toFixed(2)) : 1]);
        },

        // Energies of some with their k, and with shapes, { k: atoms }, if they belong to other geometries
        compare(some, energies, input, shapes = null) {
            const of = list => found.list.map(c => list[some.findIndex(s => s.k === c.k)] ?? null);
            found = { ...found, level: levelOf(input), energies: of(energies), partial: energies.length < some.length, shapes: shapes && found.list.map(c => shapes[c.k] ?? null) };
            draw();
        },

        // Something to know about a method that compares conformers, or ''
        warn: ({ method, dispersion }) => (METHODS[method].d3 && !dispersion
            ? `${METHODS[method].name} on its own misses the attraction between parts of a molecule that touch each other. Turn on the dispersion correction under Advanced to compare conformers.` : ''),
    };
}
