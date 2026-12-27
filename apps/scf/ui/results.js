// The results: a tile for each group of them with the most important number, their tabs, and the
// list of orbitals.

import { $, all, center, duration, el, fixed, isPicked, percent, pickList, plural, scientific, seconds, signed, superscript, wavenumber } from './dom.js';
import { drawConvergence, drawDerivative, drawElectronic, drawFlow, drawPath, drawResonances, drawVibrations } from './charts.js';
import { bondName, electronvolts, flowName, formulaOf, hybridName, keyOf, nanometers, orbitalName, spinName, stateName, transitionNames } from './names.js';
import { describePoint } from './point.js';
import { canCouple } from '../core/couplings.js';
import { METHODS } from '../core/functionals.js';
import { ISOTOPES } from '../core/isotopes.js';
import { REFERENCES } from '../core/references.js';
import { averaged, chemicalShift, hyperfineLines, rotors, signals } from '../core/spectra.js';
import { averagedCouplings, isDecoupled, splitLines, splits } from '../core/spins.js';
import { findAngles, findBonds, findDihedrals, findMolecules, isChiral, massOf, momentsOfInertia, rotationalConstants, symmetryNumber } from '../core/structure.js';
import { EV, G_ELECTRON, KJ, ROTATORY } from '../core/units.js';
import { between, norm } from '../core/vectors.js';
import { crossSection, rateConstant, thermochemistry } from '../core/vibrations.js';

const ATM = 101325;             // Pa
const ROOM = 298.15;            // K
const FINGERPRINT = [600, 1800]; // cm⁻¹, where most vibrations are of many atoms

// Names of the parts of a calculation, for their times
const PARTS = {
    guess: 'starting guess', integrals: 'integrals', grid: 'grid', jk: 'Coulomb and exchange', xc: 'exchange–correlation', nonlocal: 'nonlocal correlation', solvent: 'solvent',
    algebra: 'linear algebra', stability: 'test of the solution', gradient: 'forces', hessian: 'second derivatives', excited: 'excited states', properties: 'properties', magnetic: 'magnetic properties', couplings: 'spin–spin couplings',
    raman: 'Raman scattering', interaction: 'interaction energy', path: 'reaction path',
};

// Results that share a tile, with their tabs, and the tasks that calculate them
const GROUPS = {
    energy: { name: 'Energy', tabs: ['energy', 'convergence'], tasks: ['energy'] },
    structure: { name: 'Structure', tabs: ['structure'], tasks: ['optimize'] },
    conformers: { name: 'Conformers', tabs: ['conformers'], tasks: ['conformers', 'compare'] },
    vibrations: { name: 'Vibrations', tabs: ['vibrations', 'thermo'], tasks: ['vibrations', 'raman'] },
    orbitals: { name: 'Orbitals', tabs: ['electronic', 'bonding'], tasks: [] },
    charges: { name: 'Charges', tabs: ['atoms', 'nuclei'], tasks: [] },
    excited: { name: 'Excited states', tabs: ['excited'], tasks: ['excited'] },
    magnetic: { name: 'NMR', tabs: ['magnetic'], tasks: ['magnetic', 'couplings'] },
    path: { name: 'Reaction', tabs: ['path'], tasks: ['transition', 'path'] },
    interaction: { name: 'Interaction', tabs: ['interaction'], tasks: ['interaction'] },
};
const groupOf = tab => Object.keys(GROUPS).find(key => GROUPS[key].tabs.includes(tab));

// How much exact exchange there is, at short and at long distances if that differs
const share = ({ exx, long }) => (long ? `${Math.round(100 * exx)}–${percent(exx + long)}` : percent(exx));

// show(what) puts something in the 3D view, getPoint() tells which point of a path is there,
// and highlight(atoms) marks some atoms
export function createResults({ show, getPoint, highlight }) {
    let result = null;
    let input = null;
    let atoms = null;           // of the result

    // ------------------------------------------------------------ tiles and tabs

    const tabs = all('.qc-tab');
    const recent = {};          // the last tab of each group
    let done = {};              // tasks with nothing left to calculate
    let busy = false;           // is one running?

    const tiles = Object.fromEntries(Object.entries(GROUPS).map(([key, { name, tabs: [first] }]) => {
        const tile = el('button', { type: 'button', className: 'qc-tile', dataset: { group: key } }, el('strong', {}, name), el('span'));
        tile.addEventListener('click', () => openTab(recent[key] ?? first));
        return [key, tile];
    }));
    $('groups').append(...Object.values(tiles));

    function openTab(name, focus = false) {
        const group = groupOf(name);
        recent[group] = name;
        for (const tab of tabs) {
            const on = tab.dataset.tab === name;
            tab.setAttribute('aria-selected', on);
            tab.tabIndex = on ? 0 : -1;
            tab.hidden = groupOf(tab.dataset.tab) !== group;
            $(`pane-${tab.dataset.tab}`).hidden = !on;
            if (on && focus) tab.focus({ preventScroll: true });
        }
        for (const [key, tile] of Object.entries(tiles)) tile.setAttribute('aria-pressed', key === group);
        center($('groups'), tiles[group]);
        showActions();
    }
    for (const tab of tabs) {
        tab.addEventListener('click', () => openTab(tab.dataset.tab));
        tab.addEventListener('keydown', e => {
            const step = { ArrowRight: 1, ArrowLeft: -1 }[e.key];
            const { tabs: mine } = GROUPS[groupOf(tab.dataset.tab)];
            if (step) openTab(mine[(mine.indexOf(tab.dataset.tab) + step + mine.length) % mine.length], true);
        });
    }

    // What the tiles say: by group, [text, kind], for the results that there are. The kind is
    // done, or warning if something is not as it should be.
    let values = {};

    // The conformers do not go with the other results: [text, kind] for their tile or null, and how many are
    // worth a calculation with the method of the input
    let shapes = { value: null, worth: 0 };

    // current: do the results belong to the input? running: the task that runs now, or null
    function setState({ current, running = null }) {
        if (!running && !result) values = {};
        const own = { conformers: shapes.value };
        for (const [key, tile] of Object.entries(tiles)) {
            const [text, kind] = own[key] ?? values[key] ?? ['Not calculated', 'none'];
            const mine = GROUPS[key].tasks.includes(running);
            const old = kind !== 'none' && !current && !running && !own[key];
            tile.lastChild.textContent = mine ? 'Calculating…' : old ? 'Out of date' : text;
            tile.dataset.kind = mine ? 'busy' : old ? 'old' : kind;
        }
        // Offer to calculate what is missing or out of date
        const has = Object.fromEntries(Object.keys(GROUPS).map(key => [key, current && Boolean(values[key])]));
        const top = current && describePoint(result, input).kind === 'transition';
        done = {
            ...has,
            energy: has.energy && result.converged && !result.stability?.own.downhill,
            optimize: current && !['slope', 'unknown'].includes(describePoint(result, input).kind),
            magnetic: current && Boolean(result.magnetic?.shieldings || result.magnetic?.g),       // more than what comes with the energy
            couplings: !current || !canSplit() || Boolean(result.magnetic?.couplings?.list),
            transition: top, path: current && Boolean(result.path?.points),
            conformers: Boolean(shapes.value), compare: shapes.worth < 2,
        };
        busy = Boolean(running);
        $('follow').classList.toggle('qc-second', !top);
        showActions();
    }

    function showActions() {
        const group = Object.keys(tiles).find(key => tiles[key].getAttribute('aria-pressed') === 'true');
        for (const button of all('[data-for]')) {
            const { dataset: { task } } = button;
            button.hidden = busy || !button.dataset.for.split(' ').includes(group) || Boolean(done[task]);
        }
    }

    // Are there shieldings, so that couplings are next, and at least two nuclei for them?
    const canSplit = () => Boolean(result.magnetic?.shieldings) && atoms.filter((a, i) => result.magnetic.shieldings[i] && canCouple(a)).length > 1;

    // ------------------------------------------------------------ tables

    const atomName = i => `${atoms[i].symbol}${i + 1}`;
    const names = list => list.map(atomName).join('–');

    // rows: [label, value or values, { strong, atoms }]. Rows with atoms show them in
    // the 3D view.
    function fillTable(id, rows, whenEmpty) {
        if (!rows.length && whenEmpty) rows = [[whenEmpty, '']];
        $(id).replaceChildren(...rows.map(([label, values, { strong = false, atoms: some } = {}]) => {
            const tr = el('tr', { className: strong ? 'qc-total' : '' }, el('th', { scope: 'row' }, label), ...[values].flat().map(v => el('td', {}, v instanceof Node ? v : String(v))));
            if (some) {
                tr.classList.add('qc-points');
                tr.tabIndex = 0;
                for (const type of ['mouseenter', 'focus']) tr.addEventListener(type, () => highlight(some));
                for (const type of ['mouseleave', 'blur']) tr.addEventListener(type, () => highlight([]));
            }
            return tr;
        }));
    }

    function showEnergy() {
        const { energy } = result;
        const method = METHODS[input.method];
        fillTable('energies', [
            ['Total energy', `${fixed(energy.total, 6)} Eh`, { strong: true }],
            ['', `${fixed(energy.total * EV, 3)} eV`],
            ['Nuclear repulsion', fixed(energy.nuclear, 6)],
            ['Kinetic', fixed(energy.kinetic, 6)],
            ['Electron–nucleus attraction', fixed(energy.attraction, 6)],
            ['Electron–electron Coulomb', fixed(energy.coulomb, 6)],
            ...(method.exx ? [[method.terms ? `Exact exchange (${share(method)})` : 'Exchange', fixed(energy.exchange, 6)]] : []),
            ...(method.terms ? [['Exchange–correlation functional', fixed(energy.xc, 6)]] : []),
            ...(method.vv10 ? [['Nonlocal correlation (VV10)', fixed(energy.nonlocal, 6)]] : []),
            ...(energy.dispersion !== undefined ? [[`Dispersion correction ${method.d2 ? 'of the method' : 'D3(BJ)'}`, fixed(energy.dispersion, 6)]] : []),
            ...(energy.solvent !== undefined ? [['Polarization of the solvent', fixed(energy.solvent, 6)]] : []),
            ...(result.solvation !== undefined ? [['Solvation energy', result.solvation.error ? 'Not converged' : `${fixed(result.solvation * KJ, 1)} kJ/mol`]] : []),
            // The inner electrons are missing from the energies with core potentials, and the virial
            // theorem is for a molecule on its own
            ...(result.core || energy.solvent !== undefined ? [] : [['Virial ratio −V/T', fixed(1 - (energy.total - (energy.dispersion ?? 0)) / energy.kinetic, 4)]]),
        ]);
    }

    function showStructure(bonds) {
        fillTable('bonds', bonds.map(([i, j, d]) => [names([i, j]), fixed(d, 3), { atoms: [i, j] }]), 'None');
        fillTable('angles', findAngles(atoms, bonds).map(([i, j, k, angle]) => [names([i, j, k]), `${fixed(angle, 1)}°`, { atoms: [i, j, k] }]), 'None');
        fillTable('dihedrals', findDihedrals(atoms, bonds).map(([i, j, k, l, angle]) => [names([i, j, k, l]), `${fixed(angle, 1)}°`, { atoms: [i, j, k, l] }]), 'None');
        const constants = rotationalConstants(atoms);
        fillTable('rotation', [
            ['Formula', formulaOf(atoms)],
            ['Mass', `${fixed(atoms.reduce((sum, a) => sum + massOf(a.symbol), 0), 3)} u`],
            ...(atoms.length < 2 ? [] : [
                // The two constants of a linear molecule are the same
                ...(constants.length === 3 ? constants : constants.slice(0, 1)).map((c, k, { length }) => [`Constant ${length === 3 ? 'ABC'[k] : 'B'}`, `${fixed(c, 3)} GHz`]),
                ...momentsOfInertia(atoms).map((I, k) => [`Moment of inertia ${k + 1}`, `${fixed(I, 3)} u Å²`]),
                ['Symmetry number', symmetryNumber(atoms)],
            ]),
        ]);
    }

    function showAtoms() {
        const { bonding } = result;
        const { charges, spin, bonds } = result.properties;
        const { mulliken, lowdin, hirshfeld, potential } = charges;
        fillTable('charges', atoms.map((_, i) => [atomName(i), [...[mulliken, lowdin, hirshfeld].map(q => signed(q[i], 3)), potential ? signed(potential[i], 2) : '–', bonding ? signed(bonding.charges[i], 3) : '–'], { atoms: [i] }]));
        fillTable('orders', bonds.map(([i, j, ...orders]) => [names([i, j]), orders.map(x => fixed(x, 2)), { atoms: [i, j] }]), 'None');
        $('spins-panel').hidden = !spin;
        if (spin) fillTable('spin-populations', atoms.map((_, i) => [atomName(i), [spin.mulliken, spin.hirshfeld, ...(bonding ? [bonding.spins] : [])].map(x => signed(x[i], 3)), { atoms: [i] }]));
    }

    function showNuclei() {
        fillTable('nuclei', result.properties.nuclei.map((nucleus, i) => {
            if (!nucleus) return [atomName(i), ['–', '–', '–', '–'], { atoms: [i] }];
            const { density, potential, quadrupole: q } = nucleus;
            return [atomName(i), [fixed(density, 3), fixed(potential, 4), q ? `${superscript(q.mass)}${atoms[i].symbol}: ${fixed(q.coupling, 3)}` : '–', q && q.asymmetry !== null ? fixed(q.asymmetry, 3) : '–'], { atoms: [i] }];
        }));
    }

    // Highest occupied and lowest empty orbital of either spin, in Eh; null if none
    function frontier() {
        const homo = Math.max(...result.orbitals.map(({ eps, no }) => (no ? eps[no - 1] : -Infinity)));
        const lumo = Math.min(...result.orbitals.map(({ eps, no }) => eps[no] ?? Infinity));
        return { homo, lumo: Number.isFinite(lumo) ? lumo : null, gap: Number.isFinite(lumo) ? `${electronvolts(lumo - homo)} eV` : null };
    }

    function showElectronic() {
        const { dipole, quadrupole, extent, s2 } = result.properties;
        const { homo, lumo, gap } = frontier();
        const chi = -(homo + lumo) / 2;
        fillTable('frontier', [
            ['HOMO energy', `${electronvolts(homo)} eV`],
            ...(gap ? [['LUMO energy', `${electronvolts(lumo)} eV`], ['HOMO–LUMO gap', gap, { strong: true }],
                ['Electronegativity', `${electronvolts(chi)} eV`], ['Electrophilicity', `${electronvolts(chi ** 2 / 2 / (lumo - homo))} eV`]] : []),
        ]);
        const mixed = [1, 2, 5].map(k => quadrupole[k]);
        fillTable('moments', [
            ...(input.charge ? [['Dipole moment', 'depends on the origin for an ion']]
                : [['Dipole moment', `${fixed(Math.hypot(...dipole), 3)} D`, { strong: true }], ['x, y, z', dipole.map(v => fixed(v, 3)).join(', ')]]),
            ...(atoms.length > 1 ? [['Quadrupole (D Å) xx, yy, zz', [0, 4, 8].map(k => fixed(quadrupole[k], 2)).join(', ')],
                ...(mixed.some(q => Math.abs(q) > 0.005) ? [['xy, xz, yz', mixed.map(q => fixed(q, 2)).join(', ')]] : [])] : []),
            ['Extent ⟨r²⟩', `${fixed(extent, 2)} bohr²`],
        ]);
        const alpha = result.vibrations?.polarizability;
        if (alpha) {
            const [a, b, c] = alpha.principal;
            fillTable('polarizability', [
                ['Mean', fixed((a + b + c) / 3, 2), { strong: true }],
                ['Anisotropy', fixed(Math.sqrt(((a - b) ** 2 + (b - c) ** 2 + (c - a) ** 2) / 2), 2)],
                ['Principal values', [a, b, c].map(v => fixed(v, 2)).join(', ')],
                ['xx, yy, zz', [0, 4, 8].map(k => fixed(alpha.tensor[k], 2)).join(', ')],
            ]);
        }
        $('spin-panel').hidden = s2 === null;
        const sz = (result.nAlpha - result.nBeta) / 2;
        if (s2 !== null) fillTable('spin-state', [['⟨S²⟩', fixed(s2, 4)], ['⟨S²⟩ of a pure spin state', fixed(sz * (sz + 1), 4)]]);
    }

    // Bonds first, then lone pairs and cores, and the highest energies first in each
    function showBonding() {
        const { bonding, restricted } = result;
        $('no-bonding').hidden = Boolean(bonding);
        $('bonding-lists').hidden = !bonding;
        if (!bonding) return;
        const order = ['bond', 'lone', 'core'];
        const pick = key => {
            const [, spin, local] = key.split('-').map(Number);
            if (result) show({ local, spin });
        };
        $('bonding-lists').replaceChildren(...bonding.orbitals.map((list, spin) => {
            const rows = list.map((o, k) => ({ ...o, k })).sort((a, b) => order.indexOf(a.kind) - order.indexOf(b.kind) || b.energy - a.energy).map(o => {
                const parts = o.atoms.map(part => `${atomName(part.atom)}\u00a0${percent(part.share)}\u00a0${hybridName(part)}`);
                return { key: keyOf({ local: o.k, spin }), className: 'qc-row qc-local', title: parts.join('\n'), cells: [bondName(o, atoms), fixed(o.energy, 3), parts.join(', ')] };
            });
            return el('div', {}, ...(restricted ? [] : [el('h3', {}, spin === 0 ? 'α (↑) electrons' : 'β (↓) electrons')]),
                el('div', { className: 'qc-row qc-local qc-head', ariaHidden: 'true' }, el('span', {}, 'Orbital'), el('span', {}, 'Energy (Eh)'), el('span', {}, 'Made of')),
                ...pickList(rows, pick));
        }));
    }

    // ------------------------------------------------------------ magnetic properties

    let zoomed = null;          // the atoms of a signal of the NMR spectrum, to show only that
    let element = null;         // whose NMR spectrum is on the page
    let lines = [];             // of the EPR spectrum

    function showMagnetic(bonds) {
        const open = !result.restricted;
        $('nmr').hidden = open;
        $('epr').hidden = !open;
        const { magnetic } = result;
        if (open) showHyperfine(bonds);
        if (magnetic?.shieldings) showShifts(bonds);
        if (magnetic?.g) {
            const { g, shift } = magnetic;
            fillTable('g', [['Mean', fixed(G_ELECTRON + shift, 5), { strong: true }], ['Principal values', g.map(x => fixed(x, 5)).join(', ')], ['Free electron', fixed(G_ELECTRON, 5)]]);
        }
    }

    function showShifts(bonds) {
        const { shieldings, rings } = result.magnetic;
        const shifts = shieldings.map((s, i) => s && chemicalShift(atoms[i].symbol, s.isotropic, input));
        fillTable('shifts', shieldings.map((s, i) => [atomName(i), s ? [shifts[i] === null ? '–' : fixed(shifts[i], atoms[i].symbol === 'H' ? 2 : 1), fixed(s.isotropic, 2), fixed(s.anisotropy, 1)]
            : ['–', '–', '–'], { atoms: [i] }]));
        $('rings-panel').hidden = !rings.length;
        fillTable('rings', rings.map(({ atoms: ring, center: inside, above, along }) => [names(ring), [inside, above, along].map(x => fixed(x, 1)), { atoms: ring }]));

        const known = [...new Set(atoms.filter((_, i) => shifts[i] !== null).map(a => a.symbol))].sort((a, b) => ['C', 'H'].indexOf(b) - ['C', 'H'].indexOf(a));
        if (!known.includes(element)) [element = null] = known;
        const averages = averaged(shifts, rotors(atoms, bonds));
        showCouplings(bonds);
        const drawElement = () => {
            $('elements').replaceChildren(...known.map(symbol => {
                const button = el('button', { type: 'button', className: 'qc-chip' }, `${superscript(ISOTOPES[symbol][0])}${symbol}`);
                button.setAttribute('aria-pressed', symbol === element);
                button.addEventListener('click', () => {
                    [element, zoomed] = [symbol, null];
                    drawElement();
                    $('elements').querySelector('[aria-pressed="true"]').focus();
                });
                return button;
            }));
            $('nmr-panel').hidden = !element;
            if (!element) return;
            const mine = atoms.map((_, i) => i).filter(i => atoms[i].symbol === element);
            const lines = signals(averages, mine, element === 'H' ? 0.03 : 0.3).map(({ value, atoms: some }) => ({ value, atoms: some, name: some.map(atomName).join(', '), title: `${some.map(atomName).join(', ')}: ${fixed(value, 2)} ppm` }));
            const matrix = couplingMatrix(rotors(atoms, bonds));
            const megahertz = Number($('spectrometer').value);
            for (const id of ['spectrometer-label', 'zoom-note']) $(id).hidden = !matrix;
            const hertz = Math.abs(ISOTOPES.H[1] / ISOTOPES[element][1]) / megahertz;         // in ppm
            const one = matrix && lines.find(l => zoomed?.join() === l.atoms.join());
            const reach = one && Math.max(12, ...one.atoms.map(i => 6 + 0.7 * atoms.reduce((sum, a, j) => sum + (one.atoms.includes(j) || !splits(a) || (a.symbol === 'H' && isDecoupled(element)) ? 0 : Math.abs(matrix[i][j])), 0)));
            drawResonances($('resonances'), lines, matrix ? splitLines(atoms, lines, matrix, megahertz) : lines.map(l => ({ value: l.value, weight: l.atoms.length })), {
                usual: { H: [0, 10], C: [0, 200] }[element], highlight, zoom: one ? { range: [-1, 1].map(s => one.value + s * reach * hertz), width: 0.8 * hertz } : null,
                pick: signal => {
                    if (!matrix) return;
                    zoomed = signal.atoms;
                    drawElement();
                },
            });
            $('whole').hidden = !one;
            $('zoom-note').textContent = one ? describeSignal(one, matrix) : 'Click a signal to see how it is split.';
            const { name, note = '' } = REFERENCES[element];
            $('nmr-note').textContent = `Relative to ${name}, calculated with the same method and basis set.${note} In vacuum${matrix ? '' : ', and without the splitting by couplings between nuclei'}.`
                + (matrix && isDecoupled(element) ? ' As in most spectra, hydrogen is decoupled, so it does not split the lines.' : '')
                + (rotors(atoms, bonds).length && element === 'H' ? ' Hydrogens that turn quickly, as in methyl groups, are averaged.' : '');
        };
        redrawNMR = drawElement;
        drawElement();
    }

    let redrawNMR = () => {};
    $('spectrometer').addEventListener('change', () => result?.magnetic?.shieldings && redrawNMR());
    $('whole').addEventListener('click', () => {
        zoomed = null;
        if (result?.magnetic?.shieldings) redrawNMR();
    });

    // J between all atoms, with those of groups that turn averaged; null if not calculated
    function couplingMatrix(groups) {
        const list = result.magnetic.couplings?.list;
        if (!list) return null;
        const J = atoms.map(() => atoms.map(() => 0));
        for (const { atoms: [i, j], J: value } of list) J[i][j] = J[j][i] = value;
        return averagedCouplings(J, groups);
    }

    // What splits a signal, in words
    function describeSignal({ value, atoms: mine, title }, J) {
        const [first] = mine;
        const partners = atoms.flatMap((a, j) => (!mine.includes(j) && Math.abs(J[first][j]) >= 0.5 && splits(a) && !(a.symbol === 'H' && isDecoupled(element))
            ? [{ j, size: Math.abs(J[first][j]) }] : [])).sort((a, b) => b.size - a.size);
        const groups = [];
        for (const { j, size } of partners) {
            const same = groups.find(g => Math.abs(g.size - size) < 0.1);
            if (same) same.atoms.push(j);
            else groups.push({ size, atoms: [j] });
        }
        return `${title}, ${plural(mine.length, 'nucleus', 'nuclei')}. ${groups.length ? `Split by ${groups.map(g => `${g.atoms.map(atomName).join(', ')} (${fixed(g.size, 1)} Hz)`).join(', ')}.` : 'Not split.'}`;
    }

    // Pairs of nuclei, from those with the fewest bonds in between
    function showCouplings(bonds) {
        const { couplings } = result.magnetic;
        $('couplings-panel').hidden = !couplings?.list;
        $('couplings-error').textContent = couplings?.error ?? '';
        if (!couplings?.list) return;
        const next = atoms.map((_, i) => bonds.filter(b => b[0] === i || b[1] === i).map(b => (b[0] === i ? b[1] : b[0])));
        const distance = (from, to) => {
            let front = [from];
            const seen = new Set(front);
            for (let d = 0; front.length; d++) {
                if (front.includes(to)) return d;
                front = [...new Set(front.flatMap(i => next[i]))].filter(i => !seen.has(i));
                for (const i of front) seen.add(i);
            }
            return Infinity;
        };
        const rows = couplings.list.map(c => ({ ...c, far: distance(...c.atoms) })).filter(c => Math.abs(c.J) >= 0.05).sort((a, b) => a.far - b.far || Math.abs(b.J) - Math.abs(a.J));
        const isotope = i => `${superscript(ISOTOPES[atoms[i].symbol][0])}${atomName(i)}`;
        fillTable('couplings', rows.map(({ atoms: [i, j], J, parts, far }) => [`${Number.isFinite(far) ? superscript(far) : ''}J ${isotope(i)}–${isotope(j)}`,
            [J, parts.fc, parts.sd, parts.pso, parts.dso].map(x => fixed(x, 1)), { atoms: [i, j] }]), 'None above 0.05 Hz');
    }

    function showHyperfine(bonds) {
        const couplings = result.properties.nuclei.map(nucleus => nucleus?.hyperfine ?? null);
        fillTable('hyperfine', couplings.map((c, i) => [atomName(i), c ? [`${superscript(c.mass)}${atoms[i].symbol}: ${fixed(c.isotropic, 1)}`, [...c.dipolar].sort((a, b) => a - b).map(x => fixed(x, 1)).join(', ')] : ['–', '–'], { atoms: [i] }]));
        lines = hyperfineLines(atoms, averaged(couplings.map(c => c?.isotropic ?? null), rotors(atoms, bonds)), G_ELECTRON + (result.magnetic?.shift ?? 0));
        drawEPR();
    }

    function drawEPR() {
        const width = 10 ** Number($('epr-width').value);
        $('epr-width-value').textContent = `${width.toFixed(2)} mT`;
        if (lines.length) drawDerivative($('epr-spectrum'), lines, width);
    }
    $('epr-width').addEventListener('input', drawEPR);

    // ------------------------------------------------------------ excited states

    // Of a pair of buttons, one is pressed
    const isPressed = id => $(id).getAttribute('aria-pressed') === 'true';
    function choose(ids, action) {
        for (const id of ids) {
            $(id).addEventListener('click', () => {
                for (const other of ids) $(other).setAttribute('aria-pressed', other === id);
                action();
            });
        }
    }

    const pickState = key => result && show({ state: Number(key.split('-')[1]), pair: 0 });

    function showExcited() {
        const { states, unstable, tamm, edge } = result.excited;
        const dichroism = !edge && isPressed('spectrum-cd');
        const restricted = result.restricted;
        $('excited-warning').textContent = [
            ...unstable.map(kind => `The ground state is not stable towards ${kind ? `${kind} ` : ''}excitations, so they have no meaningful energy.${tamm ? '' : ` Try ${input.method === 'hf' ? 'CIS' : 'the Tamm–Dancoff approximation'}.`}`),
            ...(!restricted && states.some(s => s.energy * EV < 0.1) ? ['Another state has nearly the same energy as the ground state, so these energies are only a rough guide.'] : []),
        ].join(' ');
        const triplets = states.some(s => s.spin === 'triplet');
        $('strength').textContent = dichroism ? 'R' : 'f';
        $('strength').title = dichroism ? 'Rotatory strength (10⁻⁴⁰ esu² cm²)' : 'Oscillator strength';
        $('pane-excited').classList.toggle('qc-edge', Boolean(edge));
        $('states').replaceChildren(...pickList(states.map((state, k) => {
            const transitions = transitionNames(state, result);
            return {
                key: `state-${k}`, className: 'qc-row qc-state', title: transitions.map(t => `${t.name}: ${percent(t.weight)}`).join('\n'),
                cells: [stateName(result.excited, k), electronvolts(state.energy), nanometers(state.energy),
                    state.spin === 'triplet' ? '–' : dichroism ? signed(state.rotation * ROTATORY, 1) : fixed(state.strength, edge ? 4 : 3), transitions[0]?.name ?? 'many'],
            };
        }), pickState));
        if (!states.length && !unstable.length) $('states').textContent = 'There are no empty orbitals to excite electrons to in this basis set.';
        $('triplets').hidden = !triplets;
        drawSpectrum();
    }

    function drawSpectrum() {
        const { states, edge } = result?.excited ?? {};
        if (!states) return;
        const dichroism = !edge && isPressed('spectrum-cd');
        const lines = states.map((s, k) => ({
            energy: s.energy, strength: dichroism ? 8 / 3 * s.energy * s.rotation : s.strength, key: `state-${k}`, spin: s.spin,
            title: `${stateName(result.excited, k)}: ${electronvolts(s.energy)} eV, ${nanometers(s.energy)} nm, ${dichroism ? `R = ${signed(s.rotation * ROTATORY, 1)}` : `f = ${fixed(s.strength, edge ? 4 : 3)}`}`,
        })).filter(l => l.spin !== 'triplet');
        $('spectrum-panel').hidden = !lines.length;
        if (!lines.length) return;
        const nothing = dichroism && !isChiral(atoms);
        $('not-chiral').hidden = !nothing;
        $('spectrum-plot').hidden = nothing;
        $('about-cd').hidden = !dichroism;
        for (const id of ['spectrum-kinds', 'units']) $(id).hidden = Boolean(edge);
        for (const id of ['shift-label', 'about-edge']) $(id).hidden = !edge;
        if (edge) {
            $('about-edge').textContent = `X-ray absorption by the 1s electrons of ${edge} (K-edge). The energies are off by many eV, but by about the same for all peaks: `
                + 'enter a shift to compare them with a measured spectrum.';
        }
        if (nothing) return;
        $('spectrum').setAttribute('aria-label', `Calculated ${dichroism ? 'circular dichroism' : edge ? 'X-ray absorption' : 'absorption'} spectrum`);
        const unit = !edge && isPressed('unit-nm') ? 'nm' : 'eV';
        const width = Number($('width').value);
        $('width-value').textContent = `${width.toFixed(2)} eV`;
        drawElectronic($('spectrum'), lines, { unit, width, dichroism, end: Math.max(...lines.map(l => l.energy)), edge: Boolean(edge), shift: edge ? Number($('shift').value) || 0 : 0 }, pickState);
    }
    for (const id of ['width', 'shift']) $(id).addEventListener('input', drawSpectrum);
    choose(['unit-nm', 'unit-ev'], drawSpectrum);
    choose(['spectrum-uv', 'spectrum-cd'], () => result?.excited?.states && showExcited());

    // ------------------------------------------------------------ vibrations

    const pickMode = key => result && show({ mode: Number(key.split('-')[1]) });

    function showVibrations() {
        const { modes } = result.vibrations;
        const dichroism = isPressed('infrared-cd');
        const raman = isPressed('infrared-raman');
        const imaginary = modes.filter(m => m.frequency < 0).length;
        const { kind } = describePoint(result, input);
        $('modes-warning').textContent = kind === 'slope' ? 'The forces do not vanish at this geometry. Optimize it first for meaningful frequencies.'
            : kind === 'saddle' ? `${plural(imaginary, 'imaginary frequency', 'imaginary frequencies')}: the energy can still go down along those modes.` : '';
        $('mode-strength').textContent = dichroism ? 'R' : raman ? 'Raman, Å⁴/u' : 'IR, km/mol';
        $('mode-strength').title = dichroism ? 'Rotatory strength (10⁻⁴⁴ esu² cm²)' : raman ? 'Raman activity' : 'Intensity of the infrared absorption';
        $('mode-ratio').hidden = !raman;
        $('pane-vibrations').classList.toggle('qc-raman', raman);
        $('modes').replaceChildren(...pickList(modes.map((mode, k) => ({
            key: `mode-${k}`, className: 'qc-row qc-mode', cells: [k + 1, wavenumber(mode.frequency), ...(raman
                ? (mode.scattering ? [fixed(mode.scattering.activity, 1), mode.scattering.activity > 0.05 ? fixed(mode.scattering.depolarization, 2) : '–'] : ['–', '–'])
                : [dichroism ? signed(mode.rotation ?? 0, 1) : fixed(mode.intensity, 1)])],
        })), pickMode));
        if (!modes.length) $('modes').textContent = 'An atom has no vibrations.';
        drawModes();
        $('symmetry').value = symmetryNumber(atoms);
        showThermochemistry();
    }

    function drawModes() {
        const modes = result?.vibrations?.modes;
        if (!modes) return;
        const [dichroism, raman] = [isPressed('infrared-cd'), isPressed('infrared-raman')];
        const missing = raman && modes.length > 0 && !modes[0].scattering;
        $('no-raman').hidden = !missing;
        $('raman-error').textContent = result.vibrations.raman?.error ?? '';
        const laser = Number($('laser').value);
        // The strength of a line, and what to say about it
        const describe = m => {
            if (dichroism) return [m.rotation, `R = ${signed(m.rotation ?? 0, 1)}`];
            if (!raman) return [m.intensity, `${fixed(m.intensity, 1)} km/mol`];
            const { activity } = m.scattering;
            return [crossSection(m.frequency, activity, laser, ROOM), `${fixed(activity, 1)} Å⁴/u`];
        };
        const lines = missing ? [] : modes.map((m, k) => ({ m, k })).filter(({ m }) => m.frequency > 0).map(({ m, k }) => {
            const [strength, about] = describe(m);
            return { at: m.frequency, strength, key: `mode-${k}`, title: `Mode ${k + 1}: ${fixed(m.frequency, 1)} cm⁻¹, ${about}` };
        });
        // Rotatory strengths are only there if the molecule is chiral
        const nothing = dichroism && !modes.some(m => m.rotation !== null);
        $('modes-not-chiral').hidden = !nothing;
        $('infrared-plot').hidden = nothing || missing;
        $('about-vcd').hidden = !dichroism;
        for (const id of ['about-raman', 'laser-label']) $(id).hidden = !raman;
        if (nothing || missing) return;
        $('infrared').setAttribute('aria-label', `Calculated ${dichroism ? 'vibrational circular dichroism' : raman ? 'Raman' : 'infrared'} spectrum`);
        const width = Number($('infrared-width').value);
        $('infrared-width-value').textContent = `${width} cm⁻¹`;
        drawVibrations($('infrared'), lines, { width, dichroism, raman, range: isPressed('fingerprint') ? FINGERPRINT : null }, pickMode);
    }
    for (const id of ['infrared-width', 'laser']) $(id).addEventListener('input', drawModes);
    choose(['infrared-all', 'fingerprint'], drawModes);
    choose(['infrared-ir', 'infrared-raman', 'infrared-cd'], () => result?.vibrations?.modes && showVibrations());

    function showThermochemistry() {
        if (!result?.vibrations?.modes) return;
        const [temperature, pressure, symmetry] = ['temperature', 'pressure', 'symmetry'].map(id => Number($(id).value));
        if (!(temperature > 0 && pressure > 0 && symmetry >= 1)) return;
        const contributions = (molecule, modes, rotations) => thermochemistry(molecule, modes.map(m => m.frequency), Math.round(result.nAlpha - result.nBeta) + 1,
            { temperature, pressure: pressure * ATM, symmetry: rotations });
        const t = contributions(atoms, result.vibrations.modes, symmetry);
        const E = result.energy.total;
        if (result.path?.points) {
            // The modes at an end are not known if the search did not get there
            const [start, end] = result.path.ends.map(e => ({ energy: e.energy, ...(e.modes && contributions(e.atoms, e.modes, symmetryNumber(e.atoms))) }));
            showBarriers(temperature, pressure, [start, { energy: E, ...t }, end]);
        }
        fillTable('thermo', [
            ['Zero-point energy', `${fixed(t.zpe * KJ, 2)} kJ/mol`],
            ['Electronic + zero-point energy', `${fixed(E + t.zpe, 6)} Eh`],
            ['Internal energy U', `${fixed(E + t.thermal, 6)} Eh`],
            ['Enthalpy H', `${fixed(E + t.enthalpy, 6)} Eh`, { strong: true }],
            ['Gibbs energy G', `${fixed(E + t.gibbs, 6)} Eh`, { strong: true }],
            ['Entropy S', `${fixed(t.entropy, 2)} J/(mol K)`],
        ]);
    }
    for (const id of ['temperature', 'pressure', 'symmetry']) $(id).addEventListener('input', showThermochemistry);

    // ------------------------------------------------------------ interaction

    function showInteraction() {
        const { parts, energy, uncorrected, dispersion } = result.interaction;
        const kj = x => fixed(x * KJ, 2);
        fillTable('interactions', [
            ['Interaction energy', kj(energy), { strong: true }],
            ['Without the counterpoise correction', kj(uncorrected)],
            ['Basis set superposition error', kj(uncorrected - energy)],
            ...(dispersion === null ? [] : [['Part of the dispersion correction', kj(dispersion)]]),
        ]);
        const box = (value, k, label, more) => el('input', { type: 'number', step: 1, value, ariaLabel: `${label} of molecule ${k + 1}`, ...more });
        fillTable('parts', parts.map((p, k) => [`${k + 1}: ${formulaOf(p.atoms.map(i => atoms[i]))}`,
            [box(p.charge, k, 'Charge'), box(p.multiplicity, k, 'Multiplicity', { min: 1 }), kj(p.alone - p.inside)], { atoms: p.atoms }]));
        $('parts-error').textContent = '';
    }

    // ------------------------------------------------------------ reaction path

    // While the program goes along a path: [{ side, s, energy, atoms }], from the top on
    function drawProfile(points) {
        const [top] = points;
        const sorted = points.map(p => ({ s: p.side ? p.s : -p.s, energy: (p.energy - top.energy) * KJ })).sort((a, b) => a.s - b.s);
        for (const node of all('[data-without="path"]')) node.hidden = true;
        $('path-plot').hidden = false;
        $('pane-path').classList.add('qc-live');
        drawPath($('profile'), sorted, { [sorted.findIndex(p => p.s === 0)]: 'Transition state' }, () => {});
    }

    function showPath() {
        const { points, ends } = result.path;
        const labels = ends.map(end => findMolecules(end.atoms).map(formulaOf).join(' + '));
        const [start, end] = labels[0] === labels[1] ? ['Start', 'End'] : labels;
        const top = points.findIndex(p => p.s === 0);
        drawPath($('profile'), points.map(p => ({ s: p.s, energy: (p.energy - points[0].energy) * KJ })),
            { 0: start, [top]: 'Transition state', [points.length - 1]: end }, key => result && show({ point: Number(key.split('-')[1]) }));

        // Bonds that are not the same at both ends
        const three = [points[0], points[top], points.at(-1)].map(p => p.atoms);
        const [before, after] = [three[0], three[2]].map(list => new Map(findBonds(list).map(([i, j]) => [`${i} ${j}`, [i, j]])));
        const changes = [...[...before].filter(([key]) => !after.has(key)), ...[...after].filter(([key]) => !before.has(key))];
        const lengthsOf = pair => three.map(list => fixed(norm(between(...pair.map(i => list[i]))), 2));
        fillTable('changes', changes.map(([key, pair]) => [`${names(pair)} ${before.has(key) ? 'breaks' : 'forms'}`, lengthsOf(pair), { atoms: pair }]), 'None');

        showFlow();

        const lost = ends.flatMap((e, k) => (e.converged ? [] : [['start', 'end'][k]]));
        $('path-note').textContent = [
            ...(lost.length ? [`The search for a minimum at the ${lost.join(' and the ')} did not finish, so the numbers for it are not final.`] : []),
            ...(labels.some(label => label.includes('+')) ? ['Molecules next to each other still attract: far apart, their energy is higher.'] : []),
        ].join(' ');
    }

    // The bond orbitals that are not the same at both ends
    function showFlow() {
        const { points, orbitals } = result.path;
        const moving = (orbitals ?? []).map((o, k) => ({ ...o, key: `flow-${k}` })).filter(o => o.moves);
        $('flow').style.display = moving.length ? '' : 'none';
        $('flow-note').textContent = !orbitals ? 'Bond orbitals are not defined here.' : !moving.length ? 'All bonds and lone pairs stay on the same atoms.'
            : 'Each line is a bond orbital, followed from the start: the arrows of a mechanism. Select one to see it move. The numbers are the electrons that end up on other atoms. '
                + 'A sudden change means that the electrons there belong to a ring, with two ways to draw the bonds that are as good.';
        // Again picks nothing
        const pick = key => result && show({ point: getPoint() ?? 0, flow: isPicked(key) ? null : Number(key.split('-')[1]) });
        const nameOf = o => `${flowName(o, result.atoms)}${spinName(o.spin, result.restricted)}`;
        $('flows').replaceChildren(...(moving.length ? [el('div', { className: 'qc-row qc-head', ariaHidden: 'true' }, el('span', {}, 'Bond orbital'), el('span', {}, 'Electrons'))] : []), ...pickList(moving.map(o => ({ key: o.key, className: 'qc-row', cells: [nameOf(o), fixed(o.moved.at(-1), 2)] })), pick));
        if (moving.length) drawFlow($('flow'), moving.map(o => ({ key: o.key, title: nameOf(o), rows: points.map((p, k) => [p.s, o.moved[k]]) })), pick);
    }

    // Differences between the start, the transition state and the end, given their energies and
    // what thermochemistry returns for each
    function showBarriers(temperature, pressure, [start, top, end]) {
        const row = (label, value, options) => [label, [[start, top], [end, top], [start, end]].map(([a, b]) => {
            const difference = (value(b) - value(a)) * KJ;
            return Number.isFinite(difference) ? fixed(difference, 1) : '–';
        }), options];
        const rates = [start, end].map(from => rateConstant(top.energy + top.gibbs - from.energy - from.gibbs, result.vibrations.modes[0].frequency, temperature));
        fillTable('barriers', [
            row('Energy', p => p.energy, { strong: true }),
            row('With zero-point energy', p => p.energy + p.zpe),
            row('Enthalpy', p => p.energy + p.enthalpy),
            row('Gibbs energy', p => p.energy + p.gibbs, { strong: true }),
        ]);
        fillTable('rates', [
            ['Rate constant (1/s)', rates.map(k => (Number.isFinite(k) ? scientific(k) : '–'))],
            ['Half-life', rates.map(k => (Number.isFinite(k) ? duration(Math.LN2 / k) : '–'))],
        ]);
        $('barriers-note').textContent = `At ${temperature} K and ${pressure} atm, as set for Vibrations, under Thermochemistry.`;
    }

    // The same path in the other direction
    $('turn').addEventListener('click', () => {
        if (!result?.path?.points) return;
        const { points, ends, orbitals } = result.path;
        const point = getPoint();
        // The electrons that have moved are now counted from the other end
        result.path = {
            points: points.map(p => ({ ...p, s: -p.s || 0 })).reverse(), ends: [...ends].reverse(),
            orbitals: orbitals?.map(o => ({ ...o, from: o.to, to: o.from, moved: [...o.back].reverse(), back: [...o.moved].reverse() })),
        };
        showPath();
        showThermochemistry();
        if (point !== undefined) show({ point: points.length - 1 - point });
    });

    // ------------------------------------------------------------ summary

    // Is the solution of the SCF equations the one of lowest energy, as far as is known?
    // As [text, is it a problem?]
    function describeSolution() {
        const { stability, lowered } = result;
        if (!result.converged || !stability) return ['', false];
        const { own, triplet } = stability;
        if (own.downhill) return ['The orbitals are not a minimum: others give a lower energy. Calculate the energy again to go on to them.', true];
        if (triplet?.downhill) {
            return ['Different orbitals for ↑ and ↓ electrons would give a lower energy. Take care with these results if a bond is stretched: a closed shell does not describe that well. With Hartree–Fock, this also happens for many ordinary π systems.', true];
        }
        const left = lowered ? `The iterations first led to a solution that is not a minimum, ${fixed(lowered, 4)} Eh higher, and went on from there. ` : '';
        return [`${left}The orbitals are a minimum: no small change of them lowers the energy.`, false];
    }

    function showSolution() {
        const [text, problem] = describeSolution();
        $('solution').textContent = text;
        $('solution-warning').textContent = problem ? text : '';
    }

    const largestOf = values => values.reduce((m, v, k) => (Math.abs(v) > Math.abs(values[m]) + 1e-6 ? k : m), 0);

    // The main number of each group
    function describeGroups() {
        const { energy, properties, vibrations, excited, magnetic, interaction, path } = result;
        const { gap } = frontier();
        const { charges: { hirshfeld }, nuclei } = properties;
        const point = describePoint(result, input);
        const found = { energy: result.converged ? [`${fixed(energy.total, 4)} Eh`, describeSolution()[1] ? 'warning' : 'done'] : ['Not converged', 'warning'] };
        const short = { slope: 'Not stationary', unknown: 'Forces unknown', stationary: atoms.length > 1 ? 'Stationary' : 'Single atom', saddle: 'Saddle point' };
        found.structure = [short[point.kind] ?? point.name, ['slope', 'unknown', 'saddle'].includes(point.kind) ? 'warning' : 'done'];
        if (vibrations?.modes) {
            const imaginary = vibrations.modes.filter(m => m.frequency < 0).length;
            found.vibrations = [imaginary ? `${imaginary} imaginary` : plural(vibrations.modes.length, 'mode'), ['slope', 'saddle'].includes(point.kind) ? 'warning' : 'done'];
        }
        found.orbitals = [gap ? `Gap ${gap}` : 'No gap', 'done'];
        const i = largestOf(hirshfeld);
        found.charges = [`${atoms[i].symbol} ${signed(hirshfeld[i], 2)}`, 'done'];
        if (excited?.states) found.excited = [excited.states.length ? `${electronvolts(excited.states[0].energy)} eV` : 'None found', excited.unstable.length ? 'warning' : 'done'];
        if (!result.restricted) {
            const couplings = nuclei.map(nucleus => nucleus?.hyperfine?.isotropic ?? 0);
            const k = largestOf(couplings);
            if (couplings[k]) found.magnetic = [`${atomName(k)} ${signed(couplings[k], 0)} MHz`, 'done'];
            else if (magnetic?.g) found.magnetic = [`g = ${fixed(G_ELECTRON + magnetic.shift, 4)}`, 'done'];
        } else if (magnetic?.shieldings) {
            const symbol = ['H', 'C'].find(s => atoms.some(a => a.symbol === s));
            const shifts = atoms.flatMap((a, k) => (a.symbol === symbol ? [chemicalShift(symbol, magnetic.shieldings[k].isotropic, input)] : []));
            const [low, high] = [Math.min(...shifts), Math.max(...shifts)].map(v => fixed(v, symbol === 'H' ? 1 : 0));
            found.magnetic = [symbol ? `δ(${symbol}) ${low === high ? low : `${low} to ${high}`}` : 'Calculated', 'done'];
        }
        if (path?.points) found.path = [`${fixed((energy.total - path.ends[0].energy) * KJ, 1)} kJ/mol`, 'done'];
        else if (point.kind === 'transition') found.path = ['Top found', 'done'];
        if (interaction?.parts) found.interaction = [`${fixed(interaction.energy * KJ, 1)} kJ/mol`, 'done'];
        return found;
    }

    function showSizes() {
        const { electrons, core, size, time } = result;
        const times = Object.entries(time).filter(([, t]) => t >= 1).map(([part, t]) => `${PARTS[part]} ${seconds(t)}`);
        $('sizes').textContent = `${[
            plural(electrons, 'electron') + (core ? ` (${core} in effective core potentials)` : ''), plural(size.basis, 'basis function'), plural(size.fitting, 'fitting function'),
            ...(size.grid ? [plural(size.grid, 'grid point')] : []),
        ].join(', ')}.${times.length ? ` Time: ${times.join(', ')}.` : ''}`;
    }

    // ------------------------------------------------------------ orbitals

    function showOrbitals() {
        const { orbitals, restricted } = result;
        const pick = key => {
            const [, spin, orbital] = key.split('-').map(Number);
            if (result) show({ orbital, spin });
        };
        $('levels').replaceChildren(...orbitals.map(({ eps, no }, spin) => {
            const rows = Array.from(eps, (e, k) => ({
                key: keyOf({ orbital: k, spin }), title: `${electronvolts(e)} eV`,
                className: `qc-row qc-level${k < no ? ' qc-filled' : ''}${k === no && no > 0 ? ' qc-gap' : ''}`,
                cells: [k + 1, k >= no ? '' : restricted ? '↑↓' : '↑↓'[spin], k === no - 1 || k === no ? orbitalName(k, no) : '', fixed(e, 4)],
            })).reverse();
            return el('div', { className: 'qc-column' }, ...(restricted ? [] : [el('div', { className: 'qc-spin' }, spin === 0 ? 'α (↑)' : 'β (↓)')]), ...pickList(rows, pick));
        }));
        // The list is long: start at the gap
        center($('levels'), $('levels').querySelector('.qc-filled'));
    }

    // Parts of the page that need some results, or that offer to compute them
    function updateNeeds() {
        for (const name of ['vibrations', 'excited', 'magnetic', 'interaction', 'path']) {
            const value = result?.[name];
            for (const node of all(`[data-with="${name}"]`)) node.hidden = !value || Boolean(value.error);
            for (const node of all(`[data-without="${name}"]`)) node.hidden = Boolean(value) && !value.error;
            for (const node of all(`[data-error="${name}"]`)) node.textContent = value?.error ?? '';
        }
        $('path-plot').hidden = !result?.path?.points;
        $('pane-path').classList.remove('qc-live');
        const [mode] = result && describePoint(result, input).kind === 'transition' ? result.vibrations.modes : [];
        $('no-top').hidden = Boolean(mode);
        $('top').hidden = !mode;
        if (mode) {
            $('top').textContent = `This geometry is a transition state. The energy goes down on both sides along its vibration of ${wavenumber(mode.frequency)} cm⁻¹: `
                + 'the path from there leads to the two minima that the reaction connects.';
        }
    }

    openTab('energy');
    updateNeeds();
    return {
        openTab,
        setState,
        setConformers(value) {
            shapes = value;
        },

        // Some only make sense for some molecules
        offer(group, on) {
            tiles[group].hidden = !on;
            if (!on && tiles[group].getAttribute('aria-pressed') === 'true') openTab('energy');
        },

        // For electrons without a partner, the magnetic properties are others
        nameMagnetic(name) {
            $('tab-magnetic').textContent = name;
            tiles.magnetic.firstChild.textContent = name;
        },

        // input: that of the calculation; molecule: its atoms, after any optimization
        setResult(value, calculated, molecule) {
            [result, input, atoms] = [value, calculated, molecule];
            const bonds = findBonds(atoms);
            showEnergy();
            showStructure(bonds);
            showAtoms();
            showElectronic();
            showBonding();
            zoomed = null;
            showNuclei();
            showMagnetic(bonds);
            if (result.excited?.states) showExcited();
            if (result.interaction?.parts) showInteraction();
            if (result.path?.points) showPath();
            if (result.vibrations?.modes) showVibrations();
            showSizes();
            showSolution();
            showOrbitals();
            updateNeeds();
            values = describeGroups();
        },

        // The numbers stay on the page, but there is nothing behind them to plot
        clear() {
            result = null;
            $('levels').replaceChildren();
            $('bonding-lists').replaceChildren();
        },

        drawProfile,

        // The molecules of an interaction energy, with what the user made of their charges and
        // multiplicities
        readParts() {
            return result.interaction.parts.map(({ atoms: some }, k) => {
                const [charge, multiplicity] = [...$('parts').rows[k].querySelectorAll('input')].map(box => (box.value === '' ? NaN : Number(box.value)));
                return { atoms: some, charge, multiplicity };
            });
        },

        // The mode in the 3D view, or undefined: offer to go uphill along it
        setMode(mode) {
            const { modes = [] } = result?.vibrations ?? {};
            $('climb').hidden = mode === undefined || modes.length < 3 || describePoint(result, input).kind === 'transition';
            $('climb').textContent = `Find a transition state along mode ${mode + 1}`;
        },

        // SCF iterations, and steps of a geometry optimization
        drawProgress(history, steps) {
            drawConvergence($('convergence'), 'Iteration', history.map(h => [h.iteration, h.change, h.error]));
            drawConvergence($('steps'), 'Step', steps.map(s => [s.step, s.change, s.force]));
        },
    };
}
