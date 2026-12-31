// A reaction path: its profile, the bonds and electrons that change along it, and its barriers.

import { $, all, duration, el, fixed, isPicked, pickList, scientific } from './dom.js';
import { drawFlow, drawPath } from './charts.js';
import { distanceOf } from './geometry.js';
import { atomNames, flowName, formulaOf, spinName } from './names.js';
import { ATM, KJ, findBonds, findMolecules, rateConstant, symmetryNumber, thermochemistry } from '../engine/index.js';

// While the program goes along a path: [{ side, s, energy, atoms }], from the top on
export function drawProfile(points) {
    const [top] = points;
    const sorted = points.map(p => ({ s: p.side ? p.s : -p.s, energy: (p.energy - top.energy) * KJ })).sort((a, b) => a.s - b.s);
    for (const node of all('[data-without="path"]')) node.hidden = true;
    $('path-plot').hidden = false;
    $('pane-path').classList.add('qc-live');
    drawPath($('profile'), sorted, { [sorted.findIndex(p => p.s === 0)]: 'Transition state' }, () => {});
}

// The molecules at both ends, or 'the start' and 'the end' if they have the same formulas
const formulasAt = ends => ends.map(end => findMolecules(end.atoms).map(formulaOf).join(' + '));
export function nameEnds(ends) {
    const [start, end] = formulasAt(ends);
    return start === end ? ['the start', 'the end'] : [start, end];
}

// Bonds that are only there at one of the two ends of a path, as { pair, name }, such as 'N2–H3 breaks'
export function findChanges(points) {
    const [before, after] = [points[0], points.at(-1)].map(({ atoms }) => new Map(findBonds(atoms).map(([i, j]) => [`${i} ${j}`, [i, j]])));
    const missing = (some, others, verb) => [...some].filter(([key]) => !others.has(key)).map(([, pair]) => ({ pair, name: `${atomNames(points[0].atoms, pair)} ${verb}` }));
    return [...missing(before, after, 'breaks'), ...missing(after, before, 'forms')];
}

// The same path in the other direction. turned: is it not the one from the engine?
export function turnPath({ points, ends, orbitals, turned = false }) {
    return {
        points: points.map(p => ({ ...p, s: -p.s || 0 })).reverse(), ends: [...ends].reverse(), turned: !turned,
        // The electrons that have moved are now counted from the other end
        orbitals: orbitals?.map(o => ({ ...o, from: o.to, to: o.from, moved: [...o.back].reverse(), back: [...o.moved].reverse() })),
    };
}

// What to be careful with in the energies of the ends, or ''
export function warnPath(ends) {
    const lost = ends.flatMap((e, k) => (e.converged ? [] : [['start', 'end'][k]]));
    return [
        ...(lost.length ? [`The search for a minimum at the ${lost.join(' and the ')} did not finish, so the numbers for it are not final.`] : []),
        ...(formulasAt(ends).some(label => label.includes('+')) ? ['Molecules next to each other still attract: far apart, their energy is higher.'] : []),
    ].join(' ');
}

// What the barriers of a path come from: for the start, the transition state and the end, its energy, its symmetry number,
// and what thermochemistry returns for it if its modes are known; and the rate constants both ways, which can be NaN. The
// symmetry number of the conditions is that of the transition state
export function findRates({ energy, atoms, vibrations: { modes }, path: { ends } }, multiplicity, { temperature, pressure, symmetry }) {
    const [start, top, end] = [ends[0], { energy: energy.total, atoms, modes, symmetry }, ends[1]].map(its => {
        const rotations = its.symmetry ?? symmetryNumber(its.atoms);
        return { energy: its.energy, symmetry: rotations, ...(its.modes && thermochemistry(its.atoms, its.modes.map(m => m.frequency), multiplicity, { temperature, pressure: pressure * ATM, symmetry: rotations })) };
    });
    const rates = [start, end].map(from => rateConstant(top.energy + top.gibbs - from.energy - from.gibbs, modes[0].frequency, temperature));
    return { three: [start, top, end], rates };
}

// Which symmetry numbers these have, in words
export function tellSymmetry([start, top, end], atoms) {
    const found = symmetryNumber(atoms);
    return `${start.symmetry} for the start, ${top.symmetry} for the transition state${top.symmetry === found ? '' : ` (detected: ${found})`} and ${end.symmetry} for the end`;
}

// now: as in results.js; show(what) puts something in the 3D view, and getPoint() tells which point is there;
// onTurn() is called when the direction of the path has changed
export function createReaction(now, { fillTable, show, getPoint, onTurn }) {
    function showPath() {
        const { points, ends } = now.result.path;
        const names = nameEnds(ends);
        const [start, end] = names.map(name => ({ 'the start': 'Start', 'the end': 'End' }[name] ?? name));
        const top = points.findIndex(p => p.s === 0);
        drawPath($('profile'), points.map(p => ({ s: p.s, energy: (p.energy - points[0].energy) * KJ })),
            { 0: start, [top]: 'Transition state', [points.length - 1]: end }, key => show({ point: Number(key.split('-')[1]) }));
        showBonds([points[0], points[top], points.at(-1)], `From ${names.join(' to ')}`);
        showFlow();
        $('path-note').textContent = warnPath(ends);
    }

    // Bonds that are not the same at both ends, with their lengths at three points, and way, the direction in words
    function showBonds(three, way) {
        const changes = findChanges(three);
        const lengthsOf = pair => three.map(({ atoms }) => fixed(distanceOf(...pair.map(i => atoms[i])), 2));
        fillTable('changes', changes.map(({ pair, name }) => [name, lengthsOf(pair), { atoms: pair }]), 'None');
        $('way').textContent = changes.length ? `${way}: ${changes.map(c => c.name).join(', ')}.` : '';
    }

    // The bond orbitals that are not the same at both ends
    function showFlow() {
        const { atoms, restricted, path: { points, orbitals } } = now.result;
        const moving = (orbitals ?? []).map((o, k) => ({ ...o, key: `flow-${k}`, title: `${flowName(o, atoms)}${spinName(o.spin, restricted)}` })).filter(o => o.moves);
        $('flow').style.display = moving.length ? '' : 'none';
        $('flow-note').textContent = !orbitals ? 'Bond orbitals are not defined here.' : !moving.length ? 'All bonds and lone pairs stay on the same atoms.'
            : 'Each line is a bond orbital, followed from the start: the arrows of a mechanism. Select one to see it move. The numbers are the electrons that end up on other atoms. '
                + 'A sudden change means that the electrons there belong to a ring, with two ways to draw the bonds that are as good.';
        // Again picks nothing
        const pick = key => show({ point: getPoint() ?? 0, flow: isPicked(key) ? null : Number(key.split('-')[1]) });
        $('flows').replaceChildren(
            ...(moving.length ? [el('div', { className: 'qc-row qc-head', ariaHidden: 'true' }, el('span', {}, 'Bond orbital'), el('span', {}, 'Electrons'))] : []),
            ...pickList(moving.map(({ key, title, moved }) => ({ key, className: 'qc-row', cells: [title, fixed(moved.at(-1), 2)] })), pick));
        if (moving.length) drawFlow($('flow'), moving.map(({ key, title, moved }) => ({ key, title, rows: points.map((p, k) => [p.s, moved[k]]) })), pick);
    }

    // Differences between the start, the transition state and the end. multiplicity and conditions: as for findRates
    function showBarriers(multiplicity, conditions) {
        const { three, rates } = findRates(now.result, multiplicity, conditions);
        const [start, top, end] = three;
        const row = (label, value, options) => [label, [[start, top], [end, top], [start, end]].map(([a, b]) => {
            const difference = (value(b) - value(a)) * KJ;
            return Number.isFinite(difference) ? fixed(difference, 1) : '–';
        }), options];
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
        $('barriers-note').textContent = `At ${conditions.temperature} K and ${conditions.pressure} atm, with symmetry numbers of ${tellSymmetry(three, now.atoms)}. `
            + 'Temperature, pressure and the number for the transition state are those under Vibrations, Thermochemistry.';
    }

    $('turn').addEventListener('click', () => {
        if (!now.result?.path?.points) return;
        const point = getPoint();
        now.result.path = turnPath(now.result.path);
        showPath();
        onTurn();
        if (point !== undefined) show({ point: now.result.path.points.length - 1 - point });
    });

    return { show: showPath, showBarriers };
}
