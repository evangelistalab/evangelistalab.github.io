// A reaction path: its profile, the bonds and electrons that change along it, and its barriers.

import { $, all, duration, el, fixed, isPicked, pickList, scientific } from './dom.js';
import { drawFlow, drawPath } from './charts.js';
import { distanceOf } from './geometry.js';
import { atomNames, flowName, formulaOf, spinName } from './names.js';
import { KJ, findBonds, findMolecules, rateConstant } from '../engine/index.js';

// While the program goes along a path: [{ side, s, energy, atoms }], from the top on
export function drawProfile(points) {
    const [top] = points;
    const sorted = points.map(p => ({ s: p.side ? p.s : -p.s, energy: (p.energy - top.energy) * KJ })).sort((a, b) => a.s - b.s);
    for (const node of all('[data-without="path"]')) node.hidden = true;
    $('path-plot').hidden = false;
    $('pane-path').classList.add('qc-live');
    drawPath($('profile'), sorted, { [sorted.findIndex(p => p.s === 0)]: 'Transition state' }, () => {});
}

// now: as in results.js; show(what) puts something in the 3D view, and getPoint() tells which point is there;
// onTurn() is called when the direction of the path has changed
export function createReaction(now, { fillTable, show, getPoint, onTurn }) {
    function showPath() {
        const { points, ends } = now.result.path;
        const labels = ends.map(end => findMolecules(end.atoms).map(formulaOf).join(' + '));
        const [start, end] = labels[0] === labels[1] ? ['Start', 'End'] : labels;
        const top = points.findIndex(p => p.s === 0);
        drawPath($('profile'), points.map(p => ({ s: p.s, energy: (p.energy - points[0].energy) * KJ })),
            { 0: start, [top]: 'Transition state', [points.length - 1]: end }, key => show({ point: Number(key.split('-')[1]) }));
        showBonds([points[0], points[top], points.at(-1)].map(p => p.atoms), `From ${labels[0] === labels[1] ? 'the start to the end' : `${start} to ${end}`}`);
        showFlow();
        const lost = ends.flatMap((e, k) => (e.converged ? [] : [['start', 'end'][k]]));
        $('path-note').textContent = [
            ...(lost.length ? [`The search for a minimum at the ${lost.join(' and the ')} did not finish, so the numbers for it are not final.`] : []),
            ...(labels.some(label => label.includes('+')) ? ['Molecules next to each other still attract: far apart, their energy is higher.'] : []),
        ].join(' ');
    }

    // Bonds that are not the same at both ends, with their lengths in three geometries, and way, the direction in words
    function showBonds(three, way) {
        const [before, after] = [three[0], three[2]].map(list => new Map(findBonds(list).map(([i, j]) => [`${i} ${j}`, [i, j]])));
        const changes = [...[...before].filter(([key]) => !after.has(key)), ...[...after].filter(([key]) => !before.has(key))];
        const lengthsOf = pair => three.map(list => fixed(distanceOf(...pair.map(i => list[i])), 2));
        const names = changes.map(([key, pair]) => `${atomNames(now.atoms, pair)} ${before.has(key) ? 'breaks' : 'forms'}`);
        fillTable('changes', changes.map(([, pair], k) => [names[k], lengthsOf(pair), { atoms: pair }]), 'None');
        $('way').textContent = names.length ? `${way}: ${names.join(', ')}.` : '';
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

    // Differences between the start, the transition state and the end, given their energies and
    // what thermochemistry returns for each
    function showBarriers(temperature, pressure, [start, top, end]) {
        const row = (label, value, options) => [label, [[start, top], [end, top], [start, end]].map(([a, b]) => {
            const difference = (value(b) - value(a)) * KJ;
            return Number.isFinite(difference) ? fixed(difference, 1) : '–';
        }), options];
        const { frequency } = now.result.vibrations.modes[0];
        const rates = [start, end].map(from => rateConstant(top.energy + top.gibbs - from.energy - from.gibbs, frequency, temperature));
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
        if (!now.result?.path?.points) return;
        const { points, ends, orbitals } = now.result.path;
        const point = getPoint();
        // The electrons that have moved are now counted from the other end
        now.result.path = {
            points: points.map(p => ({ ...p, s: -p.s || 0 })).reverse(), ends: [...ends].reverse(),
            orbitals: orbitals?.map(o => ({ ...o, from: o.to, to: o.from, moved: [...o.back].reverse(), back: [...o.moved].reverse() })),
        };
        showPath();
        onTurn();
        if (point !== undefined) show({ point: points.length - 1 - point });
    });

    return { show: showPath, showBarriers };
}
