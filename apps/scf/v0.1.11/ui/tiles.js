// The tiles above the results, one for each group of them with its most important number, the tabs of the group that is
// open, and the buttons that calculate more for it.

import { $, all, center, el } from './dom.js';

// Results that share a tile, with their tabs, and the tasks that calculate them. From left to right,
// the calculations get more demanding
const GROUPS = {
    energy: { name: 'Energy', tabs: ['energy', 'convergence'], tasks: ['energy'] },
    structure: { name: 'Structure', tabs: ['structure'], tasks: ['optimize'] },
    orbitals: { name: 'Orbitals', tabs: ['levels', 'electronic', 'bonding'], tasks: [] },
    charges: { name: 'Charges', tabs: ['atoms', 'nuclei'], tasks: [] },
    interaction: { name: 'Interaction', tabs: ['interaction'], tasks: ['interaction'] },
    vibrations: { name: 'Vibrations', tabs: ['vibrations', 'thermo'], tasks: ['vibrations', 'raman'] },
    excited: { name: 'Excited states', tabs: ['excited'], tasks: ['excited'] },
    magnetic: { name: 'NMR', tabs: ['magnetic'], tasks: ['magnetic', 'couplings'] },
    conformers: { name: 'Conformers', tabs: ['conformers', 'averages'], tasks: ['conformers', 'compare', 'average'] },
    path: { name: 'Reaction', tabs: ['path'], tasks: ['transition', 'path'] },
};
// Where the results are below the tiles and the 3D view, as in scf.css
const narrow = window.matchMedia('(max-width: 800px)');
const stillness = window.matchMedia('(prefers-reduced-motion: reduce)');
const groupOf = tab => Object.keys(GROUPS).find(key => GROUPS[key].tabs.includes(tab));

// onOpen(tab) is called when the results of a tab come up
export function createTiles(onOpen) {
    const tabs = all('.qc-tab');
    const recent = {};          // the last tab of each group
    let done = {};              // tasks with nothing left to calculate
    let busy = false;           // is one running?

    const tiles = Object.fromEntries(Object.entries(GROUPS).map(([key, { name, tabs: [first] }]) => {
        const tile = el('button', { type: 'button', className: 'qc-tile', dataset: { group: key } }, el('strong', {}, name), el('span'));
        tile.addEventListener('click', () => {
            openTab(recent[key] ?? first);
            bringUp();
        });
        return [key, tile];
    }));
    $('groups').append(...Object.values(tiles));
    const isOpen = group => tiles[group].getAttribute('aria-pressed') === 'true';

    // All in one row, or in two if they are too wide for that. A row that has become too wide stays in two for this window
    // and this molecule, as the numbers change all the time
    function fit(again) {
        const { classList } = $('groups');
        if (again) classList.remove('qc-wrapped');
        if ($('groups').scrollWidth > $('groups').clientWidth) classList.add('qc-wrapped');
    }
    let width = 0;
    new ResizeObserver(([{ contentRect }]) => {
        if (contentRect.width !== width) fit(true);
        width = contentRect.width;
    }).observe($('tasks'));

    // On a phone, scroll until the tiles are at the top, for the results to come into sight below the 3D view
    function bringUp() {
        const { top } = $('tasks').getBoundingClientRect();
        if (narrow.matches && top > 0) window.scrollBy({ top, behavior: stillness.matches ? 'auto' : 'smooth' });
    }

    function openTab(name, focus = false) {
        const group = groupOf(name);
        const other = $(`pane-${name}`).hidden;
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
        if (!other) return;
        $('results').scrollTop = 0;
        onOpen(name);
    }
    for (const tab of tabs) {
        tab.addEventListener('click', () => openTab(tab.dataset.tab));
        tab.addEventListener('keydown', e => {
            const step = { ArrowRight: 1, ArrowLeft: -1 }[e.key];
            const { tabs: mine } = GROUPS[groupOf(tab.dataset.tab)];
            if (step) openTab(mine[(mine.indexOf(tab.dataset.tab) + step + mine.length) % mine.length], true);
        });
    }

    // values: by group, [text, kind], for the results that there are, where text can be [text, more if there is room]. The kind is done, or warning if something is
    // not as it should be. lasting: the same for those that do not go with the other results. current: do these belong
    // to the input? running: the task that runs now, or null. old: groups that do not, while the others
    // do. nothingLeft: { task: is there nothing left to calculate? }
    function setState({ values, lasting, current, running, old: some, nothingLeft }) {
        for (const [key, tile] of Object.entries(tiles)) {
            const [text, kind] = lasting[key] ?? values[key] ?? ['Not yet', 'none'];
            const mine = GROUPS[key].tasks.includes(running);
            const old = kind !== 'none' && (!current || some.includes(key)) && !running && !lasting[key];
            const [main, more = ''] = [mine ? 'Calculating…' : old ? 'Out of date' : text].flat();
            tile.lastChild.replaceChildren(main, ...(more ? [el('span', { className: 'qc-more' }, more)] : []));
            tile.dataset.kind = mine ? 'busy' : old ? 'old' : kind;
        }
        done = nothingLeft;
        busy = Boolean(running);
        showActions();
        fit(false);
    }

    // Offer to calculate what is missing or out of date
    function showActions() {
        const group = Object.keys(tiles).find(isOpen);
        const held = document.activeElement;
        for (const button of all('[data-for]')) {
            const { dataset: { task } } = button;
            button.hidden = busy || !button.dataset.for.split(' ').includes(group) || Boolean(done[task]);
            if (button === held && button.hidden) focus();
        }
    }

    // For the keyboard, when the button with the focus goes away: on to the tile that is open
    function focus() {
        tiles[Object.keys(tiles).find(isOpen)].focus({ preventScroll: true });
    }

    openTab('energy');
    return {
        openTab,
        setState,
        focus,

        // Some only make sense for some molecules
        offer(group, on) {
            if (tiles[group].hidden === on) {
                tiles[group].hidden = !on;
                fit(true);
            }
            if (!on && isOpen(group)) openTab('energy');
        },

        // For electrons without a partner, the magnetic properties are others
        nameMagnetic(name) {
            $('tab-magnetic').textContent = name;
            tiles.magnetic.firstChild.textContent = name;
        },
    };
}
