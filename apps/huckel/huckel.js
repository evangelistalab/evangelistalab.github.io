// Hückel playground page: draw a π system on a honeycomb lattice, see its
// Hückel energy levels E = α + xβ, charges and bond orders, and click a level
// to view that orbital in 3D. The lattice and the solver live in
// huckel-core.js, the file exports in huckel-export.js.

import {
    HALF_W, HALF_H, ATOM_TYPES, EXAMPLES, lattice, unit, placeOnLattice, chargeRange, solve,
    describeType, fmt, energyLabel, multipleOf, signed,
} from './huckel-core.js';
import { matrixCSV, resultsCSV, pythonScript } from './huckel-export.js';
import { createViewer } from './huckel-viewer.js';

const R_BOND = 2.63;        // π bond length (bohr), for the 3D model
const R_XH = 2.06;          // X–H bond length (bohr)

// ---------------------------------------------------------------- state

const state = {
    atoms: new Map(),   // lattice site → atom type; insertion order numbers the atoms
    charge: 0,
    selectOffset: 0,    // selected orbital, relative to the HOMO
    tool: 'C',          // atom type placed by clicks
    view: 'orbital',    // what the grid shows: orbital, charges, bonds, numbers
};
let result = null;
let selected = -1;

const $ = id => document.getElementById(id);
const latticeSvg = $('hk-lattice');
const levelsSvg = $('hk-levels');
const stats = $('hk-stats');
const chargeValue = $('hk-charge-value');
const chargeDown = $('hk-charge-down');
const chargeUp = $('hk-charge-up');
const orbitalTitle = $('hk-orbital-title');
const orbitalInfo = $('hk-orbital-info');
const viewerEmpty = $('hk-viewer-empty');
const viewNote = $('hk-view-note');

let viewer = null;
try {
    viewer = createViewer(document.querySelector('.hk-viewer'));
} catch (err) {
    console.warn('3D viewer unavailable:', err);
    viewerEmpty.textContent = 'The 3D viewer needs WebGL, which this browser does not provide.';
    viewerEmpty.hidden = false;
}

// ---------------------------------------------------------------- lattice view

const SVG_PAD = 0.7;
latticeSvg.setAttribute('viewBox',
    `${-HALF_W - SVG_PAD} ${-HALF_H - SVG_PAD} ${2 * (HALF_W + SVG_PAD)} ${2 * (HALF_H + SVG_PAD)}`);

// Static layers: faint honeycomb edges and empty-site dots. SVG y runs down.
{
    const edges = [];
    lattice.sites.forEach((s, i) => s.nbs.forEach(j => {
        if (j > i) edges.push(`M${s.x} ${-s.y}L${lattice.sites[j].x} ${-lattice.sites[j].y}`);
    }));
    const dots = lattice.sites.map(s => `<circle cx="${s.x}" cy="${-s.y}" r="0.09"/>`).join('');
    latticeSvg.innerHTML = `
        <path class="hk-grid" d="${edges.join('')}"/>
        <g class="hk-sites">${dots}</g>
        <g class="hk-overlay"></g>
        <g class="hk-bonds"></g>
        <g class="hk-atoms"></g>
        <g class="hk-labels"></g>
        <circle class="hk-hover" r="0.36" visibility="hidden"/>`;
}
const overlayLayer = latticeSvg.querySelector('.hk-overlay');
const bondLayer = latticeSvg.querySelector('.hk-bonds');
const atomLayer = latticeSvg.querySelector('.hk-atoms');
const labelLayer = latticeSvg.querySelector('.hk-labels');
const hoverRing = latticeSvg.querySelector('.hk-hover');

const text = (x, y, content, cls) =>
    `<text class="${cls}" x="${x}" y="${y}" text-anchor="middle" dominant-baseline="central">${content}</text>`;

// ---------------------------------------------------------------- Lewis glyphs
//
// Heteroatoms are drawn as small Lewis structures: a lettered disc, its
// in-plane slots filled with hydrogens (H), in-plane lone pairs (dark dots), or
// bond stubs (palette only), and a lone pair in the p orbital as red dots, the
// same red as the π electrons in the level diagram. Directions are lattice
// angles in degrees (y up); SVG y runs down.

const rad = deg => (deg * Math.PI) / 180;
const offset = (x, y, deg, dist) => {
    const [ux, uy] = unit(deg);
    return [x + dist * ux, y - dist * uy];
};

function electronPair(x, y, deg, cls) {
    const [cx, cy] = offset(x, y, deg, 0.5);
    const [ux, uy] = unit(deg);
    const [px, py] = [uy * 0.11, ux * 0.11];   // perpendicular to the direction, in SVG coordinates
    return `<circle class="${cls}" cx="${cx + px}" cy="${cy + py}" r="0.06"/>`
        + `<circle class="${cls}" cx="${cx - px}" cy="${cy - py}" r="0.06"/>`;
}

// slots: [{ deg, kind: 'H' | 'lp' | 'stub' }]; piDeg: where to draw the π lone pair
function lewisGlyph(type, x, y, slots, piDeg, overbonded = false) {
    const p = ATOM_TYPES[type];
    const parts = [];
    for (const { deg, kind } of slots) {
        if (kind === 'lp') {
            parts.push(electronPair(x, y, deg, 'hk-lone-pair'));
        } else {
            const [x1, y1] = offset(x, y, deg, 0.28);
            const [x2, y2] = offset(x, y, deg, kind === 'H' ? 0.56 : 0.85);
            parts.push(`<line class="hk-stub" x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}"/>`);
            if (kind === 'H') parts.push(text(...offset(x, y, deg, 0.76), 'H', 'hk-h'));
        }
    }
    if (p.electrons === 2) parts.push(electronPair(x, y, piDeg, 'hk-pi-pair'));
    if (overbonded) parts.push(`<circle class="hk-overbonded" cx="${x}" cy="${y}" r="0.42"/>`);
    parts.push(`<circle class="el-${p.symbol}" cx="${x}" cy="${y}" r="0.3"/>`);
    parts.push(text(x, y + 0.01, p.symbol, `hk-el-label el-${p.symbol}`));
    return parts.join('');
}

// Palette icon: the atom with its σ bonds as stubs, as a small inline SVG
function paletteIcon(type) {
    const p = ATOM_TYPES[type];
    // One σ bond points down with the lone pairs fanned above it; otherwise
    // two bonds point down and the third slot is up
    const dirs = p.sigma === 1 ? [270, 30, 150] : [210, 330, 90];
    const slots = dirs.map((deg, k) => ({ deg, kind: k < p.sigma ? 'stub' : 'lp' }));
    return `<svg class="hk-icon" viewBox="-0.95 -0.95 1.9 1.9" aria-hidden="true">`
        + `${lewisGlyph(type, 0, 0, slots, p.sigma === 1 ? 90 : 30)}</svg>`;
}

// Fill a placed heteroatom's free directions: hydrogens up to its σ valence,
// then its in-plane lone pairs. The π lone pair goes in the gap between slots
// nearest the top; flag atoms with more π neighbors than σ bonds allow.
function placedSlots(site, type, placed) {
    const p = ATOM_TYPES[type];
    const free = site.dirs.filter((_, k) => !placed.has(site.nbs[k]));
    const bonded = 3 - free.length;
    const hydrogens = Math.max(0, p.sigma - bonded);
    const slots = free.map((deg, k) => ({ deg, kind: k < hydrogens ? 'H' : 'lp' }));
    const gaps = site.dirs.map(d => d + 60);
    const piDeg = gaps.reduce((a, b) => (Math.sin(rad(b)) > Math.sin(rad(a)) + 1e-9 ? b : a));
    const lowDeg = gaps.reduce((a, b) => (Math.sin(rad(b)) < Math.sin(rad(a)) - 1e-9 ? b : a));
    return { slots, piDeg, lowDeg, overbonded: bonded > p.sigma };
}

// Atom glyph on the grid: a dot for carbon, a Lewis structure for heteroatoms
function atomGlyph(type, site, placed, small) {
    const [x, y] = [site.x, -site.y];
    if (type === 'C') return `<circle class="el-C" cx="${x}" cy="${y}" r="${small ? 0.13 : 0.2}"/>`;
    const { slots, piDeg, overbonded } = placedSlots(site, type, placed);
    return lewisGlyph(type, x, y, slots, piDeg, overbonded);
}

function renderLattice() {
    const { ids, types, bonds, orbitals, charges, bondOrders } = result;
    const view = state.view;
    const pos = i => [lattice.sites[ids[i]].x, -lattice.sites[ids[i]].y];
    const placed = new Set(ids);

    // Where to put a label next to atom i: for a carbon along a free lattice
    // direction if there is one, otherwise on the atom itself; for a
    // heteroatom in the lowest gap between its bonds, hydrogens and lone pairs
    const labelSpot = i => {
        const site = lattice.sites[ids[i]];
        const [x, y] = pos(i);
        if (types[i] !== 'C') return offset(x, y, placedSlots(site, types[i], placed).lowDeg, 0.62);
        const k = site.nbs.findIndex(nb => !placed.has(nb));
        return k < 0 ? [x, y] : offset(x, y, site.dirs[k], 0.5);
    };

    bondLayer.innerHTML = bonds.map(([i, j], b) => {
        const [x1, y1] = pos(i);
        const [x2, y2] = pos(j);
        const width = view === 'bonds' ? 0.04 + 0.16 * Math.max(0, bondOrders[b]) : 0.13;
        return `<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" stroke-width="${width}"/>`;
    }).join('');

    let overlay = '';
    let labels = '';
    const orbital = orbitals[selected];
    if (view === 'orbital' && orbital) {
        // Orbital coefficients as circles: area ∝ c², gold for +, blue for −
        const cmax = Math.max(...orbital.c.map(Math.abs));
        overlay = orbital.c.map((c, i) => {
            const r = (0.46 * Math.abs(c)) / cmax;
            if (r < 0.02) return '';
            const [x, y] = pos(i);
            return `<circle class="${c > 0 ? 'pos' : 'neg'}" cx="${x}" cy="${y}" r="${r}"/>`;
        }).join('');
    } else if (view === 'charges') {
        // Net π charge: halo sized by |q|, red for negative, purple for positive
        overlay = charges.map((q, i) => {
            if (Math.abs(q) < 0.005) return '';
            const [x, y] = pos(i);
            const r = 0.2 + 0.3 * Math.min(1, Math.sqrt(Math.abs(q)));
            return `<circle class="${q < 0 ? 'qneg' : 'qpos'}" cx="${x}" cy="${y}" r="${r}"/>`;
        }).join('');
        labels = charges.map((q, i) => text(...labelSpot(i), signed(q), 'hk-value')).join('');
    } else if (view === 'bonds') {
        labels = bonds.map(([i, j], b) => {
            const [x1, y1] = pos(i);
            const [x2, y2] = pos(j);
            return text((x1 + x2) / 2, (y1 + y2) / 2, bondOrders[b].toFixed(2), 'hk-value');
        }).join('');
    }
    overlayLayer.innerHTML = overlay;
    labelLayer.innerHTML = labels;

    if (view === 'numbers') {
        atomLayer.innerHTML = types.map((t, i) => {
            const [x, y] = pos(i);
            const p = ATOM_TYPES[t];
            return `<circle class="el-${p.symbol}" cx="${x}" cy="${y}" r="0.32"/>`
                + text(x, y + 0.01, i + 1, `hk-number el-${p.symbol}`);
        }).join('');
    } else {
        const small = view !== 'orbital' || Boolean(orbital);
        atomLayer.innerHTML = types.map((t, i) => atomGlyph(t, lattice.sites[ids[i]], placed, small)).join('');
    }

    // A short note under the grid explaining the current view
    const notes = {
        orbital: 'Circles show the selected orbital: area ∝ c², gold for +, blue for −.',
        charges: 'Net π charge on each atom: electrons supplied minus π population.',
        bonds: 'π bond orders; line width grows with the bond order.',
        numbers: 'Atom numbers, as used in the exported files.',
    };
    let note = notes[view];
    if (view === 'charges' && ids.length && charges.every(q => Math.abs(q) < 0.005)) {
        note += ' All charges are zero here.';
    }
    if (types.some((t, i) => placedSlots(lattice.sites[ids[i]], t, placed).overbonded)) {
        note += ' Atoms circled in red have more bonds than their structure allows.';
    }
    viewNote.textContent = ids.length ? note : '';
}

// ---------------------------------------------------------------- level diagram

const LV = { width: 290, height: 520, top: 26, bottom: 26, left: 66, right: 200 };
const CLUSTER_PX = 16;      // levels closer than this are drawn side by side
levelsSvg.setAttribute('viewBox', `0 0 ${LV.width} ${LV.height}`);

function arrow(x, y, upward) {
    const s = upward ? -1 : 1;
    return `<path class="hk-electron" d="M${x} ${y - 7 * s}V${y + 7 * s}M${x - 3} ${y + 4 * s}L${x} ${y + 7 * s}L${x + 3} ${y + 4 * s}"/>`;
}

function renderLevels() {
    const { orbitals, levels } = result;
    const parts = [];

    // Energy axis from α − |lo|β (top) to α + hiβ (bottom): β < 0, so bonding
    // levels (x > 0) sit at the bottom. At least ±3, wider with heteroatoms.
    const xs = orbitals.map(o => o.x);
    const lo = Math.min(-3, Math.floor(Math.min(...xs, 0) - 1e-9));
    const hi = Math.max(3, Math.ceil(Math.max(...xs, 0) + 1e-9));
    const scale = (LV.height - LV.top - LV.bottom) / (hi - lo);
    const levelY = x => LV.top + (x - lo) * scale;

    parts.push(`<path class="hk-axis" d="M${LV.left - 8} ${LV.height - 8}V10M${LV.left - 12} 16L${LV.left - 8} 8L${LV.left - 4} 16"/>`);
    parts.push(`<text class="hk-axis-label" x="${LV.left - 18}" y="16" text-anchor="end">E</text>`);
    for (let k = lo; k <= hi; k++) {
        const y = levelY(k);
        parts.push(`<path class="${k === 0 ? 'hk-alpha' : 'hk-tick'}" d="M${LV.left - 12} ${y}H${k === 0 ? LV.width - 4 : LV.left - 4}"/>`);
        parts.push(`<text class="hk-tick-label" x="${LV.left - 16}" y="${y + 4}" text-anchor="end">${energyLabel(k)}</text>`);
    }

    // Levels too close to draw one above the other (arrows would collide) form
    // a cluster: its orbitals are laid out side by side, each at its own energy.
    // Degenerate orbitals are always in the same cluster.
    const clusters = [];
    for (const level of levels) {
        const y = levelY(orbitals[level[0]].x);
        const last = clusters.at(-1);
        if (last && Math.abs(last.y - y) < CLUSTER_PX) last.orbitals.push(...level);
        else clusters.push({ orbitals: [...level] });
        clusters.at(-1).y = y;
    }
    const span = LV.right - LV.left;
    for (const cluster of clusters) {
        const m = cluster.orbitals.length;
        const gap = m > 6 ? 3 : 8;     // squeeze very crowded clusters (large molecules)
        const w = Math.max(4, Math.min(34, (span - (m - 1) * gap) / m));
        const x0 = LV.left + (span - (m * w + (m - 1) * gap)) / 2;
        cluster.orbitals.forEach((i, k) => {
            const o = orbitals[i];
            const y = levelY(o.x);
            const lx = x0 + k * (w + gap);
            const cls = i === selected ? 'hk-level selected' : 'hk-level';
            const tag = o.tag ? `, ${o.tag}` : '';
            parts.push(`<g class="${cls}" data-index="${i}" tabindex="0" role="button"
                aria-label="ψ${i + 1}${tag}: ${energyLabel(o.x)}, ${o.occ} electron${o.occ === 1 ? '' : 's'}"
                aria-pressed="${i === selected}">
                <rect class="hk-hit" x="${lx - 3}" y="${y - 9}" width="${w + 6}" height="18"/>
                <path class="hk-line" d="M${lx} ${y}H${lx + w}"/>
                ${o.occ >= 1 ? arrow(lx + w * (o.occ === 2 ? 0.33 : 0.5), y, true) : ''}
                ${o.occ === 2 ? arrow(lx + w * 0.67, y, false) : ''}
            </g>`);
        });
    }

    // Energy labels on the right: the selected level's always, the others only
    // where they don't collide with a label already placed
    const placed = [];
    const selectedLevel = levels.find(level => level.includes(selected));
    for (const level of [selectedLevel, ...levels.filter(l => l !== selectedLevel)]) {
        if (!level) continue;
        const y = levelY(orbitals[level[0]].x);
        if (placed.some(py => Math.abs(py - y) < 12)) continue;
        placed.push(y);
        const cls = level === selectedLevel ? 'hk-level-label selected' : 'hk-level-label';
        parts.push(`<text class="${cls}" x="${LV.right + 6}" y="${y + 4}">${energyLabel(orbitals[level[0]].x)}</text>`);
    }
    levelsSvg.innerHTML = parts.join('');
}

function select(index, focus = false) {
    if (!result || index < 0 || index >= result.orbitals.length) return;
    selected = index;
    state.selectOffset = index - result.homo;
    renderSelection();
    if (focus) levelsSvg.querySelector(`[data-index="${index}"]`)?.focus();
}

levelsSvg.addEventListener('click', event => {
    const g = event.target.closest('.hk-level');
    if (g) select(Number(g.dataset.index));
});
levelsSvg.addEventListener('keydown', event => {
    const g = event.target.closest('.hk-level');
    if (!g) return;
    const i = Number(g.dataset.index);
    // Up the energy axis means higher energy = larger orbital index
    const moves = { Enter: i, ' ': i, ArrowUp: i + 1, ArrowRight: i + 1, ArrowDown: i - 1, ArrowLeft: i - 1 };
    if (!(event.key in moves)) return;
    event.preventDefault();
    select(moves[event.key], true);
});

// ---------------------------------------------------------------- orbital panel

function renderSelection() {
    renderLattice();
    renderLevels();
    const o = result.orbitals[selected];
    if (!o) {
        orbitalTitle.textContent = 'Orbital';
        orbitalInfo.textContent = '';
        if (viewer) viewer.setOrbital(null);
        return;
    }
    orbitalTitle.innerHTML = `ψ<sub>${selected + 1}</sub>${o.tag ? ` · ${o.tag}` : ''}`;
    orbitalInfo.textContent = `E = ${energyLabel(o.x)} · ${o.occ} electron${o.occ === 1 ? '' : 's'}`;
    if (viewer) viewer.setOrbital(o.c);
}

// ---------------------------------------------------------------- whole update

function build3D(resetView) {
    const { ids, types, bonds } = result;
    const atoms = ids.map((s, i) => ({
        x: lattice.sites[s].x * R_BOND,
        z: -lattice.sites[s].y * R_BOND,
        symbol: ATOM_TYPES[types[i]].symbol,
        zeta: ATOM_TYPES[types[i]].zeta,
    }));
    // Hydrogens fill the atom's free lattice directions, up to its σ valence
    const hydrogens = [];
    const allBonds = bonds.map(([i, j]) => [i, j, false]);
    const placed = new Set(ids);
    ids.forEach((s, i) => {
        const site = lattice.sites[s];
        const free = site.dirs.filter((_, k) => !placed.has(site.nbs[k]));
        const count = Math.max(0, ATOM_TYPES[types[i]].sigma - (3 - free.length));
        for (const deg of free.slice(0, count)) {
            const [ux, uy] = unit(deg);
            allBonds.push([i, hydrogens.length, true]);
            hydrogens.push({ x: atoms[i].x + ux * R_XH, z: atoms[i].z - uy * R_XH });
        }
    });
    viewer.setMolecule({ atoms, hydrogens, bonds: allBonds }, { resetView });
}

function update({ resetView = false } = {}) {
    const n = state.atoms.size;
    const range = chargeRange(state.atoms);
    state.charge = Math.max(range.min, Math.min(range.max, state.charge));
    result = solve(state.atoms, state.charge);
    const count = result.orbitals.length;
    selected = count ? Math.max(0, Math.min(count - 1, result.homo + state.selectOffset)) : -1;

    chargeValue.textContent = signed(state.charge, 0);
    chargeDown.disabled = n === 0 || state.charge <= range.min;
    chargeUp.disabled = n === 0 || state.charge >= range.max;
    for (const button of document.querySelectorAll('.hk-export button')) button.disabled = n === 0;

    if (n === 0) {
        stats.textContent = 'Pick an atom type, then click or drag on the grid to place atoms.';
    } else {
        const { electrons, sumX, orbitals, homo, lumo } = result;
        const beta = Math.abs(sumX) < 5e-4 ? '' : ` ${sumX < 0 ? '−' : '+'} ${fmt(Math.abs(sumX))}β`;
        const energy = electrons === 0 ? '0' : `${multipleOf('α', electrons)}${beta}`;
        const gap = lumo >= 0 && electrons > 0 ? ` · HOMO–LUMO gap ${fmt(orbitals[homo].x - orbitals[lumo].x)}|β|` : '';
        stats.innerHTML = `${n} atom${n === 1 ? '' : 's'} · ${electrons} π electron${electrons === 1 ? '' : 's'}`
            + ` · E<sub>π</sub> = ${energy}${gap}`;
    }

    if (viewer) {
        viewerEmpty.hidden = n > 0;
        build3D(resetView);
    }
    renderSelection();
    saveToUrl();
}

// ---------------------------------------------------------------- shareable URL

// #c=12.13-N1.40&q=1 lists the occupied sites in order (base 36, with the
// atom type after a dash when it isn't carbon) and the charge
function saveToUrl() {
    const params = new URLSearchParams();
    if (state.atoms.size) {
        params.set('c', [...state.atoms].map(([s, t]) => s.toString(36) + (t === 'C' ? '' : `-${t}`)).join('.'));
    }
    if (state.charge) params.set('q', String(state.charge));
    const hash = params.toString();
    history.replaceState(null, '', hash ? `#${hash}` : location.pathname + location.search);
}

function loadFromUrl() {
    const params = new URLSearchParams(location.hash.slice(1));
    if (!params.has('c')) return false;
    state.atoms = new Map();
    for (const entry of params.get('c').split('.')) {
        const [id36, type = 'C'] = entry.split('-');
        const s = parseInt(id36, 36);
        if (Number.isInteger(s) && s >= 0 && s < lattice.sites.length && type in ATOM_TYPES) state.atoms.set(s, type);
    }
    state.charge = parseInt(params.get('q') ?? '0', 10) || 0;
    return true;
}

// ---------------------------------------------------------------- editing

function svgPoint(event) {
    const pt = new DOMPoint(event.clientX, event.clientY).matrixTransform(latticeSvg.getScreenCTM().inverse());
    return { x: pt.x, y: -pt.y };
}

function nearestSite(event, maxDist) {
    const p = svgPoint(event);
    let best = -1;
    let bestD = maxDist * maxDist;
    lattice.sites.forEach((s, i) => {
        const d = (s.x - p.x) ** 2 + (s.y - p.y) ** 2;
        if (d < bestD) { bestD = d; best = i; }
    });
    return best;
}

// A click places the current atom type on an empty site, removes an atom of
// the same type, or changes an atom of another type. Dragging repeats the
// first action over every site the pointer passes.
let paint = null;   // 'add', 'remove' or 'change' while the pointer is down
let pending = false;
const scheduleUpdate = () => {
    if (pending) return;
    pending = true;
    requestAnimationFrame(() => { pending = false; update(); });
};

function applyPaint(i) {
    const current = state.atoms.get(i);
    if (paint === 'add' && current === undefined) state.atoms.set(i, state.tool);
    else if (paint === 'remove' && current !== undefined) state.atoms.delete(i);
    else if (paint === 'change' && current !== undefined && current !== state.tool) state.atoms.set(i, state.tool);
    else return false;
    return true;
}

latticeSvg.addEventListener('pointerdown', event => {
    const i = nearestSite(event, 0.5);
    if (i < 0) return;
    latticeSvg.setPointerCapture(event.pointerId);
    const current = state.atoms.get(i);
    paint = current === undefined ? 'add' : current === state.tool ? 'remove' : 'change';
    applyPaint(i);
    scheduleUpdate();
});

latticeSvg.addEventListener('pointermove', event => {
    const i = nearestSite(event, paint ? 0.4 : 0.5);
    if (i >= 0) {
        hoverRing.setAttribute('cx', lattice.sites[i].x);
        hoverRing.setAttribute('cy', -lattice.sites[i].y);
    }
    hoverRing.setAttribute('visibility', i >= 0 && event.pointerType === 'mouse' ? 'visible' : 'hidden');
    if (paint && i >= 0 && applyPaint(i)) scheduleUpdate();
});

const endPaint = () => { paint = null; };
latticeSvg.addEventListener('pointerup', endPaint);
latticeSvg.addEventListener('pointercancel', endPaint);
latticeSvg.addEventListener('pointerleave', () => hoverRing.setAttribute('visibility', 'hidden'));

// ---------------------------------------------------------------- controls

// Example molecules, grouped
const exampleBox = $('hk-examples');
for (const group of [...new Set(EXAMPLES.map(e => e.group))]) {
    const row = document.createElement('div');
    row.className = 'hk-example-row';
    const label = document.createElement('span');
    label.className = 'hk-row-label';
    label.textContent = group;
    row.append(label);
    for (const ex of EXAMPLES.filter(e => e.group === group)) {
        const button = document.createElement('button');
        button.type = 'button';
        button.className = 'hk-chip';
        button.textContent = ex.name;
        button.addEventListener('click', () => {
            state.atoms = placeOnLattice(ex.points);
            state.charge = 0;
            state.selectOffset = 0;
            update({ resetView: true });
        });
        row.append(button);
    }
    exampleBox.append(row);
}

// Segmented controls: atom palette and grid view
function segmented(container, options, current, onPick) {
    const buttons = options.map(({ value, html, title }) => {
        const button = document.createElement('button');
        button.type = 'button';
        button.innerHTML = html;
        if (title) {
            button.title = title;
            button.setAttribute('aria-label', title);
        }
        button.addEventListener('click', () => {
            for (const b of buttons) b.setAttribute('aria-pressed', String(b === button));
            onPick(value);
        });
        button.setAttribute('aria-pressed', String(value === current));
        container.append(button);
        return button;
    });
}

segmented($('hk-palette'), Object.entries(ATOM_TYPES).map(([type, p]) => ({
    value: type,
    html: paletteIcon(type),
    title: `${describeType(type)}, as in ${p.example}`,
})), state.tool, type => { state.tool = type; });

segmented($('hk-view'), [
    { value: 'orbital', html: 'Orbital' },
    { value: 'charges', html: 'Charges' },
    { value: 'bonds', html: 'Bond orders' },
    { value: 'numbers', html: 'Numbering' },
], state.view, view => { state.view = view; renderLattice(); });

$('hk-clear').addEventListener('click', () => {
    state.atoms = new Map();
    state.charge = 0;
    state.selectOffset = 0;
    update({ resetView: true });
});
chargeDown.addEventListener('click', () => { state.charge -= 1; update(); });
chargeUp.addEventListener('click', () => { state.charge += 1; update(); });
$('hk-iso').addEventListener('input', event => viewer?.setIsovalue(Number(event.target.value)));

// Parameter table in the help section, generated so it always matches the code
$('hk-params').innerHTML = Object.entries(ATOM_TYPES).map(([type, p]) =>
    `<tr><td>${paletteIcon(type)}</td><td>${p.symbol} with ${p.structure}<br><span class="hk-example">e.g. ${p.example}</span></td>`
    + `<td>${p.electrons}</td><td>${signed(p.h, 1).replace('+', '')}</td><td>${p.k.toFixed(1)}</td></tr>`).join('');

// ---------------------------------------------------------------- export

function download(filename, content, type) {
    const url = URL.createObjectURL(new Blob([content], { type }));
    const a = document.createElement('a');
    a.href = url;
    a.download = filename;
    document.body.append(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
}

$('hk-export-matrix').addEventListener('click', () => download('huckel-matrix.csv', matrixCSV(result), 'text/csv'));
$('hk-export-results').addEventListener('click', () => download('huckel-results.csv', resultsCSV(result), 'text/csv'));
$('hk-export-python').addEventListener('click', () => download('huckel.py', pythonScript(result), 'text/x-python'));
$('hk-copy-python').addEventListener('click', async event => {
    const button = event.currentTarget;
    try {
        await navigator.clipboard.writeText(pythonScript(result));
        button.textContent = 'Copied';
    } catch {
        button.textContent = 'Copy failed';
    }
    setTimeout(() => { button.textContent = 'Copy Python'; }, 1500);
});

if (!loadFromUrl()) state.atoms = placeOnLattice(EXAMPLES.find(e => e.name === 'Benzene').points);
update({ resetView: true });
