// Hückel playground page: draw a π system on a honeycomb lattice, see its
// Hückel energy levels E = α + xβ, and click a level to view that orbital in
// 3D. The lattice and the solver live in huckel-core.js.

import {
    HALF_W, HALF_H, EXAMPLES, lattice, unit, placeOnLattice, solve, fmt, energyLabel, multipleOf,
} from './huckel-core.js';
import { createViewer } from './huckel-viewer.js';

const R_CC = 2.63;          // C–C bond length (bohr), for the 3D model
const R_CH = 2.06;          // C–H bond length (bohr)

// ---------------------------------------------------------------- state

const state = {
    atoms: new Set(),
    charge: 0,
    selectOffset: 0,    // selected orbital, relative to the HOMO
};
let result = null;
let selected = -1;

const latticeSvg = document.getElementById('hk-lattice');
const levelsSvg = document.getElementById('hk-levels');
const stats = document.getElementById('hk-stats');
const chargeValue = document.getElementById('hk-charge-value');
const chargeDown = document.getElementById('hk-charge-down');
const chargeUp = document.getElementById('hk-charge-up');
const orbitalTitle = document.getElementById('hk-orbital-title');
const orbitalInfo = document.getElementById('hk-orbital-info');
const viewerEmpty = document.getElementById('hk-viewer-empty');
const isoInput = document.getElementById('hk-iso');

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
        <g class="hk-lobes"></g>
        <g class="hk-bonds"></g>
        <g class="hk-atoms"></g>
        <circle class="hk-hover" r="0.34" visibility="hidden"/>`;
}
const bondLayer = latticeSvg.querySelector('.hk-bonds');
const lobeLayer = latticeSvg.querySelector('.hk-lobes');
const atomLayer = latticeSvg.querySelector('.hk-atoms');
const hoverRing = latticeSvg.querySelector('.hk-hover');

function renderLattice() {
    const { ids, bonds, orbitals } = result;
    const at = i => lattice.sites[ids[i]];
    bondLayer.innerHTML = bonds.map(([i, j]) =>
        `<line x1="${at(i).x}" y1="${-at(i).y}" x2="${at(j).x}" y2="${-at(j).y}"/>`).join('');

    // Orbital coefficients as circles: area ∝ c², gold for +, blue for −
    const orbital = orbitals[selected];
    if (orbital) {
        const cmax = Math.max(...orbital.c.map(Math.abs));
        lobeLayer.innerHTML = orbital.c.map((c, i) => {
            const r = (0.46 * Math.abs(c)) / cmax;
            if (r < 0.02) return '';
            return `<circle class="${c > 0 ? 'pos' : 'neg'}" cx="${at(i).x}" cy="${-at(i).y}" r="${r}"/>`;
        }).join('');
    } else {
        lobeLayer.innerHTML = '';
    }
    atomLayer.innerHTML = ids.map((_, i) =>
        `<circle cx="${at(i).x}" cy="${-at(i).y}" r="${orbital ? 0.13 : 0.2}"/>`).join('');
}

// ---------------------------------------------------------------- level diagram

const LV = { width: 290, height: 520, top: 26, bottom: 26, left: 66, right: 200 };
const LV_SCALE = (LV.height - LV.top - LV.bottom) / 6;     // x from −3 to 3
const levelY = x => LV.height / 2 + x * LV_SCALE;           // β < 0: bonding at the bottom
const CLUSTER_PX = 16;      // levels closer than this are drawn side by side
levelsSvg.setAttribute('viewBox', `0 0 ${LV.width} ${LV.height}`);

function arrow(x, y, upward) {
    const s = upward ? -1 : 1;
    return `<path class="hk-electron" d="M${x} ${y - 7 * s}V${y + 7 * s}M${x - 3} ${y + 4 * s}L${x} ${y + 7 * s}L${x + 3} ${y + 4 * s}"/>`;
}

function renderLevels() {
    const { orbitals, levels } = result;
    const parts = [];

    // Axis with reference energies α + kβ
    parts.push(`<path class="hk-axis" d="M${LV.left - 8} ${LV.height - 8}V10M${LV.left - 12} 16L${LV.left - 8} 8L${LV.left - 4} 16"/>`);
    parts.push(`<text class="hk-axis-label" x="${LV.left - 18}" y="16" text-anchor="end">E</text>`);
    for (let k = -3; k <= 3; k++) {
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

function update({ resetView = false } = {}) {
    const n = state.atoms.size;
    state.charge = Math.max(-n, Math.min(n, state.charge));
    result = solve(state.atoms, state.charge);
    const count = result.orbitals.length;
    selected = count ? Math.max(0, Math.min(count - 1, result.homo + state.selectOffset)) : -1;

    chargeValue.textContent = state.charge > 0 ? `+${state.charge}` : state.charge < 0 ? `−${-state.charge}` : '0';
    chargeDown.disabled = n === 0 || state.charge <= -n;
    chargeUp.disabled = n === 0 || state.charge >= n;

    if (n === 0) {
        stats.textContent = 'Click or drag on the grid to place carbon atoms.';
    } else {
        const { electrons, sumX, orbitals, homo, lumo } = result;
        const beta = Math.abs(sumX) < 5e-4 ? '' : ` ${sumX < 0 ? '−' : '+'} ${fmt(Math.abs(sumX))}β`;
        const energy = electrons === 0 ? '0' : `${multipleOf('α', electrons)}${beta}`;
        const gap = lumo >= 0 && electrons > 0 ? ` · HOMO–LUMO gap ${fmt(orbitals[homo].x - orbitals[lumo].x)}|β|` : '';
        stats.innerHTML = `${n} carbon${n === 1 ? '' : 's'} · ${electrons} π electron${electrons === 1 ? '' : 's'}`
            + ` · E<sub>π</sub> = ${energy}${gap}`;
    }

    if (viewer) {
        viewerEmpty.hidden = n > 0;
        const { ids, bonds } = result;
        const carbons = ids.map(s => ({ x: lattice.sites[s].x * R_CC, z: -lattice.sites[s].y * R_CC }));
        const hydrogens = [];
        const allBonds = bonds.map(([i, j]) => [i, j, false]);
        const placed = new Set(ids);
        ids.forEach((s, i) => {
            const site = lattice.sites[s];
            site.dirs.forEach((deg, k) => {
                if (placed.has(site.nbs[k])) return;
                const [ux, uy] = unit(deg);
                allBonds.push([i, hydrogens.length, true]);
                hydrogens.push({ x: carbons[i].x + ux * R_CH, z: carbons[i].z - uy * R_CH });
            });
        });
        viewer.setMolecule({ carbons, hydrogens, bonds: allBonds }, { resetView });
    }
    renderSelection();
    saveToUrl();
}

// ---------------------------------------------------------------- shareable URL

// #c=12.13.40&q=1 lists the occupied sites and the charge
function saveToUrl() {
    const ids = [...state.atoms].sort((a, b) => a - b);
    const params = new URLSearchParams();
    if (ids.length) params.set('c', ids.map(i => i.toString(36)).join('.'));
    if (state.charge) params.set('q', String(state.charge));
    const hash = params.toString();
    history.replaceState(null, '', hash ? `#${hash}` : location.pathname + location.search);
}

function loadFromUrl() {
    const params = new URLSearchParams(location.hash.slice(1));
    if (!params.has('c')) return false;
    state.atoms = new Set(params.get('c').split('.')
        .map(s => parseInt(s, 36))
        .filter(i => Number.isInteger(i) && i >= 0 && i < lattice.sites.length));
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

let paint = null;   // 'add' or 'remove' while the pointer is down
let pending = false;
const scheduleUpdate = () => {
    if (pending) return;
    pending = true;
    requestAnimationFrame(() => { pending = false; update(); });
};

latticeSvg.addEventListener('pointerdown', event => {
    const i = nearestSite(event, 0.5);
    if (i < 0) return;
    latticeSvg.setPointerCapture(event.pointerId);
    paint = state.atoms.has(i) ? 'remove' : 'add';
    if (paint === 'add') state.atoms.add(i);
    else state.atoms.delete(i);
    scheduleUpdate();
});

latticeSvg.addEventListener('pointermove', event => {
    const i = nearestSite(event, paint ? 0.4 : 0.5);
    if (i >= 0) {
        hoverRing.setAttribute('cx', lattice.sites[i].x);
        hoverRing.setAttribute('cy', -lattice.sites[i].y);
    }
    hoverRing.setAttribute('visibility', i >= 0 && event.pointerType === 'mouse' ? 'visible' : 'hidden');
    if (!paint || i < 0) return;
    const has = state.atoms.has(i);
    if (paint === 'add' && !has) state.atoms.add(i);
    else if (paint === 'remove' && has) state.atoms.delete(i);
    else return;
    scheduleUpdate();
});

const endPaint = () => { paint = null; };
latticeSvg.addEventListener('pointerup', endPaint);
latticeSvg.addEventListener('pointercancel', endPaint);
latticeSvg.addEventListener('pointerleave', () => hoverRing.setAttribute('visibility', 'hidden'));

// ---------------------------------------------------------------- controls

const exampleBar = document.getElementById('hk-examples');
for (const ex of EXAMPLES) {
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
    exampleBar.append(button);
}

document.getElementById('hk-clear').addEventListener('click', () => {
    state.atoms = new Set();
    state.charge = 0;
    state.selectOffset = 0;
    update({ resetView: true });
});
chargeDown.addEventListener('click', () => { state.charge -= 1; update(); });
chargeUp.addEventListener('click', () => { state.charge += 1; update(); });
isoInput.addEventListener('input', () => viewer?.setIsovalue(Number(isoInput.value)));

if (!loadFromUrl()) state.atoms = placeOnLattice(EXAMPLES.find(e => e.name === 'Benzene').points);
update({ resetView: true });
