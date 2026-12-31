// The panel with the 3D view: what it shows, its caption, and its controls.

import { findContour } from './contours.js';
import { $, el, fixed, markPicked, percent, signed, wavenumber } from './dom.js';
import { bondName, electronvolts, flowName, keyOf, nanometers, orbitalName, spinName, stateName } from './names.js';
import { createViewer } from './viewer.js';
import { KJ } from '../engine/index.js';

const PAIRS = { most: 4, weight: 0.02 };                // natural orbitals worth a button
// The buttons for fields of the whole molecule
const FIELDS = new Map([['density', 'total'], ['spin-density', 'spin'], ['potential', 'potential']]);
const stillness = window.matchMedia('(prefers-reduced-motion: reduce)');

// How much of a density its surface holds, in percent: the most and the least, and what a button changes
const [MOST, LEAST, STEP] = [95, 50, 5];
const SURFACE = 0.002;          // the density on the surface for the potential, as is usual for the size of a molecule
const WIDER = { by: 4, most: 12 };                      // bohr around the box, for what is larger
const kindOf = what => (what.density ?? (what.change ? 'change' : what.state !== undefined ? 'pair' : 'orbital'));
const WHOLE = { orbital: 'the orbital', total: 'the electrons', potential: 'the electrons', spin: 'the spin density', pair: 'each orbital', change: 'the change' };

// evaluate(what, box) resolves to { fields, potential }, and tell(what) is called
// when something else is shown, or null
export function createView(evaluate, tell) {
    const viewer = createViewer($('viewer'), on => { $('reset').hidden = !on; });
    let result = null;
    let shown = null;
    let plain = false;              // does the user want to see only the molecule?
    let home = [];                  // the atoms that what is shown belongs to
    let draft = null;               // others that are there now, which the user is writing or has picked: { atoms, name, before: what was shown }
    const shares = { orbital: 85, total: 95 };          // the first is for all but the total density
    let drawn = null;               // the fields in the view, with what they are, the box and their contours
    let latest = 0;                 // id of the latest field asked for
    let waiting = false;            // for a field
    let next = null;                // only the newest request waits its turn
    const swing = { playing: true, amplitude: 0.7, arrows: false };
    let route = null;               // the path that the atoms are on
    let traveling = true;           // along it
    let resting = false;            // did rest() stop what moves?
    let frames = null;              // { flow, list, contours }: the fields of an orbital that moves, at the points of the path

    function send() {
        waiting = true;
        const { frame, id, what, box } = next;
        if (frames) frames.asked = frame;
        next = null;
        evaluate(what, box).then(answer => receive(id, answer, { what, box }));
    }

    function receive(id, { fields, potential }, { what, box }) {
        waiting = false;
        if (id === latest && frames) {
            [frames.list[frames.asked]] = fields;
            if (fields.length) frames.contours[frames.asked] = contourOf(fields[0], what, box, route.points[frames.asked].atoms);
            drawFrames();
            askFrame();
        } else if (id === latest) {
            if (fields.length) draw({ what, fields, potential, box });
            else clearFields();
        }
        if (next) send();
    }

    // The surface of a field for the share that the user chose
    function contourOf(field, what, box, atoms = result.atoms) {
        const kind = kindOf(what);
        const electrons = result.orbitals.reduce((sum, { no }) => sum + no, 0) * (result.restricted ? 2 : 1);
        return findContour(field, box, {
            square: ['orbital', 'pair'].includes(kind),
            total: { orbital: 1, pair: 1, total: electrons, potential: electrons }[kind] ?? null,
            ...(kind === 'potential' ? { level: SURFACE } : { share: shareOf(kind) / 100 }),
            balls: viewer.getBalls(atoms),
        });
    }
    const shareOf = kind => shares[kind] ?? shares.orbital;

    // Draw fields, or first ask for them in a larger box if they go on outside of this one
    function draw({ what, fields, potential, box }) {
        const contours = fields.map(field => contourOf(field, what, box));
        const { half } = viewer.getBox();
        if (contours.some(c => c.cut) && box.half[0] < half[0] + WIDER.most) {
            next = { id: latest, what, box: { ...box, half: box.half.map(h => h + WIDER.by) } };
            return;
        }
        drawn = { what, fields, potential, box, contours };
        const range = viewer.setFields(fields, contours, box, potential);
        $('scale').hidden = !range;
        range?.forEach((v, k) => { $('scale').querySelectorAll('span')[k].textContent = `${signed(v * KJ, 0)}${k ? ' kJ/mol' : ''}`; });
        $('halves').hidden = fields.length < 2;
        tellSurface();
    }

    function drawFrames() {
        viewer.setFrames(frames.list, frames.contours.map(c => c?.level));
        tellSurface();
    }

    function show(what) {
        if (draft) goHome();
        const moving = what.mode !== undefined;
        const going = what.point !== undefined;
        // Keep following an orbital from point to point
        if (going) what = { ...what, flow: (what.flow === undefined ? shown?.flow : what.flow) ?? null };
        // Picking the same mode again stops it, or lets it go on
        if (moving && shown?.mode === what.mode) return setSwing({ playing: !swing.playing });
        if (going) {
            if (shown?.mode !== undefined) viewer.vibrate(null);
            if (route !== result.path) viewer.travel(result.path.points.map(p => p.atoms), result.atoms, arrive);
            route = result.path;
        } else {
            leavePath();
            if (shown?.mode !== undefined || moving) viewer.vibrate(moving ? result.vibrations.modes[what.mode].displacements : null);
        }
        const before = shown;
        shown = what;
        plain = false;
        resting = false;
        latest++;                   // forget a field that is still on its way
        next = null;
        if (going) {
            clearFields();
            // An orbital joins the atoms where they are
            const here = before?.point === what.point && before.flow !== what.flow;
            if (!here) viewer.setTravel({ at: what.point });
            setTraveling((here ? traveling : Boolean(what.playing)) && !stillness.matches);
            follow(what.flow);
        } else if (moving) {
            clearFields();
            if (!stillness.matches) setSwing({ playing: true });
        } else {
            next = { id: latest, what, box: viewer.getBox() };
            if (!waiting) send();
        }
        describe();
        return undefined;
    }

    // Show only the molecule
    function hide() {
        leavePath();
        if (shown?.mode !== undefined) viewer.vibrate(null);
        shown = null;
        resting = false;
        latest++;                   // forget a field that is still on its way
        next = null;
        clearFields();
        describe();
    }

    function setMolecule(atoms, options) {
        [home, draft] = [atoms, null];
        viewer.setMolecule(atoms, options);
    }

    function goHome() {
        draft = null;
        viewer.setMolecule(home, { keepSize: true });
    }

    // Show atoms that have no results yet, or with null go back to those before, and to what was shown of them
    function preview(atoms, name = 'New geometry, not calculated yet') {
        if (atoms) {
            const before = draft ? draft.before : shown;
            if (shown) hide();
            draft = { atoms, name, before };
            viewer.setMolecule(atoms, { keepSize: true });
        } else if (draft) {
            const { before } = draft;
            goHome();
            if (before) return show(before);
        }
        return describe();
    }

    // The user picked something. What is there already goes away, except for a vibration, which stops, and
    // a path, which has buttons of its own.
    function pick(what) {
        const stays = what.mode !== undefined || what.point !== undefined;
        if (stays || !shown || keyOf(shown) !== keyOf(what)) return show(what);
        plain = true;
        return hide();
    }

    // Stop what moves, or let it go on if this has stopped it
    function rest(on) {
        const [moving, going] = [shown?.mode !== undefined, shown?.point !== undefined];
        if (on ? !(moving ? swing.playing : going && traveling) : !resting) return;
        if (moving) setSwing({ playing: !on });
        else if (going) setTraveling(!on);
        resting = on;
    }

    // The atoms went on to a point of the path
    function arrive(point) {
        shown = { point, flow: shown.flow };
        describe();
        tellSurface();
    }

    // Get the fields of an orbital at all points of the path, one after the other, those from here on first
    function follow(flow) {
        if (flow === null) {
            frames = null;
            return;
        }
        const none = () => new Array(route.points.length).fill(null);
        if (frames?.flow !== flow || frames.route !== route) frames = { flow, route, list: none(), contours: none() };
        drawFrames();
        askFrame();
    }

    function askFrame() {
        const { list } = frames;
        const k = [...list.keys()].map(i => (i + shown.point) % list.length).find(i => !list[i]);
        if (k === undefined) return;
        next = { id: latest, what: { flow: frames.flow, point: route.points[k].index }, box: viewer.getBox(), frame: k };
        if (!waiting) send();
    }

    function leavePath() {
        if (route) {
            viewer.travel(null, result.atoms);
            clearFields();
        }
        route = null;
        frames = null;
    }

    function clearFields() {
        drawn = null;
        viewer.clearFields();
        $('halves').hidden = true;
        $('scale').hidden = true;
    }

    function describe() {
        markPicked(...(shown ? [keyOf(shown)] : []), ...(typeof shown?.flow === 'number' ? [`flow-${shown.flow}`] : []));
        const [moving, going] = [shown?.mode !== undefined, shown?.point !== undefined];
        $('iso').hidden = moving || (going && shown.flow === null);
        $('motion').hidden = !moving;
        $('travel').hidden = !going;
        if (going) {
            $('place').max = result.path.points.length - 1;
            $('place').value = shown.point;
            $('place').setAttribute('aria-valuetext', `Point ${shown.point + 1} of ${result.path.points.length}. ${caption(shown)}`);
        }
        $('pairs').hidden = shown?.state === undefined;
        $('shown').textContent = shown ? caption(shown) : draft ? draft.name : result ? 'Select an orbital under Orbitals to see it here' : '';
        $('shown').classList.toggle('qc-idle', !shown);
        $('iso').classList.toggle('qc-off', !shown);
        $('hide').hidden = !shown;
        if (shown) $('hide').title = $('hide').ariaLabel = nameHiding(shown);
        $('signs').hidden = shown?.orbital === undefined && shown?.local === undefined;
        if (shown && !$('iso').hidden) tellShare();
        for (const id of FIELDS.keys()) $(id).disabled = !result;
        if (shown?.state !== undefined) drawPairs();
        tell(shown);
    }

    function caption({ orbital, local, spin, density, mode, state, point, flow }) {
        if (point !== undefined) {
            const { points } = result.path;
            const where = { 0: 'Start', [points.length - 1]: 'End', [points.findIndex(p => p.s === 0)]: 'Transition state' }[point] ?? 'On the path';
            const name = flow === null ? '' : `${flowName(result.path.orbitals[flow], result.atoms)}${spinName(result.path.orbitals[flow].spin, result.restricted)} · `;
            return `${name}${where} · ${fixed((points[point].energy - points[0].energy) * KJ, 1)} kJ/mol`;
        }
        if (mode !== undefined) return `Mode ${mode + 1} · ${wavenumber(result.vibrations.modes[mode].frequency)} cm⁻¹`;
        if (density) return { total: 'Electron density', spin: 'Spin density (α − β)', potential: 'Electrostatic potential on a surface of constant density' }[density];
        if (state !== undefined) {
            const { energy, strength, spin: kind } = result.excited.states[state];
            return `State ${stateName(result.excited, state)} · ${electronvolts(energy)} eV · ${nanometers(energy)} nm`
                + (kind === 'triplet' ? '' : ` · f = ${fixed(strength, result.excited.edge ? 4 : 3)}`);
        }
        if (local !== undefined) {
            const found = result.bonding.orbitals[spin][local];
            return `${bondName(found, result.atoms)}${spinName(spin, result.restricted)} · ${fixed(found.energy, 4)} Eh`;
        }
        const { eps, no } = result.orbitals[spin];
        return `Orbital ${orbital + 1}${spinName(spin, result.restricted)} · ${orbitalName(orbital, no)} · ${fixed(eps[orbital], 4)} Eh`;
    }

    // What the button next to the caption does
    function nameHiding({ density, mode, state, change, point, flow }) {
        if (point !== undefined && flow === null) return 'Leave the reaction path';
        if (mode !== undefined) return 'Stop showing the vibration';
        if (density) return `Hide the ${{ total: 'electron density', spin: 'spin density', potential: 'electrostatic potential' }[density]}`;
        if (state !== undefined) return change ? 'Hide the density change' : 'Hide the hole and the electron';
        return 'Hide the orbital';
    }

    // Buttons for the pairs of natural orbitals of a state, and its density change
    function drawPairs() {
        const { state } = shown;
        const pairs = result.excited.pairs[state].filter((p, k) => k === 0 || (k < PAIRS.most && p.weight > PAIRS.weight));
        const chip = (label, title, what, on) => {
            const button = el('button', { type: 'button', className: 'qc-chip', title }, label);
            button.setAttribute('aria-pressed', on);
            button.addEventListener('click', () => (on ? pick(shown) : show({ state, ...what })));
            return button;
        };
        $('pairs').replaceChildren(
            ...pairs.map(({ spin, weight }, pair) => chip(`Pair ${pair + 1}${spinName(spin, result.restricted)}: ${percent(weight)}`,
                'Natural transition orbitals: the electron leaves the hole and enters the other', { pair }, shown.pair === pair)),
            chip('Density change', 'Where electrons go (gold) and where they come from (blue)', { change: true }, Boolean(shown.change)),
        );
    }

    // ------------------------------------------------------------ controls

    // Which share of what the surface holds, and the buttons for it
    function tellShare() {
        const kind = kindOf(shown);
        const isFixed = kind === 'potential';
        for (const [id, limit] of [['less', LEAST], ['larger', MOST]]) {
            $(id).hidden = isFixed;
            $(id).setAttribute('aria-disabled', shareOf(kind) === limit);
        }
        $('iso').classList.remove('qc-inside');
        $('share').textContent = isFixed ? '' : `${shareOf(kind)}%`;
        $('held').textContent = `of ${WHOLE[kind]}`;
        $('isovalue').textContent = '';
    }

    // The isovalues of what is there now, for other programs
    function tellSurface() {
        const contours = (frames ? [frames.contours[shown.point]] : drawn?.contours ?? []).filter(Boolean);
        if (!contours.length) return;
        const kind = kindOf(shown);
        const most = Math.max(...contours.map(c => c.share));
        // Is it larger than asked for, to be outside of the atoms?
        const isInside = kind !== 'potential' && most > shareOf(kind) / 100 + 0.005;
        if (isInside || kind === 'potential') $('share').textContent = most > 0.995 ? '>99%' : percent(most);
        if (isInside) for (const id of ['less', 'larger']) $(id).hidden = true;
        $('iso').classList.toggle('qc-inside', isInside);
        const levels = [...new Set(contours.map(({ level }) => (level < 0.01 ? level.toPrecision(2) : level.toFixed(3))))];
        $('isovalue').textContent = isInside ? 'less is inside the atoms' : `isovalue ${levels.join(', ')}`;
    }

    for (const [id, step] of [['less', -STEP], ['larger', STEP]]) {
        $(id).addEventListener('click', () => {
            if ($(id).ariaDisabled === 'true') return;
            const kind = kindOf(shown);
            shares[kind === 'total' ? 'total' : 'orbital'] += step;
            tellShare();
            if (frames) {
                frames.contours = frames.list.map((field, k) => field && contourOf(field, shown, viewer.getBox(), route.points[k].atoms));
                drawFrames();
            } else if (drawn) {
                draw(drawn);
                if (next && !waiting) send();
            }
        });
    }

    function setSwing(changes) {
        Object.assign(swing, changes);
        viewer.setSwing(swing);
        $('play').textContent = swing.playing ? 'Stop' : 'Play';
        $('arrows').setAttribute('aria-pressed', swing.arrows);
        $('amplitude').value = swing.amplitude;
        $('amplitude').setAttribute('aria-valuetext', `${fixed(swing.amplitude, 2)} bohr`);
    }
    $('play').addEventListener('click', () => {
        resting = false;
        setSwing({ playing: !swing.playing });
    });
    $('arrows').addEventListener('click', () => setSwing({ arrows: !swing.arrows }));
    $('amplitude').addEventListener('input', () => setSwing({ amplitude: Number($('amplitude').value) }));
    // Without motion, arrows tell how the atoms move
    setSwing(stillness.matches ? { playing: false, arrows: true } : {});

    function setTraveling(on) {
        traveling = on;
        viewer.setTravel({ playing: on });
        $('go').textContent = on ? 'Stop' : 'Play';
    }
    $('go').addEventListener('click', () => {
        resting = false;
        setTraveling(!traveling);
    });
    $('place').addEventListener('input', () => show({ point: Number($('place').value) }));

    $('labels').addEventListener('click', () => {
        const on = $('labels').getAttribute('aria-pressed') !== 'true';
        $('labels').setAttribute('aria-pressed', on);
        viewer.setLabels(on);
    });
    for (const [id, density] of FIELDS) {
        $(id).dataset.key = keyOf({ density });
        $(id).addEventListener('click', () => pick({ density }));
    }
    // First the orbital that moves along a path, and then the path
    $('hide').addEventListener('click', () => {
        if (typeof shown.flow === 'number') return show({ point: shown.point, flow: null });
        plain = true;
        hide();
        $('labels').focus({ preventScroll: true });       // this button is gone
        return undefined;
    });

    $('reset').addEventListener('click', () => {
        viewer.reset();
        $('viewer').querySelector('canvas').focus({ preventScroll: true });       // this button is gone
    });

    const panel = $('viewer').closest('.qc-view');
    // Where the view is above the results, only its caption stays, for more room below
    $('fold').addEventListener('click', () => {
        const folded = panel.classList.toggle('qc-folded');
        $('fold').setAttribute('aria-expanded', !folded);
        $('fold').textContent = folded ? 'Show' : 'Fold';
        $('fold').setAttribute('aria-label', `${$('fold').textContent} the 3D view`);
    });

    // How much of the window it takes there, for scf.css
    new ResizeObserver(() => document.documentElement.style.setProperty('--qc-view', `${panel.offsetHeight + 8}px`)).observe(panel);

    return {
        show,
        pick,
        rest,
        isPlain: () => plain,
        // Results do not know the atoms of a draft
        highlight: atoms => viewer.highlight(draft ? [] : atoms),
        preview,
        getDraft: () => draft?.atoms ?? null,
        takePicture: viewer.takePicture,
        // { what, fields, potential, box, caption }, or null
        getFields: () => drawn && { ...drawn, caption: caption(drawn.what) },
        setMolecule,

        // What is shown of a path or the vibrations: a number, or undefined
        getPoint: () => shown?.point,
        getMode: () => shown?.mode,

        // The engine has the orbitals of a new result
        setResult(value) {
            result = value;
            $('spin-density').hidden = result.restricted;
            describe();
        },

        // Forget the result: its orbitals are gone
        clear() {
            hide();
            result = null;
            describe();
        },
    };
}
