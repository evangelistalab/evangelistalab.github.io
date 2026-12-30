// The panel with the 3D view: what it shows, its caption, and its controls.

import { $, el, fixed, markPicked, percent, signed, tellValue, wavenumber } from './dom.js';
import { bondName, electronvolts, flowName, keyOf, nanometers, orbitalName, spinName, stateName } from './names.js';
import { createViewer } from './viewer.js';
import { KJ } from '../engine/index.js';

const PAIRS = { most: 4, weight: 0.02 };                // natural orbitals worth a button
// The buttons for fields of the whole molecule
const FIELDS = new Map([['density', 'total'], ['spin-density', 'spin'], ['potential', 'potential']]);
const stillness = window.matchMedia('(prefers-reduced-motion: reduce)');

// Different things need different isovalues: remember one for each kind
const isovalues = { orbital: 0.05, total: 0.05, spin: 0.02, potential: 0.002, pair: 0.04, change: 0.004 };
const kindOf = what => (what.density ?? (what.change ? 'change' : what.state !== undefined ? 'pair' : 'orbital'));

// evaluate(what, box) resolves to { fields, potential }, and tell(what) is called
// when something else is shown, or null
export function createView(evaluate, tell) {
    const viewer = createViewer($('viewer'), on => { $('reset').hidden = !on; });
    let result = null;
    let shown = null;
    let plain = false;              // does the user want to see only the molecule?
    let drawn = null;               // the fields in the view, with what they are and the box
    let latest = 0;                 // id of the latest field asked for
    let waiting = false;            // for a field
    let next = null;                // only the newest request waits its turn
    const swing = { playing: true, amplitude: 0.7, arrows: false };
    let route = null;               // the path that the atoms are on
    let traveling = true;           // along it
    let resting = false;            // did rest() stop what moves?
    let frames = null;              // { flow, list }: the fields of an orbital that moves, at the points of the path

    function send() {
        waiting = true;
        const { frame, id, what, box } = next;
        if (frames) frames.asked = frame;
        next = null;
        evaluate(what, box).then(answer => receive(id, answer));
    }

    function receive(id, { fields, potential }) {
        waiting = false;
        if (id === latest && frames) {
            [frames.list[frames.asked]] = fields;
            viewer.setFrames(frames.list, isovalues.orbital);
            askFrame();
        } else if (id === latest) {
            drawn = fields.length ? { what: shown, fields, potential, box: viewer.getBox() } : null;
            const range = viewer.setFields(fields, isovalues[kindOf(shown)], potential);
            $('scale').hidden = !range;
            range?.forEach((v, k) => { $('scale').querySelectorAll('span')[k].textContent = `${signed(v * KJ, 0)}${k ? ' kJ/mol' : ''}`; });
            $('halves').hidden = fields.length < 2;
        }
        if (next) send();
    }

    function show(what) {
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
            setIsovalue(isovalues[kindOf(what)]);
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
    }

    // Get the fields of an orbital at all points of the path, one after the other, those from here on first
    function follow(flow) {
        if (flow === null) {
            frames = null;
            return;
        }
        setIsovalue(isovalues.orbital);
        frames = frames?.flow === flow && frames.route === route ? frames : { flow, route, list: new Array(route.points.length).fill(null) };
        viewer.setFrames(frames.list, isovalues.orbital);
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
        $('shown').textContent = shown ? caption(shown) : result ? 'Select an orbital under Orbitals to see it here' : '';
        $('shown').classList.toggle('qc-idle', !shown);
        $('hide').hidden = !shown;
        if (shown) $('hide').title = $('hide').ariaLabel = nameHiding(shown);
        $('signs').hidden = shown?.orbital === undefined && shown?.local === undefined;
        $('isovalue').disabled = !shown;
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

    function setIsovalue(value) {
        $('isovalue').value = Math.log10(value);
        const text = value.toFixed(value < 0.0095 ? 4 : 3);
        tellValue('isovalue', text, `${text} ${shown?.density || shown?.change ? 'electrons per cubic bohr' : 'atomic units, the size of the orbital on this surface'}`);
    }
    $('isovalue').addEventListener('input', () => {
        const value = 10 ** Number($('isovalue').value);
        setIsovalue(value);
        if (!shown || shown.mode !== undefined) return;
        isovalues[kindOf(shown)] = value;
        viewer.setIsovalue(value);
    });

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
        highlight: viewer.highlight,
        takePicture: viewer.takePicture,
        // { what, fields, potential, box, caption }, or null
        getFields: () => drawn && { ...drawn, caption: caption(drawn.what) },
        setMolecule: viewer.setMolecule,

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
