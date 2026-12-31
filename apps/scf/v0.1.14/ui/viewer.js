// 3D viewer for the SCF app: a ball-and-stick molecule that can swing along a normal
// mode or go along a path, and orbitals or densities drawn as gold (+) and blue (−) isosurfaces, one or
// two side by side, or as one colored by the electrostatic potential. Same look as the other apps. Lengths are in bohr.

import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { GOLD, SIZE, colorsOf, createSurfaces, refine } from './surfaces.js';
import { BOHR, bondLimit, findBonds } from '../engine/index.js';

// Colors of the elements; a neutral gray for the rest
const COLORS = {
    H: 0xdedede, C: 0x555555, N: 0x3050f8, O: 0xd62828, F: 0x4caf50, S: 0xd8c020, Cl: 0x30b030, He:
    0xc8f0f0, Li: 0xb070e0, Be: 0xa8c840, B: 0xe8a0a0, Ne: 0x90d8e8, Na: 0x9050d0, Mg: 0x60a030, Al:
    0xa8a0a0, Si: 0xc8a070, P: 0xe07820, Ar: 0x70c0d8, Br: 0xa03028, I: 0x800890, Fe: 0xd06030, Cu:
    0xc07838, Ag: 0xb8b8c0, Au: 0xe8c020, Zn: 0x7880a8, Co: 0xe080a0, Ni: 0x50c850, Se: 0xe89800,
    Xe: 0x4098a8, Kr: 0x58b0c8, Rn: 0x407088, Hg: 0xa8a8c8, Pt: 0xc8c8d8, Ti: 0xa8a8b0, Mn:
    0x9070c0, Cr: 0x8090c0, Ca: 0x40c818, K: 0x8840c8,
};

const PAD = 5;              // grid margin around the atoms
const SPEED = 0.8;          // swings per second
const [ANGLE, ROOM] = [35, 0.95];                 // degrees, and how much of the view a surface takes at most
const CLOSER = 1.35;        // zoom for vibrations, which have no surfaces around the atoms
const TRIP = 4;             // seconds from one end of a path to the other
const REST = 0.7;           // seconds at each end
const STEP = Math.PI / 18;  // of a turn with the keyboard
const AXES = ['x', 'y', 'z'];
const VIEW_DIR = new THREE.Vector3(0.35, 0.45, 1).normalize();
const UP = new THREE.Vector3(0, 1, 0);

const radiusOf = ({ symbol }) => (symbol === 'H' ? 0.4 : 0.6);
const satin = (color, more = {}) => new THREE.MeshPhongMaterial({ color, specular: 0x404040, shininess: 14, ...more });

// The name of an atom, facing the camera
function createLabel(text) {
    const canvas = document.createElement('canvas');
    canvas.width = canvas.height = 128;
    const g = canvas.getContext('2d');
    g.font = '600 56px "Titillium Web", sans-serif';
    g.textAlign = 'center';
    g.textBaseline = 'middle';
    g.lineWidth = 10;
    g.strokeStyle = '#ffffff';
    g.strokeText(text, 64, 64);
    g.fillStyle = '#0c2340';
    g.fillText(text, 64, 64);
    const map = new THREE.CanvasTexture(canvas);
    map.colorSpace = THREE.SRGBColorSpace;
    const sprite = new THREE.Sprite(new THREE.SpriteMaterial({ map, depthTest: false, toneMapped: false }));
    sprite.renderOrder = 10;
    return sprite;
}

// onTurn(on) tells if the user has turned the view, or it is as in the beginning again
export function createViewer(container, onTurn) {
    const canvas = container.querySelector('canvas');
    const renderer = new THREE.WebGLRenderer({ canvas, antialias: true, alpha: true });
    renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
    renderer.setClearColor(0x000000, 0);

    const scene = new THREE.Scene();
    const camera = new THREE.PerspectiveCamera(ANGLE, 1, 0.1, 1000);
    camera.position.copy(VIEW_DIR).multiplyScalar(20);
    // The key light rides with the camera, as in the hero
    scene.add(new THREE.HemisphereLight(0xffffff, 0x333333, 0.45));
    const key = new THREE.DirectionalLight(0xffffff, 3.4);
    key.position.set(-8, 8, 5);
    camera.add(key);
    scene.add(camera);
    const controls = new OrbitControls(camera, canvas);
    controls.enablePan = false;
    controls.enableDamping = true;
    controls.addEventListener('start', () => onTurn(true));
    controls.addEventListener('change', () => { dirty = true; });       // a zoom is over before the next frame

    const surfaces = [createSurfaces(scene)];
    const molecule = new THREE.Group();
    const arrows = new THREE.Group();
    scene.add(molecule, arrows);
    const sphere = new THREE.SphereGeometry(1, 32, 16);
    const cylinder = new THREE.CylinderGeometry(0.15, 0.15, 1, 20);
    // Wider than the bonds, which would hide the arrows along them
    const shaft = new THREE.CylinderGeometry(0.18, 0.18, 1, 20).translate(0, 0.5, 0);
    const tip = new THREE.ConeGeometry(0.36, 1, 20).translate(0, 0.5, 0);
    const [bondMaterial, arrowMaterial] = [satin(0x8c8c8c), satin(0xc98a00)];
    const highlighted = satin(GOLD, { emissive: 0x7a5200 });
    const materials = new Map();
    const materialOf = symbol => {
        if (!materials.has(symbol)) materials.set(symbol, satin(COLORS[symbol] ?? 0x9098a0));
        return materials.get(symbol);
    };

    let box = { center: [0, 0, 0], half: [PAD, PAD, PAD], size: SIZE };
    let fields = 0;             // number of fields shown
    let fit = 1;                // zoom for their surfaces to be in the view
    let balls = [];
    let sticks = [];            // { mesh, i, j }
    let rest = [];              // positions of the atoms
    let motion = null;          // displacement of every atom
    const swing = { playing: true, phase: 0, amplitude: 0.7, arrows: false };
    let route = null;           // { stops, at, forward, wait, playing, tell, closer, all, box, frames, levels }: see travel and setFrames
    const blend = new Float32Array(SIZE ** 3);
    let showLabels = false;
    let distance = 20;          // of the camera at first
    let dirty = true;           // is there anything new to draw?

    // Put the atoms, and the bonds between them, where they are now
    function place() {
        const shift = motion ? swing.amplitude * Math.sin(2 * Math.PI * swing.phase) : 0;
        const from = route && Math.min(Math.floor(route.at), route.stops.length - 2);
        const at = rest.map((r, i) => {
            if (route) return route.stops[from][i].clone().lerp(route.stops[from + 1][i], route.at - from);
            return motion ? r.clone().addScaledVector(motion[i], shift) : r;
        });
        balls.forEach((ball, i) => ball.position.copy(at[i]));
        for (const { mesh, i, j, limit } of sticks) {
            mesh.visible = !limit || at[i].distanceTo(at[j]) < limit;
            mesh.scale.y = at[i].distanceTo(at[j]);
            mesh.position.copy(at[i]).add(at[j]).multiplyScalar(0.5);
            mesh.quaternion.setFromUnitVectors(UP, at[j].clone().sub(at[i]).normalize());
        }
        if (route?.frames) drawFrame();
        for (const arrow of arrows.children) arrow.position.copy(at[arrow.userData.atom]);
        dirty = true;
    }

    // One from each atom that moves, longer for larger amplitudes
    function drawArrows() {
        arrows.clear();
        if (!motion || !swing.arrows) return;
        motion.forEach((d, atom) => {
            const length = 2.4 * swing.amplitude * d.length();
            if (length < 0.2) return;
            const [line, head] = [shaft, tip].map(geometry => new THREE.Mesh(geometry, arrowMaterial));
            head.scale.y = Math.min(0.6, length / 2);
            head.position.y = line.scale.y = length - head.scale.y;
            const arrow = new THREE.Group().add(line, head);
            arrow.quaternion.setFromUnitVectors(UP, d.clone().normalize());
            arrow.userData.atom = atom;
            arrows.add(arrow);
        });
    }

    // atoms: [{ symbol, x, y, z }] in Å. Clears everything else. keepSize: does the molecule fill as much of the view as the one before?
    function setMolecule(atoms, { resetView = false, keepSize = false } = {}) {
        const closeness = camera.position.length() / distance;
        for (const ball of balls) for (const { material } of ball.children) { material.map.dispose(); material.dispose(); }
        molecule.clear();
        clearFields();
        const axes = AXES.map(k => atoms.map(a => a[k] / BOHR));
        const center = axes.map(v => (Math.min(...v) + Math.max(...v)) / 2);
        const half = axes.map(v => (Math.max(...v) - Math.min(...v)) / 2 + PAD);
        box = { center, half, size: SIZE };
        rest = atoms.map((_, i) => new THREE.Vector3(...axes.map((v, k) => v[i] - center[k])));
        balls = atoms.map((a, i) => {
            const ball = new THREE.Mesh(sphere, materialOf(a.symbol));
            ball.scale.setScalar(radiusOf(a));
            ball.userData.material = ball.material;
            const name = createLabel(`${a.symbol}${i + 1}`);
            name.scale.setScalar(1.15 / ball.scale.x);
            name.visible = showLabels;
            ball.add(name);
            molecule.add(ball);
            return ball;
        });
        drawBonds(findBonds(atoms));
        route = null;
        vibrate(null);
        distance = 2.1 * Math.max(...half);
        if (resetView) {
            reset();
        } else if (keepSize) {
            camera.position.setLength(closeness * distance);
        } else if (camera.position.length() < distance) {
            camera.position.setLength(distance);
        }
    }

    // Look from where it was at first
    function reset() {
        // The last turn does not go on after this
        controls.enableDamping = false;
        controls.update();
        controls.enableDamping = true;
        controls.target.set(0, 0, 0);
        camera.position.copy(VIEW_DIR).multiplyScalar(distance);
        dirty = true;
        onTurn(false);
    }

    // The same as with the mouse, for the keyboard
    canvas.addEventListener('keydown', e => {
        if (e.metaKey || e.ctrlKey || e.altKey) return;
        const [turn, tilt] = { ArrowLeft: [1, 0], ArrowRight: [-1, 0], ArrowUp: [0, 1], ArrowDown: [0, -1] }[e.key] ?? [0, 0];
        const zoom = { '+': 1 / 1.15, '=': 1 / 1.15, '-': 1.15 }[e.key] ?? 1;
        if (e.key === '0' || e.key === 'Home') reset();
        else if (turn || tilt || zoom !== 1) {
            const place = new THREE.Spherical().setFromVector3(camera.position);
            place.theta += turn * STEP;
            place.phi += tilt * STEP;
            place.radius *= zoom;
            camera.position.setFromSpherical(place.makeSafe());
            dirty = true;
            onTurn(true);
        } else return;
        e.preventDefault();
    });

    // Draw bonds between pairs of atoms, and no others; those with a limit (bohr) only while they are shorter
    function drawBonds(pairs, limitOf = () => null) {
        for (const { mesh } of sticks) mesh.removeFromParent();
        sticks = Array.from(pairs, ([i, j]) => ({ mesh: new THREE.Mesh(cylinder, bondMaterial), i, j, limit: limitOf(i, j) }));
        for (const { mesh } of sticks) molecule.add(mesh);
    }

    // Go back and forth between geometries of the molecule, lists of atoms as for setMolecule,
    // or stop with null. tell(k) is called when the atoms get to number k.
    function travel(geometries, atoms, tell = () => {}) {
        route = null;
        if (geometries) {
            const { center, half } = box;
            const stops = geometries.map(list => list.map(a => new THREE.Vector3(...AXES.map((k, q) => a[k] / BOHR - center[q]))));
            const reach = Math.max(...stops.flat().map(r => r.length()));
            const wide = AXES.map(k => Math.max(...stops.flat().map(r => Math.abs(r[k]))) + PAD);
            route = {
                box: { center, half: wide, size: SIZE }, frames: null, drawn: null, stops, at: 0, forward: true, wait: 0, playing: false, tell,
                closer: Math.min(CLOSER, Math.max(...half) / (reach + 1)), all: Math.min(1, Math.max(...half) / Math.max(...wide)),
            };
            const pairs = new Map(geometries.flatMap(findBonds).map(([i, j]) => [`${i} ${j}`, [i, j]]));
            drawBonds(pairs.values(), (i, j) => bondLimit(atoms[i], atoms[j]) / BOHR);
        } else {
            drawBonds(findBonds(atoms));
        }
        place();
    }

    // Any of at, the number of a geometry, and playing
    function setTravel(changes) {
        if (!route) return;
        Object.assign(route, changes, { wait: 0 });
        place();
    }

    // Show an orbital that changes along the path: its field in the box of getBox() for each geometry, or
    // null while there is none yet. levels: the isovalue of each
    function setFrames(list, levels) {
        if (!route) return;
        Object.assign(route, { frames: list, levels, drawn: null });
        drawFrame();
    }

    // The orbital where the atoms are now, between those of the two points around them
    function drawFrame() {
        const { frames, at, levels, box: { half } } = route;
        const from = Math.min(Math.floor(at), frames.length - 2);
        const [a, b] = [frames[from], frames[from + 1]];
        const part = Math.round(8 * (at - from)) / 8;           // a surface takes some time
        const name = a && b ? from + part : null;
        if (name !== null && name === route.drawn) return;
        route.drawn = name;
        const field = part === 0 ? a : part === 1 ? b : a && b ? blend : null;
        if (field === blend) for (let q = 0; q < blend.length; q++) blend[q] = a[q] + part * (b[q] - a[q]);
        fields = field ? 1 : 0;
        if (field) surfaces[0].set(field, part === 0 ? levels[from] : part === 1 ? levels[from + 1] : levels[from] + part * (levels[from + 1] - levels[from]), half);
        dirty = true;
    }

    // Swing the atoms along a normal mode (3 numbers per atom), or stop with null
    function vibrate(displacements) {
        motion = displacements && rest.map((_, i) => new THREE.Vector3(...displacements.slice(3 * i, 3 * i + 3)));
        // Modes have no sign: start outwards, where arrows are easier to see
        if (motion && motion.reduce((s, d, i) => s + d.dot(rest[i]), 0) < 0) motion.forEach(d => d.negate());
        swing.phase = 0;
        drawArrows();
        place();
    }

    // Any of playing, amplitude (bohr, of the atom that moves most) and arrows
    function setSwing(changes) {
        Object.assign(swing, changes);
        if (!swing.playing) swing.phase = 0;            // back to the geometry of the calculation
        drawArrows();
        place();
    }

    function highlight(indices) {
        balls.forEach((ball, i) => { ball.material = indices.includes(i) ? highlighted : ball.userData.material; });
        dirty = true;
    }

    function setLabels(on) {
        showLabels = on;
        for (const ball of balls) for (const child of ball.children) child.visible = on;
        dirty = true;
    }

    // Values on the grid described by box: one field, or two for a split view, each with its contour from
    // contours.js. With a potential on a coarser grid, { size, values }, colors the field by it, and
    // returns the values at the ends of the scale.
    function setFields(list, contours, { half }, potential = null) {
        fields = list.length;
        fit = Math.min(1, ROOM * distance * Math.sin(ANGLE / 2 * Math.PI / 180) / Math.max(...contours.map(c => c.reach)));
        const { colors, range } = potential ? colorsOf(refine(potential), list[0], contours[0].level) : {};
        list.forEach((field, k) => {
            surfaces[k] ??= createSurfaces(scene);
            surfaces[k].set(field, contours[k].level, half, colors);
        });
        dirty = true;
        return range;
    }

    function clearFields() {
        [fields, fit] = [0, 1];
        if (route) route.frames = null;
        dirty = true;
    }

    const size = { width: 1, height: 1 };
    const resize = () => {
        const { width, height } = canvas.parentElement.getBoundingClientRect();
        if (!width || !height) return;
        Object.assign(size, { width, height });
        renderer.setSize(width, height, false);
        dirty = true;
    };
    // Another size clears the canvas: draw at once, for it not to flicker
    new ResizeObserver(() => {
        resize();
        render();
    }).observe(canvas.parentElement);
    resize();

    function render() {
        const parts = Math.max(1, fields);
        const width = size.width / parts;
        camera.aspect = width / size.height;
        // Keep all of the molecule in a narrow view
        camera.zoom = Math.min(1, 0.72 * camera.aspect) * (route ? (route.frames ? route.all : route.closer) : motion ? CLOSER : fit);
        camera.updateProjectionMatrix();
        renderer.setScissorTest(true);
        for (let k = 0; k < parts; k++) {
            surfaces.forEach((pair, q) => pair.setVisible(q === k && k < fields));
            renderer.setViewport(k * width, 0, width, size.height);
            renderer.setScissor(k * width, 0, width, size.height);
            renderer.render(scene, camera);
        }
    }

    // Move on along the path, and turn around at its ends after a rest
    function go(elapsed) {
        const last = route.stops.length - 1;
        const passed = Math.round(route.at);
        if (route.wait > 0) {
            route.wait -= elapsed;
            return;
        }
        route.at = Math.max(0, Math.min(last, route.at + (route.forward ? 1 : -1) * elapsed * last / TRIP));
        if (route.at === 0 || route.at === last) Object.assign(route, { forward: route.at === 0, wait: REST });
        place();
        if (Math.round(route.at) !== passed) route.tell(Math.round(route.at));
    }

    let onScreen = true;
    new IntersectionObserver(([entry]) => { onScreen = entry.isIntersecting; }).observe(container);
    let before = 0;
    renderer.setAnimationLoop(now => {
        const elapsed = Math.min(now - before, 100) / 1000;
        before = now;
        if (!onScreen) return;
        if (motion && swing.playing) {
            swing.phase = (swing.phase + elapsed * SPEED) % 1;
            place();
        }
        if (route?.playing) go(elapsed);
        if (controls.update() || dirty) {
            dirty = false;
            render();
        }
    });

    // The atoms of a geometry in the view, for contours.js
    const getBalls = atoms => atoms.map(a => ({ position: new THREE.Vector3(...AXES.map((k, q) => a[k] / BOHR - box.center[q])), radius: radiusOf(a) }));

    // A picture of what is there now, on a transparent background
    function takePicture() {
        render();
        return new Promise(resolve => { canvas.toBlob(resolve); });
    }

    return { takePicture, reset, setMolecule, vibrate, setSwing, travel, setTravel, highlight, setLabels, setFields, setFrames, clearFields, getBalls, getBox: () => route?.box ?? box };
}
