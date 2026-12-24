// 3D viewer for the SCF app: a ball-and-stick molecule that can swing along a normal
// mode, and orbitals or densities drawn as gold (+) and blue (−) isosurfaces, one or
// two side by side, or as one colored by the electrostatic potential. Same look as the other apps. Lengths are in bohr.

import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { MarchingCubes } from 'three/addons/objects/MarchingCubes.js';
import { COLORS } from '../core/elements.js';
import { findBonds } from '../core/structure.js';
import { BOHR } from '../core/units.js';

const GOLD = 0xf2a900;
const BLUE = 0x007dba;
const SIZE = 64;            // grid points per side
const PAD = 5;              // grid margin around the atoms
const MAX_POLYS = 150000;
const SPEED = 0.8;          // swings per second
const CLOSER = 1.35;        // zoom for vibrations, which have no surfaces around the atoms
const VIEW_DIR = new THREE.Vector3(0.35, 0.45, 1).normalize();
const UP = new THREE.Vector3(0, 1, 0);

// Colors of the potential from the lowest to the highest value; scf.css has them too
const POTENTIAL = [0xc0272d, 0xf4f1ec, 0x1f5fbf].map(c => new THREE.Color(c));

const satin = (color, more = {}) => new THREE.MeshPhongMaterial({ color, specular: 0x404040, shininess: 14, ...more });

// A pair of surfaces for the positive and negative parts of a field
function createSurfaces(scene) {
    const meshes = [GOLD, BLUE].map(color => {
        const material = new THREE.MeshStandardMaterial({ color, roughness: 0.35, metalness: 0.05, side: THREE.DoubleSide, transparent: true, opacity: 0.78 });
        const mesh = new MarchingCubes(SIZE, material, false, true, MAX_POLYS);
        mesh.visible = false;
        scene.add(mesh);
        return mesh;
    });
    const redraw = () => {
        for (const mesh of meshes) {
            // MarchingCubes only clears its normal cache in reset(), which would also
            // zero the field, so clear it here
            mesh.normal_cache.fill(0);
            mesh.update();
        }
    };
    return {
        // colors: red, green and blue for each value, or null
        set(field, isovalue, half, colors = null) {
            const [{ material, palette }] = meshes;
            if (colors) palette.set(colors);
            if (material.vertexColors !== Boolean(colors)) {
                Object.assign(material, { vertexColors: Boolean(colors), opacity: colors ? 0.93 : 0.78, needsUpdate: true });
                material.color.set(colors ? 0xffffff : GOLD);
            }
            meshes.forEach((mesh, k) => {
                for (let q = 0; q < field.length; q++) mesh.field[q] = k === 0 ? field[q] : -field[q];
                mesh.isolation = isovalue;
                mesh.scale.set(...half);
            });
            redraw();
        },
        setIsovalue(value) {
            for (const mesh of meshes) mesh.isolation = value;
            redraw();
        },
        setVisible(on) {
            for (const mesh of meshes) mesh.visible = on;
        },
    };
}

// Values on a coarser grid that fills the same box, at the points of the fields
function refine({ size, values }) {
    const steps = Array.from({ length: SIZE }, (_, i) => {
        const at = i / SIZE * (size - 1);
        const from = Math.min(Math.floor(at), size - 2);
        return [from, at - from];
    });
    const out = new Float32Array(SIZE ** 3);
    let q = 0;
    for (const [k, w] of steps) for (const [j, v] of steps) for (const [i, u] of steps) {
        const row = (jj, kk) => {
            const p = i + size * (jj + size * kk);
            return values[p] + u * (values[p + 1] - values[p]);
        };
        const plane = kk => row(j, kk) + v * (row(j + 1, kk) - row(j, kk));
        out[q++] = plane(k) + w * (plane(k + 1) - plane(k));
    }
    return out;
}

// Colors for a potential, and its range [low, high] close to the surface where a density
// has some value. White is zero, or the middle for an ion with only one sign.
function colorsOf(potential, density, isovalue) {
    const near = potential.filter((_, q) => density[q] > 0.6 * isovalue && density[q] < 1.7 * isovalue).sort();
    const at = f => near[Math.min(near.length - 1, Math.floor(f * near.length))] ?? 0;
    const range = [at(0.01), at(0.99)];
    const both = range[0] < 0 && range[1] > 0;
    const middle = both ? 0 : (range[0] + range[1]) / 2;
    const reach = Math.max(range[1] - middle, middle - range[0], 1e-6);
    const colors = new Float32Array(3 * potential.length);
    const color = new THREE.Color();
    potential.forEach((v, q) => {
        const x = Math.max(-1, Math.min(1, (v - middle) / reach));
        color.lerpColors(POTENTIAL[1], POTENTIAL[x < 0 ? 0 : 2], Math.abs(x)).toArray(colors, 3 * q);
    });
    return { colors, range: [middle - reach, middle + reach] };
}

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

export function createViewer(container) {
    const canvas = container.querySelector('canvas');
    const renderer = new THREE.WebGLRenderer({ canvas, antialias: true, alpha: true });
    renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
    renderer.setClearColor(0x000000, 0);

    const scene = new THREE.Scene();
    const camera = new THREE.PerspectiveCamera(35, 1, 0.1, 1000);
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
    let balls = [];
    let sticks = [];            // { mesh, i, j }
    let rest = [];              // positions of the atoms
    let motion = null;          // displacement of every atom
    const swing = { playing: true, phase: 0, amplitude: 0.7, arrows: false };
    let showLabels = false;
    let dirty = true;           // is there anything new to draw?

    // Put the atoms, and the bonds between them, where they are now
    function place() {
        const shift = motion ? swing.amplitude * Math.sin(2 * Math.PI * swing.phase) : 0;
        const at = rest.map((r, i) => (motion ? r.clone().addScaledVector(motion[i], shift) : r));
        balls.forEach((ball, i) => ball.position.copy(at[i]));
        for (const { mesh, i, j } of sticks) {
            mesh.scale.y = at[i].distanceTo(at[j]);
            mesh.position.copy(at[i]).add(at[j]).multiplyScalar(0.5);
            mesh.quaternion.setFromUnitVectors(UP, at[j].clone().sub(at[i]).normalize());
        }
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

    // atoms: [{ symbol, x, y, z }] in Å. Clears everything else.
    function setMolecule(atoms, { resetView = false } = {}) {
        for (const ball of balls) for (const { material } of ball.children) { material.map.dispose(); material.dispose(); }
        molecule.clear();
        clearFields();
        const axes = ['x', 'y', 'z'].map(k => atoms.map(a => a[k] / BOHR));
        const center = axes.map(v => (Math.min(...v) + Math.max(...v)) / 2);
        const half = axes.map(v => (Math.max(...v) - Math.min(...v)) / 2 + PAD);
        box = { center, half, size: SIZE };
        rest = atoms.map((_, i) => new THREE.Vector3(...axes.map((v, k) => v[i] - center[k])));
        balls = atoms.map((a, i) => {
            const ball = new THREE.Mesh(sphere, materialOf(a.symbol));
            ball.scale.setScalar(a.symbol === 'H' ? 0.4 : 0.6);
            ball.userData.material = ball.material;
            const name = createLabel(`${a.symbol}${i + 1}`);
            name.scale.setScalar(1.15 / ball.scale.x);
            name.visible = showLabels;
            ball.add(name);
            molecule.add(ball);
            return ball;
        });
        sticks = findBonds(atoms).map(([i, j]) => {
            const mesh = new THREE.Mesh(cylinder, bondMaterial);
            molecule.add(mesh);
            return { mesh, i, j };
        });
        vibrate(null);
        const distance = 2.1 * Math.max(...half);
        if (resetView) {
            controls.target.set(0, 0, 0);
            camera.position.copy(VIEW_DIR).multiplyScalar(distance);
        } else if (camera.position.length() < distance) {
            camera.position.setLength(distance);
        }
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

    // Values on the grid described by getBox(): one field, or two for a split view. With a
    // potential on a coarser grid, { size, values }, colors the field by it, and returns the
    // values at the ends of the scale.
    function setFields(list, isovalue, potential = null) {
        fields = list.length;
        const { colors, range } = potential ? colorsOf(refine(potential), list[0], isovalue) : {};
        list.forEach((field, k) => {
            surfaces[k] ??= createSurfaces(scene);
            surfaces[k].set(field, isovalue, box.half, colors);
        });
        dirty = true;
        return range;
    }

    function clearFields() {
        fields = 0;
        dirty = true;
    }

    function setIsovalue(value) {
        for (const pair of surfaces.slice(0, fields)) pair.setIsovalue(value);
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
    new ResizeObserver(resize).observe(canvas.parentElement);
    resize();

    function render() {
        const parts = Math.max(1, fields);
        const width = size.width / parts;
        camera.aspect = width / size.height;
        // Keep all of the molecule in a narrow view
        camera.zoom = Math.min(1, 0.72 * camera.aspect) * (motion ? CLOSER : 1);
        camera.updateProjectionMatrix();
        renderer.setScissorTest(true);
        for (let k = 0; k < parts; k++) {
            surfaces.forEach((pair, q) => pair.setVisible(q === k && k < fields));
            renderer.setViewport(k * width, 0, width, size.height);
            renderer.setScissor(k * width, 0, width, size.height);
            renderer.render(scene, camera);
        }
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
        if (controls.update() || dirty) {
            dirty = false;
            render();
        }
    });

    return { setMolecule, vibrate, setSwing, highlight, setLabels, setFields, clearFields, setIsovalue, getBox: () => box };
}
