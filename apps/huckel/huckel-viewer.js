// 3D viewer for the Hückel playground: a ball-and-stick model of the π system
// and one Hückel orbital, built from 2p Slater functions on each atom and drawn
// as gold (+) and blue (−) isosurfaces. Same look as the home page hero.

import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { MarchingCubes } from 'three/addons/objects/MarchingCubes.js';

const GOLD = 0xf2a900;
const BLUE = 0x007dba;

const RESOLUTION = 64;      // grid points per side
const MAX_POLYS = 150000;   // triangle budget per lobe mesh
const CUTOFF = 7.5;         // 2p functions are negligible beyond this (bohr)
const PAD = 5.5;            // grid margin around the outermost atoms (bohr)
const HALF_Y = 5.5;         // grid half-height above and below the plane (bohr)

const ATOM_RADIUS = 0.55;
const ELEMENT_COLORS = { C: 0x555555, N: 0x3050f8, O: 0xd62828, B: 0xe8a0a0, F: 0x4caf50 };
const H_RADIUS = 0.38;
const BOND_RADIUS = 0.15;

export function createViewer(container) {
    const canvas = container.querySelector('canvas');
    const renderer = new THREE.WebGLRenderer({ canvas, antialias: true, alpha: true });
    renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));

    const scene = new THREE.Scene();
    const camera = new THREE.PerspectiveCamera(35, 1, 0.1, 500);
    const VIEW_DIR = new THREE.Vector3(0, 1.1, 1).normalize();

    // Key light rides with the camera so shading always comes from the upper left
    scene.add(new THREE.HemisphereLight(0xffffff, 0x333333, 0.45));
    const key = new THREE.DirectionalLight(0xffffff, 3.4);
    key.position.set(-8, 8, 5);
    camera.add(key);
    scene.add(camera);

    const lobeMaterial = color => new THREE.MeshStandardMaterial({
        color, roughness: 0.35, metalness: 0.05, side: THREE.DoubleSide,
    });
    const posMesh = new MarchingCubes(RESOLUTION, lobeMaterial(GOLD), false, false, MAX_POLYS);
    const negMesh = new MarchingCubes(RESOLUTION, lobeMaterial(BLUE), false, false, MAX_POLYS);
    for (const m of [posMesh, negMesh]) {
        m.isolation = 0.05;
        m.visible = false;
        scene.add(m);
    }

    const molecule = new THREE.Group();
    scene.add(molecule);
    const satin = color => new THREE.MeshPhongMaterial({ color, specular: 0x404040, shininess: 14 });
    const elementMats = Object.fromEntries(Object.entries(ELEMENT_COLORS).map(([el, c]) => [el, satin(c)]));
    const hydrogenMat = satin(0xdedede);
    const bondMat = satin(0x8c8c8c);
    const atomGeo = new THREE.SphereGeometry(ATOM_RADIUS, 32, 16);
    const hydrogenGeo = new THREE.SphereGeometry(H_RADIUS, 32, 16);
    const bondGeo = new THREE.CylinderGeometry(1, 1, 1, 20);   // scaled per bond
    const up = new THREE.Vector3(0, 1, 0);

    const controls = new OrbitControls(camera, canvas);
    controls.enablePan = false;
    controls.enableDamping = true;

    // Grid geometry: x and z follow the molecule's extent, y is fixed
    const n = RESOLUTION;
    const half = n / 2;
    let box = { x: PAD, z: PAD };
    let atoms = [];         // centered π-atom positions and exponents, in coefficient order
    let coeffs = null;
    const axis = len => Float32Array.from({ length: n }, (_, i) => ((i - half) / half) * len);
    const ys = axis(HALF_Y);
    let xs = axis(box.x);
    let zs = axis(box.z);

    function fitCamera(force) {
        const needed = 2.7 * Math.max(box.x, box.z, 8);
        const current = camera.position.length();
        if (force) {
            controls.target.set(0, 0, 0);
            camera.position.copy(VIEW_DIR).multiplyScalar(needed);
        } else if (current < needed) {
            camera.position.multiplyScalar(needed / current);
        }
    }

    function updateField() {
        const field = posMesh.field;
        field.fill(0);
        const show = coeffs !== null && atoms.length > 0;
        posMesh.visible = negMesh.visible = show;
        if (!show) return;

        const toIndex = (v, len) => (v / len) * half + half;
        const cut2 = CUTOFF * CUTOFF;
        atoms.forEach((atom, a) => {
            const c = coeffs[a];
            const zeta = atom.zeta;
            if (Math.abs(c) < 1e-6) return;
            const i0 = Math.max(0, Math.ceil(toIndex(atom.x - CUTOFF, box.x)));
            const i1 = Math.min(n - 1, Math.floor(toIndex(atom.x + CUTOFF, box.x)));
            const k0 = Math.max(0, Math.ceil(toIndex(atom.z - CUTOFF, box.z)));
            const k1 = Math.min(n - 1, Math.floor(toIndex(atom.z + CUTOFF, box.z)));
            const scale = c * Math.sqrt(zeta ** 5 / Math.PI);
            for (let k = k0; k <= k1; k++) {
                const dz = zs[k] - atom.z;
                for (let j = 0; j < n; j++) {
                    const y = ys[j];
                    const yz2 = y * y + dz * dz;
                    if (yz2 > cut2) continue;
                    const row = j * n + k * n * n;
                    for (let i = i0; i <= i1; i++) {
                        const dx = xs[i] - atom.x;
                        const r2 = dx * dx + yz2;
                        if (r2 > cut2) continue;
                        field[row + i] += scale * y * Math.exp(-zeta * Math.sqrt(r2));
                    }
                }
            }
        });
        const neg = negMesh.field;
        for (let q = 0; q < field.length; q++) neg[q] = -field[q];
        // MarchingCubes caches normals and only clears them in reset(), which
        // would also zero the field, so clear the cache here
        posMesh.normal_cache.fill(0);
        negMesh.normal_cache.fill(0);
        posMesh.update();
        negMesh.update();
    }

    // mol: { atoms: [{x, z, symbol, zeta}], hydrogens: [{x, z}], bonds: [[i, j, isXH]] }
    // in bohr, with π bonds indexing atoms and X–H bonds as [atom, hydrogen, true]
    function setMolecule(mol, { resetView = false } = {}) {
        molecule.clear();
        const all = [...mol.atoms, ...mol.hydrogens];
        let cx = 0;
        let cz = 0;
        if (mol.atoms.length) {
            const xsAll = all.map(p => p.x);
            const zsAll = all.map(p => p.z);
            cx = (Math.min(...xsAll) + Math.max(...xsAll)) / 2;
            cz = (Math.min(...zsAll) + Math.max(...zsAll)) / 2;
        }
        const place = p => new THREE.Vector3(p.x - cx, 0, p.z - cz);
        const cPos = mol.atoms.map(place);
        const hPos = mol.hydrogens.map(place);
        atoms = cPos.map((v, i) => ({ x: v.x, z: v.z, zeta: mol.atoms[i].zeta }));

        const addAtom = (geo, mat, at) => {
            const mesh = new THREE.Mesh(geo, mat);
            mesh.position.copy(at);
            molecule.add(mesh);
        };
        cPos.forEach((p, i) => addAtom(atomGeo, elementMats[mol.atoms[i].symbol] ?? elementMats.C, p));
        hPos.forEach(p => addAtom(hydrogenGeo, hydrogenMat, p));
        for (const [i, j, isCH] of mol.bonds) {
            const a = cPos[i];
            const b = isCH ? hPos[j] : cPos[j];
            const bond = new THREE.Mesh(bondGeo, bondMat);
            bond.scale.set(BOND_RADIUS, a.distanceTo(b), BOND_RADIUS);
            bond.position.copy(a).add(b).multiplyScalar(0.5);
            bond.quaternion.setFromUnitVectors(up, b.clone().sub(a).normalize());
            molecule.add(bond);
        }

        const extent = key => Math.max(0, ...atoms.map(p => Math.abs(p[key])));
        box = { x: extent('x') + PAD, z: extent('z') + PAD };
        posMesh.scale.set(box.x, HALF_Y, box.z);
        negMesh.scale.set(box.x, HALF_Y, box.z);
        xs = axis(box.x);
        zs = axis(box.z);
        fitCamera(resetView);
        updateField();
    }

    function setOrbital(c) {
        coeffs = c;
        updateField();
    }

    function setIsovalue(value) {
        posMesh.isolation = value;
        negMesh.isolation = value;
        if (posMesh.visible) {
            posMesh.update();
            negMesh.update();
        }
    }

    const resize = () => {
        const { width, height } = canvas.parentElement.getBoundingClientRect();
        if (!width || !height) return;
        renderer.setSize(width, height, false);
        camera.aspect = width / height;
        camera.updateProjectionMatrix();
    };
    new ResizeObserver(resize).observe(canvas.parentElement);
    resize();

    let visible = true;
    new IntersectionObserver(([entry]) => { visible = entry.isIntersecting; }).observe(container);
    renderer.setAnimationLoop(() => {
        if (!visible) return;
        controls.update();
        renderer.render(scene, camera);
    });

    fitCamera(true);
    return { setMolecule, setOrbital, setIsovalue };
}
