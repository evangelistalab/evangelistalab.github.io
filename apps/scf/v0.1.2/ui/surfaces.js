// Isosurfaces for the 3D viewer, gold (+) and blue (−), or colored by the electrostatic potential.

import * as THREE from 'three';
import { MarchingCubes } from 'three/addons/objects/MarchingCubes.js';

export const GOLD = 0xf2a900;
const BLUE = 0x007dba;
export const SIZE = 64;         // grid points per side
const MAX_POLYS = 150000;

// Colors of the potential from the lowest to the highest value; scf.css has them too
const POTENTIAL = [0xc0272d, 0xf4f1ec, 0x1f5fbf].map(c => new THREE.Color(c));

// A pair of surfaces for the positive and negative parts of a field
export function createSurfaces(scene) {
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
export function refine({ size, values }) {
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
export function colorsOf(potential, density, isovalue) {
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
