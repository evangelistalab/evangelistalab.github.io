// Orbitals and densities on a regular grid of points, for the 3D view.

import { rowsOf } from './engine.js';
import { reach, evaluateBlock } from './grid.js';
import { axpy, columns } from './linalg.js';
import { alloc64, f64, kernels, put64, read, scoped, zeros64 } from './native.js';

const STEP = 8;                         // points along each side of a block

// What to plot, for the last calculation: calc from the result of runSCF, natural from
// excitedStates, and localized, Cs from bonding. what is one of
//   { orbital, spin }, { local, spin } for one of the bond orbitals, { density: 'total', 'spin' or 'potential' }, where the last is the
//     total one, to color by the potential,
//   { state, pair }: the hole and the electron of a pair of natural orbitals, or
//   { state, change: true }: the change of the density with the excitation.
// Returns one field, or two, each { orbital: c } for Σ c_μ χ_μ, or a list of densities
// { weight, O, no } for Σ weight Σ_k |ψ_k|².
export function fieldsOf(what, { calc, natural, localized }) {
    const { basis: { n }, orbitals, Os } = calc;
    if (what.orbital !== undefined) {
        const { C, m } = orbitals[what.spin];
        return [{ orbital: columns(C, n, m, what.orbital, what.orbital + 1) }];
    }
    if (what.local !== undefined) {
        const { no } = Os[what.spin];
        return [{ orbital: columns(localized[what.spin], n, no, what.local, what.local + 1) }];
    }
    if (what.density) {
        const weights = Os.length === 1 ? [2] : what.density === 'spin' ? [1, -1] : [1, 1];
        return [{ densities: Os.map((orbitals_, s) => ({ weight: weights[s], ...orbitals_ })) }];
    }
    const pairs = natural[what.state];
    if (!what.change) return ['hole', 'electron'].map(name => ({ orbital: pairs[what.pair][name] }));
    const sum = name => {
        const O = new Float64Array(n * pairs.length);
        pairs.forEach((p, k) => p[name].forEach((c, i) => { O[i * pairs.length + k] = Math.sqrt(p.weight) * c; }));
        return { O, no: pairs.length };
    };
    return [{ densities: [{ weight: 1, ...sum('electron') }, { weight: -1, ...sum('hole') }] }];
}

// Values of a field at size³ points, x fastest, at center + half · (i − size/2)/(size/2)
export function evaluateField({ atoms, basis }, { orbital, densities }, { center, half, size }) {
    const field = new Float32Array(size ** 3);
    const coordinate = (axis, i) => center[axis] + half[axis] * (i - size / 2) / (size / 2);
    const starts = Array.from({ length: Math.ceil(size / STEP) }, (_, i) => i * STEP);
    const np = STEP ** 3;
    // Numbers along x, y and z of the points of a block
    const steps = Array.from({ length: np }, (_, p) => [p % STEP, Math.floor(p / STEP) % STEP, Math.floor(p / STEP / STEP)]);
    for (const k0 of starts) for (const j0 of starts) for (const i0 of starts) {
        const from = [i0, j0, k0];
        const range = from.map((i, q) => [coordinate(q, i), coordinate(q, i + STEP - 1)]);
        const block = { n: np, range, ...reach(atoms, basis, range) };
        const nf = block.index.length;
        if (!nf) continue;
        scoped(() => {
            ['x', 'y', 'z'].forEach((axis, q) => { block[axis] = put64(Float64Array.from(steps, s => coordinate(q, from[q] + s[q]))); });
            const phi = evaluateBlock(block, 0);
            const values = new Float64Array(np);
            if (orbital) {
                const psi = zeros64(np);
                kernels.gemvt(nf, np, phi, rowsOf({ O: orbital, no: 1 }, block.index), psi);
                values.set(read(psi, np));
            }
            for (const { weight, O, no } of densities ?? []) {
                const rho = alloc64(np);
                kernels.density(nf, np, no, rowsOf({ O, no }, block.index), phi, 1, rho);
                axpy(weight, f64(rho, np), values);
            }
            steps.forEach(([i, j, k], p) => { field[i0 + i + size * (j0 + j + size * (k0 + k))] = values[p]; });
        });
    }
    return field;
}
