// The repulsion between the nuclei, and its derivatives. atoms: { charge, x, y, z }
// in atomic units.

import { Failure } from './errors.js';
import { TOO_CLOSE } from './limits.js';
import { between, norm } from './vectors.js';

function eachPair(atoms, use) {
    atoms.forEach((a, i) => atoms.slice(0, i).forEach((b, j) => {
        const d = between(a, b);
        use(i, j, d, norm(d), a.charge * b.charge);
    }));
}

export function repulsion(atoms) {
    let energy = 0;
    eachPair(atoms, (i, j, d, r, qq) => {
        if (r < TOO_CLOSE) throw new Failure('invalid-input', 'Two atoms are on top of each other.');
        energy += qq / r;
    });
    return energy;
}

// Add the derivatives to a gradient (3 atoms) or a Hessian (3 atoms × 3 atoms)
export function addRepulsionGradient(atoms, grad) {
    eachPair(atoms, (i, j, d, r, qq) => d.forEach((x, k) => {
        const g = qq * x / r ** 3;
        grad[3 * i + k] -= g;
        grad[3 * j + k] += g;
    }));
}

export function addRepulsionHessian(atoms, hess) {
    const n3 = 3 * atoms.length;
    eachPair(atoms, (i, j, d, r, qq) => {
        for (let k = 0; k < 3; k++) {
            for (let l = 0; l < 3; l++) {
                const v = qq * (3 * d[k] * d[l] - (k === l ? r * r : 0)) / r ** 5;
                for (const [a, b, sign] of [[i, i, 1], [j, j, 1], [i, j, -1], [j, i, -1]]) hess[(3 * a + k) * n3 + 3 * b + l] += sign * v;
            }
        }
    });
}
