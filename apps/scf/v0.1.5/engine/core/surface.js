// The energy as a function of the positions of the nuclei, on which searches for minima, saddle
// points and reaction paths walk from point to point. Positions x are [x1, y1, z1, x2, ...] in
// bohr.

import { Clock, addTimes } from './clock.js';
import { Failure } from './errors.js';
import { nuclearGradient } from './gradient.js';
import { remember } from './journal.js';
import { largest } from './linalg.js';
import { asResult, loaded } from './saved.js';
import { runSCF, summary } from './scf.js';
import { examine } from './second-order.js';
import { BOHR } from './units.js';
import { position, times } from './vectors.js';

// Of atom i, or of all
export const point = (x, i) => [x[3 * i], x[3 * i + 1], x[3 * i + 2]];
export const pointsOf = x => Array.from({ length: x.length / 3 }, (_, i) => point(x, i));

export const positionsOf = atoms => Float64Array.from(atoms.flatMap(position), v => v / BOHR);

export const atomsAt = (atoms, x) => atoms.map(({ symbol }, i) => {
    const [a, b, c] = times(point(x, i), BOHR);
    return { symbol, x: a, y: b, z: c };
});

export class Surface {
    // input, report and options as in runSCF, and also(calc), for more to keep of each point
    constructor(input, report = () => {}, { also = null, ...options } = {}) {
        Object.assign(this, { input, report, also, options });
        this.steps = [];                // { step, energy, change, force } of each visit
        this.time = {};
    }

    // Do a job, and count its time for a part of the calculation
    async timed(name, job) {
        const clock = new Clock();
        const value = await job();
        clock.lap(name);
        addTimes(this.time, clock.time);
        return value;
    }

    // Calculate { x, energy, g, force, result }: the gradient g, the largest force, and the
    // result of runSCF. Reports 'step' before, and 'geometry' ({ step, atoms, energy, change,
    // force, more }) after it, where more is what also returned. If the journal has this point, the calc of the result is not complete (see
    // saved.js).
    async visit(x, options = {}) {
        const step = this.steps.length + 1;
        this.report('step', step);
        const atoms = atomsAt(this.input.atoms, x);
        const { pack, unpack, check } = asResult(this.input, atoms, options.tolerance);
        const { result, g, more } = await remember('visit', async () => {
            const found = await runSCF({ ...this.input, atoms }, this.report, { ...this.options, ...options });
            if (!found.converged) throw new Failure('not-converged', `The SCF did not converge at step ${step} of the search.`);
            this.report('stage', 'Forces');
            return { result: found, more: this.also?.(found.calc), g: await this.timed('gradient', () => nuclearGradient(found.calc)) };
        }, { check, pack: ({ result: r, ...rest }) => ({ ...pack(r), ...rest }), unpack: ({ g: forces, more: other, ...entry }) => ({ result: unpack(entry), g: forces, more: other }) });
        addTimes(this.time, result.time);
        const energy = result.energy.total;
        const force = largest(g);
        this.steps.push({ step, energy, change: this.steps.length ? energy - this.steps.at(-1).energy : null, force });
        this.report('geometry', { ...this.steps.at(-1), atoms, more });
        return { x, energy, g, force, result, more };
    }

    // Are the orbitals at a visited point a minimum of the energy too?
    examine({ result }) {
        this.report('stage', 'Is this solution a minimum?');
        return this.timed('stability', async () => examine(await loaded(result)));
    }

    // The end of a search: the result of runSCF at a point, with its atoms, the gradient and the steps
    finish({ x, g, result }, stability, converged) {
        const { steps, time } = this;
        return { ...result, time, gradient: g, atoms: atomsAt(this.input.atoms, x), stability: stability && summary(stability), optimization: { steps, converged } };
    }
}
