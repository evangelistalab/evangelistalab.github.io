// Conformers, the shapes that a molecule can take by turning around bonds and puckering rings. Many
// random ones go down in energy with a force field, GFN-FF; the lowest of those go on with
// GFN2-xTB. Both are from axtb, see xtb.js.

import { ELEMENTS } from './elements.js';
import { Failure, failureOf } from './errors.js';
import { Flexible, flat, laidOver, randomFrom, sameBonds, withPositions } from './flexible.js';
import { helpersAllowed, startHelpers } from './helpers.js';
import { relax } from './relax.js';
import { findFragments, isChiral, symmetryNumber } from './structure.js';
import { KJ } from './units.js';
import { now } from './usage.js';
import { thermochemistry } from './vibrations.js';
import { loadXtb, openGfn2, openGfnff, startXtb } from './xtb.js';

const WINDOW = 25;                      // kJ/mol above the lowest, for the final list
const MARGINS = { field: 10, rough: 5 };                // more than that at the steps before
const LOW = 12;                         // kJ/mol: the search ends when it finds no new ones below this
const ROUNDS = { least: 3, most: 12, quiet: 2 };        // of shapes, and how many without anything new
const SHAPES = { each: 40, least: 40, most: 400, job: 10 };     // in a round, for each motion, and in a job
const stopped = () => new Failure('stopped', 'Stopped.');
const BASES = 60;                       // low shapes to change in the next round
const MOST = 500;                       // that go on to GFN2-xTB
const FIELD = { gain: 1e-6, force: 5e-4 };              // when to stop, in atomic units
const ROUGH = { gain: 5e-5, force: 5e-3 };
const FINE = { gain: 2e-6, force: 4e-4 };
const BOLTZMANN = 3.166811563e-6;       // Eh/K
const SOFT = 100;                       // cm⁻¹, for vibrations below it, whose entropy the harmonic model makes too large
const ALIKE = 0.1;                      // Å, for the symmetry

// ---------------------------------------------------------------- the jobs of the helpers

// What helpers do for a molecule { atoms, numbers, charge, unpaired, solvent }
const JOBS = {
    // Go down from the first geometry
    begin(molecule) {
        const x = flat(molecule.atoms);
        return down(molecule, x, x, FINE, true);
    },

    // Random shapes around some others, which go down with the force field
    sample(molecule, { orders, bases, seed, count }) {
        const flexible = new Flexible(molecule.atoms, orders);
        const random = randomFrom(seed);
        const start = flat(molecule.atoms);
        const field = openGfnff(molecule, start);
        const found = [];
        try {
            for (let k = 0; k < count; k++) {
                let x = null;
                const base = bases[Math.floor(random() * bases.length)];
                for (let tries = 0; !x && tries < 50; tries++) x = flexible.changed(base, random, k % 2 === 1);
                if (!x) continue;
                try {
                    const shape = relax(y => field.energy(y), y => field.hessian(y), x, FIELD);
                    if (flexible.isSame(shape.x)) found.push(shape);
                } catch {
                    // the atoms were too close
                }
            }
        } finally {
            field.close();
        }
        return found.map(({ x, energy }) => ({ x, energy }));
    },

    // Go down with GFN2-xTB
    improve(molecule, { orders, x, fine }) {
        const flexible = new Flexible(molecule.atoms, orders);
        try {
            const shape = down(molecule, flat(molecule.atoms), x, fine ? FINE : ROUGH);
            return flexible.isSame(shape.x) ? shape : null;
        } catch {
            return null;
        }
    },
};

// bonds: positions with the bonds for the force field
function down(molecule, bonds, x, limits, withOrders = false) {
    const field = openGfnff(molecule, bonds);
    let method = null;
    try {
        method = openGfn2(molecule, x);
        const { x: end, energy, done } = relax(y => method.energy(y), y => field.hessian(y), x, limits);
        return { x: end, energy, done, ...(withOrders ? { orders: method.bondOrders(end) } : {}) };
    } finally {
        method?.close();
        field.close();
    }
}

export const doJob = (molecule, { name, ...options }) => JOBS[name](molecule, options);

// Web workers that take jobs from one queue, or this thread if there are none
class Crew {
    constructor(molecule) {
        Object.assign(this, { molecule, queue: [], busy: 0, workers: [], stopped: null });
    }

    async start(module) {
        const count = helpersAllowed();
        const make = () => new Worker(new URL('conformers-worker.js', import.meta.url), { type: 'module' });
        const workers = count && await startHelpers(count, make, () => ({ module, molecule: this.molecule }));
        if (this.stopped) {
            if (workers) workers.forEach(worker => worker.terminate());
            throw this.stopped;
        }
        if (!workers) return startXtb(module);
        for (const worker of workers) {
            worker.onmessage = ({ data }) => this.receive(worker, data);
            worker.onerror = e => this.stop(new Failure('worker-failed', e.message || 'A helper worker stopped.'));
        }
        this.workers = workers;
        return undefined;
    }

    // The results of some jobs, in order. told(fraction) is called now and then
    async all(jobs, told = () => {}) {
        if (this.stopped) throw this.stopped;
        let done = 0;
        if (!this.workers.length) {
            const results = [];
            for (const job of jobs) {
                results.push(doJob(this.molecule, job));
                told(++done / jobs.length);
                await new Promise(resolve => { setTimeout(resolve); });         // for a message to stop
                if (this.stopped) throw this.stopped;
            }
            return results;
        }
        return Promise.all(jobs.map(job => new Promise((resolve, reject) => {
            this.queue.push({ job, reject, resolve: value => {
                told(++done / jobs.length);
                resolve(value);
            } });
            this.next();
        })));
    }

    next() {
        for (const worker of this.workers) {
            if (worker.task || !this.queue.length) continue;
            worker.task = this.queue.shift();
            worker.since = now();
            worker.postMessage({ job: worker.task.job });
        }
    }

    receive(worker, { value, error, code, memory }) {
        const { task } = worker;
        worker.memory = memory;
        this.busy += now() - worker.since;
        worker.task = null;
        if (error === undefined) task.resolve(value);
        else task.reject(failureOf({ error, code }));
        this.next();
    }

    get memory() {
        return this.workers.reduce((sum, w) => sum + (w.memory ?? 0), 0);
    }

    // For Usage: here nothing but the helpers works
    work() {
        const time = now();
        const running = this.workers.reduce((sum, w) => sum + (w.task ? time - w.since : 0), 0);
        return { helpers: this.busy + running, waiting: time, gpu: [], usesGpu: false };
    }

    stop(why = stopped()) {
        this.stopped = why;
        for (const { task } of this.workers.splice(0).map(w => (w.terminate(), w))) task?.reject(why);
        for (const { reject } of this.queue.splice(0)) reject(why);
    }
}

// ---------------------------------------------------------------- the search

let crew = null;
let latest = 0;                         // number of the latest search, also of one that has to load first
export function stopSearch() {
    latest++;
    crew?.stop();
}
export const memoryOfSearch = () => crew?.memory ?? 0;          // bytes
export const workOfSearch = () => crew?.work() ?? { helpers: 0, waiting: now(), gpu: [], usesGpu: false };

// input: { atoms, charge, multiplicity, solvent }, as for a calculation. Returns { list, motions, orders, complete }:
// conformers { atoms, energy, ways } from the lowest energy on, where the energy is that of GFN2-xTB, in Eh,
// and ways how many there are of each, relative to each other; the numbers of bonds that turn and of rings that
// pucker; and whether the last rounds found no new ones.
export async function searchConformers({ atoms, charge, multiplicity, solvent }, report) {
    if (findFragments(atoms).length > 1) throw new Failure('invalid-input', 'A search for conformers is for one molecule at a time.');
    stopSearch();
    const number = latest;
    report('stage', 'Loading GFN-xTB');
    const numbers = atoms.map(a => ELEMENTS.indexOf(a.symbol) + 1);
    const module = await loadXtb();
    if (number !== latest) throw stopped();
    const mine = crew = new Crew({ atoms, numbers, charge, unpaired: multiplicity - 1, solvent: SOLVENT_NAMES[solvent] ?? solvent });
    try {
        await mine.start(module);
        return await search(mine, atoms, report);
    } finally {
        mine.stop();
        if (crew === mine) crew = null;
    }
}

const SOLVENT_NAMES = { 'ethyl-acetate': 'ethylacetate', 'diethyl-ether': 'ether' };     // where axtb has others

async function search(helpers, atoms, report) {
    report('stage', 'Bonds of the molecule');
    const [first] = await helpers.all([{ name: 'begin' }]);
    if (!sameBonds(atoms, withPositions(atoms, first.x))) throw new Failure('not-possible', 'The bonds change when GFN2-xTB optimizes this geometry. Optimize it first, or start from another one.');
    const { orders } = first;
    const flexible = new Flexible(atoms, orders);
    const { freedom, turning, puckering } = flexible;
    const motions = { bonds: turning.length, rings: puckering.length };
    if (!freedom) return { list: finish([first], first, atoms), motions, orders, complete: true };
    if (!flexible.isSame(first.x)) throw new Failure('not-possible', 'GFN2-xTB turns this geometry into another isomer. Optimize it first, or start from another one.');

    const above = (list, limit) => list.filter(c => (c.energy - list[0].energy) * KJ < limit);
    let found = [];
    let quiet = 0;
    const jobs = Math.ceil(Math.min(SHAPES.most, Math.max(SHAPES.least, SHAPES.each * freedom)) / SHAPES.job);
    for (let round = 0; round < ROUNDS.most && (round < ROUNDS.least || quiet < ROUNDS.quiet); round++) {
        report('stage', `Trying shapes, round ${round + 1}${found.length ? `: ${found.length.toLocaleString('en-US')} so far` : ''}`);
        const bases = found.length ? above(found, WINDOW).slice(0, BASES).map(c => c.x) : [first.x];
        const before = found;
        const more = await helpers.all(Array.from({ length: jobs }, (_, k) => ({ name: 'sample', orders, bases, seed: 1e5 * (round + 1) + k, count: SHAPES.job })), f => report('progress', f));
        found = flexible.distinct([...found, ...more.flat()]);
        quiet = above(found, LOW).some(c => !before.some(b => flexible.alike(b, c))) ? 0 : quiet + 1;
    }

    const improve = async (name, list, fine) => {
        report('stage', `${name} ${list.length.toLocaleString('en-US')} shapes with GFN2-xTB`);
        const better = await helpers.all(list.map(({ x }) => ({ name: 'improve', orders, x, fine })), f => report('progress', f));
        return flexible.distinct(better.filter(Boolean));
    };
    // The first geometry too, which the force field may not find
    const candidates = above(found, WINDOW + MARGINS.field);
    const rough = await improve('Improving', [...candidates.slice(0, MOST), first], false);
    const fine = await improve('Finishing', above(rough, WINDOW + MARGINS.rough), true);
    if (!fine.length) throw new Failure('not-converged', 'GFN2-xTB did not converge for any shape of this molecule.');
    return { list: finish(above(fine, WINDOW), first, atoms), motions, orders, complete: quiet >= ROUNDS.quiet && candidates.length <= MOST };
}

// All laid over the lowest one, and that over the first geometry
function finish(list, first, atoms) {
    const heavy = atoms.flatMap((a, i) => (a.symbol === 'H' ? [] : [i]));
    const some = heavy.length > 2 ? heavy : atoms.map((_, i) => i);
    const lowest = laidOver(list[0].x, first.x, some);
    const shapes = list.map(({ x, energy }) => ({ energy, atoms: withPositions(atoms, laidOver(x, lowest, some)) }));
    // A shape without symmetry comes with equal atoms in more places, and one that differs from its mirror image twice
    const ways = shapes.map(c => (isChiral(c.atoms, ALIKE) ? 2 : 1) / symmetryNumber(c.atoms, ALIKE));
    const least = Math.min(...ways);
    return shapes.map((c, k) => ({ ...c, ways: ways[k] / least }));
}

// The part of the molecules in each conformer at a temperature in K, from energies in Eh and ways
export function populations(list, temperature) {
    const lowest = Math.min(...list.map(c => c.energy));
    const weights = list.map(({ energy, ways }) => ways * Math.exp(-(energy - lowest) / (BOLTZMANN * temperature)));
    const sum = weights.reduce((a, b) => a + b, 0);
    return weights.map(w => w / sum);
}

// The Gibbs energy in Eh of a conformer { atoms, energy, modes } as an ideal gas at 1 atm, without its symmetry, which
// is in the ways
export const gibbsOf = ({ atoms, energy, modes }, multiplicity, temperature) => energy + thermochemistry(atoms,
    modes.filter(m => m.frequency > 0).map(m => Math.max(m.frequency, SOFT)), multiplicity, { temperature, pressure: 101325 }).gibbs;
