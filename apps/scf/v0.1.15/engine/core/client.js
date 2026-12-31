// The way into the engine for a page: calculations that run in web workers.

import { ELEMENTS } from './elements.js';
import { Failure, failureOf } from './errors.js';
import { METHODS } from './functionals.js';
import { shapeOf } from './grid.js';
import { complete } from './input.js';
import { idOf } from './journal.js';
import { settings } from './settings.js';
import { BOHR } from './units.js';

// The id that a calculation with this input has among those of listSaved, while it did not end
export const savedId = input => idOf(complete(input));

// Why a promise of Engine does not bring anything, if somebody stopped it
export class Stopped extends Failure {
    constructor() {
        super('stopped', 'Stopped');
        this.name = 'Stopped';
    }
}

// Does one calculation at a time, and keeps the orbitals of the last one. README.md has the inputs,
// the results, and what onProgress(kind, value) gets.
//   onMemory({ memory, gpuMemory }): bytes held by the workers, when that changes;
//   onUsage({ cpu, gpu }): the parts of the processors at work, now and then, or null when it stops
export class Engine {
    #worker = null;
    #calls = new Map();             // id → { type, resolve, reject, onProgress }
    #last = 0;                      // id
    #onMemory;
    #onUsage;

    constructor({ onMemory = () => {}, onUsage = () => {} } = {}) {
        this.#onMemory = onMemory;
        this.#onUsage = onUsage;
    }

    // Resolves to the result. Ends what still runs. about: any data to find with this calculation in listSaved
    async calculate(input, { about = null, onProgress } = {}) {
        const all = complete(input);
        this.#makeWay();
        return this.#ask('run', { input: all, about }, onProgress);
    }

    // The conformers of a molecule { atoms, charge, multiplicity, solvent } with GFN2-xTB. The last result stays.
    async findConformers(input, { onProgress } = {}) {
        const { atoms, charge, multiplicity, solvent } = complete(input);
        this.#makeWay();
        return this.#ask('search', { input: { atoms, charge, multiplicity, solvent } }, onProgress);
    }

    // What follows is about the last result. id: that of the result, to be sure that it still is the last one

    // Values of an orbital or density on a regular grid: { id, fields, potential }
    evaluate(what, box, { id = null } = {}) {
        return this.#ask('field', { what, box, of: id });
    }

    // Values of some orbitals at points [x, y, z] in bohr, in double precision: a Float64Array for each orbital
    evaluateAt(orbitals, points, { id = null } = {}) {
        return this.#ask('values', { orbitals, points, of: id });
    }

    // Atoms, basis set and orbitals as numbers, as core/wavefunction.js describes them, and the id. bonds: the bond
    // orbitals, and not the canonical ones; overlap: the overlap matrix too
    wavefunction({ bonds = false, overlap = false, id = null } = {}) {
        return this.#ask('wavefunction', { bonds, overlap, of: id });
    }

    // The natural transition orbitals of an excited state: { id, pairs: [{ spin, weight, hole, electron }] }, with coefficients as above
    transitionOrbitals(state, { id = null } = {}) {
        return this.#ask('transition', { state, of: id });
    }

    // Orbitals as the text of a Molden file. bonds: as above
    molden({ bonds = false, id = null } = {}) {
        return this.#ask('molden', { bonds, of: id });
    }

    // Is there a last result, or one on its way?
    get isAlive() {
        return Boolean(this.#worker);
    }

    // End everything and forget the last result, with its orbitals. What was asked for rejects with Stopped.
    stop() {
        this.#end(new Stopped());
    }

    // End a search for conformers, but keep the last result
    stopSearch() {
        const searches = [...this.#calls].filter(([, call]) => call.type === 'search');
        if (!searches.length) return;
        this.#worker.postMessage({ type: 'stop' });
        for (const [id, call] of searches) {
            this.#calls.delete(id);
            call.reject(new Stopped());
        }
    }

    // An idle worker stays, along with its helpers
    #makeWay() {
        this.stopSearch();
        if ([...this.#calls.values()].some(call => call.type === 'run')) this.stop();
    }

    #ask(type, request, onProgress = () => {}) {
        this.#worker ??= this.#start();
        const id = ++this.#last;
        return new Promise((resolve, reject) => {
            this.#calls.set(id, { type, resolve, reject, onProgress });
            this.#worker.postMessage({ type, id, settings: { ...settings }, ...request });
        });
    }

    #start() {
        const worker = new Worker(new URL('worker.js', import.meta.url), { type: 'module' });
        worker.onmessage = ({ data }) => this.#receive(data);
        worker.onerror = e => this.#end(new Failure('worker-failed', e.message || 'The calculation could not start.'));
        return worker;
    }

    #receive({ type, id, kind, value, error, code }) {
        if (type === 'memory') return this.#onMemory(value);
        if (type === 'usage') return this.#onUsage(value);
        const call = this.#calls.get(id);
        if (!call) return undefined;            // stopped
        if (type === 'report') return call.onProgress(kind, value);
        this.#calls.delete(id);
        return type === 'done' ? call.resolve(value) : call.reject(failureOf({ error, code }));
    }

    #end(error) {
        if (!this.#worker) return;
        this.#worker.onmessage = this.#worker.onerror = null;
        this.#worker.terminate();
        this.#worker = null;
        const calls = [...this.#calls.values()];
        this.#calls.clear();
        this.#onMemory({ memory: 0, gpuMemory: 0 });
        this.#onUsage(null);
        for (const { reject } of calls) reject(error);
    }
}

const numberOf = symbol => ELEMENTS.indexOf(symbol) + 1;

// The integration grid around an atom, before it leaves out points that do not matter in the molecule:
// how many shells, points on the largest of them, and points on all. level: 'coarse', 'medium' or 'fine'
export const gridShape = (symbol, level, method) => shapeOf(numberOf(symbol), level, METHODS[method].grid);

// Count the points that the grids of some levels have for a molecule. Calls onCount(level, count) for each,
// and returns a function that stops this
export function countGridPoints(atoms, { method, levels }, onCount) {
    const worker = new Worker(new URL('grid-worker.js', import.meta.url), { type: 'module' });
    let left = levels.length;
    worker.onmessage = ({ data: { level, count } }) => {
        if (!--left) worker.terminate();
        onCount(level, count);
    };
    worker.postMessage({ atoms: atoms.map(({ symbol, x, y, z }) => ({ Z: numberOf(symbol), x: x / BOHR, y: y / BOHR, z: z / BOHR })), levels, accuracy: METHODS[method].grid });
    return () => worker.terminate();
}
