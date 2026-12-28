// The way into the engine for a page: calculations that run in web workers.

import { idOf } from './journal.js';
import { BASES, ELEMENTS } from './elements.js';
import { METHODS } from './functionals.js';
import { shapeOf } from './grid.js';
import { SOLVENTS } from './solvents.js';
import { BOHR } from './units.js';

// What a calculation takes where its input says nothing
const DEFAULTS = { charge: 0, multiplicity: 1, method: 'b3lyp', dispersion: false, basis: 'def2-svp', solvent: null, grid: 'medium', guess: 'sap', gpu: true };

// The names of saved calculations depend on the order of the input, so the defaults go to its end
function complete(input) {
    const all = { ...input };
    for (const [key, value] of Object.entries(DEFAULTS)) all[key] ??= value;
    for (const [key, table] of [['method', METHODS], ['basis', BASES], ['solvent', SOLVENTS]]) {
        if (all[key] !== null && !Object.hasOwn(table, all[key])) throw new Error(`There is no ${key} "${all[key]}".`);
    }
    const strange = all.atoms.find(a => !ELEMENTS.includes(a.symbol));
    if (strange) throw new Error(`There is no element "${strange.symbol}".`);
    return all;
}

// The id that a calculation with this input has among those of listSaved, while it did not end
export const savedId = input => idOf(complete(input));

// Why a promise of Engine does not bring anything, if somebody stopped it
export class Stopped extends Error {
    constructor() {
        super('Stopped');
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

    // Values of an orbital or density of the last result: { fields, potential }
    evaluate(what, box) {
        return this.#ask('field', { what, box });
    }

    // Its orbitals as the text of a Molden file. bonds: the bond orbitals, and not the canonical ones
    molden({ bonds = false } = {}) {
        return this.#ask('molden', { bonds });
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
            this.#worker.postMessage({ type, id, ...request });
        });
    }

    #start() {
        const worker = new Worker(new URL('worker.js', import.meta.url), { type: 'module' });
        worker.onmessage = ({ data }) => this.#receive(data);
        worker.onerror = e => this.#end(new Error(e.message || 'The calculation could not start.'));
        return worker;
    }

    #receive({ type, id, kind, value, message }) {
        if (type === 'memory') return this.#onMemory(value);
        if (type === 'usage') return this.#onUsage(value);
        const call = this.#calls.get(id);
        if (!call) return undefined;            // stopped
        if (type === 'report') return call.onProgress(kind, value);
        this.#calls.delete(id);
        return type === 'done' ? call.resolve(value) : call.reject(new Error(message));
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
