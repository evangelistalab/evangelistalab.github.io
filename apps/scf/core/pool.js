// A team of engines that split every task between them. Large calculations use
// one web worker per engine; small ones, and environments without workers, run a
// single engine in place. GitHub Pages cannot enable shared memory, so the
// workers keep their own data and only exchange small matrices after the setup.

import { PropertyEngine as Engine } from './engine-properties.js';
import { loadKernels, memoryHeld } from './native.js';

class LocalPool {
    constructor() {
        this.parts = 1;
        this.engine = new Engine();
    }

    // Run a method of every engine. args(part) gives the argument of each one.
    async run(method, args, { progress = () => {} } = {}) {
        return [this.engine[method](args(0), progress)];
    }
}

class WorkerPool {
    constructor(parts, module) {
        this.parts = parts;
        this.calls = new Map();
        this.next = 0;
        this.memory = new Array(parts).fill(0);         // bytes that each worker holds
        this.workers = Array.from({ length: parts }, (_, part) => {
            const worker = new Worker(new URL('engine-worker.js', import.meta.url), { type: 'module' });
            worker.onmessage = ({ data }) => this.receive(data);
            worker.onerror = e => this.fail(new Error(e.message || 'A helper worker failed to start.'));
            worker.postMessage({ part, parts, module });
            return worker;
        });
    }

    receive({ id, part, memory, progress, value, error }) {
        this.memory[part] = memory;
        const call = this.calls.get(id);
        if (!call) return;
        if (progress !== undefined) {
            call.fractions[part] = progress;
            call.progress(call.fractions.reduce((a, b) => a + b) / this.parts);
            return;
        }
        if (error !== undefined) {
            this.calls.delete(id);
            call.reject(new Error(error));
            return;
        }
        call.values[part] = value;
        if (--call.left === 0) {
            this.calls.delete(id);
            call.resolve(call.values);
        }
    }

    fail(error) {
        for (const call of this.calls.values()) call.reject(error);
        this.calls.clear();
        this.broken = error;
    }

    // transfer(argument) lists buffers to move to the worker instead of copying
    run(method, args, { progress = () => {}, transfer = () => [] } = {}) {
        if (this.broken) return Promise.reject(this.broken);
        return new Promise((resolve, reject) => {
            const id = this.next++;
            this.calls.set(id, {
                resolve, reject, progress, values: [], left: this.parts, fractions: new Array(this.parts).fill(0),
            });
            this.workers.forEach((worker, part) => {
                const argument = args(part);
                worker.postMessage({ id, method, argument }, transfer(argument));
            });
        });
    }
}

let team = null;
let alone = null;

// Bytes that this thread and the workers hold for the kernels
export const memoryOfAll = () => memoryHeld() + (team?.memory ?? []).reduce((a, b) => a + b, 0);

// The pool for a calculation of a given cost: basis² × fitting functions, times four
// for DFT and ten if vibrations or excited states follow. Workers take a moment to
// start, so small jobs do without. Call loadKernels first.
export async function choosePool(cost) {
    alone ??= new LocalPool();
    const cores = globalThis.navigator?.hardwareConcurrency ?? 1;
    const parts = Math.min(cores - 1, 8);
    if (cost < 2e6 || parts < 2 || typeof Worker === 'undefined') return alone;
    team ??= new WorkerPool(parts, await loadKernels());
    return team.broken ? alone : team;
}
