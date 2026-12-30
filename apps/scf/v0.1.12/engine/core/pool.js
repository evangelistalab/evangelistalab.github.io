// A team of engines that split every task between them. Large calculations use
// one web worker per engine; small ones, and environments without workers, run a
// single engine in place. GitHub Pages cannot enable shared memory, so the
// workers keep their own data and only exchange small matrices after the setup.

import { PropertyEngine as Engine } from './engine-properties.js';
import { Failure, failureOf } from './errors.js';
import { helpersAllowed, startHelpers } from './helpers.js';
import { loadKernels, memoryHeld } from './native.js';
import { now } from './usage.js';

class LocalPool {
    constructor() {
        this.parts = 1;
        this.engine = new Engine();
    }

    // Run a method of every engine. args(part) gives the argument of each one.
    async run(method, args, { progress = () => {} } = {}) {
        return [await this.engine[method](args(0), progress)];
    }
}

class WorkerPool {
    // workers: from startHelpers
    constructor(workers) {
        const parts = workers.length;
        Object.assign(this, { parts, workers });
        this.calls = new Map();
        this.next = 0;
        this.held = Array.from({ length: parts }, () => ({ memory: 0, gpuMemory: 0, busy: 0 }));      // bytes that each worker holds, and ms of work
        this.gpuTimes = [];                             // [start, end] when the graphics processor worked
        this.waiting = 0;                               // ms with a task for the workers
        this.since = null;                              // the start of these now
        for (const worker of workers) {
            worker.onmessage = ({ data }) => this.receive(data);
            worker.onerror = e => this.fail(new Failure('worker-failed', e.message || 'A helper worker stopped.'));
        }
    }

    // Call this after a change of the calls
    watch() {
        if (this.calls.size && this.since === null) this.since = now();
        if (!this.calls.size && this.since !== null) {
            this.waiting += now() - this.since;
            this.since = null;
        }
    }

    receive({ id, part, memory, gpuMemory, busy, gpuTimes, progress, value, error, code }) {
        this.held[part] = { memory, gpuMemory, busy };
        this.gpuTimes.push(...gpuTimes);
        const call = this.calls.get(id);
        if (!call) return;
        if (progress !== undefined) {
            call.fractions[part] = progress;
            call.progress(call.fractions.reduce((a, b) => a + b) / this.parts);
            return;
        }
        if (error !== undefined) {
            this.calls.delete(id);
            this.watch();
            call.reject(failureOf({ error, code }));
            return;
        }
        call.values[part] = value;
        if (--call.left === 0) {
            this.calls.delete(id);
            this.watch();
            call.resolve(call.values);
        }
    }

    fail(error) {
        for (const call of this.calls.values()) call.reject(error);
        this.calls.clear();
        this.watch();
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
            this.watch();
            this.workers.forEach((worker, part) => {
                const argument = args(part);
                worker.postMessage({ id, method, argument }, transfer(argument));
            });
        });
    }
}

let team = null;                        // null also if the workers did not start
let starting = null;
let alone = null;

const totalOf = name => (team?.held ?? []).reduce((sum, h) => sum + h[name], 0);
const gpuHere = () => alone?.engine.gpu;

// Bytes that this thread and the workers hold for the kernels, and on the graphics processor
export const memoryOfAll = () => ({ memory: memoryHeld() + totalOf('memory'), gpuMemory: totalOf('gpuMemory') + (gpuHere()?.held ?? 0) });

// What Usage counts
export const workOfAll = () => ({
    helpers: totalOf('busy'),
    waiting: team ? team.waiting + (team.since === null ? 0 : now() - team.since) : 0,
    gpu: [...team?.gpuTimes.splice(0) ?? [], ...gpuHere()?.busy.splice(0) ?? []],
    usesGpu: memoryOfAll().gpuMemory > 0,
});

// The pool for a calculation of a given cost: basis² × fitting functions, times four
// for DFT and ten if vibrations or excited states follow. Workers take a moment to
// start, so small jobs do without, and so does everything if they do not start. Call loadKernels first.
export async function choosePool(cost) {
    alone ??= new LocalPool();
    const parts = helpersAllowed();
    if (cost < 2e6 || parts < 2) return alone;
    starting ??= loadKernels().then(code => startHelpers(parts, () => new Worker(new URL('engine-worker.js', import.meta.url), { type: 'module' }), part => ({ part, parts, code })))
        .then(workers => { team = workers && new WorkerPool(workers); });
    await starting;
    return !team || team.broken ? alone : team;
}
