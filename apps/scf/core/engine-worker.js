// Helper worker of the SCF app: one engine, driven by a WorkerPool (pool.js).

import { PropertyEngine as Engine } from './engine-properties.js';
import { describe, releaseAll, startKernels } from './native.js';

let engine = null;
let part = 0;

// The memory of all arrays in a result, to hand it over instead of copying it
function memoryOf(value) {
    if (ArrayBuffer.isView(value)) return [value.buffer];
    return value && typeof value === 'object' ? Object.values(value).flatMap(memoryOf) : [];
}

self.onmessage = ({ data }) => {
    if (!engine) {
        startKernels(data.module);
        part = data.part;
        engine = new Engine(part, data.parts);
        return;
    }
    const { id, method, argument } = data;
    try {
        if (method === 'setup') releaseAll();
        const value = engine[method](argument, progress => self.postMessage({ id, part, progress }));
        self.postMessage({ id, part, value }, memoryOf(value));
    } catch (err) {
        self.postMessage({ id, part, error: describe(err) });
    }
};
