// Helper worker of the SCF app: one engine, driven by a WorkerPool (pool.js).

import { PropertyEngine as Engine } from './engine-properties.js';
import { describe, memoryHeld, releaseAll, startKernels } from './native.js';

let engine = null;
let part = 0;

// Those of all arrays in a result, to hand them over instead of copying them
function buffersOf(value) {
    if (ArrayBuffer.isView(value)) return [value.buffer];
    return value && typeof value === 'object' ? Object.values(value).flatMap(buffersOf) : [];
}

self.onmessage = ({ data }) => {
    if (!engine) {
        startKernels(data.module);
        part = data.part;
        engine = new Engine(part, data.parts);
        return;
    }
    const { id, method, argument } = data;
    const send = (message, moved = []) => self.postMessage({ id, part, memory: memoryHeld(), ...message }, moved);
    try {
        if (method === 'setup') releaseAll();
        const value = engine[method](argument, progress => send({ progress }));
        send({ value }, buffersOf(value));
    } catch (err) {
        send({ error: describe(err) });
    }
};
