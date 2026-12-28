// Helper worker: one engine, driven by a WorkerPool (pool.js).

import { PropertyEngine as Engine } from './engine-properties.js';
import { problemOf } from './errors.js';
import { memoryHeld, releaseAll, startKernels } from './native.js';
import { now } from './usage.js';

let engine = null;
let part = 0;
let busy = 0;                           // ms at work, without the time to wait for the graphics processor

// Those of all arrays in a result, to hand them over instead of copying them
function buffersOf(value) {
    if (ArrayBuffer.isView(value)) return [value.buffer];
    return value && typeof value === 'object' ? Object.values(value).flatMap(buffersOf) : [];
}

self.onmessage = async ({ data }) => {
    if (!engine) {
        startKernels(data.code);
        part = data.part;
        engine = new Engine(part, data.parts);
        self.postMessage('ready');
        return;
    }
    const { id, method, argument } = data;
    const start = now();
    let working = true;                 // on this task, and not on another while this one waits
    const send = (message, moved = []) => self.postMessage({
        id, part, memory: memoryHeld(), gpuMemory: engine.gpu?.held ?? 0,
        busy: busy + (working ? now() - start : 0), gpuTimes: engine.gpu?.busy.splice(0) ?? [], ...message,
    }, moved);
    const pause = () => {
        if (working) busy += now() - start;
        working = false;
    };
    try {
        if (method === 'setup') releaseAll();
        const doing = engine[method](argument, progress => send({ progress }));
        pause();
        const value = await doing;
        send({ value }, buffersOf(value));
    } catch (err) {
        pause();
        send(problemOf(err));
    }
};
