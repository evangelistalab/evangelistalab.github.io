// Web workers that share the work of a calculation or of a search

import { settings } from './settings.js';

const USUAL = 8;
const PATIENCE = 10000;                 // ms for helpers to start, and
const GRACE = 1000;                     // more for answers that wait, if this thread was busy

export const helpersAllowed = () => (typeof Worker === 'undefined' ? 0 : Math.max(0, Math.min((globalThis.navigator?.hardwareConcurrency ?? 1) - 1, settings.helpers ?? USUAL)));

// Start some with make(), and send message(number) to each. Resolves to all of them when each has answered, or to
// null if any did not, as some embedded browsers have no workers inside of workers. Then the work has to go on without
export async function startHelpers(count, make, message) {
    const workers = [];
    let timer;
    try {
        await Promise.race([
            Promise.all(Array.from({ length: count }, (_, part) => new Promise((resolve, reject) => {
                const worker = make();
                workers.push(worker);
                worker.onmessage = resolve;
                worker.onerror = worker.onmessageerror = reject;
                worker.postMessage(message(part));
            }))),
            new Promise((_, reject) => { timer = setTimeout(() => { timer = setTimeout(reject, GRACE); }, PATIENCE); }),
        ]);
        return workers;
    } catch {
        workers.forEach(worker => worker.terminate());
        return null;
    } finally {
        clearTimeout(timer);
    }
}
