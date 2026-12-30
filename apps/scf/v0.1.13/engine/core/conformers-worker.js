// Helper worker for a search for conformers, driven by the Crew in conformers.js

import { doJob } from './conformers.js';
import { problemOf } from './errors.js';
import { memoryHeld, startXtb } from './xtb.js';

let molecule = null;

self.onmessage = ({ data }) => {
    if (data.module) {
        startXtb(data.module);
        molecule = data.molecule;
        self.postMessage('ready');
        return;
    }
    try {
        const value = doJob(molecule, data.job);
        self.postMessage({ value, memory: memoryHeld() });
    } catch (err) {
        self.postMessage({ ...problemOf(err), memory: memoryHeld() });
    }
};
