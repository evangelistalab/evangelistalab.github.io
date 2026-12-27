// Helper worker of the SCF app for a search for conformers, driven by the Crew in conformers.js

import { doJob } from './conformers.js';
import { memoryHeld, startXtb } from './xtb.js';

let molecule = null;

self.onmessage = ({ data }) => {
    if (data.module) {
        startXtb(data.module);
        molecule = data.molecule;
        return;
    }
    try {
        const value = doJob(molecule, data.job);
        self.postMessage({ value, memory: memoryHeld() });
    } catch (err) {
        self.postMessage({ error: err.message ?? String(err), memory: memoryHeld() });
    }
};
