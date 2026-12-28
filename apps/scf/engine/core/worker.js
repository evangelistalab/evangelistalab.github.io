// Web worker that runs calculations off the main thread, and evaluates orbitals and densities
// of the last one. Only client.js talks to it, and stops a calculation by terminating it, which
// also ends its helpers. It answers each request with { type: 'done', id, value } or
// { type: 'error', id, message }, and before that sends { type: 'report', id, kind, value }.

import { averageConformers } from './average.js';
import { calculate, packLast } from './calculate.js';
import { compareConformers } from './compare.js';
import { memoryOfSearch, searchConformers, stopSearch, workOfSearch } from './conformers.js';
import { molden } from './export.js';
import { evaluateField, fieldsOf } from './fields.js';
import { closeJournal, openJournal } from './journal.js';
import { NO_MEMORY, describe } from './native.js';
import { memoryOfAll, workOfAll } from './pool.js';
import { potentialGrid } from './potential.js';
import { Outdated } from './saved.js';
import { Usage } from './usage.js';

// The last result, for plots and for calculations that go on from it, as calculate returns it
let last = null;

// Tell how much memory the kernels hold and, now and then, how busy the processors are
let told = '';
function tellMemory() {
    const held = memoryOfAll();
    held.memory += memoryOfSearch();
    const text = JSON.stringify(held);
    if (text !== told) self.postMessage({ type: 'memory', value: held });
    told = text;
}

function tellUsage(value) {
    if (value) self.postMessage({ type: 'usage', value });
}

// A calculation that goes on where the same one stopped, if it did
async function runSaved(input, about, before, report) {
    if (input.restore) return calculate(input, report);
    const recovered = await openJournal(input, about);
    if (recovered) report('recovered', recovered);
    try {
        const now = input.average ? await averageConformers(input, report) : input.conformers ? await compareConformers(input, report) : await calculate(input, report, before);
        await closeJournal(true, { key: now.key, input: { ...input, atoms: now.result.atoms }, value: packLast(now) });
        return now;
    } catch (err) {
        // Another try could have more memory, but any other error would come again
        await closeJournal(describe(err) !== NO_MEMORY);
        if (err instanceof Outdated && recovered) return runSaved(input, about, null, report);
        throw err;
    }
}

// Run a job and tell how busy the processors are meanwhile. work: as for Usage
async function watched(id, work, job) {
    const usage = new Usage(work);
    const timer = setInterval(() => {
        tellUsage(usage.sample());
        tellMemory();
    }, 300);
    try {
        const value = await job((kind, value) => {
            self.postMessage({ type: 'report', id, kind, value });
            tellMemory();
            tellUsage(usage.sample());
        });
        tellUsage({ ...usage.average(), done: true });
        return value;
    } finally {
        clearInterval(timer);
    }
}

// What the requests do. Each returns the value of the answer, and maybe what to transfer
const REQUESTS = {
    async run(id, { input, about }) {
        const before = last;
        last = null;
        last = await watched(id, workOfAll, report => runSaved(input, about, before, report));
        await last.result.calc.pool.run('freeGpu', () => null);
        tellMemory();
        const { calc, second, axial, changes, localized, flow, ...value } = last.result;
        return [value];
    },

    // The last result stays
    search: async (id, { input }) => [await watched(id, workOfSearch, report => searchConformers(input, report))],

    async field(id, { what, box }) {
        const { result: { calc, localized, flow, path }, natural } = theLast();
        const fields = [];
        for (const field of fieldsOf(what, { calc, natural, localized, flow, path })) fields.push(await evaluateField(calc, field, box));
        const potential = what.density === 'potential' ? await potentialGrid(calc, box) : null;
        return [{ fields, potential }, fields.map(f => f.buffer)];
    },

    async molden(id, { bonds }) {
        const { calc, localized, bonding: found } = theLast().result;
        const { n } = calc.basis;
        if (bonds && !localized) throw new Error('The last calculation has no bond orbitals.');
        return [molden(calc, bonds ? localized.map((C, s) => ({ C, eps: found.orbitals[s].map(o => o.energy), m: C.length / n, no: C.length / n })) : null)];
    },
};

function theLast() {
    if (!last) throw new Error('There are no orbitals yet: do a calculation first.');
    return last;
}

self.onmessage = async ({ data: { type, id, ...request } }) => {
    if (type === 'stop') {
        stopSearch();
        return;
    }
    try {
        const [value, transfer = []] = await REQUESTS[type](id, request);
        self.postMessage({ type: 'done', id, value }, transfer);
    } catch (err) {
        self.postMessage({ type: 'error', id, message: describe(err) });
    }
    tellMemory();
};
