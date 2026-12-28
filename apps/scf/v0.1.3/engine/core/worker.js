// Web worker that runs calculations off the main thread, and evaluates orbitals and densities
// of the last one. Only client.js talks to it, and stops a calculation by terminating it, which
// also ends its helpers. It answers each request with { type: 'done', id, value } or
// { type: 'error', id, error, code }, and before that sends { type: 'report', id, kind, value }.

import { averageConformers } from './average.js';
import { FITTING } from './basis.js';
import { calculate, packLast } from './calculate.js';
import { compareConformers } from './compare.js';
import { memoryOfSearch, searchConformers, stopSearch, workOfSearch } from './conformers.js';
import { Failure, lacksMemory, problemOf } from './errors.js';
import { molden } from './export.js';
import { evaluateField, fieldsOf } from './fields.js';
import { METHODS } from './functionals.js';
import { spelledOut } from './input.js';
import { closeJournal, openJournal } from './journal.js';
import { memoryOfAll, workOfAll } from './pool.js';
import { potentialGrid } from './potential.js';
import { Outdated } from './saved.js';
import { settings } from './settings.js';
import { SOLVENTS } from './solvents.js';
import { Usage } from './usage.js';
import { VERSION } from './version.js';
import { rowsOfOrbitals, valuesAt, wavefunction } from './wavefunction.js';

// The last result, for plots and for calculations that go on from it, as calculate returns it, and its id
let last = null;
let number = 0;
const session = Math.random().toString(36).slice(2, 10);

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
        await closeJournal(!lacksMemory(err));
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
        last.id = `${session}-${++number}`;
        const { calc, second, axial, changes, localized, flow, ...value } = last.result;
        return [{ id: last.id, engine: `fortejs ${VERSION}`, input: spelledOut(input), model: modelOf(input, last.result), ...value }];
    },

    // The last result stays
    search: async (id, { input }) => [await watched(id, workOfSearch, report => searchConformers(input, report))],

    async field(id, { what, box, of }) {
        const { result: { calc, localized, flow, path }, natural } = theLast(of);
        const fields = [];
        for (const field of fieldsOf(what, { calc, natural, localized, flow, path })) fields.push(await evaluateField(calc, field, box));
        const potential = what.density === 'potential' ? await potentialGrid(calc, box) : null;
        return [{ id: last.id, fields, potential }, fields.map(f => f.buffer)];
    },

    async molden(id, { bonds, of }) {
        const { calc } = theLast(of).result;
        return [molden(calc, bonds ? bondOrbitals() : null)];
    },

    async wavefunction(id, { bonds, overlap, of }) {
        const { calc, energy } = theLast(of).result;
        const orbitals = bonds ? bondOrbitals() : calc.orbitals.map(({ C, eps }, s) => ({ C, eps, no: calc.Os[s].no }));
        return [{ id: last.id, ...wavefunction(calc, energy, orbitals, { overlap }) }];
    },

    // Pairs of natural transition orbitals of an excited state
    async transition(id, { state, of }) {
        const { result: { calc: { basis } }, natural } = theLast(of);
        if (!natural?.[state]) throw new Failure('no-result', `The last calculation has no excited state ${state}.`);
        return [{ id: last.id, pairs: natural[state].map(({ spin, weight, hole, electron }) => ({ spin, weight, hole: rowsOfOrbitals(hole, basis), electron: rowsOfOrbitals(electron, basis) })) }];
    },

    async values(id, { orbitals, points, of }) {
        const { result: { calc, localized }, natural } = theLast(of);
        return [valuesAt(calc, orbitals.map(({ part, ...what }) => {
            const [first, second] = fieldsOf(what, { calc, natural, localized });
            const { orbital } = part === 'electron' && second ? second : first;
            if (!orbital) throw new Failure('invalid-input', 'This has values of orbitals only.');
            return orbital;
        }), points)];
    },
};

// of: the id that the result should have, or null for any
function theLast(of) {
    if (!last) throw new Failure('no-result', 'There are no orbitals yet: do a calculation first.');
    if (of && of !== last.id) throw new Failure('other-result', 'Another calculation has taken the place of this result.');
    return last;
}

function bondOrbitals() {
    const { calc: { basis: { n } }, localized, bonding } = last.result;
    if (!localized) throw new Failure('no-result', 'The last calculation has no bond orbitals.');
    return localized.map((C, s) => ({ C, eps: bonding.orbitals[s].map(o => o.energy), m: C.length / n, no: C.length / n }));
}

// What the calculation approximates, besides the method and the basis set
function modelOf({ method, dispersion, grid, solvent }, { core, calc }) {
    const { terms, d2 } = METHODS[method];
    return {
        fittingBasis: FITTING, grid: terms ? grid : null, responseGrid: calc.responseGrid, dispersion: d2 ? 'D2' : calc.dispersion ? 'D3(BJ)' : null,
        solvent: solvent ? { model: 'C-PCM', name: SOLVENTS[solvent].name, epsilon: SOLVENTS[solvent].epsilon } : null, coreElectrons: core,
    };
}

self.onmessage = async ({ data: { type, id, settings: chosen, ...request } }) => {
    Object.assign(settings, chosen);
    if (type === 'stop') {
        stopSearch();
        return;
    }
    try {
        const [value, transfer = []] = await REQUESTS[type](id, request);
        self.postMessage({ type: 'done', id, value }, transfer);
    } catch (err) {
        self.postMessage({ type: 'error', id, ...problemOf(err) });
    }
    tellMemory();
};
