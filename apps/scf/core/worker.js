// Web worker of the SCF app: runs calculations off the main thread, and evaluates
// orbitals and densities of the last one for the 3D view. The page stops a
// calculation by terminating the worker, which also ends its helpers.

import { bonding } from './bonding.js';
import { Clock, addTimes } from './clock.js';
import { interactionEnergy } from './counterpoise.js';
import { couplings } from './couplings.js';
import { axialTensors } from './dichroism.js';
import { excitedStates } from './excited.js';
import { molden } from './export.js';
import { evaluateField, fieldsOf } from './fields.js';
import { nuclearGradient } from './gradient.js';
import { nuclearHessian } from './hessian.js';
import { largest } from './linalg.js';
import { magneticProperties } from './magnetic.js';
import { describe } from './native.js';
import { optimizeGeometry } from './optimize.js';
import { reactionPath } from './path.js';
import { checkParts, findParts } from './parts.js';
import { memoryOfAll, workOfAll } from './pool.js';
import { potentialGrid } from './potential.js';
import { principal, properties } from './properties.js';
import { polarizabilityDerivatives } from './raman.js';
import { runSCF } from './scf.js';
import { TIGHT, findStationaryPoint } from './stationary.js';
import { isChiral } from './structure.js';
import { Usage } from './usage.js';
import { kindOfPoint, normalModes } from './vibrations.js';

// The last result, for plots and for calculations that go on from it: { key, tight,
// result, natural }, with the input it belongs to, whether the orbitals are converged
// for the response, and the natural transition orbitals
let last = null;

const keyOf = ({ charge, multiplicity, method, dispersion, solvent, basis, grid, guess }, atoms) =>
    JSON.stringify([atoms, charge, multiplicity, method, dispersion, solvent, basis, grid, guess]);

// input: as in runSCF, with optimize, to move the atoms unless the forces vanish
// already, or transition, to move them to a transition state unless they are at one, uphill
// along a direction or null; vibrations, raman, magnetic, couplings and path, true or false; excited, null
// or the options of excitedStates; and interaction, null or { chosen } for findParts. path needs transition, and that and raman
// need vibrations; couplings need magnetic. Goes on
// from the last result if it is for the same molecule and method. Returns the result of runSCF
// with its atoms, properties and largest force, and, now or from before, optimization,
// vibrations, excited, magnetic, interaction and path; the last five are { error } if they failed. With a
// solvent also solvation, the energy it wins, or { error }.
async function calculate(input, report) {
    const response = Boolean(input.vibrations || input.excited || input.magnetic);
    const more = input.optimize || input.interaction || response;
    const before = more && last?.result.converged && last.key === keyOf(input, input.atoms) ? last : null;
    let { result, natural, tight } = before ?? { result: null, natural: null, tight: false };
    last = null;
    if (input.optimize && (!result || kindOfPoint(result.force) !== 'stationary')) {
        result = await optimizeGeometry(input, report, { start: result?.calc.orbitals });
        result.force = result.optimization.steps.at(-1).force;
        tight = false;
    }
    if (input.transition && (!result || kindOfPoint(result.force, result.vibrations?.modes) !== 'transition')) {
        if (input.atoms.length < 3) throw new Error('A transition state needs at least three atoms.');
        result = await findStationaryPoint(input, 1, report, { start: result?.calc.orbitals, along: input.along });
        if (!result.optimization.converged) {
            const { length } = result.optimization.steps;
            throw new Error(`No transition state found in ${length} steps. Start closer to it, or from a minimum along one of its vibrations.`);
        }
        result.force = result.optimization.steps.at(-1).force;
        tight = true;
    }
    if (!result) {
        result = { ...await runSCF(input, report, { ...(response ? TIGHT : {}), check: true }), atoms: input.atoms };
        tight = response;
    } else if (!tight && result.converged && response) {
        // Converge the orbitals further
        const { atoms, history, time, calc, stability, lowered } = result;
        report('step', null);
        const next = await runSCF({ ...input, atoms }, report, { ...TIGHT, start: calc.orbitals });
        Object.assign(result, next, { history: joined(history, next.history), time: addTimes(time, next.time), stability, lowered, properties: null });
        tight = true;
    }

    // Do a job, timed, and say in words if it fails
    const attempt = async (name, job) => {
        const clock = new Clock();
        try {
            return await job(result.calc);
        } catch (err) {
            return { error: describe(err) };
        } finally {
            clock.lap(name);
            addTimes(result.time, clock.time);
        }
    };
    // After other molecules, bring the kernels back to this one
    const goBack = async () => {
        const { calc } = await runSCF({ ...input, atoms: result.atoms }, () => {}, { ...(tight ? TIGHT : {}), start: result.calc.orbitals });
        result.calc = calc;
    };
    if (!result.properties) {
        report('stage', 'Properties');
        const clock = new Clock();
        result.properties = await properties(result.calc);
        const { Cs, ...found } = bonding(result.calc) ?? {};
        [result.bonding, result.localized] = [Cs ? found : null, Cs];
        clock.lap('properties');
        addTimes(result.time, clock.time);
    }
    if (input.solvent && result.solvation === undefined && result.converged) {
        report('stage', 'Energy without the solvent');
        result.solvation = await attempt('solvent', calc => calc.solvation());
    }
    if (result.force === undefined && result.converged) {
        report('stage', 'Forces');
        result.force = await attempt('gradient', async calc => (result.atoms.length === 1 ? 0 : largest(await nuclearGradient(calc))));
    }
    if (typeof result.force !== 'number') result.force = null;

    const ready = result.converged && !(input.optimize && result.optimization?.converged === false);
    const unready = { error: 'This needs a converged calculation.' };
    if (input.vibrations) {
        result.vibrations = !ready ? unready : await attempt('hessian', async calc => {
            result.second ??= await nuclearHessian(calc, report);
            const { hess, dipoles, polarizability, vectors } = result.second;
            result.axial ??= isChiral(result.atoms) ? await axialTensors(calc, vectors, report) : null;
            return { modes: normalModes(result.atoms, hess, dipoles, { axial: result.axial }), polarizability: { tensor: polarizability, principal: principal(polarizability) } };
        });
    }
    if (input.raman && result.vibrations.modes?.length) {
        const found = await attempt('raman', async calc => {
            report('stage', 'Raman scattering');
            result.changes ??= await polarizabilityDerivatives(calc, result.second.turned, f => report('progress', f));
            return result.changes;
        });
        result.vibrations.raman = { error: found.error ?? null };
    }
    // From before as well
    if (input.vibrations && result.changes) {
        const { second: { hess, dipoles }, axial, changes } = result;
        result.vibrations.modes = normalModes(result.atoms, hess, dipoles, { axial, raman: changes });
    }
    if (input.excited) {
        // The natural orbitals stay here, and the page only gets their weights
        const found = !ready ? unready : await attempt('excited', calc => excitedStates(calc, input.excited, report));
        const { natural: pairs, ...excited } = found;
        natural = pairs;
        result.excited = { ...excited, tamm: input.excited.tamm, edge: input.excited.edge, pairs: pairs?.map(some => some.map(({ spin, weight }) => ({ spin, weight }))) };
    }
    // The couplings go on from the shieldings
    if (input.magnetic && !(input.couplings && result.magnetic?.shieldings)) result.magnetic = !ready ? unready : await attempt('magnetic', calc => magneticProperties(calc, report));
    if (input.couplings && !result.magnetic.error) {
        const found = await attempt('couplings', calc => couplings(calc, result.stability, report));
        result.magnetic.couplings = found.error ? found : { list: found };
    }
    if (input.interaction) {
        result.interaction = !ready ? unready : await attempt('interaction', async () => {
            const parts = findParts(result, input.charge, input.interaction.chosen);
            checkParts(result.atoms, parts, input.charge);
            try {
                return await interactionEnergy(input, result, parts, report);
            } finally {
                await goBack();
            }
        });
    }
    if (input.path) {
        result.path = await attempt('path', () => reactionPath(input, result, report));
        await goBack();
    }
    return { key: keyOf(input, result.atoms), tight, result, natural };
}

// The iterations of two calculations as one
function joined(first, second) {
    const { iteration, energy } = first.at(-1);
    return [...first, ...second.map(h => ({ ...h, iteration: iteration + h.iteration, change: h.change ?? h.energy - energy }))];
}

// Tell the page how much memory the kernels hold and, now and then, how busy the processors are
let told = '';
function tellMemory() {
    const held = memoryOfAll();
    const text = JSON.stringify(held);
    if (text !== told) self.postMessage({ type: 'memory', value: held });
    told = text;
}

function tellUsage(value) {
    if (value) self.postMessage({ type: 'usage', value });
}

self.onmessage = async ({ data: { type, id, input, what, box } }) => {
    try {
        if (type === 'run') {
            const usage = new Usage(workOfAll);
            const timer = setInterval(() => tellUsage(usage.sample()), 300);
            try {
                last = await calculate(input, (kind, value) => {
                    self.postMessage({ type: kind, id, value });
                    tellMemory();
                    tellUsage(usage.sample());
                });
            } finally {
                clearInterval(timer);
            }
            tellUsage({ ...usage.average(), done: true });
            await last.result.calc.pool.run('freeGpu', () => null);
            tellMemory();
            const { calc, second, axial, changes, localized, ...result } = last.result;
            self.postMessage({ type: 'result', id, result });
        } else if (type === 'field' && last) {
            const { result: { calc, localized }, natural } = last;
            const fields = fieldsOf(what, { calc, natural, localized }).map(field => evaluateField(calc, field, box));
            const potential = what.density === 'potential' ? await potentialGrid(calc, box) : null;
            self.postMessage({ type: 'field', id, fields, potential }, fields.map(f => f.buffer));
        } else if (type === 'molden' && last) {
            const { calc, localized, bonding: found } = last.result;
            const { n } = calc.basis;
            const orbitals = what === 'bonding' ? localized.map((C, s) => ({ C, eps: found.orbitals[s].map(o => o.energy), m: C.length / n, no: C.length / n })) : null;
            self.postMessage({ type: 'molden', id, text: molden(calc, orbitals) });
        }
    } catch (err) {
        self.postMessage({ type: 'error', during: type, id, message: describe(err) });
    }
    tellMemory();
};
