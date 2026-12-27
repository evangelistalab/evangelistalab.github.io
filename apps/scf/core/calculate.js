// All that the page can ask for, one part after the other. Each one goes on from what is there: the
// last result, or the steps of the same calculation that were saved before something stopped it (see
// journal.js).

import { bondOrbitals, bonding } from './bonding.js';
import { Clock, addTimes } from './clock.js';
import { interactionEnergy } from './counterpoise.js';
import { couplings } from './couplings.js';
import { axialTensors } from './dichroism.js';
import { excitedStates } from './excited.js';
import { electronFlow } from './flow.js';
import { nuclearGradient } from './gradient.js';
import { nuclearHessian } from './hessian.js';
import { remember, savedResult } from './journal.js';
import { largest } from './linalg.js';
import { magneticProperties } from './magnetic.js';
import { describe } from './native.js';
import { optimizeGeometry } from './optimize.js';
import { reactionPath } from './path.js';
import { checkParts, findParts } from './parts.js';
import { principal, properties } from './properties.js';
import { polarizabilityDerivatives } from './raman.js';
import { Outdated, asResult, loaded } from './saved.js';
import { runSCF } from './scf.js';
import { TIGHT, findStationaryPoint } from './stationary.js';
import { isChiral } from './structure.js';
import { kindOfPoint, normalModes } from './vibrations.js';

export const keyOf = ({ charge, multiplicity, method, dispersion, solvent, basis, grid, guess }, atoms) =>
    JSON.stringify([atoms, charge, multiplicity, method, dispersion, solvent, basis, grid, guess]);

// What calculate returns, for the journal and to keep on disk
export const packLast = last => (last ? { ...last, result: asResult({}, last.result.atoms).pack(last.result) } : { result: null });

const unpackLast = (saved, input) => (saved?.result
    ? { key: saved.key, tight: saved.tight, natural: saved.natural, result: asResult(input, input.atoms, saved.tight ? TIGHT.tolerance : undefined).unpack(saved.result) } : null);

// input: as in runSCF, with optimize, to move the atoms unless the forces vanish already, or
// transition, to move them to a transition state unless they are at one, uphill along a direction
// or null; vibrations, raman, magnetic, couplings and path, true or false; excited, null or the
// options of excitedStates; interaction, null or { chosen } for findParts; and restore, true to
// only bring back a saved result. path needs transition, and that and raman need vibrations;
// couplings need magnetic.
//
// Returns { key, tight, result, natural }: the input it belongs to, whether the orbitals are converged
// for the response, the result, and the natural transition orbitals. last, or null, is what it returned
// before. It goes on from that, or from a saved one, if it is for the same molecule and method. The
// result is that of runSCF with its atoms, properties and largest force, and, now or from before,
// optimization, vibrations, excited, magnetic, interaction and path; the last five are { error } if
// they failed. The points of a path have their index, as the page can turn it around, and orbitals from
// electronFlow, with their coefficients in flow. With a solvent also solvation, the energy it wins, or { error }.
export async function calculate(input, report, last = null) {
    const response = Boolean(input.vibrations || input.excited || input.magnetic);
    const more = input.optimize || input.interaction || input.restore || response;
    const key = keyOf(input, input.atoms);
    const before = more ? await remember('begin', async () => (last?.key === key ? last.result.converged && last : null)
        || unpackLast(await savedResult(key), input), { pack: packLast, unpack: entry => unpackLast(entry, input) }) : null;
    let { result, natural, tight } = before ?? { result: null, natural: null, tight: false };
    if (input.optimize && (!result || kindOfPoint(result.force) !== 'stationary')) {
        result = await remember('optimize', () => optimizeGeometry(input, report, { start: result?.calc.orbitals }), asResult(input, input.atoms));
        result.force = result.optimization.steps.at(-1).force;
        tight = false;
    }
    if (input.transition && (!result || kindOfPoint(result.force, result.vibrations?.modes) !== 'transition')) {
        if (input.atoms.length < 3) throw new Error('A transition state needs at least three atoms.');
        result = await remember('transition', () => findStationaryPoint(input, 1, report, { start: result?.calc.orbitals, along: input.along }), asResult(input, input.atoms, TIGHT.tolerance));
        if (!result.optimization.converged) {
            const { length } = result.optimization.steps;
            throw new Error(`No transition state found in ${length} steps. Start closer to it, or from a minimum along one of its vibrations.`);
        }
        result.force = result.optimization.steps.at(-1).force;
        tight = true;
    }
    if (!result) {
        const options = response ? TIGHT : {};
        result = { ...await remember('energy', () => runSCF(input, report, { ...options, check: true }), asResult(input, input.atoms, options.tolerance)), atoms: input.atoms };
        tight = response;
    } else if (!tight && result.converged && response) {
        // Converge the orbitals further
        const { atoms, history, time, calc, stability, lowered } = result;
        report('step', null);
        const next = await remember('tighten', () => runSCF({ ...input, atoms }, report, { ...TIGHT, start: calc.orbitals }), asResult(input, atoms, TIGHT.tolerance));
        Object.assign(result, next, { history: joined(history, next.history), time: addTimes(time, next.time), stability, lowered, properties: null });
        tight = true;
    }

    if (result.calc.load) {
        report('stage', 'Bringing back the orbitals');
        await loaded(result);
    }

    // Do a job, timed, and say in words if it fails
    const attempt = async (name, job) => {
        const clock = new Clock();
        try {
            return await job(result.calc);
        } catch (err) {
            if (err instanceof Outdated) throw err;
            return { error: describe(err) };
        } finally {
            clock.lap(name);
            addTimes(result.time, clock.time);
        }
    };
    // After other molecules, bring the kernels back to this one
    const goBack = async () => {
        const { calc } = await runSCF({ ...input, atoms: result.atoms }, () => {}, { ...(tight ? TIGHT : {}), start: result.calc.orbitals });
        // The same orbitals as before, on which other results depend
        const { orbitals, Os } = result.calc;
        result.calc = { ...calc, orbitals, Os };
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
        result.solvation = await attempt('solvent', calc => remember('solvation', () => calc.solvation()));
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
            result.second ??= await remember('hessian', () => nuclearHessian(calc, report), { check: JSON.stringify(result.atoms) });
            const { hess, dipoles, polarizability, vectors } = result.second;
            result.axial ??= isChiral(result.atoms) ? await remember('axial', () => axialTensors(calc, vectors, report)) : null;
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
        const found = !ready ? unready : await attempt('excited', calc => remember('excited', () => excitedStates(calc, input.excited, report)));
        const { natural: pairs, ...excited } = found;
        natural = pairs;
        result.excited = { ...excited, tamm: input.excited.tamm, edge: input.excited.edge, pairs: pairs?.map(some => some.map(({ spin, weight }) => ({ spin, weight }))) };
    }
    // The couplings go on from the shieldings
    if (input.magnetic && !(input.couplings && result.magnetic?.shieldings)) result.magnetic = !ready ? unready : await attempt('magnetic', calc => remember('magnetic', () => magneticProperties(calc, report)));
    if (input.couplings && !result.magnetic.error) {
        const found = await attempt('couplings', calc => remember('couplings', () => couplings(calc, result.stability, report)));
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
        result.path = await attempt('path', async () => {
            const { points, ends } = await reactionPath(input, result, report, { also: bondOrbitals });
            const flow = electronFlow(points);
            result.flow = flow?.Cs ?? null;
            return { points: points.map(({ more, ...point }, index) => ({ ...point, index })), ends, orbitals: flow?.orbitals ?? null };
        });
        await goBack();
    }
    return { key: keyOf(input, result.atoms), tight, result, natural };
}

// The iterations of two calculations as one
function joined(first, second) {
    const { iteration, energy } = first.at(-1);
    return [...first, ...second.map(h => ({ ...h, iteration: iteration + h.iteration, change: h.change ?? h.energy - energy }))];
}
