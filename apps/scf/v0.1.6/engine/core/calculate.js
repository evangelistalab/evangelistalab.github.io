// All that the page can ask for, one part after the other. Each one goes on from what is there: the
// last result, or the steps of the same calculation that were saved before something stopped it (see
// journal.js).

import { bondOrbitals, bonding } from './bonding.js';
import { Clock, addTimes } from './clock.js';
import { interactionEnergy } from './counterpoise.js';
import { couplings } from './couplings.js';
import { axialTensors } from './dichroism.js';
import { Failure, problemOf } from './errors.js';
import { excitedStates } from './excited.js';
import { electronFlow } from './flow.js';
import { nuclearGradient } from './gradient.js';
import { nuclearHessian } from './hessian.js';
import { remember, savedResult } from './journal.js';
import { largest } from './linalg.js';
import { magneticProperties } from './magnetic.js';
import { optimizeGeometry } from './optimize.js';
import { reactionPath } from './path.js';
import { checkParts, findParts } from './parts.js';
import { principal, properties } from './properties.js';
import { polarizabilityDerivatives } from './raman.js';
import { Outdated, asResult, loaded } from './saved.js';
import { runSCF } from './scf.js';
import { TIGHT, findStationaryPoint } from './stationary.js';
import { isChiral, massOf } from './structure.js';
import { kindOfPoint, normalModes, restoreInvariance } from './vibrations.js';

export const keyOf = ({ charge, multiplicity, method, dispersion, solvent, basis, grid, guess }, atoms) =>
    JSON.stringify([atoms, charge, multiplicity, method, dispersion, solvent, basis, grid, guess]);

// What calculate returns, for the journal and to keep on disk
export const packLast = last => (last ? { ...last, result: asResult({}, last.result.atoms).pack(last.result) } : { result: null });

const unpackLast = (saved, input) => (saved?.result
    ? { key: saved.key, tight: saved.tight, natural: saved.natural, result: asResult(input, input.atoms, saved.tight ? TIGHT.tolerance : undefined).unpack(saved.result) } : null);

// One calculation, with result, natural and tight as calculate returns them. Its methods come in the order in which they
// are needed
class Calculation {
    constructor(input, report) {
        Object.assign(this, { input, report, result: null, natural: null, tight: false });
        // Is there anything that needs orbitals with small errors?
        this.response = Boolean(input.vibrations || input.excited || input.magnetic);
    }

    // Go on from what calculate returned before, or from a saved one, if it is for the same molecule and method
    async begin(last) {
        const { input } = this;
        if (!(input.optimize || input.interaction || input.restore || this.response)) return;
        const key = keyOf(input, input.atoms);
        const before = await remember('begin', async () => (last?.key === key ? last.result.converged && last : null)
            || unpackLast(await savedResult(key), input), { pack: packLast, unpack: entry => unpackLast(entry, input) });
        if (before) Object.assign(this, { result: before.result, natural: before.natural, tight: before.tight });
    }

    // Move the atoms to a minimum, or to a transition state, unless they are there
    async optimize() {
        const { input, report, result } = this;
        if (result && kindOfPoint(result.force) === 'stationary') return;
        this.move(await remember('optimize', () => optimizeGeometry(input, report, { start: result?.calc.orbitals }), asResult(input, input.atoms)), false);
    }

    async findTransition() {
        const { input, report, result } = this;
        if (result && kindOfPoint(result.force, result.vibrations?.modes) === 'transition') return;
        if (input.atoms.length < 3) throw new Failure('invalid-input', 'A transition state needs at least three atoms.');
        const found = await remember('transition', () => findStationaryPoint(input, 1, report, { start: result?.calc.orbitals, along: input.along }), asResult(input, input.atoms, TIGHT.tolerance));
        if (!found.optimization.converged) {
            const { length } = found.optimization.steps;
            throw new Failure('not-converged', `No transition state found in ${length} steps. Start closer to it, or from a minimum along one of its vibrations.`);
        }
        this.move(found, true);
    }

    move(found, tight) {
        found.force = found.optimization.steps.at(-1).force;
        Object.assign(this, { result: found, tight });
    }

    // Converge the orbitals, or converge them further if something needs that
    async converge() {
        const { input, report, response, result } = this;
        if (!result) {
            const options = response ? TIGHT : {};
            const found = await remember('energy', () => runSCF(input, report, { ...options, check: true }), asResult(input, input.atoms, options.tolerance));
            Object.assign(this, { result: { ...found, atoms: input.atoms }, tight: response });
        } else if (!this.tight && result.converged && response) {
            const { atoms, history, time, calc, stability, lowered } = result;
            report('step', null);
            const next = await remember('tighten', () => runSCF({ ...input, atoms }, report, { ...TIGHT, start: calc.orbitals }), asResult(input, atoms, TIGHT.tolerance));
            Object.assign(result, next, { history: joined(history, next.history), time: addTimes(time, next.time), stability, lowered, properties: null });
            this.tight = true;
        }
        if (this.result.calc.load) {
            report('stage', 'Bringing back the orbitals');
            await loaded(this.result);
        }
    }

    // After other molecules, bring the kernels back to this one
    async goBack() {
        const { input, result, tight } = this;
        const { calc } = await runSCF({ ...input, atoms: result.atoms }, () => {}, { ...(tight ? TIGHT : {}), start: result.calc.orbitals });
        // The same orbitals as before, on which other results depend
        const { orbitals, Os } = result.calc;
        result.calc = { ...calc, orbitals, Os };
    }

    async timed(name, job) {
        const clock = new Clock();
        try {
            return await job(this.result.calc);
        } finally {
            clock.lap(name);
            addTimes(this.result.time, clock.time);
        }
    }

    // Do a job, timed, and say in words if it fails
    async attempt(name, job) {
        try {
            return await this.timed(name, job);
        } catch (err) {
            if (err instanceof Outdated) throw err;
            return problemOf(err);
        }
    }

    // The same for what only makes sense after convergence
    async attemptIfReady(name, job) {
        const { input, result } = this;
        const ready = result.converged && !(input.optimize && result.optimization?.converged === false);
        return ready ? this.attempt(name, job) : { error: 'This needs a converged calculation.', code: 'not-converged' };
    }

    // What every calculation has, unless it is there from before
    async properties() {
        const { input, report, result } = this;
        if (!result.properties) {
            report('stage', 'Properties');
            await this.timed('properties', async calc => {
                result.properties = await properties(calc);
                const { Cs, ...found } = bonding(calc) ?? {};
                [result.bonding, result.localized] = [Cs ? found : null, Cs];
            });
        }
        if (input.solvent && result.solvation === undefined && result.converged) {
            report('stage', 'Energy without the solvent');
            result.solvation = await this.attempt('solvent', calc => remember('solvation', () => calc.solvation()));
        }
        // Results that were saved by older versions have no gradient
        if (result.gradient === undefined && result.converged) {
            report('stage', 'Forces');
            result.gradient = await this.attempt('gradient', async calc => (result.atoms.length === 1 ? new Float64Array(3) : nuclearGradient(calc)));
            result.force ??= result.gradient.error ? null : largest(result.gradient);
        }
        result.force ??= null;
        if (!(result.gradient instanceof Float64Array)) result.gradient = null;
    }

    async vibrations() {
        const { input, report, result } = this;
        const { atoms } = result;
        result.vibrations = await this.attemptIfReady('hessian', async calc => {
            result.second ??= await remember('hessian', () => nuclearHessian(calc, report), { check: JSON.stringify(atoms) });
            const { hess, dipoles, polarizability, vectors } = result.second;
            result.axial ??= isChiral(atoms) ? await remember('axial', () => axialTensors(calc, vectors, report)) : null;
            return {
                modes: normalModes(atoms, hess, dipoles, { axial: result.axial }), polarizability: { tensor: polarizability, principal: principal(polarizability) },
                hessian: restoreInvariance(hess, atoms.length), masses: atoms.map(a => massOf(a.symbol)),
            };
        });
        if (input.raman && result.vibrations.modes?.length) {
            const found = await this.attempt('raman', async calc => {
                report('stage', 'Raman scattering');
                result.changes ??= await polarizabilityDerivatives(calc, result.second.turned, f => report('progress', f));
                return result.changes;
            });
            result.vibrations.raman = found.error ? found : { error: null };
        }
        // From before as well
        if (result.changes) {
            const { second: { hess, dipoles }, axial, changes } = result;
            result.vibrations.modes = normalModes(atoms, hess, dipoles, { axial, raman: changes });
        }
    }

    // The natural orbitals stay here, and the page only gets their weights
    async excited() {
        const { input: { excited: options }, report, result } = this;
        const { natural, ...found } = await this.attemptIfReady('excited', calc => remember('excited', () => excitedStates(calc, options, report)));
        this.natural = natural;
        result.excited = { ...found, count: options.count, spins: options.spins, tamm: options.tamm, edge: options.edge, pairs: natural?.map(some => some.map(({ spin, weight }) => ({ spin, weight }))) };
    }

    // The couplings go on from the shieldings
    async magnetic() {
        const { input, report, result } = this;
        if (!(input.couplings && result.magnetic?.shieldings)) {
            result.magnetic = await this.attemptIfReady('magnetic', calc => remember('magnetic', () => magneticProperties(calc, report)));
        }
        if (!input.couplings || result.magnetic.error) return;
        const found = await this.attempt('couplings', calc => remember('couplings', () => couplings(calc, result.stability, report)));
        result.magnetic.couplings = found.error ? found : { list: found };
    }

    async interaction() {
        const { input, report, result } = this;
        result.interaction = await this.attemptIfReady('interaction', async () => {
            const parts = findParts(result, input.charge, input.interaction.chosen);
            checkParts(result.atoms, parts, input.charge);
            try {
                return await interactionEnergy(input, result, parts, report);
            } finally {
                await this.goBack();
            }
        });
    }

    async path() {
        const { input, report, result } = this;
        result.path = await this.attempt('path', async () => {
            const { points, ends } = await reactionPath(input, result, report, { also: bondOrbitals });
            const flow = electronFlow(points);
            result.flow = flow?.Cs ?? null;
            return { points: points.map(({ more, ...point }, index) => ({ ...point, index })), ends, orbitals: flow?.orbitals ?? null };
        });
        await this.goBack();
    }
}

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
// result is that of runSCF with its atoms, properties, largest force and gradient (the derivatives of the energy by x, y and z
// of each atom, in Eh/bohr), and, now or from before,
// optimization, vibrations, excited, magnetic, interaction and path; the last five are { error, code } if
// they failed. The points of a path have their index, as the page can turn it around, and orbitals from
// electronFlow, with their coefficients in flow. With a solvent also solvation, the energy it wins, or { error, code }.
// vibrations: { modes, polarizability, hessian, masses, raman }, with the second derivatives in Eh/bohr² (3 atoms × 3 atoms),
// after a small correction so that they do not change if all atoms move together, and masses in u.
export async function calculate(input, report, last = null) {
    const all = new Calculation(input, report);
    await all.begin(last);
    if (input.optimize) await all.optimize();
    if (input.transition) await all.findTransition();
    await all.converge();
    await all.properties();
    for (const name of ['vibrations', 'excited', 'magnetic', 'interaction', 'path']) if (input[name]) await all[name]();
    const { tight, result, natural } = all;
    return { key: keyOf(input, result.atoms), tight, result, natural };
}

// The iterations of two calculations as one
function joined(first, second) {
    const { iteration, energy } = first.at(-1);
    return [...first, ...second.map(h => ({ ...h, iteration: iteration + h.iteration, change: h.change ?? h.energy - energy }))];
}
