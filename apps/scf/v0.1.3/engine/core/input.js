// What a calculation takes, and what is wrong with it before anything starts.

import { FITTING, countFunctions, loadSet, makeAtoms, missingFrom } from './basis.js';
import { checkDispersion } from './dispersion.js';
import { BASES, ELEMENTS } from './elements.js';
import { Failure, problemOf } from './errors.js';
import { METHODS } from './functionals.js';
import {
    LAST_CHARGE, MAX_FIT_MEMORY, MAX_HESSIAN_MEMORY, TOO_CLOSE, hessianMemory, integralMemory, tooHeavy, tooLargeForHessian, tooLargeForIntegrals,
} from './limits.js';
import { buildOfKernels } from './native.js';
import { countElectrons, occupy } from './parts.js';
import { SOLVENTS } from './solvents.js';
import { BOHR } from './units.js';
import { between, norm } from './vectors.js';

// Where the input says nothing
const DEFAULTS = { charge: 0, multiplicity: 1, method: 'b3lyp', dispersion: false, basis: 'def2-svp', solvent: null, grid: 'medium', guess: 'sap', gpu: true };
const NOTHING_MORE = {
    optimize: false, transition: false, along: null, vibrations: false, raman: false, path: false, excited: null, magnetic: false, couplings: false,
    interaction: null, conformers: null, average: null, restore: false,
};
const CHOICES = { method: METHODS, basis: BASES, solvent: SOLVENTS, grid: { coarse: 1, medium: 1, fine: 1 }, guess: { sap: 1, sad: 1 } };

// The names of saved calculations depend on the order of the input, so the defaults go to its end
export function complete(input) {
    const all = { ...input };
    for (const [key, value] of Object.entries(DEFAULTS)) all[key] ??= value;
    for (const [key, table] of Object.entries(CHOICES)) {
        if (all[key] !== null && !Object.hasOwn(table, all[key])) throw new Failure('invalid-input', `There is no ${key} "${all[key]}".`);
    }
    if (!Array.isArray(all.atoms) || !all.atoms.length) throw new Failure('invalid-input', 'There are no atoms.');
    const strange = all.atoms.find(a => !ELEMENTS.includes(a.symbol));
    if (strange) throw new Failure('unsupported-element', `There is no element "${strange.symbol}".`);
    return all;
}

// With all that was not asked for as well
export const spelledOut = input => ({ ...NOTHING_MORE, ...input });

// Look for problems, without a calculation or workers. It only loads the basis sets. Resolves to
// { ok, problems: [{ code, message }], basisFunctions, fittingFunctions, memory }, where the last is what the fitted
// integrals take, in bytes, or null for all three if there is no telling
export async function checkInput(input) {
    const problems = [];
    const found = { basisFunctions: null, fittingFunctions: null, memory: null };
    const answer = () => ({ ok: !problems.length, problems, ...found });
    const test = job => {
        try {
            return job();
        } catch (err) {
            const { error, code } = problemOf(err);
            problems.push({ code, message: error });
            return null;
        }
    };
    const complain = (wrong, code, message) => { if (wrong) problems.push({ code, message }); };

    complain(!buildOfKernels(), 'unsupported-browser', 'This browser is too old for the calculations: they need WebAssembly with SIMD.');
    const all = test(() => spelledOut(complete(input)));
    if (!all) return answer();
    const { atoms, charge, multiplicity, excited } = all;
    const method = METHODS[all.method];
    if (atoms.some(a => ![a.x, a.y, a.z].every(Number.isFinite))) {
        problems.push({ code: 'invalid-input', message: 'Atoms need numbers x, y and z, in Å.' });
        return answer();
    }
    complain(atoms.some((a, i) => atoms.slice(0, i).some(b => norm(between(a, b)) < TOO_CLOSE * BOHR)), 'invalid-input', 'Two atoms are on top of each other.');
    const whole = Number.isInteger(charge) && Number.isInteger(multiplicity) && multiplicity > 0;
    complain(!whole, 'invalid-input', 'The charge must be a whole number, and the multiplicity 1 or more.');
    const electrons = whole && test(() => countElectrons(atoms, charge, multiplicity));

    // What needs something else
    const closed = multiplicity === 1;
    complain(all.optimize && all.transition, 'invalid-input', 'Choose either a minimum or a transition state.');
    complain(all.transition && atoms.length < 3, 'invalid-input', 'A transition state needs at least three atoms.');
    complain(all.raman && !all.vibrations, 'invalid-input', 'Raman activities need the vibrations.');
    complain(all.path && !(all.transition && all.vibrations), 'invalid-input', 'A reaction path needs a transition state and its vibrations.');
    complain(all.couplings && !all.magnetic, 'invalid-input', 'Couplings need the magnetic properties.');
    complain(all.couplings && !closed, 'not-possible', 'Couplings between nuclei are only available for closed shells.');
    complain(excited && !(Number.isInteger(excited.count) && excited.count > 0), 'invalid-input', 'Excited states need a count of 1 or more.');
    complain(excited && closed && !['singlet', 'triplet', 'both'].includes(excited.spins), 'invalid-input', 'The spins of excited states are "singlet", "triplet" or "both".');
    complain(excited?.edge && !atoms.some(a => a.symbol === excited.edge), 'invalid-input', `There is no ${excited?.edge} in this molecule.`);
    const numbers = atoms.map(a => ELEMENTS.indexOf(a.symbol) + 1);
    complain(all.magnetic && !closed && Math.max(...numbers) > LAST_CHARGE, 'unsupported-element', tooHeavy);

    const [set, fitting] = await Promise.all([all.basis, FITTING].map(loadSet));
    const missing = missingFrom(set, atoms) ?? missingFrom(fitting, atoms);
    if (missing) {
        problems.push({ code: 'unsupported-element', message: `${BASES[all.basis].name} has no basis functions for ${missing}.` });
        return answer();
    }
    const [n, naux] = [set, fitting].map(some => countFunctions(some, atoms));
    Object.assign(found, { basisFunctions: n, fittingFunctions: naux, memory: integralMemory(n, naux) });
    complain(found.memory > MAX_FIT_MEMORY, 'too-large', tooLargeForIntegrals(n, naux));
    test(() => checkDispersion(atoms, method));
    const { counts } = (electrons && test(() => occupy(makeAtoms(atoms, set), charge, multiplicity))) ?? {};
    if (counts) {
        complain(Math.max(...counts) > n, 'invalid-input', `${BASES[all.basis].name} has only ${n} orbital${n === 1 ? '' : 's'} here, too few for this many electrons.`);
        const large = (method.exx || method.long) && hessianMemory(3 * atoms.length, naux, counts, Boolean(method.long)) > MAX_HESSIAN_MEMORY;
        complain(all.vibrations && large, 'too-large', tooLargeForHessian);
    }
    complain(excited?.edge && set[excited.edge]?.ecp, 'not-possible', `This basis set replaces the 1s electrons of ${excited?.edge} by a core potential.`);
    return answer();
}
