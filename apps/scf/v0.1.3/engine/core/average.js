// Spectra of the conformers of a molecule, to average them. The weights come later, as they depend on
// the temperature.

import { calculate } from './calculate.js';
import { energiesOf } from './compare.js';
import { Failure, failureOf } from './errors.js';
import { averageAtoms, averagePairs, findExchange } from './exchange.js';
import { Flexible, flat } from './flexible.js';
import { remember } from './journal.js';
import { KJ } from './units.js';

export const LOW = 12;                  // kJ/mol: conformers above this hardly count
const MARGIN = 6;                       // more than that before their geometries are optimized

// input: as for calculate, with vibrations, raman, excited, magnetic or couplings, and with
//
//   conformers, a list of { atoms, k, ways, known }, where known is the energy with this method, or null; and
//   average: { orders, optimize, optimized }, orders of the bonds [[i, j, order], ...] at the first of them, whether to
//   optimize the geometry of each first, and whether that was done before.
//
// Returns what calculate does, for the conformer of lowest energy. The result also has conformers, the energies
// in Eh of all in the list, or null for those that are not in the average, and average:
//
//   members: from the highest energy to the lowest, { k, ways, atoms, energy } and what there is of modes,
//   states and unstable, shieldings (isotropic) and J, a matrix in Hz. In the last two, atoms that trade
//   places have the same values.
//   merged: [[k, other k], ...], those that became the same; lost: numbers k of those without a result;
//   optimized: do the geometries belong to this method? mirrored: is each shape there with its mirror image?
export async function averageConformers(input, report) {
    const { conformers, average: { orders, optimize, optimized = false }, ...rest } = input;
    const plain = { ...rest, conformers: null, average: null, optimize: false };
    const first = conformers[0].atoms;
    const matrix = new Float64Array(first.length ** 2);
    for (const [i, j, order] of orders) matrix[i * first.length + j] = matrix[j * first.length + i] = order;
    const flexible = new Flexible(first, matrix);

    const energies = await energiesOf(input, report);
    const lost = conformers.filter((_, q) => energies[q] === null).map(c => c.k);
    let shapes = conformers.map((c, q) => ({ ...c, index: q, energy: energies[q] })).filter(c => c.energy !== null);
    const below = limit => {
        const lowest = Math.min(...shapes.map(c => c.energy));
        shapes = shapes.filter(c => (c.energy - lowest) * KJ < limit).sort((a, b) => b.energy - a.energy);
    };
    below(LOW + (optimize ? MARGIN : 0));

    const merged = [];
    if (optimize) {
        const found = [];
        for (const [q, shape] of shapes.entries()) {
            report('conformer', { index: q, count: shapes.length });
            const end = await remember('shape', async () => {
                const { result } = await calculate({ ...plain, ...NOTHING, atoms: shape.atoms, optimize: true }, report);
                return result.converged && result.optimization?.converged !== false ? { atoms: result.atoms, energy: result.energy.total } : null;
            });
            if (end && flexible.isSame(flat(end.atoms))) found.push({ ...shape, ...end });
            else lost.push(shape.k);
        }
        shapes = [];
        for (const shape of found.map(s => ({ ...s, x: flat(s.atoms) })).sort((a, b) => a.energy - b.energy)) {
            const same = shapes.find(s => flexible.alike(s, shape));
            if (same) merged.push([shape.k, same.k]);
            else shapes.push(shape);
        }
    }
    if (!shapes.length) throw new Failure('not-converged', 'No conformer gave a result to average.');
    below(LOW);

    const exchange = findExchange(flexible);
    const members = [];
    let last = null;
    for (const [q, { atoms, k, ways, index }] of shapes.entries()) {
        report('conformer', { index: q, count: shapes.length });
        // The lowest one is the last, and stays as the result. Of the others, only the numbers do
        const run = async () => {
            last = await calculate({ ...plain, atoms }, report);
            return { index, k, ways, ...numbersOf(last.result, input, exchange) };
        };
        members.push(q < shapes.length - 1 ? await remember('member', run) : await run());
    }
    report('conformer', null);
    last.result.conformers = conformers.map((_, q) => members.find(m => m.index === q)?.energy ?? null);
    last.result.average = { members, merged, lost, optimized: optimize || optimized, mirrored: exchange.mirrored };
    return last;
}

const NOTHING = { vibrations: false, raman: false, excited: null, magnetic: false, couplings: false };

function numbersOf(result, input, exchange) {
    const { atoms, energy, vibrations, excited, magnetic } = result;
    const failed = [input.vibrations && vibrations, input.raman && vibrations.raman, input.excited && excited, input.magnetic && magnetic, input.magnetic && magnetic.couplings].find(some => some?.error);
    if (failed) throw failureOf(failed);
    const matrix = input.couplings && atoms.map(() => atoms.map(() => 0));
    if (matrix) for (const { atoms: [i, j], J } of magnetic.couplings.list) matrix[i][j] = matrix[j][i] = J;
    const missing = input.magnetic && magnetic.shieldings.map(s => s === null);
    return {
        atoms, energy: energy.total,
        ...(input.vibrations && { modes: vibrations.modes.map(({ frequency, intensity, rotation, scattering }) => ({ frequency, intensity, rotation, scattering })) }),
        ...(input.excited && { states: excited.states.map(({ energy: e, strength, rotation, spin }) => ({ energy: e, strength, rotation, spin })), unstable: excited.unstable.length > 0 }),
        ...(input.magnetic && { shieldings: averageAtoms(magnetic.shieldings.map(s => s?.isotropic ?? 0), exchange).map((s, i) => (missing[i] ? null : s)) }),
        ...(matrix && { J: averagePairs(matrix, exchange) }),
    };
}
