// The results in a few words: for the tiles, and below them.

import { $, fixed, plural, seconds, signed } from './dom.js';
import { sameGeometry } from './geometry.js';
import { atomName, electronvolts, formulaOf, levelOf, stateName } from './names.js';
import { describePoint, imaginaryOf } from './point.js';
import { frontierOf } from './properties.js';
import { G_ELECTRON, KJ, chemicalShift } from '../engine/index.js';

// Names of the parts of a calculation, for their times
const PARTS = {
    guess: 'starting guess', integrals: 'integrals', grid: 'grid', jk: 'Coulomb and exchange', xc: 'exchange–correlation', nonlocal: 'nonlocal correlation',
    solvent: 'solvent', algebra: 'linear algebra', stability: 'test of the solution', gradient: 'forces', hessian: 'second derivatives', excited: 'excited states',
    properties: 'properties', magnetic: 'magnetic properties', couplings: 'spin–spin couplings', raman: 'Raman scattering', interaction: 'interaction energy', path: 'reaction path',
};

// Is the solution of the SCF equations the one of lowest energy, as far as is known?
// As [text, is it a problem?]
export function describeSolution({ converged, stability, lowered }) {
    if (!converged || !stability) return ['', false];
    const { own, triplet } = stability;
    if (own.downhill) return ['This electronic solution is not stable: other orbitals give a lower energy at this geometry. Calculate the energy again to go on to them.', true];
    if (triplet?.downhill) {
        return ['Different orbitals for ↑ and ↓ electrons would give a lower energy. Take care with these results if a bond is stretched: a closed shell does not describe that well. '
            + 'With Hartree–Fock, this also happens for many ordinary π systems.', true];
    }
    const left = lowered ? `The iterations first led to a solution that is not stable, ${fixed(lowered, 4)} Eh higher, and went on from there. ` : '';
    return [`${left}The electronic solution is stable: no small change of the orbitals lowers the energy at this geometry.`, false];
}

export const largestOf = values => values.reduce((m, v, k) => (Math.abs(v) > Math.abs(values[m]) + 1e-6 ? k : m), 0);

// The range of the chemical shifts of an element, such as 'δ(¹H) 0.5 to 1.2 ppm'; undefined if there is none
export function describeShifts(symbol, atoms, { shieldings }, input) {
    const shifts = atoms.flatMap((a, k) => (a.symbol === symbol ? [chemicalShift(symbol, shieldings[k].isotropic, input)] : []));
    if (!shifts.length) return undefined;
    const [low, high] = [Math.min(...shifts), Math.max(...shifts)].map(v => fixed(v, symbol === 'H' ? 1 : 0));
    return `δ(${symbol === 'H' ? '¹H' : '¹³C'}) ${low === high ? low : `${low} to ${high}`} ppm`;
}

// The strongest coupling to an electron, or the g-tensor; or the range of the shifts. Or undefined
function describeMagnetic({ result: { restricted, magnetic, properties: { nuclei } }, input, atoms }) {
    if (!restricted) {
        const couplings = nuclei.map(nucleus => nucleus?.hyperfine?.isotropic ?? 0);
        const k = largestOf(couplings);
        if (couplings[k]) return `${atomName(atoms, k)} ${signed(couplings[k], 0)} MHz`;
        return magnetic?.g && `g = ${fixed(G_ELECTRON + magnetic.shift, 4)}`;
    }
    if (!magnetic?.shieldings) return undefined;
    return describeShifts('H', atoms, magnetic, input) ?? describeShifts('C', atoms, magnetic, input) ?? 'Calculated';
}

// The main number of each group that has results, as values in tiles.js, where text can be [text, more if there is room]
export function describeGroups(now) {
    const { result, input, atoms } = now;
    const { converged, energy, properties: { charges: { hirshfeld } }, vibrations, excited, interaction, path } = result;
    const { gap } = frontierOf(result);
    const point = describePoint(result, input);
    const short = { slope: 'Not stationary', unknown: 'Forces unknown', stationary: atoms.length > 1 ? 'Stationary' : 'Single atom', saddle: 'Saddle point' };
    const i = largestOf(hirshfeld);
    const magnetic = describeMagnetic(now);
    const found = {
        energy: converged ? [`${fixed(energy.total, 4)} Eh`, !describeSolution(result)[1]] : ['Not converged', false],
        structure: [short[point.kind] ?? point.name, !['slope', 'unknown', 'saddle'].includes(point.kind)],
        orbitals: [gap ? `Gap ${gap}` : 'No gap', true],
        charges: [[`${atomName(atoms, i)} ${signed(hirshfeld[i], 2)}`, ' Hirshfeld'], true],
        magnetic: magnetic && [magnetic, true],
        interaction: interaction?.parts && [`${fixed(interaction.energy * KJ, 1)} kJ/mol`, true],
        path: path?.points ? [`Barrier ${fixed((energy.total - path.ends[0].energy) * KJ, 1)} kJ/mol`, true] : point.kind === 'transition' && ['TS found', true],
    };
    if (vibrations?.modes) {
        const { length } = imaginaryOf(vibrations.modes);
        found.vibrations = [length ? `${length} imaginary` : plural(vibrations.modes.length, 'mode'), !['slope', 'saddle'].includes(point.kind)];
    }
    if (excited?.states) {
        const [first] = excited.states;
        const name = excited.edge ? `${excited.edge} 1s` : first?.spin ? stateName(excited, 0) : 'First';
        found.excited = [first ? `${name} ${electronvolts(first.energy)} eV` : 'None found', !excited.unstable.length];
    }
    return Object.fromEntries(Object.entries(found).filter(([, value]) => value).map(([key, [text, fine]]) => [key, [text, fine ? 'done' : 'warning']]));
}

// What a calculation was of, for results that are not of now, the input in the panel, or null if there is a mistake in that
export function describeSource({ input, result: { atoms } }, now) {
    const { grid, guess } = input;
    const [mine, other] = [[input, atoms], [now, now?.atoms]].map(([its, on]) => its && `${formulaOf(on)} (charge ${signed(its.charge, 0)}, multiplicity ${its.multiplicity}), ${levelOf(its)}`);
    // The same in these words, so tell what else is not
    const more = mine !== other ? '' : !sameGeometry(now.atoms, atoms) ? ', at another geometry' : now.grid !== grid ? `, with the ${grid} grid` : now.guess !== guess ? ', from another starting guess' : '';
    return `${mine}${more}`;
}

export function showSummary({ result, input }) {
    const [text, problem] = describeSolution(result);
    $('solution').textContent = text;
    $('solution-warning').textContent = problem ? text : '';
    $('forces').hidden = describePoint(result, input).kind !== 'slope';
    const { electrons, core, size, time } = result;
    const times = Object.entries(time).filter(([, t]) => t >= 1).map(([part, t]) => `${PARTS[part]} ${seconds(t)}`);
    $('sizes').textContent = `${[
        plural(electrons, 'electron') + (core ? ` (${core} in effective core potentials)` : ''), plural(size.basis, 'basis function'), plural(size.fitting, 'fitting function'),
        ...(size.grid ? [plural(size.grid, 'grid point')] : []),
    ].join(', ')}.${times.length ? ` Time: ${times.join(', ')}.` : ''}`;
}

// What a calculation did, as [text, did something go wrong?]. moved: did it change the geometry, in these steps? spent: its time
export function describeOutcome(result, input, { moved, steps, spent }) {
    const { converged, history, optimization, vibrations, excited, magnetic, interaction, path, average } = result;
    if (input.restore && converged) return ['These are the saved results.'];
    if (input.average) return [`Averaged over ${plural(average.members.length, 'conformer')} and loaded the one of lowest energy (${spent}).`];
    if (!converged) return [`Not converged after ${history.length} iterations. The numbers below are not reliable.`, true];
    if (moved && !optimization.converged) return [`The forces do not vanish yet after ${steps.length} steps. Optimize again to go on from here.`, true];
    const error = (input.vibrations && vibrations.error) || (input.raman && vibrations.raman?.error) || (input.excited && excited.error)
        || (input.magnetic && (magnetic.error || magnetic.couplings?.error)) || (input.interaction && interaction.error) || (input.path && path.error);
    if (error) return [error, true];
    const done = [
        ...(moved ? [`${input.transition ? 'found the transition state' : 'optimized the geometry'} in ${plural(steps.length, 'step')}`] : []),
        ...(input.path ? [`followed the path to both sides in ${plural(path.points.length, 'point')} with the transition state`] : []),
        ...(input.vibrations && !input.transition ? [`computed ${plural(vibrations.modes.length, 'vibration')}${input.raman ? ' and their Raman intensities' : ''}`] : []),
        ...(input.excited ? [`found ${plural(excited.states.length, 'excited state')}`] : []),
        ...(input.magnetic ? [input.couplings ? 'computed the spin–spin couplings' : magnetic.g ? 'computed the g-tensor' : 'computed the magnetic shieldings'] : []),
        ...(input.interaction ? ['computed the interaction energy'] : []),
        ...(input.conformers ? [`compared ${plural(input.conformers.length, 'conformer')} and loaded the one of lowest energy`] : []),
    ];
    const text = done.join(' and ') || (input.optimize ? 'the forces vanish already'
        : input.transition ? 'this geometry is a transition state' : `converged in ${plural(history.length, 'iteration')}`);
    return [`${text[0].toUpperCase()}${text.slice(1)} (${spent}).`];
}
