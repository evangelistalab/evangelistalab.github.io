// A calculation in a few lines of text, to paste in a notebook or a message: enough to know what was calculated, what
// came out of it, and what to be careful with. The numbers are those on the page.

import { duration, fixed, plural, scientific, signed, wavenumber } from './dom.js';
import { explainCount, theoryOf, warnExcited } from './excited.js';
import { formatGeometry } from './geometry.js';
import { atomName, electronvolts, formulaOf, levelOf, nanometers, stateName } from './names.js';
import { describePoint } from './point.js';
import { frontierOf } from './properties.js';
import { findChanges, findRates, nameEnds, tellSymmetry, warnPath } from './reaction.js';
import { describeShifts, describeSolution, largestOf } from './summary.js';
import { ATM, BASES, G_ELECTRON, KJ, METHODS, SOLVENTS, VERSION, thermochemistry } from '../engine/index.js';

const GUESSES = { sap: 'atomic potentials (SAP)', sad: 'atomic densities (SAD)' };

const kj = x => `${fixed(x * KJ, 1)} kJ/mol`;
const failed = part => part?.error;

function writeModel({ input, result }) {
    const { method: key, basis, dispersion, solvent, grid, guess, charge, multiplicity } = input;
    const { electrons, core, size } = result;
    const method = METHODS[key];
    return [
        `Charge: ${charge > 0 ? '+' : ''}${charge}`,
        `Multiplicity: ${multiplicity} (${plural(electrons, 'electron')}${core ? `, ${core} of them in effective core potentials` : ''})`,
        `Method: ${method.name}, ${result.restricted ? 'spin-restricted' : 'spin-unrestricted'}`,
        `Basis set: ${BASES[basis].name} (${plural(size.basis, 'function')}), with density fitting`,
        `Dispersion correction: ${method.d2 ? 'D2, part of the method' : method.vv10 ? 'VV10, part of the method' : dispersion ? 'D3(BJ)' : 'none'}`,
        `Solvent: ${SOLVENTS[solvent]?.name ?? 'none (gas phase)'}`,
        ...(method.terms ? [`DFT grid: ${grid}${size.grid ? ` (${plural(size.grid, 'point')})` : ''}`] : []),
        `Starting guess: ${GUESSES[guess] ?? guess}`,
    ];
}

function writeConvergence({ input, result }) {
    const { converged, history, stability, optimization } = result;
    const { name, detail } = describePoint(result, input);
    return [
        `SCF: ${converged ? 'converged in' : 'NOT CONVERGED after'} ${plural(history.length, 'iteration')}`,
        ...(converged ? [`Electronic solution: ${!stability ? 'not tested' : describeSolution(result)[1] ? 'not stable, see the warnings' : 'stable at this geometry'}`] : []),
        `Geometry: ${name}. ${detail}`,
        ...(optimization ? [`Optimization: ${optimization.converged ? 'converged' : 'NOT CONVERGED'} after ${plural(optimization.steps.length, 'step')}`] : []),
    ];
}

function writeVibrations({ atoms, input, result }, { temperature, pressure, symmetry }) {
    const { modes } = result.vibrations;
    if (!modes.length) return [];
    const [first, last] = [modes[0], modes.at(-1)].map(m => wavenumber(m.frequency));
    const t = thermochemistry(atoms, modes.map(m => m.frequency), input.multiplicity, { temperature, pressure: pressure * ATM, symmetry });
    const E = result.energy.total;
    return [
        `Vibrations: ${plural(modes.length, 'mode')}, ${first === last ? first : `${first} to ${last}`} cm⁻¹ (harmonic, not scaled; i is imaginary)`,
        `Zero-point energy: ${fixed(t.zpe * KJ, 2)} kJ/mol`,
        `Enthalpy H: ${fixed(E + t.enthalpy, 6)} Eh, at ${temperature} K and ${pressure} atm`,
        `Gibbs energy G: ${fixed(E + t.gibbs, 6)} Eh, at ${temperature} K and ${pressure} atm, symmetry number ${symmetry}`,
    ];
}

function writeStates({ input, result: { excited, restricted } }) {
    const { states, spins: wanted, tamm, edge } = excited;
    // In an open shell, the states are neither singlets nor triplets
    const spins = !restricted ? [null] : wanted === 'both' ? ['singlet', 'triplet'] : [wanted];
    const counts = spins.map(spin => plural(states.filter(s => s.spin === spin).length, spin ?? 'state'));
    const theory = `Theory of the excited states: ${theoryOf(input.method, tamm)}`;
    const heading = `Excited states: ${states.length ? counts.join(' and ') : `no ${spins.map(spin => `${spin ?? 'state'}s`).join(' or ')} found`}${restricted ? '' : ', without a definite spin, as the ground state is an open shell'}${
        edge ? `, from the 1s electrons of ${edge} (K-edge)` : ''}`;
    if (!states.length) return [heading, theory];
    const describe = k => `${edge || !states[k].spin ? `state ${k + 1}` : stateName(excited, k)}, ${electronvolts(states[k].energy)} eV (${nanometers(states[k].energy)} nm)${
        states[k].spin === 'triplet' ? '' : `, f = ${fixed(states[k].strength, edge ? 4 : 3)}`}`;
    const strongest = largestOf(states.map(s => s.strength));
    const firsts = spins.map(spin => [spin, states.findIndex(s => s.spin === spin)]).filter(([, k]) => k >= 0);
    return [
        heading, theory,
        ...[explainCount(excited)].filter(Boolean),
        ...firsts.map(([spin, k]) => `First ${spin ? `${spin} ` : ''}excitation: ${describe(k)}`),
        ...(states[strongest].strength > 5e-4 ? [`Strongest absorption of these: ${firsts.some(([, k]) => k === strongest) ? `the first${firsts.length > 1 ? ' singlet' : ''}` : describe(strongest)}`] : []),
    ];
}

function writeMagnetic({ atoms, input, result: { magnetic, properties: { nuclei } } }) {
    const couplings = nuclei.map(nucleus => nucleus?.hyperfine?.isotropic ?? 0);
    const k = largestOf(couplings);
    return [
        ...(magnetic?.g ? [`Mean g-factor: ${fixed(G_ELECTRON + magnetic.shift, 5)}`] : []),
        ...(couplings[k] ? [`Largest isotropic hyperfine coupling: ${atomName(atoms, k)}, ${fixed(couplings[k], 1)} MHz`] : []),
        ...(magnetic?.shieldings ? ['H', 'C'].flatMap(symbol => describeShifts(symbol, atoms, magnetic, input) ?? []).map(text => `Chemical shifts: ${text}, relative to tetramethylsilane`) : []),
    ];
}

// Numbers of atoms, such as '1-3, 7'
function rangesOf(atoms) {
    const starts = atoms.filter((i, k) => atoms[k - 1] !== i - 1);
    const ends = atoms.filter((i, k) => atoms[k + 1] !== i + 1);
    return starts.map((i, k) => (ends[k] === i ? `${i + 1}` : `${i + 1}-${ends[k] + 1}`)).join(', ');
}

function writeInteraction({ atoms, result: { interaction: { energy, uncorrected, parts } } }) {
    return [
        `Interaction energy: ${kj(energy)} with the counterpoise correction, ${kj(uncorrected)} without it, between`,
        ...parts.map(p => `- ${formulaOf(p.atoms.map(i => atoms[i]))}, atoms ${rangesOf(p.atoms)}: charge ${signed(p.charge, 0)}, multiplicity ${p.multiplicity}`),
    ];
}

function writePath({ input, result }, conditions) {
    const { energy, atoms, vibrations, path: { points, ends } } = result;
    const [start, end] = ends.map(e => e.energy);
    const [from, to] = nameEnds(ends);
    const changes = findChanges(points).map(c => c.name).join(', ');
    return [
        `Reaction: from ${from} to ${to}${changes ? `, ${changes}` : ''}`,
        `Barrier: ${kj(energy.total - start)} (energies without vibrations)`,
        `Barrier for the way back: ${kj(energy.total - end)}`,
        `Reaction energy: ${kj(end - start)}`,
        ...(vibrations?.modes ? writeRates(findRates(result, input.multiplicity, conditions), atoms, conditions) : []),
    ];
}

function writeRates({ three, rates }, atoms, { temperature, pressure }) {
    // Not there if the search for a minimum did not get to one of the ends
    const [start, top, end] = three.map(p => p.energy + p.gibbs);
    const known = [['Gibbs energy barrier', top - start], ['Gibbs energy barrier for the way back', top - end], ['Gibbs energy of reaction', end - start]].filter(([, value]) => Number.isFinite(value));
    const ways = ['Rate constant', 'Rate constant for the way back'].map((name, k) => [name, rates[k]]).filter(([, k]) => Number.isFinite(k));
    if (!known.length) return [];
    return [
        ...known.map(([name, value]) => `${name}: ${kj(value)}`),
        ...ways.map(([name, k]) => `${name}: ${scientific(k)} 1/s (half-life ${duration(Math.LN2 / k)})`),
        `Conditions for these: ${temperature} K, ${pressure} atm, and symmetry numbers of ${tellSymmetry(three, atoms)}`,
    ];
}

function writeResults(now, conditions) {
    const { input, result } = now;
    const { energy, solvation, properties: { dipole, s2 }, vibrations, excited, interaction, path } = result;
    const { homo, lumo, gap, whichHomo, whichLumo } = frontierOf(result);
    return [
        ...(result.conformers ? [`Conformer: the one of lowest energy of ${result.conformers.length}, with the geometry below`] : []),
        `Total energy: ${fixed(energy.total, 6)} Eh`,
        ...(typeof solvation === 'number' ? [`Solvation energy: ${kj(solvation)}`] : []),
        `HOMO energy${whichHomo}: ${electronvolts(homo)} eV`,
        ...(gap ? [`LUMO energy${whichLumo}: ${electronvolts(lumo)} eV`, `HOMO–LUMO gap: ${gap}`] : []),
        ...(input.charge ? [] : [`Dipole moment: ${fixed(Math.hypot(...dipole), 3)} D`]),
        ...(s2 === null ? [] : [`⟨S²⟩: ${fixed(s2, 4)}`]),
        ...(vibrations?.modes ? writeVibrations(now, conditions) : []),
        ...(excited?.states ? writeStates(now) : []),
        ...writeMagnetic(now),
        ...(interaction?.parts ? writeInteraction(now) : []),
        ...(path?.points ? writePath(now, conditions) : []),
    ];
}

// An average over conformers, as from collect of averages.js
function writeAverage({ level, optimized, states, temperature, free, shares, lines, warnings }) {
    return [
        `Average over the conformers, ${level}`,
        `Geometries: ${optimized ? 'optimized with this method' : 'from GFN2-xTB'}`,
        ...(states ? [`Excited states of each conformer: ${states}`] : []),
        `Temperature: ${temperature} K`,
        `Conformers and their shares: ${shares}`,
        `Shares from: ${free ? 'Gibbs energies at 1 atm' : 'energies without vibrations'}, and the number of ways to have each shape`,
        ...lines, ...warnings,
    ];
}

function findWarnings({ input, result }) {
    const { converged, optimization, vibrations, solvation, excited, magnetic, interaction, path } = result;
    const [solution, unstable] = describeSolution(result);
    const { kind } = describePoint(result, input);
    const parts = { 'The vibrations': vibrations, 'The Raman intensities': vibrations?.raman, 'The solvation energy': solvation, 'The excited states': excited,
        'The magnetic properties': magnetic, 'The spin–spin couplings': magnetic?.couplings, 'The interaction energy': interaction, 'The reaction path': path };
    return [
        ...(converged ? [] : ['The SCF did not converge: these numbers are not reliable.']),
        ...(unstable ? [solution] : []),
        ...(optimization && !optimization.converged ? ['The optimization did not finish: the forces do not vanish yet.'] : []),
        ...(kind === 'slope' ? [vibrations?.modes ? 'The forces do not vanish at this geometry, so the frequencies and thermochemistry are not meaningful.' : 'The geometry is not optimized for this method.'] : []),
        ...(kind === 'saddle' ? ['This geometry is a saddle point: the energy can still go down along the imaginary modes.'] : []),
        ...(excited?.states ? [warnExcited(result, input)] : []),
        ...(path?.points ? [warnPath(path.ends)] : []),
        ...Object.entries(parts).filter(([, part]) => failed(part)).map(([name, { error }]) => `${name} failed: ${error}`),
    ].filter(Boolean);
}

// done: { input, result } of a calculation that ended, and when, a date; conditions: as from results.getConditions();
// averages: over the conformers of this molecule, as from collect of averages.js; program: its name and version
export function writeRecord({ input, result, when }, { conditions, averages = [], program }) {
    const now = { input, result, atoms: result.atoms };
    const two = k => String(k).padStart(2, '0');
    const date = `${when.getFullYear()}-${two(when.getMonth() + 1)}-${two(when.getDate())} ${two(when.getHours())}:${two(when.getMinutes())}`;
    const warnings = findWarnings(now);
    const text = [
        [`${formulaOf(result.atoms)}, ${levelOf(input)}`, `${program} (fortejs ${VERSION}), ${date}`],
        ['Calculation', ...writeModel(now)],
        ['Convergence', ...writeConvergence(now)],
        ['Results', ...writeResults(now, conditions)],
        ...averages.map(writeAverage),
        ...(warnings.length ? [['Warnings', ...warnings.map(warning => `- ${warning}`)]] : []),
        [`Geometry (Å), ${plural(result.atoms.length, 'atom')}`, formatGeometry(result.atoms)],
    ].map(lines => lines.join('\n')).join('\n\n');
    return `${text.replaceAll('−', '-')}\n`;           // for other programs to read the numbers
}
