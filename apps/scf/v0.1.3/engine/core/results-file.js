// The results of a calculation as a JSON file, to read with other programs.
//
// Names are spelled out, and units has the unit of each number that has one, by its name. Atoms and
// orbitals are counted from 0. What was not calculated is missing, and what failed is { error }.

import { BASES } from './elements.js';
import { METHODS } from './functionals.js';
import { settings } from './settings.js';
import { SOLVENTS } from './solvents.js';
import { chemicalShift } from './spectra.js';
import { ATM, EV, ROTATORY } from './units.js';
import { VERSION as ENGINE } from './version.js';
import { kindOfPoint, thermochemistry } from './vibrations.js';

const VERSION = 1;                      // to increase if a name or unit changes

const UNITS = {
    position: 'Å', energy: 'Eh', energies: 'Eh', energyParts: 'Eh', solvationEnergy: 'Eh', change: 'Eh', energyEv: 'eV', largestForce: 'Eh/bohr',
    dipole: 'D', quadrupole: 'D Å', extent: 'bohr²', polarizability: 'bohr³',
    electronDensity: 'bohr⁻³', electrostaticPotential: 'Eh/e', quadrupoleCoupling: 'MHz', hyperfineIsotropic: 'MHz', hyperfineDipolar: 'MHz',
    wavenumber: 'cm⁻¹', infraredIntensity: 'km/mol', vibrationalRotatoryStrength: '10⁻⁴⁴ esu² cm²', ramanActivity: 'Å⁴/u',
    temperature: 'K', pressure: 'atm', zeroPointEnergy: 'Eh', internalEnergy: 'Eh', enthalpy: 'Eh', gibbsEnergy: 'Eh', entropy: 'J/(mol K)',
    energyWithoutCounterpoise: 'Eh', energyAlone: 'Eh', energyInFullBasis: 'Eh', energyGfn2: 'Eh', dispersion: 'Eh',
    transitionDipole: 'e bohr', rotatoryStrength: '10⁻⁴⁰ esu² cm²',
    shielding: 'ppm', shieldingAnisotropy: 'ppm', shieldingPrincipal: 'ppm', chemicalShift: 'ppm', nicsCenter: 'ppm', nicsAbove: 'ppm', nicsAboveAlongAxis: 'ppm',
    coupling: 'Hz', couplingParts: 'Hz', pathLength: 'bohr √u',
};

const geometryOf = atoms => atoms.map(({ symbol, x, y, z }) => ({ symbol, position: [x, y, z] }));
const rows = (values, n) => Array.from({ length: values.length / n }, (_, i) => Array.from(values.slice(i * n, (i + 1) * n)));
const spinOf = (spin, restricted) => (restricted ? null : ['alpha', 'beta'][spin]);
// Use make on a part of the result, unless it is missing or failed
const part = (value, make) => (value ? value.error ? { error: value.error } : make(value) : undefined);

function propertiesOf({ charges, spin, bonds, s2, dipole, quadrupole, extent, nuclei }, bonding) {
    return {
        charges: { ...charges, ...(bonding && { intrinsicBondOrbitals: bonding.charges }) },
        unpairedElectrons: spin, spinSquared: s2, dipole, quadrupole: quadrupole && rows(quadrupole, 3), extent,
        bonds: bonds.map(([i, j, mayer, wiberg]) => ({ atoms: [i, j], mayerOrder: mayer, wibergOrder: wiberg })),
        nuclei: nuclei.map(nucleus => nucleus && {
            electronDensity: nucleus.density, electrostaticPotential: nucleus.potential,
            ...(nucleus.quadrupole && { quadrupoleIsotope: nucleus.quadrupole.mass, quadrupoleCoupling: nucleus.quadrupole.coupling, quadrupoleAsymmetry: nucleus.quadrupole.asymmetry }),
            ...(nucleus.hyperfine && { hyperfineIsotope: nucleus.hyperfine.mass, hyperfineIsotropic: nucleus.hyperfine.isotropic, hyperfineDipolar: Array.from(nucleus.hyperfine.dipolar) }),
        }),
    };
}

const vibrationsOf = ({ modes, polarizability, raman }) => ({
    modes: modes.map(({ frequency, intensity, rotation, scattering, displacements }) => ({
        wavenumber: frequency, infraredIntensity: intensity,                // negative if imaginary
        ...(rotation !== null && { vibrationalRotatoryStrength: rotation }),
        ...(scattering && { ramanActivity: scattering.activity, ramanDepolarization: scattering.depolarization }),
        displacements: rows(displacements, 3),
    })),
    polarizability: rows(polarizability.tensor, 3),
    ...(raman?.error && { raman: { error: raman.error } }),
});

const statesOf = ({ states, pairs, unstable, tamm, edge }, restricted) => ({
    theory: tamm ? 'Tamm–Dancoff approximation' : 'linear response', edge: edge ?? null, unstableSpins: unstable,
    states: states.map((s, k) => ({
        spin: s.spin, energy: s.energy, energyEv: s.energy * EV, oscillatorStrength: s.strength, transitionDipole: s.dipole, rotatoryStrength: s.rotation * ROTATORY,
        transitions: s.transitions.map(({ spin, from, to, weight }) => ({ spin: spinOf(spin, restricted), from, to, weight })),
        naturalTransitionWeights: pairs[k].map(p => p.weight),
    })),
});

const magneticOf = ({ shieldings, rings, couplings, g }, atoms, input) => (g ? { gTensorPrincipal: g } : {
    nuclei: shieldings.map((s, i) => s && {
        shielding: s.isotropic, shieldingAnisotropy: s.anisotropy, shieldingPrincipal: s.principal, chemicalShift: chemicalShift(atoms[i].symbol, s.isotropic, input),
    }),
    rings: rings.map(r => ({ atoms: r.atoms, nicsCenter: r.center, nicsAbove: r.above, nicsAboveAlongAxis: r.along })),
    couplings: part(couplings, ({ list }) => list.map(({ atoms: pair, J, parts }) => ({
        atoms: pair, coupling: J, couplingParts: { fermiContact: parts.fc, spinDipole: parts.sd, paramagneticSpinOrbit: parts.pso, diamagneticSpinOrbit: parts.dso },
    }))),
});

// input: that of the calculation; result: what the page has of it; conditions: { temperature (K), pressure (atm), symmetry,
// the rotational symmetry number } for the thermochemistry; conformers, null or { list, energies, level }, from
// a search; date: when the file is made. Returns what is in the file
export function collectResults(input, result, { conditions, conformers = null, date }) {
    const { atoms, energy, restricted, vibrations, optimization, bonding, interaction, solvation } = result;
    const method = METHODS[input.method];
    const { temperature, pressure, symmetry } = conditions;
    return {
        format: 'fortejs-results', version: VERSION, program: settings.program, engine: `fortejs ${ENGINE}`, created: date.toISOString(),
        units: UNITS,
        input: {
            charge: input.charge, multiplicity: input.multiplicity, method: method.name, basis: BASES[input.basis].name,
            dispersionCorrection: method.d2 ? 'D2' : input.dispersion ? 'D3(BJ)' : null,
            solvent: input.solvent ? SOLVENTS[input.solvent].name : null, grid: method.terms ? input.grid : null,
        },
        geometry: geometryOf(atoms),
        size: { basisFunctions: result.size.basis, fittingFunctions: result.size.fitting, gridPoints: method.terms ? result.size.grid : null },
        electrons: { total: result.electrons, inCorePotentials: result.core, alpha: result.nAlpha, beta: result.nBeta },
        converged: result.converged,
        energy: energy.total,
        energyParts: {
            nuclearRepulsion: energy.nuclear, kinetic: energy.kinetic, electronNucleusAttraction: energy.attraction, coulomb: energy.coulomb, exactExchange: energy.exchange,
            exchangeCorrelation: energy.xc, nonlocalCorrelation: energy.nonlocal, dispersion: energy.dispersion, solventPolarization: energy.solvent,
        },
        solvationEnergy: typeof solvation === 'number' ? solvation : part(solvation, x => x),
        stationaryPoint: kindOfPoint(result.force ?? null, vibrations?.modes), largestForce: result.force ?? null,
        iterations: result.history.map(({ iteration, energy: value, change, error }) => ({ iteration, energy: value, change, error })),
        optimization: part(optimization, ({ steps, converged }) => ({ converged, steps: steps.map(s => ({ step: s.step, energy: s.energy, change: s.change, largestForce: s.force })) })),
        orbitals: result.orbitals.map(({ eps, no }, s) => ({ spin: spinOf(s, restricted), occupied: no, energies: Array.from(eps) })),
        properties: part(result.properties, p => propertiesOf(p, bonding)),
        bondOrbitals: part(bonding, b => b.orbitals.flatMap((list, s) => list.map(o => ({
            spin: spinOf(s, restricted), kind: o.kind, symmetry: o.symmetry, energy: o.energy, atoms: o.atoms.map(({ atom, share }) => ({ atom, share })),
        })))),
        vibrations: part(vibrations, vibrationsOf),
        thermochemistry: vibrations?.modes && part(thermochemistry(atoms, vibrations.modes.map(m => m.frequency), input.multiplicity, { temperature, pressure: pressure * ATM, symmetry }), t => ({
            temperature, pressure, symmetryNumber: symmetry, zeroPointEnergy: t.zpe,
            internalEnergy: energy.total + t.thermal, enthalpy: energy.total + t.enthalpy, gibbsEnergy: energy.total + t.gibbs, entropy: t.entropy,
        })),
        excitedStates: part(result.excited, x => statesOf(x, restricted)),
        magnetic: part(result.magnetic, m => magneticOf(m, atoms, input)),
        interaction: part(interaction, ({ parts, energy: value, uncorrected, dispersion }) => ({
            energy: value, energyWithoutCounterpoise: uncorrected, dispersion,
            molecules: parts.map(p => ({ atoms: p.atoms, charge: p.charge, multiplicity: p.multiplicity, energyAlone: p.alone, energyInFullBasis: p.inside })),
        })),
        reactionPath: part(result.path, ({ points, ends }) => ({
            points: points.map(p => ({ pathLength: p.s, energy: p.energy, geometry: geometryOf(p.atoms) })),
            ends: ends.map(e => ({ energy: e.energy, converged: e.converged, geometry: geometryOf(e.atoms) })),
        })),
        conformers: conformers ? {
            method: conformers.energies ? conformers.level : null,
            list: conformers.list.map((c, k) => ({ energyGfn2: c.energy, energy: conformers.energies?.[k] ?? null, geometry: geometryOf(c.atoms) })),
        } : undefined,
    };
}

// The file. A list of numbers takes one line
export const resultsJson = (...from) => `${JSON.stringify(collectResults(...from), null, 1).replace(/\[[^[\]{}]*\]/g, list => list.replace(/\s*\n\s*/g, ' '))}\n`;
