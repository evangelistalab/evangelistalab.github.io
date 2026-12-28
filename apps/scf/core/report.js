// The results of a calculation as a text to read, like the output of other programs. It only has the characters
// of ASCII, which every program shows, and counts atoms and orbitals from 1.

import { EV, G_ELECTRON, KJ } from './units.js';

const WIDTH = 78;
const VIRTUALS = 10;                    // how many empty orbitals to list

const PLAIN = { 'ω': 'w', '²': '2', '³': '3', '–': '-', '−': '-', 'σ': 'sigma', 'π': 'pi', 'Å': 'A', 'é': 'e', 'ö': 'o', '→': '->' };
const plain = text => text.replace(/[^\n -~]/g, c => PLAIN[c] ?? c.normalize('NFKD').replace(/[^ -~]/g, ''));

const number = (x, decimals = 4) => (typeof x === 'number' ? x.toFixed(decimals).replace(/^-(0\.?0*)$/, '$1') : '-');
const sum = list => list.reduce((a, b) => a + b, 0);

// Columns, aligned on the left where they have text. rows: lists of text; head: the names of the columns
function table(head, rows, indent = '  ') {
    const all = [head, ...rows].map(row => row.map(v => plain(String(v))));
    const widths = head.map((_, k) => Math.max(...all.map(row => row[k].length)));
    const isText = head.map((_, k) => all.slice(1).some(row => !/^[-+\d., e]*$/.test(row[k])));
    const lines = all.map(row => `${indent}${row.map((v, k) => (isText[k] ? v.padEnd(widths[k]) : v.padStart(widths[k]))).join('  ')}`.trimEnd());
    return [lines[0], `${indent}${'-'.repeat(sum(widths) + 2 * (widths.length - 1))}`, ...lines.slice(1)];
}

// Names and values, [name, value, unit]
function list(rows, indent = '  ') {
    const some = rows.filter(row => row && row[1] !== undefined && row[1] !== null);
    const [first, second] = [0, 1].map(k => Math.max(...some.map(row => String(row[k]).length)));
    return some.map(([name, value, unit = '']) => `${indent}${name.padEnd(first)}  ${String(value).padStart(second)} ${unit}`.trimEnd());
}

const section = (name, ...lines) => ['', name, '='.repeat(name.length), '', ...lines.flat()];
// A part that may have failed or be missing
const part = (value, name, make) => (value ? section(name, ...(value.error ? [`  Failed: ${value.error}`] : make(value))) : []);

// results: from collectResults; about: { formula, level }, such as 'H₂O' and 'B3LYP/def2-SVP'
export function report(results, { formula, level }) {
    const { input, geometry, size, electrons, energyParts: e, orbitals, properties, energy } = results;
    const atom = i => `${geometry[i].symbol}${i + 1}`;
    const atoms = some => some.map(atom).join('-');
    const spins = orbitals.length > 1 ? ['alpha', 'beta'] : [''];
    const orbitalName = (k, spin) => {
        const { occupied } = orbitals[spin === 'beta' ? 1 : 0];
        const [name, away, sign] = k < occupied ? ['HOMO', occupied - 1 - k, '-'] : ['LUMO', k - occupied, '+'];
        return `${name}${away ? sign + away : ''}${spin ? ` ${spin}` : ''}`;
    };
    const kj = x => number(x * KJ, 2);
    const xyz = some => some.map(a => [a.symbol, ...a.position.map(v => number(v, 6))]);

    const lines = ['='.repeat(WIDTH), `  ${formula}   ${level}`, `  Evangelista Lab SCF app, ${results.created.slice(0, 16).replace('T', ' ')} UTC`, '='.repeat(WIDTH)];
    const add = some => lines.push(...some);

    add(section('Calculation', list([
        ['Charge', input.charge], ['Multiplicity', input.multiplicity], ['Method', input.method], ['Dispersion correction', input.dispersionCorrection], ['Basis set', input.basis], ['Solvent', input.solvent],
        ['Grid', input.grid], ['Grid points', size.gridPoints], ['Basis functions', size.basisFunctions], ['Fitting functions', size.fittingFunctions],
        ['Electrons', electrons.total], electrons.inCorePotentials && ['Electrons in core potentials', electrons.inCorePotentials], ['Alpha and beta', `${electrons.alpha}, ${electrons.beta}`],
    ])));
    add(section('Geometry (Angstrom)', table(['Atom', 'x', 'y', 'z'], xyz(geometry).map((row, i) => [atom(i), ...row.slice(1)])), '', ...list([
        ['Kind of point', { unknown: 'not known', slope: 'not a stationary point', stationary: 'stationary point', minimum: 'minimum', transition: 'transition state', saddle: 'saddle point of higher order', flat: 'stationary point' }[results.stationaryPoint]],
        ['Largest force', results.largestForce === null ? null : number(results.largestForce, 6), 'Eh/bohr'],
    ])));
    add(section('Energy (Eh)', ...(results.converged ? [] : ['  WARNING: the iterations did not converge.', '']), list([
        ['Nuclear repulsion', number(e.nuclearRepulsion, 8)], ['Kinetic', number(e.kinetic, 8)], ['Electron-nucleus attraction', number(e.electronNucleusAttraction, 8)], ['Coulomb', number(e.coulomb, 8)],
        e.exactExchange && ['Exact exchange', number(e.exactExchange, 8)], input.grid && ['Exchange-correlation', number(e.exchangeCorrelation, 8)],
        e.nonlocalCorrelation && ['Nonlocal correlation', number(e.nonlocalCorrelation, 8)], e.dispersion !== undefined && ['Dispersion correction', number(e.dispersion, 8)],
        e.solventPolarization !== undefined && ['Polarization of the solvent', number(e.solventPolarization, 8)],
        ['TOTAL', number(energy, 8)],
    ]), ...(typeof results.solvationEnergy === 'number' ? ['', `  Solvation energy: ${kj(results.solvationEnergy)} kJ/mol`] : [])));
    add(section('SCF iterations', table(['Iteration', 'Energy (Eh)', 'Change', 'Largest error'], results.iterations.map(h => [h.iteration, number(h.energy, 8), h.change === null ? '' : h.change.toExponential(2), h.error.toExponential(2)]))));
    add(part(results.optimization, 'Geometry optimization', ({ steps, converged }) => [...table(['Step', 'Energy (Eh)', 'Change', 'Largest force (Eh/bohr)'],
        steps.map(s => [s.step, number(s.energy, 8), s.change === null ? '' : s.change.toExponential(2), number(s.largestForce, 6)])), '', `  ${converged ? 'Converged' : 'NOT CONVERGED'}`]));

    orbitals.forEach(({ occupied, energies }, s) => add(section(`Orbital energies${spins[s] ? `, ${spins[s]}` : ''}`,
        table(['Orbital', 'Occupied', 'Eh', 'eV', 'Name'], energies.slice(0, occupied + VIRTUALS).map((x, k) => [k + 1, k < occupied ? 3 - orbitals.length : 0, number(x, 5), number(x * EV, 3), k === occupied - 1 ? 'HOMO' : k === occupied ? 'LUMO' : ''])),
        ...(energies.length > occupied + VIRTUALS ? ['', `  and ${energies.length - occupied - VIRTUALS} more empty orbitals`] : []))));

    add(part(properties, 'Charges of the atoms', p => {
        const names = { mulliken: 'Mulliken', lowdin: 'Lowdin', hirshfeld: 'Hirshfeld', potential: 'ESP fit', intrinsicBondOrbitals: 'IBO' };
        const kinds = Object.keys(names).filter(k => p.charges[k]);
        const unpaired = p.unpairedElectrons ? ['mulliken', 'hirshfeld'] : [];
        return [
            ...table(['Atom', ...kinds.map(k => names[k])], geometry.map((_, i) => [atom(i), ...kinds.map(k => number(p.charges[k][i]))])),
            ...(unpaired.length ? ['', '  Unpaired electrons', '', ...table(['Atom', ...unpaired.map(k => names[k])], geometry.map((_, i) => [atom(i), ...unpaired.map(k => number(p.unpairedElectrons[k][i]))]))] : []),
        ];
    }));
    if (properties?.bonds?.length) add(section('Bond orders', table(['Bond', 'Mayer', 'Wiberg'], properties.bonds.map(b => [atoms(b.atoms), number(b.mayerOrder, 3), number(b.wibergOrder, 3)]))));
    add(part(properties, 'Moments', p => [...list([
        p.dipole && ['Dipole moment', number(Math.hypot(...p.dipole), 4), 'D'], p.dipole && ['  x, y, z', p.dipole.map(v => number(v)).join(', '), 'D'],
        ...(p.quadrupole ? [['Quadrupole xx, yy, zz', [0, 1, 2].map(k => number(p.quadrupole[k][k], 3)).join(', '), 'D A'], ['  xy, xz, yz', [[0, 1], [0, 2], [1, 2]].map(([i, j]) => number(p.quadrupole[i][j], 3)).join(', '), 'D A']] : []),
        ['Extent <r^2>', number(p.extent, 3), 'bohr^2'], p.spinSquared !== null && ['<S^2>', number(p.spinSquared)],
    ])]));
    add(part(results.bondOrbitals, 'Bond orbitals', some => table(['Kind', ...(spins.length > 1 ? ['Spin'] : []), 'Energy (Eh)', 'Share of the electrons'], some.map(o => [
        { core: 'core', lone: 'lone pair', bond: `${o.symmetry ?? ''} bond`.trim() }[o.kind], ...(spins.length > 1 ? [o.spin] : []), number(o.energy), o.atoms.map(a => `${atom(a.atom)} ${number(100 * a.share, 1)}%`).join(', '),
    ]))));

    add(part(results.vibrations, 'Vibrations', ({ modes, polarizability, raman }) => {
        const has = name => modes.some(m => m[name] !== undefined);
        const columns = [['Wavenumber', 'wavenumber', 1], ['IR (km/mol)', 'infraredIntensity', 2], ...(has('vibrationalRotatoryStrength') ? [['R (1e-44 esu2 cm2)', 'vibrationalRotatoryStrength', 2]] : []),
            ...(has('ramanActivity') ? [['Raman (A^4/u)', 'ramanActivity', 2], ['Depolarization', 'ramanDepolarization', 3]] : [])];
        return [
            ...table(['Mode', ...columns.map(c => c[0])], modes.map((m, k) => [k + 1, ...columns.map(([, name, digits]) => number(m[name], digits))])), '',
            '  Wavenumbers in cm-1, not scaled; negative ones are imaginary.', ...(raman?.error ? [`  Raman scattering failed: ${raman.error}`] : []), '',
            `  Polarizability xx, yy, zz: ${[0, 1, 2].map(k => number(polarizability[k][k], 3)).join(', ')} bohr^3; mean ${number(sum([0, 1, 2].map(k => polarizability[k][k])) / 3, 3)}`,
        ];
    }));
    add(part(results.thermochemistry, 'Thermochemistry', t => [`  At ${t.temperature} K and ${t.pressure} atm, with the symmetry number ${t.symmetryNumber}. Ideal gas, rigid rotor, harmonic vibrations.`, '', ...list([
        ['Zero-point energy', kj(t.zeroPointEnergy), 'kJ/mol'], ['Electronic + zero-point energy', number(energy + t.zeroPointEnergy, 8), 'Eh'], ['Internal energy U', number(t.internalEnergy, 8), 'Eh'],
        ['Enthalpy H', number(t.enthalpy, 8), 'Eh'], ['Gibbs energy G', number(t.gibbsEnergy, 8), 'Eh'], ['Entropy S', number(t.entropy, 3), 'J/(mol K)'],
    ])]));

    add(part(results.excitedStates, `Excited states${results.excitedStates?.edge ? `, ${results.excitedStates.edge} K-edge` : ''}`, ({ theory, states, unstableSpins }) => [
        `  From ${theory}`, '',
        ...table(['State', 'Spin', 'Eh', 'eV', 'nm', 'f', 'R (1e-40 esu2 cm2)', 'Main transition'], states.map((s, k) => {
            const [main] = s.transitions;
            return [k + 1, s.spin ?? '-', number(s.energy, 6), number(s.energyEv, 3), number(1239.841984 / s.energyEv, 1), number(s.oscillatorStrength), number(s.rotatoryStrength, 2),
                main ? `${orbitalName(main.from, main.spin ?? '')} -> ${orbitalName(main.to, main.spin ?? '')} (${number(100 * main.weight, 0)}%)` : 'many'];
        })),
        ...(unstableSpins.length ? ['', '  The ground state is not a minimum of the energy, so some states are missing.'] : []),
    ]));

    add(part(results.magnetic, results.magnetic?.gTensorPrincipal ? 'g-tensor' : 'NMR', ({ gTensorPrincipal: g, nuclei, rings, couplings }) => {
        if (g) return list([['Mean', number(sum(g) / 3, 6)], ['Principal values', g.map(x => number(x, 6)).join(', ')], ['Free electron', number(G_ELECTRON, 6)]]);
        return [
            ...table(['Atom', 'Shift (ppm)', 'Shielding (ppm)', 'Anisotropy (ppm)'], nuclei.map((n, i) => [atom(i), ...(n ? [number(n.chemicalShift, 2), number(n.shielding, 3), number(n.shieldingAnisotropy, 3)] : ['-', '-', '-'])])),
            ...(rings.length ? ['', '  Rings: nucleus-independent shifts (ppm)', '', ...table(['Ring', 'Center', '1 A above', 'Along the axis'], rings.map(r => [atoms(r.atoms), ...[r.nicsCenter, r.nicsAbove, r.nicsAboveAlongAxis].map(x => number(x, 2))]))] : []),
            ...(couplings?.error ? ['', `  Couplings failed: ${couplings.error}`] : couplings ? ['', '  Spin-spin couplings (Hz)', '', ...table(['Atoms', 'J', 'Fermi contact', 'Spin-dipole', 'Paramagnetic', 'Diamagnetic'], couplings.map(({ atoms: pair, coupling, couplingParts: c }) => (
                [atoms(pair), ...[coupling, c.fermiContact, c.spinDipole, c.paramagneticSpinOrbit, c.diamagneticSpinOrbit].map(x => number(x, 2))])))] : []),
        ];
    }));
    if (properties?.nuclei?.some(n => n?.hyperfineIsotropic !== undefined)) {
        add(section('Hyperfine couplings (MHz)', table(['Nucleus', 'Isotropic', 'Dipolar'], properties.nuclei.flatMap((n, i) => (n?.hyperfineIsotropic === undefined ? [] : [
            [`${n.hyperfineIsotope}-${atom(i)}`, number(n.hyperfineIsotropic, 2), n.hyperfineDipolar.map(x => number(x, 2)).join(', ')]])))));
    }

    add(part(results.interaction, 'Interaction energy (kJ/mol)', i => [...list([
        ['With the counterpoise correction', kj(i.energy)], ['Without it', kj(i.energyWithoutCounterpoise)], i.dispersion !== null && ['Part of the dispersion correction', kj(i.dispersion)],
    ]), '', ...i.molecules.map((m, k) => `  Molecule ${k + 1}: ${m.atoms.map(atom).join(' ')}, charge ${m.charge}, multiplicity ${m.multiplicity}`)]));
    add(part(results.reactionPath, 'Reaction path', ({ points }) => [
        ...table(['Point', 's (bohr u^1/2)', 'Energy (Eh)', 'From the start (kJ/mol)'], points.map((p, k) => [k + 1, number(p.pathLength, 3), number(p.energy, 8), kj(p.energy - points[0].energy)])), '', '  The transition state is at s = 0.',
    ]));
    add(part(results.conformers, 'Conformers', ({ method, list: some }) => {
        const relative = name => {
            const known = some.map(c => c[name]).filter(x => x !== null);
            return some.map(c => (c[name] === null ? '-' : kj(c[name] - Math.min(...known))));
        };
        const [first, second] = [relative('energyGfn2'), method && relative('energy')];
        return ['  Relative energies in kJ/mol', '', ...table(['Conformer', 'GFN2-xTB', ...(method ? [method] : [])], some.map((_, k) => [k + 1, first[k], ...(method ? [second[k]] : [])]))];
    }));
    return plain(`${lines.join('\n')}\n`);
}
