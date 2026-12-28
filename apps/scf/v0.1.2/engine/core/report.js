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

// lines: each a line or several
const section = (name, ...lines) => ['', name, '='.repeat(name.length), '', ...lines.flat()];
// A part that may have failed or be missing
const part = (value, name, make) => (value ? section(name, ...(value.error ? [`  Failed: ${value.error}`] : make(value))) : []);

const POINTS = {
    unknown: 'not known', slope: 'not a stationary point', stationary: 'stationary point', minimum: 'minimum',
    transition: 'transition state', saddle: 'saddle point of higher order', flat: 'stationary point',
};
const CHARGES = { mulliken: 'Mulliken', lowdin: 'Lowdin', hirshfeld: 'Hirshfeld', potential: 'ESP fit', intrinsicBondOrbitals: 'IBO' };

const kj = x => number(x * KJ, 2);
const small = x => (x === null ? '' : x.toExponential(2));
const numbers = (some, decimals) => some.map(x => number(x, decimals)).join(', ');
const note = text => ['', `  ${text}`];

// The names of atoms, such as C1 and C1-H2, and of orbitals, such as HOMO-1 beta
function namesFor({ geometry, orbitals }) {
    const atom = i => `${geometry[i].symbol}${i + 1}`;
    return {
        atom,
        atoms: some => some.map(atom).join('-'),
        orbital(k, spin) {
            const { occupied } = orbitals[spin === 'beta' ? 1 : 0];
            const [name, away, sign] = k < occupied ? ['HOMO', occupied - 1 - k, '-'] : ['LUMO', k - occupied, '+'];
            return `${name}${away ? sign + away : ''}${spin ? ` ${spin}` : ''}`;
        },
        spins: orbitals.length > 1 ? ['alpha', 'beta'] : [''],
    };
}

const calculation = ({ input, size, electrons }) => section('Calculation', list([
    ['Charge', input.charge],
    ['Multiplicity', input.multiplicity],
    ['Method', input.method],
    ['Dispersion correction', input.dispersionCorrection],
    ['Basis set', input.basis],
    ['Solvent', input.solvent],
    ['Grid', input.grid],
    ['Grid points', size.gridPoints],
    ['Basis functions', size.basisFunctions],
    ['Fitting functions', size.fittingFunctions],
    ['Electrons', electrons.total],
    electrons.inCorePotentials && ['Electrons in core potentials', electrons.inCorePotentials],
    ['Alpha and beta', `${electrons.alpha}, ${electrons.beta}`],
]));

const structure = ({ geometry, stationaryPoint, largestForce }, { atom }) => section('Geometry (Angstrom)',
    table(['Atom', 'x', 'y', 'z'], geometry.map(({ position }, i) => [atom(i), ...position.map(v => number(v, 6))])), '',
    list([
        ['Kind of point', POINTS[stationaryPoint]],
        ['Largest force', largestForce === null ? null : number(largestForce, 6), 'Eh/bohr'],
    ]));

function energies({ energyParts: e, energy, input, converged, solvationEnergy }) {
    const row = (name, value) => value !== undefined && [name, number(value, 8)];
    return section('Energy (Eh)', converged ? [] : ['  WARNING: the iterations did not converge.', ''], list([
        row('Nuclear repulsion', e.nuclearRepulsion),
        row('Kinetic', e.kinetic),
        row('Electron-nucleus attraction', e.electronNucleusAttraction),
        row('Coulomb', e.coulomb),
        e.exactExchange && row('Exact exchange', e.exactExchange),
        input.grid && row('Exchange-correlation', e.exchangeCorrelation),
        e.nonlocalCorrelation && row('Nonlocal correlation', e.nonlocalCorrelation),
        row('Dispersion correction', e.dispersion),
        row('Polarization of the solvent', e.solventPolarization),
        row('TOTAL', energy),
    ]), typeof solvationEnergy === 'number' ? note(`Solvation energy: ${kj(solvationEnergy)} kJ/mol`) : []);
}

const iterations = ({ iterations: all }) => section('SCF iterations', table(['Iteration', 'Energy (Eh)', 'Change', 'Largest error'],
    all.map(h => [h.iteration, number(h.energy, 8), small(h.change), small(h.error)])));

const optimization = results => part(results.optimization, 'Geometry optimization', ({ steps, converged }) => [
    ...table(['Step', 'Energy (Eh)', 'Change', 'Largest force (Eh/bohr)'], steps.map(s => [s.step, number(s.energy, 8), small(s.change), number(s.largestForce, 6)])),
    ...note(converged ? 'Converged' : 'NOT CONVERGED'),
]);

const orbitalEnergies = ({ orbitals }, { spins }) => orbitals.flatMap(({ occupied, energies: all }, s) => {
    const more = all.length - occupied - VIRTUALS;
    const names = { [occupied - 1]: 'HOMO', [occupied]: 'LUMO' };
    return section(`Orbital energies${spins[s] ? `, ${spins[s]}` : ''}`, table(['Orbital', 'Occupied', 'Eh', 'eV', 'Name'],
        all.slice(0, occupied + VIRTUALS).map((x, k) => [k + 1, k < occupied ? 3 - orbitals.length : 0, number(x, 5), number(x * EV, 3), names[k] ?? ''])),
    more > 0 ? note(`and ${more} more empty orbitals`) : []);
});

const charges = ({ properties, geometry }, { atom }) => part(properties, 'Charges of the atoms', p => {
    const byAtom = (kinds, values) => table(['Atom', ...kinds.map(k => CHARGES[k])], geometry.map((_, i) => [atom(i), ...kinds.map(k => number(values[k][i]))]));
    return [
        ...byAtom(Object.keys(CHARGES).filter(k => p.charges[k]), p.charges),
        ...(p.unpairedElectrons ? [...note('Unpaired electrons'), '', ...byAtom(['mulliken', 'hirshfeld'], p.unpairedElectrons)] : []),
    ];
});

const bondOrders = ({ properties }, { atoms }) => (properties?.bonds?.length ? section('Bond orders',
    table(['Bond', 'Mayer', 'Wiberg'], properties.bonds.map(b => [atoms(b.atoms), number(b.mayerOrder, 3), number(b.wibergOrder, 3)]))) : []);

const moments = ({ properties }) => part(properties, 'Moments', ({ dipole, quadrupole, extent, spinSquared }) => list([
    dipole && ['Dipole moment', number(Math.hypot(...dipole), 4), 'D'],
    dipole && ['  x, y, z', numbers(dipole), 'D'],
    quadrupole && ['Quadrupole xx, yy, zz', numbers([0, 1, 2].map(k => quadrupole[k][k]), 3), 'D A'],
    quadrupole && ['  xy, xz, yz', numbers([[0, 1], [0, 2], [1, 2]].map(([i, j]) => quadrupole[i][j]), 3), 'D A'],
    ['Extent <r^2>', number(extent, 3), 'bohr^2'],
    spinSquared !== null && ['<S^2>', number(spinSquared)],
]));

const bondOrbitals = (results, { atom, spins }) => part(results.bondOrbitals, 'Bond orbitals', some => {
    const kinds = { core: () => 'core', lone: () => 'lone pair', bond: o => `${o.symmetry ?? ''} bond`.trim() };
    const open = spins.length > 1;
    return table(['Kind', ...(open ? ['Spin'] : []), 'Energy (Eh)', 'Share of the electrons'], some.map(o => [
        kinds[o.kind](o), ...(open ? [o.spin] : []), number(o.energy), o.atoms.map(a => `${atom(a.atom)} ${number(100 * a.share, 1)}%`).join(', '),
    ]));
});

const vibrations = results => part(results.vibrations, 'Vibrations', ({ modes, polarizability, raman }) => {
    const columns = [
        ['Wavenumber', 'wavenumber', 1], ['IR (km/mol)', 'infraredIntensity', 2], ['R (1e-44 esu2 cm2)', 'vibrationalRotatoryStrength', 2],
        ['Raman (A^4/u)', 'ramanActivity', 2], ['Depolarization', 'ramanDepolarization', 3],
    ].filter(([, name], k) => k < 2 || modes.some(m => m[name] !== undefined));
    const diagonal = [0, 1, 2].map(k => polarizability[k][k]);
    return [
        ...table(['Mode', ...columns.map(c => c[0])], modes.map((m, k) => [k + 1, ...columns.map(([, name, digits]) => number(m[name], digits))])),
        ...note('Wavenumbers in cm-1, not scaled; negative ones are imaginary.'), ...(raman?.error ? [`  Raman scattering failed: ${raman.error}`] : []),
        ...note(`Polarizability xx, yy, zz: ${numbers(diagonal, 3)} bohr^3; mean ${number(sum(diagonal) / 3, 3)}`),
    ];
});

const thermochemistry = results => part(results.thermochemistry, 'Thermochemistry', t => [
    `  At ${t.temperature} K and ${t.pressure} atm, with the symmetry number ${t.symmetryNumber}. Ideal gas, rigid rotor, harmonic vibrations.`, '',
    ...list([
        ['Zero-point energy', kj(t.zeroPointEnergy), 'kJ/mol'],
        ['Electronic + zero-point energy', number(results.energy + t.zeroPointEnergy, 8), 'Eh'],
        ['Internal energy U', number(t.internalEnergy, 8), 'Eh'],
        ['Enthalpy H', number(t.enthalpy, 8), 'Eh'],
        ['Gibbs energy G', number(t.gibbsEnergy, 8), 'Eh'],
        ['Entropy S', number(t.entropy, 3), 'J/(mol K)'],
    ]),
]);

function excitedStates({ excitedStates: value }, { orbital }) {
    const main = ([first]) => (first
        ? `${orbital(first.from, first.spin ?? '')} -> ${orbital(first.to, first.spin ?? '')} (${number(100 * first.weight, 0)}%)` : 'many');
    return part(value, `Excited states${value?.edge ? `, ${value.edge} K-edge` : ''}`, ({ theory, states, unstableSpins }) => [
        `  From ${theory}`, '',
        ...table(['State', 'Spin', 'Eh', 'eV', 'nm', 'f', 'R (1e-40 esu2 cm2)', 'Main transition'], states.map((s, k) => [
            k + 1, s.spin ?? '-', number(s.energy, 6), number(s.energyEv, 3), number(1239.841984 / s.energyEv, 1),
            number(s.oscillatorStrength), number(s.rotatoryStrength, 2), main(s.transitions),
        ])),
        ...(unstableSpins.length ? note('The ground state is not a minimum of the energy, so some states are missing.') : []),
    ]);
}

const gTensor = g => list([['Mean', number(sum(g) / 3, 6)], ['Principal values', numbers(g, 6)], ['Free electron', number(G_ELECTRON, 6)]]);

const magnetic = ({ magnetic: value }, { atom, atoms }) => part(value, value?.gTensorPrincipal ? 'g-tensor' : 'NMR', ({ gTensorPrincipal, nuclei, rings, couplings }) => {
    if (gTensorPrincipal) return gTensor(gTensorPrincipal);
    const parts = c => [c.fermiContact, c.spinDipole, c.paramagneticSpinOrbit, c.diamagneticSpinOrbit];
    return [
        ...table(['Atom', 'Shift (ppm)', 'Shielding (ppm)', 'Anisotropy (ppm)'], nuclei.map((n, i) => (
            [atom(i), number(n?.chemicalShift, 2), number(n?.shielding, 3), number(n?.shieldingAnisotropy, 3)]))),
        ...(rings.length ? [...note('Rings: nucleus-independent shifts (ppm)'), '', ...table(['Ring', 'Center', '1 A above', 'Along the axis'],
            rings.map(r => [atoms(r.atoms), ...[r.nicsCenter, r.nicsAbove, r.nicsAboveAlongAxis].map(x => number(x, 2))]))] : []),
        ...(couplings?.error ? note(`Couplings failed: ${couplings.error}`) : couplings ? [
            ...note('Spin-spin couplings (Hz)'), '', ...table(['Atoms', 'J', 'Fermi contact', 'Spin-dipole', 'Paramagnetic', 'Diamagnetic'],
                couplings.map(c => [atoms(c.atoms), ...[c.coupling, ...parts(c.couplingParts)].map(x => number(x, 2))]))] : []),
    ];
});

function hyperfine({ properties }, { atom }) {
    const rows = (properties?.nuclei ?? []).flatMap((n, i) => (n?.hyperfineIsotropic === undefined ? []
        : [[`${n.hyperfineIsotope}-${atom(i)}`, number(n.hyperfineIsotropic, 2), numbers(n.hyperfineDipolar, 2)]]));
    return rows.length ? section('Hyperfine couplings (MHz)', table(['Nucleus', 'Isotropic', 'Dipolar'], rows)) : [];
}

const interaction = (results, { atom }) => part(results.interaction, 'Interaction energy (kJ/mol)', i => [
    ...list([
        ['With the counterpoise correction', kj(i.energy)],
        ['Without it', kj(i.energyWithoutCounterpoise)],
        i.dispersion !== null && ['Part of the dispersion correction', kj(i.dispersion)],
    ]), '',
    ...i.molecules.map((m, k) => `  Molecule ${k + 1}: ${m.atoms.map(atom).join(' ')}, charge ${m.charge}, multiplicity ${m.multiplicity}`),
]);

const reactionPath = results => part(results.reactionPath, 'Reaction path', ({ points }) => [
    ...table(['Point', 's (bohr u^1/2)', 'Energy (Eh)', 'From the start (kJ/mol)'],
        points.map((p, k) => [k + 1, number(p.pathLength, 3), number(p.energy, 8), kj(p.energy - points[0].energy)])),
    ...note('The transition state is at s = 0.'),
]);

const conformers = results => part(results.conformers, 'Conformers', ({ method, list: some }) => {
    const relative = name => {
        const lowest = Math.min(...some.map(c => c[name]).filter(x => x !== null));
        return some.map(c => (c[name] === null ? '-' : kj(c[name] - lowest)));
    };
    const columns = [['GFN2-xTB', relative('energyGfn2')], ...(method ? [[method, relative('energy')]] : [])];
    return ['  Relative energies in kJ/mol', '', ...table(['Conformer', ...columns.map(c => c[0])], some.map((_, k) => [k + 1, ...columns.map(c => c[1][k])]))];
});

const SECTIONS = [
    calculation, structure, energies, iterations, optimization, orbitalEnergies, charges, bondOrders, moments, bondOrbitals, vibrations, thermochemistry,
    excitedStates, magnetic, hyperfine, interaction, reactionPath, conformers,
];

// results: from collectResults; about: { formula, level }, such as 'H₂O' and 'B3LYP/def2-SVP'
export function report(results, { formula, level }) {
    const line = '='.repeat(WIDTH);
    const names = namesFor(results);
    const lines = [line, `  ${formula}   ${level}`, `  Evangelista Lab SCF app, ${results.created.slice(0, 16).replace('T', ' ')} UTC`, line, ...SECTIONS.flatMap(write => write(results, names))];
    return plain(`${lines.join('\n')}\n`);
}
