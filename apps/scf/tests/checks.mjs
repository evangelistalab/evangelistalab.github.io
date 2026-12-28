// One process of run.mjs: does the cases it is sent, with one build of the kernels

import { readFileSync } from 'node:fs';

// The app takes the plain build if the browser does not know the instructions of the other
const build = process.argv[2];
if (build === 'plain') {
    const { validate } = WebAssembly;
    const isRelaxed = code => code.some((byte, i) => byte === 253 && code[i + 1] === 128 && code[i + 2] === 2);
    WebAssembly.validate = code => !isRelaxed(code) && validate(code);
}

const [
    { runSCF }, { nuclearGradient }, { nuclearHessian }, { excitedStates }, { principal, properties }, { potentialAt }, { dispersion }, { axialTensors }, { polarizabilityDerivatives },
    { findStationaryPoint }, { reactionPath }, { findParts }, { interactionEnergy }, { bondOrbitals, bonding, localize }, { reducedCouplings }, { spinLines }, { calculate: runAll }, { closeJournal, listSaved, openJournal, useDisk }, { electronFlow }, { evaluateField },
    { loadXtb, openGfn2, openGfnff, startXtb }, { gibbsOf, populations, searchConformers }, { compareConformers }, { Flexible, flat }, { averageConformers }, { averageAtoms, averagePairs, findExchange },
    { METHODS }, { countFunctions, loadSet, makeAtoms, missingFrom }, { buildOfKernels, loadKernels }, { SOLVENTS }, magnetic, structure, vibration, units, { density, dot }, { ELEMENTS }, { pdf }, { collectResults, resultsJson }, { report },
] = await Promise.all([
    'scf', 'gradient', 'hessian', 'excited', 'properties', 'potential', 'dispersion', 'dichroism', 'raman', 'stationary', 'path', 'parts', 'counterpoise', 'bonding', 'couplings', 'spins', 'calculate', 'journal', 'flow', 'fields', 'xtb', 'conformers', 'compare', 'flexible', 'average', 'exchange',
    'functionals', 'basis', 'native', 'solvents', 'magnetic', 'structure', 'vibrations', 'units', 'linalg', 'elements', 'pdf', 'results-file', 'report',
].map(name => import(`../core/${name}.js`)));
if (buildOfKernels() !== { fma: 'kernels-fma', plain: 'kernels' }[build]) throw new Error(`This program cannot test the build ${build}.`);

const read = name => JSON.parse(readFileSync(new URL(name, import.meta.url)));
const molecules = read('molecules.json');
const references = new Map();                   // program → kind → case → expected values

function atomsOf(name) {
    return molecules[name].atoms.split(';').map(line => {
        const [symbol, ...numbers] = line.trim().split(/\s+/);
        const [x, y, z] = numbers.map(Number);
        return { symbol, x, y, z };
    });
}

// key: 'molecule basis method', or 'method-d3' with the dispersion correction, and then maybe a
// solvent
function inputOf(key) {
    const [name, basis, label, solvent] = key.split(' ');
    const method = label.replace('-d3', '');
    const { charge = 0, multiplicity = 1 } = molecules[name];
    return {
        atoms: atomsOf(name), charge, multiplicity, method, dispersion: label !== method, basis: basis === 'high-l' ? '../tests/high-l' : basis,
        grid: 'fine', responseGrid: 'fine', solvent: SOLVENTS[solvent] ? solvent : null,
    };
}

async function calculate(key, tolerance = 1e-6) {
    const input = inputOf(key);
    const result = await runSCF(input, () => {}, { tolerance });
    if (!result.converged) throw new Error('not converged');
    return { ...result, multiplicity: input.multiplicity, atoms: input.atoms };
}

// Largest difference between two numbers or nested lists of them; null equals only null
function difference(found, expected) {
    if (found === null || expected === null) return found === expected ? 0 : Infinity;
    if (typeof found === 'number') return Math.abs(found - expected);
    const [a, b] = [found, expected].map(list => Array.from(list).flat(9));
    return a.length === b.length ? a.reduce((max, x, i) => Math.max(max, difference(x, b[i])), 0) : Infinity;
}

// How many times larger the differences can be: some functionals need finer grids than these
// programs have, and Psi4 fits the repulsion at long range in another way
function looser(key, program) {
    const { grid, long } = METHODS[key.split(' ')[2].replace('-d3', '')];
    return grid || (long && program === 'psi4') ? 10 : 1;
}

// A disk for the journal in memory
function makeDisk(tables = { about: new Map(), entries: new Map() }) {
    const keys = (name, start) => [...tables[name].keys()].filter(key => key.startsWith(start));
    return {
        copy: () => makeDisk({ about: new Map(tables.about), entries: new Map(tables.entries) }),
        get: async (name, key) => structuredClone(tables[name].get(key)),
        all: async name => structuredClone([...tables[name].values()]),
        keys: async (name, start) => keys(name, start),
        change: async changes => structuredClone(changes).forEach(({ name, key, start, value }) => {
            if (start === undefined) tables[name].set(key, value);
            else keys(name, start).forEach(k => tables[name].delete(k));
        }),
    };
}

// Numbers in the file of results that need no unit
const PURE = new Set(['charge', 'multiplicity', 'size', 'electrons', 'iteration', 'error', 'step', 'occupied', 'atoms', 'share', 'mayerOrder', 'wibergOrder', 'charges', 'unpairedElectrons', 'spinSquared',
    'quadrupoleIsotope', 'quadrupoleAsymmetry', 'hyperfineIsotope', 'ramanDepolarization', 'displacements', 'symmetryNumber', 'oscillatorStrength', 'transitions', 'naturalTransitionWeights', 'gTensorPrincipal']);

// What to calculate for the tests of restarts
const RESTARTS = {
    raman: ['h2o', { optimize: true, vibrations: true, raman: true }, r => ({ vibrations: r.vibrations.modes.map(m => [m.frequency, m.scattering.activity]).flat() })],
    path: ['hcn-ts', { transition: true, vibrations: true, path: true }, r => ({ path: r.path.points.map(p => p.energy), ends: r.path.ends.map(e => e.energy), flow: r.path.orbitals.map(o => o.moved.at(-1)) })],
    excited: ['h2o2', { excited: { count: 3, spins: 'both' } }, r => ({ excited: r.excited.states.map(s => s.energy) })],
    couplings: ['h2o', { magnetic: true, couplings: true }, r => ({ shieldings: r.magnetic.shieldings.map(s => s.isotropic), couplings: r.magnetic.couplings.list.map(c => c.J) })],
    interaction: ['h2o-dimer', { interaction: { chosen: null } }, r => ({ interaction: r.interaction.energy })],
    // Two shapes of H₂O₂ that are not at a minimum, one closer to the energy of the other
    average: ['h2o2', { magnetic: true, average: { orders: [[0, 1, 1], [0, 2, 1], [1, 3, 1]], optimize: true } }, r => ({ members: r.average.members.map(m => m.energy), shieldings: r.average.members.map(m => m.shieldings), merged: r.average.merged })],
};
// The spin and atoms, at the start and the end, of the bond orbitals that change
const FLOWS = {
    'hcn-ts': ['0 0-1>1, 0 0>0-2, 0 1-2>0-1'],
    'h3-ts': ['0 0-1>1, 0 2>0-2, 1 0-1>0-2', '0 0-2>2, 0 1>0-1, 1 0-2>0-1'],        // the two ends are the same
};
const RESTART_LIMITS = { members: 1e-7, merged: 0, vibrations: 0.05, path: 1e-6, ends: 1e-7, flow: 1e-4, excited: 1e-6, shieldings: 1e-3, couplings: 1e-3, interaction: 1e-7, energy: 1e-7 };

// Each returns the quantities to compare: [name, found, expected, limit]
const kinds = {
    async energy(key, expected, program) {
        const { energy, orbitals: [{ eps }], calc } = await calculate(key, 1e-5);
        const { dipole, charges, s2 } = await properties(calc);
        const more = looser(key, program);
        return [
            expected.electronic ? ['energy', energy.total - energy.dispersion, expected.electronic, more * 1e-5] : ['energy', energy.total, expected.energy, more * 1e-5],
            ['dipole', dipole, expected.dipole, more * 3e-4],
            ['Mulliken', charges.mulliken, expected.mulliken, more * 5e-5],
            ['S²', s2, expected.s2, 1e-5],
            ['orbitals', eps.slice(0, expected.orbitals.length), expected.orbitals, more * 5e-5],
        ];
    },

    async gradient(key, expected, program) {
        const { calc, energy } = await calculate(key);
        const more = looser(key, program);
        return [
            ['gradient', await nuclearGradient(calc), expected.gradient, more * 1e-5],
            ...(expected.energy ? [['energy', energy.total, expected.energy, more * 1e-5]] : []),
        ];
    },

    async vibrations(key, expected, program) {
        const { calc, atoms, multiplicity } = await calculate(key);
        const { hess, dipoles, polarizability } = await nuclearHessian(calc);
        const more = looser(key, program);
        const compared = [
            // The app leaves out how the grid of a functional moves with the atoms
            / hf(-d3)?$/.test(key) ? ['Hessian', hess, expected.hessian, 1e-5] : ['Hessian of functionals', hess, expected.hessian, more * 5e-5],
            ...(expected.dipoles ? [['dipole derivatives', dipoles, expected.dipoles, more === 1 ? 3e-5 : 1e-3]] : []),
            ...(expected.polarizability ? [['polarizability', polarizability, expected.polarizability, 3e-4]] : []),
        ];
        if (!expected.frequencies) return compared;
        const modes = vibration.normalModes(atoms, hess, dipoles);
        const frequencies = modes.map(m => m.frequency);
        const { zpe, enthalpy, entropy } = vibration.thermochemistry(atoms, frequencies, multiplicity, { temperature: 298.15, pressure: 101325, symmetry: 1 });
        return [
            ...compared,
            ['frequencies', frequencies, expected.frequencies, more * 0.1],
            ...(expected.intensities ? [['intensities', modes.map(m => m.intensity), expected.intensities, more * 0.02]] : []),
            ['enthalpies', [zpe, enthalpy], [expected.thermochemistry.zpe, expected.thermochemistry.enthalpy], more * 1e-6],
            ...(expected.thermochemistry.entropy ? [['entropy', entropy, expected.thermochemistry.entropy, 1e-3]] : []),
        ];
    },

    // The derivatives of the polarizability, and from them the intensities of the modes
    async raman(key, expected) {
        const { calc, atoms } = await calculate(key);
        const { hess, dipoles, turned } = await nuclearHessian(calc);
        const changes = await polarizabilityDerivatives(calc, turned);
        const compared = [['derivatives of the polarizability', changes, expected.derivatives, 0.02]];
        if (expected.activities) {
            const modes = vibration.normalModes(atoms, hess, dipoles, { raman: changes });
            compared.push(['activities', modes.map(m => m.scattering.activity), expected.activities, 0.1]);
            compared.push(['depolarization ratios', modes.map(m => m.scattering.depolarization), expected.depolarizations, 2e-3]);
        }
        return compared;
    },

    async excited(key, expected) {
        const { calc } = await calculate(key);
        const { states } = await excitedStates(calc, { count: 8, spins: 'both', tamm: key.endsWith('tda') });
        return Object.entries(expected).flatMap(([spin, known]) => {
            const found = states.filter(s => (s.spin ?? 'both') === spin).slice(0, known.length).map(s => [s.energy * units.EV, s.strength]);
            if (found.length < known.length) throw new Error(`${found.length} instead of ${known.length} states`);
            return [
                ['energies', found.map(s => s[0]), known.map(s => s[0]), 1e-3],
                ['strengths', strengths(found), strengths(known), 1e-4],
            ];
        });
    },

    async edge(key, expected, program) {
        const { calc } = await calculate(key);
        const [theory, edge] = key.split(' ').slice(3);
        const { states } = await excitedStates(calc, { count: 8, spins: 'both', tamm: theory === 'tda', edge });
        const more = looser(key, program);
        return Object.entries(expected).flatMap(([spin, known]) => {
            const found = states.filter(s => (s.spin ?? 'both') === spin).slice(0, known.length).map(s => [s.energy * units.EV, s.strength]);
            return [
                ['energies', found.map(s => s[0]), known.map(s => s[0]), more * 1e-3],
                ['strengths', strengths(found), strengths(known), 1e-4],
            ];
        });
    },

    async dichroism(key, expected) {
        const { calc } = await calculate(key);
        const { states } = await excitedStates(calc, { count: 8, tamm: key.endsWith('tda') });
        return [
            ['energies', states.slice(0, 8).map(s => s.energy * units.EV), expected.map(s => s[0]), 1e-3],
            ['rotatory strengths', states.slice(0, 8).map(s => s.rotation * units.ROTATORY), expected.map(s => s[1]), 0.02],
        ];
    },

    async properties(key, expected) {
        const { calc } = await calculate(key);
        const found = await properties(calc);
        const orders = k => expected.mayer.map(([i, j]) => found.bonds.find(b => b[0] === i && b[1] === j)?.[k] ?? 0);
        // The app leaves out weak bonds
        const known = (list, k) => list.map(([, , order], i) => (orders(k)[i] || expected.mayer[i][2] > 0.11 ? order : 0));
        const compare = (name, value, field, limit) => [name, ...[[found.nuclei, value], [expected.nuclei, n => n[field]]].map(([list, of]) => list.map(n => n && (of(n) ?? null))), limit];
        return [
            ['extent', found.extent, expected.extent, 5e-4],
            ['quadrupole', principal(found.quadrupole), expected.quadrupole, 5e-4],
            ['Löwdin', found.charges.lowdin, expected.lowdin, 1e-5],
            ['Mayer', orders(2), known(expected.mayer, 2), 1e-5],
            ['Wiberg', orders(3), known(expected.wiberg, 3), 1e-5],
            compare('density at nuclei', n => n.density, 'density', 1e-3),
            compare('potential at nuclei', n => n.potential, 'potential', 2e-5),
            compare('quadrupole coupling', n => n.quadrupole?.coupling, 'coupling', 1e-3),
            compare('asymmetry', n => n.quadrupole?.asymmetry, 'asymmetry', 1e-4),
            compare('hyperfine isotropic', n => n.hyperfine?.isotropic, 'isotropic', 0.05),
            compare('hyperfine dipolar', n => n.hyperfine?.dipolar, 'dipolar', 0.02),
            ...(expected.hirshfeld ? [['Hirshfeld', found.charges.hirshfeld, expected.hirshfeld, 2e-3]] : []),
            ...(expected.spin ? [['Hirshfeld spin', found.spin.hirshfeld, expected.spin, 1e-3]] : []),
            ...(expected.potential ? [['potential', await potentialAt(calc, expected.potential.points.flat()), expected.potential.values, 1e-3]] : []),
        ];
    },

    async shieldings(key, expected) {
        const { calc } = await calculate(key);
        const tensors = await magnetic.shieldingTensors(calc, (await magnetic.magneticResponse(calc)).D1s, expected.points);
        return [['tensors', tensors.map(t => t.total), expected.tensors, 0.01]];
    },

    async axial(key, expected) {
        const { calc } = await calculate(key);
        const { vectors } = await nuclearHessian(calc);
        return [['tensors', await axialTensors(calc, vectors), expected.tensors, looser(key) * 5e-5]];
    },

    // exact is with the exact potential on the cavity instead of a fitted one
    async solvent(key, expected) {
        const { calc, energy } = await calculate(key);
        const { dipole } = await properties(calc);
        const gradient = await nuclearGradient(calc);
        const { hess, polarizability } = await nuclearHessian(calc);
        const { states } = await excitedStates(calc, { count: 8, spins: 'both' });
        const compared = [
            ['energy', energy.total, expected.energy, 1e-5],
            ['part of the solvent', energy.solvent, expected.solvent, 1e-6],
            ['energy with exact potential', energy.total, expected.exact.energy, 3e-4],
            ['dipole', dipole, expected.dipole, 3e-4],
            ['gradient', gradient, expected.gradient, 2e-5],
            ['polarizability', polarizability, expected.polarizability, 1e-3],
            ...Object.entries(expected.excited).map(([spin, known]) => ['excitation energies',
                states.filter(s => (s.spin ?? 'both') === spin).slice(0, known.length).map(s => s.energy * units.EV), known.map(s => s[0]), 1e-3]),
        ];
        if (expected.exact.hessian) compared.push(['Hessian with exact potential', hess, expected.exact.hessian, 1e-3]);
        if (expected.shieldings) {
            const tensors = await magnetic.shieldingTensors(calc, (await magnetic.magneticResponse(calc)).D1s, expected.shieldings.points);
            compared.push(['shieldings', tensors.map(t => t.total), expected.shieldings.tensors, 0.01]);
        }
        const solvation = await calc.solvation();
        const alone = await calculate(key.split(' ').slice(0, 3).join(' '));
        compared.push(['solvation energy', solvation, energy.total - alone.energy.total, 1e-6]);
        return compared;
    },

    // The search stops at forces of 3e-4 Eh/bohr, and that is most of these differences. With 1e-6,
    // and steps of 0.05 along the path, its energies are within 3e-5 of the expected ones.
    async reaction(key, expected) {
        const input = inputOf(key);
        const found = await findStationaryPoint(input, 1, () => {});
        const distances = atoms => atoms.map(a => atoms.map(b => Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z) / units.BOHR));
        const errors = [
            ['energy', found.energy.total, expected.energy, 2e-6],
            ['distances', distances(found.atoms), expected.distances, 4e-3],
            ...(expected.frequency ? [['frequency', found.modes[0].frequency, expected.frequency, 10]] : []),
        ];
        if (!expected.sides) return errors;
        const { points, ends } = await reactionPath(input, found, () => {});
        expected.sides.forEach((side, k) => {
            const mine = points.filter(p => (k ? p.s >= 0 : p.s <= 0)).map(p => [Math.abs(p.s), p.energy]).sort((a, b) => a[0] - b[0]);
            errors.push(
                ['minima', ends[k].energy, side.end, 2e-6],
                ['distances', distances(ends[k].atoms), side.distances, 4e-3],
                ['path', side.path.map(([s]) => interpolate(mine, s)), side.path.map(p => p[1]), 5e-4],
            );
        });
        return errors;
    },

    // Which bond orbitals change along a path, in both directions, and that they are the occupied orbitals
    async flow(key) {
        const input = inputOf(key);
        const { points } = await reactionPath(input, await findStationaryPoint(input, 1, () => {}), () => {}, { also: bondOrbitals });
        const [there, back] = [points, [...points].reverse()].map(electronFlow);
        // As in H1·H2 H1·H2→H1·H3, for the spin and the atoms at both ends, in any order
        const nameOf = ({ spin, from, to }, reverse) => `${spin} ${(reverse ? [to, from] : [from, to]).map(o => o.atoms.map(a => a.atom).sort().join('-')).join('>')}`;
        const moving = (flow, reverse) => flow.orbitals.filter(o => o.moves).map(o => nameOf(o, reverse)).sort().join(', ');
        const known = FLOWS[key.split(' ')[0]];
        for (const found of [moving(there), moving(back, true)]) if (!known.includes(found)) throw new Error(`These orbitals change: ${found}, and not ${known.join(' or ')}.`);
        const last = points.length - 1;
        const [{ no: up }, { no: down } = { no: 0 }] = points[0].more.spins;
        const n = there.Cs[0][last].length;
        const densityOf = Cs => Cs.reduce((D, C) => D.map((d, k) => d + C[Math.floor(k / n)] * C[k % n]), new Float64Array(n * n));
        const own = points[last].more.spins.flatMap(({ C, no }) => Array.from({ length: no }, (_, i) => Float64Array.from({ length: n }, (__, k) => C[k * no + i])));
        // The field of an orbital for atoms that are not where the kernels have them
        const box = { center: [0.5, 0.3, 0], half: [5, 5, 5], size: 16 };
        const orbital = there.Cs[0][last];
        const at = k => runSCF({ ...input, atoms: points[k].atoms }, () => {}, {});
        const moved = await evaluateField((await at(0)).calc, { orbital, atoms: points[last].atoms }, box);
        const direct = await evaluateField((await at(last)).calc, { orbital }, box);
        return [
            ['orbitals', there.orbitals.length, up + down, 0],
            ['length', Number(points.every((p, k) => !k || p.s > points[k - 1].s)), 1, 0],
            ['density', densityOf(there.Cs.map(C => C[last])), densityOf(own), 1e-9],
            ['field', Array.from(moved), Array.from(direct), 1e-6],
        ];
    },

    async interaction(key, expected, program) {
        const input = inputOf(key);
        const result = await calculate(key);
        result.properties = await properties(result.calc);
        const parts = findParts(result, input.charge);
        const found = await interactionEnergy(input, result, parts);
        const more = looser(key, program);
        const sum = values => values.reduce((a, b) => a + b, 0);
        return [
            ['molecules', parts.map(p => [p.atoms, p.charge, p.multiplicity]), expected.parts, 0],
            ['energies alone', found.parts.map(p => p.alone), expected.alone, more * 1e-5],
            ['energies inside', found.parts.map(p => p.inside), expected.inside, more * 1e-5],
            ['corrected', found.energy, expected.energy - sum(expected.inside), more * 5e-6],
            ['uncorrected', found.uncorrected, expected.energy - sum(expected.alone), more * 5e-6],
        ];
    },

    // The free atoms of the app are fitted, and not converged as far
    async bonding(key, expected) {
        const { calc } = await calculate(key);
        const { charges, spins, powers, orbitals, Cs } = bonding(calc);
        const { basis: { n }, S, D } = calc;
        // Localized orbitals must stay as they are if they are localized again
        const { ranges, spins: found } = bondOrbitals(calc);
        const changes = found.filter(({ no }) => no).map(({ c, no }) => {
            const [once, others] = [c.slice(), new Float64Array(no)];
            if (!localize(once, no, ranges, others)) return 1;
            const more = once.slice();
            return localize(more, no, ranges, others) ? Math.max(...more.map((x, k) => Math.abs(x - once[k]))) : 1;
        });
        const again = Cs.map((C, s) => density(C, n, orbitals[s].length)).reduce((a, b) => a.map((x, i) => x + b[i]));
        return [
            ['charges', charges, expected.charges, 1e-4],
            ['spins', spins, expected.spins, 1e-4],
            ['localization', powers, expected.powers, 1e-4],
            ['localized again', changes, changes.map(() => 0), 1e-9],
            ['electrons', (Cs.length === 1 ? 2 : 1) * dot(again, S), dot(D, S), 1e-9],
        ];
    },

    async couplings(key, expected) {
        const { calc } = await calculate(key);
        const found = await reducedCouplings(calc);
        const mean = M => (M[0][0] + M[1][1] + M[2][2]) / 3;
        const known = name => found.map(({ atoms: [i, j] }) => mean(expected[name][expected.pairs.findIndex(([K, L]) => K === j && L === i)]));
        return [
            ['pairs', found.length, expected.pairs.length, 0],
            // The grid of the app is coarser close to the nuclei, which matters for the kinetic energy density
            ['spin', found.map(({ parts }) => parts.fc + parts.sd), known('spin'), looser(key) * 1e-3],
            ['paramagnetic', found.map(({ parts }) => parts.pso), known('orbit'), 2e-4],
            ['diamagnetic', found.map(({ parts }) => parts.dso), known('diamagnetic'), 1e-4],
        ];
    },

    async gshift(key, expected) {
        const { calc } = await calculate(key);
        const { g } = await magnetic.magneticProperties(calc);
        return [['g-tensor', g.map(x => x - units.G_ELECTRON), expected.shift, 1e-5]];
    },

    // key: 'molecule method'
    async dispersion(key, expected) {
        const [name, method] = key.split(' ');
        const atoms = atomsOf(name);
        await loadKernels();
        const found = await dispersion(makeAtoms(atoms, Object.fromEntries(atoms.map(a => [a.symbol, {}]))), METHODS[method], true);
        // Psi4 has the constants of ωB97X-D with fewer digits
        return Object.keys(expected).map(k => [k, found[k], expected[k], method === 'wb97x-d' ? 1e-7 : 1e-10]);
    },

    // Without a reference: what follows from the coordinates
    // A calculation that stops at some points, and goes on with what is on disk
    async restart(key) {
        const [name, tasks, numbers] = RESTARTS[key];
        const { charge = 0, multiplicity = 1 } = molecules[name];
        const input = { atoms: atomsOf(name), charge, multiplicity, method: 'pbe0', basis: 'def2-svp', dispersion: false, solvent: null, grid: 'coarse', guess: 'sap', along: null, ...tasks };
        if (tasks.average) input.conformers = [0, 0.05].map((d, k) => ({ k, ways: 1, known: null, atoms: input.atoms.map((a, i) => ({ ...a, x: a.x + (i ? 0 : d) })) }));
        const run = async disk => {
            let iterations = 0;
            useDisk(disk, { soon: 0, every: 0 });
            await openJournal(input, null);
            const { result } = await (tasks.average ? averageConformers : runAll)(input, kind => { iterations += kind === 'iteration' ? 1 : 0; });
            await closeJournal(true);
            return { iterations, energy: result.energy.total, ...numbers(result) };
        };
        const states = [];                      // of the disk, after each change
        const disk = makeDisk();
        const whole = await run({ ...disk, change: async changes => {
            await disk.change(changes);
            states.push(disk.copy());
        } });
        states.pop();                           // the end leaves nothing
        const out = [];
        for (const part of [0.05, 0.25, 0.5, 0.75, 0.95, 1]) {
            const again = await run(states[Math.min(Math.floor(part * states.length), states.length - 1)]);
            const { iterations, ...found } = again;
            for (const [quantity, value] of Object.entries(found)) out.push([quantity, value, whole[quantity], RESTART_LIMITS[quantity]]);
            // The first few may come again
            out.push(['iterations again', Math.max(0, iterations - (part < 1 ? whole.iterations + 2 : whole.iterations / 2)), 0, 0]);
        }
        return [...out, ['left on disk', (await listSaved()).length, 0, 0]];
    },

    // The files with the results: each number of the JSON file has a unit or needs none, and is the one of the
    // calculation, and the text has all sections and nothing unreadable
    async results(key) {
        const [name] = key.split(' ');
        const { charge = 0, multiplicity = 1 } = molecules[name];
        const input = { atoms: atomsOf(name), charge, multiplicity, method: 'b3lyp', basis: 'def2-svp', dispersion: true, solvent: 'water', grid: 'coarse', guess: 'sap', along: null,
            vibrations: true, raman: true, magnetic: true, couplings: multiplicity === 1, excited: { count: 2, spins: 'both', tamm: false, edge: null } };
        const { result } = await runAll(input, () => {});
        const more = { conditions: { temperature: 298.15, pressure: 1, symmetry: 2 }, date: new Date() };
        const file = JSON.parse(resultsJson(input, result, more));
        const text = report(collectResults(input, result, more), { formula: name, level: 'ωB97X-D in water' });
        const [orbitals] = text.split('Orbital energies').slice(-1);
        const wrong = [/[^\n -~]/, /undefined|NaN|Infinity|\[object/, /Failed/].filter(sign => sign.test(text)).length
            + ['Energy (Eh)', 'Vibrations', 'Thermochemistry', 'Excited states', charge || multiplicity > 1 ? 'Hyperfine couplings (MHz)' : 'NMR', file.energy.toFixed(8)].filter(part => !text.includes(part)).length
            + (Number(orbitals.match(/^ *(\d+) .* HOMO$/m)[1]) === result.orbitals.at(-1).no ? 0 : 1);
        const { units: named, version, ...content } = file;
        let missing = 0;
        const visit = (value, names) => {
            if (typeof value === 'number' && !names.some(n => named[n] || PURE.has(n))) missing++;
            else if (value && typeof value === 'object') for (const [n, inner] of Object.entries(value)) visit(inner, Array.isArray(value) ? names : [...names, n]);
        };
        visit(content, []);
        const failed = ['vibrations', 'excitedStates', 'magnetic', 'thermochemistry'].filter(n => !file[n] || file[n].error).length;
        return [
            ['mistakes in the text', wrong, 0, 0],
            ['without a unit', missing, 0, 0], ['failed', failed, 0, 0],
            ['parts of the energy', Object.values(file.energyParts).reduce((a, b) => a + b), file.energy, 1e-9],
            ['energy', file.energy, result.energy.total, 0],
            ['wavenumbers', file.vibrations.modes.map(m => m.wavenumber), result.vibrations.modes.map(m => m.frequency), 0],
            ['electronvolts', file.excitedStates.states.map(s => s.energyEv), result.excited.states.map(s => s.energy * units.EV), 1e-9],
        ];
    },

    async tight_binding(key, expected) {
        const [name, method, solvent = null] = key.split(' ');
        const { charge = 0, multiplicity = 1 } = molecules[name];
        const atoms = atomsOf(name);
        startXtb(await loadXtb());
        const x = flat(atoms);
        const work = (method === 'gfn2' ? openGfn2 : openGfnff)({ numbers: atoms.map(a => ELEMENTS.indexOf(a.symbol) + 1), charge, unpaired: multiplicity - 1, solvent }, x);
        const { energy, gradient } = work.energy(x);
        const out = [['energy', energy, expected.energy, 1e-9], ['gradient', gradient, expected.gradient, 1e-9]];
        if (method === 'gfnff') {
            // The second derivatives along some direction, against differences of the gradient
            const along = x.map((_, i) => Math.sin(3 * i + 1));
            const H = work.hessian(x);
            const [before, after] = [-1, 1].map(s => work.energy(x.map((v, i) => v + s * 1e-4 * along[i])).gradient);
            out.push(['hessian', along.map((_, i) => dot(H.subarray(i * x.length, (i + 1) * x.length), along)), before.map((g, i) => (after[i] - g) / 2e-4), 1e-6]);
        }
        work.close();
        return out;
    },

    async conformers(name) {
        const [known, ways] = { butane: [2, [1, 2]], methylcyclohexane: [4, [1, 1, 2, 2]], alanine: [null, null] }[name];
        const input = { atoms: atomsOf(name), charge: 0, multiplicity: 1, solvent: null };
        const found = await searchConformers(input, () => {});
        const { list } = found;
        const energies = list.map(c => (c.energy - list[0].energy) * units.KJ);
        // From another shape, there are the same ones
        const again = await searchConformers({ ...input, atoms: list.at(-1).atoms }, () => {});
        const senses = atoms => {
            const plain = new Flexible(atoms, new Float64Array(atoms.length ** 2).fill(1));
            return plain.centers.map(c => c.sign);
        };
        const out = [
            ['complete', Number(found.complete), 1, 0],
            ['same from another start', again.list.slice(0, 5).map(c => (c.energy - list[0].energy) * units.KJ), energies.slice(0, 5), 0.05],
            ['configuration', list.map(c => senses(c.atoms)), list.map(() => senses(input.atoms)), 0],
            ['shares', populations(list, 298.15).reduce((a, b) => a + b, 0), 1, 1e-12],
        ];
        if (known) out.push(['number', list.length, known, 0], ['ways', list.map(c => c.ways), ways, 1e-9]);
        if (name === 'butane') {
            // The central bond, and the energies with another method
            const turned = list.map(({ atoms }) => Math.abs(structure.findDihedrals(atoms, structure.findBonds(atoms)).find(d => d.slice(0, 4).every(i => atoms[i].symbol === 'C'))[4]));
            out.push(['dihedral', turned, [180, 65], 5]);
            const other = { ...input, method: 'hf', dispersion: false, basis: 'def2-svp', grid: 'coarse', guess: 'sap', conformers: [...list].reverse() };
            const { result } = await compareConformers(other, () => {});
            const expected = [];
            for (const { atoms } of other.conformers) expected.push((await runSCF({ ...other, atoms }, () => {}, { tolerance: 1e-7 })).energy.total);
            out.push(['compared', result.conformers, expected, 1e-6]);
            out.push(['lowest compared', result.energy.total, Math.min(...result.conformers), 1e-6]);
        }
        return out;
    },

    // Which atoms are the same on average
    async exchange(name) {
        // The numbers of atoms that trade places, and if the molecule can turn into its mirror image
        const [classes, mirrored] = {
            butane: [[2, 2, 4, 6], true], methylcyclohexane: [[1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 3], true], alanine: [[1, 1, 1, 1, 1, 1, 1, 1, 2, 3], false],
        }[name];
        const atoms = atomsOf(name);
        const n = atoms.length;
        startXtb(await loadXtb());
        const work = openGfn2({ numbers: atoms.map(a => ELEMENTS.indexOf(a.symbol) + 1), charge: 0, unpaired: 0, solvent: null }, flat(atoms));
        const flexible = new Flexible(atoms, work.bondOrders(flat(atoms)));
        work.close();
        const exchange = findExchange(flexible);
        const values = atoms.map((_, i) => Math.sin(i + 1));
        const averages = averageAtoms(values, exchange);
        const counts = new Map();
        for (const v of averages) counts.set(v.toFixed(9), (counts.get(v.toFixed(9)) ?? 0) + 1);
        // The mean over all permutations of a random walk through them, for the pairs
        const rows = atoms.map((_, i) => atoms.map((__, j) => Math.cos(3 * i * j + i + j)));
        const found = averagePairs(rows, exchange);
        const kept = exchange.swaps.map(swap => Math.max(...found.flatMap((row, i) => row.map((v, j) => Math.abs(v - found[swap[i]][swap[j]])))));
        // A molecule with its atoms renamed by any of them is the same one or its mirror image
        const same = exchange.swaps.map(swap => {
            const x = flat(swap.map(i => atoms[i]));
            return Number(flexible.isSame(x) || flexible.isSame(x.map((v, q) => (q % 3 ? v : -v))));
        });
        return [
            ['numbers', [...counts.values()].sort((a, b) => a - b), classes, 0], ['mirrored', Number(exchange.mirrored), Number(mirrored), 0],
            ['mean', averages.reduce((a, b) => a + b, 0), values.reduce((a, b) => a + b, 0), 1e-12], ['pairs', Math.max(0, ...kept), 0, 1e-12], ['isomer', same, same.map(() => 1), 0],
        ];
    },

    async average(key) {
        const input = { ...inputOf(key), grid: 'coarse', guess: 'sap', excited: null, optimize: false };
        const { list, orders } = await searchConformers(input, () => {});
        const n = input.atoms.length;
        const average = { orders: structure.findBonds(input.atoms).map(([i, j]) => [i, j, orders[i * n + j]]), optimize: true };
        // The second one twice, so that it has to notice
        const three = [...list, list[1]].map((c, k) => ({ ...c, k, known: null }));
        const { result } = await averageConformers({ ...input, conformers: three, average, vibrations: true, magnetic: true }, () => {});
        const { members, merged, lost, mirrored } = result.average;
        const out = [
            ['numbers', members.map(m => m.k), [1, 0], 0], ['merged', merged, [[2, 1]], 0], ['lost', lost.length, 0, 0], ['mirrored', Number(mirrored), 1, 0],
        ];
        for (const { atoms, energy, modes, shieldings } of members) {
            // The same without the others, with the mean of each kind of atom by hand
            const { result: alone } = await runAll({ ...input, atoms, vibrations: true, magnetic: true }, () => {});
            const mean = [[0, 3], [1, 2], [4, 5, 6, 11, 12, 13], [7, 8, 9, 10]];
            const expected = [];
            for (const some of mean) for (const i of some) expected[i] = some.reduce((sum, j) => sum + alone.magnetic.shieldings[j].isotropic, 0) / some.length;
            out.push(['energy', energy, alone.energy.total, 1e-8], ['shieldings', shieldings, expected, 1e-4], ['frequencies', modes.map(m => m.frequency), alone.vibrations.modes.map(m => m.frequency), 0.02]);
            // Without low frequencies, the Gibbs energy is the usual one
            const high = modes.filter(m => m.frequency > 100);
            out.push(['Gibbs energy', gibbsOf({ atoms, energy, modes: high }, 1, 350), energy + vibration.thermochemistry(atoms, high.map(m => m.frequency), 1, { temperature: 350, pressure: 101325 }).gibbs, 1e-10]);
        }
        const [gauche, anti] = members;
        const shares = T => populations(members, T);
        const ratio = T => 2 * Math.exp(-(gauche.energy - anti.energy) * units.KJ * 1000 / (8.314462618 * T));
        for (const T of [200, 298.15, 600]) out.push([`shares at ${T} K`, shares(T), [ratio(T) / (1 + ratio(T)), 1 / (1 + ratio(T))], 1e-7]);
        return out;
    },

    async structure() {
        const atoms = atomsOf('h2o2');
        const [[, , , , angle]] = structure.findDihedrals(atoms, structure.findBonds(atoms));
        const hexagon = Array.from({ length: 6 }, (_, k) => ({ symbol: 'C', x: 1.4 * Math.cos(k * Math.PI / 3), y: 1.4 * Math.sin(k * Math.PI / 3), z: 0 }));
        // Where a PDF file says that its objects are, and how long the drawing is
        const file = pdf([{ text: 'Δε (10⁻³ L)', x: 9, y: 9, size: 12, fill: [0, 0, 0] }, { circle: [5, 5, 2], fill: [1, 0, 0] }, { points: [[0, 0], [9, 9]], stroke: [0, 0, 1], dash: [2, 1] }], { width: 90, height: 60, title: 'C₂' });
        const table = Number(file.match(/startxref\n(\d+)/)[1]);
        const starts = Array.from(file.slice(table).matchAll(/^(\d{10}) 00000 n $/gm), m => Number(m[1]));
        const [, length, stream] = file.match(/Length (\d+) >>\nstream\n([^]*)\nendstream/);
        return [
            ['pdf table', [file.startsWith('xref', table), ...starts.map((at, k) => file.startsWith(`${k + 1} 0 obj`, at))].map(Number), new Array(9).fill(1), 0],
            ['pdf drawing', [Number(length), Math.max(...Array.from(file, c => c.charCodeAt(0))) < 128 ? 1 : 0], [stream.length, 1], 0],
            ['dihedral', angle, 2 * Math.atan2(0.8, 0.45) * 180 / Math.PI, 1e-9],
            ['rings', structure.findRings(hexagon, structure.findBonds(hexagon)), [[0, 1, 2, 3, 4, 5]], 0],
            ['rotations', ['h2o2', 'ch3cl', 'nh4+', 'o2'].map(name => structure.symmetryNumber(atomsOf(name))), [2, 3, 12, 2], 0],
            ['chiral', ['h2o2', 'ch3cl', 'nh4+', 'o2', 'ch4-dimer'].map(name => Number(structure.isChiral(atomsOf(name)))), [1, 0, 0, 0, 0], 0],
            ['molecules', ['h2o2', 'ch4-dimer'].map(name => structure.findMolecules(atomsOf(name)).map(atoms => atoms.length)), [[4], [5, 5]], 0],
            ['functions', await Promise.all(['def2-svp', 'def2-tzvpd', 'cc-pvtz'].map(async set => countFunctions(await loadSet(set), atomsOf('ch3cl')))), [47, 110, 106], 0],
            ['missing element', Number(missingFrom(await loadSet('cc-pvtz'), atomsOf('hi')) === 'I'), 1, 0],
            // Two coupled spins, 10 Hz apart with J = 8 Hz: ½ (±√(10² + 8²) ± 8), and three of which two are the same
            ['two spins', spinLines([0, 10], [[0, 8], [8, 0]]).flatMap(({ at, weight }) => [at - 5, weight]),
                [[-1, -1], [-1, 1], [1, -1], [1, 1]].flatMap(([a, b]) => [(a * Math.hypot(10, 8) + b * 8) / 2, (1 - a * b * 8 / Math.hypot(10, 8)) / 2]), 1e-9],
            ['triplet and doublet', spinLines([0, 0, 1e5], [[0, 12, 7], [12, 0, 7], [7, 7, 0]]).flatMap(({ at, weight }) => [at, weight]),
                [-3.5, 1, 3.5, 1, 1e5 - 7, 0.25, 1e5, 0.5, 1e5 + 7, 0.25], 1e-2],
            // For 80 kJ/mol and 1000i cm⁻¹ at 298.15 K
            ['logarithm of the rate', Math.log(vibration.rateConstant(80 / units.KJ, -1000, 298.15)), Math.log(0.1181410420), 1e-7],
        ];
    },
};

// Value at x of the cubic through the four closest of some points [x, y]
function interpolate(points, x) {
    const near = [...points].sort((a, b) => Math.abs(a[0] - x) - Math.abs(b[0] - x)).slice(0, 4);
    return near.reduce((sum, [a, y]) => sum + near.reduce((product, [b]) => (a === b ? product : product * (x - b) / (a - b)), y), 0);
}

// Oscillator strengths, added up for states of the same energy, whose own ones are not
// defined. The last energy is left out, because more states may follow.
function strengths(states) {
    const groups = [];
    for (const [energy, strength] of states) {
        const last = groups.at(-1);
        if (last && energy - last.energy < 1e-3) last.strength += strength;
        else groups.push({ energy, strength });
    }
    return groups.slice(0, -1).map(g => g.strength);
}

process.on('message', async name => {
    const [kind, ...key] = name.split(' ').slice(0, -2);
    const program = name.split(' ').at(-2);
    try {
        if (!references.has(program)) references.set(program, ['structure', 'results', 'restart', 'flow', 'conformers', 'exchange', 'average'].includes(kind) ? {} : read(`references/${program}.json`));
        const compared = await kinds[kind](key.join(' '), references.get(program)[kind]?.[key.join(' ')], program);
        process.send({ errors: compared.map(([quantity, found, expected, limit]) => ({ quantity, error: difference(found, expected), limit })) });
    } catch (err) {
        process.send({ failed: err.message });
    }
});
