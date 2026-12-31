// Text files for other programs: input for Psi4 and PySCF, and orbitals and fields to plot.

import { ELEMENTS } from './elements.js';
import { Failure } from './errors.js';
import { METHODS } from './functionals.js';
import { FITTING, contractionOf } from './basis.js';
import { settings } from './settings.js';
import { SOLVENTS } from './solvents.js';
import { BOHR } from './units.js';

// What PySCF calls the methods, where its name is another one
const PYSCF = { 'cam-b3lyp': 'camb3lyp', 'wb97x-d': 'hyb_gga_xc_wb97x_d', 'wb97x-v': 'wb97x_v', 'wb97m-v': 'wb97m_v' };
const from = () => `Made by ${settings.program}`;

const write = (x, decimals, width) => x.toFixed(decimals).padStart(width);
const lineOf = ({ symbol, x, y, z }) => `${symbol.padEnd(2)} ${[x, y, z].map(v => write(v, 8, 14)).join(' ')}`;
const indent = (lines, by = 4) => lines.map(line => ' '.repeat(by) + line);
const join = lines => `${lines.flat(Infinity).join('\n')}\n`;

// Input files. input: as in runSCF, with atoms in Å; wants: { vibrations, excited }, true or false, and the options
// of excitedStates or null. The programs have other grids, so energies of DFT differ a little.

export function psi4Input({ atoms, charge, multiplicity, method, dispersion, basis, solvent }, { vibrations = false, excited = null } = {}) {
    const open = multiplicity > 1;
    const { terms } = METHODS[method];
    const full = dispersion ? `${method}-d3bj2b` : method;
    const states = excited && !excited.edge;
    const spins = { singlet: 'none', triplet: 'only', both: 'also' };
    return join([
        `# ${from()}. Run it with: psi4 input.dat`, '',
        'memory 4 GB', '',
        'molecule {', indent([`${charge} ${multiplicity}`, ...atoms.map(lineOf), 'units angstrom', 'no_com', 'no_reorient', ...(states ? ['symmetry c1'] : [])]), '}', '',
        'set {', indent([
            `basis ${basis}`, 'scf_type df', `df_basis_scf ${FITTING}`, `reference ${terms ? (open ? 'uks' : 'rks') : open ? 'uhf' : 'rhf'}`,
            'e_convergence 1e-8', 'd_convergence 1e-8',
            ...(solvent ? ['pcm true', 'pcm_scf_type total'] : []),
            ...(states ? ['save_jk true', `tdscf_states ${excited.count}`, `tdscf_tda ${Boolean(excited.tamm)}`, ...(open ? [] : [`tdscf_triplets ${spins[excited.spins]}`])] : []),
        ]), '}', '',
        ...(solvent ? [`# ${SOLVENTS[solvent].name}, with another cavity than in the app`, 'pcm = {', indent([
            'Units = Angstrom', 'Medium {', '    SolverType = CPCM', '    Solvent = Explicit', '    ProbeRadius = 1.4', '    Green<inside> { Type = Vacuum }',
            '    Green<outside> { Type = UniformDielectric', `                     Eps = ${SOLVENTS[solvent].epsilon}`, `                     EpsDyn = ${SOLVENTS[solvent].optical.toFixed(4)} }`, '}',
            'Cavity { RadiiSet = Bondi', '         Type = GePol', '         Scaling = True', '         Area = 0.3 }',
        ]), '}', ''] : []),
        ...(dispersion ? ['# The dispersion correction needs the program s-dftd3 or dftd3'] : []),
        states ? `energy('td-${full}')` : `energy('${full}')`,
        ...(vibrations ? [`frequency('${full}')`] : []),
        ...(excited?.edge ? ['# This has no X-ray absorption'] : []),
    ]);
}

export function pyscfInput({ atoms, charge, multiplicity, method, dispersion, basis, solvent }, { vibrations = false, excited = null } = {}) {
    const open = multiplicity > 1;
    const { terms, d2, vv10 } = METHODS[method];
    // Basis sets that come with core potentials, for the heavier elements
    const potentials = basis.startsWith('def2') && atoms.some(a => ELEMENTS.indexOf(a.symbol) + 1 > 36);
    const states = excited && !excited.edge;
    const spins = { singlet: [true], triplet: [false], both: [true, false] };
    return join([
        `# ${from()}. Run it with: python input.py`,
        `from pyscf import ${terms ? 'dft' : 'scf'}, gto`, '',
        "mol = gto.M(atom='''", ...atoms.map(lineOf), `''', charge=${charge}, spin=${multiplicity - 1}, basis='${basis}'${potentials ? `, ecp='${basis}'` : ''}, verbose=4)`, '',
        `mf = ${terms ? `dft.${open ? 'U' : 'R'}KS(mol, xc='${PYSCF[method] ?? method}')` : `scf.${open ? 'U' : 'R'}HF(mol)`}`,
        ...(vv10 ? ["mf.nlc = 'vv10'"] : []),
        ...(d2 ? ['# PySCF does not add the dispersion energy (D2) of this method'] : []),
        ...(dispersion ? ["mf.disp = 'd3bj'       # needs pyscf-dispersion"] : []),
        `mf = mf.density_fit(auxbasis='${FITTING}')`,
        ...(solvent ? [`mf = mf.PCM()             # ${SOLVENTS[solvent].name}`, "mf.with_solvent.method = 'C-PCM'", `mf.with_solvent.eps = ${SOLVENTS[solvent].epsilon}`] : []),
        'mf.kernel()', 'mf.analyze()',
        ...(vibrations ? ['', 'from pyscf.hessian import thermo', 'modes = thermo.harmonic_analysis(mol, mf.Hessian().kernel())', "print('Frequencies (1/cm):', modes['freq_wavenumber'])"] : []),
        ...(states ? ['', (open ? [null] : spins[excited.spins]).map(singlet => [
            `td = mf.${excited.tamm ? 'TDA' : terms ? 'TDDFT' : 'TDHF'}()`, ...(singlet === null ? [] : [`td.singlet = ${singlet ? 'True' : 'False'}`]), `td.nstates = ${excited.count}`, 'td.kernel()', 'td.analyze()',
        ])] : []),
        ...(excited?.edge ? ['', '# This has no X-ray absorption'] : []),
    ]);
}

// Molden file. calc: from the result of runSCF; orbitals: for each spin { C, m, no } with energies eps, or null for those
// of the calculation
export function molden({ atoms, basis: { groups }, set, orbitals: canonical, Os }, orbitals = null) {
    const letters = ['s', 'p', 'd', 'f', 'g'];
    if (groups.some(({ l }) => l >= letters.length)) throw new Failure('not-possible', 'Molden files have no basis functions beyond g, and this basis set has some.');
    // Within a shell the app has p functions as z, x, y, and the file as x, y, z
    const order = groups.flatMap(({ l, coefs, start }) => coefs.flatMap((_, c) => Array.from({ length: 2 * l + 1 }, (__, m) => start + c * (2 * l + 1) + (l === 1 ? (m + 1) % 3 : m))));
    const sets = orbitals ?? canonical.map(({ C, eps, m }, s) => ({ C, eps, m, no: Os[s].no }));
    const number = x => x.toExponential(10).padStart(18);
    return join([
        '[Molden Format]', '[Title]', ` ${from()}`,
        '[Atoms] AU', atoms.map((a, i) => `${a.symbol.padEnd(2)} ${i + 1} ${a.Z} ${[a.x, a.y, a.z].map(v => write(v, 10, 17)).join(' ')}`),
        ...(atoms.some(a => a.charge !== a.Z) ? ['[Core]', atoms.flatMap((a, i) => (a.charge === a.Z ? [] : [`${i + 1} : ${a.Z - a.charge}`]))] : []),
        '[GTO]', atoms.map((a, i) => [
            `${i + 1} 0`,
            // In the order of the functions of the app: by l, and then as in the basis set
            groups.filter(g => g.atom === i).map(({ l }) => set[a.symbol].shells.filter(shell => shell[0] === l).map(shell => [
                `${letters[l]} ${shell[1].length} 1.00`, contractionOf(shell).map((c, k) => `${number(shell[1][k])} ${number(c)}`),
            ])), '',
        ]),
        '[5D]', '[7F]', '[9G]',
        '[MO]', sets.map(({ C, eps, m, no }, s) => Array.from({ length: m }, (_, k) => [
            ` Sym= ${k + 1}a`, ` Ene= ${eps[k].toFixed(10)}`, ` Spin= ${s ? 'Beta' : 'Alpha'}`, ` Occup= ${(k < no ? 3 - sets.length : 0).toFixed(6)}`,
            order.map((i, q) => `${String(q + 1).padStart(5)} ${number(C[i * m + k])}`),
        ])),
    ]);
}

// Gaussian cube file of values at size³ points, x fastest, in the box of evaluateField. atoms in Å
export function cube(atoms, values, { center, half, size }, title) {
    const step = half.map(h => 2 * h / size);
    const row = (count, vector) => `${String(count).padStart(5)} ${vector.map(v => write(v, 6, 12)).join(' ')}`;
    const lines = [title, `${from()}, in atomic units`, row(atoms.length, center.map((c, q) => c - half[q])),
        ...step.map((h, q) => row(size, [0, 1, 2].map(k => (k === q ? h : 0)))),
        ...atoms.map(a => {
            const Z = ELEMENTS.indexOf(a.symbol) + 1;
            return `${String(Z).padStart(5)} ${[Z, a.x / BOHR, a.y / BOHR, a.z / BOHR].map(v => write(v, 6, 12)).join(' ')}`;
        })];
    for (let i = 0; i < size; i++) for (let j = 0; j < size; j++) {
        for (let k = 0; k < size; k += 6) {
            lines.push(Array.from({ length: Math.min(6, size - k) }, (_, q) => values[i + size * (j + size * (k + q))].toExponential(5).padStart(13)).join(''));
        }
    }
    return join(lines);
}

// Columns of numbers with a name for each. rows: lists of numbers or text
export const csv = (names, rows) => join([names, ...rows].map(row => row.map(v => {
    const text = typeof v === 'number' ? String(+v.toPrecision(8)) : String(v ?? '');
    return /[",\n]/.test(text) ? `"${text.replaceAll('"', '""')}"` : text;
}).join(',')));

// Several geometries { atoms, about } in one xyz file, in Å
export const manyXyz = list => list.map(({ atoms, about }) => `${atoms.length}\n${about}\n${atoms.map(a => `${a.symbol.padEnd(2)} ${[a.x, a.y, a.z].map(v => v.toFixed(6).padStart(12)).join(' ')}`).join('\n')}\n`).join('');
