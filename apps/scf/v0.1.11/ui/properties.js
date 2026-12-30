// What comes with every calculation: energies, structure, charges, moments and orbitals.

import { $, center, el, fixed, percent, pickList, signed, superscript } from './dom.js';
import { atomName, atomNames, bondName, electronvolts, formulaOf, hybridName, keyOf, orbitalName } from './names.js';
import { EV, KJ, METHODS, findAngles, findDihedrals, massOf, momentsOfInertia, rotationalConstants, symmetryNumber } from '../engine/index.js';

const KINDS = ['bond', 'lone', 'core'];         // of bond orbitals, in the order of their list

// How much exact exchange there is, at short and at long distances if that differs
const share = ({ exx, long }) => (long ? `${Math.round(100 * exx)}–${percent(exx + long)}` : percent(exx));

// Highest occupied and lowest empty orbital of either spin, in Eh, or null if none; and which these are, in words if the
// spins have orbitals of their own
export function frontierOf({ orbitals }) {
    const homos = orbitals.map(({ eps, no }) => (no ? eps[no - 1] : -Infinity));
    const lumos = orbitals.map(({ eps, no }) => eps[no] ?? Infinity);
    const [homo, lumo] = [Math.max(...homos), Math.min(...lumos)];
    const which = (spin, above) => (orbitals.length > 1 ? ` (${'αβ'[spin]}, orbital ${orbitals[spin].no + above})` : '');
    return {
        homo, lumo: Number.isFinite(lumo) ? lumo : null, gap: Number.isFinite(lumo) ? `${electronvolts(lumo - homo)} eV` : null,
        whichHomo: which(homos.indexOf(homo), 0), whichLumo: which(lumos.indexOf(lumo), 1),
    };
}

function showEnergy({ result, input }, fillTable) {
    const { energy, solvation } = result;
    const method = METHODS[input.method];
    fillTable('energies', [
        ['Total energy', `${fixed(energy.total, 6)} Eh`, { strong: true }],
        ['', `${fixed(energy.total * EV, 3)} eV`],
        ['Its parts, in Eh', '', { heading: true }],
        ['Nuclear repulsion', fixed(energy.nuclear, 6)],
        ['Kinetic', fixed(energy.kinetic, 6)],
        ['Electron–nucleus attraction', fixed(energy.attraction, 6)],
        ['Electron–electron Coulomb', fixed(energy.coulomb, 6)],
        ...(method.exx ? [[method.terms ? `Exact exchange (${share(method)})` : 'Exchange', fixed(energy.exchange, 6)]] : []),
        ...(method.terms ? [['Exchange–correlation functional', fixed(energy.xc, 6)]] : []),
        ...(method.vv10 ? [['Nonlocal correlation (VV10)', fixed(energy.nonlocal, 6)]] : []),
        ...(energy.dispersion !== undefined ? [[`Dispersion correction ${method.d2 ? 'of the method' : 'D3(BJ)'}`, fixed(energy.dispersion, 6)]] : []),
        ...(energy.solvent !== undefined ? [['Polarization of the solvent', fixed(energy.solvent, 6)]] : []),
        ...(solvation !== undefined ? [['Solvation energy', solvation.error ? 'Not converged' : `${fixed(solvation * KJ, 1)} kJ/mol`]] : []),
        // The inner electrons are missing from the energies with core potentials, and the virial
        // theorem is for a molecule on its own
        ...(result.core || energy.solvent !== undefined ? [] : [['Virial ratio −V/T', fixed(1 - (energy.total - (energy.dispersion ?? 0)) / energy.kinetic, 4)]]),
    ]);
}

function showStructure({ atoms, bonds }, fillTable) {
    const list = (id, some, digits, unit) => fillTable(id, some.map(row => {
        const [on, value] = [row.slice(0, -1), row.at(-1)];
        return [atomNames(atoms, on), `${fixed(value, digits)}${unit}`, { atoms: on }];
    }), 'None');
    list('bonds', bonds, 3, '');
    list('angles', findAngles(atoms, bonds), 1, '°');
    list('dihedrals', findDihedrals(atoms, bonds), 1, '°');
    const constants = rotationalConstants(atoms);
    fillTable('rotation', [
        ['Formula', formulaOf(atoms)],
        ['Mass', `${fixed(atoms.reduce((sum, a) => sum + massOf(a.symbol), 0), 3)} u`],
        ...(atoms.length < 2 ? [] : [
            // The two constants of a linear molecule are the same
            ...(constants.length === 3 ? constants : constants.slice(0, 1)).map((c, k, { length }) => [`Constant ${length === 3 ? 'ABC'[k] : 'B'}`, `${fixed(c, 3)} GHz`]),
            ...momentsOfInertia(atoms).map((I, k) => [`Moment of inertia ${k + 1}`, `${fixed(I, 3)} u Å²`]),
            ['Symmetry number', symmetryNumber(atoms)],
        ]),
    ]);
}

function showAtoms({ result: { bonding, properties }, atoms }, fillTable) {
    const { charges: { mulliken, lowdin, hirshfeld, potential }, spin, bonds } = properties;
    const eachAtom = (id, valuesOf) => fillTable(id, atoms.map((_, i) => [atomName(atoms, i), valuesOf(i), { atoms: [i] }]));
    eachAtom('charges', i => [
        ...[mulliken, lowdin, hirshfeld].map(q => signed(q[i], 3)), potential ? signed(potential[i], 2) : '–', bonding ? signed(bonding.charges[i], 3) : '–',
    ]);
    fillTable('orders', bonds.map(([i, j, ...orders]) => [atomNames(atoms, [i, j]), orders.map(x => fixed(x, 2)), { atoms: [i, j] }]), 'None');
    $('spins-panel').hidden = !spin;
    if (spin) eachAtom('spin-populations', i => [spin.mulliken, spin.hirshfeld, ...(bonding ? [bonding.spins] : [])].map(x => signed(x[i], 3)));
    eachAtom('nuclei', i => {
        const nucleus = properties.nuclei[i];
        if (!nucleus) return ['–', '–', '–', '–'];
        const { density, potential: v, quadrupole: q } = nucleus;
        return [
            fixed(density, 3), fixed(v, 4), q ? `${superscript(q.mass)}${atoms[i].symbol}: ${fixed(q.coupling, 3)}` : '–',
            q && q.asymmetry !== null ? fixed(q.asymmetry, 3) : '–',
        ];
    });
}

function showElectronic({ result, input, atoms }, fillTable) {
    const { dipole, quadrupole, extent, s2 } = result.properties;
    const { homo, lumo, gap, whichHomo, whichLumo } = frontierOf(result);
    const chi = -(homo + lumo) / 2;
    const some = (values, digits) => values.map(v => fixed(v, digits)).join(', ');
    fillTable('frontier', [
        [`HOMO energy${whichHomo}`, `${electronvolts(homo)} eV`],
        ...(gap ? [[`LUMO energy${whichLumo}`, `${electronvolts(lumo)} eV`], ['HOMO–LUMO gap', gap, { strong: true }],
            ['Electronegativity', `${electronvolts(chi)} eV`], ['Electrophilicity', `${electronvolts(chi ** 2 / 2 / (lumo - homo))} eV`]] : []),
    ]);
    const mixed = [1, 2, 5].map(k => quadrupole[k]);
    fillTable('moments', [
        ...(input.charge ? [['Dipole moment', 'depends on the origin for an ion']]
            : [['Dipole moment', `${fixed(Math.hypot(...dipole), 3)} D`, { strong: true }], ['x, y, z', some(dipole, 3)]]),
        ...(atoms.length > 1 ? [['Quadrupole (D Å) xx, yy, zz', some([0, 4, 8].map(k => quadrupole[k]), 2)],
            ...(mixed.some(q => Math.abs(q) > 0.005) ? [['xy, xz, yz', some(mixed, 2)]] : [])] : []),
        ['Extent ⟨r²⟩', `${fixed(extent, 2)} bohr²`],
    ]);
    const alpha = result.vibrations?.polarizability;
    if (alpha) {
        const [a, b, c] = alpha.principal;
        fillTable('polarizability', [
            ['Mean', fixed((a + b + c) / 3, 2), { strong: true }],
            ['Anisotropy', fixed(Math.sqrt(((a - b) ** 2 + (b - c) ** 2 + (c - a) ** 2) / 2), 2)],
            ['Principal values', some([a, b, c], 2)],
            ['xx, yy, zz', some([0, 4, 8].map(k => alpha.tensor[k]), 2)],
        ]);
    }
    $('spin-panel').hidden = s2 === null;
    const sz = (result.nAlpha - result.nBeta) / 2;
    if (s2 !== null) fillTable('spin-state', [['⟨S²⟩', fixed(s2, 4)], ['⟨S²⟩ of a pure spin state', fixed(sz * (sz + 1), 4)]]);
}

// Bonds first, then lone pairs and cores, and the highest energies first in each
function showBonding({ result: { bonding, restricted }, atoms }, show) {
    $('no-bonding').hidden = Boolean(bonding);
    $('bonding-lists').hidden = !bonding;
    if (!bonding) return;
    const pick = key => {
        const [, spin, local] = key.split('-').map(Number);
        show({ local, spin });
    };
    $('bonding-lists').replaceChildren(...bonding.orbitals.map((list, spin) => {
        const sorted = list.map((o, k) => ({ ...o, k })).sort((a, b) => KINDS.indexOf(a.kind) - KINDS.indexOf(b.kind) || b.energy - a.energy);
        const rows = sorted.map(o => {
            const parts = o.atoms.map(part => `${atomName(atoms, part.atom)}\u00a0${percent(part.share)}\u00a0${hybridName(part)}`);
            return { key: keyOf({ local: o.k, spin }), className: 'qc-row qc-local', title: parts.join('\n'), cells: [bondName(o, atoms), fixed(o.energy, 3), parts.join(', ')] };
        });
        return el('div', {}, ...(restricted ? [] : [el('h3', {}, spin === 0 ? 'α (↑) electrons' : 'β (↓) electrons')]),
            el('div', { className: 'qc-row qc-local qc-head', ariaHidden: 'true' }, ...['Orbital', 'Energy (Eh)', 'Made of'].map(text => el('span', {}, text))),
            ...pickList(rows, pick));
    }));
}

function showOrbitals({ result: { orbitals, restricted } }, show) {
    const pick = key => {
        const [, spin, orbital] = key.split('-').map(Number);
        show({ orbital, spin });
    };
    $('levels').replaceChildren(...orbitals.map(({ eps, no }, spin) => {
        const electrons = restricted ? '2 electrons' : `one ${'αβ'[spin]} electron`;
        const rows = Array.from(eps, (e, k) => ({
            key: keyOf({ orbital: k, spin }), title: `${electronvolts(e)} eV`,
            className: `qc-row qc-level${k < no ? ' qc-filled' : ''}${k === no && no > 0 ? ' qc-gap' : ''}`,
            label: `Orbital ${k + 1}, ${orbitalName(k, no)}, ${k < no ? electrons : 'empty'}, ${fixed(e, 4)} Eh`,
            cells: [k + 1, k >= no ? '' : restricted ? '↑↓' : '↑↓'[spin], k === no - 1 || k === no ? orbitalName(k, no) : '', fixed(e, 4)],
        })).reverse();
        // Begin at the HOMO
        const list = el('div', { className: 'qc-column', role: 'group', ariaLabel: restricted ? 'Orbitals' : `Orbitals of the ${'αβ'[spin]} electrons` },
            ...(restricted ? [] : [el('div', { className: 'qc-spin' }, spin === 0 ? 'α (↑)' : 'β (↓)')]), ...pickList(rows, pick, Math.min(eps.length - no, eps.length - 1)));
        return list;
    }));
    centerOrbitals();
}

// The list is long: start at what is picked, or else at the gap. This needs a list that is on the page
export function centerOrbitals() {
    const row = $('levels').querySelector('[aria-pressed="true"]') ?? $('levels').querySelector('.qc-filled');
    if (row) center($('levels'), row);
}

// now: as in results.js. show(what) puts something in the 3D view
export function showProperties(now, { fillTable, show }) {
    showEnergy(now, fillTable);
    showStructure(now, fillTable);
    showAtoms(now, fillTable);
    showElectronic(now, fillTable);
    showBonding(now, show);
    showOrbitals(now, show);
}

// The numbers stay on the page when the result is gone, but there are no orbitals to show
export function clearProperties() {
    $('levels').replaceChildren();
    $('bonding-lists').replaceChildren();
}
