// Magnetic properties: NMR for closed shells, and EPR for electrons without a partner.

import { $, fixed, superscript } from './dom.js';
import { drawDerivative } from './charts.js';
import { atomName, atomNames } from './names.js';
import { createNMR } from './nmr.js';
import { G_ELECTRON, ISOTOPES, averaged, averagedCouplings, chemicalShift, hyperfineLines, rotors } from '../engine/index.js';

// J between all atoms, with those of groups that turn averaged; null if not calculated
function couplingMatrix({ result, atoms }, groups) {
    const list = result.magnetic.couplings?.list;
    if (!list) return null;
    const J = atoms.map(() => atoms.map(() => 0));
    for (const { atoms: [i, j], J: value } of list) J[i][j] = J[j][i] = value;
    return averagedCouplings(J, groups);
}

// The number of bonds between two atoms, or Infinity
function distancesIn({ atoms, bonds }) {
    const next = atoms.map((_, i) => bonds.filter(b => b[0] === i || b[1] === i).map(b => (b[0] === i ? b[1] : b[0])));
    return (from, to) => {
        let front = [from];
        const seen = new Set(front);
        for (let d = 0; front.length; d++) {
            if (front.includes(to)) return d;
            front = [...new Set(front.flatMap(i => next[i]))].filter(i => !seen.has(i));
            for (const i of front) seen.add(i);
        }
        return Infinity;
    };
}

// now: as in results.js; highlight(atoms) marks some atoms in the 3D view
export function createMagnetic(now, { fillTable, highlight }) {
    const nmr = createNMR('', highlight);
    let lines = [];             // of the EPR spectrum

    function showShifts() {
        const { result, input, atoms, bonds } = now;
        const { shieldings, rings } = result.magnetic;
        const shifts = shieldings.map((s, i) => s && chemicalShift(atoms[i].symbol, s.isotropic, input));
        fillTable('shifts', shieldings.map((s, i) => [atomName(atoms, i), s
            ? [shifts[i] === null ? '–' : fixed(shifts[i], atoms[i].symbol === 'H' ? 2 : 1), fixed(s.isotropic, 2), fixed(s.anisotropy, 1)] : ['–', '–', '–'], { atoms: [i] }]));
        $('rings-panel').hidden = !rings.length;
        fillTable('rings', rings.map(({ atoms: ring, center: inside, above, along }) => [atomNames(atoms, ring), [inside, above, along].map(x => fixed(x, 1)), { atoms: ring }]));

        showCouplings();
        const groups = rotors(atoms, bonds);
        nmr.show({
            atoms, shifts: averaged(shifts, groups), matrix: couplingMatrix(now, groups),
            about: groups.length ? 'Hydrogens that turn quickly, as in methyl groups, are averaged.' : '',
        });
    }

    // Pairs of nuclei, from those with the fewest bonds in between
    function showCouplings() {
        const { result: { magnetic: { couplings } }, atoms } = now;
        $('couplings-panel').hidden = !couplings?.list;
        $('couplings-error').textContent = couplings?.error ?? '';
        if (!couplings?.list) return;
        const distance = distancesIn(now);
        const rows = couplings.list.map(c => ({ ...c, far: distance(...c.atoms) })).filter(c => Math.abs(c.J) >= 0.05).sort((a, b) => a.far - b.far || Math.abs(b.J) - Math.abs(a.J));
        const isotope = i => `${superscript(ISOTOPES[atoms[i].symbol][0])}${atomName(atoms, i)}`;
        fillTable('couplings', rows.map(({ atoms: [i, j], J, parts, far }) => [`${Number.isFinite(far) ? superscript(far) : ''}J ${isotope(i)}–${isotope(j)}`,
            [J, parts.fc, parts.sd, parts.pso, parts.dso].map(x => fixed(x, 1)), { atoms: [i, j] }]), 'None above 0.05 Hz');
    }

    function showHyperfine() {
        const { result, atoms, bonds } = now;
        const couplings = result.properties.nuclei.map(nucleus => nucleus?.hyperfine ?? null);
        fillTable('hyperfine', couplings.map((c, i) => [atomName(atoms, i), c
            ? [`${superscript(c.mass)}${atoms[i].symbol}: ${fixed(c.isotropic, 1)}`, [...c.dipolar].sort((a, b) => a - b).map(x => fixed(x, 1)).join(', ')] : ['–', '–'], { atoms: [i] }]));
        lines = hyperfineLines(atoms, averaged(couplings.map(c => c?.isotropic ?? null), rotors(atoms, bonds)), G_ELECTRON + (result.magnetic?.shift ?? 0));
        drawEPR();
    }

    function drawEPR() {
        const width = 10 ** Number($('epr-width').value);
        $('epr-width-value').textContent = `${width.toFixed(2)} mT`;
        if (lines.length) drawDerivative($('epr-spectrum'), lines, width);
    }
    $('epr-width').addEventListener('input', drawEPR);

    return {
        show() {
            const { restricted, magnetic } = now.result;
            $('nmr').hidden = !restricted;
            $('epr').hidden = restricted;
            nmr.clear();
            if (!restricted) showHyperfine();
            if (magnetic?.shieldings) showShifts();
            if (magnetic?.g) {
                const { g, shift } = magnetic;
                fillTable('g', [['Mean', fixed(G_ELECTRON + shift, 5), { strong: true }], ['Principal values', g.map(x => fixed(x, 5)).join(', ')], ['Free electron', fixed(G_ELECTRON, 5)]]);
            }
        },
        clear: nmr.clear,
    };
}
