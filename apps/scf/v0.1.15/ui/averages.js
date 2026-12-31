// The spectra of a flexible molecule: averages over its conformers, by their shares at a temperature.

import { $, choose, fixed, isPressed, listOf, percent, plural, signed, tellValue } from './dom.js';
import { drawElectronic, drawVibrations } from './charts.js';
import { theoryOf } from './excited.js';
import { atomName, electronvolts, nanometers } from './names.js';
import { createNMR, findSplitting } from './nmr.js';
import { tableWriter } from './tables.js';
import { REFERENCES, ROTATORY, chemicalShift, crossSection, gibbsOf, imaginary, populations } from '../engine/index.js';

const LASER = 532;              // nm
const WIDTHS = { vibrations: { min: 8, max: 48, step: 4, value: 24 }, excited: { min: 0.1, max: 1, step: 0.05, value: 0.4 } };

// What each spectrum needs, what it is called, and in words, the strength of one of its lines
const KINDS = {
    nmr: { needs: 'magnetic', name: 'NMR' },
    ir: { needs: 'vibrations', name: 'infrared', spectrum: 'vibrations', strengthOf: v => v.intensity, tell: x => `${fixed(x, 1)} km/mol` },
    raman: { needs: 'raman', name: 'Raman', spectrum: 'vibrations', strengthOf: v => v.scattering?.activity, tell: x => `${fixed(x, 1)} Å⁴/u` },
    vcd: { needs: 'vibrations', name: 'vibrational circular dichroism', spectrum: 'vibrations', dichroism: true, strengthOf: v => v.rotation, tell: x => `R = ${signed(x, 1)} × 10⁻⁴⁴ esu² cm²` },
    uv: { needs: 'excited', name: 'absorption', spectrum: 'excited', strengthOf: s => s.strength, tell: x => `f = ${fixed(x, 3)}` },
    cd: { needs: 'excited', name: 'circular dichroism', spectrum: 'excited', dichroism: true, strengthOf: s => s.rotation * ROTATORY, tell: x => `R = ${signed(x, 1)} × 10⁻⁴⁰ esu² cm²` },
};
const STRONGEST = 5;            // lines to tell about in a summary

// calculate(what, optimize) starts a calculation of 'magnetic', 'couplings', 'vibrations', 'raman' or 'excited' for
// some conformers; pick(k) loads one; getTemperature() is in K; highlight as for createNMR
export function createAverages({ calculate, pick, getTemperature, highlight }) {
    let averages = {};          // what averageConformers returned, by what it was for, with level, input and total
    let kind = 'nmr';
    let state = null;           // { count, level, optimized, closed, running } from show
    const widths = Object.fromEntries(Object.entries(WIDTHS).map(([name, { value }]) => [name, value]));
    const nmr = createNMR('mean-', highlight);
    const fillTable = tableWriter(highlight);

    const buttons = Object.keys(KINDS).map(name => $(`mean-${name}`));
    // The average that a spectrum comes from, with the method of the input if there is one, and what to calculate for it or null
    function findAverage() {
        const { needs } = KINDS[kind];
        const fitting = { magnetic: ['couplings', 'magnetic'], vibrations: ['vibrations', 'raman'] }[needs] ?? [needs];
        const all = fitting.filter(what => averages[what]);
        const what = all.find(w => averages[w].level === state.level) ?? all[0];
        const average = averages[what] ?? null;
        const missing = average?.level !== state.level ? needs : what === 'magnetic' ? 'couplings' : null;
        return { average, missing };
    }

    const isFree = ({ members }) => Boolean(members[0].modes) && $('mean-weights').value === 'gibbs';
    function sharesOf(average) {
        const { members, input: { multiplicity } } = average;
        const T = getTemperature();
        const free = isFree(average);
        return populations(members.map(m => ({ ways: m.ways, energy: free ? gibbsOf(m, multiplicity, T) : m.energy })), T);
    }

    function draw() {
        const { spectrum, dichroism } = KINDS[kind];
        for (const button of buttons) button.setAttribute('aria-pressed', button.id === `qc-mean-${kind}`);
        if (!state) return;
        const { count, level, optimized, closed, running } = state;
        const { average, missing } = findAverage();
        const possible = closed || kind !== 'nmr';
        // Vibrations only make sense where the forces vanish
        const must = spectrum === 'vibrations';
        $('mean-offer').hidden = !(possible && missing && (count > 1 || average) && !running);
        $('mean-calculate').textContent = missing === 'couplings' ? 'Add the spin–spin couplings' : `Calculate for ${count > 1 ? `up to ${count} conformers` : 'the conformer'} with ${level}`;
        $('mean-calculate').onclick = () => calculate(missing, !optimized && (must || $('mean-optimize').checked));
        $('mean-optimize').closest('label').hidden = must || optimized;
        $('mean-optimize-note').textContent = optimized ? 'Their geometries are optimized with it already.' : must ? 'This optimizes each geometry first, as vibrations need that.' : '';
        $('mean-none').hidden = Boolean(average) || !possible;
        $('mean-alone').hidden = count > 1 || Boolean(average);
        $('mean-open').hidden = possible;

        const cancels = Boolean(average && dichroism && average.mirrored);
        $('mean-cancels').hidden = !cancels;
        const visible = Boolean(average) && possible;
        $('mean-nmr-part').hidden = !(visible && kind === 'nmr');
        $('mean-plot').hidden = !(visible && spectrum && !cancels);
        $('mean-units').hidden = spectrum !== 'excited';
        $('mean-weights-label').hidden = !(visible && average.members[0].modes);
        $('mean-about').hidden = !visible;
        if (!visible) return;

        const { members } = average;
        const shares = sharesOf(average);
        const best = shares.indexOf(Math.max(...shares));
        if (kind === 'nmr') drawNMR(average, shares);
        else if (!cancels) drawSpectrum(average, shares, best);
        $('mean-members').textContent = `${average.level}, ${average.optimized ? 'at geometries optimized with it' : 'at geometries from GFN2-xTB'}. `
            + `Conformers by their share at ${getTemperature()} K: ${listShares(members, shares)}.`
            + (average.total ? ` ${coverage(average)}` : '') + (spectrum && !cancels && members.length > 1 ? ` The dashed line is the spectrum of ${members[best].k + 1} alone.` : '');
        $('mean-warnings').textContent = findWarnings(average).join(' ');
    }

    // Such as '1 (65%), 2 (35%)'
    const listShares = (members, shares) => shares.map((w, q) => ({ w, k: members[q].k })).sort((a, b) => b.w - a.w).map(({ w, k }) => `${k + 1} (${w < 0.005 ? '< 1%' : percent(w)})`).join(', ');

    function findWarnings(average) {
        const { members } = average;
        return [
            ...average.merged.map(([from, to]) => `Conformer ${from + 1} became the same as ${to + 1} when its geometry was optimized.`),
            ...(average.lost.length ? [`Left out, as the calculation did not converge or led to another isomer: ${average.lost.map(k => k + 1).join(', ')}.`] : []),
            ...members.filter(m => m.modes && imaginary(m.modes).length).map(m => `Conformer ${m.k + 1} has an imaginary frequency, so it is not a minimum.`),
            ...members.filter(m => m.unstable).map(m => `The ground state of conformer ${m.k + 1} is not stable, so its excitation energies are not reliable.`),
        ];
    }

    // How much of the whole list the average stands for, by the energies that all of them have
    function coverage({ members, merged, total }) {
        const counted = new Set([...members.map(m => m.k), ...merged.map(([k]) => k)]);
        const part = populations(total, getTemperature()).reduce((sum, w, q) => sum + (counted.has(total[q].k) ? w : 0), 0);
        return part > 0.995 ? '' : `By the energies of GFN2-xTB, these are ${percent(part)} of all molecules.`;
    }

    const titleOf = (member, share) => `Conformer ${member.k + 1} (${percent(share)})`;
    const pickMember = key => pick(Number(key.split('-')[1]));

    // The lines of a conformer in each kind of spectrum, with their strengths times a weight, how the width is written, and
    // more for the function that draws it
    const SPECTRA = {
        vibrations: {
            draw: drawVibrations, unit: w => `${w} cm⁻¹`,
            linesOf: ({ modes }, weight, dichroism) => modes.filter(v => v.frequency > 0).map(v => {
                const strength = dichroism ? v.rotation ?? 0 : kind === 'raman' ? crossSection(v.frequency, v.scattering.activity, LASER, getTemperature()) : v.intensity;
                return { at: v.frequency, strength: weight * strength, title: `${fixed(v.frequency, 0)} cm⁻¹` };
            }),
            more: () => ({ raman: kind === 'raman', range: null }),
        },
        excited: {
            draw: drawElectronic, unit: w => `${w.toFixed(2)} eV`,
            linesOf: ({ states }, weight, dichroism) => states.filter(s => s.spin !== 'triplet').map(s => ({
                energy: s.energy, strength: weight * (dichroism ? 8 / 3 * s.energy * s.rotation : s.strength), title: `${electronvolts(s.energy)} eV, ${nanometers(s.energy)} nm`,
            })),
            more: members => ({ unit: isPressed('mean-ev') ? 'eV' : 'nm', end: Math.min(...members.map(m => Math.max(...m.states.map(s => s.energy)))) }),
        },
    };

    function drawSpectrum({ members }, shares, best) {
        const { name, spectrum, dichroism } = KINDS[kind];
        const { draw: plot, linesOf, unit, more } = SPECTRA[spectrum];
        const linesFrom = (m, weight) => linesOf(m, weight, dichroism).map(line => ({ ...line, key: `conformer-${m.k}`, title: `Conformer ${m.k + 1} (${percent(weight)}): ${line.title}` }));
        const { value, ...limits } = WIDTHS[spectrum];
        Object.assign($('mean-width'), limits);
        $('mean-width').value = widths[spectrum];
        tellValue('mean-width', unit(widths[spectrum]));
        $('mean-spectrum').setAttribute('aria-label', `Calculated average ${name} spectrum`);
        plot($('mean-spectrum'), members.flatMap((m, q) => linesFrom(m, shares[q])), {
            width: widths[spectrum], dichroism, few: true, other: members.length > 1 ? linesFrom(members[best], 1) : null, ...more(members),
        }, key => pick(Number(key.split('-')[1])));
    }

    // The average shifts and couplings, and rows { some, value, low, high, digits } of the atoms that have the same ones
    function averageNMR({ members, input }, shares) {
        const { atoms } = members[0];
        const mean = values => values.reduce((sum, v, q) => sum + shares[q] * v, 0);
        const shiftsOf = m => m.shieldings.map((s, i) => (s === null ? null : chemicalShift(atoms[i].symbol, s, input)));
        const each = members.map(shiftsOf);
        const shifts = atoms.map((_, i) => (each[0][i] === null ? null : mean(each.map(s => s[i]))));
        const matrix = members[0].J ? atoms.map((_, i) => atoms.map((__, j) => mean(members.map(m => m.J[i][j])))) : null;
        const rows = new Map();
        atoms.forEach((a, i) => {
            if (shifts[i] === null) return;
            const all = each.map(s => s[i]);
            const key = [a.symbol, ...all.map(v => v.toFixed(6))].join();
            if (!rows.has(key)) rows.set(key, { some: [], value: shifts[i], low: Math.min(...all), high: Math.max(...all), digits: a.symbol === 'H' ? 2 : 1 });
            rows.get(key).some.push(i);
        });
        return { atoms, shifts, matrix, rows: [...rows.values()] };
    }

    function drawNMR(average, shares) {
        const { rows, ...spectrum } = averageNMR(average, shares);
        const { atoms } = spectrum;
        nmr.show({ ...spectrum, about: 'Hydrogens that trade places as the shape changes have the same shift.' });
        fillTable('mean-shifts', rows.map(({ some, value, low, high, digits }) => [some.map(i => atomName(atoms, i)).join(', '),
            [fixed(value, digits), `${fixed(low, digits)} to ${fixed(high, digits)}`], { atoms: some }]));
    }

    // The average of a kind of spectrum in lines of text
    function writeNMR(average, shares) {
        const { atoms, matrix, rows } = averageNMR(average, shares);
        const namesOf = some => some.map(i => atomName(atoms, i)).join(', ');
        const splitting = some => (matrix ? findSplitting(atoms, matrix, some).map(g => `${fixed(g.size, 1)} Hz (${namesOf(g.atoms)})`).join(', ') : '');
        const references = new Map();
        for (const { some: [i] } of rows) references.set(REFERENCES[atoms[i].symbol].name, (references.get(REFERENCES[atoms[i].symbol].name) ?? new Set()).add(atoms[i].symbol));
        return [
            `Average chemical shifts in ppm, and in parentheses the lowest and highest of the conformers${matrix ? ', with the couplings |J|' : ''}:`,
            ...rows.map(({ some, value, low, high, digits }) => `- ${namesOf(some)}: ${fixed(value, digits)} (${fixed(low, digits)} to ${fixed(high, digits)})${splitting(some) && `, split by ${splitting(some)}`}`),
            `Shifts are relative to ${listOf([...references].map(([name, symbols]) => `${name} for ${listOf([...symbols])}`))}`,
        ];
    }

    // Such as '10 singlets, full TDDFT (linear response)'
    function tellStates([{ states }], { count, spins, tamm, edge }, method) {
        const kinds = !states.some(s => s.spin) ? ['state'] : spins === 'both' ? ['singlet', 'triplet'] : [spins];
        return `${kinds.map(kind => plural(count, kind)).join(' and ')}${edge ? ` from the 1s electrons of ${edge}` : ''}, ${theoryOf(method, tamm)}`;
    }

    function writeSpectrum(name, { members, mirrored }, shares) {
        const { name: title, spectrum, dichroism, strengthOf, tell } = KINDS[name];
        const heading = `Average ${title} spectrum`;
        if (dichroism && mirrored) return [`${heading}: zero, as each shape is as common as its mirror image`];
        const lines = members.flatMap((m, q) => (spectrum === 'vibrations' ? m.modes.filter(v => v.frequency > 0) : m.states.filter(s => s.spin !== 'triplet')).map(line => ({
            at: spectrum === 'vibrations' ? `${fixed(line.frequency, 0)} cm⁻¹` : `${electronvolts(line.energy)} eV (${nanometers(line.energy)} nm)`, k: m.k, strength: shares[q] * (strengthOf(line) ?? 0),
        }))).filter(l => l.strength).sort((a, b) => Math.abs(b.strength) - Math.abs(a.strength)).slice(0, STRONGEST);
        if (!lines.length) return [`${heading}: no lines`];
        return [`${heading}, the strongest lines, each times the share of its conformer:`, ...lines.map(l => `- ${l.at}, ${tell(l.strength)}, conformer ${l.k + 1}`)];
    }

    for (const button of buttons) {
        button.addEventListener('click', () => {
            kind = button.id.replace('qc-mean-', '');
            draw();
        });
    }
    $('mean-width').addEventListener('input', () => {
        widths[KINDS[kind].spectrum] = Number($('mean-width').value);
        draw();
    });
    choose(['mean-nm', 'mean-ev'], draw);
    $('mean-weights').addEventListener('input', draw);

    return {
        draw,
        // count: of the conformers to calculate, with the method called level; optimized: with geometries of that method;
        // closed: are all electrons in pairs? running: does something run now? null if there are no conformers
        show(value) {
            state = value;
            $('mean').hidden = !value;
            $('mean-first').hidden = Boolean(value);
            draw();
        },
        // what: as for calculate; average, from averageConformers; and { input, level, total }, the conformers that it is a part of
        add(what, average, more) {
            averages[what] = { ...average, ...more };
            // These have the simpler ones in them
            if (what === 'couplings') delete averages.magnetic;
            if (what === 'raman') delete averages.vibrations;
            if (!Object.values(KINDS[kind]).includes(what) && !(kind === 'nmr' && what === 'couplings')) kind = { vibrations: 'ir', raman: 'raman', excited: 'uv' }[what] ?? 'nmr';
        },
        // All averages, for the summary: { level, optimized, states, temperature, free, shares, lines, warnings }. states: which
        // excited ones, or null. free: do the shares come from Gibbs energies? shares, the values in lines and the warnings are text
        collect: () => Object.entries(averages).map(([what, average]) => {
            const { members, level, optimized, total, input: { method, excited } } = average;
            const shares = sharesOf(average);
            const kinds = { vibrations: ['ir', 'vcd'], raman: ['ir', 'raman', 'vcd'], excited: ['uv', 'cd'] }[what] ?? ['nmr'];
            return {
                level, optimized, states: what === 'excited' ? tellStates(members, excited, method) : null, temperature: getTemperature(), free: isFree(average), shares: listShares(members, shares),
                lines: kinds.flatMap(name => (name === 'nmr' ? writeNMR(average, shares) : writeSpectrum(name, average, shares))),
                warnings: [...(total ? [coverage(average)] : []), ...findWarnings(average)].filter(Boolean),
            };
        }),
        getWeights: () => $('mean-weights').value,
        setWeights(value) {
            $('mean-weights').value = value;
            $('mean-weights').dispatchEvent(new Event('input'));
        },
        // The method and atoms of what is on the page, as in levelOf
        getOrigin() {
            const { average } = findAverage();
            return { atoms: average.members[0].atoms, level: average.level, temperature: getTemperature() };
        },
        clear() {
            averages = {};
            nmr.clear();
        },
    };
}
