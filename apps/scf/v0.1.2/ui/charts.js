// Plots, drawn into an <svg> of the page at the size it has there.

import { fixed, isPicked, signed, superscript, svg } from './dom.js';
import { CM, EV, ROTATORY } from '../engine/index.js';

// Each svg, with the function that draws it for a { width, height }
const drawings = new Map();
// and its numbers, { curve, lines }, each { names, rows } or missing
const numbers = new Map();
export const numbersOf = node => numbers.get(node);

// Call use(copy) with a copy of a plot in another size, which is on the page only for that long,
// and with no line picked
export function withCopy(node, { width, height }, use) {
    const copy = node.cloneNode(false);
    copy.removeAttribute('id');
    copy.style.cssText = `position: absolute; left: -9999px; width: ${width}px; height: ${height}px`;
    copy.append(...drawings.get(node)({ width, height }));
    for (const part of copy.querySelectorAll('.qc-picked')) part.classList.remove('qc-picked');
    for (const part of copy.querySelectorAll('.qc-near')) part.remove();        // these are only there to be clicked
    node.after(copy);
    try {
        return use(copy);
    } finally {
        copy.remove();
    }
}
const sizes = new ResizeObserver(entries => {
    for (const { target, contentRect } of entries) if (contentRect.width) target.replaceChildren(...drawings.get(target)(contentRect));
});

// Draw a plot before the page is next painted, and again whenever its size changes
function draw(node, data, plot) {
    numbers.set(node, data);
    drawings.set(node, plot);
    sizes.unobserve(node);
    sizes.observe(node);
}

// The parts of a plot, with margins [left, right, top, bottom], and values from xs[0] on
// the left to xs[1] on the right, and from ys[0] at the bottom to ys[1]. With 16 on the right,
// there is room for half of a number of four digits at the end of the axis.
function frame({ width, height }, [left, right, top, bottom], xs, ys) {
    const parts = [];
    const add = (...args) => parts.push(svg(...args));
    const x = v => left + (width - left - right) * (v - xs[0]) / (xs[1] - xs[0]);
    const y = v => height - bottom - (height - top - bottom) * (v - ys[0]) / (ys[1] - ys[0]);
    return {
        parts, add, x, y, left, right: width - right,
        tickX(v, text, { line = true, anchor = 'middle' } = {}) {
            if (line) add('line', { x1: x(v), x2: x(v), y1: y(ys[0]), y2: y(ys[1]), class: 'qc-gridline' });
            add('text', { x: x(v), y: height - bottom + 16, 'text-anchor': anchor, class: 'qc-tick' }, text);
        },
        tickY(v, text) {
            add('line', { x1: x(xs[0]), x2: x(xs[1]), y1: y(v), y2: y(v), class: 'qc-gridline' });
            add('text', { x: left - 6, y: y(v) + 4, 'text-anchor': 'end', class: 'qc-tick' }, text);
        },
        labelX: text => add('text', { x: (left + width - right) / 2, y: height - 4, 'text-anchor': 'middle', class: 'qc-axis-label' }, text),
        curve: (points, name) => add('polyline', { points: points.map(p => `${x(p[0]).toFixed(2)},${y(p[1]).toFixed(2)}`).join(' '), class: `qc-curve ${name}` }),
        // A line of a spectrum, with what to do on events on it or close to it
        stick(at, to, title, events, attributes = {}) {
            const ends = { x1: x(at), x2: x(at), y1: y(0), y2: y(to) };
            const group = svg('g', { class: 'qc-stick', ...attributes }, svg('title', {}, title), svg('line', ends), svg('line', { ...ends, y1: y(ys[0]), y2: y(ys[1]), class: 'qc-near' }));
            for (const [type, act] of Object.entries(events)) group.addEventListener(type, act);
            parts.push(group);
        },
        // A point of a curve that stands for something to show: a click picks its key
        stop(at, value, key, title, pick, large) {
            const center = { cx: x(at), cy: y(value) };
            const group = svg('g', { class: `qc-stop${isPicked(key) ? ' qc-picked' : ''}`, 'data-key': key }, svg('title', {}, title),
                svg('circle', { ...center, r: 9, class: 'qc-near' }), svg('circle', { ...center, r: large ? 5 : 3 }));
            group.addEventListener('click', () => pick(key));
            parts.push(group);
        },
        // The same for a whole curve
        line(points, key, title, pick) {
            const shape = { points: points.map(p => `${x(p[0]).toFixed(2)},${y(p[1]).toFixed(2)}`).join(' ') };
            const group = svg('g', { class: `qc-line${isPicked(key) ? ' qc-picked' : ''}`, 'data-key': key }, svg('title', {}, title),
                svg('polyline', { ...shape, class: 'qc-near' }), svg('polyline', shape));
            group.addEventListener('click', () => pick(key));
            parts.push(group);
        },
        // The same for a line of a spectrum
        choice(at, to, key, title, pick) {
            this.stick(at, to, title, { click: () => pick(key) }, { class: `qc-stick${isPicked(key) ? ' qc-picked' : ''}`, 'data-key': key });
        },
    };
}

// Round numbers that divide a range into about count steps
function ticks([from, to], count) {
    const rough = (to - from) / count;
    const power = 10 ** Math.floor(Math.log10(rough));
    const step = power * [1, 2, 5, 10].find(s => s * power >= rough);
    const first = Math.ceil(from / step);
    return Array.from({ length: Math.floor(to / step) - first + 1 }, (_, i) => (first + i) * step);
}

const sample = ([from, to], value, count = 900) => Array.from({ length: count }, (_, i) => {
    const v = from + (to - from) * i / (count - 1);
    return [v, value(v)];
});

// Two curves on a logarithmic axis, from points [index, change, residual]
export function drawConvergence(node, label, data) {
    const [low, high] = [-10, 2];
    const last = Math.max(5, data.length);
    const curves = [1, 2].map(k => data.filter(d => d[k] !== null).map(d => [d[0], Math.max(low, Math.min(high, Math.log10(Math.max(Math.abs(d[k]), 1e-30))))]));
    draw(node, { curve: { names: [label, 'Energy change (Eh)', 'Largest error'], rows: data } }, size => {
        const f = frame(size, [48, 12, 12, 38], [1, last], [low, high]);
        for (let e = low; e <= high; e += 2) f.tickY(e, e === 0 ? '1' : `10${superscript(e)}`);
        for (let i = 1; i <= last; i += Math.ceil(last / 10)) f.tickX(i, i, { line: false });
        f.labelX(label);
        ['qc-change', 'qc-residual'].forEach((name, k) => {
            f.curve(curves[k], name);
            for (const [i, v] of curves[k]) f.add('circle', { cx: f.x(i), cy: f.y(v), r: 3.2, class: `qc-point ${name}` });
        });
        return f.parts;
    });
}

// The range of the vertical axis for some values and zero, up to at least smallest; with
// dichroism, also below zero
function rangeOf(values, smallest, dichroism) {
    return [dichroism ? Math.min(-smallest, ...values) : 0, Math.max(smallest, ...values)].map(v => 1.05 * v);
}

// Numbers and a unit on the vertical axis, and a line at zero if it goes on below
function addValues(f, [bottom, top], text) {
    for (const v of ticks([bottom, top], 5)) f.tickY(v, (v || 0).toLocaleString('en-US').replace('-', '−'));
    if (bottom < 0) f.add('line', { x1: f.left, x2: f.right, y1: f.y(0), y2: f.y(0), class: 'qc-zero' });
    f.add('text', { x: 2, y: 13, class: 'qc-axis-label' }, text);
}

// Height of a stick, not too small to pick it
const visible = (height, [bottom, top]) => (height < 0 ? -1 : 1) * Math.max(Math.abs(height), 0.015 * (top - bottom));

// The lines that are not too small to see
const strongest = (lines, [bottom, top]) => lines.filter(l => Math.abs(l.height) > 0.015 * (top - bottom));

// The numbers of a curve, and of one to compare with
const together = (names, curve, other) => (other ? { names: [...names, `${names[1]}, one conformer`], rows: curve.map((row, i) => [...row, other[i][1]]) } : { names, rows: curve });

// Spectrum of normal modes, with a Lorentzian line for each: infrared absorption, as ε, or with
// dichroism the difference Δε between left and right circularly polarized light. lines: [{ at
// (cm⁻¹), strength, key, title }], with intensities in km/mol, or rotatory strengths in 10⁻⁴⁴
// esu² cm²; or with raman the cross-sections of scattering, in 10⁻³⁴ cm²/sr. width: full width at
// half maximum in cm⁻¹; range: what to show, or null for all; few: leave out weak lines, if there are many; other: lines
// of another spectrum to compare with, or null
export function drawVibrations(node, lines, { width, range, dichroism, raman, few = false, other = null }, pick) {
    const [low, high] = range ?? [0, Math.max(4000, 500 * Math.ceil(Math.max(0, ...lines.map(l => l.at + 100)) / 500))];
    // Areas in L mol⁻¹ cm⁻², or in thousandths of that
    const heights = list => list.map(l => ({ ...l, height: (dichroism ? 4.3545e-3 * l.at : raman ? 1 : 43.4294) * l.strength / (Math.PI * width / 2) }));
    const curveOf = list => sample([low, high], v => list.reduce((s, l) => s + l.height / (1 + ((v - l.at) / (width / 2)) ** 2), 0), 2500);
    const sticks = heights(lines);
    const curve = curveOf(sticks);
    const second = other && curveOf(heights(other));
    const inside = sticks.filter(l => l.at >= low && l.at <= high);
    const values = rangeOf([...curve, ...second ?? []].map(c => c[1]).concat(inside.map(l => l.height)), raman ? 1e-4 : 0.01, dichroism);
    const shown = few ? strongest(inside, values) : inside;
    const unit = raman ? 'dσ/dΩ (10⁻³⁴ cm² sr⁻¹ per cm⁻¹)' : dichroism ? 'Δε (10⁻³ L mol⁻¹ cm⁻¹)' : 'ε (L mol⁻¹ cm⁻¹)';
    const strength = raman ? 'Cross-section (10⁻³⁴ cm²/sr)' : dichroism ? 'R (10⁻⁴⁴ esu² cm²)' : 'Intensity (km/mol)';
    draw(node, { curve: together(['Wavenumber (cm⁻¹)', unit], curve, second), lines: { names: ['Wavenumber (cm⁻¹)', strength], rows: lines.map(l => [l.at, l.strength]) } }, size => {
        // High wavenumbers on the left, as usual, but not in Raman spectra
        const f = frame(size, [52, 16, 24, 40], raman ? [low, high] : [high, low], values);
        addValues(f, values, unit);
        for (const v of ticks([low, high], size.width / 70)) f.tickX(v, v);
        f.labelX(raman ? 'Raman shift (cm⁻¹)' : 'Wavenumber (cm⁻¹)');
        if (second) f.curve(second, 'qc-alone');
        f.curve(curve, 'qc-absorption');
        for (const l of shown) f.choice(l.at, visible(l.height, values), l.key, l.title, pick);
        return f.parts;
    });
}

// The energy along a reaction path. points: [{ s, energy }] by increasing s, with the energies
// in kJ/mol; marks: { number of a point: its name }
export function drawPath(node, points, marks, pick) {
    const [low, high] = [Math.min(...points.map(p => p.energy)), Math.max(...points.map(p => p.energy))];
    const size = Math.max(high - low, 1);
    const range = [low - 0.14 * size, high + 0.06 * size];        // with room for the names
    const xs = [points[0].s, Math.max(points.at(-1).s, points[0].s + 0.1)];
    draw(node, { curve: { names: ['Length of the path (bohr √u)', 'Energy (kJ/mol)'], rows: points.map(p => [p.s, p.energy]) } }, area => {
        const f = frame(area, [52, 16, 34, 40], xs, range);
        for (const v of ticks(range, 5)) f.tickY(v, (v || 0).toLocaleString('en-US').replace('-', '−'));
        for (const v of ticks(xs, area.width / 80)) f.tickX(v, fixed(v, Number.isInteger(v) ? 0 : 1), { line: false });
        f.labelX('Length of the path (bohr √u)');
        f.add('text', { x: 2, y: 13, class: 'qc-axis-label' }, 'Energy (kJ/mol)');
        f.curve(points.map(p => [p.s, p.energy]), 'qc-absorption');
        points.forEach((p, k) => f.stop(p.s, p.energy, `point-${k}`, `${marks[k] ? `${marks[k]}: ` : ''}${fixed(p.energy, 1)} kJ/mol`, pick, Boolean(marks[k])));
        for (const [k, name] of Object.entries(marks)) {
            const p = points[k];
            const [first, last] = [Number(k) === 0, Number(k) === points.length - 1];
            const under = first || last;                // the ends are in valleys
            f.add('text', {
                x: f.x(p.s) + (first ? -4 : last ? 4 : 0), y: f.y(p.energy) + (under ? 21 : -10),
                'text-anchor': first ? 'start' : last ? 'end' : 'middle', class: 'qc-mark',
            }, name);
        }
        return f.parts;
    });
}

// How many electrons of some orbitals have moved to other atoms along the same path. lines: [{ key, title, rows:
// [[s, electrons]] }]
export function drawFlow(node, lines, pick) {
    const ends = lines[0].rows;
    const xs = [ends[0][0], Math.max(ends.at(-1)[0], ends[0][0] + 0.1)];
    const range = [0, 1.05 * Math.max(...lines.flatMap(l => l.rows.map(r => r[1])))];
    draw(node, { curve: { names: ['Length of the path (bohr √u)', ...lines.map(l => l.title)], rows: ends.map(([s], k) => [s, ...lines.map(l => l.rows[k][1])]) } }, area => {
        const f = frame(area, [52, 16, 24, 40], xs, range);
        for (const v of ticks(range, 3)) f.tickY(v, fixed(v, 1));
        for (const v of ticks(xs, area.width / 80)) f.tickX(v, fixed(v, Number.isInteger(v) ? 0 : 1), { line: false });
        f.labelX('Length of the path (bohr √u)');
        f.add('text', { x: 2, y: 13, class: 'qc-axis-label' }, 'Electrons on other atoms');
        f.add('line', { x1: f.x(0), x2: f.x(0), y1: f.y(range[0]), y2: f.y(range[1]), class: 'qc-zero' });
        for (const l of lines) f.line(l.rows, l.key, l.title, pick);
        return f.parts;
    });
}

const NM_EV = 1e7 * EV / CM;            // nm × eV of a photon

// Colors of light by wavelength (nm)
const COLORS = [[380, [97, 0, 97]], [420, [106, 0, 255]], [445, [0, 40, 255]], [490, [0, 220, 235]], [510, [0, 210, 60]], [575, [245, 230, 0]],
    [620, [255, 90, 0]], [650, [235, 0, 0]], [750, [97, 0, 0]]];
function colorOf(nm) {
    const k = COLORS.findIndex(c => c[0] >= nm);
    const [[w0, a], [w1, b]] = [COLORS[k - 1], COLORS[k]];
    return `rgb(${a.map((v, q) => Math.round(v + (b[q] - v) * (nm - w0) / (w1 - w0))).join()})`;
}

// Spectrum of excited states, lines: [{ energy in Eh, strength, key, title }]: absorption, as
// the molar extinction coefficient ε, for the strength f; or with dichroism, the difference
// Δε between left and right circularly polarized light. That is the same with four times the
// rotatory strength in place of the dipole strength, so with 8/3 ω R for f. Each line is a
// Gaussian in the energy. width: full width at half maximum in eV; unit: 'nm' or 'eV'; end:
// energy of the highest state computed, beyond which the spectrum is not complete; edge: is it
// one of X-rays, which starts at the first line? shift: what to add to the energies, in eV; few and other: as above
export function drawElectronic(node, lines, { width, unit, end, dichroism, edge = false, shift = 0, few = false, other = null }, pick) {
    const sigma = width / (2 * Math.sqrt(Math.LN2)) * CM / EV;              // half width at 1/e, in cm⁻¹
    const convert = v => (unit === 'nm' ? NM_EV / v : v);                   // either way
    const heights = list => list.map(l => ({ ...l, at: l.energy * EV + shift, height: 1.3062974e8 * l.strength / sigma }));
    const sticks = heights(lines);
    const last = end * EV + shift;
    const high = last + Math.max(0.5, 0.8 * width);
    const first = Math.min(...sticks.map(l => l.at));
    // Wavelengths have no end as the energy goes to zero
    const low = edge ? first - Math.max(1.5, 2 * width) : Math.max(0.8 * first, unit === 'nm' ? 0.1 * high : 0);
    const range = [low, high].map(convert).sort((a, b) => a - b);
    const curveOf = list => sample(range, v => list.reduce((s, l) => s + l.height * Math.exp(-(((convert(v) - l.at) * CM / EV / sigma) ** 2)), 0));
    const curve = curveOf(sticks);
    const second = other && curveOf(heights(other));
    // Lines with opposite signs can cancel, and be higher than the curve
    const inside = sticks.filter(l => l.at > low);
    const values = rangeOf([...curve, ...second ?? []].map(c => c[1]).concat(inside.map(l => l.height)), dichroism ? 0.1 : 1, dichroism);
    const shown = few ? strongest(inside, values) : inside;
    const label = unit === 'nm' ? 'Wavelength (nm)' : `Energy (eV)${shift ? `, shifted by ${signed(shift, 1)}` : ''}`;
    const height = `${dichroism ? 'Δε' : 'ε'} (L mol⁻¹ cm⁻¹)`;
    const data = {
        curve: together([label, height], curve, second),
        lines: { names: ['Energy (eV)', 'Wavelength (nm)', dichroism ? 'R (10⁻⁴⁰ esu² cm²)' : 'Oscillator strength'], rows: sticks.map(l => [l.at, NM_EV / l.at, dichroism ? 3 / 8 * l.strength / l.energy * ROTATORY : l.strength]) },
    };
    draw(node, data, size => {
        const f = frame(size, [58, 16, 24, 48], range, values);
        const [bottom, top] = values.map(f.y);
        const strip = (from, to, y, height, more, ...children) => {
            const [a, b] = [f.x(convert(from)), f.x(convert(to))].sort((p, q) => p - q);
            f.add('rect', { x: a, width: b - a, y, height, ...more }, ...children);
        };
        strip(last, high, top, bottom - top, { class: 'qc-beyond' }, svg('title', {}, 'Beyond the highest state computed'));
        addValues(f, values, height);
        for (const v of ticks(range, size.width / 70)) f.tickX(v, +v.toFixed(3));
        f.labelX(label);
        for (let nm = 380; nm < 750; nm += 5) {
            const [from, to] = [NM_EV / (nm + 5), NM_EV / nm];
            if (from >= low && to <= high) strip(from, to, bottom, 5, { fill: colorOf(nm + 2.5), stroke: colorOf(nm + 2.5) });
        }
        if (second) f.curve(second, 'qc-alone');
        f.curve(curve, 'qc-absorption');
        for (const l of shown) f.choice(convert(l.at), visible(l.height, values), l.key, l.title, pick);
        return f.parts;
    });
}

// NMR spectrum of one kind of nucleus, from signals [{ value, atoms, name, title }], with shifts in ppm,
// and their lines [{ value, weight }]. usual: a range to show in any case; zoom: { range, width } to
// show only that part, with this width of the lines (ppm), or null; highlight(atoms) marks the atoms of a
// signal, and pick(signal) is called when it is clicked
export function drawResonances(node, signals, lines, { usual, zoom, highlight, pick }) {
    const [low, high] = [Math.min(...signals.map(l => l.value)), Math.max(...signals.map(l => l.value))];
    const pad = Math.max(0.08 * (high - low), usual ? 0 : 10);
    const range = zoom?.range ?? [Math.min(low - pad, usual?.[0] ?? Infinity), Math.max(high + pad, usual?.[1] ?? -Infinity)];
    const half = (zoom?.width ?? 0.005 * (range[1] - range[0])) / 2;
    const curve = sample(range, v => lines.reduce((sum, l) => sum + l.weight / (1 + ((v - l.value) / half) ** 2), 0), 2500);
    const top = Math.max(...curve.map(c => c[1])) * 1.05;
    const digits = usual?.[1] < 50 ? 2 : 1;
    const data = { curve: { names: ['Chemical shift (ppm)', 'Intensity'], rows: curve }, lines: { names: ['Chemical shift (ppm)', 'Number of nuclei'], rows: lines.map(l => [l.value, l.weight]) } };
    draw(node, data, size => {
        // Large shifts on the left, as usual
        const f = frame(size, [12, 12, 24, 40], [range[1], range[0]], [0, top]);
        for (const v of ticks(range, size.width / 60)) f.tickX(v, +v.toFixed(3));
        f.labelX('Chemical shift (ppm)');
        f.curve(curve, 'qc-absorption');
        // Write the numbers where there is room
        let last = Infinity;
        for (const signal of signals.filter(l => l.value > range[0] && l.value < range[1])) {
            const { value, atoms, name, title } = signal;
            const events = { mouseenter: () => highlight(atoms), mouseleave: () => highlight([]), click: () => pick(signal) };
            if (!zoom) f.stick(value, Math.min(atoms.length, top), title, events);
            const room = zoom ? 6.5 * name.length : 40;
            if (last - f.x(value) < room) continue;
            last = f.x(value);
            f.add('text', { x: Math.min(Math.max(last, 20), size.width - 20), y: 14, 'text-anchor': 'middle', class: 'qc-tick' }, zoom ? name : fixed(value, digits));
        }
        return f.parts;
    });
}

// EPR spectrum from lines [{ at, weight }] by the field in mT, as the derivative of
// Lorentzian lines with a given width from peak to peak
export function drawDerivative(node, lines, width) {
    const half = width * Math.sqrt(3) / 2;
    const end = Math.max(...lines.map(l => Math.abs(l.at))) + 5 * width;
    const curve = sample([-end, end], v => lines.reduce((sum, l) => {
        const x = (v - l.at) / half;
        return sum - l.weight * x / (1 + x * x) ** 2;
    }, 0), 2500);
    const top = Math.max(...curve.map(c => Math.abs(c[1]))) * 1.05;
    draw(node, { curve: { names: ['Field from the center (mT)', 'Derivative of the absorption'], rows: curve }, lines: { names: ['Field from the center (mT)', 'Weight'], rows: lines.map(l => [l.at, l.weight]) } }, size => {
        const f = frame(size, [12, 12, 10, 40], [-end, end], [-top, top]);
        for (const v of ticks([-end, end], size.width / 60)) f.tickX(v, fixed(v, end < 0.5 ? 2 : end < 5 ? 1 : 0));
        f.labelX('Magnetic field from the center (mT)');
        f.curve(curve, 'qc-absorption');
        return f.parts;
    });
}
