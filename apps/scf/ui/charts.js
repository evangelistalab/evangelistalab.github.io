// Plots, drawn into an <svg> of the page at the size it has there.

import { fixed, isPicked, superscript, svg } from './dom.js';
import { CM, EV } from '../core/units.js';

// Each svg, with the function that draws it for a { width, height }
const drawings = new Map();
const sizes = new ResizeObserver(entries => {
    for (const { target, contentRect } of entries) if (contentRect.width) target.replaceChildren(...drawings.get(target)(contentRect));
});

// Draw a plot before the page is next painted, and again whenever its size changes
function draw(node, plot) {
    drawings.set(node, plot);
    sizes.unobserve(node);
    sizes.observe(node);
}

// The parts of a plot, with margins [left, right, top, bottom], and values from xs[0] on
// the left to xs[1] on the right, and from ys[0] at the bottom to ys[1]
function frame({ width, height }, [left, right, top, bottom], xs, ys) {
    const parts = [];
    const add = (...args) => parts.push(svg(...args));
    const x = v => left + (width - left - right) * (v - xs[0]) / (xs[1] - xs[0]);
    const y = v => height - bottom - (height - top - bottom) * (v - ys[0]) / (ys[1] - ys[0]);
    return {
        parts, add, x, y,
        tickX(v, text, { line = true, anchor = 'middle' } = {}) {
            if (line) add('line', { x1: x(v), x2: x(v), y1: y(ys[0]), y2: y(ys[1]), class: 'qc-gridline' });
            add('text', { x: x(v), y: height - bottom + 16, 'text-anchor': anchor, class: 'qc-tick' }, text);
        },
        tickY(v, text) {
            add('line', { x1: x(xs[0]), x2: x(xs[1]), y1: y(v), y2: y(v), class: 'qc-gridline' });
            add('text', { x: left - 6, y: y(v) + 4, 'text-anchor': 'end', class: 'qc-tick' }, text);
        },
        labelX: text => add('text', { x: (left + width - right) / 2, y: height - 4, 'text-anchor': 'middle', class: 'qc-axis-label' }, text),
        curve: (points, name) => add('polyline', { points: points.map(p => `${x(p[0]).toFixed(1)},${y(p[1]).toFixed(1)}`).join(' '), class: `qc-curve ${name}` }),
        // A line of a spectrum, with what to do on events on it or close to it
        stick(at, to, title, events, attributes = {}) {
            const ends = { x1: x(at), x2: x(at), y1: y(ys[0]), y2: y(to) };
            const group = svg('g', { class: 'qc-stick', ...attributes }, svg('title', {}, title), svg('line', ends), svg('line', { ...ends, y2: y(ys[1]), class: 'qc-near' }));
            for (const [type, act] of Object.entries(events)) group.addEventListener(type, act);
            parts.push(group);
        },
        // The same for one that stands for something to show: a click picks its key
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
    draw(node, size => {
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

// Infrared spectrum of normal modes: a stick for each, under a sum of Lorentzian lines
export function drawInfrared(node, modes, pick) {
    const HALF_WIDTH = 12;
    const lines = modes.map((m, k) => ({ at: m.frequency, height: m.intensity, k })).filter(l => l.at > 0);
    const end = Math.max(4000, 500 * Math.ceil(Math.max(0, ...lines.map(l => l.at + 100)) / 500));
    const curve = sample([0, end], v => lines.reduce((s, l) => s + l.height / (1 + ((v - l.at) / HALF_WIDTH) ** 2), 0));
    const top = Math.max(1e-3, ...curve.map(c => c[1]), ...lines.map(l => l.height)) * 1.05;
    draw(node, size => {
        // High wavenumbers on the left, as usual
        const f = frame(size, [8, 8, 10, 40], [end, 0], [0, top]);
        for (let v = 0; v <= end; v += 500) f.tickX(v, v, { anchor: v === 0 ? 'end' : v === end ? 'start' : 'middle' });
        f.labelX('Wavenumber (cm⁻¹)');
        f.curve(curve, 'qc-absorption');
        for (const { at, height, k } of lines) {
            f.choice(at, Math.max(height, 0.02 * top), `mode-${k}`, `Mode ${k + 1}: ${fixed(at, 1)} cm⁻¹, ${fixed(height, 1)} km/mol`, pick);
        }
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

// Absorption spectrum of excited states, lines: [{ energy in Eh, strength, key, title }],
// as the molar extinction coefficient ε. Each line is a Gaussian in the energy, with an
// area of f. width: full width at half maximum in eV; unit: 'nm' or 'eV'; end: energy of
// the highest state computed, beyond which the spectrum is not complete
export function drawAbsorption(node, lines, { width, unit, end }, pick) {
    const sigma = width / (2 * Math.sqrt(Math.LN2)) * CM / EV;              // half width at 1/e, in cm⁻¹
    const convert = v => (unit === 'nm' ? NM_EV / v : v);                   // either way
    const sticks = lines.map(l => ({ ...l, at: l.energy * EV, height: 1.3062974e8 * l.strength / sigma }));
    const last = end * EV;
    const high = last + Math.max(0.5, 0.8 * width);
    // Wavelengths have no end as the energy goes to zero
    const low = Math.max(0.8 * Math.min(...sticks.map(l => l.at)), unit === 'nm' ? 0.1 * high : 0);
    const range = [low, high].map(convert).sort((a, b) => a - b);
    const curve = sample(range, v => sticks.reduce((s, l) => s + l.height * Math.exp(-(((convert(v) - l.at) * CM / EV / sigma) ** 2)), 0));
    const top = Math.max(1, ...curve.map(c => c[1])) * 1.05;
    draw(node, size => {
        const f = frame(size, [58, 12, 24, 48], range, [0, top]);
        const strip = (from, to, y, height, more, ...children) => {
            const [a, b] = [f.x(convert(from)), f.x(convert(to))].sort((p, q) => p - q);
            f.add('rect', { x: a, width: b - a, y, height, ...more }, ...children);
        };
        strip(last, high, f.y(top), f.y(0) - f.y(top), { class: 'qc-beyond' }, svg('title', {}, 'Beyond the highest state computed'));
        for (const v of ticks([0, top], 5)) f.tickY(v, v.toLocaleString('en-US'));
        for (const v of ticks(range, size.width / 70)) f.tickX(v, +v.toFixed(3));
        f.labelX(unit === 'nm' ? 'Wavelength (nm)' : 'Energy (eV)');
        f.add('text', { x: 2, y: 13, class: 'qc-axis-label' }, 'ε (L mol⁻¹ cm⁻¹)');
        for (let nm = 380; nm < 750; nm += 5) {
            const [from, to] = [NM_EV / (nm + 5), NM_EV / nm];
            if (from >= low && to <= high) strip(from, to, f.y(0), 5, { fill: colorOf(nm + 2.5), stroke: colorOf(nm + 2.5) });
        }
        f.curve(curve, 'qc-absorption');
        for (const l of sticks) if (l.at > low) f.choice(convert(l.at), Math.max(l.height, 0.015 * top), l.key, l.title, pick);
        return f.parts;
    });
}

// NMR spectrum of one kind of nucleus, from signals [{ value, atoms, title }], with shifts
// in ppm. usual: a range to show in any case; highlight(atoms) marks the atoms of a signal
export function drawResonances(node, lines, { usual, highlight }) {
    const [low, high] = [Math.min(...lines.map(l => l.value)), Math.max(...lines.map(l => l.value))];
    const pad = Math.max(0.08 * (high - low), usual ? 0 : 10);
    const range = [Math.min(low - pad, usual?.[0] ?? Infinity), Math.max(high + pad, usual?.[1] ?? -Infinity)];
    const half = 0.0025 * (range[1] - range[0]);
    const curve = sample(range, v => lines.reduce((sum, l) => sum + l.atoms.length / (1 + ((v - l.value) / half) ** 2), 0), 2500);
    const top = Math.max(...curve.map(c => c[1])) * 1.05;
    draw(node, size => {
        // Large shifts on the left, as usual
        const f = frame(size, [12, 12, 24, 40], [range[1], range[0]], [0, top]);
        for (const v of ticks(range, size.width / 60)) f.tickX(v, +v.toFixed(3));
        f.labelX('Chemical shift (ppm)');
        f.curve(curve, 'qc-absorption');
        // Write the numbers where there is room
        let last = Infinity;
        for (const { value, atoms, title } of lines) {
            f.stick(value, atoms.length, title, { mouseenter: () => highlight(atoms), mouseleave: () => highlight([]) });
            if (last - f.x(value) < 40) continue;
            last = f.x(value);
            f.add('text', { x: Math.min(Math.max(last, 20), size.width - 20), y: 14, 'text-anchor': 'middle', class: 'qc-tick' }, fixed(value, usual?.[1] < 50 ? 2 : 1));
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
    draw(node, size => {
        const f = frame(size, [12, 12, 10, 40], [-end, end], [-top, top]);
        for (const v of ticks([-end, end], size.width / 60)) f.tickX(v, fixed(v, end < 0.5 ? 2 : end < 5 ? 1 : 0));
        f.labelX('Magnetic field from the center (mT)');
        f.curve(curve, 'qc-absorption');
        return f.parts;
    });
}
