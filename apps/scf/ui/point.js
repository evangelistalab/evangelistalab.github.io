// What is known about a geometry: do the forces vanish there, and is it a minimum?

import { all, fixed, plural, svg, wavenumber } from './dom.js';
import { levelOf } from './names.js';
import { kindOfPoint } from '../engine/index.js';

// The energy around each kind of point, as a line with a ball on it
const PICTURES = {
    unknown: ['M3 17H27', null],
    slope: ['M3 3C12 4 14 19 27 19', [13, 7]],
    stationary: ['M3 17H27', [15, 12.5]],
    minimum: ['M3 3C8 24 22 24 27 3', [15, 14]],
    transition: ['M3 20C8 2 22 2 27 20', [15, 2.5]],
    saddle: ['M3 20C8 2 22 2 27 20', [15, 2.5]],
};

export const largestForce = force => (force < 5e-5 ? 'below 0.0001' : fixed(force, 4)) + ' Eh/bohr';

// Modes along which the energy goes down, also if only because of a small numerical error
export const imaginaryOf = modes => modes.filter(m => m.frequency < 0);

// { kind, name, detail } for the result of a calculation and its input, or for null
export function describePoint(result, input) {
    if (!result) return { kind: 'unknown', name: 'Not calculated yet', detail: 'Any calculation tells whether the forces vanish at this geometry.' };
    const { atoms, converged, force, vibrations } = result;
    const level = levelOf(input);
    if (atoms.length === 1) return { kind: 'stationary', name: 'Single atom', detail: 'There is no geometry to optimize.' };
    const kind = kindOfPoint(force, vibrations?.modes);
    const imaginary = imaginaryOf(vibrations?.modes ?? []);
    const describe = {
        unknown: () => ['Forces unknown', converged ? 'They could not be computed.' : 'The SCF did not converge.'],
        slope: () => ['Not a stationary point', `Largest force ${largestForce(force)} for ${level}.`],
        stationary: () => ['Stationary point', 'The forces vanish. Vibrations tell whether it is a minimum.'],
        minimum: () => ['Minimum', `The forces vanish for ${level}, and no vibration is imaginary.`],
        transition: () => ['Transition state', `The forces vanish for ${level}, and the energy goes down along one vibration, of ${wavenumber(imaginary[0].frequency)} cm⁻¹.`],
        saddle: () => ['Saddle point, not a minimum', `The forces vanish for ${level}, but ${plural(imaginary.length, 'vibration is', 'vibrations are')} imaginary.`],
        flat: () => ['Stationary point', `Probably a minimum: ${wavenumber(imaginary[0].frequency)} cm⁻¹ may be a numerical error.`],
    };
    const [name, detail] = describe[kind]();
    return { kind: kind === 'flat' ? 'stationary' : kind, name, detail };
}

// Write it everywhere on the page that shows it
export function showPoint({ kind, name, detail }) {
    const [line, ball] = PICTURES[kind];
    for (const node of all('.qc-point-status')) {
        node.dataset.kind = kind;
        node.querySelector('svg').replaceChildren(svg('path', { d: line }), ...(ball ? [svg('circle', { cx: ball[0], cy: ball[1], r: 3.5 })] : []));
        node.querySelector('strong').textContent = name;
        node.querySelector('span').textContent = detail;
    }
}
