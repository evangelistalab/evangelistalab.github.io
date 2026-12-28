// The geometry in the text box: a line "symbol x y z" for each atom, in Å.

import { ELEMENTS } from '../engine/index.js';

const [FEWEST, MOST] = [4, 8];          // decimals

export const distanceOf = (a, b) => Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);

export function parseGeometry(text) {
    let lines = text.split('\n').map(s => s.trim());
    if (/^\d+$/.test(lines[0])) lines = lines.slice(2);         // xyz file header
    const atoms = lines.filter(Boolean).map(line => {
        const [name, ...rest] = line.split(/[\s,]+/);
        const symbol = name[0].toUpperCase() + name.slice(1).toLowerCase();
        const [x, y, z] = rest.map(Number);
        if (!ELEMENTS.includes(symbol)) throw new Error(`"${name}" is not an element from H to Rn.`);
        if (![x, y, z].every(Number.isFinite)) throw new Error(`Expected "symbol x y z", found "${line}".`);
        return { symbol, x, y, z };
    });
    if (!atoms.length) throw new Error('Enter at least one atom.');
    return atoms;
}

const positions = atoms => atoms.flatMap(a => [a.x, a.y, a.z]);

// Decimals that write all positions as they are
function decimalsOf(atoms) {
    let decimals = FEWEST;
    while (decimals < MOST && positions(atoms).some(v => Math.abs(v - v.toFixed(decimals)) > 1e-10)) decimals++;
    return decimals;
}

// Are these the same atoms, but for rounding?
export const sameGeometry = (a, b) => a.length === b.length && a.every(({ symbol, x, y, z }, i) => symbol === b[i].symbol
    && Math.max(Math.abs(x - b[i].x), Math.abs(y - b[i].y), Math.abs(z - b[i].z)) < 1e-5);

// Text with the decimal points in line, and two characters for the symbols
export function formatGeometry(atoms, decimals = decimalsOf(atoms)) {
    const write = v => (Number(v.toFixed(decimals)) || 0).toFixed(decimals);     // no −0
    const width = Math.max('-0.'.length + decimals, ...positions(atoms).map(v => write(v).length));
    return atoms.map(a => [a.symbol.padEnd(2), ...[a.x, a.y, a.z].map(v => write(v).padStart(width))].join(' ')).join('\n');
}
