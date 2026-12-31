// The geometry in the text box: a line "symbol x y z" for each atom, in Å. An xyz file has two more lines before these: the
// number of atoms, and a comment, which can be empty.

import { plural } from './dom.js';
import { ELEMENTS } from '../engine/index.js';

const [FEWEST, MOST] = [4, 8];          // decimals

export const distanceOf = (a, b) => Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);

const CLOSEST = 0.1;                    // Å between atoms that can be drawn
export const canDraw = atoms => atoms.every((a, i) => atoms.slice(0, i).every(b => distanceOf(a, b) > CLOSEST));

// Something wrong in the input: the field it is in, without its prefix, and for the geometry the number of the line, and
// perhaps a way to repair it, { label, text }, with what a button says and the geometry that it leads to
export class Mistake extends Error {
    constructor(message, field, { line = null, repair = null } = {}) {
        super(message);
        Object.assign(this, { field, line, repair });
    }
}

const isAtom = line => {
    const [name, ...rest] = line.split(/[\s,]+/);
    return ELEMENTS.includes(name[0]?.toUpperCase() + name.slice(1).toLowerCase()) && rest.length >= 3 && rest.slice(0, 3).every(v => Number.isFinite(Number(v)));
};

// The atoms of an xyz file must be as many as its first line says: if not, one could be missing without anybody seeing it
function checkCount([first, comment], rows) {
    const count = Number(first.text);
    const next = rows[count];
    if (next && /^\d+$/.test(next.text)) throw new Mistake(`Line ${next.k + 1}: another geometry begins here. Keep only one of them.`, 'geometry', { line: next.k });
    if (rows.length === count) return;
    const start = `Line ${first.k + 1} says ${plural(count, 'atom')}, but there ${rows.length === 1 ? 'is' : 'are'} ${rows.length || 'none'} after the comment in line ${first.k + 2}`;
    if (rows.length === count - 1 && isAtom(comment?.text ?? '')) {
        const text = [comment, ...rows].map(row => row.text).join('\n');
        throw new Mistake(`${start}, which looks like an atom.`, 'geometry', { line: comment.k, repair: { label: `Line ${comment.k + 1} is an atom`, text } });
    }
    throw new Mistake(`${start}. Correct the number, or remove both lines.`, 'geometry', { line: first.k });
}

// The lines of a text from the first one with something in it, and those of the atoms; isFile: is it an xyz file?
function splitGeometry(text) {
    const all = text.split('\n').map((s, k) => ({ text: s.trim().replaceAll('−', '-'), k }));
    const lines = all.slice(Math.max(all.findIndex(line => line.text), 0));
    const isFile = /^\d+$/.test(lines[0].text);
    return { lines, isFile, rows: lines.slice(isFile ? 2 : 0).filter(line => line.text) };
}

// The number of the comment in an xyz file, from 1 on, if it looks like an atom, or null
export function findOddComment(text) {
    const { lines, isFile } = splitGeometry(text);
    return isFile && isAtom(lines[1]?.text ?? '') ? lines[1].k + 1 : null;
}

export function parseGeometry(text) {
    const { lines, isFile, rows } = splitGeometry(text);
    if (isFile) checkCount(lines, rows);
    const atoms = rows.map(({ text: line, k }) => {
        const complain = message => { throw new Mistake(`Line ${k + 1}: ${message}`, 'geometry', { line: k }); };
        const [name, ...rest] = line.split(/[\s,]+/);
        const symbol = name[0].toUpperCase() + name.slice(1).toLowerCase();
        const [x, y, z] = rest.map(Number);
        if (!ELEMENTS.includes(symbol)) complain(`“${name}” is not an element from H to Rn.`);
        if (rest.length < 3) complain(`${symbol} needs three numbers x, y and z, in Å.`);
        const bad = [x, y, z].findIndex(v => !Number.isFinite(v));
        if (bad >= 0) complain(`${'xyz'[bad]} of ${symbol} must be a number in Å, not “${rest[bad]}”.`);
        return { symbol, x, y, z };
    });
    if (!atoms.length) throw new Mistake('Enter at least one atom.', 'geometry');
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
