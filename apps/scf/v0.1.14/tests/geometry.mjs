// Checks what the page makes of the text in the box for the geometry, above all that no atom of an xyz file gets lost:
//   node apps/scf/tests/geometry.mjs

import assert from 'node:assert/strict';
import { findOddComment, formatGeometry, parseGeometry, sameGeometry } from '../ui/geometry.js';

const ROWS = 'O 0 0 0\nH 0 0 1\nH 0 1 0';
const water = parseGeometry(ROWS);
assert.deepEqual(water.map(a => a.symbol), ['O', 'H', 'H']);

// What is wrong with a text, as a Mistake
function mistakeIn(text) {
    try {
        parseGeometry(text);
    } catch (err) {
        assert.equal(err.field, 'geometry');
        return err;
    }
    return assert.fail(`This should be a mistake: ${JSON.stringify(text)}`);
}

// The right ones, also with a comment that looks like an atom, and with empty lines around them
for (const text of [`3\nWater\n${ROWS}`, `3\n\n${ROWS}`, `3\nO 0 0 0\n${ROWS}`, `\n 3 \r\nWater\r\n${ROWS}\n\n`, ROWS.replaceAll(' ', ', '), formatGeometry(water)]) {
    assert(sameGeometry(parseGeometry(text), water), text);
}

// Without the line for the comment, the first atom would get lost
const lost = mistakeIn(`3\n${ROWS}`);
assert.equal(lost.message, 'Line 1 says 3 atoms, but there are 2 after the comment in line 2, which looks like an atom.');
assert.equal(lost.line, 1);
assert.equal(lost.repair.label, 'Line 2 is an atom');
assert(sameGeometry(parseGeometry(lost.repair.text), water));

// Another number of atoms, which nothing repairs
for (const [text, message] of [
    [`4\nWater\n${ROWS}`, 'Line 1 says 4 atoms, but there are 3 after the comment in line 2. Correct the number, or remove both lines.'],
    [`2\nWater\n${ROWS}`, 'Line 1 says 2 atoms, but there are 3 after the comment in line 2. Correct the number, or remove both lines.'],
    [`4\n${ROWS}`, 'Line 1 says 4 atoms, but there are 2 after the comment in line 2. Correct the number, or remove both lines.'],
    ['1', 'Line 1 says 1 atom, but there are none after the comment in line 2. Correct the number, or remove both lines.'],
    ['\n2\n\nH 0 0 0', 'Line 2 says 2 atoms, but there is 1 after the comment in line 3. Correct the number, or remove both lines.'],
]) {
    const { message: found, line, repair } = mistakeIn(text);
    assert.deepEqual([found, repair, text.split('\n')[line].trim().length], [message, null, 1]);
}

// A comment that may be an atom is right if the number is, but worth telling
assert.deepEqual([`2\n${ROWS}`, `\n3\nO 0 0 0\n${ROWS}`, `3\nWater\n${ROWS}`, `3\n\n${ROWS}`, ROWS, '', '3'].map(findOddComment), [2, 3, null, null, null, null, null]);
assert.deepEqual(parseGeometry(`2\n${ROWS}`).map(a => a.symbol), ['H', 'H']);

// Several geometries, and mistakes in a line
const second = mistakeIn(`3\nWater\n${ROWS}\n3\nWater\n${ROWS}`);
assert.deepEqual([second.message, second.line], ['Line 6: another geometry begins here. Keep only one of them.', 5]);
assert.equal(mistakeIn('3\n\nO 0 0 0\nH 0 bad 1\nH 0 1 0').message, 'Line 4: y of H must be a number in Å, not “bad”.');
assert.equal(mistakeIn('Water\nO 0 0 0').message, 'Line 1: “Water” is not an element from H to Rn.');
assert.equal(mistakeIn('O 0 0').message, 'Line 1: O needs three numbers x, y and z, in Å.');
assert.equal(mistakeIn(' \n').message, 'Enter at least one atom.');
console.log('The geometries are right.');
