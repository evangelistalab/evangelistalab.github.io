// Checks where a PDF file from ui/pdf.js says that its objects are, and how long the drawing is:
//   node apps/scf/tests/pdf.mjs

import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';

const code = readFileSync(new URL('../ui/pdf.js', import.meta.url), 'utf8');
const { pdf } = await import(`data:text/javascript,${encodeURIComponent(code)}`);

const file = pdf([
    { text: 'Δε (10⁻³ L)', x: 9, y: 9, size: 12, fill: [0, 0, 0] }, { circle: [5, 5, 2], fill: [1, 0, 0] },
    { points: [[0, 0], [9, 9]], stroke: [0, 0, 1], dash: [2, 1] },
], { width: 90, height: 60, title: 'C₂' });
const table = Number(file.match(/startxref\n(\d+)/)[1]);
const starts = Array.from(file.slice(table).matchAll(/^(\d{10}) 00000 n $/gm), m => Number(m[1]));
const [, length, stream] = file.match(/Length (\d+) >>\nstream\n([^]*)\nendstream/);

assert(file.startsWith('xref', table));
assert.equal(starts.length, 8);
starts.forEach((at, k) => assert(file.startsWith(`${k + 1} 0 obj`, at)));
assert.equal(Number(length), stream.length);
assert(Array.from(file).every(c => c.charCodeAt(0) < 128));
console.log('The PDF file is right.');
