// Checks the surfaces from ui/contours.js with a 1s orbital, for which the numbers are known:
//   node apps/scf/tests/contours.mjs

import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';

const code = readFileSync(new URL('../ui/contours.js', import.meta.url), 'utf8');
const { findContour } = await import(`data:text/javascript,${encodeURIComponent(code)}`);

const size = 64;
const make = (half, value) => Float32Array.from({ length: size ** 3 }, (_, q) => value(
    ...[q % size, Math.floor(q / size) % size, Math.floor(q / size / size)].map((i, k) => half[k] * (i - size / 2) / (size / 2))));
const orbital = z => (x, y, w) => Math.sqrt(z ** 3 / Math.PI) * Math.exp(-z * Math.hypot(x, y, w));
const held = (z, r) => 1 - Math.exp(-2 * z * r) * (1 + 2 * z * r + 2 * (z * r) ** 2);       // inside a sphere
const near = (a, b, limit, what) => assert(Math.abs(a - b) <= limit, `${what}: ${a} and not ${b}`);

const box = { half: [9, 8, 10], size };
const field = make(box.half, orbital(1));
let before = Infinity;
for (const share of [0.5, 0.7, 0.85, 0.95]) {
    const found = findContour(field, box, { square: true, total: 1, share });
    const radius = -Math.log(found.level / orbital(1)(0, 0, 0));
    near(held(1, radius), share, 0.01, 'share');
    near(found.reach, radius, 0.35, 'reach');
    near(found.share, share, 1e-6, 'its own share');
    assert(!found.cut && found.level < before);
    before = found.level;
    // The same as a density of two electrons, and with either sign
    const density = findContour(field.map(v => -2 * v * v), box, { total: 2, share });
    near(density.level, 2 * found.level ** 2, 0.02 * density.level, 'density');
}

// A level that is given
near(findContour(field, box, { square: true, total: 1, level: 0.05 }).share, held(1, -Math.log(0.05 * Math.sqrt(Math.PI))), 0.01, 'share of a level');

// An orbital that is larger than the box
assert(findContour(make([3, 3, 3], orbital(0.5)), { half: [3, 3, 3], size }, { square: true, total: 1, share: 0.85 }).cut);

// A core orbital would be within the ball of its atom
const small = { half: [5, 5, 5], size };
const ball = { position: { x: 0, y: 0, z: 0 }, radius: 0.6 };
const core = make(small.half, orbital(7.6));
assert(findContour(core, small, { square: true, total: 1, share: 0.85 }).reach < 0.6);
const shown = findContour(core, small, { square: true, total: 1, share: 0.85, balls: [ball] });
assert(shown.reach > 0.7 && shown.reach < 1.2 && shown.share > 0.99);
const same = { square: true, total: 1, share: 0.85 };
assert.equal(findContour(field, box, { ...same, balls: [ball] }).level, findContour(field, box, same).level);

// No field at all
assert(Number.isFinite(findContour(new Float32Array(size ** 3), small, { share: 0.85 }).level));

console.log('The surfaces are right.');
