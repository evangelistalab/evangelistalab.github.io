// Which surface of a field holds a given share of the electrons, for fields on the grid of the 3D view.

import { autoiso } from '../engine/index.js';

const MARGIN = 0.1;             // bohr that a surface has to stick out of the ball of an atom to be seen
const EDGE = 0.6;               // of the isovalue: with more at an edge of the box, the surface may go on outside

const known = new WeakMap();    // field → what autoiso returns for it

// The surface to draw for a share, or with a level. kind: { square, total }, as for autoiso. balls: [{ position, radius }] of
// the atoms, from the center of the box. Returns { level, share, reach: how far it goes from the center, cut: does it leave
// the box? }. The share is larger than that asked for if the balls would hide the surface.
export function findContour(field, box, { share = null, level = null, balls = [], ...kind }) {
    const { half, size } = box;
    // Another share of the same field takes no time
    if (!known.has(field)) known.set(field, autoiso(field, box, kind));
    const { isovalueOf, shareOf } = known.get(field);
    level ??= isovalueOf(share);
    const last = size - 1;
    const steps = half.map(h => Float64Array.from({ length: size }, (_, i) => h * (i - size / 2) / (size / 2)));
    const isHidden = (x, y, z) => balls.some(({ position: p, radius }) => (x - p.x) ** 2 + (y - p.y) ** 2 + (z - p.z) ** 2 < (radius + MARGIN) ** 2);
    // Calls act(value, x, y, z, is it at an edge?) for the points with a value of at least some limit
    const visit = (limit, act) => {
        for (let k = 0, q = 0; k < size; k++) for (let j = 0; j < size; j++) for (let i = 0; i < size; i++, q++) {
            const a = Math.abs(field[q]);
            if (a >= limit) act(a, steps[0][i], steps[1][j], steps[2][k], i === 0 || j === 0 || k === 0 || i === last || j === last || k === last);
        }
    };
    let seen = false;
    visit(level, (a, x, y, z) => { seen ||= !isHidden(x, y, z); });
    if (!seen) {
        let most = 0;
        visit(0, (a, x, y, z) => { if (a > most && !isHidden(x, y, z)) most = a; });
        if (most) level = Math.min(level, most / 2);
    }
    let [reach, cut] = [0, false];
    visit(EDGE * level, (a, x, y, z, atEdge) => {
        cut ||= atEdge;
        if (a >= level) reach = Math.max(reach, Math.hypot(x, y, z));
    });
    return { level, share: shareOf(level), reach, cut };
}
