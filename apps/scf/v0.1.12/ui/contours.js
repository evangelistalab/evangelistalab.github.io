// Which surface of a field holds a given share of the electrons, for fields on the grid of the 3D view.

// Values are sorted by size into bins, from 2^LOWEST on
const [LOWEST, OCTAVES, STEPS] = [-30, 45, 128];
const MARGIN = 0.1;             // bohr that a surface has to stick out of the ball of an atom to be seen
const EDGE = 0.6;               // of the isovalue: with more at an edge of the box, the surface may go on outside

const known = new WeakMap();    // field → its spread

// How the density of a field is spread over its values, at the points of box, as of evaluateField. square: is it the square of the
// field? total: what it adds up to, or null for the sum over the grid. Returns { isovalueOf(share), shareOf(isovalue) }, where the
// surface with an isovalue holds a share of the total.
export function spread(field, { half, size }, { square = false, total = null }) {
    const cell = half.reduce((product, h) => product * 2 * h / size, 1);
    const bins = new Float64Array(OCTAVES * STEPS);
    for (const v of field) {
        const a = Math.abs(v);
        const k = Math.floor((Math.log2(a) - LOWEST) * STEPS);
        if (k >= 0) bins[Math.min(k, bins.length - 1)] += (square ? a * a : a) * cell;
    }
    const all = total ?? bins.reduce((sum, v) => sum + v, 0);
    // Both add up what is outside, where the density is smooth: the grid is too coarse for the peaks at the nuclei
    return {
        isovalueOf(share) {
            let [k, rest] = [0, (1 - share) * all];
            while (k < bins.length - 1 && rest > bins[k]) rest -= bins[k++];
            return 2 ** (LOWEST + (k + (bins[k] ? Math.min(1, rest / bins[k]) : 0)) / STEPS);
        },
        shareOf(isovalue) {
            const to = (Math.log2(isovalue) - LOWEST) * STEPS;
            const outside = bins.reduce((sum, v, k) => sum + v * Math.max(0, Math.min(1, to - k)), 0);
            return all ? 1 - outside / all : 0;
        },
    };
}

// The surface to draw for a share, or with a level. kind: as for spread. balls: [{ position, radius }] of the atoms, from the
// center of the box. Returns { level, share, reach: how far it goes from the center, cut: does it leave the box? }. The share
// is larger than that asked for if the balls would hide the surface.
export function findContour(field, box, { share = null, level = null, balls = [], ...kind }) {
    const { half, size } = box;
    // Another share of the same field takes no time
    if (!known.has(field)) known.set(field, spread(field, box, kind));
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
        visit(2 ** LOWEST, (a, x, y, z) => { if (a > most && !isHidden(x, y, z)) most = a; });
        if (most) level = Math.min(level, most / 2);
    }
    let [reach, cut] = [0, false];
    visit(EDGE * level, (a, x, y, z, atEdge) => {
        cut ||= atEdge;
        if (a >= level) reach = Math.max(reach, Math.hypot(x, y, z));
    });
    return { level, share: shareOf(level), reach, cut };
}
