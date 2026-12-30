// Which share of a density the surface with an isovalue encloses, and the other way around.

// Values are sorted by size into bins, STEPS for each factor of two from 2^LOWEST on
const [LOWEST, OCTAVES, STEPS] = [-30, 45, 128];

// For the values of a field at the points of box, as evaluateField returns them. square: is the density the square of the
// field, as for an orbital? If not, it is its size. total: what the density adds up to, or null for the sum over the grid.
// Returns { isovalueOf(share), shareOf(isovalue) }, with shares from 0 to 1. The values are only read here, once.
export function autoiso(values, { half, size }, { square = false, total = null } = {}) {
    const cell = half.reduce((product, h) => product * 2 * h / size, 1);
    const bins = new Float64Array(OCTAVES * STEPS);
    for (const v of values) {
        const a = Math.abs(v);
        const k = Math.floor((Math.log2(a) - LOWEST) * STEPS);
        if (k >= 0) bins[Math.min(k, bins.length - 1)] += (square ? a * a : a) * cell;
    }
    const all = total ?? bins.reduce((sum, v) => sum + v, 0);
    // Both add up what is outside, where the density is smooth: such grids are too coarse for the peaks at the nuclei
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
