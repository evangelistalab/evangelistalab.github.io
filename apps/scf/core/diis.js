// Pulay's DIIS: the combination of previous Fock matrices with the smallest error

import { axpy, dot, solve } from './linalg.js';

export class Diis {
    constructor(size = 8) {
        this.size = size;
        this.history = [];
    }

    extrapolate(F, error) {
        this.history.push({ F, error, overlaps: new Map() });
        if (this.history.length > this.size) this.history.shift();
        for (;;) {
            const h = this.history;
            const k = h.length;
            if (k === 1) return F;
            const scale = overlap(h[k - 1], h[k - 1]) || 1;
            const c = solve(Array.from({ length: k + 1 }, (_, i) => Array.from({ length: k + 2 }, (__, j) => {
                if (j === k + 1) return i === k ? 1 : 0;
                if (i === k || j === k) return i === j ? 0 : 1;
                return overlap(h[Math.max(i, j)], h[Math.min(i, j)]) / scale;
            })));
            if (c?.every(x => Math.abs(x) < 1e4)) {
                const out = new Float64Array(F.length);
                h.forEach((s, i) => axpy(c[i], s.F, out));
                return out;
            }
            h.shift();
        }
    }
}

// Product of the errors of two entries, kept with the later one
function overlap(a, b) {
    if (!a.overlaps.has(b)) a.overlaps.set(b, dot(a.error, b.error));
    return a.overlaps.get(b);
}
