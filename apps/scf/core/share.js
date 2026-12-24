// How the work and the data of a calculation are shared out among engines

// Give jobs of known costs to equal workers: the part of each job
export function balance(costs, parts) {
    const load = new Float64Array(parts);
    const owner = new Int32Array(costs.length);
    if (parts === 1) return owner;
    for (const k of Array.from(costs, (_, i) => i).sort((a, b) => costs[b] - costs[a])) {
        const p = load.indexOf(Math.min(...load));
        owner[k] = p;
        load[p] += costs[k];
    }
    return owner;
}

// Fitting functions of a part: from, to
export const slice = (naux, part, parts) => [Math.floor(naux * part / parts), Math.floor(naux * (part + 1) / parts)];

// Cut a matrix with a row of naux fitting functions into the slices of all parts, and
// put it together again
export function cut(M, naux, parts) {
    const rows = M.length / naux;
    return Array.from({ length: parts }, (_, part) => {
        const [from, to] = slice(naux, part, parts);
        const piece = new Float64Array(rows * (to - from));
        for (let r = 0; r < rows; r++) piece.set(M.subarray(r * naux + from, r * naux + to), r * (to - from));
        return piece;
    });
}

export function join(pieces, rows, naux) {
    const M = new Float64Array(rows * naux);
    pieces.forEach((piece, part) => {
        const [from, to] = slice(naux, part, pieces.length);
        for (let r = 0; r < rows; r++) M.set(piece.subarray(r * (to - from), (r + 1) * (to - from)), r * naux + from);
    });
    return M;
}

// Pairs i ≥ j of occupied orbitals that a part looks after
export function occupiedPairs(no, part, parts) {
    const out = [];
    for (let i = 0, k = 0; i < no; i++) for (let j = 0; j <= i; j++, k++) if (k % parts === part) out.push([i, j]);
    return out;
}
