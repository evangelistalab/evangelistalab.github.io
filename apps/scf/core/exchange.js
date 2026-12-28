// Which atoms of a molecule are the same on average, as it goes from one shape to another: those that can
// trade places without a change of the bonds or the configuration. The three hydrogens of a methyl group
// can, and those of a CH₂ group too, unless something chiral is in the same molecule: then the shapes
// where they have traded places have other energies, and the two stay different.

import { flat } from './flexible.js';

const STEPS = 20000;                    // of a search, before it gives up

// flexible: a Flexible. Returns
//
//   swaps, permutations that generate all others: atom i goes to swap[i];
//   mirrored, can the molecule turn into its mirror image?
export function findExchange(flexible) {
    const { atoms, next, centers, planes, axes } = flexible;
    const x = flat(atoms);
    const n = atoms.length;
    const kinds = kindsOf(atoms, next);

    // From one end to the other along the bonds, and which conditions are complete with each atom
    const order = [];
    const seen = new Set();
    for (let first = 0; first < n; first++) {
        if (seen.has(first)) continue;
        const front = new Set([first]);
        for (const i of front) for (const j of next[i]) front.add(j);
        for (const i of front) {
            seen.add(i);
            order.push(i);
        }
    }
    const place = order.reduce((list, i, k) => { list[i] = k; return list; }, []);
    const conditions = order.map(() => []);
    const add = (some, test) => conditions[Math.max(...some.map(i => place[i]))].push(test);
    // hand: 1, or −1 for a permutation that leads to the mirror image
    for (const { atom, some, sign } of centers) add([atom, ...some], (to, hand) => flexible.senseOf(x, to[atom], some.map(i => to[i])) * sign * hand > 0);
    for (const { ends, sign } of planes) add(ends, to => flexible.cosine(x, ends.map(i => to[i])) * sign > 0);
    for (const { ends, sign } of axes) add(ends, (to, hand) => flexible.twist(x, ends.map(i => to[i])) * sign * hand > 0);

    // A permutation that keeps the first k atoms in order and sends the next one to target, or null
    function find(k, target, hand) {
        const to = new Array(n).fill(-1);
        const used = new Set();
        let steps = 0;
        const go = at => {
            if (at === n) return true;
            if (++steps > STEPS) return false;
            const i = order[at];
            const known = next[i].filter(j => place[j] < at);
            const options = at < k ? [i] : at === k ? [target] : known.length ? next[to[known[0]]] : order;
            for (const j of options) {
                if (used.has(j) || kinds[j] !== kinds[i] || !known.every(a => next[to[a]].includes(j))) continue;
                to[i] = j;
                used.add(j);
                if (conditions[at].every(test => test(to, hand)) && go(at + 1)) return true;
                used.delete(j);
                to[i] = -1;
            }
            return false;
        };
        return go(0) ? to : null;
    }

    const swaps = [];
    for (let k = 0; k < n; k++) {
        for (const j of order.slice(k + 1)) {
            if (kinds[j] !== kinds[order[k]]) continue;
            const swap = find(k, j, 1) ?? find(k, j, -1);
            if (swap) swaps.push(swap);
        }
    }
    return { swaps, mirrored: order.some(j => kinds[j] === kinds[order[0]] && find(0, j, -1)) };
}

// Numbers that are the same for atoms with the same neighbors, as far as one goes along the bonds
function kindsOf(atoms, next) {
    let kinds = atoms.map(a => a.symbol);
    for (let count = 0; ;) {
        const text = kinds.map((kind, i) => `${kind} ${next[i].map(j => kinds[j]).sort().join()}`);
        const all = [...new Set(text)].sort();
        kinds = text.map(t => all.indexOf(t));
        if (all.length === count) return kinds;
        count = all.length;
    }
}

// Means of values over things that trade places. trade(k, swap) tells which one k goes to
function means(values, swaps, trade) {
    const parent = values.map((_, k) => k);
    const root = k => {
        let top = k;
        while (parent[top] !== top) top = parent[top] = parent[parent[top]];
        return top;
    };
    for (const swap of swaps) values.forEach((_, k) => { parent[root(k)] = root(trade(k, swap)); });
    const sums = new Map();
    values.forEach((v, k) => {
        const [sum, count] = sums.get(root(k)) ?? [0, 0];
        sums.set(root(k), [sum + v, count + 1]);
    });
    return values.map((_, k) => {
        const [sum, count] = sums.get(root(k));
        return sum / count;
    });
}

// Values of the atoms, each replaced by the mean over all atoms that it trades places with
export const averageAtoms = (values, { swaps }) => means(values, swaps, (i, swap) => swap[i]);

// The same for values of pairs, a list of rows
export function averagePairs(rows, { swaps }) {
    const n = rows.length;
    const flatRows = means(rows.flat(), swaps, (k, swap) => swap[Math.floor(k / n)] * n + swap[k % n]);
    return rows.map((_, i) => flatRows.slice(i * n, (i + 1) * n));
}
