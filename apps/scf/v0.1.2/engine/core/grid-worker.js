// Worker that counts the points of the integration grids of a molecule, for the menu of grids.
// Takes { atoms: [{ Z, x, y, z }] in bohr, levels, accuracy as for makeGrid } and sends
// { level, count } for each, or nothing if it cannot.

import { loadMolecule } from './basis.js';
import { makeGrid } from './grid.js';
import { loadKernels, scoped } from './native.js';

self.onmessage = async ({ data: { atoms, levels, accuracy } }) => {
    await loadKernels();
    // The weights only need to know where the atoms are
    const bare = atoms.map(a => ({ ...a, charge: 0, ghost: true }));
    for (const level of levels) {
        const count = scoped(() => {
            loadMolecule(bare, { groups: [] }, { n: 0, fits: [], values: [], first: [] }, {});
            return makeGrid(bare, level, { accuracy }).total;
        });
        self.postMessage({ level, count });
    }
};
