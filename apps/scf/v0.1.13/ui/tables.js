// Tables of the results, with rows that stand for some atoms.

import { $, el } from './dom.js';

// Mark these atoms in the 3D view, with highlight(atoms), while the pointer or the focus is on a row
function pointsAt(row, atoms, highlight) {
    row.classList.add('qc-points');
    row.tabIndex = 0;
    for (const type of ['mouseenter', 'focus']) row.addEventListener(type, () => highlight(atoms));
    for (const type of ['mouseleave', 'blur']) row.addEventListener(type, () => highlight([]));
    return row;
}

// Returns fillTable(id, rows, whenEmpty), with rows [label, value or values, { strong, heading, atoms }]. Those with atoms show
// them in the 3D view.
export const tableWriter = highlight => (id, rows, whenEmpty) => {
    if (!rows.length && whenEmpty) rows = [[whenEmpty, '']];
    $(id).replaceChildren(...rows.map(([label, values, { strong = false, heading = false, atoms } = {}]) => {
        const cells = [values].flat().map(v => el('td', {}, v instanceof Node ? v : String(v)));
        const row = el('tr', { className: strong ? 'qc-total' : heading ? 'qc-subhead' : '' }, el('th', { scope: 'row' }, label), ...cells);
        return atoms ? pointsAt(row, atoms, highlight) : row;
    }));
};
