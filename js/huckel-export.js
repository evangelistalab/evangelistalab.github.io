// Exports for the Hückel playground: the Hückel matrix and the results as CSV,
// and a standalone NumPy script that reproduces the calculation. All take the
// result of solve() from huckel-core.js.

import { ATOM_TYPES, atomName, describeType, energyLabel } from './huckel-core.js';

const BOM = '﻿';                   // lets Excel read α and β as UTF-8
const num = (v, digits = 6) => String(+v.toFixed(digits));
const names = r => r.types.map(atomName);
const quote = v => `"${String(v).replace(/"/g, '""')}"`;

// M as a square table with atom names along both edges
export function matrixCSV(r) {
    const atoms = names(r);
    const rows = [['', ...atoms].join(',')];
    r.M.forEach((row, i) => rows.push([atoms[i], ...row.map(v => num(v))].join(',')));
    return BOM + rows.join('\n') + '\n';
}

// Three tables separated by blank lines: orbitals, atoms, bonds
export function resultsCSV(r) {
    const atoms = names(r);
    const lines = [];
    lines.push(`"Hückel results: ${atoms.length} atoms, ${r.electrons} π electrons, charge ${r.charge}"`);
    lines.push('Energies are E = α + xβ (β < 0). Occupations share the electrons of a partly filled degenerate level evenly.');
    lines.push('');
    lines.push('Orbitals');
    lines.push(['orbital', 'x', 'energy', 'occupation', ...atoms].join(','));
    r.orbitals.forEach((o, k) => {
        lines.push([`psi${k + 1}`, num(o.x), energyLabel(o.x), num(o.n, 4), ...o.c.map(v => num(v))].join(','));
    });
    lines.push('');
    lines.push('Atoms');
    lines.push(['atom', 'structure', 'h', 'pi electrons supplied', 'pi population', 'net pi charge'].join(','));
    r.types.forEach((t, i) => {
        const p = ATOM_TYPES[t];
        lines.push([atoms[i], quote(p.structure), num(p.h), p.electrons, num(r.populations[i]), num(r.charges[i])].join(','));
    });
    lines.push('');
    lines.push('Bonds');
    lines.push(['atom 1', 'atom 2', 'k', 'bond order'].join(','));
    r.bonds.forEach(([i, j], b) => {
        lines.push([atoms[i], atoms[j], num(r.M[i][j]), num(r.bondOrders[b])].join(','));
    });
    return BOM + lines.join('\n') + '\n';
}

// A script students can run (or paste into a notebook) to check the numbers
export function pythonScript(r) {
    const atoms = names(r);
    const n = atoms.length;
    const width = Math.max(...r.M.flat().map(v => num(v, 4).length), 1);
    const matrixRows = r.M.map(row => `    [${row.map(v => num(v, 4).padStart(width)).join(', ')}],`).join('\n');
    const kinds = [...new Set(r.types)].map(t => `#   ${describeType(t)}`).join('\n');
    return `"""Hückel calculation exported from the Evangelista Lab Hückel Playground.

${n} atoms, ${r.electrons} π electrons, total charge ${r.charge}. Atoms are numbered as
in the playground's Numbering view.

The Hückel Hamiltonian is H = α·1 + β·M, so the orbital energies are E = α + xβ,
where x are the eigenvalues of M. The diagonal of M holds h (α_X = α + hβ) and
bonded atoms get k (β_XY = kβ). Because β < 0, a larger x means a lower energy.
"""
import numpy as np

# Atom parameters used:
${kinds}

atoms = [${atoms.map(a => `"${a}"`).join(', ')}]
Z = np.array([${r.Z.join(', ')}])  # π electrons each atom supplies
charge = ${r.charge}

M = np.array([
${matrixRows}
], dtype=float)


def occupations(x, electrons, tol=1e-6):
    """Fill orbitals from the lowest energy (largest x) up, two electrons each.
    Electrons in a partly filled degenerate level are shared evenly."""
    n = np.zeros_like(x)
    left, i = electrons, 0
    while i < len(x) and left > 0:
        j = i
        while j + 1 < len(x) and abs(x[j + 1] - x[i]) < tol:
            j += 1
        d = j - i + 1
        m = min(left, 2 * d)
        n[i:j + 1] = m / d
        left -= m
        i = j + 1
    return n


x, C = np.linalg.eigh(M)
order = np.argsort(-x)            # lowest energy (largest x) first
x, C = x[order], C[:, order]
electrons = Z.sum() - charge
n = occupations(x, electrons)

P = C @ np.diag(n) @ C.T          # charge and bond-order matrix
E_pi = n @ x                      # total π energy is electrons·α + E_pi·β

print(f"E_pi = {electrons}α + {E_pi:.3f}β")
print("\\nOrbital  x (E = α + xβ)  occupation")
for k in range(len(x)):
    print(f"psi{k + 1:<5} {x[k]:9.3f}       {n[k]:.2f}")
print("\\nAtom  π population  net π charge")
for a, z, q in zip(atoms, Z, np.diag(P)):
    print(f"{a:<5} {q:10.3f}  {z - q:12.3f}")
print("\\nBond     bond order")
for i, j in zip(*np.nonzero(np.triu(M, 1))):
    print(f"{atoms[i]}-{atoms[j]:<5} {P[i, j]:8.3f}")
`;
}
