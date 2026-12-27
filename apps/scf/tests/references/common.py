# What the scripts in this folder share. Each makes a file with the values that run.mjs
# expects from the app, using the program in its name:
#
#   python3 with_pyscf.py [kind ...]        pip install pyscf
#   python3 with_psi4.py [kind ...]         conda install -c conda-forge psi4 dftd3-python
#   python3 with_dftd3.py                   pip install dftd3
#   XTB=... python3 with_xtb.py              https://github.com/grimme-lab/xtb/releases
#
# Without kinds, they repeat all, which takes a while. The basis sets are the app's own, and the
# integrals are fitted with the same set, but nothing else comes from the app. A case is
# 'molecule basis method'.

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
MOLECULES = json.loads((HERE.parent / 'molecules.json').read_text())
FITTING = 'def2-universal-jkfit'
BOHR = 0.529177210903
DEBYE = 2.541746473
ROTATORY = 1e4 * DEBYE**2  # 10⁻⁴⁰ esu² cm² in 1 e² bohr²
EV = 27.211386245988


# { symbol: { shells: [[l, exponents, coefficients], ...], ecp } } of a basis set of the app
def basis_set(name, molecule):
    folder = HERE.parent if name == 'high-l' else HERE.parent.parent / 'basis'
    entries = json.loads((folder / f'{name}.json').read_text())
    return {atom.split()[0]: entries[atom.split()[0]] for atom in MOLECULES[molecule]['atoms'].split(';')}


# Values of a symmetric tensor, from the smallest to the largest size
def principal(tensor):
    values = np.linalg.eigvalsh(tensor)
    return values[np.argsort(abs(values))]


# States with transitions from the 1s orbitals of an element only, from the matrices A and B of
# the response equations among them, energy differences included: [energy in eV, oscillator
# strength] of the lowest ones, without dipoles of the transitions for triplets
def core_states(A, B, dipoles, tamm, count=8):
    if tamm:
        energies, vectors = np.linalg.eigh(A)
    else:                               # (A − B)^½ (A + B) (A − B)^½ T = ω² T, X + Y = (A − B)^½ T / √ω
        values, U = np.linalg.eigh(A - B)
        root = (U * np.sqrt(values)) @ U.T
        squares, T = np.linalg.eigh(root @ (A + B) @ root)
        energies = np.sqrt(squares)
        vectors = root @ T / np.sqrt(energies)
    strengths = np.zeros(len(energies)) if dipoles is None else 2 / 3 * energies * ((dipoles @ vectors)**2).sum(0)
    return [[e * EV, f] for e, f in zip(energies, strengths)][:count]


# Numbers of the 1s orbitals of an element, from the overlaps of the orbitals C with the basis
# functions 1s
def core_orbitals(C, S, functions):
    shares = ((S[functions] @ C)**2).sum(0)
    return np.sort(np.argsort(-shares)[:len(functions)])


# Raman activities in Å⁴/u and depolarization ratios, from the derivatives of the polarizability
# (3 × 3 × coordinates, bohr²) and modes in columns, displacements in 1/√u
def scattering(derivatives, modes):
    a = np.einsum('klx,xn->nkl', derivatives, modes)
    mean = np.einsum('nkk->n', a) / 3
    rest = a - mean[:, None, None] * np.eye(3)
    anisotropy = 1.5 * np.einsum('nkl,nkl->n', rest, rest)
    return BOHR**4 * (45 * mean**2 + 7 * anisotropy), 3 * anisotropy / (45 * mean**2 + 4 * anisotropy)


def traceless(tensor):
    return tensor - np.eye(3) * np.trace(tensor) / 3


# g-factor and quadrupole moment (barn) of the isotopes that the app chooses
NUCLEI = {'H': (5.585695, 0.00286), 'C': (1.404738, None), 'N': (0.403573, 0.02044), 'O': (-0.757417, -0.0256), 'Cl': (0.5478, -0.0817)}


# Coupling constant in MHz and asymmetry, from the second derivatives of the potential
def quadrupole_coupling(symbol, derivatives):
    moment = NUCLEI[symbol][1]
    if not moment:
        return {}
    x, y, z = principal(derivatives)
    return {'coupling': 234.96478 * moment * z, 'asymmetry': (x - y) / z if abs(z) > 1e-3 else None}


# Numbers with 11 digits, and lists instead of arrays
def plain(value):
    if isinstance(value, dict):
        return {k: plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [plain(v) for v in value]
    if isinstance(value, (float, np.floating)):
        return 0 if abs(value) < 1e-10 else float(f'{value:.11g}')
    return value if value is None else int(value)


# Do all cases of the kinds asked for, and keep the others in the file. cases: { function: keys }
def write(program, cases):
    file = HERE / f'{program}.json'
    known = {f.__name__: f for f in cases}
    chosen = sys.argv[1:] or list(known)
    if set(chosen) - set(known):
        sys.exit(f'The kinds are {", ".join(known)}.')
    for kind in chosen:
        found = {}
        for key in cases[known[kind]]:
            found[key] = plain(known[kind](key))
            print(kind, key, flush=True)
        values = json.loads(file.read_text()) if file.exists() else {}
        values = {k: found if k == kind else values[k] for k in known if k == kind or k in values}
        lines = [f'"{k}": {{\n' + ',\n'.join(f'{json.dumps(key)}: {json.dumps(v, allow_nan=False)}' for key, v in of.items()) + '\n}' for k, of in values.items()]
        file.write_text('{\n' + ',\n'.join(lines) + '\n}\n')
