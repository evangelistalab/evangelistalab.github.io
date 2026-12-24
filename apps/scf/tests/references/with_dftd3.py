# Reference values of the dispersion correction from simple-dftd3; see common.py

import numpy as np
from dftd3.interface import DispersionModel, RationalDampingParam

from common import BOHR, MOLECULES, write

NUMBERS = {'H': 1, 'C': 6, 'O': 8, 'P': 15, 'Cl': 17, 'Fe': 26, 'I': 53, 'Xe': 54, 'La': 57, 'Au': 79}


# key: 'molecule method'
def dispersion(key):
    molecule, method = key.split()
    atoms = [atom.split() for atom in MOLECULES[molecule]['atoms'].split(';')]
    model = DispersionModel(np.array([NUMBERS[a[0]] for a in atoms]), np.array([[float(x) for x in a[1:]] for a in atoms]) / BOHR)
    damping = RationalDampingParam(method=method, atm=False)
    found = model.get_dispersion(damping, grad=True)
    size = 3 * len(atoms)
    return {'energy': float(found['energy']), 'gradient': found['gradient'], 'hessian': np.reshape(model.get_hessian(damping)['hessian'], (size, size))}


CASES = {dispersion: ['ch3cl b3lyp', 'hi pbe', 'ch4-dimer hf', *(f'mixture {f}' for f in ['hf', 'pbe', 'blyp', 'r2scan', 'pbe0', 'b3lyp', 'cam-b3lyp'])]}

if __name__ == '__main__':
    write('dftd3', CASES)
