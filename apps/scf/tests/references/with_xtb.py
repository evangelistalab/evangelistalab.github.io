# Reference values of GFN2-xTB and GFN-FF from xtb 6.8.0, whose program the variable XTB names; see common.py

import os
import subprocess
import tempfile
from pathlib import Path

from common import MOLECULES, write

METHODS = {'gfn2': ['--gfn', '2'], 'gfnff': ['--gfnff']}


# key: 'molecule method', and then maybe a solvent
def tight_binding(key):
    name, method, *solvent = key.split()
    molecule = MOLECULES[name]
    atoms = [atom.strip() for atom in molecule['atoms'].split(';')]
    with tempfile.TemporaryDirectory() as folder:
        Path(folder, 'molecule.xyz').write_text(f'{len(atoms)}\n\n' + '\n'.join(atoms) + '\n')
        subprocess.run([os.environ['XTB'], 'molecule.xyz', *METHODS[method], '--grad', '--chrg', str(molecule.get('charge', 0)), '--uhf', str(molecule.get('multiplicity', 1) - 1),
                        *(['--alpb', *solvent] if solvent else [])], cwd=folder, check=True, capture_output=True)
        energy = float(Path(folder, 'energy').read_text().split('\n')[1].split()[1])
        lines = [line for line in Path(folder, 'gradient').read_text().split('\n') if line.strip() and '$' not in line][1 + len(atoms):]
        return {'energy': energy, 'gradient': [[float(x.replace('D', 'E')) for x in line.split()] for line in lines]}


CASES = {tight_binding: ['h2o gfn2', 'h2o2 gfn2', 'ch3cl gfn2', 'hi-h2o gfn2', 'nh4+ gfn2', 'no2 gfn2', 'butane gfn2', 'alanine gfn2', 'alanine gfn2 water', 'alanine gfn2 ethylacetate',
                         'ch3cl gfnff', 'nh4+ gfnff', 'butane gfnff', 'alanine gfnff']}

if __name__ == '__main__':
    write('xtb', CASES)
