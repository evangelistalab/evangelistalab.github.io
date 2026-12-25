# Reference values from Psi4; see common.py

import numpy as np
import psi4
from psi4.driver.procrouting.response.scf_products import TDRSCFEngine
from psi4.driver.procrouting.response.scf_response import tdscf_excitations

from common import BOHR, DEBYE, EV, FITTING, MOLECULES, NUCLEI, ROTATORY, basis_set, core_orbitals, core_states, principal, quadrupole_coupling, traceless, write

ALPHA = 7.2973525643e-3
MHZ = 6.579683920502e9
G_ELECTRON = 2.00231930436

psi4.core.be_quiet()


def in_format(entries, name):
    lines = [f'assign {name}', f'[{name}]', 'spherical', '****']
    potentials = []
    for symbol, entry in entries.items():
        lines.append(f'{symbol} 0')
        for l, exponents, coefficients in entry['shells']:
            lines += [f'{"SPDFGHI"[l]} {len(exponents)} 1.0', *(f'{x} {c}' for x, c in zip(exponents, coefficients))]
        lines.append('****')
        if 'ecp' in entry:
            top = max(l for l, _ in entry['ecp']['semilocal']) + 1
            potentials += [f'{symbol} 0', f'{symbol}-ECP {top} {entry["ecp"]["core"]}']
            for l, terms in [(top, entry['ecp']['local']), *entry['ecp']['semilocal']]:
                potentials += [f'{"spdfghi"[l]} potential', str(len(terms)), *(f'2 {x} {c}' for x, c in terms)]
    return '\n'.join(lines + potentials)


# Set up a molecule, and return it with the name that Psi4 has for the method
def prepare(key):
    name, basis, method = key.split()[:3]
    molecule = MOLECULES[name]
    multiplicity = molecule.get('multiplicity', 1)
    atoms = [atom.split() for atom in molecule['atoms'].split(';')]
    psi4.core.clean()
    psi4.core.clean_options()
    mol = psi4.geometry('\n'.join([
        f'{molecule.get("charge", 0)} {multiplicity}',
        *(' '.join([a[0], *(f'{float(x) / BOHR:.14f}' for x in a[1:])]) for a in atoms),
        'units bohr', 'symmetry c1', 'no_com', 'no_reorient',
    ]))
    psi4.basis_helper(in_format(basis_set(basis, name), 'orbitals'), name='orbitals', set_option=False)
    psi4.basis_helper(in_format(basis_set(FITTING, name), 'fitting'), name='fitting', key='DF_BASIS_SCF', set_option=False)
    psi4.set_options({
        'basis': 'orbitals', 'df_basis_scf': 'fitting', 'scf_type': 'df', 'reference': 'uhf' if multiplicity > 1 else 'rhf',
        'e_convergence': 1e-10, 'd_convergence': 1e-8, 'maxiter': 200, 'save_jk': True,
        'dft_spherical_points': 590, 'dft_radial_points': 99,
    })
    if method.endswith('-d3'):
        # Without the term for three atoms
        return mol, {'name': method.replace('-d3', '-d3bj2b')}
    return mol, {'name': method}


def converged(key):
    mol, method = prepare(key)
    return mol, psi4.energy(**method, molecule=mol, return_wfn=True)[1]


def energy(key):
    _, wfn = converged(key)
    psi4.oeprop(wfn, 'MULLIKEN_CHARGES')
    up, down = wfn.nalpha(), wfn.nbeta()
    spin = None
    if up != down:
        among = wfn.Ca_subset('AO', 'OCC').np.T @ wfn.S().np @ wfn.Cb_subset('AO', 'OCC').np
        spin = (up - down) / 2 * ((up - down) / 2 + 1) + down - np.sum(among**2)
    return {
        'energy': wfn.energy(), 'dipole': np.array(wfn.variable('SCF DIPOLE')) * DEBYE, 'mulliken': wfn.variable('MULLIKEN CHARGES'),
        's2': spin, 'orbitals': np.sort(wfn.epsilon_a().np)[:up + 1],
    }


def gradient(key):
    mol, method = prepare(key)
    values, wfn = psi4.gradient(**method, molecule=mol, return_wfn=True)
    return {'energy': wfn.energy(), 'gradient': values.np}


def vibrations(key):
    mol, method = prepare(key)
    psi4.set_options({'t': 298.15, 'p': 101325, 'findif__points': 5})
    # Psi4 1.11 leaves rotations out of the second derivatives of the dispersion energy, so
    # take them from the gradients of the total one
    if '-d3' in key:
        method['dertype'] = 1
    _, wfn = psi4.frequency(**method, molecule=mol, return_wfn=True)
    # Without rotations, also where the forces do not vanish
    found = psi4.driver.vibanal_wfn(wfn, project_trans=True, project_rot=True)
    chosen = np.array(found['TRV'].data) == 'V'
    omega = np.array(found['omega'].data)[chosen]
    out = {
        'hessian': wfn.hessian().np, 'frequencies': omega.real - omega.imag,
        'thermochemistry': {name: psi4.core.variable(label) for name, label in [('zpe', 'ZPVE'), ('enthalpy', 'ENTHALPY CORRECTION')]},
    }
    if wfn.has_variable('SCF DIPOLE GRADIENT'):
        out['dipoles'] = wfn.variable('SCF DIPOLE GRADIENT').np.T
        out['intensities'] = np.array(found['IR_intensity'].data)[chosen]
    if key.endswith(' hf') and wfn.nalpha() == wfn.nbeta():
        out['polarizability'] = polarizability(wfn)
    return out


def polarizability(wfn):
    occupied, virtual = [wfn.Ca_subset('SO', name) for name in ('OCC', 'VIR')]
    dipoles = [psi4.core.triplet(occupied, M, virtual, True, False, False) for M in psi4.core.MintsHelper(wfn.basisset()).ao_dipole()]
    changes = wfn.cphf_solve(dipoles, 1e-9, 50, 0)
    return -np.array([[4 * np.vdot(a.np, b.np) for a in dipoles] for b in changes])


# How the polarizability changes when the atoms move
def raman(key, step=5e-3):
    def at(coordinate, shift):
        mol, method = prepare(key)
        X = mol.geometry().np.copy()
        X.flat[coordinate] += shift
        mol.set_geometry(psi4.core.Matrix.from_array(X))
        mol.update_geometry()
        return polarizability(psi4.energy(**method, molecule=mol, return_wfn=True)[1])

    count = 3 * prepare(key)[0].natom()
    return {'derivatives': np.array([(at(x, step) - at(x, -step)) / (2 * step) for x in range(count)]).transpose(1, 2, 0).reshape(9, -1)}


# Lowest 7 states of each spin, [energy in eV, oscillator strength]
# With exchange at long range, the residuals stay above 1e-6
def excitations(wfn, key, **options):
    return tdscf_excitations(wfn, states=12, tda=key.endswith('tda'), r_convergence=5e-6, maxiter=200, **options)


def excited(key):
    _, wfn = converged(key)
    kinds = [('singlet', 'NONE'), ('triplet', 'ONLY')] if wfn.nalpha() == wfn.nbeta() else [('both', 'NONE')]
    out = {}
    for name, triplets in kinds:
        found = sorted([float(s['EXCITATION ENERGY']) * EV, float(s['OSCILLATOR STRENGTH (LEN)'])] for s in excitations(wfn, key, triplets=triplets))
        out[name] = [[e, 0.0 if name == 'triplet' else f] for e, f in found][:7]
    return out


# States with a hole in the 1s orbitals of the element in the last word of the key, for closed shells
def edge(key):
    mol, wfn = converged(key)
    theory, symbol = key.split()[3:]
    basis = wfn.basisset()
    first = [basis.shell_to_basis_function(basis.shell_on_center(i, 0)) for i in range(mol.natom()) if mol.symbol(i).upper() == symbol.upper()]
    O, V = [wfn.Ca_subset('SO', name).np for name in ('OCC', 'VIR')]
    core = core_orbitals(O, wfn.S().np, first)
    dipoles = np.sqrt(2) * np.array([O[:, core].T @ M.np @ V for M in psi4.core.MintsHelper(basis).ao_dipole()]).reshape(3, -1)
    out = {}
    for spin in ('singlet', 'triplet'):
        engine = TDRSCFEngine(wfn, ptype='rpa', triplet=spin == 'triplet')
        units = []
        for i in core:
            for a in range(V.shape[1]):
                units.append(engine.new_vector())
                units[-1].np[i, a] = 1
        plus, minus = [np.array([M.np[core].ravel() for M in found]) for found in engine.compute_products(units)[:2]]
        out[spin] = core_states((plus + minus) / 2, (plus - minus) / 2, None if spin == 'triplet' else dipoles, theory == 'tda')
    return out


# Energies and rotatory strengths
def dichroism(key):
    _, wfn = converged(key)
    return sorted([float(s['EXCITATION ENERGY']) * EV, ROTATORY * ALPHA * float(s['ROTATORY STRENGTH (VEL)'])] for s in excitations(wfn, key))[:8]


def properties(key):
    mol, wfn = converged(key)
    psi4.oeprop(wfn, 'LOWDIN_CHARGES', 'MAYER_INDICES', 'WIBERG_LOWDIN_INDICES')
    integrals = psi4.core.MintsHelper(wfn.basisset())
    D, unpaired = wfn.Da().np + wfn.Db().np, wfn.Da().np - wfn.Db().np
    n = mol.natom()
    X = mol.geometry().np
    Z = np.array([mol.Z(i) for i in range(n)])

    # Moments of the electrons, which these integrals count as negative
    first = -np.array([np.vdot(M.np, D) for M in integrals.ao_dipole()])
    second = -symmetric([np.vdot(M.np, D) for M in integrals.ao_quadrupole()])
    masses = np.array([mol.mass(i) for i in range(n)])
    center = masses @ X / masses.sum()
    cloud = second - np.outer(center, first) - np.outer(first, center) + (wfn.nalpha() + wfn.nbeta()) * np.outer(center, center)
    quadrupole = 1.5 * DEBYE * BOHR * traceless(np.einsum('i,ik,il->kl', Z, X - center, X - center) - cloud)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    out = {'extent': np.trace(cloud), 'quadrupole': principal(quadrupole), 'lowdin': wfn.variable('LOWDIN CHARGES')}
    for name in ('MAYER', 'WIBERG LOWDIN'):
        orders = np.array(wfn.variable(f'{name} INDICES'))
        out[name.split()[0].lower()] = [[i, j, orders[i, j]] for i, j in pairs]

    def at_nucleus(i):
        symbol = mol.symbol(i).capitalize()
        # Potential of a unit charge, and its derivatives. The trace of the second ones comes
        # from the density at the nucleus.
        matrices = integrals.ao_multipole_potential(2, list(X[i]))
        others = [j for j in range(n) if j != i]
        d = X[others] - X[i]
        r = np.linalg.norm(d, axis=1)
        derivatives = symmetric([np.vdot(M.np, D) for M in matrices[4:]])
        found = {'density': -np.trace(derivatives) / 4 / np.pi, 'potential': (Z[others] / r).sum() - np.vdot(matrices[0].np, D)}
        found |= quadrupole_coupling(symbol, 3 * np.einsum('i,ik,il->kl', Z[others] / r**5, d, d) - np.eye(3) * (Z[others] / r**3).sum() - traceless(derivatives))
        if unpaired.any():
            own = symmetric([np.vdot(M.np, unpaired) for M in matrices[4:]])
            scale = ALPHA**2 * G_ELECTRON * NUCLEI[symbol][0] / 4 / 1836.15267343 * MHZ / (wfn.nalpha() - wfn.nbeta())
            found['isotropic'] = -scale * 2 / 3 * np.trace(own)
            found['dipolar'] = scale * principal(traceless(own))
        return found

    out['nuclei'] = [None if mol.Z(i) != mol.true_atomic_number(i) else at_nucleus(i) for i in range(n)]
    points = np.array([[5, 1, 2], [-3, 4, -5], [0.5, -6, 3]])
    out['potential'] = {'points': points, 'values': [
        (Z / np.linalg.norm(X - p, axis=1)).sum() - np.vdot(integrals.ao_multipole_potential(0, list(p))[0].np, D) for p in points]}
    return out


# The transition state close to a geometry, with Psi4's own optimizer
def reaction(key):
    mol, method = prepare(key)
    psi4.set_options({'opt_type': 'ts', 'full_hess_every': 1, 'g_convergence': 'gau_verytight', 'geom_maxiter': 50})
    value = psi4.optimize(**method, molecule=mol)
    X = mol.geometry().np
    return {'energy': value, 'distances': np.linalg.norm(X[:, None] - X[None], axis=2)}


# Energies of all molecules together, and of each on its own and with the functions of all
def interaction(key):
    name = key.split()[0]
    parts = MOLECULES[name]['parts']
    out = {'parts': parts, 'energy': converged(key)[1].energy(), 'alone': [], 'inside': []}
    for atoms, charge, multiplicity in parts:
        for kind in ('alone', 'inside'):
            mol, method = prepare(key)
            lines = [f'{charge} {multiplicity}']
            for i, x in enumerate(mol.geometry().np):
                if i in atoms or kind == 'inside':
                    lines.append(' '.join([('' if i in atoms else '@') + mol.symbol(i), *(f'{v:.14f}' for v in x)]))
            some = psi4.geometry('\n'.join([*lines, 'units bohr', 'symmetry c1', 'no_com', 'no_reorient']))
            psi4.set_options({'reference': 'uhf' if multiplicity > 1 else 'rhf'})
            out[kind].append(psi4.energy(**method, molecule=some))
    return out


# Of ωB97X-D
def dispersion(key):
    name, method = key.split()
    assert method == 'wb97x-d'
    mol, _ = prepare(f'{name} def2-svp hf')
    pairs = psi4.driver.EmpiricalDispersion(name_hint='wb97x-d', level_hint='chg')
    return {'energy': pairs.compute_energy(mol), 'gradient': pairs.compute_gradient(mol).np}


def symmetric(values):                  # from xx, xy, xz, yy, yz, zz
    xx, xy, xz, yy, yz, zz = values
    return np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]])


CASES = {
    energy: [f'{m} def2-svp {f}' for m in ['h2o', 'o2', 'nh4+', 'ch2o'] for f in ['hf', 'pbe', 'blyp', 'r2scan', 'pbe0', 'b3lyp', 'cam-b3lyp', 'wb97x-d', 'wb97x-v', 'wb97m-v']]
    + ['ch3cl sto-3g blyp', 'hi def2-tzvp pbe', 'n2 cc-pvtz b3lyp', 'h2o pcseg-2 pbe0', 'ch2o def2-tzvpp hf'],
    gradient: [f'{m} def2-svp {f}' for m in ['h2o', 'ch2o', 'o2', 'hi'] for f in ['hf', 'b3lyp']]
    + [f'ch4-dimer def2-svp {f}-d3' for f in ['hf', 'pbe', 'blyp', 'pbe0', 'b3lyp']] + ['h2o def2-svp cam-b3lyp', 'o2 def2-svp wb97x-d'],
    vibrations: ['h2o def2-svp hf', 'h2o def2-svp hf-d3', 'h2o+ def2-svp hf', 'ch2o def2-svp hf', 'hi def2-svp hf', 'ch3cl def2-svp hf'],
    excited: [f'{m} def2-svp {f} {t}' for m in ['h2o', 'ch2o', 'o2'] for f in ['hf', 'b3lyp'] for t in ['tda', 'full']]
    + ['h2o def2-svp cam-b3lyp tda', 'h2o def2-svp cam-b3lyp full'],
    raman: ['h2o def2-svpd hf', 'ch2o def2-svp hf'],
    edge: ['h2o def2-svp hf full O', 'ch2o def2-svp hf tda C', 'ch2o def2-svp b3lyp full C', 'ch2o def2-tzvp pbe0 full O'],
    dichroism: [f'h2o2 def2-svp {f} {t}' for f in ['hf', 'b3lyp'] for t in ['tda', 'full']] + ['h2o2 def2-svp cam-b3lyp full', 'h2o2+ def2-svp b3lyp full'],
    properties: ['h2o def2-svp hf', 'hi def2-svp b3lyp', 'ch2o def2-tzvp pbe', 'o2 def2-tzvp hf', 'ch3cl def2-svp blyp'],
    reaction: ['hcn-ts def2-svp hf', 'h3-ts def2-svp hf'],
    interaction: ['h2o-dimer def2-svp hf', 'h2o-dimer def2-svp b3lyp', 'ch4-dimer def2-svp b3lyp-d3', 'o2-h2o def2-svp pbe0', 'hi-h2o def2-svp hf'],
    dispersion: ['ch4-dimer wb97x-d', 'ch3cl wb97x-d', 'hi wb97x-d'],
}

if __name__ == '__main__':
    write('psi4', CASES)
