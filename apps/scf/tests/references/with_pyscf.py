# Reference values from PySCF, and from its integrals where it has no code for them; see common.py

import numpy as np

from common import BOHR, DEBYE, EV, FITTING, MOLECULES, NUCLEI, ROTATORY, basis_set, core_orbitals, core_states, principal, quadrupole_coupling, scattering, traceless, write

FUNCTIONALS = {
    'pbe': 'pbe,pbe', 'blyp': 'b88,lyp', 'r2scan': 'r2scan', 'pbe0': '.25*HF+.75*pbe,pbe',
    'b3lyp': '.2*HF+.08*slater+.72*b88,.19*vwn_rpa+.81*lyp', 'cam-b3lyp': 'camb3lyp', 'wb97x-d': 'hyb_gga_xc_wb97x_d', 'wb97x-v': 'wb97x_v',
    'wb97m-v': 'wb97m_v',
}
ALPHA = 7.2973525643e-3
MHZ = 6.579683920502e9
G_ELECTRON = 2.00231930436
# Relative permittivity and refractive index
SOLVENTS = {'water': (78.355, 1.3328), 'chloroform': (4.7113, 1.4459), 'toluene': (2.3741, 1.4961)}


# Basis functions and core potentials
def in_format(entries):
    basis = {e: [[l, *zip(x, c)] for l, x, c in entry['shells']] for e, entry in entries.items()}
    ecp = {e: [entry['ecp']['core'], [[l, [[], [], terms]] for l, terms in [(-1, entry['ecp']['local']), *entry['ecp']['semilocal']]]]
           for e, entry in entries.items() if 'ecp' in entry}
    return basis, ecp


# PySCF fits the repulsion at long range on its own, with the metric (P|erf(ωr)/r|Q). The app
# keeps the fit for 1/r, and has J⁻¹ (P|erf(ωr)/r|Q) J⁻¹ between the integrals (P|μν).
def use_same_fit(mf):
    from contextlib import contextmanager
    import scipy.linalg
    from pyscf import df
    fit = mf.with_df
    found = {}

    @contextmanager
    def range_coulomb(omega):
        assert omega > 0
        if omega not in found:
            if fit._cderi is None:
                fit.build()
            root = np.linalg.cholesky(fit.auxmol.intor('int2c2e'))
            with fit.auxmol.with_range_coulomb(omega):
                far = fit.auxmol.intor('int2c2e')
            for _ in range(2):
                far = scipy.linalg.solve_triangular(root, far, lower=True).T
            values, vectors = np.linalg.eigh(far)
            found[omega] = df.DF(mf.mol, fit.auxbasis)
            found[omega]._cderi = np.sqrt(np.maximum(values, 0))[:, None] * (vectors.T @ fit._cderi)
        yield found[omega]

    fit.range_coulomb = range_coulomb


# A converged calculation. key: 'molecule basis method'; field: electric field; start: a
# density to begin with
# C-PCM as in the app, where the potential on the cavity is that of the fitted density. PySCF
# has the exact one.
def continuum(mf, name, fitted):
    from pyscf import df, gto
    from pyscf.solvent.pcm import PCM

    class Fitted(PCM):
        def _coefficients(self):        # J⁻¹ (P|g) for the charges g on the cavity
            aux = df.addons.make_auxmol(self.mol, mf.with_df.auxbasis)
            charges = gto.fakemol_for_charges(self.surface['grid_coords'], expnt=self.surface['charge_exp']**2)
            return aux, np.linalg.solve(aux.intor('int2c2e'), gto.intor_cross('int2c2e', aux, charges))

        def _integrals(self):           # (μν|g)
            if 'fitted' not in self._intermediates:
                aux, coefficients = self._coefficients()
                self._intermediates['fitted'] = df.incore.aux_e2(self.mol, aux, 'int3c2e') @ coefficients
            return self._intermediates['fitted']

        def _get_v(self, dms):
            return np.einsum('mng,xmn->xg', self._integrals(), dms)

        def _get_vmat(self, q):
            return -np.einsum('mng,xg->xmn', self._integrals(), q.reshape(-1, len(self.surface['grid_coords'])))

    cavity = (Fitted if fitted else PCM)(mf.mol)
    cavity.eps = SOLVENTS[name][0]
    cavity.lebedev_order = 23           # 194 points on each sphere
    return mf.PCM(cavity)


# With a fourth word in the key, in this solvent; with a part [atoms, charge, multiplicity], for only
# that, with the functions of all atoms if inside
def converged(key, part=None, inside=False, grid=5, geometry=None, field=None, start=None, gradient=1e-8, fitted=True):
    from pyscf import dft, gto, scf
    name, basis, method, *solvent = key.split()
    solvent = [word for word in solvent if word in SOLVENTS]
    molecule = MOLECULES[name]
    basis, ecp = in_format(basis_set(basis, name))
    atoms, charge, multiplicity = [a.split() for a in molecule['atoms'].split(';')], molecule.get('charge', 0), molecule.get('multiplicity', 1)
    fitting = in_format(basis_set(FITTING, name))[0]
    if part:
        mine, charge, multiplicity = part
        atoms = [[a[0] if i in mine else f'ghost-{a[0]}', *a[1:]] for i, a in enumerate(atoms) if inside or i in mine]
        for functions in (basis, fitting):
            functions.update({f'ghost-{e}': functions[e] for e in list(functions)})
    mol = gto.M(atom='; '.join(map(' '.join, atoms)), charge=charge, spin=multiplicity - 1, basis=basis, ecp=ecp, verbose=0)
    if geometry is not None:
        mol.set_geom_(geometry, unit='Bohr')
    if method == 'hf':
        mf = (scf.uhf.UHF if mol.spin else scf.RHF)(mol)     # scf.UHF has no exchange for one electron
    else:
        mf = (dft.UKS if mol.spin else dft.RKS)(mol)
        mf.xc = FUNCTIONALS[method]
        mf.grids.level = grid
        mf.nlcgrids.level = 1         # enough for 2e-7 Eh
        if inside:                    # PySCF has worse grids for atoms without a charge
            all_atoms = gto.M(atom=molecule['atoms'], charge=charge, spin=None, basis=basis, ecp=ecp, verbose=0)
            for own in (mf.grids, mf.nlcgrids):
                same = type(own)(all_atoms)
                same.level, same.prune = own.level, own.prune
                same.build()
                own.coords, own.weights = same.coords, same.weights
    mf = mf.density_fit(auxbasis=fitting)
    if method != 'hf' and mf._numint.rsh_coeff(mf.xc)[0]:
        use_same_fit(mf)
    if solvent:
        mf = continuum(mf, solvent[0], fitted)
    mf.conv_tol = 1e-12
    mf.conv_tol_grad = gradient
    mf.max_cycle = 200
    if field is not None:
        core = mf.get_hcore() + np.einsum('x,xij->ij', field, mol.intor('int1e_r'))
        mf.get_hcore = lambda *_: core
    mf.kernel(dm0=start)
    if not mf.converged:                # OH has two π orbitals of the same energy
        solver = mf.newton()
        solver.conv_tol_grad = 1e-6
        solver.kernel(mf.mo_coeff, mf.mo_occ)
        assert solver.converged, key
        for name in ('mo_coeff', 'mo_energy', 'mo_occ', 'e_tot'):
            setattr(mf, name, getattr(solver, name))
    return mf


# Density matrix of each spin, and of all electrons
def densities(mf):
    D = mf.make_rdm1()
    return D if mf.mol.spin else np.array([D / 2, D / 2]), D[0] + D[1] if mf.mol.spin else D


def by_atom(mol):
    return [slice(*mol.aoslice_by_atom()[i][2:]) for i in range(mol.natm)]


def energy(key):
    mf = converged(key)
    return {
        # PySCF does not have the dispersion energy of ωB97X-D
        'electronic' if 'wb97x-d' in key else 'energy': mf.e_tot, 'dipole': mf.dip_moment(verbose=0), 'mulliken': mf.mulliken_pop(verbose=0)[1],
        's2': mf.spin_square()[0] if mf.mol.spin else None,
        'orbitals': (mf.mo_energy[0] if mf.mol.spin else mf.mo_energy)[:mf.mol.nelec[0] + 1],
    }


# Energies of all molecules together, and of each on its own and with the functions of all
def interaction(key):
    parts = MOLECULES[key.split()[0]]['parts']
    alone, inside = [[converged(key, part, all_functions).e_tot for part in parts] for all_functions in (False, True)]
    return {'parts': parts, 'energy': converged(key).e_tot, 'alone': alone, 'inside': inside}


# PySCF does not have the derivatives of basis functions with l = 6, nor those with the fit of
# the app for the repulsion at long range
def by_energies(key):
    return 'high-l' in key or key.split()[2] in ('cam-b3lyp', 'wb97x-v', 'wb97m-v')


# Gradient and Hessian of a diatomic molecule from the energy at five distances
def diatomic(key):
    X = converged(key).mol.atom_coords()
    assert len(X) == 2
    r = np.linalg.norm(X[1] - X[0])
    axis = (X[1] - X[0]) / r
    h = 0.02
    E = [converged(key, geometry=np.array([X[0], X[0] + (r + k * h) * axis])).e_tot for k in range(-2, 3)]
    slope = np.dot([1, -8, 0, 8, -1], E) / (12 * h)
    curvature = np.dot([-1, 16, -30, 16, -1], E) / (12 * h * h)
    along = np.outer(axis, axis)
    block = curvature * along + slope / r * (np.eye(3) - along)
    return {'gradient': slope * np.array([-axis, axis]), 'hessian': np.block([[block, -block], [-block, block]])}


def gradient(key):
    if by_energies(key):
        return {'gradient': diatomic(key)['gradient']}
    return {'gradient': forces(converged(key))}


def forces(mf):
    method = mf.nuc_grad_method()
    if hasattr(mf, 'xc'):
        method.grid_response = True
    return method.kernel()


def polarizability(key, step=1e-3, geometry=None):
    start = converged(key, geometry=geometry).make_rdm1()
    values = [[converged(key, geometry=geometry, start=start, field=h * axis).dip_moment(unit='AU', verbose=0) for h in (step, -step)] for axis in np.eye(3)]
    return np.array([(plus - minus) / (2 * step) for plus, minus in values])


# How the polarizability changes when the atoms move, and what that means for the modes
def raman(key, step=5e-3):
    from pyscf.data import elements
    from pyscf.hessian import thermo
    mf = converged(key)
    mol = mf.mol
    X = mol.atom_coords()
    moves = step * np.eye(X.size).reshape(-1, *X.shape)
    slopes = np.array([(polarizability(key, geometry=X + move) - polarizability(key, geometry=X - move)) / (2 * step) for move in moves])
    out = {'derivatives': slopes.transpose(1, 2, 0).reshape(9, -1)}
    if ' hf' in key and mol.natm > 2:
        hessian = mf.Hessian()
        hessian.auxbasis_response = 2
        masses = np.array([elements.COMMON_ISOTOPE_MASSES[elements.charge(mol.atom_pure_symbol(i))] for i in range(mol.natm)])
        mol.atom_mass_list = lambda isotope_avg=False: masses
        found = thermo.harmonic_analysis(mol, hessian.kernel())
        order = np.argsort(np.where(np.imag(found['freq_wavenumber']) != 0, -np.imag(found['freq_wavenumber']), np.real(found['freq_wavenumber'])))
        out['activities'], out['depolarizations'] = scattering(slopes.transpose(1, 2, 0), found['norm_mode'][order].reshape(len(order), -1).T)
    return out


def vibrations(key):
    from pyscf.data import elements
    from pyscf.hessian import thermo
    if by_energies(key):
        return {'hessian': diatomic(key)['hessian']} | ({} if 'high-l' in key else {'polarizability': polarizability(key)})
    mf = converged(key)
    mol = mf.mol
    size = 3 * mol.natm
    X = mol.atom_coords()

    # Slopes of the dipole moment, and of the gradient if needed
    def slopes(q, gradient, step=2e-3):
        values = []
        for h in (step, -step):
            near = converged(key, start=mf.make_rdm1(), geometry=X + h * np.eye(size)[q].reshape(-1, 3))
            values.append((near.dip_moment(unit='AU', verbose=0), forces(near) if gradient else 0))
        return [(p - m) / (2 * step) for p, m in zip(*values)]

    # PySCF's Hessians leave out how the grid of a functional moves with the atoms
    pure = hasattr(mf, 'xc')
    moved = [slopes(q, pure) for q in range(size)]
    dipoles = np.array([dipole for dipole, _ in moved]).T
    if pure:
        hess = np.array([change for _, change in moved]).reshape(mol.natm, 3, mol.natm, 3).transpose(0, 2, 1, 3)
    else:
        hessian = mf.Hessian()
        hessian.auxbasis_response = 2
        hess = hessian.kernel()
    out = {'hessian': hess.transpose(0, 2, 1, 3).reshape(size, size), 'dipoles': dipoles, 'polarizability': polarizability(key)}

    masses = np.array([elements.COMMON_ISOTOPE_MASSES[elements.charge(mol.atom_pure_symbol(i))] for i in range(mol.natm)])
    mol.atom_mass_list = lambda isotope_avg=False: masses
    # The net force constants for a shift of the molecule vanish only with an infinite grid
    for i in range(mol.natm):
        net = hess[i].sum(0)
        hess[i, i] -= (net + net.T) / 2
    modes = thermo.harmonic_analysis(mol, hess)
    frequencies = np.array(modes['freq_wavenumber'])
    if not len(frequencies):            # PySCF needs linear molecules along an axis
        return out
    order = np.argsort(np.where(frequencies.imag != 0, -frequencies.imag, frequencies.real))
    out['frequencies'] = np.where(frequencies.imag != 0, -frequencies.imag, frequencies.real)[order]
    changes = np.einsum('kax,nax->nk', dipoles.reshape(3, -1, 3), modes['norm_mode'])
    out['intensities'] = (974.8801 * (changes**2).sum(1))[order]
    gas = thermo.thermo(mf, modes['freq_au'], 298.15, 101325)
    turns = gas['sym_number'][0]
    out['thermochemistry'] = {
        'zpe': gas['ZPE'][0], 'enthalpy': gas['H_tot'][0] - mf.e_tot,
        'entropy': gas['S_tot'][0] * 2625499.6395 + 8.314462618 * np.log(turns),
    }
    return out


# Lowest 8 states of each spin, [energy in eV, oscillator strength], without those that only
# move the unpaired electron of OH to the other π orbital
def excitations(mf, key, spin):
    states = mf.TDA() if key.endswith(' tda') else mf.TDHF() if ' hf' in key else mf.TDDFT()
    if spin != 'both':
        states.singlet = spin == 'singlet'
    states.exclude_nlc = False
    if hasattr(mf, 'with_solvent'):     # which can only follow with its electrons
        cavity = states.with_solvent.reset()
        cavity.eps = SOLVENTS[key.split()[3]][1]**2
        cavity.build()
    states.nstates = 14
    states.conv_tol = 1e-9
    states.max_cycle = 300
    states.kernel()
    return states


def excited(key):
    mf = converged(key)
    out = {}
    for spin in ['both'] if mf.mol.spin else ['singlet', 'triplet']:
        states = excitations(mf, key, spin)
        strengths = states.oscillator_strength() if spin != 'triplet' else np.zeros(len(states.e))
        out[spin] = [[e * EV, f] for e, f in zip(states.e, strengths) if e * EV > 0.05][:7]
    return out


# States with a hole in the 1s orbitals of the element in the last word of the key
def edge(key):
    from pyscf import tdscf
    mf = converged(key)
    mol = mf.mol
    theory, symbol = key.split()[3:]
    functions = [i for i, (_, atom, shell, _) in enumerate(mol.ao_labels(fmt=False)) if atom == symbol and shell == '1s']
    closed = not mol.spin
    Cs, occupations = (mf.mo_coeff[None], mf.mo_occ[None]) if closed else (mf.mo_coeff, mf.mo_occ)
    r = mol.intor('int1e_r')
    chosen, dipoles, at = [], [], 0
    for C, occupation in zip(Cs, occupations):
        no, nv = np.count_nonzero(occupation), np.count_nonzero(occupation == 0)
        core = core_orbitals(C[:, :no], mf.get_ovlp(), functions)
        chosen += [at + i * nv + a for i in core for a in range(nv)]
        dipoles.append(np.einsum('xpq,pi,qa->xia', r, C[:, core], C[:, no:]).reshape(3, -1))
        at += no * nv
    dipoles = np.sqrt(2 if closed else 1) * np.hstack(dipoles)
    out = {}
    for spin in ['singlet', 'triplet'] if closed else ['both']:
        states = (tdscf.rhf if closed else tdscf.uhf).TDHF(mf)
        states.exclude_nlc = False
        if closed:
            states.singlet = spin == 'singlet'
        products = states.gen_vind(mf)[0]
        units = np.eye(2 * at)          # of X, and then of Y
        A, B = [products(units[[start + k for k in chosen]])[:, chosen].T for start in (0, at)]
        out[spin] = core_states(A, B, None if spin == 'triplet' else dipoles, theory == 'tda')
    return out


# Energies and rotatory strengths, from ⟨0|∇|n⟩ and −⟨0|r × ∇|n⟩
def dichroism(key):
    mf = converged(key)
    states = excitations(mf, key, 'both' if mf.mol.spin else 'singlet')
    products = np.einsum('ni,ni->n', states.transition_velocity_dipole(), -states.transition_magnetic_dipole())
    return [[e * EV, ROTATORY * ALPHA / (2 * e) * p] for e, p in zip(states.e, products) if e * EV > 0.05][:8]


def properties(key):
    from pyscf.data import elements
    mf = converged(key)
    mol = mf.mol
    Ds, D = densities(mf)
    Z, X = mol.atom_charges(), mol.atom_coords()
    masses = np.array([elements.COMMON_ISOTOPE_MASSES[elements.charge(mol.atom_pure_symbol(i))] for i in range(mol.natm)])
    center = masses @ X / masses.sum()
    with mol.with_common_orig(center):
        cloud = np.einsum('kij,ij->k', mol.intor('int1e_rr'), D).reshape(3, 3)
    quadrupole = 1.5 * DEBYE * BOHR * traceless(np.einsum('i,ik,il->kl', Z, X - center, X - center) - cloud)
    out = {'extent': np.trace(cloud), 'quadrupole': principal(quadrupole)}

    values, vectors = np.linalg.eigh(mf.get_ovlp())
    root = (vectors * np.sqrt(values)) @ vectors.T
    S = mf.get_ovlp()
    parts = by_atom(mol)
    out['lowdin'] = [Z[i] - np.trace((root @ D @ root)[p, p]) for i, p in enumerate(parts)]
    pairs = [(i, j) for i in range(mol.natm) for j in range(i + 1, mol.natm)]
    out['mayer'] = [[i, j, 2 * sum(np.sum((P @ S)[parts[i], parts[j]] * (P @ S)[parts[j], parts[i]].T) for P in Ds)] for i, j in pairs]
    out['wiberg'] = [[i, j, 2 * sum(np.sum((root @ P @ root)[parts[i], parts[j]]**2) for P in Ds)] for i, j in pairs]
    out['nuclei'] = [None if mol.atom_nelec_core(i) else at_nucleus(mol, i, D, Ds[0] - Ds[1]) for i in range(mol.natm)]
    if not mol.has_ecp():
        out['hirshfeld'], unpaired = hirshfeld(mol, D, Ds[0] - Ds[1])
        out['spin'] = unpaired if mol.spin else None
    # Orbitals of the same energy can point in any direction, and so does the potential
    if key.split()[0] != 'oh':
        points = np.array([[5, 1, 2], [-3, 4, -5], [0.5, -6, 3]])
        out['potential'] = {'points': points, 'values': [potential(mol, D, p) for p in points]}
    return out


def potential(mol, D, point, skip=None):
    others = [i for i in range(mol.natm) if i != skip]
    distances = np.linalg.norm(mol.atom_coords()[others] - point, axis=1)
    with mol.with_rinv_origin(point):
        return (mol.atom_charges()[others] / distances).sum() - np.einsum('ij,ij', mol.intor('int1e_rinv'), D)


def at_nucleus(mol, i, D, unpaired):
    X = mol.atom_coords()
    symbol = mol.atom_pure_symbol(i)
    value = mol.eval_gto('GTOval', X[i:i + 1])[0]

    def second(P):
        with mol.with_rinv_origin(X[i]):
            half = np.einsum('kij,ij->k', mol.intor('int1e_ipiprinv') + mol.intor('int1e_iprinvip'), P).reshape(3, 3)
        return traceless(half + half.T)

    out = {'density': value @ D @ value, 'potential': potential(mol, D, X[i], skip=i)}
    others = [j for j in range(mol.natm) if j != i]
    d = X[others] - X[i]
    r = np.linalg.norm(d, axis=1)
    out |= quadrupole_coupling(symbol, 3 * np.einsum('i,ik,il->kl', mol.atom_charges()[others] / r**5, d, d)
                               - np.eye(3) * (mol.atom_charges()[others] / r**3).sum() - second(D))
    if mol.spin:
        scale = ALPHA**2 * G_ELECTRON * NUCLEI[symbol][0] / 4 / 1836.15267343 * MHZ / mol.spin
        out['isotropic'] = scale * 8 * np.pi / 3 * (value @ unpaired @ value)
        out['dipolar'] = scale * principal(second(unpaired))
    return out


# Charges and unpaired electrons of the atoms, shared as the densities of the free atoms are
def hirshfeld(mol, D, unpaired):
    from pyscf import dft, gto
    from pyscf.scf import atom_hf
    grid = dft.gen_grid.Grids(mol)
    grid.level = 5
    grid.build()
    free = atom_hf.get_atm_nrhf(mol)
    shares = []
    for i in range(mol.natm):
        *_, C, occupations = free[mol.atom_symbol(i)]
        atom = gto.M(atom=[[mol.atom_symbol(i), mol.atom_coord(i)]], unit='Bohr', basis=mol._basis, spin=None, verbose=0)
        shares.append((atom.eval_gto('GTOval', grid.coords) @ C)**2 @ occupations)
    shares = np.array(shares) / np.maximum(np.sum(shares, axis=0), 1e-30) * grid.weights
    values = mol.eval_gto('GTOval', grid.coords)
    count = [shares @ np.einsum('gi,ij,gj->g', values, P, values) for P in (D, unpaired)]
    return mol.atom_charges() - count[0], count[1]


LEVI_CIVITA = np.zeros((3, 3, 3))
for a, b, c in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
    LEVI_CIVITA[a, b, c], LEVI_CIVITA[a, c, b] = 1, -1


# Derivative of the matrix of one core potential V, at C, by the field. PySCF's own,
# ECPscalar_ignuc, is not antisymmetric, because V does not commute with r. For the results
# not to depend on the origin, V needs the phase of an orbital at C:
#   ½ [⟨(A − C) × r μ| V |ν⟩ − ⟨μ| V |(B − C) × r ν⟩]
def core_potential_phase(mol):
    centers = {i for i in range(mol.natm) if mol.atom_nelec_core(i)}
    assert len(centers) == 1
    C = mol.atom_coord(centers.pop())
    # (r − A) times a Cartesian function has the same exponents, and l + 1
    raised = mol._bas.copy()
    raised[:, 1] += 1
    both = mol.copy()
    both._bas = np.vstack([mol._bas, raised])
    both.cart = True
    V = both.intor('ECPscalar_cart')
    n = mol.nao_cart()
    factor = [np.sqrt(1 / 4 / np.pi), np.sqrt(3 / 4 / np.pi)] + 10 * [1]        # of libcint
    moments = []                        # ⟨r μ| V |ν⟩
    at, up = 0, n
    for shell in range(mol.nbas):
        l, A = mol.bas_angular(shell), mol.bas_coord(shell)
        powers, higher = [[(x, y, k - x - y) for x in range(k, -1, -1) for y in range(k - x, -1, -1)] for k in (l, l + 1)]
        for _ in range(mol.bas_nctr(shell)):
            for i, p in enumerate(powers):
                moments.append([A[q] * V[at + i, :n] + factor[l] / factor[l + 1]
                                * V[up + higher.index(tuple(p[k] + (k == q) for k in range(3))), :n] for q in range(3)])
            at += len(powers)
            up += len(higher)
    turn = mol.cart2sph_coeff()
    N = np.einsum('mp,mkn,nq->kpq', turn, np.array(moments), turn)
    A = np.concatenate([np.tile(mol.atom_coord(i) - C, (p.stop - p.start, 1)) for i, p in enumerate(by_atom(mol))])
    half = 0.5 * np.einsum('kab,ma,bmn->kmn', LEVI_CIVITA, A, N)
    return half - half.transpose(0, 2, 1)


# The potential of a functional on its grids: points, basis functions with their gradients
# there, and for each spin the weighted derivatives of the energy by the density, its
# gradient and that of the kinetic energy, 5 × points
def potentials(mf):
    from pyscf import dft
    if not isinstance(mf, dft.rks.KohnShamDFT):
        return []
    mol, ni = mf.mol, mf._numint
    Ds, D = densities(mf)

    def on_grid(grid, P):
        values = ni.eval_ao(mol, grid.coords, deriv=1)
        return values, [ni.eval_rho(mol, values, M, xctype='MGGA', with_lapl=False) for M in P]

    grid = mf.grids
    values, rho = on_grid(grid, Ds)
    count = {'GGA': 4, 'MGGA': 5}[ni._xc_type(mf.xc)]
    by_density, by_square, *more = ni.eval_xc(mf.xc, [r[:count] for r in rho], spin=1, deriv=1)[1]
    f = []
    for s in (0, 1):
        slopes = 2 * by_square[:, 2 * s] * rho[s][1:4] + by_square[:, 1] * rho[1 - s][1:4]
        f.append(np.array([by_density[:, s], *slopes, more[1][:, s] if count == 5 else 0 * by_density[:, s]]) * grid.weights)
    out = [(grid.coords, values, f)]
    for parameters, factor in ni.nlc_coeff(mf.xc):
        grid = mf.nlcgrids
        values, (rho,) = on_grid(grid, [D])
        slopes = dft.numint._vv10nlc(rho, grid.coords, rho, grid.weights, grid.coords, parameters)[1]
        f = factor * np.array([slopes[0], *(2 * slopes[1] * rho[1:4]), 0 * slopes[0]]) * grid.weights
        out.append((grid.coords, values, [f, f]))
    return out


# For a field along b, a London orbital φ exp(−i g/2) with g = (b × R)·r is φ − i/2 g φ, and
# (p + A) times it −i ∇φ + Π with Π = ½ b × (r − R) φ − ½ g ∇φ. Returns g φ and Π.
def london(mol, points, values, b):
    centers = np.concatenate([np.tile(mol.atom_coord(i), (p.stop - p.start, 1)) for i, p in enumerate(by_atom(mol))])
    axis = np.eye(3)[b]
    g = points @ np.cross(axis, centers).T
    around = np.cross(axis, points[:, None] - centers[None])
    return g * values[0], 0.5 * around.transpose(2, 0, 1) * values[0] - 0.5 * g * values[1:]


# First-order change of the density of each spin with a magnetic field, for London orbitals
# and without the factor i, from the full matrix of the coupled equations
def magnetic_response(mf):
    import scipy.linalg
    from pyscf import df, dft
    mol, n = mf.mol, mf.mol.nao
    x, far, omega = 1, 0, 0                     # of the exchange, x/r + far erf(ωr)/r
    if isinstance(mf, dft.rks.KohnShamDFT):
        omega, total, short = mf._numint.rsh_coeff(mf.xc)
        x, far = (total + short, -short) if omega else (mf._numint.hybrid_coeff(mf.xc), 0)
    Ds, D = densities(mf)
    atom = np.concatenate([np.full(p.stop - p.start, i) for i, p in enumerate(by_atom(mol))])
    between = mol.atom_coords()[atom][:, None] - mol.atom_coords()[atom][None]

    def phases(M):                      # ½ (R_μν × M_μν)
        return 0.5 * np.einsum('kab,mna,bmn->kmn', LEVI_CIVITA, between, M)

    S1 = phases(mol.intor('int1e_r'))
    aux = df.addons.make_auxmol(mol, mf.with_df.auxbasis)
    three = df.incore.aux_e2(mol, aux, 'int3c2e').reshape(n, n, -1)
    three1 = -df.incore.aux_e2(mol, aux, 'int3c2e_ig1', comp=3).reshape(3, n, n, -1)
    metric = scipy.linalg.cho_factor(aux.intor('int2c2e'))
    exchange = x * aux.intor('int2c2e')
    if omega:
        with aux.with_range_coulomb(omega):
            exchange += far * aux.intor('int2c2e')
    between_fits = scipy.linalg.cho_solve(metric, scipy.linalg.cho_solve(metric, exchange).T)
    H1 = -mol.intor('int1e_igkin') - mol.intor('int1e_ignuc') - 0.5 * mol.intor('int1e_giao_irjxp')
    if mol.has_ecp():
        H1 += core_potential_phase(mol)
    potential = scipy.linalg.cho_solve(metric, np.einsum('mnP,mn->P', three, D))
    if hasattr(mf, 'with_solvent'):
        mf.with_solvent._get_vind(D)
        potential -= mf.with_solvent._coefficients()[1] @ mf.with_solvent._intermediates['q_sym']
    H1 = H1 + three1 @ potential
    grids = potentials(mf)

    changes = []
    for s in (0, 1):
        C, e = (mf.mo_coeff[s], mf.mo_energy[s]) if mol.spin else (mf.mo_coeff, mf.mo_energy)
        no = mol.nelec[s]
        if no == 0:
            changes.append(np.zeros((3, n, n)))
            continue
        O, V = C[:, :no], C[:, no:]
        F1 = H1.copy()
        for points, values, f in grids:
            f = f[s]
            moments = []
            for k in range(3):
                r = points[:, k]
                half = values[0].T @ (0.5 * (r * f[0] + f[k + 1])[:, None] * values[0] + np.einsum('dg,dgm,g->gm', f[1:4], values[1:], r))
                moments.append(half + half.T)
            F1 += phases(np.array(moments))
            for b in range(3):                  # the density of the kinetic energy is ½ |(p + A) ψ|²
                half = np.einsum('dgm,g,dgn->mn', london(mol, points, values, b)[1], f[4], values[1:], optimize=True)
                F1[b] -= 0.5 * (half - half.T)
        if x or far:
            half = np.einsum('mnP,ni->miP', three, O)
            K = np.einsum('kmiP,niP->kmn', np.einsum('kmnP,ni->kmiP', three1, O), half @ between_fits, optimize=True)
            F1 -= K - K.transpose(0, 2, 1)
        F1, overlap = [np.einsum('mp,kmn,nq->kpq', C, M, C, optimize=True) for M in (F1, S1)]
        gaps = e[no:, None] - e[None, :no]
        among = -0.5 * overlap[:, :no, :no]
        right = F1[:, no:, :no] - overlap[:, no:, :no] * e[:no]
        if x or far:
            B = np.einsum('mp,mnP,nq->pqP', C, three, C, optimize=True)
            vo, oo, vv = B[no:, :no], B[:no, :no], B[no:, no:]
            K_vo, K_oo = vo @ between_fits, oo @ between_fits
            right = right - (np.einsum('akP,xkj,jiP->xai', vo, among, K_oo, optimize=True)
                             - np.einsum('ajP,xkj,kiP->xai', vo, among, K_oo, optimize=True))
            left = np.diag(gaps.ravel()) - (np.einsum('abP,ijP->aibj', vv, K_oo, optimize=True)
                                            - np.einsum('ajP,biP->aibj', vo, K_vo, optimize=True)).reshape(gaps.size, -1)
            u = -np.linalg.solve(left, right.reshape(3, -1).T).T.reshape(3, *gaps.shape)
        else:
            u = -right / gaps
        half = np.einsum('xmi,ni->xmn', V @ u + O @ among, O)
        changes.append(half - half.transpose(0, 2, 1))
    return changes


# Derivative of the energy by the field and by a magnetic moment at a point
def moment_tensor(mol, point, D, D1):
    n = mol.nao
    with mol.with_rinv_origin(point):
        direct = np.einsum('kmn,mn->k', mol.intor('int1e_giao_a11part'), D).reshape(3, 3)
        phase = np.einsum('kmn,mn->k', mol.intor('int1e_a01gp'), D).reshape(3, 3)
        orbital = mol.intor('int1e_ia01p').reshape(3, n, n)
    return ALPHA**2 * (direct - np.eye(3) * np.trace(direct) + phase - np.einsum('kmn,lmn->kl', D1, orbital))


# The part of it from a functional of the density of the kinetic energy: the moment adds
# α² m × r / r³ to A, and so the energy ∫ vτ α² (r × j) · m / r³, where j is the current of
# the electrons of one spin with the field
def current_tensors(mf, points, D1s):
    out = np.zeros((len(points), 3, 3))
    for grid, values, f in potentials(mf):
        for b in range(3):
            phase, turned = london(mf.mol, grid, values, b)
            for s, D in enumerate(densities(mf)[0]):
                j = (np.einsum('mn,gn,dgm->dg', D, values[0], turned, optimize=True)
                     + 0.5 * np.einsum('mn,gn,dgm->dg', D, phase, values[1:], optimize=True)
                     + np.einsum('mn,gn,dgm->dg', D1s[s][b], values[0], values[1:], optimize=True))
                for k, point in enumerate(points):
                    r = grid - point
                    out[k, b] += ALPHA**2 * np.cross(r, j.T).T @ (f[s][4] / np.linalg.norm(r, axis=1)**3)
    return out


# Shielding tensors at the nuclei and one more point, in ppm
def shieldings(key):
    mf = converged(key)
    D1s = magnetic_response(mf)
    points = np.array([*mf.mol.atom_coords(), [1.0, 2.0, 3.0]])
    currents = current_tensors(mf, points, D1s)
    return {'points': points, 'tensors': [1e6 * (moment_tensor(mf.mol, p, densities(mf)[1], sum(D1s)) + more) for p, more in zip(points, currents)]}


# Principal values of the shift of the g-tensor
# Charges and spins from intrinsic atomic orbitals, with free atoms in the same basis as the reference, and
# the sum over all intrinsic bond orbitals of the fourth powers of their electrons on each atom
def bonding(key):
    from pyscf import gto, lo, scf
    mf = converged(key)
    mol = mf.mol
    minimal = {}
    for symbol in {mol.atom_symbol(i) for i in range(mol.natm)}:
        atom = gto.M(atom=symbol, basis={symbol: mol._basis[symbol]}, ecp={k: v for k, v in mol._ecp.items() if k == symbol}, spin=None, verbose=0)
        free = scf.atom_hf.get_atm_nrhf(atom)[symbol]
        C, occupations = free[2], free[3]
        shells = []
        for i in np.flatnonzero(occupations > 1e-6):
            column = C[:, i]
            l, first = next((atom.bas_angular(b), atom.ao_loc_nr()[b]) for b in range(atom.nbas)
                            if abs(column[atom.ao_loc_nr()[b]:atom.ao_loc_nr()[b + 1]]).max() > 1e-6)
            m = int(np.argmax([abs(column[[atom.ao_loc_nr()[b] + c * (2 * l + 1) + q for b in range(atom.nbas) if atom.bas_angular(b) == l
                                           for c in range(atom.bas_nctr(b))]]).max() for q in range(2 * l + 1)]))
            if m:                           # one function of each shell is enough
                continue
            terms = {}
            for b in range(atom.nbas):
                if atom.bas_angular(b) != l:
                    continue
                for c, contraction in enumerate(atom.bas_ctr_coeff(b).T):
                    for x, k in zip(atom.bas_exp(b), contraction):
                        terms[x] = terms.get(x, 0) + k * column[atom.ao_loc_nr()[b] + c * (2 * l + 1)]
            shells.append([l, *([x, k] for x, k in terms.items())])
        minimal[symbol] = shells
    reference = lo.iao.reference_mol(mol, minimal)
    S = mol.intor('int1e_ovlp')
    electrons, powers = [], 0
    for C, occupied in ([mf.mo_coeff, mf.mo_occ],) if not mol.spin else zip(mf.mo_coeff, mf.mo_occ):
        O = C[:, occupied > 0]
        if not O.shape[1]:
            electrons.append(np.zeros(mol.natm))
            continue
        iaos = lo.iao.iao(mol, O, minao=minimal)
        iaos = lo.orth.vec_lowdin(iaos, S)
        atoms = [range(*reference.aoslice_by_atom()[i][2:]) for i in range(mol.natm)]
        shares = lambda M: np.array([((iaos.T @ S @ M)[some]**2).sum(0) for some in atoms])
        electrons.append(shares(O).sum(1))
        lo.ibo.MakeAtomIbOffsets = lambda _: ([0, *(some.stop for some in atoms)], None)    # it only knows its own reference
        ibos = lo.ibo.ibo(mol, O, iaos=iaos, exponent=4, minao=minimal)
        powers += (shares(ibos)**4).sum()
    up, down = electrons if mol.spin else electrons * 2
    return {'charges': mol.atom_charges() - up - down, 'spins': up - down if mol.spin else None, 'powers': powers}


# Reduced indirect spin–spin coupling tensors ∂²E/∂m_K∂m_L of closed shells between the nuclei of a pair, by
# the magnetic moments in atomic units and divided by α⁴, from Ramsey's theory: fc + sd, pso and dso
def couplings(key):
    mf = converged(key)
    mol = mf.mol
    n = mol.nao
    occupied = mf.mo_occ > 0
    O, V = mf.mo_coeff[:, occupied], mf.mo_coeff[:, ~occupied]
    gaps = mf.mo_energy[~occupied][:, None] - mf.mo_energy[occupied]
    X = mol.atom_coords()
    triplet = mf.gen_response(singlet=False, hermi=1)
    imaginary = mf.gen_response(singlet=None, hermi=2)

    def respond(h, change, sign):           # (ε_a − ε_i) u + V†F[u]O = h
        u = h / gaps
        size = u.size
        columns = []
        for k in range(size):
            unit = np.zeros(size)
            unit[k] = 1
            columns.append(unit)
        some = np.array(columns).reshape(size, *u.shape)
        D = np.einsum('ma,xai,ni->xmn', V, some, O, optimize=True)
        D = 2 * (D + sign * D.transpose(0, 2, 1))
        F = change(D)
        M = np.einsum('ma,xmn,ni->xai', V, F, O, optimize=True).reshape(size, size).T
        return M

    size = gaps.size
    zero = np.zeros_like(gaps)
    A = np.diag(gaps.ravel()) + respond(zero, triplet, 1)
    B = np.diag(gaps.ravel()) + respond(zero, imaginary, -1)
    spin = []
    for R in X:
        with mol.with_rinv_origin(R):
            second = mol.intor('int1e_ipiprinv', comp=9).reshape(3, 3, n, n)
            both = mol.intor('int1e_iprinvip', comp=9).reshape(3, 3, n, n)
        # ∂_k ∂_l (1/r) as a distribution, by partial integration
        W = second + second.transpose(0, 1, 3, 2) + both + both.transpose(0, 1, 3, 2)
        W = (W + W.transpose(1, 0, 2, 3)) / 2
        trace = W[0, 0] + W[1, 1] + W[2, 2]
        W = W - np.einsum('kl,mn->klmn', np.eye(3), trace)
        spin.append(np.einsum('ma,klmn,ni->klai', V, W, O, optimize=True).reshape(3, 3, size))
    out = {'pairs': [], 'spin': [], 'orbit': [], 'diamagnetic': []}
    # (r_K × ∇) / r_K³ on a grid, which also checks the integrals of the app; and the diamagnetic part
    from pyscf import dft
    grid = dft.gen_grid.Grids(mol)
    grid.level = 7
    grid.prune = None
    grid.build()
    phi = dft.numint.eval_ao(mol, grid.coords, deriv=1)
    e = []
    for R in X:
        d = grid.coords - R
        e.append(d / np.linalg.norm(d, axis=1)[:, None]**3)
    orbit = [[np.einsum('g,gm,gn->mn', grid.weights, phi[0], e[K][:, (q + 1) % 3, None] * phi[1 + (q + 2) % 3] - e[K][:, (q + 2) % 3, None] * phi[1 + (q + 1) % 3], optimize=True)
              for q in range(3)] for K in range(mol.natm)]
    orbit = [np.array([V.T @ M @ O for M in Ms]).reshape(3, size) for Ms in orbit]
    rho = np.einsum('gm,mn,gn->g', phi[0], mf.make_rdm1(), phi[0], optimize=True) * grid.weights
    U = [np.linalg.solve(A, W.reshape(9, size).T).T.reshape(3, 3, size) for W in spin]
    P = [np.linalg.solve(B, M.T).T for M in orbit]
    for K in range(mol.natm):
        for L in range(K):
            out['pairs'].append([K, L])
            out['spin'].append(-np.einsum('klx,mlx->km', spin[K], U[L]))
            out['orbit'].append(-4 * np.einsum('kx,lx->kl', orbit[K], P[L]))
            out['diamagnetic'].append(np.einsum('g,gq,gq->', rho, e[K], e[L]) * np.eye(3) - np.einsum('g,gk,gl->kl', rho, e[L], e[K]))
    return out


def gshift(key):
    mf = converged(key)
    mol = mf.mol
    (up, down), _ = densities(mf)
    up1, down1 = magnetic_response(mf)
    shift = -np.eye(3) * 2 * ALPHA**2 * np.einsum('ij,ij', mol.intor('int1e_kin'), up - down) / mol.spin
    for i, Z in enumerate(mol.atom_charges()):
        screened = Z * (1 if Z <= 2 else 0.3 + 0.05 * Z if Z <= 10 else 1.05 - 0.0125 * Z)
        shift += screened * moment_tensor(mol, mol.atom_coord(i), up - down, up1 - down1) / mol.spin
    return {'shift': np.linalg.eigvalsh((shift + shift.T) / 2)}


# The effects of a solvent. The gradient is from energies, because PySCF has that of the exact
# potential on the cavity, and so is its Hessian.
def solvent(key, step=0.01):
    mf = converged(key)
    mol = mf.mol
    X, start = mol.atom_coords(), mf.make_rdm1()
    slopes = []
    for axis in np.eye(X.size):
        E = [converged(key, geometry=X + k * step * axis.reshape(X.shape), start=start).e_tot for k in (-2, -1, 1, 2)]
        slopes.append(np.dot([1, -8, 8, -1], E) / (12 * step))
    out = {
        'energy': mf.e_tot, 'solvent': mf.with_solvent.e, 'dipole': mf.dip_moment(verbose=0), 'gradient': slopes,
        'polarizability': polarizability(key), 'excited': excited(key),
    }
    if not mol.spin:
        out['shieldings'] = shieldings(key)
    exact = converged(key, fitted=False)
    out['exact'] = {'energy': exact.e_tot}
    if ' hf ' in key:
        hessian = exact.Hessian()
        hessian.auxbasis_response = 2
        out['exact']['hessian'] = hessian.kernel().transpose(0, 2, 1, 3).reshape(X.size, X.size)
    return out


# Atomic axial tensors in atomic units, by the field and the coordinate: Im ⟨∂Ψ/∂X|∂Ψ/∂B⟩ of the
# electrons, and that of the nuclei. For a determinant, the first is Σ_i ⟨φ_i|∂P/∂X (1 − P)|∂φ_i/∂B⟩
# with the projector P on the occupied orbitals, which is easy to get at nearby geometries.
def axial(key, step=1e-3):
    from pyscf import gto
    tight = 1e-10                       # the differences are of densities, and those of H2O+ are soft
    mf = converged(key, gradient=tight)
    mol = mf.mol
    X = mol.atom_coords()
    centers = np.concatenate([np.tile(X[i], (p.stop - p.start, 1)) for i, p in enumerate(by_atom(mol))])
    S = mol.intor('int1e_ovlp')

    def turned(r):                      # of London orbitals on the right, −½ (A × r)
        return -0.5 * np.einsum('bkl,nk,lmn->bmn', LEVI_CIVITA, centers, r)

    Ds = densities(mf)[0]
    still = turned(mol.intor('int1e_r'))
    outside = [(np.linalg.inv(S) - D) @ S @ D1 @ S @ D for D, D1 in zip(Ds, magnetic_response(mf))]
    out = np.zeros((3, X.size))
    for q in range(X.size):
        for h in (step, -step):
            near = converged(key, start=mf.make_rdm1(), geometry=X + h * np.eye(X.size)[q].reshape(-1, 3), gradient=tight)
            overlap = gto.intor_cross('int1e_ovlp', near.mol, mol)
            turning = turned(gto.intor_cross('int1e_r', near.mol, mol))
            for D, W, moved in zip(Ds, outside, densities(near)[0]):
                changes = overlap @ W + (turning - overlap @ D @ still) @ D
                out[:, q] += np.einsum('mn,bnk,mk->b', moved, changes, overlap) / (2 * h)
    nuclei = 0.25 * np.einsum('abc,i,ic->bia', LEVI_CIVITA, mol.atom_charges(), X)
    return {'tensors': out + nuclei.reshape(3, -1)}


def between(X):
    return np.linalg.norm(X[:, None] - X[None], axis=2)


# The transition state close to a geometry, by Newton's method; and for the first case, energies
# along the path down from there, [[length, energy], ...] on each side with that of the minimum at
# its end. The path is a solution of dq/ds = −g/|g|, by the method of Runge and Kutta in small steps.
def reaction(key, step=0.05, count=40):
    from pyscf.data import elements
    from scipy.optimize import minimize
    mf = converged(key)
    X = mf.mol.atom_coords()
    for _ in range(20):
        g = forces(mf).ravel()
        hessian = mf.Hessian()
        hessian.auxbasis_response = 2
        hess = hessian.kernel().transpose(0, 2, 1, 3).reshape(g.size, g.size)
        if abs(g).max() < 1e-6:
            break
        values, vectors = np.linalg.eigh(hess)
        far = abs(values) > 0.01                # from the zeros of translations and rotations
        X = X - (vectors[:, far] @ ((g @ vectors[:, far]) / values[far])).reshape(X.shape)
        mf = converged(key, geometry=X, start=mf.make_rdm1())
    masses = np.repeat([elements.COMMON_ISOTOPE_MASSES[z] for z in mf.mol.atom_charges()], 3)
    values, vectors = np.linalg.eigh(hess / np.sqrt(np.outer(masses, masses)))
    out = {'energy': mf.e_tot, 'distances': between(X), 'frequency': -np.sqrt(-values[0]) * 5140.4871}
    if key.split()[0] != 'hcn-ts':
        return out

    def slope(q, start):
        near = converged(key, geometry=(q / np.sqrt(masses)).reshape(X.shape), start=start)
        g = forces(near).ravel() / np.sqrt(masses)
        return -g / np.linalg.norm(g), near

    out['sides'] = []
    for sign in (1, -1):
        q = X.ravel() * np.sqrt(masses) + sign * step * vectors[:, 0]
        points, D = [], mf.make_rdm1()
        for k in range(1, count + 1):
            a, near = slope(q, D)
            D = near.make_rdm1()
            if k % 8 == 0:
                points.append([k * step, near.e_tot])
            b = slope(q + step / 2 * a, D)[0]
            c = slope(q + step / 2 * b, D)[0]
            d = slope(q + step * c, D)[0]
            q = q + step / 6 * (a + 2 * b + 2 * c + d)

        def surface(x):
            near = converged(key, geometry=x.reshape(X.shape), start=D)
            return near.e_tot, forces(near).ravel()

        end = minimize(surface, q / np.sqrt(masses), jac=True, method='BFGS', options={'gtol': 1e-6})
        out['sides'].append({'path': points, 'end': end.fun, 'distances': between(end.x.reshape(X.shape))})
    out['sides'].sort(key=lambda side: -side['end'])
    return out


CASES = {
    energy: [f'{m} {b} {f}' for m in ['h', 'h2o', 'oh', 'o2', 'nh4+', 'ch2o', 'ch3cl'] for b in ['sto-3g', 'def2-svp'] for f in ['hf', *FUNCTIONALS]]
    + ['hi def2-tzvp pbe', 'n2 cc-pvtz b3lyp', 'h2o pcseg-2 pbe0', 'ch2o def2-tzvpp hf', 'ch2o def2-svpd blyp', 'hi def2-tzvp wb97x-v', 'hi def2-tzvp wb97m-v'],
    gradient: [f'{m} def2-svp {f}' for m in ['h2o', 'ch2o', 'oh', 'hi'] for f in ['hf', 'b3lyp']] + ['o2 cc-pvtz pbe', 'hi high-l hf']
    + ['h2o def2-svp r2scan', 'o2 def2-svp r2scan', 'hi def2-svp cam-b3lyp', 'o2 def2-svp cam-b3lyp', 'hi def2-svp wb97x-v', 'o2 def2-svp wb97x-v', 'o2 def2-svp wb97m-v'],
    vibrations: ['h2o def2-svp hf', 'h2o def2-svp b3lyp', 'h2o+ def2-svp hf', 'o2 def2-svp hf', 'o2 def2-svp b3lyp', 'ch2o def2-svp hf',
                 'hi def2-svp hf', 'ch3cl def2-svp hf', 'hi high-l hf', 'h2o def2-svp r2scan', 'hi def2-svp cam-b3lyp', 'o2 def2-svp wb97x-v', 'n2 def2-svp wb97m-v'],
    excited: [f'h2o def2-svp {f} {t}' for f in ['hf', 'pbe', 'b3lyp', 'r2scan', 'cam-b3lyp'] for t in ['tda', 'full']]
    + [f'ch2o def2-svp {f} {t}' for f in ['hf', 'b3lyp'] for t in ['tda', 'full']]
    + [f'o2 def2-svp {f} {t}' for f in ['hf', 'b3lyp'] for t in ['tda', 'full']] + ['oh def2-svp b3lyp full', 'hi def2-svp hf full']
    + ['ch2o def2-svp cam-b3lyp full', 'o2 def2-svp cam-b3lyp full', 'h2o def2-svp wb97x-v full', 'o2 def2-svp wb97x-v full']
    + ['h2o def2-svp wb97m-v full', 'o2 def2-svp wb97m-v tda'],
    raman: ['h2o def2-svpd hf', 'ch2o def2-svp hf', 'h2o def2-svp b3lyp', 'hi def2-svp hf', 'h2o+ def2-svp hf', 'hi def2-svp cam-b3lyp', 'h2o def2-svp hf water'],
    edge: ['h2o def2-svp hf tda O', 'h2o def2-svp hf full O', 'ch2o def2-svp hf full C', 'ch2o def2-svp b3lyp full C', 'ch2o def2-svp b3lyp tda O',
           'ch2o def2-tzvp pbe0 full C', 'ch3cl def2-svp pbe full Cl', 'h2o def2-svp r2scan full O', 'o2 def2-svp b3lyp full O',
           'cn def2-svp cam-b3lyp full N', 'h2o2 def2-svp hf full O', 'o2 def2-svp wb97x-v full O'],
    dichroism: [f'h2o2 def2-svp {f} {t}' for f in ['hf', 'b3lyp'] for t in ['tda', 'full']] + ['h2o2 def2-svp cam-b3lyp full', 'h2o2+ def2-svp b3lyp full'],
    properties: ['h2o def2-svp hf', 'hi def2-svp b3lyp', 'oh def2-svp pbe0', 'ch2o def2-tzvp pbe', 'o2 def2-tzvp hf', 'ch3cl def2-svp blyp'],
    shieldings: ['h2o sto-3g hf', 'h2o def2-svp hf', 'h2o def2-svp pbe', 'h2o def2-svp b3lyp', 'ch2o def2-svp hf', 'ch2o def2-svp blyp',
                 'ch3cl def2-svp pbe0', 'n2 cc-pvtz hf', 'hi def2-svp hf', 'h2o high-l hf',
                 'h2o def2-svp r2scan', 'h2o def2-svp cam-b3lyp', 'ch2o def2-svp cam-b3lyp', 'h2o def2-svp wb97x-v', 'h2o def2-svp wb97m-v'],
    axial: ['h2o def2-svp hf', 'h2o def2-svp b3lyp', 'h2o def2-svp r2scan', 'h2o+ def2-svp hf', 'hi def2-svp hf', 'h2o2 def2-svp cam-b3lyp'],
    reaction: ['hcn-ts def2-svp hf', 'h3-ts def2-svp hf'],
    solvent: ['h2o def2-svp hf water', 'h2o+ def2-svp hf water', 'hi def2-svp hf toluene', 'h2o def2-svp b3lyp water', 'ch2o def2-svp cam-b3lyp chloroform'],
    interaction: ['h2o-dimer def2-svp hf', 'h2o-dimer def2-svp b3lyp', 'h2o-dimer def2-svp wb97x-v', 'cl-h2o def2-svpd pbe', 'o2-h2o def2-svp b3lyp',
                  'hi-h2o def2-svp hf', 'ch4-dimer cc-pvtz hf'],
    bonding: ['h2o def2-svp hf', 'ch2o def2-tzvp pbe', 'ch3cl def2-svp b3lyp', 'hi def2-tzvp hf', 'o2 def2-svp hf', 'nh4+ sto-3g hf', 'cn def2-svp pbe', 'n2 cc-pvtz b3lyp'],
    couplings: ['h2o def2-svp hf', 'h2o def2-svp b3lyp', 'h2o def2-svp pbe', 'h2o cc-pvtz hf', 'ch2o def2-svp b3lyp', 'n2 def2-svp cam-b3lyp', 'h2o def2-svp r2scan'],
    gshift: ['no2 def2-svp hf', 'no2 def2-svp pbe0', 'h2o+ def2-svp b3lyp', 'cn def2-svp pbe', 'o2 def2-svp hf', 'h2o+ def2-svp cam-b3lyp'],
}

if __name__ == '__main__':
    write('pyscf', CASES)
