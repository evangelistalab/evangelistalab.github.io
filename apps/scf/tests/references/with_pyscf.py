# Reference values from PySCF, and from its integrals where it has no code for them; see common.py

import numpy as np

from common import BOHR, DEBYE, EV, FITTING, MOLECULES, NUCLEI, basis_set, principal, quadrupole_coupling, traceless, write

FUNCTIONALS = {
    'lda': 'slater,vwn5', 'pbe': 'pbe,pbe', 'blyp': 'b88,lyp', 'pbe0': '.25*HF+.75*pbe,pbe',
    'b3lyp': '.2*HF+.08*slater+.72*b88,.19*vwn_rpa+.81*lyp',
}
ALPHA = 7.2973525643e-3
MHZ = 6.579683920502e9
G_ELECTRON = 2.00231930436


# Basis functions and core potentials
def in_format(entries):
    basis = {e: [[l, *zip(x, c)] for l, x, c in entry['shells']] for e, entry in entries.items()}
    ecp = {e: [entry['ecp']['core'], [[l, [[], [], terms]] for l, terms in [(-1, entry['ecp']['local']), *entry['ecp']['semilocal']]]]
           for e, entry in entries.items() if 'ecp' in entry}
    return basis, ecp


# A converged calculation. key: 'molecule basis method'; field: electric field; start: a
# density to begin with
def converged(key, grid=5, geometry=None, field=None, start=None):
    from pyscf import dft, gto, scf
    name, basis, method = key.split()[:3]
    molecule = MOLECULES[name]
    basis, ecp = in_format(basis_set(basis, name))
    mol = gto.M(atom=molecule['atoms'], charge=molecule.get('charge', 0), spin=molecule.get('multiplicity', 1) - 1,
                basis=basis, ecp=ecp, verbose=0)
    if geometry is not None:
        mol.set_geom_(geometry, unit='Bohr')
    if method == 'hf':
        mf = (scf.uhf.UHF if mol.spin else scf.RHF)(mol)     # scf.UHF has no exchange for one electron
    else:
        mf = (dft.UKS if mol.spin else dft.RKS)(mol)
        mf.xc = FUNCTIONALS[method]
        mf.grids.level = grid
    mf = mf.density_fit(auxbasis=in_format(basis_set(FITTING, name))[0])
    mf.conv_tol = 1e-12
    mf.conv_tol_grad = 1e-8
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
        'energy': mf.e_tot, 'dipole': mf.dip_moment(verbose=0), 'mulliken': mf.mulliken_pop(verbose=0)[1],
        's2': mf.spin_square()[0] if mf.mol.spin else None,
        'orbitals': (mf.mo_energy[0] if mf.mol.spin else mf.mo_energy)[:mf.mol.nelec[0] + 1],
    }


# Gradient and Hessian of a diatomic molecule from the energy at five distances, for basis
# functions with l = 6, whose derivatives PySCF does not have
def diatomic(key):
    X = converged(key).mol.atom_coords()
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
    if 'high-l' in key:
        return {'gradient': diatomic(key)['gradient']}
    return {'gradient': forces(converged(key))}


def forces(mf):
    method = mf.nuc_grad_method()
    if hasattr(mf, 'xc'):
        method.grid_response = True
    return method.kernel()


def vibrations(key):
    from pyscf.data import elements
    from pyscf.hessian import thermo
    if 'high-l' in key:
        return {'hessian': diatomic(key)['hessian']}
    mf = converged(key)
    mol = mf.mol
    size = 3 * mol.natm
    X = mol.atom_coords()

    # Dipole moment, and gradient if needed, from the state closest to this one
    def values(gradient, **change):
        near = converged(key, start=mf.make_rdm1(), **change)
        return near.dip_moment(unit='AU', verbose=0), forces(near) if gradient else 0

    def slopes(step, change, gradient=False):
        plus, minus = [values(gradient, **change(h)) for h in (step, -step)]
        return [(p - m) / (2 * step) for p, m in zip(plus, minus)]

    # PySCF's Hessians leave out how the grid of a functional moves with the atoms
    pure = hasattr(mf, 'xc')
    moved = [slopes(2e-3, lambda h: {'geometry': X + h * np.eye(size)[q].reshape(-1, 3)}, pure) for q in range(size)]
    dipoles = np.array([dipole for dipole, _ in moved]).T
    if pure:
        hess = np.array([change for _, change in moved]).reshape(mol.natm, 3, mol.natm, 3).transpose(0, 2, 1, 3)
    else:
        hessian = mf.Hessian()
        hessian.auxbasis_response = 2
        hess = hessian.kernel()
    polarizability = np.array([slopes(1e-3, lambda h: {'field': h * np.eye(3)[q]})[0] for q in range(3)])
    out = {'hessian': hess.transpose(0, 2, 1, 3).reshape(size, size), 'dipoles': dipoles, 'polarizability': polarizability}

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
def excited(key):
    mf = converged(key)
    out = {}
    for spin in ['both'] if mf.mol.spin else ['singlet', 'triplet']:
        states = mf.TDA() if key.endswith(' tda') else mf.TDHF() if ' hf' in key else mf.TDDFT()
        if spin != 'both':
            states.singlet = spin == 'singlet'
        states.nstates = 14
        states.conv_tol = 1e-9
        states.max_cycle = 300
        states.kernel()
        strengths = states.oscillator_strength() if spin != 'triplet' else np.zeros(len(states.e))
        out[spin] = [[e * EV, f] for e, f in zip(states.e, strengths) if e * EV > 0.05][:7]
    return out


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


# First-order change of the density of each spin with a magnetic field, for London orbitals
# and without the factor i, from the full matrix of the coupled equations
def magnetic_response(mf):
    import scipy.linalg
    from pyscf import df, dft
    mol, n = mf.mol, mf.mol.nao
    pure = isinstance(mf, dft.rks.KohnShamDFT)
    x = mf._numint.hybrid_coeff(mf.xc) if pure else 1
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
    H1 = -mol.intor('int1e_igkin') - mol.intor('int1e_ignuc') - 0.5 * mol.intor('int1e_giao_irjxp')
    if mol.has_ecp():
        H1 += core_potential_phase(mol)
    H1 = H1 + three1 @ scipy.linalg.cho_solve(metric, np.einsum('mnP,mn->P', three, D))
    if pure:
        grid = mf.grids
        gga = mf._numint._xc_type(mf.xc) == 'GGA'
        values = dft.numint.eval_ao(mol, grid.coords, deriv=1)
        rho = [mf._numint.eval_rho(mol, values, P, xctype='GGA') for P in Ds]
        slopes = mf._numint.eval_xc(mf.xc, rho if gga else [r[0] for r in rho], spin=1, deriv=1)[1]

    changes = []
    for s in (0, 1):
        C, e = (mf.mo_coeff[s], mf.mo_energy[s]) if mol.spin else (mf.mo_coeff, mf.mo_energy)
        no = mol.nelec[s]
        if no == 0:
            changes.append(np.zeros((3, n, n)))
            continue
        O, V = C[:, :no], C[:, no:]
        F1 = H1.copy()
        if pure:
            f0 = slopes[0][:, s] * grid.weights
            f = np.zeros((3, len(f0)))
            if gga:
                f = (2 * slopes[1][:, 2 * s] * rho[s][1:] + slopes[1][:, 1] * rho[1 - s][1:]) * grid.weights
            moments = []
            for k in range(3):
                r = grid.coords[:, k]
                half = values[0].T @ (0.5 * (r * f0 + f[k])[:, None] * values[0] + np.einsum('dg,dgm,g->gm', f, values[1:], r))
                moments.append(half + half.T)
            F1 += phases(np.array(moments))
        if x:
            half = np.einsum('mnP,ni->miP', three, O)
            fitted = scipy.linalg.cho_solve(metric, half.reshape(-1, half.shape[-1]).T).T.reshape(half.shape)
            K = np.einsum('kmiP,niP->kmn', np.einsum('kmnP,ni->kmiP', three1, O), fitted, optimize=True)
            F1 -= x * (K - K.transpose(0, 2, 1))
        F1, overlap = [np.einsum('mp,kmn,nq->kpq', C, M, C, optimize=True) for M in (F1, S1)]
        gaps = e[no:, None] - e[None, :no]
        among = -0.5 * overlap[:, :no, :no]
        right = F1[:, no:, :no] - overlap[:, no:, :no] * e[:no]
        if x:
            B = scipy.linalg.solve_triangular(np.linalg.cholesky(aux.intor('int2c2e')), three.reshape(n * n, -1).T, lower=True)
            B = np.einsum('mp,mnP,nq->pqP', C, B.T.reshape(n, n, -1), C, optimize=True)
            vo, oo, vv = B[no:, :no], B[:no, :no], B[no:, no:]
            right = right - x * (np.einsum('akP,xkj,jiP->xai', vo, among, oo, optimize=True)
                                 - np.einsum('ajP,xkj,kiP->xai', vo, among, oo, optimize=True))
            left = np.diag(gaps.ravel()) - x * (np.einsum('abP,ijP->aibj', vv, oo, optimize=True)
                                                - np.einsum('ajP,biP->aibj', vo, vo, optimize=True)).reshape(gaps.size, -1)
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


# Shielding tensors at the nuclei and one more point, in ppm
def shieldings(key):
    mf = converged(key)
    D1 = sum(magnetic_response(mf))
    points = [*mf.mol.atom_coords(), np.array([1.0, 2.0, 3.0])]
    return {'points': points, 'tensors': [1e6 * moment_tensor(mf.mol, p, densities(mf)[1], D1) for p in points]}


# Principal values of the shift of the g-tensor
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


CASES = {
    energy: [f'{m} {b} {f}' for m in ['h', 'h2o', 'oh', 'o2', 'nh4+', 'ch2o', 'ch3cl'] for b in ['sto-3g', 'def2-svp'] for f in ['hf', *FUNCTIONALS]]
    + ['hi def2-tzvp pbe', 'n2 cc-pvtz b3lyp', 'h2o pcseg-2 pbe0', 'ch2o def2-tzvpp hf', 'ch2o def2-svpd blyp'],
    gradient: [f'{m} def2-svp {f}' for m in ['h2o', 'ch2o', 'oh', 'hi'] for f in ['hf', 'b3lyp']] + ['o2 cc-pvtz pbe', 'hi high-l hf'],
    vibrations: ['h2o def2-svp hf', 'h2o def2-svp b3lyp', 'h2o+ def2-svp hf', 'o2 def2-svp hf', 'o2 def2-svp b3lyp', 'ch2o def2-svp hf',
                 'hi def2-svp hf', 'ch3cl def2-svp hf', 'hi high-l hf'],
    excited: [f'h2o def2-svp {f} {t}' for f in ['hf', 'lda', 'pbe', 'b3lyp'] for t in ['tda', 'full']]
    + [f'ch2o def2-svp {f} {t}' for f in ['hf', 'b3lyp'] for t in ['tda', 'full']]
    + [f'o2 def2-svp {f} {t}' for f in ['hf', 'b3lyp'] for t in ['tda', 'full']] + ['oh def2-svp b3lyp full', 'hi def2-svp hf full'],
    properties: ['h2o def2-svp hf', 'hi def2-svp b3lyp', 'oh def2-svp pbe0', 'ch2o def2-tzvp pbe', 'o2 def2-tzvp hf', 'ch3cl def2-svp blyp'],
    shieldings: ['h2o sto-3g hf', 'h2o def2-svp hf', 'h2o def2-svp pbe', 'h2o def2-svp b3lyp', 'ch2o def2-svp hf', 'ch2o def2-svp blyp',
                 'ch3cl def2-svp pbe0', 'n2 cc-pvtz hf', 'hi def2-svp hf', 'h2o high-l hf'],
    gshift: ['no2 def2-svp hf', 'no2 def2-svp pbe0', 'h2o+ def2-svp b3lyp', 'cn def2-svp pbe', 'o2 def2-svp hf'],
}

if __name__ == '__main__':
    write('pyscf', CASES)
