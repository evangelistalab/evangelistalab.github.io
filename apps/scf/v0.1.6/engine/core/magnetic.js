// The response of a molecule to a magnetic field B, and its magnetic shielding. The
// basis functions depend on the field (London orbitals, or GIAOs; Wolinski, Hinton and
// Pulay, J. Am. Chem. Soc. 112, 8251), so the results do not depend on the origin.
//
// The first-order change by the field is imaginary: i times real matrices, which are
// antisymmetric for the overlap, Fock matrix and density. Below, i is left out. The
// orbitals change by
//
//   C' = C_vir u − ½ O S'_oo,
//   (ε_a − ε_i) u_ai + G[D']_ai = −F'_ai + ε_i S'_ai,
//
// with F' and S' for fixed orbitals. An antisymmetric change of the density has no
// Coulomb potential, nor one from a functional of the density and its gradient, so G is
// only from exact exchange, and the left side is A − B of excited.js.
//
// The field of a nuclear magnetic moment m at C acts on the electrons by
// α² m · (r − C) × p / |r − C|³, and the shielding is σ = ∂²E/∂B∂m.

import { addProjectorMoments } from './ecp.js';
import { Failure } from './errors.js';
import { toFitted } from './fit.js';
import { fittedDensities } from './gradient.js';
import { LAST_CHARGE, tooHeavy } from './limits.js';
import { axpy, density, dot, fromTriangles, matmul, part, stack, total } from './linalg.js';
import { put64, read, scoped } from './native.js';
import { nonlocalPotential } from './nonlocal.js';
import { OrbitalSpace } from './orbital-space.js';
import { principal } from './properties.js';
import { cut } from './share.js';
import { findBonds, findRings } from './structure.js';
import { ALPHA, BOHR, G_ELECTRON } from './units.js';
import { cross, minus, plus, position, times, unit } from './vectors.js';

// Derivatives by the field: D1s, of the density of each spin, 3 × n × n; and vectors, the u of
// the orbitals. calc: from a well converged result of runSCF
export async function magneticResponse(calc, report = () => {}) {
    const { atoms, basis, set, pool, fit, exact, dft, nonlocal } = calc;
    const { n, atomOf } = basis;
    const space = new OrbitalSpace({ ...calc, responseGrid: null });
    const { states, Os } = space;
    report('stage', 'Magnetic field');
    await space.prepare();
    const D = total(Os.map(({ O, no }) => density(O, n, no)));
    if (space.closed) for (let i = 0; i < D.length; i++) D[i] *= 2;
    const { field, Cs } = await fittedDensities(calc, Os, D);
    const parts = await pool.run('magneticMatrices', () => ({ c: field, Os, Cs }));
    const [S, H] = ['S', 'H'].map(name => fromTriangles(parts.map(p => p[name]), n, -1));
    addProjectorMoments(atoms, basis, set, H);
    // The potential of a functional is multiplied by (A − B) × r / 2, and the momentum in the
    // density of the kinetic energy changes as well
    if (nonlocal) await nonlocalPotential(pool, Os);
    const found = dft ? await pool.run('potentialMoments', () => ({ Os })) : [];
    const [potentials, turning] = ['moments', 'turning'].map(name => (dft ? Os.map((_, s) => found[0][s][name] && total(found.map(p => p[s][name]))) : []));
    const places = Array.from(atomOf, A => position(atoms[A]));
    const Fs = states.map((_, s) => {
        const F = H.map(M => M.slice());
        if (!potentials[s]) return F;
        const M = [0, 1, 2].map(q => part(potentials[s], q, n * n));
        for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
            const [x, y, z] = cross(places[i].map((v, q) => v - places[j][q]), M.map(m => m[i * n + j] + m[j * n + i]));
            F[0][i * n + j] += x / 2;
            F[1][i * n + j] += y / 2;
            F[2][i * n + j] += z / 2;
        }
        if (turning[s]) F.forEach((Fq, q) => {
            const N = part(turning[s], q, n * n);
            for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) Fq[i * n + j] += (N[j * n + i] - N[i * n + j]) / 4;
        });
        return F;
    });

    // The part −½ O S'_oo of the orbitals, and what follows from it
    const kept = states.map(({ O, no }) => stack(S.map(M => matmul(O, matmul(M, O, n, n, no), no, n, no, { ta: true }).map(x => -x / 2))));
    let fixed = null;
    if (exact) {
        fixed = (await space.respondWithin(kept, { antisymmetric: true })).virtual;
        axpy(-1, await exchangeAtFixedOrbitals(space, fit, parts.map(p => p.exchange)), fixed);
    }
    const right = stack(S.map((M, q) => space.toVirtual(states.map(({ O, no, eps }, s) => {
        const [SO, FO] = [M, Fs[s][q]].map(X => matmul(X, O, n, n, no));
        return SO.map((x, k) => eps[k % no] * x - FO[k]);
    })))).map((x, k) => x - (fixed?.[k] ?? 0));
    const vectors = await space.solve(right, { field: true, progress: f => report('progress', f) });
    const changes = space.toOrbitals(vectors, 3);
    const D1s = states.map(({ O, no }, s) => stack(S.map((_, q) => {
        const C1 = matmul(O, part(kept[s], q, no * no), n, no, no);
        axpy(1, part(changes[s], q, n * no), C1);
        const half = matmul(C1, O, n, no, n, { tb: true });
        return half.map((x, k) => x - half[(k % n) * n + Math.floor(k / n)]);
    })));
    return { D1s, vectors };
}

// K' O between virtual and occupied orbitals, for the exchange matrix K with the
// derivatives of the integrals: Σ_iP [(ai|P)' C_ij^P + C_ai^P (ij|P)'] as vectors, where C is
// C~ of fittedDensities
async function exchangeAtFixedOrbitals(space, fit, parts) {
    const { n, naux, pool, states } = space;
    const sum = (s, name) => total(parts.map(p => p[s][name]));
    const X = states.map(({ no }, s) => (no ? sum(s, 'X') : new Float64Array(0)));
    const pieces = states.map(({ no }, s) => (no ? scoped(() => {
        const A = put64(sum(s, 'A'));
        toFitted(fit, 3 * no * no, A);
        return cut(read(A, 3 * no * no * naux), naux, pool.parts);
    }) : null));
    const rest = await pool.run('exchangeOfPairs', k => ({ Zs: pieces.map(p => p?.[k] ?? null), count: 3 }));
    const out = stack([0, 1, 2].map(q => space.toVirtual(states.map(({ no }, s) => part(X[s], q, n * no)))));
    axpy(1, total(rest), out);
    return out;
}

// The tensors ∂²E/∂B∂m, in atomic units, for a density D that changes by D1 with the field,
// and magnetic moments m at some points: { diamagnetic, paramagnetic } for each, 3 × 3 (by
// the field, and by the moment)
async function momentTensors(calc, D, D1, points) {
    const out = total(await calc.pool.run('shielding', () => ({ D, D1, points: points.flat() })));
    return points.map((_, k) => {
        const [diamagnetic, paramagnetic] = [0, 1].map(m => Array.from(part(out, 2 * k + m, 9), x => ALPHA ** 2 * x));
        return { diamagnetic, paramagnetic };
    });
}

// Magnetic shielding tensors in ppm at some points [x, y, z] in bohr, as { total,
// diamagnetic, paramagnetic }. The parts depend on how the calculation is done; only their
// sum has a meaning. D1s: from magneticResponse.
export async function shieldingTensors(calc, D1s, points) {
    const both = calc.Os.length === 1 ? 2 : 1;
    const D1 = total(D1s.map(M => M.slice())).map(x => both * x);
    // The moments also change the density of the kinetic energy, if the functional has that
    const currents = calc.dft ? total(await calc.pool.run('currentMoments', () => ({ Os: calc.Os, D1s, points: points.flat() }))) : null;
    return (await momentTensors(calc, calc.D, D1, points)).map((tensors, k) => {
        const more = currents ? part(currents, k, 9).map(x => ALPHA ** 2 * x) : null;
        const [diamagnetic, paramagnetic] = [tensors.diamagnetic, tensors.paramagnetic.map((x, i) => x + (more?.[i] ?? 0))].map(M => M.map(x => 1e6 * x));
        return { total: diamagnetic.map((x, i) => x + paramagnetic[i]), diamagnetic, paramagnetic };
    });
}

// Effective charges of the nuclei from H to Ar for the spin–orbit coupling of an electron,
// which include the screening by the others: Koseki, Schmidt and Gordon, J. Phys. Chem. 96,
// 10768
const effectiveCharge = Z => Z * (Z <= 2 ? 1 : Z <= 10 ? 0.3 + 0.05 * Z : 1.05 - 0.0125 * Z);

// Shift of the g-tensor of a molecule with unpaired electrons from that of a free electron,
// 3 × 3. A moment of the spin at a nucleus acts on the electrons as one of the nucleus
// does, so spin–orbit coupling needs the same integrals as the shielding, with the density
// of the unpaired electrons; and their mass increases with the kinetic energy.
async function gShift(calc, D1s) {
    const { atoms, basis: { n }, Os, T } = calc;
    const [D, D1] = [Os.map(({ O, no }) => density(O, n, no)), D1s].map(([up, down]) => up.map((x, i) => x - down[i]));
    const unpaired = Os[0].no - Os[1].no;
    const mass = 2 * ALPHA ** 2 * dot(D, T) / unpaired;
    const tensors = await momentTensors(calc, D, D1, atoms.map(position));
    return Array.from({ length: 9 }, (_, i) => tensors.reduce((sum, { diamagnetic, paramagnetic }, A) => sum
        + effectiveCharge(atoms[A].Z) * (diamagnetic[i] + paramagnetic[i]) / unpaired, i % 4 ? 0 : -mass));
}

function checkCharges(atoms) {
    if (atoms.some(a => a.Z > LAST_CHARGE)) throw new Failure('unsupported-element', tooHeavy);
}

const symmetric = M => M.map((x, i) => (x + M[3 * (i % 3) + Math.floor(i / 3)]) / 2);

// What a chemist wants to know, from the response to the field. For closed shells:
//   shieldings, for each atom { isotropic, anisotropy, principal: three values }, in ppm, or
//     null if it has a core potential;
//   rings: { atoms, center, above, along }, with the negative shieldings (NICS) in the
//     center, 1 Å above it, and the latter for a field along the axis of the ring.
// With unpaired electrons: g, the principal values of the g-tensor, and shift, its mean
// distance from that of a free electron.
export async function magneticProperties(calc, report) {
    const { atoms } = calc;
    if (calc.Os.length > 1) checkCharges(atoms);
    const { D1s } = await magneticResponse(calc, report);
    if (calc.Os.length > 1) {
        const shift = await gShift(calc, D1s);
        return { g: principal(symmetric(shift)).sort((a, b) => a - b).map(x => G_ELECTRON + x), shift: (shift[0] + shift[4] + shift[8]) / 3 };
    }
    const angstrom = atoms.map(({ symbol, x, y, z }) => ({ symbol, x: x * BOHR, y: y * BOHR, z: z * BOHR }));
    const rings = findRings(angstrom, findBonds(angstrom)).map(ring => {
        const corners = ring.map(i => position(atoms[i]));
        const center = times(plus(...corners), 1 / ring.length);
        const axis = unit(plus(...corners.map((p, k) => cross(minus(p, center), minus(corners[(k + 1) % ring.length], center)))));
        return { ring, axis, points: [0, 1, -1].map(h => plus(center, times(axis, h / BOHR))) };
    });
    const tensors = (await shieldingTensors(calc, D1s, [...atoms.map(position), ...rings.flatMap(r => r.points)])).map(t => t.total);
    const mean = M => (M[0] + M[4] + M[8]) / 3;
    return {
        shieldings: atoms.map((a, i) => {
            if (a.charge !== a.Z) return null;
            const values = principal(symmetric(tensors[i])).sort((p, q) => p - q);
            return { isotropic: mean(tensors[i]), anisotropy: values[2] - (values[0] + values[1]) / 2, principal: values };
        }),
        rings: rings.map(({ ring, axis }, r) => {
            const [middle, ...sides] = tensors.slice(atoms.length + 3 * r, atoms.length + 3 * r + 3);
            const along = M => axis.reduce((sum, u, k) => sum + axis.reduce((s, v, l) => s + u * M[3 * k + l] * v, 0), 0);
            const both = f => -(f(sides[0]) + f(sides[1])) / 2;
            return { atoms: ring, center: -mean(middle), above: both(mean), along: both(along) };
        }),
    };
}
