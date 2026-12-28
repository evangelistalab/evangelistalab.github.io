// Excited states by linear-response time-dependent DFT (TDDFT), or time-dependent
// Hartree–Fock. Excitations X and de-excitations Y between occupied i and virtual
// orbitals a are the solutions of
//
//   (A + B)(X + Y) = ω (X − Y),   (A − B)(X − Y) = ω (X + Y),
//
// where A holds the orbital energy differences, and both A and B the change of the
// Fock matrix with the density. The Tamm–Dancoff approximation (TDA), which for
// Hartree–Fock is configuration interaction singles (CIS), leaves out B: A X = ω X.
//
// Molecules that differ from their mirror image absorb left and right circularly polarized
// light differently (circular dichroism). The rotatory strength of a state n tells how much:
//
//   R = Im ⟨0|μ|n⟩ · ⟨n|m|0⟩ = α / (2 ω) ⟨0|∇|n⟩ · ⟨0|r × ∇|n⟩,
//
// with the magnetic moment m, and with the electric one μ from the velocity of the electrons.
// So R does not depend on where the origin is, as it would with μ = −r in a finite basis.
//
// X-rays excite the electrons of the innermost shell. These states lie far above many others,
// but hardly mix with them, so they are the lowest ones if only the 1s orbitals of an element
// can lose electrons (core–valence separation; Cederbaum, Domcke and Schirmer, Phys. Rev. A
// 22, 206).
//
// The lowest solutions are found in a small space that grows by the errors of the
// current ones (Davidson; Stratmann, Scuseria and Frisch, J. Chem. Phys. 109, 8218).

import { momentumMatrices } from './dichroism.js';
import { addProjectorVelocity } from './ecp.js';
import { Failure } from './errors.js';
import { note, noted } from './journal.js';
import { columns, dot, eigh, matmul, part, stack } from './linalg.js';
import { OrbitalSpace } from './orbital-space.js';
import { SmallSpace, orthonormal } from './small-space.js';
import { ALPHA } from './units.js';

const CONVERGED = 1e-4;                 // norm of the errors of the equations
const MAX_ITERATIONS = 60;
const EXTRA = 8;                        // states to follow beyond those asked for
const DEGENERATE = 1e-5;                // Eh, between states of the same energy
const SHOWN = 0.05;                     // smallest weight of a transition to report
const KEPT = 1e-3;                      // smallest weight of a natural transition orbital
const PRESENT = 0.05;                   // smallest share of an atom in a core orbital to report

// calc: from a well converged result of runSCF. spins: 'singlet', 'triplet' or 'both',
// for closed shells; tamm: use the TDA; edge: null, or the element whose 1s electrons are
// excited. Returns
//   states: by increasing energy { spin: 'singlet', 'triplet' or null for open shells,
//     energy in Eh, strength (of the oscillator), dipole of the transition in e bohr,
//     rotation (the rotatory strength) in e² bohr², transitions: [{ spin, from, to, weight, atoms }]
//     between orbitals, for an edge with the atoms that the first one is on };
//   unstable: spins for which the ground state is not a minimum of the energy, and
//     excitation energies are not real or negative;
//   natural: for each state, its pairs of natural transition orbitals
//     [{ spin, weight, hole, electron }], by decreasing weight.
export async function excitedStates(calc, { count, spins = 'singlet', tamm = false, edge = null }, report = () => {}) {
    const cores = edge && coreOrbitals(calc, edge);
    // The molecules of a solvent do not turn during the excitation
    const space = new OrbitalSpace(calc, { fast: true, among: cores?.map(list => list.map(({ orbital }) => orbital)) });
    const closed = space.states.length === 1;
    const kinds = !closed ? [null] : spins === 'both' ? ['singlet', 'triplet'] : [spins];
    const found = [];
    const unstable = [];
    if (space.size) {
        report('stage', 'Excited states');
        await space.prepare({ matrices: 2 });
        for (const [k, kind] of kinds.entries()) {
            const states = await lowestStates(space, { count, triplet: kind === 'triplet', tamm }, f => report('progress', (k + f) / kinds.length));
            if (states) found.push(...states.map(state => ({ ...state, kind })));
            else unstable.push(kind);
        }
    }
    if (!found.length) return { states: [], natural: [], unstable };
    found.sort((a, b) => a.omega - b.omega);

    const dipoles = space.toVirtual(space.timesOccupied(calc.dipole));
    const velocities = space.toVirtual(space.timesOccupied(await velocityMatrices(calc)));
    const results = found.map(({ omega, R, L, kind }) => {
        // Both spins of a closed shell contribute the same, or cancel in a triplet
        const factor = kind === 'triplet' ? 0 : closed ? -Math.SQRT2 : -1;
        const dipole = Array.from(matmul(dipoles, R, 3, space.size, 1), d => factor * d);
        const velocity = matmul(velocities, L, 6, space.size, 1).map(v => factor * v);
        const transitions = space.states.flatMap(({ no, nv, start, occupied, virtual }, spin) => Array.from({ length: no * nv }, (_, k) => ({
            spin, from: occupied[k % no], to: virtual[Math.floor(k / no)], weight: R[start + k] * L[start + k],     // X² − Y²
            atoms: cores?.[spin][k % no].atoms ?? null,
        }))).filter(t => t.weight > SHOWN).sort((a, b) => b.weight - a.weight);
        return {
            state: { spin: kind, energy: omega, strength: 2 / 3 * omega * dot(dipole, dipole), dipole,
                rotation: ALPHA / (2 * omega) * dot(part(velocity, 0, 3), part(velocity, 1, 3)), transitions },
            pairs: naturalOrbitals(space, R.map((r, k) => (r + L[k]) / 2)),
        };
    });
    return { states: results.map(r => r.state), natural: results.map(r => r.pairs), unstable };
}

// The 1s orbitals of all atoms of an element for each spin, as { orbital, atoms }, by their
// overlap with those of free atoms. Atoms with the same surroundings share them.
function coreOrbitals({ atoms, basis: { n, atomOf }, S, orbitals, Os, free }, symbol) {
    const mine = atoms.flatMap((a, i) => (a.symbol === symbol ? [i] : []));
    if (!mine.length) throw new Failure('invalid-input', `There is no ${symbol} in this molecule.`);
    if (atoms[mine[0]].charge !== atoms[mine[0]].Z) throw new Failure('not-possible', `This basis set replaces the 1s electrons of ${symbol} by a core potential.`);
    // Their first functions are of l = 0, and so is the first orbital
    const inner = new Float64Array(mine.length * n);
    mine.forEach((atom, row) => {
        const start = atomOf.indexOf(atom);
        for (let i = 0; i < free[atom].n; i++) inner[row * n + start + i] = free[atom].O[i * free[atom].no];
    });
    const SI = matmul(inner, S, mine.length, n, n);
    return orbitals.map(({ C, m }, s) => {
        const overlaps = matmul(SI, C, mine.length, n, m);
        return Array.from({ length: Os[s].no }, (_, orbital) => {
            const shares = mine.map((_atom, row) => overlaps[row * m + orbital] ** 2);
            return { orbital, share: shares.reduce((a, b) => a + b), atoms: mine.filter((_atom, row) => shares[row] > PRESENT) };
        }).sort((a, b) => b.share - a.share).slice(0, mine.length).sort((a, b) => a.orbital - b.orbital).map(({ orbital, atoms: on }) => ({ orbital, atoms: on }));
    });
}

// Matrices of the velocity ∇ and of r × ∇, for x, y and z of both, with core potentials
async function velocityMatrices(calc) {
    const { gradient, moments } = await momentumMatrices(calc);
    const turning = [[5, 7], [6, 2], [1, 3]].map(([p, m]) => moments[p].map((x, i) => x - moments[m][i]));
    const Ms = [...gradient, ...turning];
    addProjectorVelocity(calc.atoms, calc.basis, calc.set, Ms);
    return Ms;
}

// Lowest solutions { omega, R = X + Y, L = X − Y } with R · L = 1, or null if there are
// some that are not real or negative: as many as count, and any others with the energy
// of the last one. progress(fraction)
async function lowestStates(space, { count, triplet, tamm }, progress) {
    const { gaps, size } = space;
    const followed = Math.min(count + EXTRA, size);
    // Start from the smallest energy differences
    let trial = new Float64Array(followed * size);
    Array.from(gaps.keys()).sort((a, b) => gaps[a] - gaps[b]).slice(0, followed).forEach((k, y) => { trial[y * size + k] = 1; });
    // Or from the last approximation, if this stopped before
    const check = `${size} ${count} ${triplet} ${tamm}`;
    trial = await noted('states', check) ?? trial;
    const small = new SmallSpace(size);
    let first = null;
    let done = 0;
    for (let iteration = 0; iteration < MAX_ITERATIONS; iteration++) {
        const [plus, minus] = await space.multiply(trial, { triplet, antisymmetric: true });
        small.add(trial, tamm ? [plus.map((x, k) => (x + minus[k]) / 2)] : [plus, minus]);
        const states = small.solve(followed);
        if (!states || states[0].omega < 0) return null;

        // The energy of a state can still change by about the size of its errors. One
        // that could end up among those asked for matters as much as them.
        const last = states[Math.min(count, states.length) - 1]?.omega;
        const matter = states.filter((s, k) => k < count || s.omega - s.error < last + DEGENERATE);
        const worst = Math.max(CONVERGED, ...matter.map(s => s.error));
        first ??= Math.max(worst, 10 * CONVERGED);
        done = Math.max(done, Math.log(worst / first) / Math.log(CONVERGED / first));
        progress(done);
        note('states', () => orthonormal(stack(states.flatMap(({ R, L }) => (tamm ? [R] : [R, L]))), size), check);
        trial = small.newDirections(matter.filter(s => s.error > CONVERGED), gaps);
        // Converged, or the small space is complete
        if (!trial.length) return states.filter((s, k) => k < count || s.omega < last + DEGENERATE);
    }
    throw new Failure('not-converged', 'The excited states did not converge.');
}

// Pairs of orbitals that describe a state best: the electron leaves hole and enters
// electron. Singular vectors of X, as weight and coefficients in the basis.
function naturalOrbitals(space, X) {
    const { n, states } = space;
    const found = space.split(X).map((x, s) => {
        const { no, nv } = states[s];
        return no && nv ? eigh(matmul(x, x, no, nv, no, { ta: true }), no) : null;
    });
    const all = dot(X, X);
    const changes = space.toOrbitals(X);
    return found.flatMap((f, s) => {
        if (!f) return [];
        const { O, no } = states[s];
        const [holes, electrons] = [O, changes[s]].map(C => matmul(C, f.vectors, n, no, no));
        const column = (M, k) => columns(M, n, no, k, k + 1);
        return Array.from(f.values, (value, k) => ({ value, k })).filter(({ value }) => value > KEPT * all).map(({ value, k }) => ({
            spin: s, weight: value / all, hole: column(holes, k), electron: column(electrons, k).map(x => x / Math.sqrt(value)),
        }));
    }).sort((a, b) => b.weight - a.weight);
}
