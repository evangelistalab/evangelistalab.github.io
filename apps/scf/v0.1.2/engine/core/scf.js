// Hartree–Fock and Kohn–Sham calculations with density fitting, with no page
// code. Closed shells are spin-restricted, everything else spin-unrestricted.
//
//   (μν|λσ) ≈ Σ_Q B_μν^Q B_λσ^Q,   B_μν^Q = Σ_P [L⁻¹]_QP (P|μν),   (P|Q) = L Lᵀ
//
// so the Coulomb and exchange matrices need no four-index integrals:
//
//   J_μν = Σ_Q B_μν^Q Σ_λσ B_λσ^Q D_λσ,   K_μν = Σ_iQ (B O)_μi^Q w_Q (B O)_νi^Q,
//
// with the fraction of exact exchange in the weights w (fit.js).

import { FITTING, basisName, loadElements, loadMolecule, makeAtoms, makeBasis, makeFitting, makeGhost } from './basis.js';
import { Clock } from './clock.js';
import { Diis } from './diis.js';
import { dispersion } from './dispersion.js';
import { addProjectors } from './ecp.js';
import { makeFit } from './fit.js';
import { METHODS } from './functionals.js';
import { atomsGuess, freeAtoms, screeningCharges } from './guess.js';
import { note, noted } from './journal.js';
import { axpy, columns, density, dot, fromTriangles, largest, matmul, packDensity, total, unpack } from './linalg.js';
import { loadKernels, releaseAll } from './native.js';
import { nonlocalPotential } from './nonlocal.js';
import { repulsion } from './nuclei.js';
import { diagonalize, inverseSqrt, reorthonormalize, rotateOrbitals } from './orbitals.js';
import { countElectrons } from './parts.js';
import { choosePool } from './pool.js';
import { descend, examine, leave } from './second-order.js';
import { cut, join } from './share.js';
import { Solvent } from './solvent.js';
import { SOLVENTS } from './solvents.js';

const MAX_FIT_MEMORY = 1.5e9;           // bytes for the fitted integrals
const MAX_ITERATIONS = 100;
const MAX_DIIS = 30;                    // iterations before the second-order method
const DIFFICULT = 12;                   // iterations after which to give up some shortcuts
const SINGLE = { exchange: true, functional: true, matrix: true, density: true };
const DOUBLE = { exchange: false, functional: false, matrix: false, density: false };
const MORE_NOISE = 100;                 // on a graphics processor, for the matrix of the functional
// The response of the orbitals does not need as many points as the energy
const IN_FIELD = 1e-8;                   // tolerance in an electric field, for differences of the forces
const RESPONSE_GRIDS = { coarse: 'coarse', medium: 'coarse', fine: 'medium' };

const hasExchange = method => Boolean(method.exx || method.long);

// What countElectrons returns, for atoms from makeAtoms, and also core, the number of electrons in
// core potentials, and counts, that of occupied orbitals of each spin, or one for closed shells
function occupy(atoms, charge, multiplicity) {
    const { electrons, nAlpha, nBeta } = countElectrons(atoms, charge, multiplicity);
    const core = atoms.reduce((s, a) => s + a.Z - a.charge, 0);
    const counts = (nAlpha === nBeta ? [nAlpha] : [nAlpha, nBeta]).map(k => k - core / 2);
    if (Math.min(...counts) < 0) throw new Error('This charge would take electrons from the core that the basis set leaves out.');
    return { electrons, core, nAlpha, nBeta, counts };
}

// The parts of the energy that do not depend on the electrons, and the dispersion correction
async function classicalParts(atoms, method, optional) {
    const correction = await dispersion(atoms, method, optional);
    return { classical: { nuclear: repulsion(atoms), ...(correction && { dispersion: correction.energy }) }, correction };
}

// input: { atoms: [{ symbol, x, y, z }] in Å, charge, multiplicity, method, basis,
//   grid: 'coarse', 'medium' or 'fine', and responseGrid,
//   that for the response of the orbitals, if not the usual one; guess: 'sap' or 'sad';
//   gpu, true to use the graphics processor if there is one and it helps;
//   dispersion, true to add the D3 correction if the method has one; solvent, a key of
//   SOLVENTS or null;
//   and vibrations, excited and magnetic, set if these will follow }
// report(kind, value) is called with 'stage' (text), 'progress' (0 to 1), and
//   'iteration' ({ iteration, energy, change, error }).
// options: start, orbitals of this or a nearby geometry, for the first guess; same, if they are of
//   this geometry and basis set; tolerance,
//   for the largest element of FDS − SDF; pool, to choose the engines; check, to test if
//   the solution is a minimum, and go on to one that is.
//
// The result has the energies; with check, stability, the curvatures of examine in
// second-order.js, and lowered, the energy won by leaving other solutions; and calc,
// which stays in this thread, for what comes after:
//   atoms, basis, set, naux; free, from freeAtoms; exact, dft and nonlocal, true for exact
//   exchange, a functional and nonlocal correlation; S, T (of the kinetic energy) and dipole
//   [x, y, z], n × n; fit, from makeFit; pool, which holds the rest;
//   responseGrid, null without a functional; dispersion, null or what that function returns;
//   solvent, a Solvent or null, and solvation(), which resolves to the energy that it wins
//   compared with the molecule on its own at the same geometry, while the engines have this one;
//   inField(field, start), which resolves to the next three in an electric field [x, y, z]
//   (Eh/(e bohr)), beginning with some orbitals;
//   within({ atoms, charge, multiplicity }), which resolves to the energy of a part of the
//   molecule, with the numbers of its atoms, in the basis of all, while the engines have it;
//   Os, the occupied orbitals { O, no } of each spin (one for closed shells), with
//   their density D and Fock matrices Fs; and all orbitals { C, eps, m } of these.
export async function runSCF(input, report = () => {}, { start = null, same = false, tolerance = 1e-5, pool = null, check = false } = {}) {
    // Orbitals of the same calculation, if it stopped after some iterations
    const place = JSON.stringify([input.atoms, input.charge, input.multiplicity]);
    const latest = same ? null : await noted('orbitals', place);
    if (latest) [start, same] = [latest, true];
    const clock = new Clock();
    await loadKernels();
    countElectrons(input.atoms, input.charge, input.multiplicity);
    const method = METHODS[input.method];
    const [set, fitting] = await Promise.all([input.basis, FITTING].map(name => loadElements(name, input.atoms)));
    const atoms = makeAtoms(input.atoms, set);
    const { electrons, core, nAlpha, nBeta, counts } = occupy(atoms, input.charge, input.multiplicity);
    const { classical, correction } = await classicalParts(atoms, method, input.dispersion);

    report('stage', 'Starting guess');
    releaseAll();
    const charges = await screeningOf(input, atoms);
    const free = freeAtoms(atoms, set, fitting, input.basis);
    clock.lap('guess');

    report('stage', 'Integrals');
    const basis = makeBasis(atoms, set);
    const aux = makeFitting(atoms, fitting);
    const { n } = basis;
    const naux = aux.n;
    if (n * (n + 1) * naux * 4 > MAX_FIT_MEMORY) {
        throw new Error(`This molecule is too large for the browser: ${n} basis functions and ${naux} fitting functions.`);
    }
    loadMolecule(atoms, basis, aux, set);
    pool ??= await choosePool(n * n * naux * (method.terms ? 4 : 1) * (input.vibrations || input.excited || input.magnetic ? 10 : 1));
    const setup = pool.run('setup', () => ({ atoms, set, fitting, gpu: Boolean(input.gpu), occupied: hasExchange(method) ? Math.max(...counts) : 0 }));
    const integrals = pool.run('integrals', () => null, { progress: f => report('progress', f) });
    // While the engines work, this thread factors the metric
    const fit = makeFit(naux, method);
    const [S, T, V, ...dipole] = fromTriangles(await setup, n);
    addProjectors(atoms, basis, set, V);
    // Orthonormal combinations of the basis functions. The orbitals of a nearby
    // geometry will do, unless some were left out.
    const near = start?.every(o => o.m === n || same) ? start.map(o => ({ ...o, C: reorthonormalize(o.C, S, n, o.m) })) : null;
    const usable = near?.every(o => o.C) ?? false;
    const X = usable ? { X: near[0].C, n, m: near[0].m } : inverseSqrt(S, n);
    if (Math.max(...counts) > X.m) {
        throw new Error(`${basisName(input.basis)} has only ${X.m} orbital${X.m === 1 ? '' : 's'} here, too few for this many electrons.`);
    }
    await integrals;
    const fits = await pool.run('fit', () => ({ fit }));
    await pool.run('collect', part => fits.map(f => ({ rows: f.rows, piece: f.pieces[part] })), {
        transfer: parts => parts.map(p => p.piece.buffer),
    });
    clock.lap('integrals');
    const solvent = input.solvent ? new Solvent(atoms, aux, fit, SOLVENTS[input.solvent]) : null;
    if (solvent) clock.lap('solvent');

    const level = input.grid ?? 'medium';
    let gridPoints = 0;
    if (method.terms) {
        report('stage', 'Grid');
        gridPoints = (await pool.run('makeGrid', () => ({ method: input.method, level }))).reduce((a, b) => a + b);
        clock.lap('grid');
    }

    report('stage', 'SCF');
    const system = { basis, naux, S, pool, solvent, exact: hasExchange(method), dft: Boolean(method.terms), nonlocal: Boolean(method.vv10) };
    const problem = { system, n, S, T, V, H: T.map((t, i) => t + V[i]), classical, method, pool, clock, solvent };
    // The orbitals of a nearby geometry can start the iterations themselves
    const first = usable ? near : await firstOrbitals(problem, X, counts, charges, free);
    const { found, stability, lowered } = await settle({ ...problem, save: now => note('orbitals', () => now, place) }, X, counts, first, tolerance, report, check);
    const { converged, history, Os, state, orbitals } = found;
    await pool.run('freeGpu', () => null);                     // what follows may take long, without it
    return {
        converged, history, energy: state.energy, stability: stability && summary(stability),
        lowered, electrons, core, nAlpha, nBeta, restricted: counts.length === 1,
        orbitals: orbitals.map(({ eps }, s) => ({ eps, no: counts[s] })),
        gridElectrons: method.terms ? state.electrons + core : null, time: clock.time,
        size: { basis: n, fitting: naux, grid: gridPoints },
        calc: {
            ...system, atoms, set, free, T, dipole, fit,
            responseGrid: method.terms ? input.responseGrid ?? RESPONSE_GRIDS[level] : null, dispersion: correction,
            Os, D: state.D, Fs: state.Fs, orbitals, ...variants({ input, problem, atoms, aux, fit, set, free, dipole, X, counts, tolerance, found }),
        },
    };
}

// solvation, inField and within of the calc above: other calculations with the same functions and engines
function variants({ input, problem, atoms, aux, fit, set, free, dipole, X, counts, tolerance, found }) {
    const { system, n, T, V, H, method, pool, solvent } = problem;
    const { orbitals, state } = found;
    const quiet = () => {};
    const converged = (inside, what) => {
        if (!inside.converged) throw new Error(`The calculation ${what} did not converge.`);
        return inside;
    };
    const solvation = async () => {
        const alone = await iterate({ ...problem, solvent: null, clock: new Clock() }, X, counts, orbitals, tolerance, quiet);
        return state.energy.total - converged(alone, 'without the solvent').state.energy.total;
    };
    const inField = async (field, start) => {
        const [V_, H_] = [V, H].map(M => M.slice());
        field.forEach((f, k) => [V_, H_].forEach(M => axpy(f, dipole[k], M)));
        const inside = await iterate({ ...problem, V: V_, H: H_, clock: new Clock() }, X, counts, start, Math.min(tolerance, IN_FIELD), quiet, { near: true });
        const { Os, state: { D, Fs } } = converged(inside, 'in an electric field');
        return { Os, D, Fs };
    };
    const within = async ({ atoms: mine, charge, multiplicity }) => {
        const real = mine.map(i => atoms[i]);
        const all = atoms.map((a, i) => (mine.includes(i) ? a : makeGhost(a)));
        const { counts: some } = occupy(real, charge, multiplicity);
        const [V_] = fromTriangles(await pool.run('attraction', () => ({ atoms: all })), n);
        addProjectors(all, system.basis, set, V_);
        const cavity = solvent && new Solvent(real, aux, fit, SOLVENTS[input.solvent]);
        const part = {
            ...problem, system: { ...system, solvent: cavity }, V: V_, H: T.map((t, i) => t + V_[i]),
            classical: (await classicalParts(real, method, input.dispersion)).classical, clock: new Clock(), solvent: cavity,
        };
        const own = free.map((f, i) => (mine.includes(i) ? f : { ...f, O: new Float64Array(0), no: 0 }));
        const first = await firstOrbitals(part, X, some, await screeningOf(input, all), own);
        const { found: inside } = await settle(part, X, some, first, tolerance, quiet, true);
        return converged(inside, 'of a part of the molecule').state.energy;
    };
    return { solvation: solvent && solvation, inField, within };
}

const screeningOf = ({ guess }, atoms) => (guess === 'sad' ? null : screeningCharges(atoms));

// Orbitals to start from. SAP gives some, with the screening charges, or null for SAD. The atoms
// of that do not have the right occupations, so they need a Fock matrix first.
async function firstOrbitals(problem, X, counts, charges, free) {
    const { n, H, pool } = problem;
    if (charges) {
        const [screening] = fromTriangles(await pool.run('screening', () => ({ charges })), n);
        const orbitals = diagonalize(H.map((h, i) => h + screening[i]), X);
        return counts.map(() => orbitals);
    }
    const guess = atomsGuess(free);
    return (await fockMatrices(problem, counts.map(() => guess), SINGLE)).Fs.map(F => diagonalize(F, X));
}

// Solve the SCF equations, if necessary with the second-order method, and with check, go on to a
// minimum. Returns found, from iterate or descend, with the history of all iterations, and
// stability and lowered as in the result of runSCF, but with the directions of examine.
async function settle(problem, X, counts, first, tolerance, report, check) {
    const { system, clock } = problem;
    let found = await iterate(problem, X, counts, first, tolerance, report);
    const { history } = found;
    const goDown = async from => {
        report('stage', 'Second-order SCF');
        const lower = await descend(system, counts, from, Os => fockMatrices(problem, Os, DOUBLE), tolerance, ({ energy, error }) => {
            history.push({ iteration: history.length + 1, energy, change: energy - history.at(-1).energy, error });
            report('iteration', history.at(-1));
            clock.lap('algebra');
            return history.length < MAX_ITERATIONS;
        });
        return { ...lower, history };
    };
    if (!found.converged) found = await goDown(found.lowest);
    let stability = null;
    let saddle = null;                                          // energy of one that was left
    while (check && found.converged) {
        report('stage', 'Is this solution a minimum?');
        stability = await examine({ ...system, ...found });
        clock.lap('stability');
        if (!stability?.own.downhill || history.length > MAX_ITERATIONS / 2) break;
        saddle ??= found.state.energy.total;
        found = await goDown(leave({ ...system, ...found }, stability.own.x));
    }
    return { found, stability, lowered: saddle === null ? 0 : saddle - found.state.energy.total };
}

// The curvatures of examine without the directions
export const summary = curvatures => Object.fromEntries(Object.entries(curvatures).map(([kind, c]) => [kind, c && { curvature: c.curvature, downhill: c.downhill }]));

// Fock matrices Fs of the spin densities Ds = O Oᵀ, the total density D, and the parts
// of the energy. single: use single precision for the exchange, with errors around
// 1e-6 Eh, and for the functional, which means its matrix, where they do not affect the energy. Only on
// a graphics processor, matrix allows larger errors in that, and density single precision for the
// density on the grid, with errors around 1e-5 Eh: rough is true if that was used.
async function fockMatrices({ n, T, V, H, classical, method, pool, clock, solvent }, Os, single) {
    const Ds = Os.map(({ O, no }) => density(O, n, no));
    const D = Ds.length === 1 ? Ds[0].map(x => 2 * x) : Ds[0].map((x, i) => x + Ds[1][i]);
    const packed = packDensity(D, n);
    clock.lap('algebra');
    const jk = pool.run('coulombExchange', () => ({ D: packed, Os: hasExchange(method) ? Os : [], single: single.exchange }));
    // Queue the next task for the workers right away; without workers, wait to time
    // the two separately
    if (pool.parts === 1) await jk;
    const xc = method.terms ? pool.run('exchangeCorrelation', () => ({ Os, single: single.functional, roughMatrix: single.matrix, roughDensity: single.density })) : null;
    const nonlocal = method.vv10 ? nonlocalPotential(pool, Os) : null;
    const fitted = solvent ? pool.run('densityOfFit', () => ({ D: packed })) : null;
    const parts = await jk;
    const J = unpack(total(parts.map(p => p.J)), n);
    const energy = { ...classical, kinetic: dot(D, T), attraction: dot(D, V), coulomb: 0.5 * dot(D, J), exchange: 0, xc: 0 };
    const Fs = Ds.map((Ds_, s) => {
        const F = H.map((h, i) => h + J[i]);
        if (hasExchange(method)) {
            const K = total(parts.map(p => p.Ks[s]));
            axpy(-1, K, F);
            energy.exchange -= 0.5 * (Ds.length === 1 ? 2 : 1) * dot(Ds_, K);
        }
        return F;
    });
    clock.lap('jk');
    let electrons = 0;
    let rough = false;
    const addHalf = (half, F) => {
        for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) F[i * n + j] += half[i * n + j] + half[j * n + i];
    };
    if (xc) {
        const done = await xc;
        Fs.forEach((F, s) => addHalf(total(done.map(p => p.Vs[s])), F));
        for (const p of done) {
            energy.xc += p.energy;
            electrons += p.electrons;
            rough ||= Boolean(p.rough);
        }
        clock.lap('xc');
    }
    if (nonlocal) {
        const { energy: found, V: half } = await nonlocal;
        energy.nonlocal = found;
        Fs.forEach(F => addHalf(half, F));
        clock.lap('nonlocal');
    }
    if (solvent) {
        const pieces = await fitted;
        const naux = pieces.reduce((sum, d) => sum + d.length, 0);
        const { energy: found, s } = solvent.polarize(join(pieces, 1, naux));
        energy.solvent = found;
        const mine = cut(s, naux, pool.parts);
        const more = unpack(total(await pool.run('potentialOfFit', part => ({ s: mine[part] }))), n);
        Fs.forEach(F => axpy(1, more, F));
        clock.lap('solvent');
    }
    energy.total = Object.values(energy).reduce((a, b) => a + b, 0);
    return { D, Fs, energy, electrons, rough };
}

// Repeat until the orbitals and the Fock matrices they make agree. Returns converged,
// history, the last occupied orbitals Os, with their Fock matrices in state, and all
// orbitals of these; and the orbitals of the lowest energy found. near: are the first orbitals so
// close to the solution that single precision would not help?
async function iterate(problem, X, counts, orbitals, tolerance, report, { near = false } = {}) {
    const { n, S, method, clock, save } = problem;
    const { m } = X;
    const diis = new Diis();
    const history = [];
    // Rounding in single precision, multiplied by the elements of X, limits how small
    // the errors become. These are large if the basis functions are nearly dependent.
    const noise = 1e-7 * largest(X.X);
    let rotate = true;                                          // instead of diagonalizing
    let single = near ? DOUBLE : SINGLE;
    let rough = false;
    let best = { energy: Infinity };
    for (let iteration = 1; ; iteration++) {
        const Os = orbitals.map(({ C }, s) => ({ O: columns(C, n, m, 0, counts[s]), no: counts[s] }));
        // Single precision is enough to approach the solution, but the last iterations
        // need more
        const [previous, wasRough] = [single, rough];
        const before = iteration <= DIFFICULT ? history.at(-1)?.error ?? 1 : 0;
        const far = before > 10 * Math.max(tolerance, noise);
        single = near ? DOUBLE : { exchange: hasExchange(method) && far, functional: before > noise, matrix: before > MORE_NOISE * noise, density: far };
        const state = await fockMatrices(problem, Os, single);
        rough = state.rough;
        const errors = state.Fs.map((F, s) => commutator(F, S, Os[s], X));
        const error = Math.max(...errors.map(largest));
        const energy = state.energy.total;
        if (!Number.isFinite(energy)) throw new Error('The SCF diverged.');
        if (energy < best.energy) best = { energy, orbitals };
        const change = history.length ? energy - history.at(-1).energy : null;
        history.push({ iteration, energy, change, error });
        report('iteration', history.at(-1));
        let converged = !single.exchange && !state.rough && error < tolerance
            && (previous.exchange || wasRough || Math.abs(change ?? 1) < Math.max(1e-7, 10 * tolerance ** 2));

        const rotated = rotate;
        const join = Ms => (Ms.length === 1 ? Ms[0] : Float64Array.from([...Ms[0], ...Ms[1]]));
        const F = converged ? join(state.Fs) : diis.extrapolate(join(state.Fs), join(errors));
        orbitals = counts.map((no, s) => {
            const Fspin = F.subarray(s * n * n, (s + 1) * n * n);
            if (rotate && !converged && no) {
                const next = rotateOrbitals(orbitals[s], Fspin, n, no, Math.max(0.03 * error, Math.min(1e-7, 0.1 * tolerance)));
                if (next) return next;
                rotate = false;
            }
            return diagonalize(Fspin, X);
        });
        if (iteration === DIFFICULT) rotate = false;
        save?.(orbitals);
        // The rotated orbitals can converge to a state with an empty orbital below
        // an occupied one: then go on from the lowest orbitals
        if (converged && rotated && isExcited(state.Fs, Os, orbitals, n)) {
            converged = false;
            rotate = false;
        }
        clock.lap('algebra');
        if (converged || iteration === MAX_DIIS) return { converged, history, Os, state, orbitals, lowest: best.orbitals };
    }
}

// Error FDS − SDF of a spin in the orthogonal basis X, from (Xᵀ F O)(Xᵀ S O)ᵀ
function commutator(F, S, { O, no }, { X, n, m }) {
    const [left, right] = [F, S].map(M => matmul(X, matmul(M, O, n, n, no), m, n, no, { ta: true }));
    const e = matmul(left, right, m, no, m, { tb: true });
    for (let i = 0; i < m; i++) {
        for (let j = 0; j <= i; j++) {
            const d = e[i * m + j] - e[j * m + i];
            e[i * m + j] = d;
            e[j * m + i] = -d;
        }
    }
    return e;
}

// Are the occupied orbitals not the lowest ones of their Fock matrices?
function isExcited(Fs, Os, orbitals, n) {
    const lowest = orbitals.reduce((sum, { eps }, s) => sum + eps.subarray(0, Os[s].no).reduce((a, b) => a + b, 0), 0);
    const now = Os.reduce((sum, { O, no }, s) => sum + dot(O, matmul(Fs[s], O, n, n, no)), 0);
    return now > lowest + 1e-4;
}
