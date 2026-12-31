// Normal modes, infrared and Raman intensities and thermochemistry from a Hessian, for an
// ideal gas of rigid rotors and harmonic oscillators.

import { columns, dot, eigh, matmul } from './linalg.js';
import { massOf, rigidMotions, rotorMoments, without } from './structure.js';
import { ALPHA, BOHR, CM, ROTATORY } from './units.js';
import { inner, norm, position } from './vectors.js';

const WAVENUMBER = 5140.4871;           // cm⁻¹ of a harmonic frequency of 1 (Eh/bohr²/u)^½
const INTENSITY = 974.8801;             // km/mol for a dipole derivative of 1 e/u^½
const ROTATION = 1e4 * ROTATORY * ALPHA * (WAVENUMBER / CM) ** 2;       // 10⁻⁴⁴ esu² cm² for a product of 1 e/u^½ and 1 atomic unit/u^½
const FORCELESS = 4.5e-4;               // Eh/bohr, largest force at a stationary point
const TINY = 30;                        // cm⁻¹, imaginary frequencies that small numerical errors can cause

// Is a geometry a stationary point of the energy, and of which kind? force is the
// largest one, or null if not known, and modes those of normalModes, if known:
// 'unknown', 'slope', 'stationary' (of an unknown kind), 'minimum', 'transition' if there is
// one way down, 'saddle' if there are more, or 'flat' if the frequencies are too small to tell.
export function kindOfPoint(force, modes = null) {
    if (force === null) return 'unknown';
    if (force > FORCELESS) return 'slope';
    if (!modes) return 'stationary';
    const order = imaginary(modes).length;
    if (order) return order === 1 ? 'transition' : 'saddle';
    return modes.some(m => m.frequency < 0) ? 'flat' : 'minimum';
}

// The modes along which the energy surely goes down
export const imaginary = modes => modes.filter(m => m.frequency < -TINY);

// atoms in any unit; hess in Eh/bohr²; dipoles, derivatives of the dipole (3 × 3
// atoms, in e); axial, null or the axial tensors of dichroism.js; raman, null or the derivatives
// of the polarizability from raman.js. Returns the modes by
// increasing frequency: { frequency in cm⁻¹, negative if imaginary; intensity in km/mol;
// rotation, null or the rotatory strength in 10⁻⁴⁴ esu² cm²; scattering, null or { activity in
// Å⁴/u, depolarization } of Raman scattering; displacements, 3 per atom, with
// the largest atom moving by 1 }.
export function normalModes(atoms, hess, dipoles, { axial = null, raman = null } = {}) {
    const n3 = 3 * atoms.length;
    const masses = atoms.map(a => massOf(a.symbol));
    const { values, vectors, weights } = curvatures(restoreInvariance(hess, atoms.length), atoms.map(position), masses);
    return Array.from(values, (value, k) => {
        const move = weights.map((w, i) => vectors[i * values.length + k] * w);
        const along = tensors => Array.from({ length: tensors.length / n3 }, (__, q) => dot(move, tensors.subarray(q * n3, (q + 1) * n3)));
        const change = along(dipoles);
        const farthest = Math.max(...atoms.map((__, a) => norm(move.subarray(3 * a, 3 * a + 3))));
        return {
            frequency: Math.sign(value) * Math.sqrt(Math.abs(value)) * WAVENUMBER,
            intensity: INTENSITY * norm(change) ** 2, rotation: axial && ROTATION * inner(change, along(axial)), scattering: raman && scattering(along(raman)),
            displacements: Array.from(move, v => v / farthest),
        };
    });
}

// Raman activity in Å⁴/u for the change a of the polarizability along a mode, 3 × 3 in
// bohr²/u^½: 45 times the square of its mean, and 7 times that of its anisotropy. The
// depolarization ratio is how much of the light, if it was polarized in a plane, turns its
// polarization: ¾ unless the vibration keeps all the symmetry of the molecule.
function scattering(a) {
    const mean = (a[0] + a[4] + a[8]) / 3;
    const anisotropy = ((a[0] - a[4]) ** 2 + (a[4] - a[8]) ** 2 + (a[8] - a[0]) ** 2) / 2 + 3 * (a[1] ** 2 + a[2] ** 2 + a[5] ** 2);
    const whole = 45 * mean ** 2 + 4 * anisotropy;
    return { activity: BOHR ** 4 * (whole + 3 * anisotropy), depolarization: whole > 1e-9 ? 3 * anisotropy / whole : 0 };
}

// Curvatures (values, increasing) of a Hessian at some points, and their directions (vectors,
// in columns), without the translations and rotations: all in coordinates times √mass, and
// weights has the 1/√mass of each coordinate
export function curvatures(hess, points, masses = points.map(() => 1)) {
    const n3 = 3 * points.length;
    const rigid = rigidMotions(points, masses);
    const count = n3 - rigid.length;
    const weights = Float64Array.from({ length: n3 }, (_, i) => 1 / Math.sqrt(masses[Math.floor(i / 3)]));
    const H = hess.map((v, k) => v * weights[Math.floor(k / n3)] * weights[k % n3]);
    // Project out the rigid motions, and move them out of the way
    const P = without(rigid, n3);
    const F = matmul(P, matmul(H, P, n3, n3, n3), n3, n3, n3).map((v, k) => v + 1e4 * ((k % (n3 + 1) === 0 ? 1 : 0) - P[k]));
    const { values, vectors } = eigh(F, n3);
    return { values: values.subarray(0, count), vectors: columns(vectors, n3, n3, 0, count), weights };
}

// The energy does not change when the molecule moves as a whole. The finite grid
// breaks this a little; it is restored by the blocks of each atom with itself.
export function restoreInvariance(hess, natom) {
    const n3 = 3 * natom;
    const H = hess.slice();
    for (let a = 0; a < natom; a++) {
        const sum = new Array(9).fill(0);
        for (let b = 0; b < natom; b++) for (let q = 0; q < 9; q++) sum[q] += H[(3 * a + Math.floor(q / 3)) * n3 + 3 * b + q % 3];
        for (let k = 0; k < 3; k++) for (let l = 0; l < 3; l++) H[(3 * a + k) * n3 + 3 * a + l] -= (sum[3 * k + l] + sum[3 * l + k]) / 2;
    }
    return H;
}

// In Eh
export const zeroPointEnergy = frequencies => frequencies.reduce((s, f) => s + Math.max(f, 0) / 2 / CM, 0);

const [K_B, H_PLANCK, AMU] = [1.380649e-23, 6.62607015e-34, 1.66053907e-27];
const [EH, AVOGADRO] = [4.3597447222e-18, 6.02214076e23];

// Contributions in Eh at a temperature (K) and pressure (Pa), and the entropy in
// J/(mol K). symmetry: number of rotations that leave the molecule unchanged
export function thermochemistry(atoms, frequencies, multiplicity, { temperature: T, pressure, symmetry = 1 }) {
    const kT = K_B * T;
    const mass = atoms.reduce((s, a) => s + massOf(a.symbol), 0) * AMU;
    let thermal = 1.5 * kT;
    let S = K_B * (Math.log((2 * Math.PI * mass * kT / H_PLANCK ** 2) ** 1.5 * kT / pressure) + 2.5) + K_B * Math.log(multiplicity);
    const rotor = rotorMoments(atoms).map(I => 8 * Math.PI ** 2 * I * AMU * 1e-20 * kT / H_PLANCK ** 2);
    if (rotor.length === 2) {
        thermal += kT;
        S += K_B * (Math.log(rotor[1] / symmetry) + 1);
    } else if (rotor.length === 3) {
        thermal += 1.5 * kT;
        S += K_B * (Math.log(Math.sqrt(Math.PI * rotor[0] * rotor[1] * rotor[2]) / symmetry) + 1.5);
    }
    for (const f of frequencies.filter(v => v > 0)) {
        const x = f / CM * EH / kT;
        thermal += kT * x / Math.expm1(x);
        S += K_B * (x / Math.expm1(x) - Math.log1p(-Math.exp(-x)));
    }
    const zpe = zeroPointEnergy(frequencies);
    const energy = zpe + thermal / EH;
    const enthalpy = energy + kT / EH;
    return { zpe, thermal: energy, enthalpy, gibbs: enthalpy - T * S / EH, entropy: S * AVOGADRO };
}

// Raman scattering by a mode with a frequency (cm⁻¹) and activity (Å⁴/u) into some direction at a
// right angle, by light of a laser (nm) at a temperature (K): the cross-section dσ/dΩ in
// 10⁻³⁴ cm²/sr
export function crossSection(frequency, activity, laser, T) {
    const [c, h] = [2.99792458e10, 1e7 * H_PLANCK];                // in cm/s and erg s
    const scattered = 1e7 / laser - frequency;
    if (scattered <= 0) return 0;
    const occupied = 1 / -Math.expm1(-frequency / CM * EH / (K_B * T));
    return 1e34 * (2 * Math.PI) ** 4 / 45 * scattered ** 4 * h / (8 * Math.PI ** 2 * c * frequency) * occupied * activity * 1e-32 / (1e3 * AMU);
}

// How fast a reaction is, in 1/s, by transition state theory: from the difference of the Gibbs
// energies of the transition state and the start (Eh), with Wigner's estimate of tunneling from
// the imaginary frequency
export function rateConstant(barrier, imaginaryFrequency, T) {
    const kT = K_B * T;
    const quantum = Math.abs(imaginaryFrequency) / CM * EH / kT;
    return (1 + quantum ** 2 / 24) * kT / H_PLANCK * Math.exp(-barrier * EH / kT);
}
