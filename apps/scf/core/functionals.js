// The methods, from the bottom to the top of Jacob's ladder (Perdew and Schmidt, AIP Conf.
// Proc. 577, 1), where each rung has one more ingredient. For each:
//   name, rung, and in a few words about it;
//   exx, the fraction of exact exchange, and long, how much more of it there is at long
//     distances, for the repulsion erf(omega r) / r (see fit.js);
//   terms, the functional: weights of the pieces in native/functionals.hpp, and then omega
//     and the coefficients of the ones after B97, without and with tau;
//   tau, true if this depends on the density of the kinetic energy;
//   grid, what it needs to be more accurate than usual, if it is less smooth than others:
//     shells, how many times as many points along the distance from an atom, and larger, true
//     if also more in each shell (see grid.js);
//   vv10, parameters b and C of the nonlocal correlation (see engine-nonlocal.js);
//   d3, parameters of a dispersion correction that is optional, or d2, true if one is part
//     of the method (see dispersion.js).

const PIECES = ['slater', 'vwn5', 'vwnRPA', 'becke88', 'shortBecke88', 'pbeX', 'pbeC', 'lyp', 'r2scan'];
const none = new Array(15).fill(0);
const functional = (weights, omega = 0, b97 = none, b97m = none.slice(1)) => [...PIECES.map(name => weights[name] ?? 0), omega, ...b97, ...b97m];

export const METHODS = {
    hf: { name: 'Hartree–Fock', rung: 'HF', about: 'No correlation', exx: 1, terms: null, d3: { s8: 0.9171, a1: 0.3385, a2: 2.8830 } },
    pbe: { name: 'PBE', rung: 'GGA', about: 'From known limits', exx: 0, terms: functional({ pbeX: 1, pbeC: 1 }), d3: { s8: 0.7875, a1: 0.4289, a2: 4.4407 } },
    blyp: { name: 'BLYP', rung: 'GGA', about: 'Fitted to atoms', exx: 0, terms: functional({ becke88: 1, lyp: 1 }), d3: { s8: 2.6996, a1: 0.4298, a2: 4.2359 } },
    r2scan: {
        name: 'r²SCAN', rung: 'meta-GGA', about: 'Adds the kinetic energy density', exx: 0, tau: true, grid: { shells: 1.5 },
        terms: functional({ r2scan: 1 }), d3: { s8: 0.78981345, a1: 0.49484001, a2: 5.73083694 },
    },
    pbe0: {
        name: 'PBE0', rung: 'hybrid', about: '25% exact exchange', exx: 0.25, d3: { s8: 1.2177, a1: 0.4145, a2: 4.8593 },
        terms: functional({ pbeX: 0.75, pbeC: 1 }),
    },
    b3lyp: {
        name: 'B3LYP', rung: 'hybrid', about: '20% exact exchange', exx: 0.2, d3: { s8: 1.9889, a1: 0.3981, a2: 4.4211 },
        terms: functional({ slater: 0.08, becke88: 0.72, vwnRPA: 0.19, lyp: 0.81 }),
    },
    // Yanai, Tew and Handy, Chem. Phys. Lett. 393, 51
    'cam-b3lyp': {
        name: 'CAM-B3LYP', rung: 'range-separated', about: '19 to 65% exact exchange', exx: 0.19, long: 0.46, omega: 0.33, d3: { s8: 2.0674, a1: 0.3708, a2: 5.4743 },
        terms: functional({ becke88: 0.35, shortBecke88: 0.46, vwn5: 0.19, lyp: 0.81 }, 0.33),
    },
    // Chai and Head-Gordon, Phys. Chem. Chem. Phys. 10, 6615
    'wb97x-d': {
        name: 'ωB97X-D', rung: 'range-separated', about: '22 to 100% exact exchange, D2', exx: 0.222036, long: 0.777964, omega: 0.2, grid: { shells: 1.5, larger: true }, d2: true,
        terms: functional({}, 0.2, [
            0.777964, 0.66116, 0.574541, -5.25671, 11.6386, 1, -6.90539, 31.3343, -51.0533, 26.4423, 1, 1.79413, -12.0477, 14.0847, -8.50809,
        ]),
    },
    // Mardirossian and Head-Gordon, Phys. Chem. Chem. Phys. 16, 9904
    'wb97x-v': {
        name: 'ωB97X-V', rung: 'range-separated', about: '17 to 100% exact exchange, VV10', exx: 0.167, long: 0.833, omega: 0.3, vv10: { b: 6, C: 0.01 },
        terms: functional({}, 0.3, [0.833, 0.603, 1.194, 0, 0, 0.556, -0.257, 0, 0, 0, 1.219, -1.85, 0, 0, 0]),
    },
    // Mardirossian and Head-Gordon, J. Chem. Phys. 144, 214110
    'wb97m-v': {
        name: 'ωB97M-V', rung: 'range-separated', about: 'Meta-GGA, 15 to 100% exact, VV10', exx: 0.15, long: 0.85, omega: 0.3, tau: true, grid: { shells: 1.5 }, vv10: { b: 6, C: 0.01 },
        terms: functional({}, 0.3, none, [0.85, 1.007, 0.259, 0.443, -1.437, -4.535, -3.39, 4.278, 1, 1.358, 2.924, -8.812, -1.39, 9.142]),
    },
};
