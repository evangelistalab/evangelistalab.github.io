// The methods: names, fraction of exact exchange (exx), weights of the pieces of the
// functional, which are in native/functionals.hpp, and parameters of the dispersion
// correction (d3; see dispersion.js), which LDA does not have

const PIECES = ['slater', 'vwn5', 'vwnRPA', 'becke88', 'pbeX', 'pbeC', 'lyp'];
const mix = weights => PIECES.map(name => weights[name] ?? 0);

export const METHODS = {
    hf: { name: 'Hartree–Fock', exx: 1, terms: null, d3: { s8: 0.9171, a1: 0.3385, a2: 2.8830 } },
    lda: { name: 'LDA (SVWN5)', exx: 0, terms: mix({ slater: 1, vwn5: 1 }) },
    pbe: { name: 'PBE', exx: 0, gga: true, terms: mix({ pbeX: 1, pbeC: 1 }), d3: { s8: 0.7875, a1: 0.4289, a2: 4.4407 } },
    blyp: { name: 'BLYP', exx: 0, gga: true, terms: mix({ becke88: 1, lyp: 1 }), d3: { s8: 2.6996, a1: 0.4298, a2: 4.2359 } },
    pbe0: { name: 'PBE0', exx: 0.25, gga: true, terms: mix({ pbeX: 0.75, pbeC: 1 }), d3: { s8: 1.2177, a1: 0.4145, a2: 4.8593 } },
    b3lyp: { name: 'B3LYP', exx: 0.2, gga: true, terms: mix({ slater: 0.08, becke88: 0.72, vwnRPA: 0.19, lyp: 0.81 }), d3: { s8: 1.9889, a1: 0.3981, a2: 4.4211 } },
};
