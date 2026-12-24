// Example molecules, with geometries in Å.

const benzene = Array.from({ length: 12 }, (_, i) => {
    const [symbol, r] = i < 6 ? ['C', 1.395] : ['H', 2.482];
    const [x, z] = [Math.cos(i * Math.PI / 3), Math.sin(i * Math.PI / 3)].map(v => (Math.abs(v) < 1e-9 ? 0 : r * v).toFixed(4));
    return `${symbol} ${x} 0.0000 ${z}`;
}).join('\n');

export const EXAMPLES = [
    { name: 'Water', formula: 'H₂O', xyz: `O 0.0000 0.0000 0.1173
H 0.0000 0.7572 -0.4692
H 0.0000 -0.7572 -0.4692` },
    { name: 'Hydrogen', formula: 'H₂', xyz: `H -0.3700 0.0000 0.0000
H 0.3700 0.0000 0.0000` },
    { name: 'Oxygen (triplet)', formula: 'O₂', multiplicity: 3, xyz: `O -0.6038 0.0000 0.0000
O 0.6038 0.0000 0.0000` },
    { name: 'Carbon monoxide', formula: 'CO', xyz: `C -0.6446 0.0000 0.0000
O 0.4837 0.0000 0.0000` },
    { name: 'Ammonia', formula: 'NH₃', xyz: `N 0.0000 0.1173 0.0000
H 0.9377 -0.2737 0.0000
H -0.4689 -0.2737 0.8121
H -0.4689 -0.2737 -0.8121` },
    { name: 'Methyl radical', formula: 'CH₃•', multiplicity: 2, xyz: `C 0.0000 0.0000 0.0000
H 1.0790 0.0000 0.0000
H -0.5395 0.0000 0.9344
H -0.5395 0.0000 -0.9344` },
    { name: 'Formaldehyde', formula: 'H₂CO', xyz: `C -0.5290 0.0000 0.0000
O 0.6760 0.0000 0.0000
H -1.1160 0.0000 0.9340
H -1.1160 0.0000 -0.9340` },
    { name: 'Ethylene', formula: 'C₂H₄', xyz: `C -0.6695 0.0000 0.0000
C 0.6695 0.0000 0.0000
H -1.2321 0.0000 0.9289
H -1.2321 0.0000 -0.9289
H 1.2321 0.0000 0.9289
H 1.2321 0.0000 -0.9289` },
    { name: '(R)-Propylene oxide', formula: 'C₃H₆O', xyz: `O -0.1135 0.8322 -0.1819
C -0.7302 -0.4298 0.0384
C 0.7345 -0.2989 -0.0128
C 1.5487 -0.7214 -1.2080
H 1.2728 -0.3097 0.9481
H -1.2646 -0.8571 -0.8219
H -1.2383 -0.5529 1.0050
H 1.9609 -1.7340 -1.0637
H 2.3949 -0.0317 -1.3617
H 0.9348 -0.7166 -2.1215` },
    { name: 'Benzene', formula: 'C₆H₆', xyz: benzene },
];
