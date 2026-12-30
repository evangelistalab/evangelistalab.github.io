// Example molecules, with geometries in Å, and the buttons that load them.

import { $, all, el } from './dom.js';

const FIRST = ['H₂O', 'NH₃', 'H₂CO', 'C₂H₄', 'C₄H₁₀', 'C₆H₆', '(H₂O)₂'];      // those that are always there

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
    { name: 'Butane', formula: 'C₄H₁₀', xyz: `C -1.9421 0.0000 0.0000
C -0.5236 0.5555 0.0000
C 0.5236 -0.5555 0.0000
C 1.9421 0.0000 0.0000
H -2.6705 0.8077 0.0000
H -2.1110 -0.6146 0.8818
H -2.1110 -0.6146 -0.8818
H -0.3802 1.1846 0.8817
H -0.3802 1.1846 -0.8817
H 0.3802 -1.1846 0.8817
H 0.3802 -1.1846 -0.8817
H 2.6705 -0.8077 0.0000
H 2.1110 0.6146 0.8818
H 2.1110 0.6146 -0.8818` },
    { name: 'Benzene', formula: 'C₆H₆', xyz: benzene },
    { name: 'Two water molecules', formula: '(H₂O)₂', xyz: `O -1.5510 -0.1145 0.0000
H -1.9343 0.7625 0.0000
H -0.5997 0.0407 0.0000
O 1.3506 0.1115 0.0000
H 1.6804 -0.3737 -0.7586
H 1.6804 -0.3737 0.7586` },
    { name: 'Two methane molecules', formula: '(CH₄)₂', xyz: `C -1.8500 0.0000 0.0000
H -2.9400 0.0000 0.0000
H -1.4867 1.0277 0.0000
H -1.4867 -0.5138 0.8900
H -1.4867 -0.5138 -0.8900
C 1.8500 0.0000 0.0000
H 2.9400 0.0000 0.0000
H 1.4867 -1.0277 0.0000
H 1.4867 0.5138 0.8900
H 1.4867 0.5138 -0.8900` },
];

// Rough geometries, which the search for a transition state improves
const REACTIONS = [
    { name: 'Hydrogen isocyanide to hydrogen cyanide', formula: 'HNC → HCN', xyz: `C 0.0 0.0 0.0
N 1.2 0.0 0.0
H 0.3 1.2 0.0` },
    { name: 'Substitution at methyl chloride by chloride (SN2)', formula: 'Cl⁻ + CH₃Cl', charge: -1, xyz: `C 0.0 0.0 0.0
Cl 2.3 0.0 0.0
Cl -2.3 0.0 0.0
H 0.0 1.1 0.0
H 0.0 -0.5 0.9
H 0.0 -0.5 -0.9` },
    { name: 'Vinyl alcohol to acetaldehyde', formula: 'Enol → aldehyde', xyz: `C 1.0 0.2 0.0
C -0.2 -0.5 0.0
O -1.2 0.4 0.0
H 1.2 0.8 0.8
H 1.9 -0.4 -0.4
H -0.5 -1.6 0.1
H -0.2 1.1 -0.3` },
    { name: 'Ring opening of cyclobutene to butadiene', formula: 'Cyclobutene → butadiene', xyz: `C -1.1 -0.6 0.1
C 1.1 -0.6 -0.1
C -0.7 0.7 -0.1
C 0.7 0.7 0.1
H -0.9 -1.1 1.1
H -1.9 -1.1 -0.4
H 0.9 -1.1 -1.1
H 1.9 -1.1 0.4
H -1.3 1.6 -0.4
H 1.3 1.6 0.4` },
    { name: 'Diels–Alder reaction of butadiene and ethylene', formula: 'Diels–Alder', xyz: `C 0.4 1.4 0.5
C 0.4 -1.4 0.5
C 1.3 -0.7 -0.3
C 1.3 0.7 -0.3
C -1.6 0.7 -0.2
C -1.6 -0.7 -0.2
H 1.9 -1.2 -1.1
H 1.9 1.2 -1.1
H 0.4 2.5 0.4
H 0.4 -2.5 0.4
H 0.1 1.1 1.5
H 0.1 -1.1 1.5
H -1.5 1.2 -1.2
H -1.5 -1.2 -1.2
H -2.1 1.2 0.6
H -2.1 -1.2 0.6` },
];

// load(example) is called for the one that is picked. Returns what marks the button of an example, or none for null
export function createExamples(load) {
    const isFirst = example => FIRST.includes(example.formula);
    for (const [id, list] of [['examples', EXAMPLES.filter(isFirst)], ['more-examples', EXAMPLES.filter(e => !isFirst(e))], ['reactions', REACTIONS]]) {
        $(id).append(...list.map(example => {
            const button = el('button', { type: 'button', className: 'qc-chip qc-example', title: example.name, ariaLabel: example.name }, example.formula);
            button.addEventListener('click', () => load(example));
            return button;
        }));
    }
    const more = el('button', { type: 'button', className: 'qc-chip', ariaExpanded: 'false' }, 'More…');
    more.addEventListener('click', () => {
        $('more').hidden = !$('more').hidden;
        more.ariaExpanded = String(!$('more').hidden);
        more.textContent = $('more').hidden ? 'More…' : 'Fewer';
    });
    $('examples').append(more);
    return example => {
        for (const button of all('.qc-example')) button.setAttribute('aria-pressed', button.title === example?.name);
    };
}
