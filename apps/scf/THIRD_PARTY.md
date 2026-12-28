# Work of others in this app

The license of the app (`LICENSE`, MIT) does not cover what is listed here, which stays under
the terms of its authors. It also does not cover the rest of the website: its style sheets,
text, pictures and logos.

## A separate program

`native/xtb/` is [axtb](https://github.com/atomsforhumanity/axtb), under the LGPL 3.0 or later,
with a license and notices of its own in that folder.

## Data

All of it is in another format than at its source, and only the part that the app needs.

| Here | What | Source | License |
| --- | --- | --- | --- |
| `basis/`, other than `d3.json` | Basis sets, core potentials, fitting functions, and atomic potentials (SAP) | [Basis Set Exchange](https://www.basissetexchange.org) 0.12 | BSD, `licenses/basis-set-exchange.txt` |
| `tests/high-l.json` | def2-SVP, with functions of higher l added for the tests | The same | The same |
| `basis/d3.json` | Reference data of DFT-D3 | [tad-dftd3](https://github.com/dftd3/tad-dftd3) 0.7.0, by S. Ehlert and M. Friede | Apache 2.0, `licenses/Apache-2.0.txt` |
| `core/lebedev-data.js` | Angular grids of Lebedev and Laikov | [PySCF](https://pyscf.org), from routines of D. Laikov, C. van Wüllen and G. Knizia | Apache 2.0, `licenses/PySCF-NOTICE.txt` |
| `core/elements.js` | Electron configurations, masses of isotopes, and Bragg–Slater, covalent and van der Waals radii | PySCF | The same |
| `core/solvents.js` | Permittivities and refractive indices | PySCF, from the Minnesota Solvent Descriptor Database | The same |
| `core/isotopes.js` | Magnetic and quadrupole moments of nuclei | [EasySpin](https://easyspin.org), from the tables of N. J. Stone | MIT, `licenses/EasySpin.txt` |

Constants of functionals and other methods are from the papers that the code and the page
cite. Many were checked against Libxc, PySCF and Psi4, whose code is not in the app.

## Loaded by the page, not in this folder

[three.js](https://threejs.org) 0.160 (MIT), from jsDelivr.
