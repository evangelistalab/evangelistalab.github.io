// Solvents: name, and the relative permittivity for a field that does not change, epsilon,
// and for light, optical (the square of the refractive index). From the Minnesota Solvent
// Descriptor Database, as compiled in PySCF (see THIRD_PARTY.md).

const solvent = (name, epsilon, index) => ({ name, epsilon, optical: index ** 2 });

export const SOLVENTS = {
    water: solvent('Water', 78.355, 1.3328),
    dmso: solvent('DMSO', 46.826, 1.4783),
    acetonitrile: solvent('Acetonitrile', 35.688, 1.3442),
    methanol: solvent('Methanol', 32.613, 1.3288),
    ethanol: solvent('Ethanol', 24.852, 1.3611),
    acetone: solvent('Acetone', 20.493, 1.3588),
    dichloromethane: solvent('Dichloromethane', 8.93, 1.4242),
    thf: solvent('THF', 7.4257, 1.405),
    'ethyl-acetate': solvent('Ethyl acetate', 5.9867, 1.3723),
    chloroform: solvent('Chloroform', 4.7113, 1.4459),
    'diethyl-ether': solvent('Diethyl ether', 4.24, 1.3526),
    toluene: solvent('Toluene', 2.3741, 1.4961),
    hexane: solvent('Hexane', 1.8819, 1.3749),
};
