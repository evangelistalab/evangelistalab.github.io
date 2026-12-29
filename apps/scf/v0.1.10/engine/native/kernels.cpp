// The numerical kernels of the SCF app, compiled to WebAssembly with SIMD by
// build.sh; core/native.js loads the result. All in one translation unit, so that
// the compiler can inline everything.

#include "base.hpp"             // SIMD and memory
#include "matrix.hpp"           // products, factorizations, Coulomb and exchange
#include "hermite.hpp"          // the molecule, and what integrals are made of
#include "integrals.hpp"
#include "derivatives.hpp"      // of the integrals
#include "properties.hpp"       // moments, potentials and magnetic fields
#include "surface.hpp"          // charges around a molecule in a solvent
#include "grid.hpp"             // functions and densities at points in space
#include "functionals.hpp"      // exchange and correlation
#include "nonlocal.hpp"         // correlation between distant points
