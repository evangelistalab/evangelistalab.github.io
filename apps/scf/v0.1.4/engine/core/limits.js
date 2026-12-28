// What a calculation cannot have, and how large it can be, from the memory that a browser gives to it.

export const MAX_FIT_MEMORY = 1.5e9;           // bytes for the fitted integrals
export const MAX_HESSIAN_MEMORY = 1e9;         // bytes for derivatives of the fitted integrals, of which there are up to three copies

export const TOO_CLOSE = 0.2;                 // bohr, between two atoms
export const LAST_CHARGE = 18;                // of the nuclei, for the g-tensor

// Fitted integrals of n basis functions with naux fitting functions
export const integralMemory = (n, naux) => n * (n + 1) * naux * 4;

// Their derivatives by n3 coordinates between occupied orbitals, counts of each spin; twice, for two kinds of repulsion
export const hessianMemory = (n3, naux, counts, twice) => 8 * n3 * naux * (twice ? 2 : 1) * counts.reduce((sum, no) => sum + no * (no + 1) / 2, 0);

export const tooLargeForIntegrals = (n, naux) => `This molecule is too large for the browser: ${n} basis functions and ${naux} fitting functions.`;
export const tooHeavy = 'The g-tensor is only available for molecules of the elements from H to Ar.';
export const tooLargeForHessian = 'This molecule is too large for frequencies with exact exchange in the browser. PBE, BLYP and r²SCAN need much less memory.';
