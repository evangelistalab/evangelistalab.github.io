// Errors with a code for programs and a message for people. The codes, which do not change:
//
//   invalid-input        the input is wrong or contradicts itself
//   unsupported-element  a basis set or a method has nothing for an element
//   not-possible         this molecule, method or basis set does not allow what was asked for
//   too-large            above the limits for a browser, before anything was tried
//   out-of-memory        the browser gave no more memory
//   not-converged        iterations did not end, or something needs a converged calculation
//   worker-failed        a web worker did not start, or ended
//   unsupported-browser  it lacks what the kernels need
//   not-available        a file of fortejs is not there, such as that of GFN-xTB in a copy without it
//   no-result            there is no result with these orbitals yet
//   other-result         the last result is not the one that was meant
//   stopped              somebody stopped it
//   internal             anything else, which should not happen

export class Failure extends Error {
    constructor(code, message) {
        super(message);
        this.name = 'Failure';
        this.code = code;
    }
}

const NO_MEMORY = 'This calculation needs more memory than the browser allows.';
export const noMemory = () => new Failure('out-of-memory', NO_MEMORY);

// What went wrong as { error: message, code }, which can go from one thread to another. The kernels can only
// stop when there is no memory for their own arrays
export function problemOf(err) {
    if (typeof err?.code === 'string') return { error: err.message, code: err.code };
    if (err instanceof WebAssembly.RuntimeError || (err instanceof RangeError && /alloc|array length|memory/i.test(err.message))) return { error: NO_MEMORY, code: 'out-of-memory' };
    return { error: err?.message ?? String(err), code: 'internal' };
}

export const failureOf = ({ error, code }) => new Failure(code, error);
export const lacksMemory = err => problemOf(err).code === 'out-of-memory';
