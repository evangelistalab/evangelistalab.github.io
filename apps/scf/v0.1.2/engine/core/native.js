// Loads the WebAssembly kernels (native/) and wraps them for use with ordinary
// typed arrays. Memory in WebAssembly is a stack: scoped() frees everything
// allocated inside it.

import { openFile, remember } from './files.js';

export let kernels = null;
let base = 0;

// Modules with one instruction, to see if the browser accepts it: SIMD, which the kernels
// need, and relaxed SIMD, which only some browsers have
const SIMD = Uint8Array.of(0, 97, 115, 109, 1, 0, 0, 0, 1, 5, 1, 96, 0, 1, 123, 3, 2, 1, 0, 10, 8, 1, 6, 0, 65, 1, 253, 15, 11);
const RELAXED = Uint8Array.of(0, 97, 115, 109, 1, 0, 0, 0, 1, 5, 1, 96, 0, 1, 123, 3, 2, 1, 0, 10, 15, 1, 13, 0, 65, 1, 253, 15, 65, 2, 253, 15,
    253, 128, 2, 11);

// The build of the kernels that this browser can run, or null
export function buildOfKernels() {
    const accepts = code => globalThis.WebAssembly?.validate(code) ?? false;
    if (accepts(RELAXED)) return 'kernels-fma';
    return accepts(SIMD) ? 'kernels' : null;
}

const load = remember(async name => {
    const bytes = await (await openFile(`../native/${name}.wasm`)).arrayBuffer();
    const module = await WebAssembly.compile(bytes);
    startKernels(module);
    return name === 'kernels' ? bytes : module;
});

// Load the kernels and start them in this thread. Resolves to what other threads need to
// start them: the module or, for the build that Safari runs, its bytes. Safari from 16.4
// to about 26.1 can crash when threads share a module with SIMD, because it takes code for
// one kind of memory as done for the other: https://bugs.webkit.org/show_bug.cgi?id=255461
export async function loadKernels() {
    const build = buildOfKernels();
    if (!build) throw new Error('This browser is too old for the calculations: they need WebAssembly with SIMD.');
    return load(build);
}

export function startKernels(code) {
    const module = code instanceof WebAssembly.Module ? code : new WebAssembly.Module(code);
    kernels = new WebAssembly.Instance(module, {}).exports;
    kernels._initialize?.();
    kernels.init();
    base = kernels.mark();
}

// Views are only valid until the memory grows, so ask again after every call
export const f64 = (at, n) => new Float64Array(kernels.memory.buffer, at, n);
export const f32 = (at, n) => new Float32Array(kernels.memory.buffer, at, n);
export const i32 = (at, n) => new Int32Array(kernels.memory.buffer, at, n);

export const NO_MEMORY = 'This calculation needs more memory than the browser allows.';
const alloc = bytes => {
    const at = kernels.alloc(bytes);
    if (!at) throw new Error(NO_MEMORY);
    return at >>> 0;
};
export const alloc64 = n => alloc(8 * n);
export const alloc32 = n => alloc(4 * n);
export const zeros64 = n => {
    const at = alloc64(n);
    f64(at, n).fill(0);
    return at;
};
export const put64 = array => {
    const at = alloc64(array.length);
    f64(at, array.length).set(array);
    return at;
};
export const zerosSingle = n => {
    const at = alloc32(n);
    f32(at, n).fill(0);
    return at;
};
export const putSingle = array => {
    const at = alloc32(array.length);
    f32(at, array.length).set(array);
    return at;
};
export const put32 = array => {
    const at = alloc32(array.length);
    i32(at, array.length).set(array);
    return at;
};
export const read = (at, n) => f64(at, n).slice();
export const copy = (to, from, n) => f64(to, n).set(f64(from, n));

export function scoped(work) {
    const mark = kernels.mark();
    try {
        return work();
    } finally {
        kernels.release(mark);
    }
}

export const releaseAll = () => kernels.release(base);

// Bytes that this thread holds for the kernels. They stay for what comes next, because the
// memory of WebAssembly can only grow.
export const memoryHeld = () => kernels?.memory.buffer.byteLength ?? 0;

// The kernels can only stop when there is no memory for their own arrays
export const describe = err => (err instanceof WebAssembly.RuntimeError ? NO_MEMORY : err.message ?? String(err));
