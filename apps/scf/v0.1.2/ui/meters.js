// The memory and the processors that the calculations use, and the build of the kernels.

import { $ } from './dom.js';
import { buildOfKernels } from '../engine/index.js';

// It depends on the browser
const BUILDS = {
    'kernels-fma': ['WASM relaxed SIMD', 'The calculations run as WebAssembly. This browser has relaxed SIMD, so they use the faster build, with fused multiply-add where the processor has it.'],
    kernels: ['WASM SIMD', 'The calculations run as WebAssembly. This browser does not have relaxed SIMD, so they use the build without fused multiply-add, which is slower but as accurate.'],
    null: ['No WASM SIMD', 'The calculations need WebAssembly with SIMD, which this browser does not have.'],
};
export function showBuild() {
    [$('build').textContent, $('build').title] = BUILDS[buildOfKernels()];
}

// Memory that the workers hold, in bytes
export function showMemory({ memory, gpuMemory }) {
    for (const [name, bytes] of [['cpu', memory], ['gpu', gpuMemory]]) {
        $(`load-${name}`).querySelector('.qc-held').textContent = `${Math.round(bytes / 1e6).toLocaleString('en-US')} MB`;
    }
}

// The parts of the processors at work, now or, when done, on average over the calculation; null
// if that is not known
export function showUsage(value) {
    for (const name of ['cpu', 'gpu']) {
        const busy = value?.[name] ?? null;
        const row = $(`load-${name}`);
        row.style.setProperty('--busy', busy ?? 0);
        row.querySelector('.qc-busy').textContent = busy === null ? '–' : `${Math.round(100 * busy)}%`;
    }
}
