// Pieces that several shaders share, as text in WGSL (the gpu-*.js files).

// The numbers of a step, all unsigned integers, and its buffers, in the order in which OnGpu.run gets
// them. sizes: names of the numbers, with spaces in between; inputs and outputs: { name: type of an element }
export function bindings(sizes, inputs, outputs) {
    const declare = (some, access) => Object.entries(some).map(([name, type]) => [access, name, type]);
    return [
        `struct Sizes { ${sizes.split(' ').map(name => `${name}: u32`).join(', ')} }`,
        '@group(0) @binding(0) var<uniform> sizes: Sizes;',
        ...[...declare(inputs, 'read'), ...declare(outputs, 'read_write')].map(([access, name, type], k) => (
            `@group(0) @binding(${k + 1}) var<storage, ${access}> ${name}: array<${type}>;`)),
    ].join('\n');
}

// Add the products of 4 numbers o with a vector v to a 4 × 4 matrix
export const addProducts = (matrix, o, v) => [...'xyzw'].map((c, k) => `${matrix}[${k}] += ${o}.${c} * ${v};`).join('\n');

// A workgroup of 8 × 8 with sum, products x1 y1 + x2 y2 between 32 rows and 32 columns, count numbers of each at a time
export const paired = count => ['a1', 'a2', 'b1', 'b2'].map(name => `var<workgroup> ${name}: array<array<vec4f, ${count}>, 8>;`).join('\n');
export const addPaired = count => `for (var g = 0u; g < ${count}; g++) {
    let x1 = a1[own.x][g];
    let x2 = a2[own.x][g];
    let y1 = b1[own.y][g];
    let y2 = b2[own.y][g];
${[...'xyzw'].map((c, k) => `    sum[${k}] += x1 * y1.${c} + x2 * y2.${c};`).join('\n')}
}`;

// Sums over workgroups, which only integers can have, in two parts with some binary digits after the point.
// split: into the parts of column c of sum; add(name): those of row r, at the place at of a buffer; read(all, k): as one number
export function wholeSums(high, low) {
    const [unit, small] = [2 ** -high, 2 ** -low];
    return {
        split: `let high = round(sum[c] * ${2 ** high});
let low = vec4i(round((sum[c] - high * ${unit}) * ${2 ** low}));`,
        add: name => `atomicAdd(&${name}[at], i32(high[r]));
atomicAdd(&${name}[at + 1], low[r]);`,
        read: (all, k) => all[k] * unit + all[k + 1] * small,
    };
}
