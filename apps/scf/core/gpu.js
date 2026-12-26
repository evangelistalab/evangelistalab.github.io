// Work on the graphics processor with WebGPU: the device, and submissions with errors and times.
// gpu-exchange.js and gpu-grid.js have what it computes.

let found;                              // the promise of a device with its pipelines, or of null

// shaders: { name: code } of all pipelines, and check(gpu), to compare some
// numbers in case the browser or a driver gets something wrong
async function findDevice(shaders, check) {
    const adapter = await globalThis.navigator?.gpu?.requestAdapter({ powerPreference: 'high-performance' });
    if (!adapter || adapter.info?.isFallbackAdapter) return null;           // that would be the main processor
    const { maxBufferSize, maxStorageBufferBindingSize } = adapter.limits;
    const timed = adapter.features.has('timestamp-query');
    const device = await adapter.requestDevice({ requiredFeatures: timed ? ['timestamp-query'] : [], requiredLimits: { maxBufferSize, maxStorageBufferBindingSize } });
    const pipelines = Object.fromEntries(await Promise.all(Object.entries(shaders).map(async ([name, code]) => [name, await device.createComputePipelineAsync({
        layout: 'auto', compute: { module: device.createShaderModule({ code }), entryPoint: 'main' },
    })])));
    const gpu = { device, timed, pipelines, held: 0, busy: [], owners: new Set() };
    device.lost.then(() => { found = Promise.resolve(null); });
    if (await check(gpu)) return gpu;
    device.destroy();
    return null;
}

// Resolves to { device, timed, pipelines, held, owners, busy }, with the bytes that it holds, the OnGpu
// that do, and, if timed, [start,
// end] in ms on its own clock when it worked for this thread, for someone to collect; or to null
// if there is no graphics processor to use. Call loadKernels first.
export const loadGpu = (shaders, check) => {
    found ??= findDevice(shaders, check).catch(() => null);
    return found;
};

// Some buffers that belong together
export class OnGpu {
    constructor(gpu) {
        this.gpu = gpu;
        this.held = [];
        gpu.owners.add(this);
    }

    buffer(size, usage = GPUBufferUsage.STORAGE, mappedAtCreation = false) {
        const buffer = this.gpu.device.createBuffer({ size, usage, mappedAtCreation });
        this.held.push(buffer);
        this.gpu.held += size;
        return buffer;
    }

    // The same with some numbers in it
    filled(array) {
        const buffer = this.buffer(Math.max(16, array.byteLength), GPUBufferUsage.STORAGE, true);
        new array.constructor(buffer.getMappedRange()).set(array);
        buffer.unmap();
        return buffer;
    }

    // Free buffers that are still there, or all of them
    destroy(buffers = this.held) {
        for (const buffer of buffers.filter(b => this.held.includes(b))) {
            this.gpu.held -= buffer.size;               // before, in case it is 0 after that
            buffer.destroy();
        }
        this.held = this.held.filter(b => !buffers.includes(b));
        if (!this.held.length) this.gpu.owners.delete(this);
    }

    // prepare() makes what a task needs, which is freed after it, and returns { steps, results }: [pipeline,
    // numbers, buffers, groups] for each step, with unsigned integers for its uniform buffer and null
    // for buffers that it does not use; and buffers to read, made with COPY_SRC. Resolves to finish
    // of their contents, as ArrayBuffers. The work is submitted before this returns.
    async run(prepare, finish) {
        const { gpu, gpu: { device, timed, pipelines } } = this;
        const { COPY_SRC, COPY_DST, MAP_READ, UNIFORM, QUERY_RESOLVE } = GPUBufferUsage;
        const before = this.held.length;
        // Without these, a lack of memory would only give wrong numbers
        for (const kind of ['validation', 'out-of-memory']) device.pushErrorScope(kind);
        let mine;
        let errors;
        let read;
        let sizes;
        try {
            const { steps, results } = prepare();
            const times = timed && device.createQuerySet({ type: 'timestamp', count: 2 });
            const encoder = device.createCommandEncoder();
            const pass = encoder.beginComputePass(timed ? { timestampWrites: { querySet: times, beginningOfPassWriteIndex: 0, endOfPassWriteIndex: 1 } } : {});
            for (const [name, numbers, buffers, groups] of steps) {
                const uniform = this.buffer(16 * Math.ceil(numbers.length / 4), UNIFORM | COPY_DST);
                device.queue.writeBuffer(uniform, 0, Uint32Array.from(numbers));
                const pipeline = pipelines[name];
                pass.setPipeline(pipeline);
                pass.setBindGroup(0, device.createBindGroup({
                    layout: pipeline.getBindGroupLayout(0),
                    entries: [uniform, ...buffers].flatMap((buffer, binding) => (buffer ? [{ binding, resource: { buffer } }] : [])),
                }));
                pass.dispatchWorkgroups(...groups);
            }
            pass.end();
            sizes = results.map(b => b.size);
            const total = sizes.reduce((a, b) => a + b, 0);
            read = this.buffer(total + 16, MAP_READ | COPY_DST);
            let at = 0;
            for (const buffer of results) {
                encoder.copyBufferToBuffer(buffer, 0, read, at, buffer.size);
                at += buffer.size;
            }
            if (timed) {
                const resolved = this.buffer(16, QUERY_RESOLVE | COPY_SRC);
                encoder.resolveQuerySet(times, 0, 2, resolved, 0);
                encoder.copyBufferToBuffer(resolved, 0, read, total, 16);
            }
            device.queue.submit([encoder.finish()]);
            if (timed) times.destroy();
        } finally {
            mine = this.held.slice(before);
            errors = Promise.all([device.popErrorScope(), device.popErrorScope()]);
        }
        try {
            await read.mapAsync(GPUMapMode.READ);
            const error = (await errors).find(Boolean);
            if (error) throw new Error(error.message);
            const bytes = read.getMappedRange();
            if (timed) gpu.busy.push([...new BigUint64Array(bytes.slice(bytes.byteLength - 16))].map(t => Number(t) / 1e6));
            let at = 0;
            return finish(...sizes.map(size => bytes.slice(at, at += size)));
        } finally {
            this.destroy(mine);
        }
    }
}
