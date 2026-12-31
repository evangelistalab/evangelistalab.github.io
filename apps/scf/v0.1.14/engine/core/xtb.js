// GFN2-xTB and GFN-FF from axtb (native/xtb), a separate program with a license of its own. Positions
// are x, y, z of all atoms in one list, in bohr, and energies in Eh.

import { Failure } from './errors.js';
import { openFile, remember } from './files.js';

const load = remember(async name => WebAssembly.compile(await (await openFile(`../native/xtb/${name}.wasm`)).arrayBuffer()));
export const loadXtb = () => load('xtb');

let xtb = null;
let compiled = null;
export function startXtb(module) {
    compiled = module;
    xtb = new WebAssembly.Instance(module, {}).exports;
}

export const memoryHeld = () => xtb?.memory.buffer.byteLength ?? 0;

const [GFN2, GFNFF] = [2, 0];

// A method for some atoms
class Method {
    // kind: GFN2 or GFNFF, whose bonds are those at x. molecule: { numbers, charge, unpaired, solvent }
    constructor(kind, { numbers, charge, unpaired, solvent }, x) {
        this.xtb = xtb;
        this.n = numbers.length;
        this.at = xtb.take(24 * this.n);
        const name = new TextEncoder().encode(kind === GFN2 ? solvent ?? '' : '');
        const [z, text] = [xtb.take(4 * this.n), xtb.take(name.length)];
        new Uint32Array(xtb.memory.buffer, z, this.n).set(numbers);
        new Uint8Array(xtb.memory.buffer, text, name.length).set(name);
        this.put(x);
        this.work = this.call('open', kind, this.n, z, this.at, charge, unpaired, text, name.length);
        xtb.give(z, 4 * this.n);
        xtb.give(text, name.length);
        if (!this.work) this.fail();
    }

    call(name, ...args) {
        try {
            return this.xtb[name](...args);
        } catch {
            // It cannot go on: start again with nothing in its memory
            if (xtb === this.xtb) startXtb(compiled);
            throw new Failure('not-possible', 'GFN-xTB failed for this geometry.');
        }
    }

    fail() {
        const { memory, message, message_length: length } = this.xtb;
        throw new Failure('not-possible', `GFN-xTB: ${new TextDecoder().decode(new Uint8Array(memory.buffer, message(), length()))}`);
    }

    put(x) {
        new Float64Array(this.xtb.memory.buffer, this.at, 3 * this.n).set(x);
    }

    // { energy, gradient }
    energy(x) {
        this.put(x);
        const energy = this.call('energy', this.work, this.n, this.at);
        if (Number.isNaN(energy)) this.fail();
        return { energy, gradient: new Float64Array(this.xtb.memory.buffer, this.xtb.gradient(this.work), 3 * this.n).slice() };
    }

    // A matrix of the given size
    matrix(name, x, size) {
        this.put(x);
        const bytes = 8 * size * size;
        const to = this.xtb.take(bytes);
        const failed = this.call(name, this.work, this.n, this.at, to);
        const M = new Float64Array(this.xtb.memory.buffer, to, size * size).slice();
        this.xtb.give(to, bytes);
        if (failed) this.fail();
        return M;
    }

    hessian(x) {
        return this.matrix('hessian', x, 3 * this.n);
    }

    bondOrders(x) {
        return this.matrix('bond_orders', x, this.n);
    }

    close() {
        if (this.xtb !== xtb) return;           // gone with its memory
        this.xtb.close(this.work);
        this.xtb.give(this.at, 24 * this.n);
    }
}

export const openGfn2 = (molecule, x) => new Method(GFN2, molecule, x);
export const openGfnff = (molecule, x) => new Method(GFNFF, molecule, x);
