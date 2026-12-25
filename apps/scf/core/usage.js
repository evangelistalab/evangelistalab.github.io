// How busy the processors are. A browser does not tell, so this counts the time that our own
// threads and the graphics processor work.

export const now = () => performance.timeOrigin + performance.now();     // the same in all threads

const EVERY = 250;                      // ms, at least, between two samples
const JUMP = 200;                       // ms that a clock must go back to have been adjusted

export class Usage {
    // work: () => { helpers, waiting, gpu }, as workOfAll: ms that the helpers worked and that this
    // thread waited for them, both since they started, and times [start, end] of the graphics
    // processor since the last call; and usesGpu, true if it has something to do
    constructor(work) {
        this.work = work;
        this.cores = globalThis.navigator?.hardwareConcurrency ?? 1;
        this.gpu = 0;
        this.until = 0;
        this.first = this.last = this.count();
    }

    // Work so far, in ms
    count() {
        const { helpers, waiting, gpu, usesGpu } = this.work();
        const time = now();
        // The threads share the graphics processor, so these overlap. Its clock is the same for all of
        // them, but Chrome adjusts it now and then, by many seconds.
        gpu.sort((a, b) => a[0] - b[0]);
        if (gpu.length && gpu[0][0] < this.until - JUMP) this.until = 0;
        for (const [start, end] of gpu) {
            this.gpu += Math.max(0, end - Math.max(start, this.until));
            this.until = Math.max(this.until, end);
        }
        return { time, cpu: time - waiting + helpers, gpu: this.gpu, unknown: usesGpu && !this.gpu };
    }

    // Fractions { cpu, gpu } of what the computer has, since the last sample, or null if that was just now.
    // gpu is null if the browser does not time it
    sample() {
        if (now() - this.last.time < EVERY) return null;
        const before = this.last;
        this.last = this.count();
        return this.between(before, this.last);
    }

    // and since the beginning
    average() {
        return this.between(this.first, this.count());
    }

    between(a, b) {
        const part = (work, most) => Math.min(1, Math.max(0, work / Math.max(1, b.time - a.time) / most));
        return { cpu: part(b.cpu - a.cpu, this.cores), gpu: b.unknown ? null : part(b.gpu - a.gpu, 1) };
    }
}
