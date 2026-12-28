// Time spent on each part of a calculation: { name: ms }

export class Clock {
    constructor() {
        this.time = {};
        this.last = performance.now();
    }

    // Count the time since the last call for a part
    lap(name) {
        const now = performance.now();
        addTimes(this.time, { [name]: now - this.last });
        this.last = now;
    }
}

export function addTimes(total, more) {
    for (const [name, t] of Object.entries(more)) total[name] = (total[name] ?? 0) + t;
    return total;
}
