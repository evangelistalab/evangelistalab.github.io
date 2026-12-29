// What somebody looks at results with, such as the temperature or the direction of a reaction. The engine saves results
// without this, so the browser keeps it next to them: a small object for the key of each calculation.

const NAME = 'scf-app conditions';
const MOST = 100;               // calculations

let all = {};                   // the same for this visit, in case that the browser does not keep it

function read() {
    try {
        all = JSON.parse(localStorage.getItem(NAME)) ?? all;
    } catch {
        // then those of this visit
    }
    return all;
}

export const newKey = () => `${Date.now().toString(36)}-${Math.random().toString(36).slice(2, 8)}`;

// What was kept for a calculation, or null
export const recall = key => read()[key] ?? null;

export function keep(key, value) {
    const others = Object.entries(read()).filter(([other]) => other !== key);
    all = Object.fromEntries([...others, [key, value]].slice(-MOST));
    try {
        localStorage.setItem(NAME, JSON.stringify(all));
    } catch {
        // such as a full disk
    }
}
