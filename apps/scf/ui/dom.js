// Helpers to build the page and to write numbers.

export const $ = id => document.getElementById(`qc-${id}`);
export const all = selector => [...document.querySelectorAll(selector)];

// An element with properties and children
export function el(tag, { dataset = {}, ...properties } = {}, ...children) {
    const node = Object.assign(document.createElement(tag), properties);
    Object.assign(node.dataset, dataset);
    node.append(...children);
    return node;
}

export function svg(name, attributes = {}, ...children) {
    const node = document.createElementNS('http://www.w3.org/2000/svg', name);
    for (const [key, value] of Object.entries(attributes)) node.setAttribute(key, value);
    node.append(...children);
    return node;
}

// Buttons made of cells, { key, cells, className, title }, that pick what to show. The
// up and down keys move along the list.
export function pickList(items, pick) {
    return items.map(({ key, cells, className, title = '' }) => {
        const button = el('button', { type: 'button', className, title, dataset: { key } }, ...cells.map(text => el('span', {}, String(text))));
        button.setAttribute('aria-pressed', isPicked(key));
        button.addEventListener('click', () => pick(key));
        button.addEventListener('keydown', e => {
            const next = { ArrowDown: button.nextElementSibling, ArrowUp: button.previousElementSibling }[e.key];
            if (next?.dataset.key === undefined) return;
            e.preventDefault();
            next.focus();
            next.click();
        });
        return button;
    });
}

// Mark everything on the page that stands for what the 3D view shows, or null
let picked = null;
export const isPicked = key => key === picked;
export function markPicked(key) {
    picked = key;
    for (const node of all('[data-key]')) {
        const on = isPicked(node.dataset.key);
        if (node instanceof HTMLButtonElement) node.setAttribute('aria-pressed', on);
        else node.classList.toggle('qc-picked', on);
    }
}

// Scroll a list to put an item in its middle, without moving the page
export function center(list, item) {
    const [a, b] = [list, item].map(node => node.getBoundingClientRect());
    list.scrollTop += (b.top + b.bottom - a.top - a.bottom) / 2;
    list.scrollLeft += (b.left + b.right - a.left - a.right) / 2;
}

// ---------------------------------------------------------------- numbers

export const fixed = (x, d) => (Math.abs(x) < 0.5 * 10 ** -d ? 0 : x).toFixed(d).replace('-', '−');
export const signed = (x, d) => `${x >= 0.5 * 10 ** -d ? '+' : ''}${fixed(x, d)}`;
export const plural = (k, what, many = `${what}s`) => `${k.toLocaleString('en-US')} ${k === 1 ? what : many}`;
export const seconds = ms => (ms < 950 ? `${Math.max(1, Math.round(ms))} ms` : `${(ms / 1000).toFixed(1)} s`);
// Such as 3.2 × 10⁻⁵
export function scientific(x) {
    if (x === 0 || (x >= 0.1 && x < 1000)) return fixed(x, x < 10 ? 2 : 0);
    const power = Math.floor(Math.log10(x) + 1e-9);
    return `${(x / 10 ** power).toFixed(1)} × 10${superscript(power)}`;
}
const TIMES = [['fs', 1e-15], ['ps', 1e-12], ['ns', 1e-9], ['µs', 1e-6], ['ms', 1e-3], ['s', 1], ['min', 60], ['h', 3600], ['days', 86400], ['years', 31557600]];
export function duration(s) {
    const [unit, size] = TIMES.findLast(t => s >= t[1]) ?? TIMES[0];
    return `${scientific(s / size)} ${unit}`;
}
export const wavenumber = f => (f < 0 ? `${fixed(-f, 1)}i` : fixed(f, 1));
export const percent = x => `${Math.round(100 * x)}%`;
export const subscript = k => String(k).replace(/\d/g, d => '₀₁₂₃₄₅₆₇₈₉'[d]);
export const superscript = k => String(k).replace('-', '⁻').replace(/\d/g, d => '⁰¹²³⁴⁵⁶⁷⁸⁹'[d]);
