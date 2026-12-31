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

// The Tab key stops only once at a list: at this button of it
function stopAt(button) {
    for (const other of button.parentElement.children) if (other instanceof HTMLButtonElement) other.tabIndex = other === button ? 0 : -1;
}

// A button of a list, made of cells. The arrow keys move along the list and pick what they come to, and Home and End go to
// its ends. stop: does the Tab key stop here, until another one was used?
export function listButton(cells, { label = null, stop = false, ...properties }, act) {
    const button = el('button', { type: 'button', tabIndex: stop ? 0 : -1, ariaLabel: label, ...properties }, ...cells.map(text => el('span', {}, String(text))));
    button.addEventListener('click', act);
    button.addEventListener('focus', () => stopAt(button));
    button.addEventListener('keydown', e => {
        if (e.metaKey || e.ctrlKey || e.altKey) return;
        const all = [...button.parentElement.children].filter(node => node instanceof HTMLButtonElement);
        const k = all.indexOf(button);
        const next = all[{ ArrowDown: k + 1, ArrowUp: k - 1, Home: 0, End: all.length - 1 }[e.key]];
        if (!next) return;
        e.preventDefault();
        next.focus();
        if (next.getAttribute('aria-pressed') !== 'true') next.click();
    });
    return button;
}

// Buttons of a list, { key, cells, className, title, label }, that pick what to show. label is for screen readers, if the cells
// do not say enough. The Tab key stops at what is picked, or else at number first
export function pickList(items, pick, first = 0) {
    const picked = items.findIndex(({ key }) => isPicked(key));
    const stop = picked < 0 ? first : picked;
    return items.map(({ key, cells, className, title = '', label }, k) => {
        const button = listButton(cells, { className, title, label, stop: k === stop, dataset: { key } }, () => pick(key));
        button.setAttribute('aria-pressed', isPicked(key));
        return button;
    });
}

// Of the buttons with these ids, one is pressed: action() is called when it is another one
export const isPressed = id => $(id).getAttribute('aria-pressed') === 'true';
export function choose(ids, action) {
    for (const id of ids) {
        $(id).addEventListener('click', () => {
            for (const other of ids) $(other).setAttribute('aria-pressed', other === id);
            action();
        });
    }
}

// Mark everything on the page that stands for what the 3D view shows
let picked = [];
export const isPicked = key => picked.includes(key);
export function markPicked(...keys) {
    picked = keys;
    for (const node of all('[data-key]')) {
        const on = isPicked(node.dataset.key);
        if (node instanceof HTMLButtonElement) {
            node.setAttribute('aria-pressed', on);
            if (on && node.matches('.qc-row')) stopAt(node);
        }
        else node.classList.toggle('qc-picked', on);
    }
}

// Scroll a list to put an item in its middle, without moving the page
export function center(list, item) {
    const [a, b] = [list, item].map(node => node.getBoundingClientRect());
    list.scrollTop += (b.top + b.bottom - a.top - a.bottom) / 2;
    list.scrollLeft += (b.left + b.right - a.left - a.right) / 2;
}

// Write what a slider stands for next to it, and tell it to screen readers, whose number is that of its position
export function tellValue(id, text, spoken = text) {
    $(`${id}-value`).textContent = text;
    $(id).setAttribute('aria-valuetext', spoken);
}

// ---------------------------------------------------------------- numbers

export const fixed = (x, d) => (Math.abs(x) < 0.5 * 10 ** -d ? 0 : x).toFixed(d).replace('-', '−');
export const signed = (x, d) => `${x >= 0.5 * 10 ** -d ? '+' : ''}${fixed(x, d)}`;
export const plural = (k, what, many = `${what}s`) => `${k.toLocaleString('en-US')} ${k === 1 ? what : many}`;
// Such as 'a, b and c'
export const listOf = names => [names.slice(0, -1).join(', '), ...names.slice(-1)].filter(Boolean).join(' and ');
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
