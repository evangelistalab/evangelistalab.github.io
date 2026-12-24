// The menu of methods, drawn as Jacob's ladder: the simplest at the bottom, and on each rung
// one more ingredient. A select element holds the choice, so the rest of the page only knows
// that one; this shows it as a button and a list.

import { el } from './dom.js';

// methods: key → { name, rung, about }, from the bottom to the top. button, list: elements to
// fill. Returns a function that shows the choice, for when something else changed it.
export function createLadder(select, button, list, methods) {
    const options = new Map();
    let active = null;                          // key of the option that the keys are at

    for (const [key, { name }] of Object.entries(methods)) select.append(new Option(name, key));
    for (const [key, { name, rung, about }] of Object.entries(methods).reverse()) {
        const option = el('div', { id: `${list.id}-${key}`, className: 'qc-option', role: 'option' }, el('strong', {}, name), el('span', {}, about));
        option.addEventListener('click', () => choose(key));
        option.addEventListener('pointermove', () => mark(key));
        options.set(key, option);
        let group = list.lastElementChild;
        if (group?.ariaLabel !== rung) {
            const label = el('span', { className: 'qc-rung-name' }, el('span', {}, rung));
            label.setAttribute('aria-hidden', 'true');
            group = el('div', { className: 'qc-rung', role: 'group', ariaLabel: rung }, label);
            list.append(group);
        }
        group.append(option);
    }
    const keys = [...options.keys()];

    function show() {
        const { name, rung } = methods[select.value];
        button.replaceChildren(el('span', {}, name), el('span', { className: 'qc-rung-tag' }, rung));
        for (const [key, option] of options) option.setAttribute('aria-selected', key === select.value);
    }

    function mark(key) {
        options.get(active)?.classList.remove('qc-active');
        active = key;
        options.get(key)?.classList.add('qc-active');
        if (key) button.setAttribute('aria-activedescendant', options.get(key).id);
        else button.removeAttribute('aria-activedescendant');
    }

    const isOpen = () => !list.hidden;

    function open() {
        list.hidden = false;
        button.setAttribute('aria-expanded', 'true');
        mark(select.value);
        list.scrollIntoView({ block: 'nearest' });
        options.get(active).scrollIntoView({ block: 'nearest' });
    }

    function close() {
        list.hidden = true;
        button.setAttribute('aria-expanded', 'false');
        mark(null);
    }

    function choose(key) {
        close();
        button.focus();
        if (key === select.value) return;
        select.value = key;
        select.dispatchEvent(new Event('change'));
    }

    // The keys of a normal menu, and the first letter of a name
    function press(e) {
        if (e.metaKey || e.ctrlKey || e.altKey) return;
        const to = { ArrowUp: -1, ArrowDown: 1, Home: -Infinity, End: Infinity }[e.key];
        if (e.key === 'Tab') close();
        else if (e.key === 'Escape' && isOpen()) close();
        else if (e.key === 'Enter' || e.key === ' ') {
            if (isOpen()) choose(active);
            else open();
        } else if (to !== undefined) {
            if (isOpen()) mark(keys[Math.min(Math.max(keys.indexOf(active) + to, 0), keys.length - 1)]);
            else open();
        } else if (e.key.length === 1) {
            if (!isOpen()) open();
            const at = keys.indexOf(active) + 1;
            const next = [...keys.slice(at), ...keys.slice(0, at)].find(key => methods[key].name.toLowerCase().startsWith(e.key.toLowerCase()));
            if (next) mark(next);
        } else return;
        if (e.key !== 'Tab') e.preventDefault();
        if (isOpen()) options.get(active).scrollIntoView({ block: 'nearest' });
    }

    button.addEventListener('click', () => (isOpen() ? close() : open()));
    button.addEventListener('keydown', press);
    button.addEventListener('blur', close);
    list.addEventListener('pointerdown', e => e.preventDefault());         // the button keeps the focus
    select.addEventListener('change', show);
    return show;
}
