// A menu that shows more than that of a select element can: options in groups, with a few words
// about each and a note. The select element holds the choice, so the rest of the page only
// knows that one; this shows it as a button and a list.

import { el } from './dom.js';

// button, list: elements to fill. items: key → { name, about }, with initial chosen;
// groupOf(item) gives the name of its group. With upward, the first is at the bottom. onOpen
// is called when the list opens. Returns
//   show(), for when something else changed the choice;
//   setNotes(notes), with a few words to put next to some names, by key. The button has those
//   of the choice, or else its group.
export function createMenu(select, button, list, items, { groupOf, initial, upward = false, onOpen = () => {} }) {
    const options = new Map();
    let notes = {};
    let active = null;                          // key of the option that the keys are at

    const entries = Object.entries(items);
    for (const [key, { name }] of entries) select.append(new Option(name, key));
    select.value = initial;
    for (const [key, item] of upward ? entries.reverse() : entries) {
        const option = el('div', { id: `${list.id}-${key}`, className: 'qc-option', role: 'option' },
            el('strong', {}, item.name), el('span', { className: 'qc-note' }), el('span', { className: 'qc-about' }, item.about));
        option.addEventListener('click', () => choose(key));
        option.addEventListener('pointermove', () => mark(key));
        options.set(key, option);
        let group = list.lastElementChild;
        if (group?.ariaLabel !== groupOf(item)) {
            const label = el('span', { className: 'qc-group-name' }, el('span', {}, groupOf(item)));
            label.setAttribute('aria-hidden', 'true');
            group = el('div', { className: 'qc-group', role: 'group', ariaLabel: groupOf(item) }, label);
            list.append(group);
        }
        group.append(option);
    }
    const keys = [...options.keys()];

    function show() {
        const item = items[select.value];
        button.replaceChildren(el('span', {}, item.name), el('span', { className: 'qc-hint' }, notes[select.value] ?? groupOf(item)));
        for (const [key, option] of options) option.setAttribute('aria-selected', key === select.value);
    }

    function setNotes(value) {
        notes = value;
        for (const [key, option] of options) option.querySelector('.qc-note').textContent = notes[key] ?? '';
        show();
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
        onOpen();
        list.hidden = false;
        button.setAttribute('aria-expanded', 'true');
        mark(select.value);
        // Above the button if it only fits there
        const { top, bottom } = button.getBoundingClientRect();
        const room = list.offsetHeight + 12;
        list.classList.toggle('qc-above', bottom + room > window.innerHeight && top > room);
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
            const next = [...keys.slice(at), ...keys.slice(0, at)].find(key => items[key].name.toLowerCase().startsWith(e.key.toLowerCase()));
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
    return { show, setNotes };
}
