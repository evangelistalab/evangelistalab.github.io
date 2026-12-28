// A menu that shows more than that of a select element can: options in groups, with a few words
// about each and a note. The select element holds the choice, so the rest of the page only
// knows that one; this shows it as a button and a list.

import { el } from './dom.js';

// button, list: elements to fill. items: key → { name, about, note, picture }, with initial chosen, and
// a picture only if there is one; groupOf(item), if given, has the name of its group. With upward,
// the first is at the bottom. onOpen is called when the list opens. Returns
//   fill(items), to change them;
//   setNotes(notes), with a few words to put next to some names, by key. The button has those
//   of the choice, or else its group;
//   getNotes();
//   setDetails(details), for a second line about some of them, by key.
export function createMenu(select, button, list, items, { groupOf = () => null, initial, upward = false, onOpen = () => {} }) {
    const options = new Map();
    let keys = [];
    let notes = {};
    let active = null;                          // key of the option that the keys are at

    if (!select.options.length) for (const [key, { name }] of Object.entries(items)) select.append(new Option(name, key));

    function fill(value) {
        items = value;
        options.clear();
        list.replaceChildren();
        notes = Object.fromEntries(Object.entries(items).filter(([, { note }]) => note).map(([key, { note }]) => [key, note]));
        const entries = Object.entries(items).filter(([, { hidden }]) => !hidden);
        for (const [key, item] of upward ? entries.reverse() : entries) {
            const option = el('div', { id: `${list.id}-${key}`, className: 'qc-option', role: 'option' },
                el('strong', {}, item.name), el('span', { className: 'qc-note' }), el('span', { className: 'qc-about' }, item.about ?? ''), el('span', { className: 'qc-about qc-detail' }));
            if (item.picture) {
                option.classList.add('qc-pictured');
                option.prepend(item.picture);
            }
            option.addEventListener('click', () => choose(key));
            option.addEventListener('pointermove', () => mark(key));
            options.set(key, option);
            if (!groupOf(item)) {
                list.append(option);
                continue;
            }
            let group = list.lastElementChild;
            if (group?.ariaLabel !== groupOf(item)) {
                const label = el('span', { className: 'qc-group-name' }, el('span', {}, groupOf(item)));
                label.setAttribute('aria-hidden', 'true');
                group = el('div', { className: 'qc-group', role: 'group', ariaLabel: groupOf(item) }, label);
                list.append(group);
            }
            group.append(option);
        }
        keys = [...options.keys()];
        setNotes(notes);
    }

    function show() {
        const item = items[select.value];
        if (!item) return;                      // it is about to change
        button.replaceChildren(el('span', {}, item.name), el('span', { className: 'qc-hint' }, notes[select.value] ?? groupOf(item) ?? ''));
        button.disabled = select.disabled;
        for (const [key, option] of options) option.setAttribute('aria-selected', key === select.value);
    }

    function setNotes(value) {
        notes = value;
        for (const [key, option] of options) option.querySelector('.qc-note').textContent = notes[key] ?? '';
        show();
    }

    function setDetails(details) {
        for (const [key, option] of options) option.querySelector('.qc-detail').textContent = details[key] ?? '';
    }

    function mark(key) {
        options.get(active)?.classList.remove('qc-active');
        active = key;
        options.get(key)?.classList.add('qc-active');
        if (options.has(key)) button.setAttribute('aria-activedescendant', options.get(key).id);
        else button.removeAttribute('aria-activedescendant');
    }

    const isOpen = () => !list.hidden;

    function open() {
        onOpen();
        list.hidden = false;
        button.setAttribute('aria-expanded', 'true');
        mark(options.has(select.value) ? select.value : keys[0]);
        // To the left if it is too wide, and above the button if it only fits there
        list.classList.remove('qc-left');
        list.classList.toggle('qc-left', list.getBoundingClientRect().right > document.documentElement.clientWidth);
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
        for (const type of ['input', 'change']) select.dispatchEvent(new Event(type));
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
    // The page can also change the choice, and whether there is one
    const { get, set } = Object.getOwnPropertyDescriptor(HTMLSelectElement.prototype, 'value');
    Object.defineProperty(select, 'value', {
        get,
        set(value) {
            set.call(this, value);
            show();
        },
    });
    new MutationObserver(show).observe(select, { attributeFilter: ['disabled'] });
    fill(items);
    select.value = initial ?? select.value;
    return { fill, setNotes, getNotes: () => notes, setDetails };
}

// The same for a hidden select element with its options in the page, each with data-note and
// data-about if there is more to tell. The button and the list go after it, and follow its options.
export function dressMenu(select) {
    const button = el('button', { type: 'button', id: `${select.id}-button`, className: 'qc-choice', title: select.title, ariaExpanded: 'false', ariaHasPopup: 'listbox' });
    const list = el('div', { id: `${select.id}-list`, className: 'qc-options', role: 'listbox', ariaLabel: select.previousElementSibling.textContent, hidden: true });
    button.setAttribute('role', 'combobox');
    button.setAttribute('aria-controls', list.id);
    select.after(button, list);
    const read = () => Object.fromEntries(Array.from(select.options, ({ value, text, hidden, dataset: { note, about } }) => [value, { name: text, note, about, hidden }]));
    const menu = createMenu(select, button, list, read(), {});
    new MutationObserver(() => menu.fill(read())).observe(select, { childList: true, characterData: true, subtree: true });
}
