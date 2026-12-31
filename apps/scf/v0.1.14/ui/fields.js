// Fields for numbers that the results on the page depend on, such as the temperature. What somebody writes only counts if it
// makes sense. If not, the results stay those for the last value that did, and a message next to them says so.

import { $ } from './dom.js';

export const PAUSE = 700;       // in typing, before the page tells about a mistake, in ms

export const RULES = {
    temperature: { isRight: v => v >= 1, mistake: 'Enter a temperature of at least 1 K.' },
    pressure: { isRight: v => v > 0, mistake: 'Enter a pressure above 0 atm.' },
    symmetry: { isRight: v => Number.isInteger(v) && v >= 1, mistake: 'The symmetry number must be a whole number, 1 or more.' },
};

// rules: by the id of each field; error: the id of the place for the message; describe(values): what the results are for, in
// words; act(values) is called when they are for something else, and onTell() after each edit
export function createFields(rules, { error, describe, act, onTell = () => {} }) {
    const ids = Object.keys(rules);
    const read = id => Number($(id).value);             // 0 if it is empty
    const isRight = (id, value) => Number.isFinite(value) && rules[id].isRight(value);
    const values = Object.fromEntries(ids.map(id => [id, read(id)]));
    let told = [];              // the fields with a mistake that the page tells about
    let pause = 0;

    function tell(some) {
        told = some.filter(id => !isRight(id, read(id)));
        for (const id of ids) {
            if (told.includes(id)) $(id).setAttribute('aria-invalid', 'true');
            else $(id).removeAttribute('aria-invalid');
        }
        const text = told.length ? `${told.map(id => rules[id].mistake).join(' ')} Showing results for ${describe(values)}.` : '';
        if ($(error).textContent !== text) $(error).textContent = text;        // else a screen reader says it again
        onTell();
    }

    for (const id of ids) {
        $(id).addEventListener('input', () => {
            const value = read(id);
            if (isRight(id, value) && value !== values[id]) {
                values[id] = value;
                act(values);
            }
            // An empty field is no mistake while somebody writes another number
            tell(told);
            clearTimeout(pause);
            pause = setTimeout(() => tell(ids), PAUSE);
        });
        $(id).addEventListener('change', () => tell(ids));
    }

    return {
        get: () => ({ ...values }),
        // Put values in the fields, without those that make no sense
        set(some) {
            for (const [id, value] of Object.entries(some)) {
                if (!isRight(id, value)) continue;
                values[id] = value;
                if (read(id) !== value || !$(id).value) $(id).value = value;
            }
            tell(ids);
        },
    };
}
