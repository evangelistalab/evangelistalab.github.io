// What the page that uses fortejs can set for all of it. The workers get a copy with each request.

import { Failure } from './errors.js';

export const settings = {
    program: 'fortejs',                 // the name in files that are made here
    database: 'fortejs',                // of saved calculations, in the storage of the website in the browser
    save: true,                         // calculations in the browser, to go on with them later?
    helpers: null,                      // the most web workers that share a calculation: 0 for none, and null for as many as help
};

// changes: some of the above. Call this before anything else
export function configure(changes) {
    const strange = Object.keys(changes).find(name => !Object.hasOwn(settings, name));
    if (strange) throw new Failure('invalid-input', `There is no setting "${strange}".`);
    const { helpers = null } = changes;
    if (helpers !== null && !(Number.isInteger(helpers) && helpers >= 0)) throw new Failure('invalid-input', 'The number of helpers must be 0 or more, or null.');
    Object.assign(settings, changes);
}
