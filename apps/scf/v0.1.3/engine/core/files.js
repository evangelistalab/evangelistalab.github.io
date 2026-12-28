// Files that belong to fortejs, from the server or, in Node.js, from the disk

import { Failure } from './errors.js';

// path: relative to this folder
export async function openFile(path) {
    const url = new URL(path, import.meta.url);
    if (url.protocol === 'file:') return new Response(await (await import('node:fs/promises')).readFile(url));
    const response = await fetch(url);
    if (!response.ok) throw new Failure('not-available', `Could not load ${path.split('/').at(-1)}.`);
    return response;
}

// Keep the promises of a function of one name, except those that fail
export function remember(load) {
    const kept = new Map();
    return name => {
        if (!kept.has(name)) {
            kept.set(name, load(name).catch(err => {
                kept.delete(name);
                throw err;
            }));
        }
        return kept.get(name);
    };
}
