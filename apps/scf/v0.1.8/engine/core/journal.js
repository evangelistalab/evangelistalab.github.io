// What a calculation has done so far, on disk, so that it can go on after the browser or the
// computer stopped it. The same input always takes the same steps. A calculation that starts
// again walks through all of them, but remember returns at once what a step gave before, until
// it comes to one that did not end. Steps can be inside of others: these are forgotten when the
// step around them ends.
//
// The results of the last calculations stay too, to go on from them later.

import { settings } from './settings.js';

const VERSION = 2;                      // change this if old steps do not fit new code
const USUAL = { soon: 2000, every: 4000 };      // ms at work before anything goes to disk, and between notes
const HEAVY = 4;                        // steps of a name that keep their large parts
const LARGEST = 2e8;                    // bytes of an entry
const [MOST, OLDEST] = [{ run: 3, result: 6 }, 14 * 24 * 3600e3];        // of each kind, and ms

// ---------------------------------------------------------------- the disk

const done = request => new Promise((resolve, reject) => {
    request.onsuccess = () => resolve(request.result);
    request.onerror = () => reject(request.error);
});

// Two tables: 'about', small records { id, kind, input, about, when, spent }, and 'entries', for keys
// that begin with such an id. Resolves to null if the browser does not allow this
async function openDisk(name) {
    if (!globalThis.indexedDB) return null;
    try {
        const request = indexedDB.open(name, 1);
        request.onupgradeneeded = () => ['about', 'entries'].forEach(table => request.result.createObjectStore(table));
        const db = await done(request);
        db.onversionchange = () => db.close();
        const from = start => IDBKeyRange.bound(start, `${start}\uffff`);
        const table = one => db.transaction(one).objectStore(one);
        return {
            get: (name, key) => done(table(name).get(key)),
            all: name => done(table(name).getAll()),
            keys: (name, start) => done(table(name).getAllKeys(from(start))),
            // All of some changes or none: { name, key, value }, or { name, start } to remove what begins with that
            change: changes => new Promise((resolve, reject) => {
                const task = db.transaction(['about', 'entries'], 'readwrite');
                task.oncomplete = resolve;
                task.onerror = task.onabort = () => reject(task.error);
                for (const { name, key, start, value } of changes) {
                    if (start === undefined) task.objectStore(name).put(value, key);
                    else task.objectStore(name).delete(from(start));
                }
            }),
        };
    } catch {
        return null;
    }
}

let given = null;
const disks = new Map();
let pace = USUAL;
// For tests: a disk with the same functions, and other times
export function useDisk(other, times = {}) {
    given = Promise.resolve(other);
    pace = { ...USUAL, ...times };
}
function theDisk() {
    const { save, database } = settings;
    if (!save) return Promise.resolve(null);
    if (!given && !disks.has(database)) disks.set(database, openDisk(database));
    return given ?? disks.get(database);
}
// What the lock of a calculation is called
const lockOf = id => `${settings.database} ${id}`;

const keyOf = (kind, about) => `${kind} ${VERSION} ${JSON.stringify(about)}`;
const inside = id => `${id}\n`;
const removal = id => [{ name: 'about', start: id }, { name: 'entries', start: inside(id) }];

// Records of the calculations that did not end, and of the results that are there, with the latest
// first. Not those that another tab works on now
export async function listSaved() {
    try {
        const all = await (await theDisk())?.all('about') ?? [];
        const held = (await globalThis.navigator?.locks?.query())?.held.map(({ name }) => name) ?? [];
        return all.filter(({ id }) => !held.includes(lockOf(id))).sort((a, b) => b.when - a.when);
    } catch {
        return [];
    }
}

const withoutGpu = ({ gpu, ...input }) => input;

// The id of a calculation that did not end, for input as in openJournal
export const idOf = input => keyOf('run', withoutGpu(input));

// Forget what listSaved returned as id
export async function forget(id) {
    await (await theDisk())?.change(removal(id)).catch(() => {});
}

// Leave only the latest ones of each kind
async function tidy() {
    const all = await listSaved();
    const old = all.filter(({ id, kind, when }, k) => Date.now() - when > OLDEST || !id.startsWith(`${kind} ${VERSION} `)
        || all.slice(0, k).filter(other => other.kind === kind).length >= MOST[kind]);
    if (old.length) await (await theDisk()).change(old.flatMap(({ id }) => removal(id)));
}

// ---------------------------------------------------------------- one calculation

function bytesOf(value) {
    if (ArrayBuffer.isView(value)) return value.byteLength;
    return value && typeof value === 'object' ? Object.values(value).reduce((sum, v) => sum + bytesOf(v), 8) : 8;
}

// Arrays that are parts of others, without the rest of these
function compact(value) {
    if (ArrayBuffer.isView(value)) return value.byteLength === value.buffer.byteLength ? value : value.slice();
    if (Array.isArray(value)) return value.map(compact);
    if (value && typeof value === 'object') return Object.fromEntries(Object.entries(value).map(([k, v]) => [k, compact(v)]));
    return value;
}

class Journal {
    constructor(on, record, keys, release) {
        Object.assign(this, { on, record, release, path: '', counts: new Map(), noted: 0, broken: false });
        this.keys = new Set(keys);
        this.recovered = this.keys.size;
        this.began = Date.now();
        this.before = record.spent;
        this.waiting = keys.length ? null : new Map();          // changes that are not on disk yet
        if (this.waiting) this.timer = setTimeout(() => this.flush(), pace.soon);
    }

    // Write what waits, once this has taken long enough
    flush() {
        const { waiting } = this;
        if (!waiting?.size) return;
        this.waiting = null;
        this.change([...waiting.values()]);
    }

    change(changes) {
        const { on, record, before, began } = this;
        [record.when, record.spent] = [Date.now(), before + Date.now() - began];
        on.change([{ name: 'about', key: record.id, value: record }, ...changes]).catch(() => { this.broken = true; });      // such as a full disk
    }

    at(path) {
        return inside(this.record.id) + path;
    }

    // Write an entry and remove those that begin with some paths
    write(path, value, removed = []) {
        const { waiting, keys } = this;
        if (this.broken || bytesOf(value) > LARGEST) return;
        for (const key of keys) if (removed.some(start => key.startsWith(start))) keys.delete(key);
        keys.add(path);
        const entry = { name: 'entries', key: this.at(path), value: compact(value) };
        if (waiting) {
            for (const key of waiting.keys()) if (removed.some(start => key.startsWith(start))) waiting.delete(key);
            waiting.set(path, structuredClone(entry));          // it may change until then
            if (Date.now() - this.began >= pace.soon) this.flush();
        } else {
            this.change([...removed.map(start => ({ name: 'entries', start: this.at(start) })), entry]);
        }
    }

    async read(path, check) {
        if (!this.keys.has(path)) return null;
        const entry = this.waiting?.get(path)?.value ?? await this.on.get('entries', this.at(path)).catch(() => null);
        return entry && entry.check === check ? entry : null;
    }

    async step(name, job, { check = null, pack = value => ({ value }), unpack = ({ value }) => value }) {
        const count = this.counts.get(this.path + name) ?? 0;
        this.counts.set(this.path + name, count + 1);
        const outer = this.path;
        const path = `${outer}${name} ${count}`;
        const entry = await this.read(path, check);
        if (entry) return unpack({ ...entry, heavy: (await this.read(`${path}!`, null))?.value ?? null });
        this.path = `${path}/`;
        let value;
        try {
            value = await job();
        } finally {
            this.path = outer;
        }
        const { heavy = null, ...light } = pack(value);
        this.write(path, { check, ...light }, [`${path}/`]);
        if (heavy) this.write(`${path}!`, { check: null, value: heavy }, count >= HEAVY ? [`${outer}${name} ${count - HEAVY}!`] : []);
        return value;
    }

    note(name, make, check) {
        if (Date.now() - this.noted < pace.every) return;
        this.noted = Date.now();
        this.write(`${this.path}~${name}`, { check, value: make() });
    }

    // Close it. With ended, forget the steps, and with result, { key, value }, keep that instead,
    // but not if it would be there again in a moment
    async close(ended, result = null) {
        const { record, on } = this;
        clearTimeout(this.timer);
        try {
            if (ended && this.waiting === null) {
                const id = result && keyOf('result', result.key);
                const value = result && compact(result.value);
                await on.change([...removal(record.id), ...(result && bytesOf(value) < LARGEST ? [
                    ...removal(id), { name: 'about', key: id, value: { ...record, id, kind: 'result', input: result.input, when: Date.now() } }, { name: 'entries', key: inside(id), value },
                ] : [])]);
            }
            await tidy();
        } catch {
            // then it is not there next time
        } finally {
            this.release();
        }
    }
}

let journal = null;

// Begin to write down a calculation, or go on with it if it did not end. input: all that it depends
// on, and gpu, which may change; about: what the page wants to know if it offers to go on. Resolves to the number of
// entries that are there from before.
export async function openJournal(input, about) {
    journal = null;
    const on = await theDisk();
    if (!on) return 0;
    const id = idOf(input);
    // Another tab may do the same, and the last one that did it may have just stopped
    let release = () => {};
    try {
        const { locks } = globalThis.navigator ?? {};
        if (locks) {
            await new Promise((ready, failed) => {
                locks.request(lockOf(id), { signal: AbortSignal.timeout(1000) }, () => new Promise(free => {
                    release = free;
                    ready();
                })).catch(failed);
            });
        }
        const [record, keys] = [await on.get('about', id), await on.keys('entries', inside(id))];
        journal = new Journal(on, record ?? { id, kind: 'run', input: withoutGpu(input), about, when: 0, spent: 0 }, keys.map(key => key.slice(inside(id).length)), release);
        return journal.recovered;
    } catch {
        release();
        return 0;
    }
}

export async function closeJournal(ended, result) {
    const mine = journal;
    journal = null;
    await mine?.close(ended, result);
}

// The value of job(), from before if it is there. check: text that has to be the same as then. pack
// turns the value into { value, heavy }, where only the latest steps keep heavy, and unpack turns that
// into the value again
export const remember = (name, job, options = {}) => (journal ? journal.step(name, job, options) : job());

// Within a step: write down make(), which replaces the last one, now and then; and get the last one, or null
export const note = (name, make, check = null) => journal?.note(name, make, check);
export const noted = async (name, check = null) => (await journal?.read(`${journal.path}~${name}`, check))?.value ?? null;

// The saved result for a key, as it was given to closeJournal, or null
export async function savedResult(key) {
    try {
        return await (await theDisk())?.get('entries', inside(keyOf('result', key))) ?? null;
    } catch {
        return null;
    }
}
