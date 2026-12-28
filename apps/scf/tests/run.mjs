// Compares the app with PySCF, Psi4, simple-dftd3 and xtb. The expected values and the scripts that
// made them are in references. With Node.js 20 or later, and nothing else to install:
//
//   node run.mjs                      all cases, with both builds of the kernels
//   node run.mjs excited h2o psi4     only those with all these words in their names
//
// A name is made of the kind, the molecule, basis set and method, the program, and the build,
// fma or plain. The output has the largest error of each quantity, with its limit; if any is
// above, the exit code is 1.

import { fork } from 'node:child_process';
import { readFileSync } from 'node:fs';
import { availableParallelism } from 'node:os';

const PROGRAMS = ['pyscf', 'psi4', 'dftd3', 'xtb'];
const BUILDS = ['fma', 'plain'];
const COSTLY = ['excited', 'vibrations', 'restart'];       // the slowest go first
const MAX_PROCESSES = 8;

const words = process.argv.slice(2);
const names = PROGRAMS.flatMap(program => Object.entries(JSON.parse(readFileSync(new URL(`references/${program}.json`, import.meta.url))))
    .flatMap(([kind, cases]) => Object.keys(cases).map(key => `${kind} ${key} ${program}`)));
names.push('structure h2o2 geometry', 'results h2o file', 'results no2 file', ...['butane', 'methylcyclohexane', 'alanine'].map(name => `conformers ${name} search`), ...['butane', 'methylcyclohexane', 'alanine'].map(name => `exchange ${name} trades`), 'average butane def2-svp hf conformers', 'flow hcn-ts def2-svp b3lyp bonds', 'flow h3-ts def2-svp hf bonds', 'flow h3-ts def2-svp b3lyp bonds', ...['raman', 'path', 'excited', 'couplings', 'interaction', 'average'].map(task => `restart ${task} uninterrupted`));
const queues = new Map(BUILDS.map(build => [build, names.map(name => `${name} ${build}`)
    .filter(name => words.every(w => name.split(' ').includes(w)))
    .sort((a, b) => COSTLY.includes(b.split(' ')[0]) - COSTLY.includes(a.split(' ')[0]))]));
const total = [...queues.values()].reduce((sum, q) => sum + q.length, 0);
if (!total) {
    console.log(`No case has all of these in its name: ${words.join(' ')}. The kinds are ${[...new Set(names.map(name => name.split(' ')[0]))].join(', ')}.`);
    process.exit(1);
}

const worst = new Map();                        // 'kind quantity' and program → { error, limit, name }
const failures = [];
let done = 0;
const started = performance.now();

// Do cases of one build, and then of the others, until none are left
async function work(build) {
    while (build) {
        const queue = queues.get(build);
        const child = fork(new URL('checks.mjs', import.meta.url), [build], { serialization: 'advanced' });    // keeps Infinity and NaN
        for (let name = queue.shift(); name; name = queue.shift()) {
            child.send(name);
            const answer = await new Promise(resolve => {
                child.once('message', resolve);
                child.once('exit', code => resolve({ failed: `the process ended with code ${code}` }));
            });
            child.removeAllListeners();
            record(name, answer);
        }
        child.kill();
        build = BUILDS.find(b => queues.get(b).length);
    }
}

function record(name, { errors = [], failed }) {
    done++;
    if (failed) failures.push(`${name}: ${failed}`);
    for (const { quantity, error, limit } of errors) {
        const key = `${name.split(' ')[0]} ${quantity}`.padEnd(36) + name.split(' ').at(-2);
        if (!(error <= limit)) failures.push(`${name}: ${quantity} is off by ${error.toExponential(1)}, more than ${limit}`);
        if (!(error <= worst.get(key)?.error)) worst.set(key, { error, limit, name });
    }
    if (process.stdout.isTTY) process.stdout.write(`\r${done} of ${total}`);
}

const processes = Math.min(MAX_PROCESSES, Math.max(1, availableParallelism() - 2), total);
await Promise.all(Array.from({ length: processes }, (_, i) => work(BUILDS.slice(i % 2).concat(BUILDS).find(b => queues.get(b).length))));

if (process.stdout.isTTY) process.stdout.write('\r');
console.log(`${'Quantity'.padEnd(36)}${'Program'.padEnd(10)}${'Largest error'.padStart(14)}${'Limit'.padStart(9)}  Case`);
for (const [key, { error, limit, name }] of [...worst].sort(([a], [b]) => a.localeCompare(b))) {
    console.log(`${key.padEnd(46)}${error.toExponential(1).padStart(14)}${limit.toExponential(0).padStart(9)}  ${[...name.split(' ').slice(1, -2), name.split(' ').at(-1)].join(' ')}`);
}
console.log(`\n${total - new Set(failures.map(f => f.split(':')[0])).size} of ${total} cases passed in ${((performance.now() - started) / 1000).toFixed(0)} s`);
if (failures.length) {
    console.log(`\nFAILED\n${failures.join('\n')}`);
    process.exitCode = 1;
}
