# GFN-xTB for the browser

`xtb.wasm` is [axtb](https://github.com/atomsforhumanity/axtb) 0.3.0, a program in Rust with
GFN2-xTB and GFN-FF, compiled to WebAssembly. It is not a part of the app but a separate
work, which the app loads as it is when it looks for conformers.

- License: LGPL-3.0-or-later (`COPYING.LESSER` and `COPYING`). That holds for everything in
  this folder. `NOTICE` is from axtb and names the work that it builds on, and
  `LIBRARIES.txt` has the licenses of the Rust libraries inside.
- Source: version 0.3.0 at the address above, with the changes in `axtb.patch`, made in
  December 2026: WebAssembly has no clock, so times are zero there. `src/lib.rs` has
  the functions that the app calls. g-xTB is left out.
- To build it again, or with a changed axtb: `sh build.sh`.
