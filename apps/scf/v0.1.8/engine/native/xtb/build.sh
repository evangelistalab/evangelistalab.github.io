#!/bin/sh
# Builds xtb.wasm: axtb 0.3.0 (https://github.com/atomsforhumanity/axtb), with the change of
# axtb.patch and the functions of src/lib.rs. Only needed after a change of these. Needs git and
# Rust with its target wasm32-unknown-unknown:
#   sh build.sh [folder to build in]
set -e
cd "$(dirname "$0")"
here=$PWD
work=${1:-$(mktemp -d)}
mkdir -p "$work"
work=$(cd "$work" && pwd -P)
if [ ! -d "$work/axtb" ]; then
    git clone -q --depth 1 --branch v0.3.0 https://github.com/atomsforhumanity/axtb "$work/axtb"
    git -C "$work/axtb" apply "$here/axtb.patch"
fi
mkdir -p "$work/web"
cp -R Cargo.toml Cargo.lock src "$work/web"
cd "$work/web"
# Without the names of folders on this computer
RUSTFLAGS="--remap-path-prefix=$work=. --remap-path-prefix=${CARGO_HOME:-$HOME/.cargo}=cargo" \
    ${CARGO:-cargo} build --release --locked --target wasm32-unknown-unknown
cp target/wasm32-unknown-unknown/release/xtb.wasm "$here/xtb.wasm"
