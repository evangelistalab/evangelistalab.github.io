#!/bin/sh
# Compiles kernels.cpp to WebAssembly: kernels-fma.wasm for browsers with relaxed
# SIMD, which has fused multiply-add, and kernels.wasm for the others. Only needed
# after a change to the .cpp or .hpp files. Needs the zig compiler, for example from
# `pip install ziglang`:
#   ZIG="python3 -m ziglang" sh build.sh
set -e
cd "$(dirname "$0")"
compile() {
    ${ZIG:-zig} c++ -target wasm32-wasi -mcpu="$1" -mexec-model=reactor -std=c++20 -O3 -ffast-math -s \
        -Wall -Wno-unused-function -Wl,-z,stack-size=1048576 -fno-exceptions -fno-rtti -fno-threadsafe-statics \
        -o "$2" kernels.cpp
}
compile generic+simd128+bulk_memory kernels.wasm &
compile generic+simd128+bulk_memory+relaxed_simd kernels-fma.wasm &
wait
