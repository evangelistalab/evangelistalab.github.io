// SIMD and memory for the kernels.

#include <math.h>
#include <stdint.h>
#include <string.h>
#include <wasm_simd128.h>

#define API(type, name) extern "C" __attribute__((export_name(#name))) type name

static const double PI = 3.14159265358979323846;
static inline int least(int a, int b) { return a < b ? a : b; }

// ---------------------------------------------------------------- SIMD

typedef v128_t V;
static inline V load(const void *p) { return wasm_v128_load(p); }
static inline void store(void *p, V v) { wasm_v128_store(p, v); }

// Arithmetic on two doubles or four floats. madd(a, b, c) = a b + c takes one step
// instead of two in browsers with relaxed SIMD.
template <class R> struct Lanes;
template <> struct Lanes<double> {
    static const int N = 2;
    static inline V splat(double x) { return wasm_f64x2_splat(x); }
    static inline V repeat(const double *p) { return wasm_v128_load64_splat(p); }
#ifdef __wasm_relaxed_simd__
    static inline V madd(V a, V b, V c) { return wasm_f64x2_relaxed_madd(a, b, c); }
#else
    static inline V madd(V a, V b, V c) { return wasm_f64x2_add(c, wasm_f64x2_mul(a, b)); }
#endif
};
template <> struct Lanes<float> {
    static const int N = 4;
    static inline V splat(float x) { return wasm_f32x4_splat(x); }
    static inline V repeat(const float *p) { return wasm_v128_load32_splat(p); }
#ifdef __wasm_relaxed_simd__
    static inline V madd(V a, V b, V c) { return wasm_f32x4_relaxed_madd(a, b, c); }
#else
    static inline V madd(V a, V b, V c) { return wasm_f32x4_add(c, wasm_f32x4_mul(a, b)); }
#endif
};
typedef Lanes<double> D2;
static inline V add(V a, V b) { return wasm_f64x2_add(a, b); }
static inline V mul(V a, V b) { return wasm_f64x2_mul(a, b); }
static inline double low(V a) { return wasm_f64x2_extract_lane(a, 0); }
static inline double high(V a) { return wasm_f64x2_extract_lane(a, 1); }

// ---------------------------------------------------------------- memory
//
// A stack: allocations are released all at once back to a mark.

extern "C" unsigned char __heap_base;
static uintptr_t top = 0;

API(uintptr_t, mark)() {
    if (!top) top = ((uintptr_t)&__heap_base + 63) & ~(uintptr_t)63;
    return top;
}

API(void, release)(uintptr_t m) { top = m; }

// Null if there is no more memory
API(void *, alloc)(double bytes) {
    mark();
    double end = (double)top + bytes + 64;
    double have = (double)__builtin_wasm_memory_size(0) * 65536;
    if (end > 4294901760.0) return 0;
    if (end > have) {
        double grow = (end - have) / 65536 + 1;
        if (__builtin_wasm_memory_grow(0, (size_t)grow) == (size_t)-1) return 0;
    }
    uintptr_t p = top;
    top = ((uintptr_t)end) & ~(uintptr_t)63;
    return (void *)p;
}

// Room for n numbers until the end of the Scope around it
struct Scope {
    uintptr_t from;
    Scope() : from(mark()) {}
    ~Scope() { release(from); }
};
template <class T> static T *temp(double n) {
    void *p = alloc(n * sizeof(T));
    if (!p) __builtin_trap();
    return (T *)p;
}
template <class T> static T *zeroed(double n) {
    T *p = temp<T>(n);
    memset(p, 0, (size_t)(n * sizeof(T)));
    return p;
}
