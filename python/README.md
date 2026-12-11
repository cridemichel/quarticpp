# `quarticpp` Python / NumPy Bindings

Zero-copy Python/NumPy bindings for `quarticpp` (ACM TOMS Algorithm 1010 with AVX2+FMA SIMD and OpenMP multithreading), built over a stable C ABI shared library (`ctypes`) with **zero external dependencies** beyond a C++17 compiler, Python standard library, and `numpy`.

## Architecture

- **`python/quarticpp_capi.h` / `python/quarticpp_capi.cpp`**: Stable `extern "C"` shared-library ABI exposing `quarticpp_get_capabilities`, FP64 complex batch, FP64 real-only batch, 8-wide FP32 complex batch, FP64 complex-coefficient batch (`QUARTICPP_HAS_CMPLX_BATCH`), and vectorized warm-start batch (`QUARTICPP_HAS_WARM_BATCH`) entry points — all with single-threaded and OpenMP variants.
- **`python/build_lib.py`**: Cross-platform builder producing `python/quarticpp/_quarticpp.(dll|so|dylib)` with auto-detection of `g++`/`clang++`, `-march=native`, and OpenMP. On Windows MinGW, links the C/C++/OpenMP runtime statically so Python can load `_quarticpp.dll` without MinGW on `PATH`.
- **`python/quarticpp/__init__.py`**: Zero-copy NumPy wrapper using raw buffer pointers (`ctypes.c_void_p`).

## Building

From the repository root:

```bash
# Native SIMD + OpenMP (recommended)
python python/build_lib.py

# Portable -O3 build without -march=native or OpenMP
python python/build_lib.py --portable --no-openmp
```

Use `--cxx <compiler>` to select a specific C++17 compiler, or `--verbose` to inspect the full command line.

## Quickstart

Add `python/` to `PYTHONPATH` (or `sys.path`), then:

```python
import numpy as np
import quarticpp

print(quarticpp.capabilities())
# {'avx2': True, 'fma': True, 'openmp': True, 'max_threads': 12,
#  'has_cmplx_batch': True, 'has_warm_batch': True}

# 1. Monic batch: x^4 + a*x^3 + b*x^2 + c*x + d = 0 (float64 or float32)
a = np.array([-10.0, 0.0], dtype=np.float64)
b = np.array([35.0, -5.0], dtype=np.float64)
c = np.array([-50.0, 0.0], dtype=np.float64)
d = np.array([24.0, 4.0], dtype=np.float64)

roots = quarticpp.solve_batch(a, b, c, d)          # shape (N, 4), complex128
# Zero-copy in-place SoA output (zero allocations, zero copies):
out_re = np.empty((4, len(a)), dtype=np.float64)
out_im = np.empty((4, len(a)), dtype=np.float64)
quarticpp.solve_batch(a, b, c, d, out_re=out_re, out_im=out_im)

# 2. Real roots only (FP64)
real_roots, nreal = quarticpp.solve_batch_real(a, b, c, d)  # (N, 4) float64, (N,) int32

# 3. General polynomials in np.roots descending order: [c4, c3, c2, c1, c0]
polys = np.array([[2.0, -20.0, 70.0, -100.0, 48.0]], dtype=np.float64)
roots_poly = quarticpp.solve_poly(polys)           # shape (N, 4), complex128

# 4. Complex-coefficient batch (complex128)
ac = np.array([-2.0 - 1.0j, 0.0 + 0.0j], dtype=np.complex128)
bc = np.array([1.0 + 2.0j, -5.0 + 0.0j], dtype=np.complex128)
cc = np.array([-1.0 + 0.5j, 0.0 + 0.0j], dtype=np.complex128)
dc = np.array([0.25 - 0.75j, 4.0 + 0.0j], dtype=np.complex128)
roots_c = quarticpp.solve_batch_cmplx(ac, bc, cc, dc)  # shape (N, 4), complex128

# 5. Vectorized warm-start batch (caller-owned SoA hints)
hints = quarticpp.WarmHints.empty(len(a))
roots0, hits0 = quarticpp.solve_batch_warm(a, b, c, d, hints)  # cold -> populates hints
roots1, hits1 = quarticpp.solve_batch_warm(a + 1e-6, b, c, d, hints)  # warm hits!
# Non-fallback try primitive (leaves missed lanes & hints bit-for-bit untouched):
_, hit_mask, try_hits = quarticpp.try_solve_batch_warm(a + 1e-6, b, c, d, hints, omp=True)
```

### Coefficient Ordering Note

- `solve_batch` and `solve_batch_real` take separate 1D monic arrays `(a, b, c, d)` for $x^4 + a x^3 + b x^2 + c x + d = 0$.
- `solve_poly` accepts either `(N, 5)` general `[c4, c3, c2, c1, c0]` (matching `numpy.roots` descending order) or `(N, 4)` monic `[a, b, c, d]`.

## Testing & Benchmarking

```bash
# Run pytest suite (requires pytest)
python -m pytest -v python/tests/test_quarticpp.py

# Benchmark against numpy.roots
python python/bench_vs_numpy.py
```

### Reference Benchmark (`N = 100,000`, MinGW GCC 13.1.0, AVX2+FMA, 12 OpenMP threads)

| Method | Time (median) | Throughput | Speedup vs `np.roots` |
|---|---:|---:|---:|
| `numpy.roots` real (Python loop) | 3,288.01 ms | 32,880.07 ns/q | 1.0x |
| `solve_batch` FP64 (1T, AoS) | 5.850 ms | 58.50 ns/q | 562.1x |
| `solve_batch` FP64 (12T, AoS) | 2.355 ms | 23.55 ns/q | 1,396.3x |
| `solve_batch` FP64 (1T, 0-copy SoA) | 4.170 ms | 41.70 ns/q | 788.5x |
| `solve_batch` FP64 (12T, 0-copy SoA) | 0.515 ms | 5.15 ns/q | **6,380.8x** |
| `solve_batch_real` FP64 (12T, SoA) | 0.546 ms | 5.46 ns/q | **6,023.1x** |
| `solve_batch` FP32 (1T, 0-copy SoA) | 2.473 ms | 24.73 ns/q | 1,329.5x |
| `solve_batch` FP32 (12T, 0-copy SoA) | 0.345 ms | 3.45 ns/q | **9,519.4x** |
| `solve_batch_warm` $10^{-6}$ (99.8% hit, 1T SoA) | 1.512 ms | 15.12 ns/q | 2,175.3x |
| `solve_batch_warm` $10^{-6}$ (99.8% hit, 12T SoA) | 0.306 ms | 3.06 ns/q | **10,745.1x** |
| `numpy.roots` complex (Python loop) | 2,990.75 ms | 29,907.46 ns/q | 1.0x |
| `solve_batch_cmplx` (1T, 0-copy SoA) | 10.901 ms | 109.01 ns/q | 274.3x |
| `solve_batch_cmplx` (12T, 0-copy SoA) | 1.996 ms | 19.96 ns/q | **1,498.6x** |

At `N = 1,000,000` (12T SoA): FP64 runs in **6.35 ms** (`6.35 ns/q`), FP64 real-only in **5.46 ms** (`5.46 ns/q`), FP32 8-wide in **3.14 ms** (`3.14 ns/q`), warm-start $10^{-6}$ in **6.89 ms** (`6.89 ns/q`; `16.38 ns/q` 1T, 2.55× vs cold 1T), and complex128 in **32.07 ms** (`32.07 ns/q`).
