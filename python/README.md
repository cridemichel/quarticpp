# `quarticpp` Python / NumPy Bindings

Zero-copy Python/NumPy bindings for `quarticpp` (ACM TOMS Algorithm 1010 with AVX2+FMA SIMD and OpenMP multithreading), built over a stable C ABI shared library (`ctypes`) with **zero external dependencies** beyond a C++17 compiler, Python standard library, and `numpy`.

## Architecture

- **`python/quarticpp_capi.h` / `python/quarticpp_capi.cpp`**: Stable `extern "C"` shared-library ABI exposing `quarticpp_get_capabilities`, FP64 complex batch, FP64 real-only batch, and 8-wide FP32 complex batch entry points (both single-threaded and OpenMP), plus guarded extension hooks (`QUARTICPP_HAS_CMPLX_BATCH`, `QUARTICPP_HAS_WARM_BATCH`) for future complex-coefficient and vectorized warm-start batch headers.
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
#  'has_cmplx_batch': False, 'has_warm_batch': False}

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
| `numpy.roots` (Python loop) | 3,333.4 ms | 33,334.1 ns/q | 1.0x |
| `solve_batch` FP64 (1T, AoS) | 6.47 ms | 64.66 ns/q | 516x |
| `solve_batch` FP64 (12T, AoS) | 2.69 ms | 26.90 ns/q | 1,239x |
| `solve_batch` FP64 (1T, 0-copy SoA) | 4.18 ms | 41.82 ns/q | 797x |
| `solve_batch` FP64 (12T, 0-copy SoA) | 0.85 ms | 8.54 ns/q | 3,902x |
| `solve_batch_real` FP64 (12T, SoA) | 0.82 ms | 8.19 ns/q | 4,070x |
| `solve_batch` FP32 (1T, 0-copy SoA) | 2.51 ms | 25.13 ns/q | 1,326x |
| `solve_batch` FP32 (12T, 0-copy SoA) | 0.55 ms | 5.50 ns/q | 6,061x |

At `N = 1,000,000`: FP64 0-copy SoA 12T runs in **10.70 ms** (`10.70 ns/q`), FP64 real-only 12T in **7.94 ms** (`7.94 ns/q`), and FP32 0-copy SoA 12T in **5.13 ms** (`5.13 ns/q`).
