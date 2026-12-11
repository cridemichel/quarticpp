# quarticpp Entry-Point Adoption Guide

`quarticpp` is a header-only C++17 quartic polynomial solver implementing Algorithm 1010 (Orellana & De Michele, *ACM Trans. Math. Softw.* **46**, 20:1–20:28, 2020) with accuracy-preserving fast paths for scalar, complex, continuation/warm-start, CPU SIMD batch (real, complex, and vectorized warm-start), multi-core OpenMP, and zero-copy Python/NumPy workloads.

All headers are self-contained (zero external dependencies for `float`/`double`/`long double`; optional Boost.Multiprecision + GMP/MPFR only for arbitrary precision).

---

## 1. Scenario-to-Entry-Point Decision Matrix

| Workload / Scenario | Header | Entry Point(s) | Recommended Flags | Typical Latency (FP64/FP32) |
|---|---|---|---|---|
| **General scalar monic/non-monic** (real coeffs, 4 complex roots) | `quartic.hpp` | `solve_monic(a, b, c, d, roots)` / `quartic<T>::find_roots` | `-O3 -std=c++17` (`-march=native` optional) | ~125–153 ns/q (vs 195–236 ns baseline) |
| **Real-roots-only scalar** (ray tracing, collision, geometry) | `quartic.hpp` | `solve_monic_real(a, b, c, d, roots)` / `quartic<T>::find_real_roots` | `-O3 -std=c++17` (`-march=native` optional) | ~89–142 ns/q |
| **Complex-coefficient scalar** (control, acoustics, signal processing) | `quartic.hpp` | `quartic<T>::set_coeff(pvector<cmplx,5>)` + `find_roots` | `-O3 -std=c++17` (`-march=native` optional) | ~483–499 ns/q (vs 1,939–2,035 ns baseline) |
| **Multiprecision** (50–100+ decimal digits, real or complex) | `quartic.hpp` | `quartic<mpreal, mpcmplx>` (see `quartic_mp.cpp`, `quartic_cmplx.cpp`) | `-O3 -std=c++17` + Boost/MPFR/MPC/GMP | Precision-dependent |
| **Serial continuation / tracking / robotics IK / EDMD** (`N = 1` per step, slowly varying coeffs) | `quartic_warm.hpp` | `solve_monic_warm`, `try_solve_monic_warm`, `solve_monic_real_warm`, `try_solve_monic_real_warm`, `evaluate_hint_residual` | `-O3 -std=c++17` (`-march=native` optional) | ~58–88 ns/q at $\delta \le 10^{-4}$ (up to 2.46× vs cold) |
| **CPU SIMD batch, FP64 complex roots** (`N >= 4`, SoA layout) | `quartic_batch.hpp` | `solve_batch_double(N, ...)` | `-O3 -std=c++17 -march=native` | ~40.3–45.9 ns/q (1T AVX2+FMA, 3.3–3.6×) |
| **CPU SIMD batch, FP64 real roots only** (`N >= 4`, SoA layout) | `quartic_batch.hpp` | `solve_batch_real_double(N, ...)` | `-O3 -std=c++17 -march=native` | ~33.4–44.3 ns/q (1T AVX2+FMA, 2.7–3.5×) |
| **CPU SIMD batch, FP32 8-wide complex roots** (`N >= 8`, SoA layout) | `quartic_batch.hpp` | `solve_batch_float(N, ...)` | `-O3 -std=c++17 -march=native` | ~24.5–27.1 ns/q (1T AVX2+FMA, 6.1–9.5× vs scalar f32) |
| **CPU SIMD batch, FP64 complex coefficients** (`N >= 4`, SoA layout) | `quartic_batch_cmplx.hpp` | `solve_batch_cmplx_double(N, ...)` (+ `solve_batch_cmplx_double_omp` in `quartic_batch_omp.hpp`) | `-O3 -std=c++17 -march=native` (`-fopenmp` optional) | ~108.3–110.7 ns/q 1T (4.4–4.5× vs scalar), ~14.0–14.4 ns/q 12T (**33.7–34.8×**) |
| **Vectorized warm-start SIMD batch** (`N >= 4`, coupled continuation / tracking; best at cache-resident `N <= 10^5`) | `quartic_batch_warm.hpp` | `QuarticBatchWarmHintsDouble`, `solve_batch_warm_double[_omp]`, `try_solve_batch_warm_double[_omp]` | `-O3 -std=c++17 -march=native` (`-fopenmp` optional) | ~16.2–19.7 ns/q (`N=1024`, 1.9–2.4× vs cold O8), ~5.2–6.3 ns/q (`N=200k`, 12T) |
| **Multi-core CPU batch** (large `N`, opt-in OpenMP) | `quartic_batch_omp.hpp` | `solve_batch_{double,real_double,float,cmplx_double}_omp`, `[try_]solve_batch_warm_double_omp` | `-O3 -std=c++17 -march=native -fopenmp` | ~3.4–6.1 ns/q real / ~14.0–14.4 ns/q complex (12T AVX2+FMA) |
| **Python / NumPy zero-copy batching** (see [`python/README.md`](../python/README.md)) | `python/quarticpp/` | `solve_batch`, `solve_batch_real`, `solve_batch_cmplx`, `solve_batch_warm`, `try_solve_batch_warm`, `solve_poly`, `WarmHints`, `capabilities` | `make python_lib` (standalone ctypes C ABI) | `3.1–20.0 ns/q` 12T SoA (**1,499×–10,745×** vs `np.roots` at `N=100k`) |

### Coefficient Ordering Convention

- **Monic free functions, batch APIs, and warm-start APIs** take descending monic coefficients $(a, b, c, d)$ for:
  $$x^4 + a x^3 + b x^2 + c x + d = 0.$$
- **`quartic<T>::set_coeff(c)`** takes a `pvector<T, 5>` in **ascending degree order** $(c_0, c_1, c_2, c_3, c_4)$ for:
  $$c_4 x^4 + c_3 x^3 + c_2 x^2 + c_1 x + c_0 = 0.$$

---

## 2. Usage Snippets

### 2.1 General Scalar & Real-Roots-Only (`quartic.hpp`)

Stateless free functions `solve_monic` and `solve_monic_real` are thread-safe, zero-allocation, and automatically apply exact $d = 0$ cubic deflation and biquadratic ($a = c = 0$) fast paths.

```cpp
#include "quartic.hpp"
#include <complex>
#include <iostream>

void scalar_examples() {
  // Solve x^4 - 10x^3 + 35x^2 - 50x + 24 = 0  (roots: 1, 2, 3, 4)
  std::complex<double> roots[4];
  solve_monic(-10.0, 35.0, -50.0, 24.0, roots);

  // Real-roots-only fast path (skips complex-pair sqrt/allocation work)
  double real_roots[4];
  int nreal = solve_monic_real(-10.0, 35.0, -50.0, 24.0, real_roots);
  for (int i = 0; i < nreal; ++i) {
    std::cout << "real root: " << real_roots[i] << "\n";
  }

  // Non-monic quartic via class interface (ascending degree: c[0] + ... + c[4]*x^4)
  quartic<double> q;
  pvector<double, 5> coeffs;
  coeffs << 48.0, -100.0, 70.0, -20.0, 2.0; // 2*(x-1)(x-2)(x-3)(x-4)
  q.set_coeff(coeffs);
  pvector<std::complex<double>, 4> rvec;
  q.find_roots(rvec);
}
```

### 2.2 Complex-Coefficient Scalar (`quartic.hpp`)

In Milestone M2, the complex-coefficient path uses overflow/underflow/subnormal-safe inline IEEE-754 complex arithmetic and a fast complex cube root (zero calls to libgcc `__divdc3`/`__muldc3` or libm `cabs`/`csqrt`/`cpow`), delivering a **2.68–2.71×** speedup over `S7` and ~4× over upstream `master` while preserving full accuracy.

```cpp
#include "quartic.hpp"
#include <complex>

void complex_scalar_example() {
  using cd = std::complex<double>;
  quartic<double, cd> q;
  pvector<cd, 5> c;
  // Ascending degree: c[0] + c[1]*x + c[2]*x^2 + c[3]*x^3 + c[4]*x^4 = 0
  c[4] = cd(1.0, 0.0);
  c[3] = cd(-2.0, -1.0);
  c[2] = cd(1.0, 2.0);
  c[1] = cd(-1.0, 0.5);
  c[0] = cd(0.25, -0.75);
  q.set_coeff(c);

  pvector<cd, 4> roots;
  q.find_roots(roots);
}
```

### 2.3 Multiprecision (`quartic.hpp` + Boost.Multiprecision)

Template `quartic<mpreal, mpcmplx>` works with `boost::multiprecision::mpfr_float_backend`, `mpc_complex_backend`, `gmp_float`, and `cpp_bin_float`. See `quartic_mp.cpp` and `quartic_cmplx.cpp` for complete examples (`make all`).

### 2.4 Scalar Continuation / Warm-Start (`quartic_warm.hpp`)

`quartic_warm.hpp` provides a **stateless, thread-safe, caller-owned warm-start API** (O7) designed for **scalar continuation loops (`N = 1` per step)** such as adaptive ODE/DAE integrators, serial event-driven molecular dynamics (EDMD), robotics inverse kinematics, and trajectory tracking.

All warm-start state lives strictly in the caller-owned `QuarticFactorHint<ntype>`, storing the unscaled real quadratic factors $(x^2 + a_q x + b_q)(x^2 + c_q x + d_q)$:

- `evaluate_hint_residual(a, b, c, d, hint)` (~6.4–7.4 ns): cheap O(1) residual check against the current quartic.
- `solve_monic_warm(a, b, c, d, roots, hint)` / `solve_monic_real_warm(...)`: warm-starts via Newton–Raphson on the quadratic factors, updating `hint` on hit and falling back transparently to cold `solve_monic` on miss (updating `hint` from the cold factorization).
- `try_solve_monic_warm(a, b, c, d, roots, hint)` / `try_solve_monic_real_warm(...)`: non-fallback primitives that leave `roots` and `hint` bit-for-bit untouched on miss (`false` / `-1`), enabling custom miss handling or hybrid batching.
- `quartic_warm<ntype, cmplx>`: thin stateless wrapper class caching solver constants once for multiprecision types (`float`, `double`, `long double`, MPFR).

> **Note on vectorized warm-start batching:** `quartic_warm.hpp` targets scalar continuation loops (`N = 1`). For coupled ensembles (`N >= 4`) where coefficients evolve slowly across steps, use the native 4-wide AVX2+FMA vectorized SoA warm-start batch solver in [`quartic_batch_warm.hpp`](#26-vectorized-warm-start-simd-batch-quartic_batch_warmhpp) (with optional OpenMP via `quartic_batch_omp.hpp`).

```cpp
#include "quartic_warm.hpp"
#include "quartic_batch.hpp"
#include <complex>
#include <vector>

// 1. Scalar continuation loop (N = 1 per step)
void continuation_example() {
  QuarticFactorHint<double> hint; // starts invalid -> cold solve populates hint
  std::complex<double> roots[4];

  for (int step = 0; step < 1000; ++step) {
    const double eps = 1e-6 * static_cast<double>(step);
    const double a = -10.0 + eps;
    const double b = 35.0 - 0.5 * eps;
    const double c = -50.0 + 0.25 * eps;
    const double d = 24.0 + eps;

    bool hit = solve_monic_warm(a, b, c, d, roots, hint);
    (void)hit; // true after step 0; hint is updated in-place on both hit & miss
  }
}

// 2. Hybrid O7 + O8 miss-batching pipeline
void hybrid_warm_batch_example(std::size_t N,
                               const double* a, const double* b,
                               const double* c, const double* d,
                               std::vector<QuarticFactorHint<double>>& hints,
                               std::vector<std::complex<double>>& out_roots) {
  std::vector<std::size_t> miss_idx;
  std::vector<double> ma, mb, mc, md;
  std::complex<double> r[4];

  for (std::size_t i = 0; i < N; ++i) {
    if (try_solve_monic_warm(a[i], b[i], c[i], d[i], r, hints[i])) {
      for (int k = 0; k < 4; ++k) out_roots[4 * i + k] = r[k];
    } else {
      miss_idx.push_back(i);
      ma.push_back(a[i]); mb.push_back(b[i]); mc.push_back(c[i]); md.push_back(d[i]);
    }
  }

  const std::size_t M = miss_idx.size();
  if (M > 0) {
    std::vector<double> re0(M), re1(M), re2(M), re3(M);
    std::vector<double> im0(M), im1(M), im2(M), im3(M);
    solve_batch_double(M, ma.data(), mb.data(), mc.data(), md.data(),
                       re0.data(), re1.data(), re2.data(), re3.data(),
                       im0.data(), im1.data(), im2.data(), im3.data());
    for (std::size_t j = 0; j < M; ++j) {
      const std::size_t i = miss_idx[j];
      out_roots[4 * i + 0] = {re0[j], im0[j]};
      out_roots[4 * i + 1] = {re1[j], im1[j]};
      out_roots[4 * i + 2] = {re2[j], im2[j]};
      out_roots[4 * i + 3] = {re3[j], im3[j]};
      // Optionally invalidate or refresh hints[i] on next step
      hints[i].valid = false;
    }
  }
}
```

### 2.5 CPU SIMD Batch (`quartic_batch.hpp`)

`quartic_batch.hpp` operates on Structure-of-Arrays (SoA) buffers for arbitrary `N` (including unaligned pointers and tails). When compiled with `-march=native` (or `-mavx2`), it executes 4-wide FP64 or 8-wide FP32 AVX2(+FMA) vectorized kernels with automatic per-lane scalar fallback for ill-conditioned or overflow-risk lanes (<0.75% fallback on FP64, <2.8% on FP32, 0 non-finite roots). Without AVX2, it transparently falls back to the portable scalar solver.

```cpp
#include "quartic_batch.hpp"
#include <vector>

void simd_batch_examples(std::size_t N) {
  std::vector<double> a(N, -10.0), b(N, 35.0), c(N, -50.0), d(N, 24.0);

  // 1. FP64 complex roots (4-wide AVX2+FMA)
  std::vector<double> re0(N), re1(N), re2(N), re3(N);
  std::vector<double> im0(N), im1(N), im2(N), im3(N);
  solve_batch_double(N, a.data(), b.data(), c.data(), d.data(),
                     re0.data(), re1.data(), re2.data(), re3.data(),
                     im0.data(), im1.data(), im2.data(), im3.data());

  // 2. FP64 real roots only (4-wide AVX2+FMA)
  std::vector<double> r0(N), r1(N), r2(N), r3(N);
  std::vector<int> nreal(N);
  solve_batch_real_double(N, a.data(), b.data(), c.data(), d.data(),
                          r0.data(), r1.data(), r2.data(), r3.data(), nreal.data());

  // 3. FP32 complex roots (8-wide AVX2+FMA)
  std::vector<float> fa(N, -10.0f), fb(N, 35.0f), fc(N, -50.0f), fd(N, 24.0f);
  std::vector<float> fre0(N), fre1(N), fre2(N), fre3(N);
  std::vector<float> fim0(N), fim1(N), fim2(N), fim3(N);
  solve_batch_float(N, fa.data(), fb.data(), fc.data(), fd.data(),
                    fre0.data(), fre1.data(), fre2.data(), fre3.data(),
                    fim0.data(), fim1.data(), fim2.data(), fim3.data());
}
```

### 2.6 Vectorized Warm-Start SIMD Batch (`quartic_batch_warm.hpp`)

`quartic_batch_warm.hpp` combines caller-owned SoA real quadratic-factor hints (`QuarticBatchWarmHintsDouble`: `aq, bq, cq, dq, valid`) with 4-wide AVX2+FMA batched Newton–Raphson refinement and a zero-heap-allocation 64-lane SIMD miss-tile fallback to `solve_batch_double`:

- `solve_batch_warm_double[_omp]`: refines valid hints in 4-wide AVX2+FMA, transparently solves cold/missed lanes via SIMD `solve_batch_double`, updates `hints` in-place, and returns the total warm-hit count.
- `try_solve_batch_warm_double[_omp]`: non-fallback primitive writing a `uint8_t hit_mask[N]` while leaving missed root lanes and hints bit-for-bit untouched.
- **Cache-resident sweet spot vs DRAM bandwidth**: At cache-resident sizes (`N <= 10^5`, e.g. `N = 1,024` or `N = 100k`), warm-start batching delivers **1.9–2.8×** over cold `solve_batch_double` on 1T and **1.7×** on 12T (`3.06 ns/q`). At very large `N >= 1M` on 12 threads, streaming the 4 extra hint arrays (`aq, bq, cq, dq`) plus `valid` becomes DRAM-bandwidth bound (`6.89 ns/q` warm vs `6.35 ns/q` cold at `N = 1M` 12T), while still yielding **2.55×** speedup on 1 thread.

```cpp
#include "quartic_batch_omp.hpp"
#include <cstdint>
#include <vector>

void warm_batch_example(std::size_t N) {
  std::vector<double> a(N, -10.0), b(N, 35.0), c(N, -50.0), d(N, 24.0);
  std::vector<double> re0(N), re1(N), re2(N), re3(N);
  std::vector<double> im0(N), im1(N), im2(N), im3(N);

  // Caller-owned SoA hints (valid = 0 -> cold first step populates hints)
  std::vector<double> aq(N, 0.0), bq(N, 0.0), cq(N, 0.0), dq(N, 0.0);
  std::vector<std::uint8_t> valid(N, 0);
  QuarticBatchWarmHintsDouble hints{aq.data(), bq.data(), cq.data(), dq.data(), valid.data()};

  // Step 0 (cold): returns 0 warm hits and populates hints in-place
  std::size_t hits0 = solve_batch_warm_double_omp(
      N, a.data(), b.data(), c.data(), d.data(),
      re0.data(), re1.data(), re2.data(), re3.data(),
      im0.data(), im1.data(), im2.data(), im3.data(), hints);
  (void)hits0;

  // Step 1 (small perturbation): ~100% warm hits via 4-wide AVX2+FMA NR
  for (std::size_t i = 0; i < N; ++i) a[i] += 1e-6;
  std::size_t hits1 = solve_batch_warm_double_omp(
      N, a.data(), b.data(), c.data(), d.data(),
      re0.data(), re1.data(), re2.data(), re3.data(),
      im0.data(), im1.data(), im2.data(), im3.data(), hints);
  (void)hits1;
}
```

### 2.7 Complex-Coefficient SIMD Batch (`quartic_batch_cmplx.hpp`)

`quartic_batch_cmplx.hpp` provides a 4-wide AVX2+FMA SoA complex-coefficient batch solver (`solve_batch_cmplx_double`, plus `solve_batch_cmplx_double_omp` in `quartic_batch_omp.hpp`) with selective per-lane scalar fallback (<0.04% fallback, 0 non-finite roots) and portable non-AVX2 / non-FMA fallbacks.

```cpp
#include "quartic_batch_omp.hpp"
#include <vector>

void cmplx_batch_example(std::size_t N) {
  std::vector<double> ar(N, -2.0), ai(N, -1.0), br(N, 1.0), bi(N, 2.0);
  std::vector<double> cr(N, -1.0), ci(N, 0.5), dr(N, 0.25), di(N, -0.75);
  std::vector<double> re0(N), re1(N), re2(N), re3(N);
  std::vector<double> im0(N), im1(N), im2(N), im3(N);

  // Default min_chunk = 2048; bit-for-bit identical to solve_batch_cmplx_double
  solve_batch_cmplx_double_omp(
      N, ar.data(), ai.data(), br.data(), bi.data(),
      cr.data(), ci.data(), dr.data(), di.data(),
      re0.data(), re1.data(), re2.data(), re3.data(),
      im0.data(), im1.data(), im2.data(), im3.data());
}
```

### 2.8 Opt-In OpenMP Multi-Core Batch (`quartic_batch_omp.hpp`)

Include `quartic_batch_omp.hpp` and compile with `-fopenmp` (alongside `-O3 -march=native`) to parallelize large SoA batches across CPU cores with SIMD-aligned static chunk partitioning (`8`-aligned for cold/complex batches; `4`-aligned with `reduction(+:total_hits)` for warm batches). Without `-fopenmp`, all `_omp` wrappers compile cleanly and forward directly to the single-threaded batch kernels with zero overhead.

```cpp
#include "quartic_batch_omp.hpp"
#include <vector>

void omp_batch_example(std::size_t N) {
  std::vector<double> a(N, -10.0), b(N, 35.0), c(N, -50.0), d(N, 24.0);
  std::vector<double> re0(N), re1(N), re2(N), re3(N);
  std::vector<double> im0(N), im1(N), im2(N), im3(N);

  // Default min_chunk = 4096 (double/warm) / 8192 (float) / 2048 (cmplx)
  solve_batch_double_omp(N, a.data(), b.data(), c.data(), d.data(),
                         re0.data(), re1.data(), re2.data(), re3.data(),
                         im0.data(), im1.data(), im2.data(), im3.data());
}
```

### 2.9 Python / NumPy Zero-Copy Bindings (`python/quarticpp/`)

Build the standalone shared library with `make python_lib` (or `python python/build_lib.py --portable --no-openmp`; see [`python/README.md`](../python/README.md) for full API docs). Zero dependencies beyond NumPy and Python's standard library.

```python
import numpy as np
import quarticpp

caps = quarticpp.capabilities()  # avx2, fma, openmp, has_cmplx_batch, has_warm_batch

# 1. Real-coefficient monic batch (FP64 or FP32; pass out_re/out_im for 0-copy SoA)
a = np.array([-10.0, 0.0], dtype=np.float64)
b = np.array([35.0, -5.0], dtype=np.float64)
c = np.array([-50.0, 0.0], dtype=np.float64)
d = np.array([24.0, 4.0], dtype=np.float64)
roots = quarticpp.solve_batch(a, b, c, d, omp=True)         # (N, 4) complex128
real_roots, nreal = quarticpp.solve_batch_real(a, b, c, d)  # (N, 4) float64, (N,) int32

# 2. Complex-coefficient batch (#3)
ac = a.astype(np.complex128) + 0.1j
roots_c = quarticpp.solve_batch_cmplx(ac, b.astype(np.complex128), c.astype(np.complex128), d.astype(np.complex128))

# 3. Vectorized warm-start batch (#4)
hints = quarticpp.WarmHints.empty(len(a))
_, hits0 = quarticpp.solve_batch_warm(a, b, c, d, hints)         # cold -> populates hints
roots_w, hits1 = quarticpp.solve_batch_warm(a + 1e-6, b, c, d, hints)  # warm hits!
```

---

## 3. Authoritative Benchmark Summary

All measurements below were collected sequentially with zero background contention using GCC 13.1 (`x86_64`, AVX2+FMA, 12 OpenMP threads). For end-to-end context, the original `origin/master` / PR #3 scalar baselines were **195–236 ns/q** (real) and **1,939–2,035 ns/q** (complex).

### 3.1 Scalar Complex (M2) & Scalar Real Regression Check (ABBA 10 × 500k)

| Workload | Flags | Base `S7` (`2ae46b2`) | Current (`a30ba96`) | Speedup / Delta |
|---|---|---:|---:|---:|
| Complex monic (`quartic<double>`) | `-O3` | 1,348.93 ± 9.88 ns | **498.55 ± 4.97 ns** | **2.71×** (-63.04%) |
| Complex monic (`quartic<double>`) | `-O3 -march=native` | 1,294.60 ± 9.56 ns | **483.29 ± 4.22 ns** | **2.68×** (-62.67%) |
| Real Sample B (`solve_monic`) | `-O3` | 138.08 ± 0.39 ns | **137.09 ± 0.37 ns** | -0.71% (no regression) |
| Real Sample B (`solve_monic`) | `-O3 -march=native` | 139.03 ± 1.40 ns | **139.36 ± 1.50 ns** | +0.24% (no regression) |

### 3.2 CPU SIMD Batch & OpenMP Scaling (M3, `-O3 -march=native -fopenmp`, 10 × 1M quartics)

| Kernel | Sample | Scalar (ns/q) | Batch 1T (ns/q, vs scalar) | OMP 1T (ns/q) | OMP 12T (ns/q, vs 1T / vs scalar) | Fallback % |
|---|---|---:|---:|---:|---:|---:|
| `solve_batch_double` | A | 133.62 | **40.28** (3.32×) | 40.66 | **5.89** (6.84× / **22.68×**) | 0.26% |
| `solve_batch_double` | B | 150.27 | **41.83** (3.59×) | 42.10 | **5.70** (7.34× / **26.37×**) | 0.11% |
| `solve_batch_double` | C | 139.34 | **40.62** (3.43×) | 40.97 | **5.67** (7.16× / **24.56×**) | 0.10% |
| `solve_batch_double` | F | 153.42 | **45.89** (3.34×) | 46.12 | **6.10** (7.53× / **25.16×**) | 0.71% |
| `solve_batch_real_double` | A | 125.69 | **39.05** (3.22×) | 39.79 | **5.42** (7.21× / **23.20×**) | 0.27% |
| `solve_batch_real_double` | B | 141.90 | **40.51** (3.50×) | 40.67 | **5.21** (7.77× / **27.22×**) | 0.11% |
| `solve_batch_real_double` | C | 89.01 | **33.41** (2.66×) | 33.77 | **3.93** (8.51× / **22.67×**) | 0.10% |
| `solve_batch_real_double` | F | 131.77 | **44.28** (2.98×) | 44.65 | **5.31** (8.33× / **24.80×**) | 0.71% |
| `solve_batch_float` (8-wide) | A | 224.99 | **26.82** (8.39× f32 / 1.50× f64) | 26.60 | **3.73** (7.20× / **60.38×**) | 2.69% |
| `solve_batch_float` (8-wide) | B | 158.29 | **25.81** (6.13× f32 / 1.62× f64) | 25.31 | **3.52** (7.33× / **44.97×**) | 2.75% |
| `solve_batch_float` (8-wide) | C | 232.24 | **24.47** (9.49× f32 / 1.66× f64) | 24.11 | **3.42** (7.16× / **67.97×**) | 1.08% |
| `solve_batch_float` (8-wide) | F | 193.37 | **27.05** (7.15× f32 / 1.70× f64) | 26.66 | **3.63** (7.46× / **53.33×**) | 2.03% |

### 3.3 Scalar Warm-Start Perturbation Sweep (M4, interleaved 7 × 200k vs cold `solve_monic`)

#### `-O3` (Portable)

| Sample | $\delta=10^{-8}$ | $\delta=10^{-6}$ | $\delta=10^{-4}$ | $\delta=10^{-2}$ | $\delta=10^{-1}$ | Cold Miss Overhead | Stale Miss Overhead | `eval_res` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **A** | 69.30 ns (1.85×, 99.91%) | 80.95 ns (1.62×, 99.48%) | 87.08 ns (1.49×, 97.14%) | 108.66 ns (1.24×, 86.32%) | 137.51 ns (1.04×, 57.62%) | +0.91 ns (+0.71%) | +8.52 ns (+6.65%) | 7.42 ns |
| **B** | 70.60 ns (2.05×, 99.97%) | 78.82 ns (1.84×, 99.78%) | 87.13 ns (1.70×, 98.57%) | 107.62 ns (1.39×, 91.47%) | 135.65 ns (1.10×, 62.42%) | +0.99 ns (+0.68%) | +8.65 ns (+5.99%) | 7.09 ns |
| **C** | 66.90 ns (2.04×, 99.99%) | 75.32 ns (1.82×, 99.93%) | 82.03 ns (1.67×, 99.38%) | 100.99 ns (1.37×, 92.83%) | 131.19 ns (1.07×, 61.68%) | -0.06 ns (-0.04%) | +8.51 ns (+6.20%) | 6.93 ns |
| **F** | 64.49 ns (2.26×, 100.00%) | 77.07 ns (1.88×, 99.98%) | 77.39 ns (1.87×, 100.00%) | 90.32 ns (1.61×, 99.96%) | 115.68 ns (1.26×, 78.94%) | +1.92 ns (+1.31%) | +8.04 ns (+5.51%) | 7.02 ns |

#### `-O3 -march=native` (Hardware FMA)

| Sample | $\delta=10^{-8}$ | $\delta=10^{-6}$ | $\delta=10^{-4}$ | $\delta=10^{-2}$ | $\delta=10^{-1}$ | Cold Miss Overhead | Stale Miss Overhead | `eval_res` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **A** | 70.97 ns (1.81×, 99.92%) | 75.78 ns (1.66×, 99.48%) | 86.08 ns (1.48×, 97.14%) | 106.33 ns (1.25×, 86.32%) | 134.78 ns (1.03×, 57.63%) | -0.09 ns (-0.07%) | +8.82 ns (+7.04%) | 6.60 ns |
| **B** | 71.64 ns (2.00×, 99.97%) | 76.38 ns (1.88×, 99.78%) | 87.82 ns (1.71×, 98.57%) | 102.61 ns (1.42×, 91.47%) | 132.63 ns (1.10×, 62.42%) | +0.08 ns (+0.06%) | +9.68 ns (+6.75%) | 6.75 ns |
| **C** | 71.63 ns (1.85×, 99.99%) | 74.73 ns (1.77×, 99.93%) | 84.08 ns (1.58×, 99.38%) | 98.94 ns (1.35×, 92.83%) | 128.48 ns (1.08×, 61.68%) | +0.67 ns (+0.51%) | +8.91 ns (+6.78%) | 6.64 ns |
| **F** | 58.37 ns (2.46×, 100.00%) | 70.28 ns (2.03×, 99.99%) | 70.36 ns (2.04×, 100.00%) | 82.53 ns (1.73×, 99.96%) | 110.77 ns (1.29×, 78.93%) | +0.03 ns (+0.02%) | +8.68 ns (+6.08%) | 6.40 ns |

### 3.4 Complex-Coefficient SIMD Batch & OpenMP (`#3`, `-O3 -march=native -fopenmp`, 12T)

| Sample | `N=4..1024` 1T (vs scalar) | `N=500k` M2 Scalar | `N=500k` AVX2 1T | `N=500k` OMP 12T | `N=500k` Fallback |
|---|---|---:|---:|---:|---:|
| **C1** (unit) | 102.65–114.39 ns/q (3.43–3.66×) | 484.93 ns/q | **110.01 ns/q** (4.41×) | **14.41 ns/q** (7.63× vs 1T / **33.65×** vs sc) | 0.003% |
| **C2** (wide $10^6$) | 92.05–102.15 ns/q (3.53–3.69×) | 486.55 ns/q | **110.67 ns/q** (4.40×) | **14.11 ns/q** (7.84× vs 1T / **34.48×** vs sc) | 0.002% |
| **C3** (rand coeffs) | 102.77–123.38 ns/q (2.98–3.61×) | 487.77 ns/q | **108.27 ns/q** (4.50×) | **14.03 ns/q** (7.72× vs 1T / **34.78×** vs sc) | 0.037% |

### 3.5 Vectorized Warm-Start SIMD Batch & OpenMP (`#4`, `-O3 -march=native -fopenmp`, Samples A/B/C/F)

| Batch Size | $\delta = 10^{-8}$ | $\delta = 10^{-6}$ | $\delta = 10^{-4}$ | $\delta = 10^{-2}$ | $\delta = 10^{-1}$ | Cold-Miss Overhead |
|---|---|---|---|---|---|---|
| **`N = 1,024` (1T)** | **16.16–16.84 ns/q** (2.13–2.44× vs O8, 100% hit) | **18.04–19.72 ns/q** (1.94–2.07× vs O8, 99.8–100% hit) | **19.83–21.94 ns/q** (1.62–1.98× vs O8, 97.8–100% hit) | 21.83–32.14 ns/q (1.12–1.83× vs O8, 87.1–100% hit) | 37.84–50.51 ns/q (0.74–1.01× vs O8, 60.4–78.1% hit) | +1.90 to +3.07 ns (+5.0–8.8%) |
| **`N = 200k` (1T)** | **20.66–22.17 ns/q** (1.87–2.26× vs O8, 99.9–100% hit) | **22.70–23.86 ns/q** (1.74–2.00× vs O8, 99.5–100% hit) | **23.69–29.22 ns/q** (1.44–1.98× vs O8, 97.1–100% hit) | 26.76–47.78 ns/q (0.90–1.76× vs O8, 86.3–100% hit) | 53.77–73.10 ns/q (0.60–0.87× vs O8, 57.6–78.9% hit) | +3.08 to +4.15 ns (+6.7–10.1%) |
| **`N = 200k` (12T OMP)** | **5.16–6.03 ns/q** (3.68–4.00× vs 1T) | **5.70–6.29 ns/q** (3.61–4.06× vs 1T) | **5.99–6.50 ns/q** (3.96–4.50× vs 1T) | **6.19–7.42 ns/q** (4.32–6.44× vs 1T) | **8.39–10.06 ns/q** (6.41–7.71× vs 1T) | — |

### 3.6 Python / NumPy Zero-Copy Bindings (`#6`, `bench_vs_numpy.py`, AVX2+FMA, 12T)

| Method | `N = 100k` Time | `N = 100k` ns/q | Speedup vs `np.roots` | `N = 1M` Time | `N = 1M` ns/q |
|---|---:|---:|---:|---:|---:|
| `np.roots` real (Python loop) | 3,288.01 ms | 32,880.07 | 1.0× | — | — |
| `solve_batch` FP64 (1T / 12T AoS) | 5.850 / 2.355 ms | 58.50 / 23.55 | 562.1× / 1,396.3× | 69.113 / 30.192 ms | 69.11 / 30.19 |
| `solve_batch` FP64 (1T / 12T 0-copy SoA) | 4.170 / 0.515 ms | 41.70 / **5.15** | 788.5× / **6,380.8×** | 41.814 / 6.352 ms | 41.81 / **6.35** |
| `solve_batch_real` FP64 (1T / 12T SoA) | 4.037 / 0.546 ms | 40.37 / **5.46** | 814.5× / **6,023.1×** | 40.544 / 5.457 ms | 40.54 / **5.46** |
| `solve_batch` FP32 8-wide (1T / 12T SoA) | 2.473 / 0.345 ms | 24.73 / **3.45** | 1,329.5× / **9,519.4×** | 25.140 / 3.140 ms | 25.14 / **3.14** |
| `solve_batch_warm` $10^{-6}$ (99.8% hit, 1T / 12T SoA) | 1.512 / 0.306 ms | 15.12 / **3.06** | 2,175.3× / **10,745.1×** | 16.381 / 6.893 ms | 16.38 / 6.89 |
| `np.roots` complex (Python loop) | 2,990.75 ms | 29,907.46 | 1.0× | — | — |
| `solve_batch_cmplx` `#3` (1T / 12T 0-copy SoA) | 10.901 / 1.996 ms | 109.01 / **19.96** | 274.3× / **1,498.6×** | 114.701 / 32.071 ms | 114.70 / **32.07** |

---

## 4. Verification & Code Coverage

- **C++ test suite**: `make test` runs **80/80 tests (1,487,353 checks)** across 11 binaries (`test_quartic_real`, `test_quartic_cmplx`, `test_pvector`, `test_fast_math_kernels`, `test_quartic_batch[_omp]`, `test_quartic_batch_cmplx[_omp]`, `test_quartic_batch_warm[_omp]`, `test_quartic_warm`); `make test_fastmath` adds **14/14 tests (23,622 checks)**; `make test_omp` validates all 3 OpenMP binaries (**21/21 tests, 689,247 checks**).
- **Python test suite**: `make python_test` runs **43/43 pytest cases** (covering all 24 Table 1 cases, complex batch, warm-start batch, untouched miss sentinels, zero-copy SoA identity, OMP parity, differential vs `np.roots`, and stripped-`PATH` standalone DLL import) on both native+OpenMP and `--portable --no-openmp` builds.
- **Compiler hygiene**: 0 warnings under `-Wall -Wextra -Werror` across `-O3`, `-O3 -march=native`, `-O3 -mavx2 -mno-fma`, `-O3 -march=native -fopenmp`, `-O0`, and `-O3 -DFAST_MATH`, plus strict `-std=c11 -Wall -Wextra -Werror -pedantic` on `python/quarticpp_capi.h`.
- **Unique-line merged `gcov` coverage** (all 7 C++ headers via `gcov --json-format --stdout`):

| Header | `make coverage` (13 TUs) | `+ -mavx2 -mno-fma` (16 TUs) |
|---|---:|---:|
| `quartic.hpp` | 1,724 / 1,795 (**96.04%**) | 1,724 / 1,795 (**96.04%**) |
| `pvector.hpp` | 291 / 294 (**98.98%**) | 291 / 294 (**98.98%**) |
| `quartic_batch.hpp` | 1,053 / 1,062 (**99.15%**) | 1,059 / 1,068 (**99.16%**) |
| `quartic_batch_cmplx.hpp` | 575 / 575 (**100.00%**) | 580 / 580 (**100.00%**) |
| `quartic_batch_warm.hpp` | 529 / 529 (**100.00%**) | 533 / 533 (**100.00%**) |
| `quartic_batch_omp.hpp` | 144 / 145 (**99.31%**) | 144 / 145 (**99.31%**) |
| `quartic_warm.hpp` | 365 / 369 (**98.92%**) | 365 / 369 (**98.92%**) |
| **TOTAL (7 headers)** | **4,681 / 4,769 (98.15%)** | **4,696 / 4,784 (98.16%)** |

---

## 5. Future Extensions

With complex SIMD batching (`quartic_batch_cmplx.hpp`), vectorized warm-start batching (`quartic_batch_warm.hpp`), and zero-copy Python/NumPy bindings (`python/quarticpp/`) now implemented, the remaining extensions intentionally deferred out of scope fit cleanly onto the existing architecture:

1. **CUDA GPU Batching (`quartic_cuda.cuh`)**: Device-callable Algorithm 1010 kernels with warp-level SoA batching and host/device fallback parity against the M1 shared contracts.
2. **Additional SIMD Backends (AVX-512 / ARM NEON / SVE)**: Factoring the AVX2 vector primitives behind a thin SIMD traits layer (`Vec4d`/`Vec8d`/`Vec8f`/`Vec16f`) for 8-wide FP64 on AVX-512 and 2-wide FP64 / 4-wide FP32 on ARM64 NEON.
3. **CI / CMake Packaging**: Automated cross-platform CI matrix (Linux/macOS/Windows) and optional `CMakeLists.txt` / `pip` packaging.
