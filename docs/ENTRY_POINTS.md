# quarticpp Entry-Point Adoption Guide

`quarticpp` is a header-only C++17 quartic polynomial solver implementing Algorithm 1010 (Orellana & De Michele, *ACM Trans. Math. Softw.* **46**, 20:1–20:28, 2020) with accuracy-preserving fast paths for scalar, complex, continuation/warm-start, SIMD batch, and multi-core OpenMP workloads.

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
| **Multi-core CPU batch** (large `N`, opt-in OpenMP) | `quartic_batch_omp.hpp` | `solve_batch_double_omp`, `solve_batch_real_double_omp`, `solve_batch_float_omp` | `-O3 -std=c++17 -march=native -fopenmp` | ~3.4–6.1 ns/q (12T AVX2+FMA, 23–68× vs scalar) |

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

> **Note on batching & future vectorization:** `quartic_warm.hpp` provides the scalar continuation loop (`N = 1`). The exact same caller-owned quadratic factor-hint representation extends naturally to vectorized SoA warm-start batching (`aq[i], bq[i], cq[i], dq[i], valid[i]`). Today, you can immediately build a **hybrid O7 + O8 miss-batching pipeline** by filtering warm hits with `try_solve_monic_warm` and dispatching compacted misses to `solve_batch_double`.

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

### 2.6 Opt-In OpenMP Multi-Core Batch (`quartic_batch_omp.hpp`)

Include `quartic_batch_omp.hpp` and compile with `-fopenmp` (alongside `-O3 -march=native`) to parallelize large SoA batches across CPU cores with SIMD-aligned chunk partitioning (8-aligned chunks, bit-for-bit identical to single-threaded batch calls). Without `-fopenmp`, the `_omp` wrappers compile cleanly and forward directly to the single-threaded batch kernels with zero overhead.

```cpp
#include "quartic_batch_omp.hpp"
#include <vector>

void omp_batch_example(std::size_t N) {
  std::vector<double> a(N, -10.0), b(N, 35.0), c(N, -50.0), d(N, 24.0);
  std::vector<double> re0(N), re1(N), re2(N), re3(N);
  std::vector<double> im0(N), im1(N), im2(N), im3(N);

  // Default min_chunk = 4096 (double) / 8192 (float); 1T overhead is 1.00x
  solve_batch_double_omp(N, a.data(), b.data(), c.data(), d.data(),
                         re0.data(), re1.data(), re2.data(), re3.data(),
                         im0.data(), im1.data(), im2.data(), im3.data());
}
```

---

## 3. Authoritative Benchmark Summary

All measurements below were collected sequentially with zero background contention using GCC 13.1 (`x86_64`, AVX2+FMA, 12 OpenMP threads) on branch `feat/entry-points-and-contracts` (commit `a30ba96`). For end-to-end context, the original `origin/master` / PR #3 scalar baselines were **195–236 ns/q** (real) and **1,939–2,035 ns/q** (complex).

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

---

## 4. Verification & Code Coverage

- **Test suite**: `make test` + `make test_fastmath` runs **68/68 tests (667,937 checks)** across shared ACM TOMS Table 1, edge-case, differential, real-only, FP32, complex 1M-root, and 6M-root stability contracts (`tests/test_datasets.hpp`, `tests/test_contracts.hpp`).
- **Compiler hygiene**: 0 warnings under `-Wall -Wextra -Werror` across `-O3`, `-O3 -march=native`, `-O3 -mavx2 -mno-fma`, `-O3 -march=native -fopenmp`, `-O0`, and `-O3 -DFAST_MATH`.
- **Unique-line merged `gcov` coverage** (across portable + native FMA + AVX2 + OpenMP builds):

| Header | `make coverage` (9 TUs) | Full Union (13 TUs) |
|---|---:|---:|
| `quartic.hpp` | 1,724 / 1,795 (**96.04%**) | 1,725 / 1,795 (**96.10%**) |
| `pvector.hpp` | 291 / 294 (**98.98%**) | 291 / 294 (**98.98%**) |
| `quartic_batch.hpp` | 1,053 / 1,062 (**99.15%**) | 1,059 / 1,068 (**99.16%**) |
| `quartic_batch_omp.hpp` | 56 / 56 (**100.00%**) | 56 / 56 (**100.00%**) |
| `quartic_warm.hpp` | 365 / 369 (**98.92%**) | 368 / 369 (**99.73%**) |

---

## 5. Future Extensions

The following extensions are intentionally deferred out of scope for the current release and fit cleanly onto the existing architecture:

1. **CUDA GPU Batching (`quartic_cuda.cuh`)**: Device-callable Algorithm 1010 kernels with warp-level SoA batching and host/device fallback parity against the M1 shared contracts.
2. **Additional SIMD Backends (AVX-512 / ARM NEON / SVE)**: Factoring the AVX2 vector primitives in `quartic_batch.hpp` behind a thin SIMD traits layer (`Vec4d`/`Vec8d`/`Vec8f`/`Vec16f`) for 8-wide FP64 on AVX-512 and 2-wide FP64 / 4-wide FP32 on ARM64 NEON.
3. **Vectorized SoA Warm-Start Batching**: Extending `QuarticFactorHint<ntype>` to SoA hint arrays (`aq[i], bq[i], cq[i], dq[i], valid[i]`) for SIMD-vectorized continuation sweeps over coupled ensembles.
