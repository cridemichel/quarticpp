#include "test_contracts.hpp"
#include "../quartic_batch_omp.hpp"

#include <chrono>
#include <cmath>
#include <cstring>
#include <iomanip>
#include <random>
#include <vector>

using cd = std::complex<double>;
using cf = std::complex<float>;
using cld = std::complex<long double>;

namespace {

struct BatchBuffers {
  std::vector<double> a, b, c, d;
  std::vector<double> re[4], im[4];

  explicit BatchBuffers(std::size_t n) : a(n), b(n), c(n), d(n) {
    for (int k = 0; k < 4; ++k) {
      re[k].assign(n, 0.0);
      im[k].assign(n, 0.0);
    }
  }

  void set_poly(std::size_t idx, double av, double bv, double cv, double dv) {
    a[idx] = av;
    b[idx] = bv;
    c[idx] = cv;
    d[idx] = dv;
  }

  pvector<cd, 4> get_roots(std::size_t idx) const {
    pvector<cd, 4> r;
    for (int k = 0; k < 4; ++k) {
      r.v[k] = cd(re[k][idx], im[k][idx]);
    }
    return r;
  }

  void solve() {
    solve_batch_double(a.size(), a.data(), b.data(), c.data(), d.data(),
                       re[0].data(), re[1].data(), re[2].data(), re[3].data(),
                       im[0].data(), im[1].data(), im[2].data(), im[3].data());
  }

  void solve_ptr_overload() {
    double* re_ptrs[4] = {re[0].data(), re[1].data(), re[2].data(), re[3].data()};
    double* im_ptrs[4] = {im[0].data(), im[1].data(), im[2].data(), im[3].data()};
    solve_batch_double(a.size(), a.data(), b.data(), c.data(), d.data(), re_ptrs, im_ptrs);
  }

  std::size_t solve_with_stats() {
    std::size_t fb = 0;
    oqs_batch_detail::solve_batch_double_impl<true>(
        a.size(), a.data(), b.data(), c.data(), d.data(),
        re[0].data(), re[1].data(), re[2].data(), re[3].data(),
        im[0].data(), im[1].data(), im[2].data(), im[3].data(), &fb);
    return fb;
  }
};

struct BatchRealBuffers {
  std::vector<double> a, b, c, d;
  std::vector<double> r[4];
  std::vector<int> nreal;

  explicit BatchRealBuffers(std::size_t n) : a(n), b(n), c(n), d(n), nreal(n, -1) {
    for (int k = 0; k < 4; ++k) {
      r[k].assign(n, -999.0);
    }
  }

  void set_poly(std::size_t idx, double av, double bv, double cv, double dv) {
    a[idx] = av;
    b[idx] = bv;
    c[idx] = cv;
    d[idx] = dv;
  }

  void solve() {
    solve_batch_real_double(a.size(), a.data(), b.data(), c.data(), d.data(),
                            r[0].data(), r[1].data(), r[2].data(), r[3].data(),
                            nreal.data());
  }

  void solve_ptr_overload() {
    double* r_ptrs[4] = {r[0].data(), r[1].data(), r[2].data(), r[3].data()};
    solve_batch_real_double(a.size(), a.data(), b.data(), c.data(), d.data(),
                            r_ptrs, nreal.data());
  }

  std::size_t solve_with_stats() {
    std::size_t fb = 0;
    oqs_batch_detail::solve_batch_real_double_impl<true>(
        a.size(), a.data(), b.data(), c.data(), d.data(),
        r[0].data(), r[1].data(), r[2].data(), r[3].data(),
        nreal.data(), &fb);
    return fb;
  }
};

struct BatchFloatBuffers {
  std::vector<float> a, b, c, d;
  std::vector<float> re[4], im[4];

  explicit BatchFloatBuffers(std::size_t n) : a(n), b(n), c(n), d(n) {
    for (int k = 0; k < 4; ++k) {
      re[k].assign(n, 0.0f);
      im[k].assign(n, 0.0f);
    }
  }

  void set_poly(std::size_t idx, float av, float bv, float cv, float dv) {
    a[idx] = av;
    b[idx] = bv;
    c[idx] = cv;
    d[idx] = dv;
  }

  pvector<cf, 4> get_roots(std::size_t idx) const {
    pvector<cf, 4> r;
    for (int k = 0; k < 4; ++k) {
      r.v[k] = cf(re[k][idx], im[k][idx]);
    }
    return r;
  }

  void solve() {
    solve_batch_float(a.size(), a.data(), b.data(), c.data(), d.data(),
                      re[0].data(), re[1].data(), re[2].data(), re[3].data(),
                      im[0].data(), im[1].data(), im[2].data(), im[3].data());
  }

  void solve_ptr_overload() {
    float* re_ptrs[4] = {re[0].data(), re[1].data(), re[2].data(), re[3].data()};
    float* im_ptrs[4] = {im[0].data(), im[1].data(), im[2].data(), im[3].data()};
    solve_batch_float(a.size(), a.data(), b.data(), c.data(), d.data(), re_ptrs, im_ptrs);
  }

  std::size_t solve_with_stats() {
    std::size_t fb = 0;
    oqs_batch_detail::solve_batch_float_impl<true>(
        a.size(), a.data(), b.data(), c.data(), d.data(),
        re[0].data(), re[1].data(), re[2].data(), re[3].data(),
        im[0].data(), im[1].data(), im[2].data(), im[3].data(), &fb);
    return fb;
  }
};

struct BatchDoubleAdapter {
  void solve_many(std::size_t n,
                  const double* a, const double* b, const double* c, const double* d,
                  double* re0, double* re1, double* re2, double* re3,
                  double* im0, double* im1, double* im2, double* im3) const {
    solve_batch_double(n, a, b, c, d, re0, re1, re2, re3, im0, im1, im2, im3);
  }
};

struct BatchRealDoubleAdapter {
  void solve_many_real(std::size_t n,
                       const double* a, const double* b, const double* c, const double* d,
                       double* r0, double* r1, double* r2, double* r3,
                       int* nreal) const {
    solve_batch_real_double(n, a, b, c, d, r0, r1, r2, r3, nreal);
  }
};

struct BatchFloatAdapter {
  void solve_many_float(std::size_t n,
                        const float* a, const float* b, const float* c, const float* d,
                        float* re0, float* re1, float* re2, float* re3,
                        float* im0, float* im1, float* im2, float* im3) const {
    solve_batch_float(n, a, b, c, d, re0, re1, re2, re3, im0, im1, im2, im3);
  }
};

struct BatchDoubleOmpAdapter {
  std::size_t min_chunk = 64;
  void solve_many(std::size_t n,
                  const double* a, const double* b, const double* c, const double* d,
                  double* re0, double* re1, double* re2, double* re3,
                  double* im0, double* im1, double* im2, double* im3) const {
    solve_batch_double_omp(n, a, b, c, d, re0, re1, re2, re3, im0, im1, im2, im3, min_chunk);
  }
};

struct BatchRealDoubleOmpAdapter {
  std::size_t min_chunk = 64;
  void solve_many_real(std::size_t n,
                       const double* a, const double* b, const double* c, const double* d,
                       double* r0, double* r1, double* r2, double* r3,
                       int* nreal) const {
    solve_batch_real_double_omp(n, a, b, c, d, r0, r1, r2, r3, nreal, min_chunk);
  }
};

struct BatchFloatOmpAdapter {
  std::size_t min_chunk = 64;
  void solve_many_float(std::size_t n,
                        const float* a, const float* b, const float* c, const float* d,
                        float* re0, float* re1, float* re2, float* re3,
                        float* im0, float* im1, float* im2, float* im3) const {
    solve_batch_float_omp(n, a, b, c, d, re0, re1, re2, re3, im0, im1, im2, im3, min_chunk);
  }
};

void sort_small(double* arr, int m) {
  for (int p = 1; p < m; ++p) {
    double key = arr[p];
    int q = p - 1;
    while (q >= 0 && arr[q] > key) {
      arr[q + 1] = arr[q];
      --q;
    }
    arr[q + 1] = key;
  }
}

void check_real_lane_matches_scalar(double a, double b, double c, double d,
                                    const double got_slots[4], int got_nr,
                                    double tol) {
  double ref[4] = {0.0, 0.0, 0.0, 0.0};
  int ref_nr = solve_monic_real(a, b, c, d, ref);
  CHECK(got_nr >= 0 && got_nr <= 4);
  CHECK_EQ(got_nr, ref_nr);
  for (int k = got_nr; k < 4; ++k) {
    CHECK_EQ(got_slots[k], 0.0);
  }
  if (got_nr == ref_nr) {
    double got[4] = {got_slots[0], got_slots[1], got_slots[2], got_slots[3]};
    sort_small(got, got_nr);
    sort_small(ref, ref_nr);
    for (int k = 0; k < got_nr; ++k) {
      CHECK(std::isfinite(got[k]));
      double ae = std::abs(ref[k]);
      double err = (ae == 0.0) ? std::abs(got[k] - ref[k]) : std::abs(got[k] - ref[k]) / ae;
      CHECK_LE(err, tol);
    }
  }
}

}  // namespace

// ============================================================================
// 1. All 24 Table 1 Extreme Cases Packed + Mixed with Normal Lanes + Contracts
// ============================================================================
TEST_CASE("batch_table1_24_packed_and_mixed_lanes") {
  auto cases = qtest::data::build_table1_24_cases();
  CHECK_EQ(cases.size(), static_cast<std::size_t>(24));

  // Shared Table 1, edge-case, and differential oracle contracts
  BatchDoubleAdapter batch_adapter;
  qtest::contracts::run_table1_contract(batch_adapter);
  qtest::contracts::run_edge_cases_contract(batch_adapter);
  qtest::contracts::run_differential_contract(batch_adapter);

  // (a) Packed tightly into 6 SIMD vectors of 4 (compile-time constant N = 24 to guard
  //     against -Waggressive-loop-optimizations when inlined at -O3 -march=native)
  {
    constexpr std::size_t kN24 = 24;
    double a24[kN24], b24[kN24], c24[kN24], d24[kN24];
    double re24[4][kN24], im24[4][kN24];
    for (std::size_t i = 0; i < kN24; ++i) {
      a24[i] = cases[i].monic[0];
      b24[i] = cases[i].monic[1];
      c24[i] = cases[i].monic[2];
      d24[i] = cases[i].monic[3];
    }
    solve_batch_double(kN24, a24, b24, c24, d24,
                       re24[0], re24[1], re24[2], re24[3],
                       im24[0], im24[1], im24[2], im24[3]);

    for (std::size_t i = 0; i < kN24; ++i) {
      pvector<cd, 4> r;
      for (int k = 0; k < 4; ++k) r.v[k] = cd(re24[k][i], im24[k][i]);
      CHECK(qtest::all_roots_finite<double>(r));
      double err = qtest::max_root_rel_error<double>(r, cases[i].expected);
      CHECK_LE(err, cases[i].max_rel_tol);
      if (cases[i].check_vieta) {
        std::array<cd, 5> cc = {cases[i].monic[3], cases[i].monic[2],
                                cases[i].monic[1], cases[i].monic[0], 1.0};
        CHECK_LE(qtest::vieta_backward_error<double>(cc, r), 1e-12);
      }
    }
  }

  // (b) Each extreme case placed in every lane position (0, 1, 2, 3) alongside 3 normal quartics:
  const std::array<double, 4> norm_monic[3] = {
      {-10.0, 35.0, -50.0, 24.0},
      {-1.0, 1.0, 9.0, -10.0},
      {-2.0, 6.0, -2.0, 5.0},
  };
  const std::array<cd, 4> norm_roots[3] = {
      {cd(1.0, 0.0), cd(2.0, 0.0), cd(3.0, 0.0), cd(4.0, 0.0)},
      {cd(1.0, 0.0), cd(-2.0, 0.0), cd(1.0, 2.0), cd(1.0, -2.0)},
      {cd(0.0, 1.0), cd(0.0, -1.0), cd(1.0, 2.0), cd(1.0, -2.0)},
  };

  BatchBuffers mixed(cases.size() * 4 * 4);
  std::size_t pos = 0;
  for (std::size_t ci = 0; ci < cases.size(); ++ci) {
    for (int lane = 0; lane < 4; ++lane) {
      int ni = 0;
      for (int k = 0; k < 4; ++k) {
        if (k == lane) {
          mixed.set_poly(pos + k, cases[ci].monic[0], cases[ci].monic[1],
                         cases[ci].monic[2], cases[ci].monic[3]);
        } else {
          mixed.set_poly(pos + k, norm_monic[ni][0], norm_monic[ni][1],
                         norm_monic[ni][2], norm_monic[ni][3]);
          ++ni;
        }
      }
      pos += 4;
    }
  }
  mixed.solve_ptr_overload();

  pos = 0;
  for (std::size_t ci = 0; ci < cases.size(); ++ci) {
    for (int lane = 0; lane < 4; ++lane) {
      int ni = 0;
      for (int k = 0; k < 4; ++k) {
        auto r = mixed.get_roots(pos + k);
        CHECK(qtest::all_roots_finite<double>(r));
        if (k == lane) {
          double err = qtest::max_root_rel_error<double>(r, cases[ci].expected);
          CHECK_LE(err, cases[ci].max_rel_tol);
        } else {
          double err = qtest::max_root_rel_error<double>(r, norm_roots[ni]);
          CHECK_LE(err, 1e-13);
          ++ni;
        }
      }
      pos += 4;
    }
  }
}

// ============================================================================
// 2. Arbitrary Batch Sizes + Unaligned Buffers + In-Place Aliasing (FP64)
// ============================================================================
TEST_CASE("batch_arbitrary_sizes_overloads_and_unaligned") {
  solve_batch_double(0, nullptr, nullptr, nullptr, nullptr,
                     nullptr, nullptr, nullptr, nullptr,
                     nullptr, nullptr, nullptr, nullptr);
  double* null4[4] = {nullptr, nullptr, nullptr, nullptr};
  solve_batch_double(0, nullptr, nullptr, nullptr, nullptr, null4, null4);
  CHECK(true);

  const std::size_t sizes[] = {1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 63, 64, 65, 1025};
  std::mt19937_64 rng(9001ULL);
  std::uniform_real_distribution<double> u(-5.0, 5.0);

  for (std::size_t n : sizes) {
    BatchBuffers buf(n);
    std::vector<std::array<cd, 4>> ref_roots(n);
    for (std::size_t i = 0; i < n; ++i) {
      double av = u(rng), bv = u(rng), cv = u(rng), dv = u(rng);
      buf.set_poly(i, av, bv, cv, dv);
      cd r_sc[4];
      solve_monic(av, bv, cv, dv, r_sc);
      for (int k = 0; k < 4; ++k) ref_roots[i][k] = r_sc[k];
    }
    if (n % 2 == 0)
      buf.solve();
    else
      buf.solve_ptr_overload();

    double worst_err = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      auto r = buf.get_roots(i);
      CHECK(qtest::all_roots_finite<double>(r));
      double err = qtest::max_root_rel_error<double>(r, ref_roots[i]);
      if (err > worst_err) worst_err = err;
    }
    CHECK_LE(worst_err, 1e-11);
  }

  // Unaligned offset (+1 double) and in-place aliasing (re0 == a, im0 == b)
  {
    const std::size_t n = 13;
    std::vector<double> a(n + 1), b(n + 1), c(n + 1), d(n + 1);
    std::vector<double> re1(n + 1), re2(n + 1), re3(n + 1);
    std::vector<double> im1(n + 1), im2(n + 1), im3(n + 1);
    std::vector<std::array<cd, 4>> expected(n);

    for (std::size_t i = 0; i < n; ++i) {
      double av = (i == 4) ? 0.0 : u(rng);
      double bv = (i == 4) ? 2.0 : u(rng);
      double cv = (i == 4) ? 0.0 : u(rng);
      double dv = (i == 4) ? 1.0 : u(rng);
      a[i + 1] = av;
      b[i + 1] = bv;
      c[i + 1] = cv;
      d[i + 1] = dv;
      cd r_sc[4];
      solve_monic(av, bv, cv, dv, r_sc);
      for (int k = 0; k < 4; ++k) expected[i][k] = r_sc[k];
    }

    solve_batch_double(n, a.data() + 1, b.data() + 1, c.data() + 1, d.data() + 1,
                       a.data() + 1, re1.data() + 1, re2.data() + 1, re3.data() + 1,
                       b.data() + 1, im1.data() + 1, im2.data() + 1, im3.data() + 1);

    for (std::size_t i = 0; i < n; ++i) {
      pvector<cd, 4> got;
      got.v[0] = cd(a[i + 1], b[i + 1]);
      got.v[1] = cd(re1[i + 1], im1[i + 1]);
      got.v[2] = cd(re2[i + 1], im2[i + 1]);
      got.v[3] = cd(re3[i + 1], im3[i + 1]);
      CHECK(qtest::all_roots_finite<double>(got));
      CHECK_LE(qtest::max_root_rel_error<double>(got, expected[i]), 1e-11);
    }
  }
}

// ============================================================================
// 3. Explicit Case 2 (d2 > 0) SIMD Batch (FP64)
// ============================================================================
TEST_CASE("batch_edge_cases_and_case2_simd") {
  std::mt19937_64 rng(7777ULL);
  std::uniform_real_distribution<double> u(-0.5, 0.5);
  BatchBuffers buf(64);
  std::vector<std::array<cd, 4>> expected(64);

  std::size_t found = 0;
  while (found < 64) {
    double x1 = u(rng), y1 = u(rng), x2 = u(rng), y2 = u(rng);
    if (std::abs(y1) < 0.05 || std::abs(y2) < 0.05) continue;
    std::array<cld, 4> xr = {cld(x1, y1), cld(x1, -y1), cld(x2, y2), cld(x2, -y2)};
    auto coeff = qtest::coeffs_from_real_roots_ld<double>(xr);
    double a = coeff[3], b = coeff[2], c = coeff[1], d = coeff[0];

    quartic<double> Q;
    double phi0 = 0.0;
    QuarticTestAccess::calc_phi0(Q, a, b, c, d, phi0, 0);
    double l1 = 0.5 * a;
    double d2 = (2.0 * b / 3.0) - phi0 - l1 * l1;
    if (d2 > 0.1 * (std::abs(2.0 * b / 3.0) + std::abs(phi0) + l1 * l1)) {
      buf.set_poly(found, a, b, c, d);
      for (int k = 0; k < 4; ++k) {
        expected[found][k] = cd(static_cast<double>(xr[k].real()),
                                static_cast<double>(xr[k].imag()));
      }
      ++found;
    }
  }

  std::size_t fb = buf.solve_with_stats();
  for (std::size_t i = 0; i < 64; ++i) {
    auto r = buf.get_roots(i);
    CHECK(qtest::all_roots_finite<double>(r));
    CHECK_LE(qtest::max_root_rel_error<double>(r, expected[i]), 1e-12);
  }
  buf.solve();
  for (std::size_t i = 0; i < 64; ++i) {
    auto r = buf.get_roots(i);
    CHECK(qtest::all_roots_finite<double>(r));
    CHECK_LE(qtest::max_root_rel_error<double>(r, expected[i]), 1e-12);
  }
#if defined(__AVX2__)
  CHECK_LE(fb, static_cast<std::size_t>(4));
#else
  CHECK_EQ(fb, static_cast<std::size_t>(64));
#endif

  // Exercise scalar tail in stats instantiation (N = 5 -> 4 SIMD + 1 tail)
  BatchBuffers tail5(5);
  for (std::size_t i = 0; i < 5; ++i) {
    tail5.set_poly(i, buf.a[i], buf.b[i], buf.c[i], buf.d[i]);
  }
  (void)tail5.solve_with_stats();
  for (std::size_t i = 0; i < 5; ++i) {
    auto r = tail5.get_roots(i);
    CHECK(qtest::all_roots_finite<double>(r));
    CHECK_LE(qtest::max_root_rel_error<double>(r, expected[i]), 1e-12);
  }
}

// ============================================================================
// 4. 6M-Root Statistical Error Stability (Samples A-F, 250k quartics/sample)
// ============================================================================
TEST_CASE("batch_6m_root_stability_and_fallback_rates") {
  const std::size_t N = 250000;
  const char* names[6] = {"A", "B", "C", "D", "E", "F"};
  const double thresh[6] = {1e-14, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4};
  const double f12_limits[6] = {2.58e-3, 5.78e-4, 2.13e-4, 5.67e-5, 2.84e-4, 9.24e-5};

  std::cout << "=== Batch FP64 6M-Root Stability & Fallback Rates ("
#if defined(__AVX2__)
            << "AVX2"
#if defined(__FMA__)
            << "+FMA"
#endif
#else
            << "Portable Scalar"
#endif
            << ", N=" << N << "/sample) ===\n";

  BatchBuffers buf(N);
  std::vector<std::array<cd, 4>> exact_roots(N);

  for (int s = 0; s < 6; ++s) {
    auto sample = qtest::data::generate_sample_batch(s, N);
    buf.a = sample.a;
    buf.b = sample.b;
    buf.c = sample.c;
    buf.d = sample.d;
    if (sample.has_exact_roots) exact_roots = sample.exact_roots;

    const std::size_t fb_lanes = buf.solve_with_stats();
    const double fb_pct = 100.0 * static_cast<double>(fb_lanes) / static_cast<double>(N);

    long long nonfinite = 0;
    long long exact_cnt = 0;
    long long gt[6] = {0, 0, 0, 0, 0, 0};
    double max_err = 0.0;

    for (std::size_t i = 0; i < N; ++i) {
      cd r[4] = {
          cd(buf.re[0][i], buf.im[0][i]),
          cd(buf.re[1][i], buf.im[1][i]),
          cd(buf.re[2][i], buf.im[2][i]),
          cd(buf.re[3][i], buf.im[3][i]),
      };
      bool ok = true;
      for (int k = 0; k < 4; ++k) {
        if (!std::isfinite(r[k].real()) || !std::isfinite(r[k].imag())) {
          ++nonfinite;
          ok = false;
        }
      }
      if (!ok) continue;

      if (s < 5) {
        double errs[4];
        qtest::data::match_errors_4<double>(r, exact_roots[i].data(), errs);
        for (int k = 0; k < 4; ++k) {
          if (errs[k] == 0.0) ++exact_cnt;
          if (errs[k] > max_err) max_err = errs[k];
          for (int t = 0; t < 6; ++t) {
            if (errs[k] > thresh[t]) ++gt[t];
          }
        }
      } else {
        double es[4];
        qtest::data::vieta_rel_errors_4<double>(buf.a[i], buf.b[i], buf.c[i], buf.d[i], r, es);
        for (int k = 0; k < 4; ++k) {
          if (es[k] == 0.0) ++exact_cnt;
          if (es[k] > max_err) max_err = es[k];
          for (int t = 0; t < 6; ++t) {
            if (es[k] > thresh[t]) ++gt[t];
          }
        }
      }
    }

    const double denom = 4.0 * static_cast<double>(N);
    std::cout << "Sample " << names[s]
              << " | fb=" << std::fixed << std::setprecision(2) << fb_pct << "%"
              << " | nonfin=" << nonfinite
              << " | exact=" << std::setprecision(4) << (exact_cnt / denom)
              << " | max=" << std::scientific << std::setprecision(2) << max_err
              << " | F(>1e-14)=" << (gt[0] / denom)
              << " F(>1e-12)=" << (gt[1] / denom)
              << " F(>1e-10)=" << (gt[2] / denom)
              << " F(>1e-8)=" << (gt[3] / denom)
              << " F(>1e-6)=" << (gt[4] / denom) << "\n";

    CHECK_EQ(nonfinite, 0LL);
    CHECK_EQ(gt[4], 0LL);
    CHECK_LE(gt[1] / denom, f12_limits[s]);
    if (s == 5) {
      CHECK_LE(max_err, 1e-8);
    }
  }
}

// ============================================================================
// 5. Real-Roots-Only FP64 Batch (O8b): Contracts, Sizes, Case 2, Fallback Rates
// ============================================================================
TEST_CASE("batch_real_double_contracts_sizes_and_edge_cases") {
  // M1 shared real-only contract (edge cases, Table 1 24 cases, Samples A/B/C/F)
  BatchRealDoubleAdapter real_adapter;
  qtest::contracts::run_real_only_contract(real_adapter);

  // N = 0 with null pointers must be a safe no-op
  solve_batch_real_double(0, nullptr, nullptr, nullptr, nullptr,
                          nullptr, nullptr, nullptr, nullptr, nullptr);
  double* null4[4] = {nullptr, nullptr, nullptr, nullptr};
  solve_batch_real_double(0, nullptr, nullptr, nullptr, nullptr, null4, nullptr);
  CHECK(true);

  // Compile-time constant N = 24 (guards -Waggressive-loop-optimizations)
  {
    auto cases = qtest::data::build_table1_24_cases();
    constexpr std::size_t kN24 = 24;
    double a24[kN24], b24[kN24], c24[kN24], d24[kN24];
    double r24[4][kN24];
    int nr24[kN24];
    for (std::size_t i = 0; i < kN24; ++i) {
      a24[i] = cases[i].monic[0];
      b24[i] = cases[i].monic[1];
      c24[i] = cases[i].monic[2];
      d24[i] = cases[i].monic[3];
    }
    solve_batch_real_double(kN24, a24, b24, c24, d24,
                            r24[0], r24[1], r24[2], r24[3], nr24);
    for (std::size_t i = 0; i < kN24; ++i) {
      double got[4] = {r24[0][i], r24[1][i], r24[2][i], r24[3][i]};
      check_real_lane_matches_scalar(a24[i], b24[i], c24[i], d24[i], got, nr24[i], 5e-6);
    }
  }

  // Arbitrary sizes: 1, 2, 3, 4, 7, 8, 9, 15, 16, 65, 1025
  const std::size_t sizes[] = {1, 2, 3, 4, 7, 8, 9, 15, 16, 65, 1025};
  std::mt19937_64 rng(31337ULL);
  std::uniform_real_distribution<double> u(-4.0, 4.0);
  for (std::size_t n : sizes) {
    BatchRealBuffers buf(n);
    for (std::size_t i = 0; i < n; ++i) {
      buf.set_poly(i, u(rng), u(rng), u(rng), u(rng));
    }
    if (n % 2 == 0)
      buf.solve();
    else
      buf.solve_ptr_overload();

    for (std::size_t i = 0; i < n; ++i) {
      double got[4] = {buf.r[0][i], buf.r[1][i], buf.r[2][i], buf.r[3][i]};
      check_real_lane_matches_scalar(buf.a[i], buf.b[i], buf.c[i], buf.d[i], got, buf.nreal[i], 1e-10);
    }
  }

  // Unaligned offset (+1 double) and in-place aliasing (r0 == a)
  {
    const std::size_t n = 13;
    std::vector<double> a(n + 1), b(n + 1), c(n + 1), d(n + 1);
    std::vector<double> r1(n + 1), r2(n + 1), r3(n + 1);
    std::vector<int> nr(n + 1);
    std::vector<std::array<double, 4>> coeffs(n);

    for (std::size_t i = 0; i < n; ++i) {
      double av = (i == 4) ? 0.0 : u(rng);
      double bv = (i == 4) ? -5.0 : u(rng);
      double cv = (i == 4) ? 0.0 : u(rng);
      double dv = (i == 4) ? 4.0 : u(rng);
      a[i + 1] = av;
      b[i + 1] = bv;
      c[i + 1] = cv;
      d[i + 1] = dv;
      coeffs[i] = {av, bv, cv, dv};
    }

    solve_batch_real_double(n, a.data() + 1, b.data() + 1, c.data() + 1, d.data() + 1,
                            a.data() + 1, r1.data() + 1, r2.data() + 1, r3.data() + 1,
                            nr.data() + 1);

    for (std::size_t i = 0; i < n; ++i) {
      double got[4] = {a[i + 1], r1[i + 1], r2[i + 1], r3[i + 1]};
      check_real_lane_matches_scalar(coeffs[i][0], coeffs[i][1], coeffs[i][2], coeffs[i][3],
                                     got, nr[i + 1], 1e-10);
    }
  }

  // Pure Case 2 (d2 > 0) batch + mixed Case 2 with fallback lane (Case 2 double real root & d==0)
  {
    std::mt19937_64 rng2(8888ULL);
    std::uniform_real_distribution<double> u2(-0.5, 0.5);
    BatchRealBuffers c2buf(64);
    std::size_t found = 0;
    while (found < 64) {
      double x1 = u2(rng2), y1 = u2(rng2), x2 = u2(rng2), y2 = u2(rng2);
      if (std::abs(y1) < 0.05 || std::abs(y2) < 0.05) continue;
      std::array<cld, 4> xr = {cld(x1, y1), cld(x1, -y1), cld(x2, y2), cld(x2, -y2)};
      auto coeff = qtest::coeffs_from_real_roots_ld<double>(xr);
      double a = coeff[3], b = coeff[2], c = coeff[1], d = coeff[0];
      quartic<double> Q;
      double phi0 = 0.0;
      QuarticTestAccess::calc_phi0(Q, a, b, c, d, phi0, 0);
      double l1 = 0.5 * a;
      double d2 = (2.0 * b / 3.0) - phi0 - l1 * l1;
      if (d2 > 0.1 * (std::abs(2.0 * b / 3.0) + std::abs(phi0) + l1 * l1)) {
        c2buf.set_poly(found, a, b, c, d);
        ++found;
      }
    }

    std::size_t fb = c2buf.solve_with_stats();
    for (std::size_t i = 0; i < 64; ++i) {
      CHECK_EQ(c2buf.nreal[i], 0);
      for (int k = 0; k < 4; ++k) CHECK_EQ(c2buf.r[k][i], 0.0);
    }
#if defined(__AVX2__)
    CHECK_LE(fb, static_cast<std::size_t>(2));
#else
    CHECK_EQ(fb, static_cast<std::size_t>(64));
#endif

    // Vector 0: 3 pure Case 2 + 1 Case 2 real double root
    // Vector 1: 4 all-fallback lanes (d==0, x^4, (x^2+1)^2, (x-1)^4)
    // Vector 2: mixed Case 1 (4R, 2R+2C, 4C-via-Case1, d==0 fallback)
    // Vector 3: 3 pure Case 2 (0 real, vectorized) + 1 d==0 fallback -> c1_bits==0 && 0 < fb_mask < 0xF
    BatchRealBuffers mix(16);
    for (int k = 0; k < 3; ++k) mix.set_poly(k, c2buf.a[k], c2buf.b[k], c2buf.c[k], c2buf.d[k]);
    mix.set_poly(3, -4.0, 5.0, -4.0, 4.0);
    mix.set_poly(4, -6.0, 11.0, -6.0, 0.0);
    mix.set_poly(5, 0.0, 0.0, 0.0, 0.0);
    mix.set_poly(6, 0.0, 2.0, 0.0, 1.0);
    mix.set_poly(7, -4.0, 6.0, -4.0, 1.0);
    mix.set_poly(8, -10.0, 35.0, -50.0, 24.0);  // 4 real: 1,2,3,4
    mix.set_poly(9, -1.0, 1.0, 9.0, -10.0);     // 2 real: 1,-2
    mix.set_poly(10, -2.0, 6.0, -2.0, 5.0);     // 0 real: (x^2+1)(x^2-2x+5)
    mix.set_poly(11, 4.0, -21.0, 0.0, 0.0);     // d==0 double root at 0: 0,0,3,-7
    for (int k = 0; k < 3; ++k) mix.set_poly(12 + k, c2buf.a[k], c2buf.b[k], c2buf.c[k], c2buf.d[k]);
    mix.set_poly(15, -6.0, 11.0, -6.0, 0.0);    // d==0 fallback lane with 3 Case 2 lanes

    (void)mix.solve_with_stats();
    for (std::size_t i = 0; i < 16; ++i) {
      double got[4] = {mix.r[0][i], mix.r[1][i], mix.r[2][i], mix.r[3][i]};
      check_real_lane_matches_scalar(mix.a[i], mix.b[i], mix.c[i], mix.d[i], got, mix.nreal[i], 1e-4);
    }
  }

  // Fallback rate check on Samples A, B, C, F (N = 20000 per sample)
  {
    const std::size_t N = 20000;
    const int sids[4] = {0, 1, 2, 5};
    std::cout << "=== Batch Real FP64 Fallback Rates (N=" << N << "/sample) ===\n";
    for (int s : sids) {
      auto sample = qtest::data::generate_sample_batch(s, N, 5150ULL);
      BatchRealBuffers rb(N);
      rb.a = sample.a;
      rb.b = sample.b;
      rb.c = sample.c;
      rb.d = sample.d;
      const std::size_t fb = rb.solve_with_stats();
      const double fb_pct = 100.0 * static_cast<double>(fb) / static_cast<double>(N);
      std::cout << "Sample " << qtest::data::kSampleNames[s]
                << " | fb=" << std::fixed << std::setprecision(2) << fb_pct << "%\n";
#if defined(__AVX2__)
      CHECK_LE(fb_pct, 2.0);
#else
      CHECK_EQ(fb, N);
#endif
    }
  }
}

// ============================================================================
// 6. 8-Wide FP32 Batch (O8c): Math Kernels, Contracts, Sizes, 1M-Root Stability
// ============================================================================
TEST_CASE("batch_float_math_contracts_sizes_and_edge_cases") {
#if defined(__AVX2__)
  // Verify FP32 fast_cos_acos3_ps_avx2 <= 2 ULP on [0, 1] and fast_cbrt_pos_ps_avx2 <= 2 ULP on [1e-35, 1e35]
  {
    constexpr std::size_t kCnt = 8192;
    alignas(32) float in[8], out[8];
    int max_ulp_cos = 0;
    for (std::size_t i = 0; i < kCnt; i += 8) {
      for (int k = 0; k < 8; ++k) {
        in[k] = static_cast<float>(i + k) / static_cast<float>(kCnt - 1);
      }
      __m256 v = oqs_batch_detail::fast_cos_acos3_ps_avx2(_mm256_load_ps(in));
      _mm256_store_ps(out, v);
      for (int k = 0; k < 8; ++k) {
        float ref = static_cast<float>(std::cos(std::acos(static_cast<double>(in[k])) / 3.0));
        std::uint32_t bu = 0, br = 0;
        std::memcpy(&bu, &out[k], 4);
        std::memcpy(&br, &ref, 4);
        int ulp = static_cast<int>((bu > br) ? (bu - br) : (br - bu));
        if (ulp > max_ulp_cos) max_ulp_cos = ulp;
      }
    }
    CHECK_LE(max_ulp_cos, 2);

    int max_ulp_cbrt = 0;
    for (int exp_i = -115; exp_i <= 115; exp_i += 3) {
      for (int k = 0; k < 8; ++k) {
        float mant = 1.0f + 0.125f * static_cast<float>(k);
        in[k] = std::ldexp(mant, exp_i);
      }
      __m256 v = oqs_batch_detail::fast_cbrt_pos_ps_avx2(_mm256_load_ps(in));
      _mm256_store_ps(out, v);
      for (int k = 0; k < 8; ++k) {
        float ref = static_cast<float>(std::cbrt(static_cast<double>(in[k])));
        std::uint32_t bu = 0, br = 0;
        std::memcpy(&bu, &out[k], 4);
        std::memcpy(&br, &ref, 4);
        int ulp = static_cast<int>((bu > br) ? (bu - br) : (br - bu));
        if (ulp > max_ulp_cbrt) max_ulp_cbrt = ulp;
      }
    }
    CHECK_LE(max_ulp_cbrt, 2);
  }
#endif

  // M1 shared FP32 differential oracle contract (vs quartic<float>::solve_monic)
  BatchFloatAdapter float_adapter;
  qtest::contracts::run_float_differential_contract(float_adapter);

  // N = 0 with null pointers must be a safe no-op
  solve_batch_float(0, nullptr, nullptr, nullptr, nullptr,
                    nullptr, nullptr, nullptr, nullptr,
                    nullptr, nullptr, nullptr, nullptr);
  float* null4[4] = {nullptr, nullptr, nullptr, nullptr};
  solve_batch_float(0, nullptr, nullptr, nullptr, nullptr, null4, null4);
  CHECK(true);

  // Compile-time constant N = 24 (3 full 8-wide FP32 vectors)
  {
    constexpr std::size_t kN24 = 24;
    float a24[kN24], b24[kN24], c24[kN24], d24[kN24];
    float re24[4][kN24], im24[4][kN24];
    auto db = qtest::data::generate_sample_batch(5, kN24, 6100ULL);
    for (std::size_t i = 0; i < kN24; ++i) {
      a24[i] = static_cast<float>(db.a[i]);
      b24[i] = static_cast<float>(db.b[i]);
      c24[i] = static_cast<float>(db.c[i]);
      d24[i] = static_cast<float>(db.d[i]);
    }
    solve_batch_float(kN24, a24, b24, c24, d24,
                      re24[0], re24[1], re24[2], re24[3],
                      im24[0], im24[1], im24[2], im24[3]);
    for (std::size_t i = 0; i < kN24; ++i) {
      pvector<cf, 4> got;
      for (int k = 0; k < 4; ++k) got.v[k] = cf(re24[k][i], im24[k][i]);
      CHECK(qtest::all_roots_finite<float>(got));
      cf ref_sc[4];
      solve_monic(a24[i], b24[i], c24[i], d24[i], ref_sc);
      std::array<cf, 4> ref = {ref_sc[0], ref_sc[1], ref_sc[2], ref_sc[3]};
      CHECK_LE(qtest::max_root_rel_error<float>(got, ref), 1e-3f);
    }
  }

  // Arbitrary sizes: 1, 2, 3, 4, 7, 8, 9, 15, 16, 65, 1025
  const std::size_t sizes[] = {1, 2, 3, 4, 7, 8, 9, 15, 16, 65, 1025};
  std::mt19937 rng(424242U);
  std::uniform_real_distribution<float> u(-3.0f, 3.0f);
  for (std::size_t n : sizes) {
    BatchFloatBuffers buf(n);
    std::vector<std::array<cf, 4>> ref_roots(n);
    for (std::size_t i = 0; i < n; ++i) {
      float av = u(rng), bv = u(rng), cv = u(rng), dv = u(rng);
      buf.set_poly(i, av, bv, cv, dv);
      cf r_sc[4];
      solve_monic(av, bv, cv, dv, r_sc);
      for (int k = 0; k < 4; ++k) ref_roots[i][k] = r_sc[k];
    }
    if (n % 2 == 0)
      buf.solve();
    else
      buf.solve_ptr_overload();

    float worst = 0.0f;
    for (std::size_t i = 0; i < n; ++i) {
      auto got = buf.get_roots(i);
      CHECK(qtest::all_roots_finite<float>(got));
      float err = qtest::max_root_rel_error<float>(got, ref_roots[i]);
      if (err > worst) worst = err;
    }
    CHECK_LE(worst, 2e-3f);
  }

  // Unaligned offset (+1 float) and in-place aliasing (re0 == a, im0 == b)
  {
    const std::size_t n = 19;
    std::vector<float> a(n + 1), b(n + 1), c(n + 1), d(n + 1);
    std::vector<float> re1(n + 1), re2(n + 1), re3(n + 1);
    std::vector<float> im1(n + 1), im2(n + 1), im3(n + 1);
    std::vector<std::array<cf, 4>> expected(n);
    for (std::size_t i = 0; i < n; ++i) {
      float av = (i == 8) ? 0.0f : u(rng);
      float bv = (i == 8) ? 2.0f : u(rng);
      float cv = (i == 8) ? 0.0f : u(rng);
      float dv = (i == 8) ? 1.0f : u(rng);
      a[i + 1] = av; b[i + 1] = bv; c[i + 1] = cv; d[i + 1] = dv;
      cf r_sc[4];
      solve_monic(av, bv, cv, dv, r_sc);
      for (int k = 0; k < 4; ++k) expected[i][k] = r_sc[k];
    }
    solve_batch_float(n, a.data() + 1, b.data() + 1, c.data() + 1, d.data() + 1,
                      a.data() + 1, re1.data() + 1, re2.data() + 1, re3.data() + 1,
                      b.data() + 1, im1.data() + 1, im2.data() + 1, im3.data() + 1);
    for (std::size_t i = 0; i < n; ++i) {
      pvector<cf, 4> got;
      got.v[0] = cf(a[i + 1], b[i + 1]);
      got.v[1] = cf(re1[i + 1], im1[i + 1]);
      got.v[2] = cf(re2[i + 1], im2[i + 1]);
      got.v[3] = cf(re3[i + 1], im3[i + 1]);
      CHECK(qtest::all_roots_finite<float>(got));
      CHECK_LE(qtest::max_root_rel_error<float>(got, expected[i]), 2e-3f);
    }
  }

  // Pure Case 2 FP32 batch + all-fallback + mixed fallback lanes (covers every FP32 branch)
  {
    std::mt19937_64 rng2(7779ULL);
    std::uniform_real_distribution<double> u2(-0.5, 0.5);
    BatchFloatBuffers c2f(64);
    std::vector<std::array<cf, 4>> exp_c2(64);
    std::size_t found = 0;
    while (found < 64) {
      double x1 = u2(rng2), y1 = u2(rng2), x2 = u2(rng2), y2 = u2(rng2);
      if (std::abs(y1) < 0.08 || std::abs(y2) < 0.08) continue;
      std::array<cld, 4> xr = {cld(x1, y1), cld(x1, -y1), cld(x2, y2), cld(x2, -y2)};
      auto coeff = qtest::coeffs_from_real_roots_ld<double>(xr);
      float af = static_cast<float>(coeff[3]);
      float bf = static_cast<float>(coeff[2]);
      float cfv = static_cast<float>(coeff[1]);
      float df = static_cast<float>(coeff[0]);
      quartic<float> Qf;
      float phi0 = 0.0f;
      QuarticTestAccess::calc_phi0(Qf, af, bf, cfv, df, phi0, 0);
      float l1 = 0.5f * af;
      float d2 = (2.0f * bf / 3.0f) - phi0 - l1 * l1;
      if (d2 > 0.1f * (std::abs(2.0f * bf / 3.0f) + std::abs(phi0) + l1 * l1)) {
        c2f.set_poly(found, af, bf, cfv, df);
        cf r_sc[4];
        Qf.solve_monic(af, bf, cfv, df, r_sc);
        for (int k = 0; k < 4; ++k) exp_c2[found][k] = r_sc[k];
        ++found;
      }
    }
    std::size_t fb = c2f.solve_with_stats();
    for (std::size_t i = 0; i < 64; ++i) {
      auto got = c2f.get_roots(i);
      CHECK(qtest::all_roots_finite<float>(got));
      CHECK_LE(qtest::max_root_rel_error<float>(got, exp_c2[i]), 5e-4f);
    }
#if defined(__AVX2__)
    CHECK_LE(fb, static_cast<std::size_t>(4));
#else
    CHECK_EQ(fb, static_cast<std::size_t>(64));
#endif

    // All-8 fallback vector + mixed extreme/normal vector
    BatchFloatBuffers edgef(16);
    // Vector 0: 8 degenerate/extreme fallback lanes (all 0xFF fallback)
    edgef.set_poly(0, 0.0f, 0.0f, 0.0f, 0.0f);
    edgef.set_poly(1, 0.0f, 2.0f, 0.0f, 1.0f);
    edgef.set_poly(2, 0.0f, -2.0f, 0.0f, 1.0f);
    edgef.set_poly(3, -4.0f, 6.0f, -4.0f, 1.0f);
    edgef.set_poly(4, 1.0f, 1.0f, 0.375f, 1e-3f);
    edgef.set_poly(5, -1e18f, 1e34f, -1e35f, 1e35f);
    edgef.set_poly(6, 0.0f, 0.0f, 0.0f, 4.0f);
    edgef.set_poly(7, -6.0f, 11.0f, -6.0f, 0.0f);
    // Vector 1: 7 normal lanes + 1 fallback lane
    for (int k = 0; k < 7; ++k) {
      edgef.set_poly(8 + k, -10.0f, 35.0f, -50.0f, 24.0f);
    }
    edgef.set_poly(15, 0.0f, 2.0f, 0.0f, 1.0f);

    (void)edgef.solve_with_stats();
    for (std::size_t i = 0; i < 16; ++i) {
      auto got = edgef.get_roots(i);
      CHECK(qtest::all_roots_finite<float>(got));
      cf r_sc[4];
      solve_monic(edgef.a[i], edgef.b[i], edgef.c[i], edgef.d[i], r_sc);
      std::array<cf, 4> ref = {r_sc[0], r_sc[1], r_sc[2], r_sc[3]};
      CHECK_LE(qtest::max_root_rel_error<float>(got, ref), 5e-3f);
    }
  }
}

TEST_CASE("batch_float_1m_root_stability_and_fallback_rates") {
  // 250k quartics x 4 roots = 1M roots per sample across Samples A, B, C, F
  const std::size_t N = 250000;
  const int sample_ids[4] = {0, 1, 2, 5};
  const char* names[4] = {"A", "B", "C", "F"};

  std::cout << "=== Batch FP32 1M-Root Stability & Fallback Rates ("
#if defined(__AVX2__)
            << "AVX2"
#if defined(__FMA__)
            << "+FMA"
#endif
#else
            << "Portable Scalar"
#endif
            << ", N=" << N << "/sample) ===\n";

  BatchFloatBuffers buf(N);
  for (int si = 0; si < 4; ++si) {
    int s = sample_ids[si];
    auto db = qtest::data::generate_sample_batch(s, N, 6262ULL);
    for (std::size_t i = 0; i < N; ++i) {
      buf.a[i] = static_cast<float>(db.a[i]);
      buf.b[i] = static_cast<float>(db.b[i]);
      buf.c[i] = static_cast<float>(db.c[i]);
      buf.d[i] = static_cast<float>(db.d[i]);
    }

    const std::size_t fb = buf.solve_with_stats();
    const double fb_pct = 100.0 * static_cast<double>(fb) / static_cast<double>(N);

    long long nonfinite = 0;
    long long gt_1e4 = 0;
    long long gt_1e2 = 0;
    double max_vieta = 0.0;

    for (std::size_t i = 0; i < N; ++i) {
      cf r[4] = {
          cf(buf.re[0][i], buf.im[0][i]),
          cf(buf.re[1][i], buf.im[1][i]),
          cf(buf.re[2][i], buf.im[2][i]),
          cf(buf.re[3][i], buf.im[3][i]),
      };
      bool ok = true;
      for (int k = 0; k < 4; ++k) {
        if (!std::isfinite(r[k].real()) || !std::isfinite(r[k].imag())) {
          ++nonfinite;
          ok = false;
        }
      }
      if (!ok) continue;

      if (s < 5) {
        cf ex[4];
        for (int k = 0; k < 4; ++k) {
          ex[k] = cf(static_cast<float>(db.exact_roots[i][k].real()),
                     static_cast<float>(db.exact_roots[i][k].imag()));
        }
        float errs[4];
        qtest::data::match_errors_4<float>(r, ex, errs);
        for (int k = 0; k < 4; ++k) {
          if (errs[k] > 1e-4f) ++gt_1e4;
          if (errs[k] > 1e-2f) ++gt_1e2;
        }
      } else {
        float es[4];
        qtest::data::vieta_rel_errors_4<float>(buf.a[i], buf.b[i], buf.c[i], buf.d[i], r, es);
        for (int k = 0; k < 4; ++k) {
          if (es[k] > max_vieta) max_vieta = es[k];
          if (es[k] > 1e-4f) ++gt_1e4;
          if (es[k] > 1e-2f) ++gt_1e2;
        }
      }
    }

    const double denom = 4.0 * static_cast<double>(N);
    std::cout << "Sample " << names[si]
              << " | fb=" << std::fixed << std::setprecision(2) << fb_pct << "%"
              << " | nonfin=" << nonfinite
              << " | F(>1e-4)=" << std::scientific << std::setprecision(2) << (gt_1e4 / denom)
              << " F(>1e-2)=" << (gt_1e2 / denom);
    if (s == 5) std::cout << " | max_vieta=" << max_vieta;
    std::cout << "\n";

    CHECK_EQ(nonfinite, 0LL);
#if defined(__AVX2__)
    CHECK_LE(fb_pct, 5.0);
#else
    CHECK_EQ(fb, N);
#endif
    if (s == 5) {
      CHECK_LE(gt_1e2 / denom, 1e-3);
    } else {
      // FP32 near-multiple roots have O(eps^(1/2)) ~ 3e-4 conditioning; >1e-2 stays tiny
      CHECK_LE(gt_1e2 / denom, 5e-3);
    }
  }
}

// ============================================================================
// 7. OpenMP Parallel Batch Wrappers (O8d): Contracts + Multi-Chunk Correctness
// ============================================================================
TEST_CASE("batch_omp_contracts_and_multichunk_correctness") {
  // M1 contracts on all 3 OpenMP entry points with small min_chunk to force multi-chunking
  BatchDoubleOmpAdapter omp_d{32};
  qtest::contracts::run_table1_contract(omp_d);
  qtest::contracts::run_edge_cases_contract(omp_d);
  qtest::contracts::run_differential_contract(omp_d);

  BatchRealDoubleOmpAdapter omp_rd{32};
  qtest::contracts::run_real_only_contract(omp_rd);

  BatchFloatOmpAdapter omp_f{32};
  qtest::contracts::run_float_differential_contract(omp_f);

  // N = 0 no-op safety for all 6 OMP overloads
  double* dnull4[4] = {nullptr, nullptr, nullptr, nullptr};
  float* fnull4[4] = {nullptr, nullptr, nullptr, nullptr};
  solve_batch_double_omp(0, nullptr, nullptr, nullptr, nullptr,
                         nullptr, nullptr, nullptr, nullptr,
                         nullptr, nullptr, nullptr, nullptr);
  solve_batch_double_omp(0, nullptr, nullptr, nullptr, nullptr, dnull4, dnull4);
  solve_batch_real_double_omp(0, nullptr, nullptr, nullptr, nullptr,
                              nullptr, nullptr, nullptr, nullptr, nullptr);
  solve_batch_real_double_omp(0, nullptr, nullptr, nullptr, nullptr, dnull4, nullptr);
  solve_batch_float_omp(0, nullptr, nullptr, nullptr, nullptr,
                        nullptr, nullptr, nullptr, nullptr,
                        nullptr, nullptr, nullptr, nullptr);
  solve_batch_float_omp(0, nullptr, nullptr, nullptr, nullptr, fnull4, fnull4);
  CHECK(true);

  // Exact bit-for-bit parity between _omp and single-threaded batch across diverse (N, min_chunk)
  struct CaseCfg {
    std::size_t n;
    std::size_t min_chunk;
  };
  const CaseCfg cfgs[] = {
      {1, 8},
      {7, 8},
      {16, 8},
      {17, 4},     // min_chunk < 8 clamps to 8, tail = 1
      {24, 0},     // min_chunk == 0 clamps to 8
      {65, 16},
      {1025, 64},  // non-multiple of 8 across multiple threads
      {10003, 512},
  };

  for (const auto& cfg : cfgs) {
    auto sb = qtest::data::generate_sample_batch(5, cfg.n, 1234ULL + cfg.n);

    // 1. double complex (pointer-array overload)
    BatchBuffers d_ref(cfg.n), d_omp(cfg.n);
    d_ref.a = d_omp.a = sb.a;
    d_ref.b = d_omp.b = sb.b;
    d_ref.c = d_omp.c = sb.c;
    d_ref.d = d_omp.d = sb.d;
    d_ref.solve();
    double* re_p[4] = {d_omp.re[0].data(), d_omp.re[1].data(), d_omp.re[2].data(), d_omp.re[3].data()};
    double* im_p[4] = {d_omp.im[0].data(), d_omp.im[1].data(), d_omp.im[2].data(), d_omp.im[3].data()};
    solve_batch_double_omp(cfg.n, d_omp.a.data(), d_omp.b.data(), d_omp.c.data(), d_omp.d.data(),
                           re_p, im_p, cfg.min_chunk);
    for (std::size_t i = 0; i < cfg.n; ++i) {
      for (int k = 0; k < 4; ++k) {
        CHECK_EQ(d_omp.re[k][i], d_ref.re[k][i]);
        CHECK_EQ(d_omp.im[k][i], d_ref.im[k][i]);
      }
    }

    // 2. double real-only (pointer-array overload)
    BatchRealBuffers r_ref(cfg.n), r_omp(cfg.n);
    r_ref.a = r_omp.a = sb.a;
    r_ref.b = r_omp.b = sb.b;
    r_ref.c = r_omp.c = sb.c;
    r_ref.d = r_omp.d = sb.d;
    r_ref.solve();
    double* rp[4] = {r_omp.r[0].data(), r_omp.r[1].data(), r_omp.r[2].data(), r_omp.r[3].data()};
    solve_batch_real_double_omp(cfg.n, r_omp.a.data(), r_omp.b.data(), r_omp.c.data(), r_omp.d.data(),
                                rp, r_omp.nreal.data(), cfg.min_chunk);
    for (std::size_t i = 0; i < cfg.n; ++i) {
      CHECK_EQ(r_omp.nreal[i], r_ref.nreal[i]);
      for (int k = 0; k < 4; ++k) {
        CHECK_EQ(r_omp.r[k][i], r_ref.r[k][i]);
      }
    }

    // 3. float complex (pointer-array overload)
    BatchFloatBuffers f_ref(cfg.n), f_omp(cfg.n);
    for (std::size_t i = 0; i < cfg.n; ++i) {
      f_ref.a[i] = f_omp.a[i] = static_cast<float>(sb.a[i]);
      f_ref.b[i] = f_omp.b[i] = static_cast<float>(sb.b[i]);
      f_ref.c[i] = f_omp.c[i] = static_cast<float>(sb.c[i]);
      f_ref.d[i] = f_omp.d[i] = static_cast<float>(sb.d[i]);
    }
    f_ref.solve();
    float* fre_p[4] = {f_omp.re[0].data(), f_omp.re[1].data(), f_omp.re[2].data(), f_omp.re[3].data()};
    float* fim_p[4] = {f_omp.im[0].data(), f_omp.im[1].data(), f_omp.im[2].data(), f_omp.im[3].data()};
    solve_batch_float_omp(cfg.n, f_omp.a.data(), f_omp.b.data(), f_omp.c.data(), f_omp.d.data(),
                          fre_p, fim_p, cfg.min_chunk);
    for (std::size_t i = 0; i < cfg.n; ++i) {
      for (int k = 0; k < 4; ++k) {
        CHECK_EQ(f_omp.re[k][i], f_ref.re[k][i]);
        CHECK_EQ(f_omp.im[k][i], f_ref.im[k][i]);
      }
    }
  }

#ifdef _OPENMP
  // Exercise single-thread (max_threads == 1) and single-chunk (num_chunks == 1) fallback branches
  {
    const int prev_threads = omp_get_max_threads();
    omp_set_num_threads(1);
    auto sb = qtest::data::generate_sample_batch(0, 64, 9001ULL);
    BatchBuffers d_ref(64), d_1t(64);
    d_ref.a = d_1t.a = sb.a;
    d_ref.b = d_1t.b = sb.b;
    d_ref.c = d_1t.c = sb.c;
    d_ref.d = d_1t.d = sb.d;
    d_ref.solve();
    solve_batch_double_omp(64, d_1t.a.data(), d_1t.b.data(), d_1t.c.data(), d_1t.d.data(),
                           d_1t.re[0].data(), d_1t.re[1].data(), d_1t.re[2].data(), d_1t.re[3].data(),
                           d_1t.im[0].data(), d_1t.im[1].data(), d_1t.im[2].data(), d_1t.im[3].data(),
                           16);
    omp_set_num_threads(prev_threads);
    for (std::size_t i = 0; i < 64; ++i) {
      for (int k = 0; k < 4; ++k) {
        CHECK_EQ(d_1t.re[k][i], d_ref.re[k][i]);
        CHECK_EQ(d_1t.im[k][i], d_ref.im[k][i]);
      }
    }
  }
#endif
}

static volatile double g_bench_sink = 0.0;

static void run_batch_benchmark() {
  using clk = std::chrono::steady_clock;
  const char* names[4] = {"A", "B", "C", "F"};
  const int sample_ids[4] = {0, 1, 2, 5};
  const std::size_t N = 1000000;
  const int runs = 10;

  auto stats = [](const std::vector<double>& v) {
    double m = 0.0;
    for (double x : v) m += x;
    m /= static_cast<double>(v.size());
    double var = 0.0;
    for (double x : v) var += (x - m) * (x - m);
    double se = std::sqrt(var / static_cast<double>(v.size() * (v.size() - 1)));
    return std::pair<double, double>(m, se);
  };

  std::cout << "\n=== M3 Batch Benchmark (10 x 1e6 quartics"
#ifdef _OPENMP
            << ", OpenMP max_threads=" << omp_get_max_threads()
#else
            << ", OpenMP OFF"
#endif
            << ") ===\n";

  BatchBuffers buf_d(N);
  BatchRealBuffers buf_r(N);
  BatchFloatBuffers buf_f(N);

  std::vector<double> sc_re0(N), sc_re1(N), sc_re2(N), sc_re3(N);
  std::vector<double> sc_im0(N), sc_im1(N), sc_im2(N), sc_im3(N);
  std::vector<int> sc_nr(N);
  std::vector<float> scf_re0(N), scf_re1(N), scf_re2(N), scf_re3(N);
  std::vector<float> scf_im0(N), scf_im1(N), scf_im2(N), scf_im3(N);

  const quartic<double> solver_d;
  const quartic<float> solver_f;

  for (int si = 0; si < 4; ++si) {
    int s = sample_ids[si];
    std::mt19937_64 rng(2026ULL + static_cast<uint64_t>(s) * 131ULL);
    std::uniform_real_distribution<double> u(-0.5, 0.5);

    for (std::size_t i = 0; i < N; ++i) {
      double av, bv, cv, dv;
      if (s == 0) {
        double r0 = u(rng), r1 = u(rng), r2 = u(rng), r3 = u(rng);
        double s1 = r0 + r1, p1 = r0 * r1, s2 = r2 + r3, p2 = r2 * r3;
        av = -(s1 + s2); bv = p1 + s1 * s2 + p2; cv = -(p1 * s2 + p2 * s1); dv = p1 * p2;
      } else if (s == 1) {
        double r0 = u(rng), r1 = u(rng), x = u(rng), y = u(rng);
        double s1 = r0 + r1, p1 = r0 * r1, s2 = 2.0 * x, p2 = x * x + y * y;
        av = -(s1 + s2); bv = p1 + s1 * s2 + p2; cv = -(p1 * s2 + p2 * s1); dv = p1 * p2;
      } else if (s == 2) {
        double x1 = u(rng), y1 = u(rng), x2 = u(rng), y2 = u(rng);
        double s1 = 2.0 * x1, p1 = x1 * x1 + y1 * y1, s2 = 2.0 * x2, p2 = x2 * x2 + y2 * y2;
        av = -(s1 + s2); bv = p1 + s1 * s2 + p2; cv = -(p1 * s2 + p2 * s1); dv = p1 * p2;
      } else {
        av = u(rng); bv = u(rng); cv = u(rng); dv = u(rng);
      }
      buf_d.set_poly(i, av, bv, cv, dv);
      buf_r.set_poly(i, av, bv, cv, dv);
      buf_f.set_poly(i, static_cast<float>(av), static_cast<float>(bv),
                     static_cast<float>(cv), static_cast<float>(dv));
    }

    // Warmup
    buf_d.solve();
    buf_r.solve();
    buf_f.solve();

    std::vector<double> t_sc_d, t_b_d, t_omp_d;
    std::vector<double> t_sc_r, t_b_r, t_omp_r;
    std::vector<double> t_sc_f, t_b_f, t_omp_f;

    for (int r = 0; r < runs; ++r) {
      // 1. FP64 complex: scalar vs batch vs OMP
      auto t0 = clk::now();
      double acc = 0.0;
      for (std::size_t i = 0; i < N; ++i) {
        cd roots[4];
        solver_d.solve_monic(buf_d.a[i], buf_d.b[i], buf_d.c[i], buf_d.d[i], roots);
        sc_re0[i] = roots[0].real(); sc_im0[i] = roots[0].imag();
        sc_re1[i] = roots[1].real(); sc_im1[i] = roots[1].imag();
        sc_re2[i] = roots[2].real(); sc_im2[i] = roots[2].imag();
        sc_re3[i] = roots[3].real(); sc_im3[i] = roots[3].imag();
        acc += roots[0].real();
      }
      auto t1 = clk::now();
      g_bench_sink = acc;
      t_sc_d.push_back(std::chrono::duration<double, std::nano>(t1 - t0).count() / static_cast<double>(N));

      auto t2 = clk::now();
      buf_d.solve();
      auto t3 = clk::now();
      acc = 0.0;
      for (std::size_t i = 0; i < N; i += 1024) acc += buf_d.re[0][i];
      g_bench_sink = acc;
      t_b_d.push_back(std::chrono::duration<double, std::nano>(t3 - t2).count() / static_cast<double>(N));

      auto t4 = clk::now();
      solve_batch_double_omp(N, buf_d.a.data(), buf_d.b.data(), buf_d.c.data(), buf_d.d.data(),
                             buf_d.re[0].data(), buf_d.re[1].data(), buf_d.re[2].data(), buf_d.re[3].data(),
                             buf_d.im[0].data(), buf_d.im[1].data(), buf_d.im[2].data(), buf_d.im[3].data());
      auto t5 = clk::now();
      acc = 0.0;
      for (std::size_t i = 0; i < N; i += 1024) acc += buf_d.re[0][i];
      g_bench_sink = acc;
      t_omp_d.push_back(std::chrono::duration<double, std::nano>(t5 - t4).count() / static_cast<double>(N));

      // 2. FP64 real-only: scalar vs batch vs OMP
      auto tr0 = clk::now();
      acc = 0.0;
      for (std::size_t i = 0; i < N; ++i) {
        double rr[4] = {0.0, 0.0, 0.0, 0.0};
        int nr = solver_d.solve_monic_real(buf_r.a[i], buf_r.b[i], buf_r.c[i], buf_r.d[i], rr);
        sc_re0[i] = rr[0]; sc_re1[i] = rr[1]; sc_re2[i] = rr[2]; sc_re3[i] = rr[3];
        sc_nr[i] = nr;
        acc += rr[0];
      }
      auto tr1 = clk::now();
      g_bench_sink = acc;
      t_sc_r.push_back(std::chrono::duration<double, std::nano>(tr1 - tr0).count() / static_cast<double>(N));

      auto tr2 = clk::now();
      buf_r.solve();
      auto tr3 = clk::now();
      acc = 0.0;
      for (std::size_t i = 0; i < N; i += 1024) acc += buf_r.r[0][i];
      g_bench_sink = acc;
      t_b_r.push_back(std::chrono::duration<double, std::nano>(tr3 - tr2).count() / static_cast<double>(N));

      auto tr4 = clk::now();
      solve_batch_real_double_omp(N, buf_r.a.data(), buf_r.b.data(), buf_r.c.data(), buf_r.d.data(),
                                  buf_r.r[0].data(), buf_r.r[1].data(), buf_r.r[2].data(), buf_r.r[3].data(),
                                  buf_r.nreal.data());
      auto tr5 = clk::now();
      acc = 0.0;
      for (std::size_t i = 0; i < N; i += 1024) acc += buf_r.r[0][i];
      g_bench_sink = acc;
      t_omp_r.push_back(std::chrono::duration<double, std::nano>(tr5 - tr4).count() / static_cast<double>(N));

      // 3. FP32 complex: scalar vs batch vs OMP
      auto tf0 = clk::now();
      double acc_f = 0.0;
      for (std::size_t i = 0; i < N; ++i) {
        cf roots[4];
        solver_f.solve_monic(buf_f.a[i], buf_f.b[i], buf_f.c[i], buf_f.d[i], roots);
        scf_re0[i] = roots[0].real(); scf_im0[i] = roots[0].imag();
        scf_re1[i] = roots[1].real(); scf_im1[i] = roots[1].imag();
        scf_re2[i] = roots[2].real(); scf_im2[i] = roots[2].imag();
        scf_re3[i] = roots[3].real(); scf_im3[i] = roots[3].imag();
        acc_f += roots[0].real();
      }
      auto tf1 = clk::now();
      g_bench_sink = acc_f;
      t_sc_f.push_back(std::chrono::duration<double, std::nano>(tf1 - tf0).count() / static_cast<double>(N));

      auto tf2 = clk::now();
      buf_f.solve();
      auto tf3 = clk::now();
      acc_f = 0.0;
      for (std::size_t i = 0; i < N; i += 1024) acc_f += buf_f.re[0][i];
      g_bench_sink = acc_f;
      t_b_f.push_back(std::chrono::duration<double, std::nano>(tf3 - tf2).count() / static_cast<double>(N));

      auto tf4 = clk::now();
      solve_batch_float_omp(N, buf_f.a.data(), buf_f.b.data(), buf_f.c.data(), buf_f.d.data(),
                            buf_f.re[0].data(), buf_f.re[1].data(), buf_f.re[2].data(), buf_f.re[3].data(),
                            buf_f.im[0].data(), buf_f.im[1].data(), buf_f.im[2].data(), buf_f.im[3].data());
      auto tf5 = clk::now();
      acc_f = 0.0;
      for (std::size_t i = 0; i < N; i += 1024) acc_f += buf_f.re[0][i];
      g_bench_sink = acc_f;
      t_omp_f.push_back(std::chrono::duration<double, std::nano>(tf5 - tf4).count() / static_cast<double>(N));
    }

    auto [ms_d, ses_d] = stats(t_sc_d);
    auto [mb_d, seb_d] = stats(t_b_d);
    auto [mo_d, seo_d] = stats(t_omp_d);
    auto [ms_r, ses_r] = stats(t_sc_r);
    auto [mb_r, seb_r] = stats(t_b_r);
    auto [mo_r, seo_r] = stats(t_omp_r);
    auto [ms_f, ses_f] = stats(t_sc_f);
    auto [mb_f, seb_f] = stats(t_b_f);
    auto [mo_f, seo_f] = stats(t_omp_f);

    double fb_d = 100.0 * static_cast<double>(buf_d.solve_with_stats()) / static_cast<double>(N);
    double fb_r = 100.0 * static_cast<double>(buf_r.solve_with_stats()) / static_cast<double>(N);
    double fb_f = 100.0 * static_cast<double>(buf_f.solve_with_stats()) / static_cast<double>(N);

    std::cout << "Sample " << names[si] << ":\n"
              << "  FP64 complex | scalar=" << std::fixed << std::setprecision(2) << ms_d << "+-" << ses_d
              << " ns | batch=" << mb_d << "+-" << seb_d << " ns (" << (ms_d / mb_d) << "x)"
              << " | omp=" << mo_d << "+-" << seo_d << " ns (" << (mb_d / mo_d) << "x vs 1T, "
              << (ms_d / mo_d) << "x vs sc) | fb=" << fb_d << "%\n"
              << "  FP64 real    | scalar=" << ms_r << "+-" << ses_r
              << " ns | batch=" << mb_r << "+-" << seb_r << " ns (" << (ms_r / mb_r) << "x)"
              << " | omp=" << mo_r << "+-" << seo_r << " ns (" << (mb_r / mo_r) << "x vs 1T, "
              << (ms_r / mo_r) << "x vs sc) | fb=" << fb_r << "%\n"
              << "  FP32 complex | scalar=" << ms_f << "+-" << ses_f
              << " ns | batch=" << mb_f << "+-" << seb_f << " ns (" << (ms_f / mb_f) << "x vs f32-sc, "
              << (mb_d / mb_f) << "x vs f64-batch)"
              << " | omp=" << mo_f << "+-" << seo_f << " ns (" << (mb_f / mo_f) << "x vs 1T, "
              << (ms_f / mo_f) << "x vs sc) | fb=" << fb_f << "%\n";
  }
}

int main(int argc, char** argv) {
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--bench") == 0) {
      run_batch_benchmark();
      return 0;
    }
  }
  return qtest::run_all(argc, argv);
}
