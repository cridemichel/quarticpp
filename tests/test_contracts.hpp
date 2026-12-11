#ifndef QUARTICPP_TEST_CONTRACTS_HPP
#define QUARTICPP_TEST_CONTRACTS_HPP

#include "test_datasets.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <vector>

namespace qtest {
namespace contracts {

using cd = data::cd;
using cf = data::cf;

// Canonical reference adapters wrapping quartic<double> / quartic<float>
struct ScalarMonicDoubleAdapter {
  void solve_many(std::size_t n,
                  const double* a, const double* b, const double* c, const double* d,
                  double* re0, double* re1, double* re2, double* re3,
                  double* im0, double* im1, double* im2, double* im3) const {
    quartic<double> solver;
    for (std::size_t i = 0; i < n; ++i) {
      cd r[4];
      solver.solve_monic(a[i], b[i], c[i], d[i], r);
      re0[i] = r[0].real(); im0[i] = r[0].imag();
      re1[i] = r[1].real(); im1[i] = r[1].imag();
      re2[i] = r[2].real(); im2[i] = r[2].imag();
      re3[i] = r[3].real(); im3[i] = r[3].imag();
    }
  }
};

struct ScalarFindRootsDoubleAdapter {
  void solve_many(std::size_t n,
                  const double* a, const double* b, const double* c, const double* d,
                  double* re0, double* re1, double* re2, double* re3,
                  double* im0, double* im1, double* im2, double* im3) const {
    quartic<double> solver;
    for (std::size_t i = 0; i < n; ++i) {
      pvector<double, 5> cpv;
      cpv << d[i], c[i], b[i], a[i], 1.0;
      solver.set_coeff(cpv);
      pvector<cd, 4> r;
      solver.find_roots(r);
      re0[i] = r.v[0].real(); im0[i] = r.v[0].imag();
      re1[i] = r.v[1].real(); im1[i] = r.v[1].imag();
      re2[i] = r.v[2].real(); im2[i] = r.v[2].imag();
      re3[i] = r.v[3].real(); im3[i] = r.v[3].imag();
    }
  }
};

struct ScalarMonicRealDoubleAdapter {
  void solve_many_real(std::size_t n,
                       const double* a, const double* b, const double* c, const double* d,
                       double* r0, double* r1, double* r2, double* r3,
                       int* nreal) const {
    quartic<double> solver;
    for (std::size_t i = 0; i < n; ++i) {
      double rr[4] = {0.0, 0.0, 0.0, 0.0};
      int nr = solver.solve_monic_real(a[i], b[i], c[i], d[i], rr);
      nreal[i] = nr;
      r0[i] = rr[0];
      r1[i] = rr[1];
      r2[i] = rr[2];
      r3[i] = rr[3];
    }
  }
};

struct ScalarMonicFloatAdapter {
  void solve_many_float(std::size_t n,
                        const float* a, const float* b, const float* c, const float* d,
                        float* re0, float* re1, float* re2, float* re3,
                        float* im0, float* im1, float* im2, float* im3) const {
    quartic<float> solver;
    for (std::size_t i = 0; i < n; ++i) {
      cf r[4];
      solver.solve_monic(a[i], b[i], c[i], d[i], r);
      re0[i] = r[0].real(); im0[i] = r[0].imag();
      re1[i] = r[1].real(); im1[i] = r[1].imag();
      re2[i] = r[2].real(); im2[i] = r[2].imag();
      re3[i] = r[3].real(); im3[i] = r[3].imag();
    }
  }
};

// ============================================================================
// 1. Table 1 (Cases 1-24) Contract
// ============================================================================
template <class Adapter>
inline void run_table1_contract(const Adapter& adapter,
                                bool include_accuracytest_variants = false) {
  auto cases = data::build_table1_24_cases(include_accuracytest_variants);
  const std::size_t n = cases.size();
  std::vector<double> a(n), b(n), c(n), d(n);
  std::vector<double> re0(n), re1(n), re2(n), re3(n);
  std::vector<double> im0(n), im1(n), im2(n), im3(n);
  for (std::size_t i = 0; i < n; ++i) {
    a[i] = cases[i].monic[0];
    b[i] = cases[i].monic[1];
    c[i] = cases[i].monic[2];
    d[i] = cases[i].monic[3];
  }
  adapter.solve_many(n, a.data(), b.data(), c.data(), d.data(),
                     re0.data(), re1.data(), re2.data(), re3.data(),
                     im0.data(), im1.data(), im2.data(), im3.data());
  for (std::size_t i = 0; i < n; ++i) {
    pvector<cd, 4> r;
    r.v[0] = cd(re0[i], im0[i]);
    r.v[1] = cd(re1[i], im1[i]);
    r.v[2] = cd(re2[i], im2[i]);
    r.v[3] = cd(re3[i], im3[i]);
    CHECK(qtest::all_roots_finite<double>(r));
    double err = qtest::max_root_rel_error<double>(r, cases[i].expected);
    if (err > cases[i].max_rel_tol) {
      std::cerr << "  Table 1 Case " << cases[i].id << " max rel err = " << err
                << " > tol " << cases[i].max_rel_tol << "\n";
    }
    CHECK_LE(err, cases[i].max_rel_tol);
    if (cases[i].check_vieta) {
      std::array<cd, 5> cc = {cases[i].monic[3], cases[i].monic[2],
                              cases[i].monic[1], cases[i].monic[0], 1.0};
      CHECK_LE(qtest::vieta_backward_error<double>(cc, r), 1e-12);
    }
  }
}

// ============================================================================
// 2. Degenerate & Extreme Edge-Cases Contract
// ============================================================================
template <class Adapter>
inline void run_edge_cases_contract(const Adapter& adapter) {
  auto edges = data::build_edge_cases();
  const std::size_t n = edges.size();
  std::vector<double> a(n), b(n), c(n), d(n);
  std::vector<double> re0(n), re1(n), re2(n), re3(n);
  std::vector<double> im0(n), im1(n), im2(n), im3(n);
  for (std::size_t i = 0; i < n; ++i) {
    a[i] = edges[i].monic[0];
    b[i] = edges[i].monic[1];
    c[i] = edges[i].monic[2];
    d[i] = edges[i].monic[3];
  }
  adapter.solve_many(n, a.data(), b.data(), c.data(), d.data(),
                     re0.data(), re1.data(), re2.data(), re3.data(),
                     im0.data(), im1.data(), im2.data(), im3.data());
  for (std::size_t i = 0; i < n; ++i) {
    pvector<cd, 4> r;
    r.v[0] = cd(re0[i], im0[i]);
    r.v[1] = cd(re1[i], im1[i]);
    r.v[2] = cd(re2[i], im2[i]);
    r.v[3] = cd(re3[i], im3[i]);
    CHECK(qtest::all_roots_finite<double>(r));
    CHECK_LE(qtest::max_root_rel_error<double>(r, edges[i].expected), edges[i].max_rel_tol);
  }
}

// ============================================================================
// 3. 6M-Root Statistical Stability Contract (Samples A-F)
// ============================================================================
template <class Adapter>
inline void run_6m_stability_contract(const Adapter& adapter,
                                      std::size_t n_per_sample = 250000,
                                      const double f12_limits[6] = data::kDefaultF12Limits,
                                      bool print_summary = false,
                                      const char* label = "") {
  const double thresh[6] = {1e-14, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4};
  if (print_summary) {
    std::cout << "=== 6M-Root Stability Contract (" << label
              << ", N=" << n_per_sample << "/sample) ===\n";
  }

  std::vector<double> re0(n_per_sample), re1(n_per_sample), re2(n_per_sample), re3(n_per_sample);
  std::vector<double> im0(n_per_sample), im1(n_per_sample), im2(n_per_sample), im3(n_per_sample);

  for (int s = 0; s < 6; ++s) {
    auto batch = data::generate_sample_batch(s, n_per_sample);
    adapter.solve_many(n_per_sample,
                       batch.a.data(), batch.b.data(), batch.c.data(), batch.d.data(),
                       re0.data(), re1.data(), re2.data(), re3.data(),
                       im0.data(), im1.data(), im2.data(), im3.data());

    long long nonfinite = 0;
    long long exact_cnt = 0;
    long long gt[6] = {0, 0, 0, 0, 0, 0};
    double max_err = 0.0;

    for (std::size_t i = 0; i < n_per_sample; ++i) {
      cd r[4] = {cd(re0[i], im0[i]), cd(re1[i], im1[i]),
                 cd(re2[i], im2[i]), cd(re3[i], im3[i])};
      bool ok = true;
      for (int k = 0; k < 4; ++k) {
        if (!std::isfinite(r[k].real()) || !std::isfinite(r[k].imag())) {
          ++nonfinite;
          ok = false;
        }
      }
      if (!ok) continue;

      double errs[4];
      if (batch.has_exact_roots) {
        data::match_errors_4<double>(r, batch.exact_roots[i].data(), errs);
      } else {
        data::vieta_rel_errors_4<double>(batch.a[i], batch.b[i], batch.c[i], batch.d[i], r, errs);
      }
      for (int k = 0; k < 4; ++k) {
        if (errs[k] == 0.0) ++exact_cnt;
        if (errs[k] > max_err) max_err = errs[k];
        for (int t = 0; t < 6; ++t) {
          if (errs[k] > thresh[t]) ++gt[t];
        }
      }
    }

    const double denom = 4.0 * static_cast<double>(n_per_sample);
    const double f12 = static_cast<double>(gt[1]) / denom;
    if (print_summary) {
      std::cout << "Sample " << data::kSampleNames[s]
                << " | nonfin=" << nonfinite
                << " | exact=" << std::fixed << std::setprecision(4) << (exact_cnt / denom)
                << " | max=" << std::scientific << std::setprecision(2) << max_err
                << " | F(>1e-12)=" << f12
                << " | F(>1e-10)=" << (gt[2] / denom)
                << " | F(>1e-6)=" << (gt[4] / denom) << "\n";
    }
    CHECK_EQ(nonfinite, 0LL);
    CHECK_EQ(gt[4], 0LL);  // Gate G2: F(>1e-6) == 0
    CHECK_LE(f12, f12_limits[s]);
  }
}

// ============================================================================
// 4. Differential Oracle Contract (Compare Any Adapter vs Reference Adapter)
// ============================================================================
template <class Adapter, class RefAdapter = ScalarMonicDoubleAdapter>
inline void run_differential_contract(const Adapter& adapter,
                                      const RefAdapter& ref_adapter = RefAdapter{},
                                      std::size_t n_per_sample = 500,
                                      double max_diff_tol = 1e-10) {
  const int sample_ids[4] = {0, 1, 2, 5};
  for (int s : sample_ids) {
    auto batch = data::generate_sample_batch(s, n_per_sample, 9900ULL);
    std::vector<double> re0(n_per_sample), re1(n_per_sample), re2(n_per_sample), re3(n_per_sample);
    std::vector<double> im0(n_per_sample), im1(n_per_sample), im2(n_per_sample), im3(n_per_sample);
    std::vector<double> rre0(n_per_sample), rre1(n_per_sample), rre2(n_per_sample), rre3(n_per_sample);
    std::vector<double> rim0(n_per_sample), rim1(n_per_sample), rim2(n_per_sample), rim3(n_per_sample);

    adapter.solve_many(n_per_sample,
                       batch.a.data(), batch.b.data(), batch.c.data(), batch.d.data(),
                       re0.data(), re1.data(), re2.data(), re3.data(),
                       im0.data(), im1.data(), im2.data(), im3.data());
    ref_adapter.solve_many(n_per_sample,
                           batch.a.data(), batch.b.data(), batch.c.data(), batch.d.data(),
                           rre0.data(), rre1.data(), rre2.data(), rre3.data(),
                           rim0.data(), rim1.data(), rim2.data(), rim3.data());

    double worst = 0.0;
    for (std::size_t i = 0; i < n_per_sample; ++i) {
      pvector<cd, 4> got;
      got.v[0] = cd(re0[i], im0[i]);
      got.v[1] = cd(re1[i], im1[i]);
      got.v[2] = cd(re2[i], im2[i]);
      got.v[3] = cd(re3[i], im3[i]);
      std::array<cd, 4> ref = {cd(rre0[i], rim0[i]), cd(rre1[i], rim1[i]),
                               cd(rre2[i], rim2[i]), cd(rre3[i], rim3[i])};
      CHECK(qtest::all_roots_finite<double>(got));
      double err = qtest::max_root_rel_error<double>(got, ref);
      if (err > worst) worst = err;
    }
    CHECK_LE(worst, max_diff_tol);
  }
}

// ============================================================================
// 5. Real-Roots-Only Contract (Count & Sorted Values Match Canonical Solver)
// ============================================================================
template <class RealAdapter, class RefRealAdapter = ScalarMonicRealDoubleAdapter>
inline void run_real_only_contract(const RealAdapter& adapter,
                                   const RefRealAdapter& ref_adapter = RefRealAdapter{},
                                   std::size_t n_per_sample = 500,
                                   double max_diff_tol = 1e-10) {
  auto verify_batch = [&](const std::vector<double>& a, const std::vector<double>& b,
                          const std::vector<double>& c, const std::vector<double>& d,
                          double tol) {
    const std::size_t n = a.size();
    std::vector<double> r0(n), r1(n), r2(n), r3(n);
    std::vector<double> rr0(n), rr1(n), rr2(n), rr3(n);
    std::vector<int> nr(n), rnr(n);
    adapter.solve_many_real(n, a.data(), b.data(), c.data(), d.data(),
                            r0.data(), r1.data(), r2.data(), r3.data(), nr.data());
    ref_adapter.solve_many_real(n, a.data(), b.data(), c.data(), d.data(),
                                rr0.data(), rr1.data(), rr2.data(), rr3.data(), rnr.data());
    double worst = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      CHECK(nr[i] >= 0 && nr[i] <= 4);
      CHECK_EQ(nr[i], rnr[i]);
      if (nr[i] != rnr[i]) continue;
      const int count = (nr[i] > 4) ? 4 : ((nr[i] < 0) ? 0 : nr[i]);
      double got[4] = {r0[i], r1[i], r2[i], r3[i]};
      double ref[4] = {rr0[i], rr1[i], rr2[i], rr3[i]};
      auto sort_small = [](double* arr, int m) {
        for (int p = 1; p < m; ++p) {
          double key = arr[p];
          int q = p - 1;
          while (q >= 0 && arr[q] > key) {
            arr[q + 1] = arr[q];
            --q;
          }
          arr[q + 1] = key;
        }
      };
      sort_small(got, count);
      sort_small(ref, count);
      for (int k = 0; k < count; ++k) {
        CHECK(std::isfinite(got[k]));
        double ae = std::abs(ref[k]);
        double err = (ae == 0.0) ? std::abs(got[k] - ref[k]) : std::abs(got[k] - ref[k]) / ae;
        if (err > worst) worst = err;
      }
    }
    CHECK_LE(worst, tol);
  };

  // Edge cases
  {
    auto edges = data::build_edge_cases();
    std::vector<double> a(edges.size()), b(edges.size()), c(edges.size()), d(edges.size());
    for (std::size_t i = 0; i < edges.size(); ++i) {
      a[i] = edges[i].monic[0];
      b[i] = edges[i].monic[1];
      c[i] = edges[i].monic[2];
      d[i] = edges[i].monic[3];
    }
    verify_batch(a, b, c, d, 1e-4);
  }

  // Table 1 (Cases 1-24)
  {
    auto t1 = data::build_table1_24_cases(false);
    std::vector<double> a(t1.size()), b(t1.size()), c(t1.size()), d(t1.size());
    for (std::size_t i = 0; i < t1.size(); ++i) {
      a[i] = t1[i].monic[0];
      b[i] = t1[i].monic[1];
      c[i] = t1[i].monic[2];
      d[i] = t1[i].monic[3];
    }
    verify_batch(a, b, c, d, 5e-6);
  }

  // Random Samples A, B, C, F
  const int sample_ids[4] = {0, 1, 2, 5};
  for (int s : sample_ids) {
    auto batch = data::generate_sample_batch(s, n_per_sample, 8800ULL);
    verify_batch(batch.a, batch.b, batch.c, batch.d, max_diff_tol);
  }
}

// ============================================================================
// 6. FP32 Differential Oracle Contract (vs quartic<float>::solve_monic)
// ============================================================================
template <class FloatAdapter, class RefFloatAdapter = ScalarMonicFloatAdapter>
inline void run_float_differential_contract(const FloatAdapter& adapter,
                                            const RefFloatAdapter& ref_adapter = RefFloatAdapter{},
                                            std::size_t n_per_sample = 500,
                                            float max_diff_tol = 1e-3f) {
  const int sample_ids[4] = {0, 1, 2, 5};
  for (int s : sample_ids) {
    auto db = data::generate_sample_batch(s, n_per_sample, 7700ULL);
    std::vector<float> a(n_per_sample), b(n_per_sample), c(n_per_sample), d(n_per_sample);
    for (std::size_t i = 0; i < n_per_sample; ++i) {
      a[i] = static_cast<float>(db.a[i]);
      b[i] = static_cast<float>(db.b[i]);
      c[i] = static_cast<float>(db.c[i]);
      d[i] = static_cast<float>(db.d[i]);
    }
    std::vector<float> re0(n_per_sample), re1(n_per_sample), re2(n_per_sample), re3(n_per_sample);
    std::vector<float> im0(n_per_sample), im1(n_per_sample), im2(n_per_sample), im3(n_per_sample);
    std::vector<float> rre0(n_per_sample), rre1(n_per_sample), rre2(n_per_sample), rre3(n_per_sample);
    std::vector<float> rim0(n_per_sample), rim1(n_per_sample), rim2(n_per_sample), rim3(n_per_sample);

    adapter.solve_many_float(n_per_sample, a.data(), b.data(), c.data(), d.data(),
                             re0.data(), re1.data(), re2.data(), re3.data(),
                             im0.data(), im1.data(), im2.data(), im3.data());
    ref_adapter.solve_many_float(n_per_sample, a.data(), b.data(), c.data(), d.data(),
                                 rre0.data(), rre1.data(), rre2.data(), rre3.data(),
                                 rim0.data(), rim1.data(), rim2.data(), rim3.data());

    long long nonfinite = 0;
    float worst = 0.0f;
    for (std::size_t i = 0; i < n_per_sample; ++i) {
      pvector<cf, 4> got;
      got.v[0] = cf(re0[i], im0[i]);
      got.v[1] = cf(re1[i], im1[i]);
      got.v[2] = cf(re2[i], im2[i]);
      got.v[3] = cf(re3[i], im3[i]);
      if (!qtest::all_roots_finite<float>(got)) {
        ++nonfinite;
        continue;
      }
      std::array<cf, 4> ref = {cf(rre0[i], rim0[i]), cf(rre1[i], rim1[i]),
                               cf(rre2[i], rim2[i]), cf(rre3[i], rim3[i])};
      float err = qtest::max_root_rel_error<float>(got, ref);
      if (err > worst) worst = err;
    }
    CHECK_EQ(nonfinite, 0LL);
    CHECK_LE(worst, max_diff_tol);
  }
}

}  // namespace contracts
}  // namespace qtest

#endif  // QUARTICPP_TEST_CONTRACTS_HPP
