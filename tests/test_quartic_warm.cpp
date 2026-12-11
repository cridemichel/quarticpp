#include "test_contracts.hpp"
#include "../quartic_warm.hpp"
#include "../quartic_batch.hpp"

#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <vector>

using cd = std::complex<double>;
using cf = std::complex<float>;
using cld = std::complex<long double>;

namespace {

// ============================================================================
// Adapters for M1 Shared Contracts
// ============================================================================
struct WarmColdDoubleAdapter {
  void solve_many(std::size_t n,
                  const double* a, const double* b, const double* c, const double* d,
                  double* re0, double* re1, double* re2, double* re3,
                  double* im0, double* im1, double* im2, double* im3) const {
    for (std::size_t i = 0; i < n; ++i) {
      QuarticFactorHint<double> hint;
      cd r[4];
      (void)solve_monic_warm(a[i], b[i], c[i], d[i], r, hint);
      re0[i] = r[0].real(); im0[i] = r[0].imag();
      re1[i] = r[1].real(); im1[i] = r[1].imag();
      re2[i] = r[2].real(); im2[i] = r[2].imag();
      re3[i] = r[3].real(); im3[i] = r[3].imag();
    }
  }
};

struct WarmSharedHintDoubleAdapter {
  void solve_many(std::size_t n,
                  const double* a, const double* b, const double* c, const double* d,
                  double* re0, double* re1, double* re2, double* re3,
                  double* im0, double* im1, double* im2, double* im3) const {
    QuarticFactorHint<double> hint;
    for (std::size_t i = 0; i < n; ++i) {
      cd r[4];
      (void)solve_monic_warm(a[i], b[i], c[i], d[i], r, hint);
      re0[i] = r[0].real(); im0[i] = r[0].imag();
      re1[i] = r[1].real(); im1[i] = r[1].imag();
      re2[i] = r[2].real(); im2[i] = r[2].imag();
      re3[i] = r[3].real(); im3[i] = r[3].imag();
    }
  }
};

// Seeds a slightly perturbed hint before solving the true polynomial so almost
// every solve in the contract exercises the warm-hit NR fast path.
struct WarmPerturbedDoubleAdapter {
  double delta = 1e-6;
  mutable std::size_t hits = 0;
  mutable std::size_t total = 0;

  explicit WarmPerturbedDoubleAdapter(double d_val = 1e-6) : delta(d_val) {}

  void solve_many(std::size_t n,
                  const double* a, const double* b, const double* c, const double* d,
                  double* re0, double* re1, double* re2, double* re3,
                  double* im0, double* im1, double* im2, double* im3) const {
    std::mt19937_64 rng(13579ULL);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    for (std::size_t i = 0; i < n; ++i) {
      QuarticFactorHint<double> hint;
      cd r_seed[4];
      const double pa = a[i] * (1.0 + delta * u(rng));
      const double pb = b[i] * (1.0 + delta * u(rng));
      const double pc = c[i] * (1.0 + delta * u(rng));
      const double pd = d[i] * (1.0 + delta * u(rng));
      (void)solve_monic_warm(pa, pb, pc, pd, r_seed, hint);

      cd r[4];
      bool hit = solve_monic_warm(a[i], b[i], c[i], d[i], r, hint);
      if (hit) ++hits;
      ++total;
      re0[i] = r[0].real(); im0[i] = r[0].imag();
      re1[i] = r[1].real(); im1[i] = r[1].imag();
      re2[i] = r[2].real(); im2[i] = r[2].imag();
      re3[i] = r[3].real(); im3[i] = r[3].imag();
    }
  }
};

struct WarmRealColdAdapter {
  void solve_many_real(std::size_t n,
                       const double* a, const double* b, const double* c, const double* d,
                       double* r0, double* r1, double* r2, double* r3,
                       int* nreal) const {
    for (std::size_t i = 0; i < n; ++i) {
      QuarticFactorHint<double> hint;
      double rr[4] = {0.0, 0.0, 0.0, 0.0};
      bool hit = true;
      int nr = solve_monic_real_warm(a[i], b[i], c[i], d[i], rr, hint, &hit);
      CHECK(!hit);
      nreal[i] = nr;
      r0[i] = rr[0]; r1[i] = rr[1]; r2[i] = rr[2]; r3[i] = rr[3];
    }
  }
};

struct WarmRealPerturbedAdapter {
  double delta = 1e-6;
  mutable std::size_t hits = 0;
  mutable std::size_t total = 0;

  void solve_many_real(std::size_t n,
                       const double* a, const double* b, const double* c, const double* d,
                       double* r0, double* r1, double* r2, double* r3,
                       int* nreal) const {
    std::mt19937_64 rng(24680ULL);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    for (std::size_t i = 0; i < n; ++i) {
      QuarticFactorHint<double> hint;
      double r_seed[4] = {0.0, 0.0, 0.0, 0.0};
      const double pa = a[i] * (1.0 + delta * u(rng));
      const double pb = b[i] * (1.0 + delta * u(rng));
      const double pc = c[i] * (1.0 + delta * u(rng));
      const double pd = d[i] * (1.0 + delta * u(rng));
      (void)solve_monic_real_warm(pa, pb, pc, pd, r_seed, hint);

      double rr[4] = {0.0, 0.0, 0.0, 0.0};
      bool hit = false;
      int nr = solve_monic_real_warm(a[i], b[i], c[i], d[i], rr, hint, &hit);
      if (hit) ++hits;
      ++total;
      nreal[i] = nr;
      r0[i] = rr[0]; r1[i] = rr[1]; r2[i] = rr[2]; r3[i] = rr[3];
    }
  }
};

struct WarmFloatAdapter {
  void solve_many_float(std::size_t n,
                        const float* a, const float* b, const float* c, const float* d,
                        float* re0, float* re1, float* re2, float* re3,
                        float* im0, float* im1, float* im2, float* im3) const {
    QuarticFactorHint<float> hint;
    for (std::size_t i = 0; i < n; ++i) {
      cf r[4];
      (void)solve_monic_warm(a[i], b[i], c[i], d[i], r, hint);
      re0[i] = r[0].real(); im0[i] = r[0].imag();
      re1[i] = r[1].real(); im1[i] = r[1].imag();
      re2[i] = r[2].real(); im2[i] = r[2].imag();
      re3[i] = r[3].real(); im3[i] = r[3].imag();
    }
  }
};

template <class T>
bool bitwise_equal(const T& a, const T& b) {
  return std::memcmp(&a, &b, sizeof(T)) == 0;
}

template <class T, std::size_t N>
bool bitwise_equal_array(const T (&a)[N], const T (&b)[N]) {
  return std::memcmp(a, b, sizeof(a)) == 0;
}

}  // namespace

// ============================================================================
// 1. M1 Shared Contracts: Table 1, Edge Cases, Differential, Real-Only, FP32
// ============================================================================
TEST_CASE("warm_m1_shared_contracts_cold_shared_and_perturbed") {
  WarmColdDoubleAdapter cold_adapter;
  WarmSharedHintDoubleAdapter shared_adapter;
  WarmPerturbedDoubleAdapter perturbed_adapter(1e-6);

  qtest::contracts::run_table1_contract(cold_adapter, true);
  qtest::contracts::run_table1_contract(shared_adapter, true);

  // Warm-perturbed Table 1 (Cases 1-24): seed hint from a 1e-6-perturbed neighbor,
  // then solve the exact Table 1 case warm. Verify backward stability (Vieta <= 1e-12)
  // and root accuracy within max(table1_tol, 1e-12) (Case 18 has Wilkinson cond ~8800,
  // so 0.17-ULP backward error from a non-integer perturbed seed yields up to ~5e-13).
  {
    auto cases = qtest::data::build_table1_24_cases(false);
    std::mt19937_64 rng(13579ULL);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    std::size_t hits = 0;
    for (const auto& tc : cases) {
      const double a = tc.monic[0], b = tc.monic[1], c = tc.monic[2], d = tc.monic[3];
      QuarticFactorHint<double> hint;
      cd r_seed[4], r[4];
      (void)solve_monic_warm(a * (1.0 + 1e-6 * u(rng)),
                             b * (1.0 + 1e-6 * u(rng)),
                             c * (1.0 + 1e-6 * u(rng)),
                             d * (1.0 + 1e-6 * u(rng)), r_seed, hint);
      if (solve_monic_warm(a, b, c, d, r, hint)) ++hits;
      pvector<cd, 4> rv;
      for (int k = 0; k < 4; ++k) rv.v[k] = r[k];
      CHECK(qtest::all_roots_finite<double>(rv));
      CHECK_LE(qtest::max_root_rel_error<double>(rv, tc.expected),
               std::max(tc.max_rel_tol, 1e-12));
      if (tc.check_vieta) {
        std::array<cd, 5> cc = {d, c, b, a, 1.0};
        CHECK_LE(qtest::vieta_backward_error<double>(cc, rv), 1e-12);
      }
    }
    CHECK(hits >= 14);
  }

  qtest::contracts::run_edge_cases_contract(cold_adapter);
  qtest::contracts::run_edge_cases_contract(shared_adapter);
  qtest::contracts::run_edge_cases_contract(perturbed_adapter);

  qtest::contracts::run_differential_contract(cold_adapter);
  qtest::contracts::run_differential_contract(shared_adapter);
  qtest::contracts::run_differential_contract(perturbed_adapter);

  // Real-only contracts (cold + perturbed warm)
  WarmRealColdAdapter real_cold;
  WarmRealPerturbedAdapter real_perturbed;
  qtest::contracts::run_real_only_contract(real_cold);
  qtest::contracts::run_real_only_contract(real_perturbed);
  CHECK(real_perturbed.total > 0);
  CHECK(static_cast<double>(real_perturbed.hits) / static_cast<double>(real_perturbed.total) > 0.90);

  // FP32 differential oracle contract
  WarmFloatAdapter float_adapter;
  qtest::contracts::run_float_differential_contract(float_adapter);
}

// ============================================================================
// 2. M1 Stability Contract (1.2M roots = 50k/sample x 6 samples, cold + warm)
// ============================================================================
TEST_CASE("warm_stability_contract_cold_and_warm_perturbed") {
  const std::size_t N = 50000;
  // N=50k has sqrt(5)x higher finite-sample variance than the N=250k kDefaultF12Limits
  // (vanilla quartic<double>::solve_monic itself gives 2.69e-3 on Sample A at N=50k).
  const double f12_limits_50k[6] = {
      qtest::data::kDefaultF12Limits[0] * 1.15,
      qtest::data::kDefaultF12Limits[1] * 1.15,
      qtest::data::kDefaultF12Limits[2] * 1.15,
      qtest::data::kDefaultF12Limits[3] * 1.15,
      qtest::data::kDefaultF12Limits[4] * 1.15,
      qtest::data::kDefaultF12Limits[5] * 1.15,
  };

  WarmSharedHintDoubleAdapter shared_adapter;
  qtest::contracts::run_6m_stability_contract(
      shared_adapter, N, f12_limits_50k, true, "warm-shared-hint");

  WarmPerturbedDoubleAdapter perturbed_adapter(1e-6);
  qtest::contracts::run_6m_stability_contract(
      perturbed_adapter, N, f12_limits_50k, true, "warm-perturbed-1e-6");

  const double hit_rate =
      static_cast<double>(perturbed_adapter.hits) / static_cast<double>(perturbed_adapter.total);
  std::cout << "  Warm-perturbed stability overall hit rate (delta=1e-6): "
            << std::fixed << std::setprecision(3) << (100.0 * hit_rate) << "%\n";
  CHECK(hit_rate > 0.99);
}

// ============================================================================
// 3. Perturbation Sweep Across Samples A, B, C, F
// ============================================================================
TEST_CASE("warm_perturbation_sweep_samples_ABCF") {
  const int sample_ids[4] = {0, 1, 2, 5};
  const char* names[4] = {"A", "B", "C", "F"};
  const double deltas[6] = {1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 1e-1};
  const std::size_t N = 2000;

  std::cout << "=== O7 Perturbation Sweep (N=" << N << "/sample) ===\n";

  for (int si = 0; si < 4; ++si) {
    auto batch = qtest::data::generate_sample_batch(sample_ids[si], N, 5500ULL);
    // Pre-solve base quartics cold to obtain valid hints
    std::vector<QuarticFactorHint<double>> base_hints(N);
    for (std::size_t i = 0; i < N; ++i) {
      cd r0[4];
      bool hit0 = solve_monic_warm(batch.a[i], batch.b[i], batch.c[i], batch.d[i],
                                   r0, base_hints[i]);
      CHECK(!hit0);
      CHECK(base_hints[i].valid);
    }

    for (double delta : deltas) {
      std::mt19937_64 rng(7000ULL + static_cast<uint64_t>(si) * 97ULL +
                          static_cast<uint64_t>(std::llround(-std::log10(delta) * 100.0)));
      std::uniform_real_distribution<double> u(-1.0, 1.0);

      std::size_t hits = 0;
      std::size_t gt12_diff = 0;
      std::size_t gt12_vieta = 0;
      double max_vieta = 0.0;
      double max_well_cond_diff = 0.0;

      for (std::size_t i = 0; i < N; ++i) {
        const double pa = batch.a[i] * (1.0 + delta * u(rng));
        const double pb = batch.b[i] * (1.0 + delta * u(rng));
        const double pc = batch.c[i] * (1.0 + delta * u(rng));
        const double pd = batch.d[i] * (1.0 + delta * u(rng));

        QuarticFactorHint<double> h = base_hints[i];
        cd rw[4], rref[4];
        bool hit = solve_monic_warm(pa, pb, pc, pd, rw, h);
        if (hit) ++hits;

        solve_monic(pa, pb, pc, pd, rref);

        pvector<cd, 4> got;
        std::array<cd, 4> ref;
        for (int k = 0; k < 4; ++k) {
          got.v[k] = rw[k];
          ref[k] = rref[k];
        }
        CHECK(qtest::all_roots_finite<double>(got));

        double es[4];
        qtest::data::vieta_rel_errors_4<double>(pa, pb, pc, pd, rw, es);
        double ve = std::max({es[0], es[1], es[2], es[3]});
        if (ve > max_vieta) max_vieta = ve;
        if (ve > 1e-12) ++gt12_vieta;

        double rd = qtest::max_root_rel_error<double>(got, ref);
        if (rd > 1e-12) ++gt12_diff;

        // Check minimum pairwise root separation for well-conditioned subset
        double min_sep = 1e300;
        for (int p = 0; p < 4; ++p) {
          for (int q = p + 1; q < 4; ++q) {
            double sep = std::abs(rref[p] - rref[q]);
            if (sep < min_sep) min_sep = sep;
          }
        }
        if (min_sep > 5e-2 && rd > max_well_cond_diff) {
          max_well_cond_diff = rd;
        }
      }

      const double hit_rate = static_cast<double>(hits) / static_cast<double>(N);
      const double f12_diff = static_cast<double>(gt12_diff) / static_cast<double>(N);
      const double f12_vieta = static_cast<double>(gt12_vieta) / static_cast<double>(N);
      std::cout << "  Sample " << names[si]
                << " | delta=" << std::scientific << std::setprecision(0) << delta
                << " | hit=" << std::fixed << std::setprecision(2) << (100.0 * hit_rate) << "%"
                << " | max_vieta=" << std::scientific << std::setprecision(2) << max_vieta
                << " | well_cond_diff=" << max_well_cond_diff
                << " | F(diff>1e-12)=" << f12_diff << "\n";

      // Verify high hit rates at small delta
      if (delta <= 1e-6) {
        CHECK(hit_rate > 0.99);
      } else if (delta <= 1e-4) {
        CHECK(hit_rate > 0.95);
      }
      // Verify <= 1e-12 root accuracy on well-conditioned quartics and low Vieta error
      CHECK_LE(max_well_cond_diff, 1e-12);
      CHECK_LE(max_vieta, 1e-10);
      CHECK_LE(f12_vieta, 5e-3);
      CHECK_LE(f12_diff, 1.5e-2);
    }
  }
}

// ============================================================================
// 4. Stale / Cold / Corrupted / NaN / Inf / Unrelated Hint Rejection
//    (Verify bit-for-bit untouched roots and hint on every miss!)
// ============================================================================
TEST_CASE("warm_rejection_bit_for_bit_untouched") {
  // Base polynomial: (x - 1)(x - 2)(x - 3)(x - 4) = x^4 - 10x^3 + 35x^2 - 50x + 24
  const double a = -10.0, b = 35.0, c = -50.0, d = 24.0;
  const double qnan = std::numeric_limits<double>::quiet_NaN();
  const double pinf = std::numeric_limits<double>::infinity();
  const double ninf = -std::numeric_limits<double>::infinity();

  cd sentinel_c[4] = {
      cd(123.456, -789.012), cd(-3.14159, 2.71828),
      cd(42.0, -0.0), cd(-999.5, 0.125)
  };
  double sentinel_r[4] = {123.456, -3.14159, 42.0, -999.5};

  auto check_rejected = [&](double ca, double cb, double cc, double cd_val,
                            const QuarticFactorHint<double>& bad_hint,
                            double err_gate = 0.25, int max_iters = 5,
                            bool expect_inf_res = false) {
    if (expect_inf_res) {
      double res = evaluate_hint_residual(ca, cb, cc, cd_val, bad_hint);
      CHECK(std::isinf(res) && res > 0.0);
    }

    // Complex try_solve_monic_warm
    cd out_c[4];
    std::memcpy(out_c, sentinel_c, sizeof(out_c));
    QuarticFactorHint<double> h_c = bad_hint;
    bool ok = try_solve_monic_warm(ca, cb, cc, cd_val, out_c, h_c, err_gate, max_iters);
    CHECK(!ok);
    CHECK(bitwise_equal_array(out_c, sentinel_c));
    CHECK(bitwise_equal(h_c, bad_hint));

    // Real try_solve_monic_real_warm
    double out_r[4];
    std::memcpy(out_r, sentinel_r, sizeof(out_r));
    QuarticFactorHint<double> h_r = bad_hint;
    int nr = try_solve_monic_real_warm(ca, cb, cc, cd_val, out_r, h_r, err_gate, max_iters);
    CHECK_EQ(nr, -1);
    CHECK(bitwise_equal_array(out_r, sentinel_r));
    CHECK(bitwise_equal(h_r, bad_hint));
  };

  // (a) Cold / invalid hint
  {
    QuarticFactorHint<double> cold{-3.0, 2.0, -7.0, 12.0, false};
    check_rejected(a, b, c, d, cold, 0.25, 5, true);
  }

  // (b) Stale / unrelated valid hint (errf0 >> err_gate)
  {
    QuarticFactorHint<double> stale{10.0, 25.0, -4.0, 13.0, true};
    double res = evaluate_hint_residual(a, b, c, d, stale);
    CHECK(std::isfinite(res) && res > 0.25);
    check_rejected(a, b, c, d, stale, 0.25, 5, false);
  }

  // (c) NaN / +Inf / -Inf in each hint field
  const double bad_vals[3] = {qnan, pinf, ninf};
  for (double bv : bad_vals) {
    check_rejected(a, b, c, d, QuarticFactorHint<double>{bv, 2.0, -7.0, 12.0, true}, 0.25, 5, true);
    check_rejected(a, b, c, d, QuarticFactorHint<double>{-3.0, bv, -7.0, 12.0, true}, 0.25, 5, true);
    check_rejected(a, b, c, d, QuarticFactorHint<double>{-3.0, 2.0, bv, 12.0, true}, 0.25, 5, true);
    check_rejected(a, b, c, d, QuarticFactorHint<double>{-3.0, 2.0, -7.0, bv, true}, 0.25, 5, true);
  }

  // (d) NaN / +Inf / -Inf in polynomial coefficients
  const QuarticFactorHint<double> good_hint{-3.0, 2.0, -7.0, 12.0, true};
  for (double bv : bad_vals) {
    check_rejected(bv, b, c, d, good_hint, 0.25, 5, true);
    check_rejected(a, bv, c, d, good_hint, 0.25, 5, true);
    check_rejected(a, b, bv, d, good_hint, 0.25, 5, true);
    check_rejected(a, b, c, bv, good_hint, 0.25, 5, true);
  }

  // (e) Huge finite hint causing residual overflow -> +inf residual & rejection
  {
    QuarticFactorHint<double> huge{1e200, 1e200, 1e200, 1e200, true};
    check_rejected(a, b, c, d, huge, 0.25, 5, true);
  }

  // (f) NaN / negative err_gate rejects even exact hint
  check_rejected(a, b, c, d, good_hint, qnan, 5, false);
  check_rejected(a, b, c, d, good_hint, -1.0, 5, false);

  // (g) Perturbed hint inside err_gate with max_iters=0 fails acceptance tol
  {
    QuarticFactorHint<double> close{-3.001, 2.001, -6.999, 12.001, true};
    double res = evaluate_hint_residual(a, b, c, d, close);
    CHECK(res > 1e-5 && res < 0.25);
    check_rejected(a, b, c, d, close, 0.25, 0, false);
  }

  // (h) Singular resultant hint (aq==cq, bq==dq) on perturbed (x^2+1)^2 -> det==0
  {
    QuarticFactorHint<double> sing{0.0, 1.0, 0.0, 1.0, true};
    check_rejected(0.0, 2.0, 0.0, 1.0001, sing, 0.25, 5, false);
  }

  // (i) Non-finite NR intermediate (huge coefficients where det overflows)
  {
    QuarticFactorHint<double> big{-1.01e154, 1e306, -11.0, 10.0, true};
    check_rejected(-1.01e154, 1.00001e306, -1.1e307, 1e307, big, 0.25, 5, false);
  }
}

// ============================================================================
// 5. Real <-> Complex Bifurcation: Within One Factor vs Across Two Factors
// ============================================================================
TEST_CASE("warm_bifurcation_within_factor_and_across_factors") {
  // (a) Smooth bifurcation WITHIN ONE factor:
  //     P(t; x) = (x^2 - 2x + 1 + t)(x^2 + 4x + 5)
  //     Factor 1 roots: 1 +- sqrt(-t) for t <= 0 (real), 1 +- i*sqrt(t) for t > 0 (complex).
  //     Factor 2 roots: -2 +- i (always complex, well-separated from Factor 1).
  //     Resultant Res(p1, p2) != 0 everywhere, so EVERY continuation step hits warm!
  {
    QuarticFactorHint<double> hint_c, hint_r;
    const int steps = 41;  // t from -2e-3 to +2e-3 in steps of 1e-4 (passes through exact t=0!)
    int hits_c = 0, hits_r = 0;

    for (int k = 0; k < steps; ++k) {
      const double t = (-20 + k) * 1e-4;
      const double aq = -2.0, bq = 1.0 + t;
      const double cq = 4.0, dq = 5.0;
      const double a = aq + cq;
      const double b = bq + aq * cq + dq;
      const double c = bq * cq + aq * dq;
      const double d = bq * dq;

      cd rc[4];
      bool hc = solve_monic_warm(a, b, c, d, rc, hint_c);
      if (k > 0) {
        CHECK(hc);
        if (hc) ++hits_c;
      }

      double rr[4];
      bool hr = false;
      int nr = solve_monic_real_warm(a, b, c, d, rr, hint_r, &hr);
      if (k > 0) {
        CHECK(hr);
        if (hr) ++hits_r;
      }

      // Check expected root count and exact values
      std::array<cd, 4> expected;
      if (t <= 0.0) {
        const double s = std::sqrt(-t);
        expected = {cd(1.0 + s, 0.0), cd(1.0 - s, 0.0), cd(-2.0, 1.0), cd(-2.0, -1.0)};
        CHECK_EQ(nr, 2);
      } else {
        const double s = std::sqrt(t);
        expected = {cd(1.0, s), cd(1.0, -s), cd(-2.0, 1.0), cd(-2.0, -1.0)};
        CHECK_EQ(nr, 0);
      }
      pvector<cd, 4> got;
      for (int j = 0; j < 4; ++j) got.v[j] = rc[j];
      CHECK_LE(qtest::max_root_rel_error<double>(got, expected), (t == 0.0) ? 1e-7 : 1e-12);
    }
    CHECK_EQ(hits_c, steps - 1);
    CHECK_EQ(hits_r, steps - 1);

    // Reverse sweep back from complex -> double -> real!
    for (int k = steps - 2; k >= 0; --k) {
      const double t = (-20 + k) * 1e-4;
      const double aq = -2.0, bq = 1.0 + t;
      const double cq = 4.0, dq = 5.0;
      const double a = aq + cq;
      const double b = bq + aq * cq + dq;
      const double c = bq * cq + aq * dq;
      const double d = bq * dq;

      cd rc[4];
      CHECK(solve_monic_warm(a, b, c, d, rc, hint_c));
      double rr[4];
      bool hr = false;
      int nr = solve_monic_real_warm(a, b, c, d, rr, hint_r, &hr);
      CHECK(hr);
      CHECK_EQ(nr, (t <= 0.0) ? 2 : 0);
    }
  }

  // (b) Bifurcation ACROSS TWO factors: (x^2 + 1)^2 = x^4 + 2x^2 + 1
  //     At exact (x^2+1)^2, aq==cq==0, bq==dq==1 -> singular resultant det == 0.
  {
    QuarticFactorHint<double> hint;
    cd r0[4];
    bool hit0 = solve_monic_warm(0.0, 2.0, 0.0, 1.0, r0, hint);
    CHECK(!hit0);
    CHECK(hint.valid);
    CHECK_EQ(evaluate_hint_residual(0.0, 2.0, 0.0, 1.0, hint), 0.0);

    // Exact repeat hits with 0 NR iters even though det == 0!
    cd r_rep[4];
    CHECK(try_solve_monic_warm(0.0, 2.0, 0.0, 1.0, r_rep, hint, 0.0, 0));

    // Perturbation off (x^2+1)^2: (x^2 + 1.001)(x^2 + 0.999) = x^4 + 2x^2 + 0.999999
    // det == 0 forces clean miss & OQS fallback, which separates factors so next step hits!
    cd r1[4];
    bool hit1 = solve_monic_warm(0.0, 2.0, 0.0, 0.999999, r1, hint);
    CHECK(!hit1);
    CHECK(hint.valid);
    std::array<cd, 4> exp1 = {
        cd(0.0, std::sqrt(1.001)), cd(0.0, -std::sqrt(1.001)),
        cd(0.0, std::sqrt(0.999)), cd(0.0, -std::sqrt(0.999))
    };
    pvector<cd, 4> got1;
    for (int j = 0; j < 4; ++j) got1.v[j] = r1[j];
    CHECK_LE(qtest::max_root_rel_error<double>(got1, exp1), 1e-12);

    // Next step away from the double pair now has det != 0 -> warm hit!
    cd r2[4];
    bool hit2 = solve_monic_warm(0.0, 2.0, 0.0, 0.999996, r2, hint);
    CHECK(hit2);
    std::array<cd, 4> exp2 = {
        cd(0.0, std::sqrt(1.002)), cd(0.0, -std::sqrt(1.002)),
        cd(0.0, std::sqrt(0.998)), cd(0.0, -std::sqrt(0.998))
    };
    pvector<cd, 4> got2;
    for (int j = 0; j < 4; ++j) got2.v[j] = r2[j];
    CHECK_LE(qtest::max_root_rel_error<double>(got2, exp2), 1e-12);
  }
}

// ============================================================================
// 6. Exact Repeat (0 NR Iters), Case 2 Sample C Warm Hits, & Real Pairing
// ============================================================================
TEST_CASE("warm_exact_repeat_case2_sampleC_and_interior_double_pairing") {
  // (a) Exact repeat with max_iters = 0 proves 0 NR iterations needed
  {
    const double a = -1.0, b = 1.0, c = 9.0, d = -10.0;  // (x-1)(x+2)(x^2-2x+5)
    QuarticFactorHint<double> hint;
    cd r0[4], r1[4];
    CHECK(!solve_monic_warm(a, b, c, d, r0, hint));
    CHECK(hint.valid);
    CHECK_LE(evaluate_hint_residual(a, b, c, d, hint), 64.0 * std::numeric_limits<double>::epsilon());

    // Exact repeat: residual is 0 (exact integer factors), max_iters=0 succeeds!
    CHECK_EQ(evaluate_hint_residual(a, b, c, d, hint), 0.0);
    CHECK(try_solve_monic_warm(a, b, c, d, r1, hint, 0.0, 0));

    double rr[4];
    int nr = try_solve_monic_real_warm(a, b, c, d, rr, hint, 0.0, 0);
    CHECK_EQ(nr, 2);
  }

  // (b) Confirmed Case 2 (d2 > 0) quartics from Sample C: cold solve populates
  //     real factors, and perturbed solve gets 100% warm hits!
  {
    std::mt19937_64 rng(7777ULL);
    std::uniform_real_distribution<double> u(-0.5, 0.5);
    quartic<double> Q;
    int found = 0, hits = 0;
    while (found < 64) {
      double x1 = u(rng), y1 = u(rng), x2 = u(rng), y2 = u(rng);
      if (std::abs(y1) < 0.05 || std::abs(y2) < 0.05) continue;
      std::array<cld, 4> xr = {cld(x1, y1), cld(x1, -y1), cld(x2, y2), cld(x2, -y2)};
      auto coeff = qtest::coeffs_from_real_roots_ld<double>(xr);
      double a = coeff[3], b = coeff[2], c = coeff[1], d = coeff[0];

      double phi0 = 0.0;
      QuarticTestAccess::calc_phi0(Q, a, b, c, d, phi0, 0);
      double l1 = 0.5 * a;
      double d2 = (2.0 * b / 3.0) - phi0 - l1 * l1;
      if (d2 <= 0.1 * (std::abs(2.0 * b / 3.0) + std::abs(phi0) + l1 * l1)) continue;

      QuarticFactorHint<double> hint;
      cd r0[4];
      CHECK(!solve_monic_warm(a, b, c, d, r0, hint));
      CHECK(hint.valid);
      CHECK_LE(evaluate_hint_residual(a, b, c, d, hint), 1e-12);

      // Perturb by 1e-6 and solve warm
      double pa = a * (1.0 + 1e-6 * u(rng));
      double pb = b * (1.0 + 1e-6 * u(rng));
      double pc = c * (1.0 + 1e-6 * u(rng));
      double pd = d * (1.0 + 1e-6 * u(rng));
      cd rw[4], rref[4];
      bool hit = try_solve_monic_warm(pa, pb, pc, pd, rw, hint);
      if (hit) ++hits;
      solve_monic(pa, pb, pc, pd, rref);
      pvector<cd, 4> got;
      std::array<cd, 4> ref;
      for (int k = 0; k < 4; ++k) { got.v[k] = rw[k]; ref[k] = rref[k]; }
      if (hit) CHECK_LE(qtest::max_root_rel_error<double>(got, ref), 1e-12);
      ++found;
    }
    CHECK_EQ(hits, 64);
  }

  // (c) Interior double real root pairing: roots {0, 1, 1, 2} -> (x^2-2x)(x^2-2x+1)
  //     Optimal pairing keeps (1, 1) together so det != 0 and perturbing into
  //     complex conjugates hits warm immediately!
  {
    QuarticFactorHint<double> hint;
    cd r0[4];
    // (x)(x-2)(x-1)^2 = (x^2 - 2x)(x^2 - 2x + 1) = x^4 - 4x^3 + 5x^2 - 2x
    CHECK(!solve_monic_warm(-4.0, 5.0, -2.0, 0.0, r0, hint));
    CHECK(hint.valid);
    // Perturb inner factor (x-1)^2 -> x^2 - 2x + 1.0001 (complex conjugates 1 +- 0.01i)
    // New poly: (x^2 - 2x)(x^2 - 2x + 1.0001) = x^4 - 4x^3 + 5.0001x^2 - 2.0002x
    cd r1[4];
    CHECK(try_solve_monic_warm(-4.0, 5.0001, -2.0002, 0.0, r1, hint));
  }

  // (d) Case 2 double real root in solve_monic_real_warm: (x - 2)^2 * (x^2 + 2x + 5)
  //     = (x^2 - 4x + 4)(x^2 + 2x + 5) = x^4 - 2x^3 + x^2 - 12x + 20
  {
    const double a = -2.0, b = 1.0, c = -12.0, d = 20.0;
    QuarticFactorHint<double> hint;
    double rr[4];
    bool hit = true;
    int nr = solve_monic_real_warm(a, b, c, d, rr, hint, &hit);
    CHECK(!hit);
    CHECK_EQ(nr, 2);
    CHECK_NEAR(rr[0], 2.0, 1e-6);
    CHECK_NEAR(rr[1], 2.0, 1e-6);

    // Perturb slightly so roots split into two distinct real roots (x-2)^2 - 1e-4
    double rr2[4];
    bool hit2 = false;
    int nr2 = solve_monic_real_warm(a, b - 1e-4, c - 2e-4, d - 5e-4, rr2, hint, &hit2);
    CHECK(hit2);
    CHECK_EQ(nr2, 2);
  }
}

// ============================================================================
// 7. Extreme Scaling, Overflow/Underflow Guards, & Hint Overflow Invalidation
// ============================================================================
TEST_CASE("warm_extreme_scaling_and_defensive_branches") {
  // (a) Huge quadratic factor (triggers solve_quadratic_scaled / solve_quadratic_real_scaled)
  {
    // (x - 1e154)(x - 1e152) = x^2 - 1.01e154*x + 1e306, paired with (x - 10)(x - 1)
    QuarticFactorHint<double> hint{-1.01e154, 1e306, -11.0, 10.0, true};
    const double a = -1.01e154;
    const double b = 1e306;
    const double c = -1.1e307;
    const double d = 1e307;
    cd rc[4];
    CHECK(try_solve_monic_warm(a, b, c, d, rc, hint, 0.25, 0));
    std::array<cd, 4> expected = {cd(1e154, 0.0), cd(1e152, 0.0), cd(10.0, 0.0), cd(1.0, 0.0)};
    pvector<cd, 4> got;
    for (int k = 0; k < 4; ++k) got.v[k] = rc[k];
    CHECK_LE(qtest::max_root_rel_error<double>(got, expected), 1e-13);

    double rr[4];
    int nr = try_solve_monic_real_warm(a, b, c, d, rr, hint, 0.25, 0);
    CHECK_EQ(nr, 4);
  }

  // (b) Huge complex quadratic factor (diskr < 0 inside solve_quadratic_scaled & real_scaled)
  {
    // (x^2 + 1e306)(x^2 + 4.0) = x^4 + 1e306*x^2 + 4e306 (exact at double precision)
    QuarticFactorHint<double> hint{0.0, 1e306, 0.0, 4.0, true};
    cd rc[4];
    CHECK(try_solve_monic_warm(0.0, 1e306, 0.0, 4e306, rc, hint, 0.25, 0));
    CHECK_NEAR(std::abs(rc[0].imag()), 1e153, 1e140);
    double rr[4];
    CHECK_EQ(try_solve_monic_real_warm(0.0, 1e306, 0.0, 4e306, rr, hint, 0.25, 0), 0);
  }

  // (c) Tiny subnormal-range factors (triggers minf2 scaling in solve_quadratic_scaled)
  {
    const double s = 1e-156;
    const double taq = -3.0 * s, tbq = 2.0 * s * s;   // bq = 2e-312 (subnormal)
    const double tcq = -7.0 * s, tdq = 12.0 * s * s;  // dq = 1.2e-311 (subnormal)
    const double ta = taq + tcq;
    const double tb = tbq + taq * tcq + tdq;
    const double tc = tbq * tcq + taq * tdq;
    const double td = tbq * tdq;
    QuarticFactorHint<double> tiny_hint{taq, tbq, tcq, tdq, true};
    cd rc[4];
    CHECK(try_solve_monic_warm(ta, tb, tc, td, rc, tiny_hint, 0.25, 0));
    for (int k = 0; k < 4; ++k) {
      CHECK(std::isfinite(rc[k].real()) && std::isfinite(rc[k].imag()));
    }
    double rr[4];
    CHECK_EQ(try_solve_monic_real_warm(ta, tb, tc, td, rr, tiny_hint, 0.25, 0), 4);
  }

  // (d) Subnormal det triggering !is_finite(inv_det) fallback branch in NR:
  //     det = (dq - bq)^2 - (aq - cq)(bq*cq - aq*dq) ~ 1e-312 -> 1/det == +inf!
  {
    const double s = 1e-78;
    const double aq = -1.0 * s, bq = 1.0 * s * s;     // 1e-156
    const double cq = -2.0 * s, dq = 2.0 * s * s;     // 2e-156 -> det ~ s^4 = 1e-312!
    const double a = aq + cq;
    const double b = bq + aq * cq + dq;
    const double c = bq * cq + aq * dq;
    const double d = bq * dq;
    // Perturb hint slightly so NR actually executes with subnormal det
    QuarticFactorHint<double> hint{aq * (1.0 + 1e-6), bq, cq * (1.0 - 1e-6), dq, true};
    cd rc[4];
    bool hit = solve_monic_warm(a, b, c, d, rc, hint);
    // Whether hit or fallback, roots must be finite and accurate
    for (int k = 0; k < 4; ++k) {
      CHECK(std::isfinite(rc[k].real()) && std::isfinite(rc[k].imag()));
    }
    (void)hit;
  }

  // (e) extract_hint_from_roots invalidates hint on non-finite roots or overflowed factor products
  {
    QuarticFactorHint<double> hint{-1.0, 2.0, -3.0, 4.0, true};
    cd nan_roots[4] = {cd(std::numeric_limits<double>::quiet_NaN(), 0.0),
                       cd(1.0, 0.0), cd(2.0, 0.0), cd(3.0, 0.0)};
    oqs_warm_detail::extract_hint_from_roots<double, cd>(nan_roots, hint);
    CHECK(!hint.valid);

    hint.valid = true;
    cd huge_cmplx[4] = {cd(1e200, 1e200), cd(1e200, -1e200), cd(1.0, 1.0), cd(1.0, -1.0)};
    oqs_warm_detail::extract_hint_from_roots<double, cd>(huge_cmplx, hint);
    CHECK(!hint.valid);

    // Non-adjacent conjugate ordering (Case 3 style: (0,2) and (1,3), and (0,3) and (1,2))
    cd case3_ord[4] = {cd(1.0, 2.0), cd(3.0, 4.0), cd(1.0, -2.0), cd(3.0, -4.0)};
    oqs_warm_detail::extract_hint_from_roots<double, cd>(case3_ord, hint);
    CHECK(hint.valid);
    CHECK_NEAR(hint.aq, -2.0, 1e-14);
    CHECK_NEAR(hint.bq, 5.0, 1e-14);
    CHECK_NEAR(hint.cq, -6.0, 1e-14);
    CHECK_NEAR(hint.dq, 25.0, 1e-14);

    cd case3_ord2[4] = {cd(1.0, 2.0), cd(3.0, 4.0), cd(3.0, -4.0), cd(1.0, -2.0)};
    oqs_warm_detail::extract_hint_from_roots<double, cd>(case3_ord2, hint);
    CHECK(hint.valid);
    CHECK_NEAR(hint.aq, -2.0, 1e-14);
    CHECK_NEAR(hint.bq, 5.0, 1e-14);
  }

  // (f) Near-DBL_MAX quadratic factor (overflow-guarded scaled solver stays finite!)
  {
    QuarticFactorHint<double> hint{1.7e308, -1.7e308, 0.0, 0.0, true};
    cd rc[4];
    CHECK(try_solve_monic_warm(1.7e308, -1.7e308, 0.0, 0.0, rc, hint, 0.25, 0));
    pvector<cd, 4> got;
    for (int k = 0; k < 4; ++k) got.v[k] = rc[k];
    CHECK(qtest::all_roots_finite<double>(got));
    std::array<cd, 4> exp_big = {cd(-1.7e308, 0.0), cd(1.0, 0.0), cd(0.0, 0.0), cd(0.0, 0.0)};
    CHECK_LE(qtest::max_root_rel_error<double>(got, exp_big), 1e-14);

    double rr[4];
    CHECK_EQ(try_solve_monic_real_warm(1.7e308, -1.7e308, 0.0, 0.0, rr, hint, 0.25, 0), 4);
  }
}

// ============================================================================
// 8. Template Instantiations (float, double, long double), pvector Overloads,
//    and Thin quartic_warm<ntype, cmplx> Class Wrapper
// ============================================================================
template <class Real>
static void test_typed_warm_api(Real delta, Real root_tol) {
  using C = std::complex<Real>;
  // (x - 1)(x - 3)(x^2 - 2x + 5) = (x^2 - 4x + 3)(x^2 - 2x + 5)
  // = x^4 - 6x^3 + 16x^2 - 26x + 15
  const Real a = Real(-6.0), b = Real(16.0), c = Real(-26.0), d = Real(15.0);

  // Free functions with raw arrays
  QuarticFactorHint<Real> hint;
  C r0[4];
  CHECK(!solve_monic_warm(a, b, c, d, r0, hint));
  CHECK(hint.valid);
  CHECK_LE(evaluate_hint_residual(a, b, c, d, hint), Real(64.0) * std::numeric_limits<Real>::epsilon());

  const Real pa = a * (Real(1.0) + delta);
  const Real pb = b * (Real(1.0) - delta);
  const Real pc = c * (Real(1.0) + Real(0.5) * delta);
  const Real pd = d * (Real(1.0) - Real(0.5) * delta);

  C rw[4], rref[4];
  CHECK(try_solve_monic_warm(pa, pb, pc, pd, rw, hint));
  solve_monic(pa, pb, pc, pd, rref);
  pvector<C, 4> got;
  std::array<C, 4> ref;
  for (int k = 0; k < 4; ++k) { got.v[k] = rw[k]; ref[k] = rref[k]; }
  CHECK_LE(qtest::max_root_rel_error<Real>(got, ref), root_tol);

  // pvector overloads (complex & real) — both cold miss and warm hit
  pvector<C, 4> pv_c;
  CHECK(try_solve_monic_warm(pa, pb, pc, pd, pv_c, hint));
  CHECK(solve_monic_warm(pa, pb, pc, pd, pv_c, hint));

  pvector<Real, 4> pv_r;
  QuarticFactorHint<Real> cold_r_hint;
  bool hit = true;
  CHECK_EQ(solve_monic_real_warm(pa, pb, pc, pd, pv_r, cold_r_hint, &hit), 2);
  CHECK(!hit);
  CHECK_EQ(try_solve_monic_real_warm(pa, pb, pc, pd, pv_r, cold_r_hint), 2);
  CHECK_EQ(solve_monic_real_warm(pa, pb, pc, pd, pv_r, cold_r_hint, &hit), 2);
  CHECK(hit);

  // Exercise 4R (both adjacent & interior-double pairings) and 4C (including cold real-only)
  {
    QuarticFactorHint<Real> h4r;
    C r4[4];
    // (x-1)(x-2)(x-3)(x-4) -> adjacent pairing
    CHECK(!solve_monic_warm(Real(-10.0), Real(35.0), Real(-50.0), Real(24.0), r4, h4r));
    CHECK(h4r.valid);
    // (x)(x-2)(x-1)^2 -> interior-double pairing
    h4r = QuarticFactorHint<Real>{};
    CHECK(!solve_monic_warm(Real(-4.0), Real(5.0), Real(-2.0), Real(0.0), r4, h4r));
    CHECK(h4r.valid);

    // 4C: (x^2 + 1)(x^2 - 2x + 5) = x^4 - 2x^3 + 6x^2 - 2x + 5
    QuarticFactorHint<Real> h4c;
    Real rr4c[4];
    bool hit4c = true;
    CHECK_EQ(solve_monic_real_warm(Real(-2.0), Real(6.0), Real(-2.0), Real(5.0), rr4c, h4c, &hit4c), 0);
    CHECK(!hit4c);
    CHECK(h4c.valid);
    CHECK_EQ(try_solve_monic_real_warm(Real(-2.0), Real(6.0), Real(-2.0), Real(5.0), rr4c, h4c), 0);

    // Non-adjacent conjugate ordering & invalidation in extract_hint_from_roots
    C ord[4] = {C(Real(1.0), Real(2.0)), C(Real(3.0), Real(4.0)),
                C(Real(1.0), Real(-2.0)), C(Real(3.0), Real(-4.0))};
    oqs_warm_detail::extract_hint_from_roots<Real, C>(ord, h4c);
    CHECK(h4c.valid);
    C nan_r[4] = {C(std::numeric_limits<Real>::quiet_NaN(), Real(0.0)),
                  C(Real(1.0), Real(0.0)), C(Real(2.0), Real(0.0)), C(Real(3.0), Real(0.0))};
    oqs_warm_detail::extract_hint_from_roots<Real, C>(nan_r, h4c);
    CHECK(!h4c.valid);
    const Real big = std::sqrt(std::numeric_limits<Real>::max()) * Real(2.0);
    C ovf_r[4] = {C(big, big), C(big, -big), C(Real(1.0), Real(1.0)), C(Real(1.0), Real(-1.0))};
    oqs_warm_detail::extract_hint_from_roots<Real, C>(ovf_r, h4c);
    CHECK(!h4c.valid);
  }

  // Exercise overflow-guarded scaled quadratic paths (both real and complex factors)
  {
    const Real big_b = std::numeric_limits<Real>::max() * Real(0.125);
    const Real big_a = std::sqrt(big_b) * Real(3.0);
    // Real roots (diskr > 0) with |a|, |b| > maxf2
    QuarticFactorHint<Real> hs_real{-big_a, big_b, Real(0.0), Real(0.0), true};
    C rc_big[4];
    CHECK(try_solve_monic_warm(-big_a, big_b, Real(0.0), Real(0.0), rc_big, hs_real, Real(0.25), 0));
    Real rr_big[4];
    CHECK_EQ(try_solve_monic_real_warm(-big_a, big_b, Real(0.0), Real(0.0), rr_big, hs_real, Real(0.25), 0), 4);

    // Complex roots (diskr < 0) with |b| > maxf2
    QuarticFactorHint<Real> hs_cmplx{Real(0.0), big_b, Real(0.0), Real(4.0), true};
    CHECK(try_solve_monic_warm(Real(0.0), big_b + Real(4.0), Real(0.0), Real(4.0) * big_b,
                               rc_big, hs_cmplx, Real(0.25), 0));
    CHECK_EQ(try_solve_monic_real_warm(Real(0.0), big_b + Real(4.0), Real(0.0), Real(4.0) * big_b,
                                       rr_big, hs_cmplx, Real(0.25), 0), 0);
  }

  // Thin quartic_warm<Real, C> class wrapper
  quartic_warm<Real, C> qw;
  QuarticFactorHint<Real> chint;
  C cr[4];
  CHECK(std::isinf(qw.evaluate_hint_residual(a, b, c, d, chint)));
  CHECK(!qw.solve_monic(a, b, c, d, cr, chint));
  CHECK(qw.try_solve_monic(pa, pb, pc, pd, cr, chint));
  CHECK(qw.solve_monic(pa, pb, pc, pd, cr, chint));

  QuarticFactorHint<Real> rhint;
  Real rr[4];
  bool rhit = true;
  CHECK_EQ(qw.try_solve_monic_real(a, b, c, d, rr, rhint), -1);
  CHECK_EQ(qw.solve_monic_real(a, b, c, d, rr, rhint, &rhit), 2);
  CHECK(!rhit);
  CHECK_EQ(qw.try_solve_monic_real(pa, pb, pc, pd, rr, rhint), 2);
  CHECK_EQ(qw.solve_monic_real(pa, pb, pc, pd, rr, rhint, &rhit), 2);
  CHECK(rhit);
}

TEST_CASE("warm_template_instantiations_float_double_long_double") {
  test_typed_warm_api<float>(1e-4f, 1e-4f);
  test_typed_warm_api<double>(1e-6, 1e-12);
  test_typed_warm_api<long double>(1e-8L, 1e-15L);
}

// ============================================================================
// 9. Hybrid O7 + O8 Pattern Test: try_solve_monic_warm + solve_batch_double
// ============================================================================
TEST_CASE("warm_hybrid_o7_plus_o8_miss_batching") {
  const std::size_t N = 2000;
  auto base = qtest::data::generate_sample_batch(1, N, 31415ULL);
  auto jump = qtest::data::generate_sample_batch(2, N, 27182ULL);

  std::vector<QuarticFactorHint<double>> hints(N);
  for (std::size_t i = 0; i < N; ++i) {
    cd r0[4];
    (void)solve_monic_warm(base.a[i], base.b[i], base.c[i], base.d[i], r0, hints[i]);
  }

  // Construct next step: 85% small continuation perturbation (delta=1e-5), 15% unrelated jump
  std::mt19937_64 rng(62831ULL);
  std::uniform_real_distribution<double> u(-1.0, 1.0);
  std::vector<double> a(N), b(N), c(N), d(N);
  std::size_t expected_jumps = 0;
  for (std::size_t i = 0; i < N; ++i) {
    if (i % 7 == 0) {
      a[i] = jump.a[i]; b[i] = jump.b[i]; c[i] = jump.c[i]; d[i] = jump.d[i];
      ++expected_jumps;
    } else {
      a[i] = base.a[i] * (1.0 + 1e-5 * u(rng));
      b[i] = base.b[i] * (1.0 + 1e-5 * u(rng));
      c[i] = base.c[i] * (1.0 + 1e-5 * u(rng));
      d[i] = base.d[i] * (1.0 + 1e-5 * u(rng));
    }
  }

  // Stage 1 (O7): Try warm solve; compact misses into SoA arrays
  std::vector<std::array<cd, 4>> out_roots(N);
  std::vector<std::size_t> miss_idx;
  std::vector<double> ma, mb, mc, md;
  miss_idx.reserve(N / 4);
  ma.reserve(N / 4); mb.reserve(N / 4); mc.reserve(N / 4); md.reserve(N / 4);

  std::size_t warm_hits = 0;
  for (std::size_t i = 0; i < N; ++i) {
    if (try_solve_monic_warm(a[i], b[i], c[i], d[i], out_roots[i].data(), hints[i])) {
      ++warm_hits;
    } else {
      miss_idx.push_back(i);
      ma.push_back(a[i]);
      mb.push_back(b[i]);
      mc.push_back(c[i]);
      md.push_back(d[i]);
    }
  }

  // Stage 2 (O8): Solve compacted misses with AVX2 batch solver and refresh hints
  const std::size_t M = miss_idx.size();
  std::vector<double> re0(M), re1(M), re2(M), re3(M);
  std::vector<double> im0(M), im1(M), im2(M), im3(M);
  solve_batch_double(M, ma.data(), mb.data(), mc.data(), md.data(),
                     re0.data(), re1.data(), re2.data(), re3.data(),
                     im0.data(), im1.data(), im2.data(), im3.data());

  for (std::size_t j = 0; j < M; ++j) {
    const std::size_t idx = miss_idx[j];
    out_roots[idx] = {
        cd(re0[j], im0[j]), cd(re1[j], im1[j]),
        cd(re2[j], im2[j]), cd(re3[j], im3[j])
    };
    oqs_warm_detail::extract_hint_from_roots<double, cd>(out_roots[idx].data(), hints[idx]);
  }

  // Verify accounting and accuracy vs scalar solve_monic
  CHECK_EQ(warm_hits + M, N);
  CHECK(M >= expected_jumps - 5);
  CHECK(warm_hits > (N - expected_jumps) * 98 / 100);

  double worst_vieta = 0.0;
  std::size_t gt11 = 0;
  std::size_t vieta_gt12 = 0;
  for (std::size_t i = 0; i < N; ++i) {
    cd rref[4];
    solve_monic(a[i], b[i], c[i], d[i], rref);
    pvector<cd, 4> got;
    std::array<cd, 4> ref;
    for (int k = 0; k < 4; ++k) { got.v[k] = out_roots[i][k]; ref[k] = rref[k]; }
    CHECK(qtest::all_roots_finite<double>(got));
    if (qtest::max_root_rel_error<double>(got, ref) > 1e-11) ++gt11;

    double es[4];
    qtest::data::vieta_rel_errors_4<double>(a[i], b[i], c[i], d[i], out_roots[i].data(), es);
    double ve = std::max({es[0], es[1], es[2], es[3]});
    if (ve > worst_vieta) worst_vieta = ve;
    if (ve > 1e-12) ++vieta_gt12;
    CHECK(hints[i].valid);
  }
  CHECK_LE(worst_vieta, 1e-10);
  CHECK_LE(vieta_gt12, static_cast<std::size_t>(5));
  CHECK_LE(gt11, static_cast<std::size_t>(5));
}

// ============================================================================
// 10. Custom Non-Floating-Point Scalar (Generic Multiprecision Path) &
//     Case 2 Double-Real-Root Cold Fallback Guard
// ============================================================================
namespace qtest_fakemp {

struct FakeMP {
  long double v;
  constexpr FakeMP() noexcept : v(0.0L) {}
  constexpr FakeMP(long double x) noexcept : v(x) {}
  constexpr FakeMP(double x) noexcept : v(static_cast<long double>(x)) {}
  constexpr FakeMP(int x) noexcept : v(static_cast<long double>(x)) {}
  explicit constexpr operator double() const noexcept { return static_cast<double>(v); }
  explicit constexpr operator long double() const noexcept { return v; }

  constexpr FakeMP operator+() const noexcept { return *this; }
  constexpr FakeMP operator-() const noexcept { return FakeMP(-v); }
  constexpr FakeMP& operator+=(const FakeMP& o) noexcept { v += o.v; return *this; }
  constexpr FakeMP& operator-=(const FakeMP& o) noexcept { v -= o.v; return *this; }
  constexpr FakeMP& operator*=(const FakeMP& o) noexcept { v *= o.v; return *this; }
  constexpr FakeMP& operator/=(const FakeMP& o) noexcept { v /= o.v; return *this; }

  friend constexpr FakeMP operator+(const FakeMP& a, const FakeMP& b) noexcept { return FakeMP(a.v + b.v); }
  friend constexpr FakeMP operator-(const FakeMP& a, const FakeMP& b) noexcept { return FakeMP(a.v - b.v); }
  friend constexpr FakeMP operator*(const FakeMP& a, const FakeMP& b) noexcept { return FakeMP(a.v * b.v); }
  friend constexpr FakeMP operator/(const FakeMP& a, const FakeMP& b) noexcept { return FakeMP(a.v / b.v); }
  friend constexpr bool operator==(const FakeMP& a, const FakeMP& b) noexcept { return a.v == b.v; }
  friend constexpr bool operator!=(const FakeMP& a, const FakeMP& b) noexcept { return a.v != b.v; }
  friend constexpr bool operator<(const FakeMP& a, const FakeMP& b) noexcept { return a.v < b.v; }
  friend constexpr bool operator<=(const FakeMP& a, const FakeMP& b) noexcept { return a.v <= b.v; }
  friend constexpr bool operator>(const FakeMP& a, const FakeMP& b) noexcept { return a.v > b.v; }
  friend constexpr bool operator>=(const FakeMP& a, const FakeMP& b) noexcept { return a.v >= b.v; }
};

inline FakeMP abs(const FakeMP& x) noexcept { return FakeMP(std::abs(x.v)); }
inline FakeMP sqrt(const FakeMP& x) noexcept { return FakeMP(std::sqrt(x.v)); }
inline FakeMP cbrt(const FakeMP& x) noexcept { return FakeMP(std::cbrt(x.v)); }
inline FakeMP cos(const FakeMP& x) noexcept { return FakeMP(std::cos(x.v)); }
inline FakeMP acos(const FakeMP& x) noexcept { return FakeMP(std::acos(x.v)); }
inline FakeMP sin(const FakeMP& x) noexcept { return FakeMP(std::sin(x.v)); }
inline FakeMP copysign(const FakeMP& a, const FakeMP& b) noexcept { return FakeMP(std::copysign(a.v, b.v)); }
inline FakeMP pow(const FakeMP& a, const FakeMP& b) noexcept { return FakeMP(std::pow(a.v, b.v)); }
inline bool isnan(const FakeMP& x) noexcept { return std::isnan(x.v); }
inline bool isinf(const FakeMP& x) noexcept { return std::isinf(x.v); }

struct FakeCmplx {
  FakeMP re, im;
  constexpr FakeCmplx() noexcept : re(0.0L), im(0.0L) {}
  constexpr FakeCmplx(const FakeMP& r, const FakeMP& i = FakeMP(0.0L)) noexcept : re(r), im(i) {}
  constexpr FakeCmplx(double r, double i = 0.0) noexcept : re(r), im(i) {}
  constexpr FakeMP real() const noexcept { return re; }
  constexpr FakeMP imag() const noexcept { return im; }
  constexpr FakeCmplx operator-() const noexcept { return FakeCmplx(-re, -im); }
  constexpr FakeCmplx& operator+=(const FakeCmplx& o) noexcept { re += o.re; im += o.im; return *this; }
  constexpr FakeCmplx& operator-=(const FakeCmplx& o) noexcept { re -= o.re; im -= o.im; return *this; }
  constexpr FakeCmplx& operator*=(const FakeMP& s) noexcept { re *= s; im *= s; return *this; }
  constexpr FakeCmplx& operator*=(const FakeCmplx& o) noexcept { *this = (*this) * o; return *this; }
  constexpr FakeCmplx& operator/=(const FakeCmplx& o) noexcept { *this = (*this) / o; return *this; }
  friend constexpr FakeCmplx operator+(const FakeCmplx& a, const FakeCmplx& b) noexcept {
    return FakeCmplx(a.re + b.re, a.im + b.im);
  }
  friend constexpr FakeCmplx operator-(const FakeCmplx& a, const FakeCmplx& b) noexcept {
    return FakeCmplx(a.re - b.re, a.im - b.im);
  }
  friend constexpr FakeCmplx operator*(const FakeCmplx& a, const FakeCmplx& b) noexcept {
    return FakeCmplx(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
  }
  friend constexpr FakeCmplx operator/(const FakeCmplx& a, const FakeCmplx& b) noexcept {
    const FakeMP d = b.re * b.re + b.im * b.im;
    return FakeCmplx((a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d);
  }
  friend constexpr bool operator==(const FakeCmplx& a, const FakeCmplx& b) noexcept {
    return a.re == b.re && a.im == b.im;
  }
  friend constexpr bool operator!=(const FakeCmplx& a, const FakeCmplx& b) noexcept {
    return !(a == b);
  }
};

inline FakeCmplx conj(const FakeCmplx& z) noexcept { return FakeCmplx(z.re, -z.im); }
inline FakeMP abs(const FakeCmplx& z) noexcept { return FakeMP(std::hypot(z.re.v, z.im.v)); }
inline FakeCmplx sqrt(const FakeCmplx& z) noexcept {
  const std::complex<long double> s = std::sqrt(std::complex<long double>(z.re.v, z.im.v));
  return FakeCmplx(FakeMP(s.real()), FakeMP(s.imag()));
}

}  // namespace qtest_fakemp

namespace std {
template <>
struct numeric_limits<qtest_fakemp::FakeMP> {
  static constexpr bool is_specialized = true;
  static constexpr bool is_signed = true;
  static constexpr bool is_integer = false;
  static constexpr bool is_exact = false;
  static constexpr bool is_iec559 = false;
  static constexpr bool has_infinity = false;
  static constexpr int digits10 = std::numeric_limits<long double>::digits10;
  static constexpr qtest_fakemp::FakeMP epsilon() noexcept {
    return qtest_fakemp::FakeMP(std::numeric_limits<long double>::epsilon());
  }
  static constexpr qtest_fakemp::FakeMP max() noexcept {
    return qtest_fakemp::FakeMP(std::numeric_limits<long double>::max());
  }
  static constexpr qtest_fakemp::FakeMP min() noexcept {
    return qtest_fakemp::FakeMP(std::numeric_limits<long double>::min());
  }
};
}  // namespace std

TEST_CASE("warm_generic_non_fp_scalar_and_case2_double_real_cold_guard") {
  // 1. Generic non-floating-point scalar (exercises !std::is_floating_point_v<T> paths in quartic_warm.hpp)
  using MP = qtest_fakemp::FakeMP;
  using MC = qtest_fakemp::FakeCmplx;
  static_assert(!std::is_floating_point_v<MP>, "FakeMP must not be a builtin floating-point type");

  quartic_warm<MP, MC> qw;
  QuarticFactorHint<MP> hint;
  MC roots[4];
  const MP a(-10.0), b(35.0), c(-50.0), d(24.0);
  CHECK(qw.evaluate_hint_residual(a, b, c, d, hint) == std::numeric_limits<MP>::max());
  CHECK(!qw.solve_monic(a, b, c, d, roots, hint));
  CHECK(hint.valid);
  CHECK(qw.try_solve_monic(a + MP(1e-6), b, c, d, roots, hint));
  CHECK(qw.solve_monic(a + MP(2e-6), b, c, d, roots, hint));

  QuarticFactorHint<MP> rhint;
  MP rr[4];
  bool hit = true;
  CHECK_EQ(qw.solve_monic_real(a, b, c, d, rr, rhint, &hit), 4);
  CHECK(!hit);
  CHECK_EQ(qw.solve_monic_real(a + MP(1e-6), b, c, d, rr, rhint, &hit), 4);
  CHECK(hit);

  // Additional FakeMP paths: zero coeffs (inv_abs(0)), d==0 cubic deflation,
  // biquadratic complex y, complex conjugate warm-start roots, stale rejection, and handle_inf
  {
    QuarticFactorHint<MP> h0;
    // d == 0 with c != 0: x*(x-1)*(x-2)*(x-3)
    CHECK(!qw.solve_monic(MP(-6.0), MP(11.0), MP(-6.0), MP(0.0), roots, h0));
    CHECK_EQ(qw.solve_monic_real(MP(-6.0), MP(11.0), MP(-6.0), MP(0.0), rr, h0, &hit), 4);

    // Biquadratic with complex y: x^4 + 4 = 0
    QuarticFactorHint<MP> hbi;
    CHECK(!qw.solve_monic(MP(0.0), MP(0.0), MP(0.0), MP(4.0), roots, hbi));

    // Complex conjugate pairs: (x^2 + 2x + 5)(x^2 - 4x + 13) = x^4 - 2x^3 + 10x^2 + 6x + 65
    QuarticFactorHint<MP> hc;
    CHECK(!qw.solve_monic(MP(-2.0), MP(10.0), MP(6.0), MP(65.0), roots, hc));
    CHECK(qw.try_solve_monic(MP(-2.0 + 1e-6), MP(10.0), MP(6.0), MP(65.0), roots, hc));

    // Stale hint rejection (exercises secondary backward-stability check in FakeMP)
    CHECK(!qw.try_solve_monic(MP(20.0), MP(100.0), MP(200.0), MP(300.0), roots, hc));

    // Huge scale FakeMP (exercises handle_inf & rescaling cleanly on both 64-bit and 80-bit long double)
    QuarticFactorHint<MP> hh;
    const MP s(std::pow(std::numeric_limits<long double>::max(), 0.2L));
    CHECK(!qw.solve_monic(MP(-10.0) * s, MP(35.0) * s * s, MP(-50.0) * s * s * s,
                          MP(24.0) * s * s * s * s, roots, hh));
    // Tiny determinant fallback (inv_det == inf -> else branch nx = x - dx/det)
    QuarticFactorHint<MP> hdet;
    const MP sd(std::pow(std::numeric_limits<long double>::min(), 0.2L));
    hdet.aq = MP(-3.0) * sd; hdet.bq = MP(2.0) * sd * sd;
    hdet.cq = MP(-7.0) * sd; hdet.dq = MP(12.0) * sd * sd;
    hdet.valid = true;
    (void)qw.try_solve_monic(MP(-10.0) * sd * MP(1.0 + 1e-6), MP(35.0) * sd * sd,
                             MP(-50.0) * sd * sd * sd, MP(24.0) * sd * sd * sd * sd,
                             roots, hdet);
  }

  // 2. Case 2 double-real-root cold fallback guard in solve_monic_real_warm (L640-645):
  //    (x - 3)^2 * ((x - 3)^2 + 1) = x^4 - 12x^3 + 55x^2 - 114x + 90 with tiny +eps perturbation
  //    where complex solve_monic emits tiny non-zero imaginary parts (nreal == 0, im2 <= 64*eps*mag2)
  {
    const double pert[] = {0.0, 1e-16, 1e-15, 5e-15, 1e-14};
    for (double p : pert) {
      QuarticFactorHint<double> h;
      double r[4] = {0.0, 0.0, 0.0, 0.0};
      bool hflag = true;
      // (x^2 - 6x + 9)(x^2 - 6x + 10) + p = x^4 - 12x^3 + 55x^2 - 114x + (90 + p)
      int nr = solve_monic_real_warm(-12.0, 55.0, -114.0, 90.0 + p, r, h, &hflag);
      CHECK(!hflag);
      CHECK(nr == 0 || nr == 2);
      // Also test (x^2 - 2x - 3)^2 + 4*(x - 3)^2 + p (explicit Case 2 double real root at x=3)
      QuarticFactorHint<double> h2;
      int nr2 = solve_monic_real_warm(-4.0, 2.0, -12.0, 45.0 + p, r, h2, &hflag);
      CHECK(!hflag);
      CHECK(nr2 == 0 || nr2 == 2);
    }
  }
}

// ============================================================================
// Interleaved A/B Benchmark (--bench)
// ============================================================================
static volatile double g_warm_bench_sink = 0.0;

static void run_warm_benchmark() {
  using clk = std::chrono::steady_clock;
  const int sample_ids[4] = {0, 1, 2, 5};
  const char* names[4] = {"A", "B", "C", "F"};
  const double deltas[5] = {1e-8, 1e-6, 1e-4, 1e-2, 1e-1};
  const std::size_t N = 200000;
  const int runs = 7;

  auto stats = [](const std::vector<double>& v) {
    double m = 0.0;
    for (double x : v) m += x;
    m /= static_cast<double>(v.size());
    double var = 0.0;
    for (double x : v) var += (x - m) * (x - m);
    double se = std::sqrt(var / static_cast<double>(v.size() * (v.size() - 1)));
    return std::pair<double, double>(m, se);
  };

  std::cout << "\n=== O7 Interleaved Warm-Start Benchmark (" << runs << " x " << N
            << " quartics) ===\n";

  const quartic<double> solver;

  for (int si = 0; si < 4; ++si) {
    auto base = qtest::data::generate_sample_batch(sample_ids[si], N, 20260ULL);
    std::vector<QuarticFactorHint<double>> base_hints(N);
    for (std::size_t i = 0; i < N; ++i) {
      cd r0[4];
      (void)solve_monic_warm(base.a[i], base.b[i], base.c[i], base.d[i], r0, base_hints[i]);
    }

    std::cout << "\n--- Sample " << names[si] << " ---\n";

    // (1) Perturbation sweep: delta in {1e-8, 1e-6, 1e-4, 1e-2, 1e-1}
    for (double delta : deltas) {
      std::mt19937_64 rng(9911ULL + static_cast<uint64_t>(si) * 31ULL +
                          static_cast<uint64_t>(std::llround(-std::log10(delta) * 100.0)));
      std::uniform_real_distribution<double> u(-1.0, 1.0);
      std::vector<double> pa(N), pb(N), pc(N), pd(N);
      for (std::size_t i = 0; i < N; ++i) {
        pa[i] = base.a[i] * (1.0 + delta * u(rng));
        pb[i] = base.b[i] * (1.0 + delta * u(rng));
        pc[i] = base.c[i] * (1.0 + delta * u(rng));
        pd[i] = base.d[i] * (1.0 + delta * u(rng));
      }

      std::vector<double> t_scalar, t_warm;
      std::size_t last_hits = 0;
      std::vector<QuarticFactorHint<double>> work_hints(N);

      for (int r = 0; r < runs; ++r) {
        // Scalar solve_monic pass
        auto t0 = clk::now();
        double acc_s = 0.0;
        for (std::size_t i = 0; i < N; ++i) {
          cd roots[4];
          solver.solve_monic(pa[i], pb[i], pc[i], pd[i], roots);
          acc_s += roots[0].real();
        }
        auto t1 = clk::now();
        g_warm_bench_sink = acc_s;
        t_scalar.push_back(std::chrono::duration<double, std::nano>(t1 - t0).count() / static_cast<double>(N));

        // Reset hints to base_hints before timing warm pass
        std::copy(base_hints.begin(), base_hints.end(), work_hints.begin());

        auto t2 = clk::now();
        double acc_w = 0.0;
        std::size_t hits = 0;
        for (std::size_t i = 0; i < N; ++i) {
          cd roots[4];
          if (solve_monic_warm(pa[i], pb[i], pc[i], pd[i], roots, work_hints[i]))
            ++hits;
          acc_w += roots[0].real();
        }
        auto t3 = clk::now();
        g_warm_bench_sink = acc_w;
        last_hits = hits;
        t_warm.push_back(std::chrono::duration<double, std::nano>(t3 - t2).count() / static_cast<double>(N));
      }

      auto [ms, ses] = stats(t_scalar);
      auto [mw, sew] = stats(t_warm);
      double hit_pct = 100.0 * static_cast<double>(last_hits) / static_cast<double>(N);

      std::cout << "  delta=" << std::scientific << std::setprecision(0) << delta
                << " | scalar=" << std::fixed << std::setprecision(2) << ms << "+-" << ses << " ns"
                << " | warm=" << mw << "+-" << sew << " ns"
                << " | speedup=" << std::setprecision(2) << (ms / mw) << "x"
                << " | hit=" << std::setprecision(2) << hit_pct << "%\n";
    }

    // (2) Cold miss overhead (!hint.valid) & Stale miss overhead (shifted unrelated hint)
    std::vector<double> t_sc_cold, t_cold_miss, t_stale_miss, t_eval_res;
    for (int r = 0; r < runs; ++r) {
      // Scalar reference
      auto t0 = clk::now();
      double acc0 = 0.0;
      for (std::size_t i = 0; i < N; ++i) {
        cd roots[4];
        solver.solve_monic(base.a[i], base.b[i], base.c[i], base.d[i], roots);
        acc0 += roots[0].real();
      }
      auto t1 = clk::now();
      g_warm_bench_sink = acc0;
      t_sc_cold.push_back(std::chrono::duration<double, std::nano>(t1 - t0).count() / static_cast<double>(N));

      // Cold miss (fresh invalid hint each step)
      auto t2 = clk::now();
      double acc1 = 0.0;
      for (std::size_t i = 0; i < N; ++i) {
        QuarticFactorHint<double> cold;
        cd roots[4];
        (void)solve_monic_warm(base.a[i], base.b[i], base.c[i], base.d[i], roots, cold);
        acc1 += roots[0].real();
      }
      auto t3 = clk::now();
      g_warm_bench_sink = acc1;
      t_cold_miss.push_back(std::chrono::duration<double, std::nano>(t3 - t2).count() / static_cast<double>(N));

      // Stale miss (valid hint from unrelated polynomial shifted by N/2)
      auto t4 = clk::now();
      double acc2 = 0.0;
      for (std::size_t i = 0; i < N; ++i) {
        QuarticFactorHint<double> stale = base_hints[(i + N / 2) % N];
        cd roots[4];
        (void)solve_monic_warm(base.a[i], base.b[i], base.c[i], base.d[i], roots, stale);
        acc2 += roots[0].real();
      }
      auto t5 = clk::now();
      g_warm_bench_sink = acc2;
      t_stale_miss.push_back(std::chrono::duration<double, std::nano>(t5 - t4).count() / static_cast<double>(N));

      // Read-only evaluate_hint_residual latency
      auto t6 = clk::now();
      double acc3 = 0.0;
      for (std::size_t i = 0; i < N; ++i) {
        acc3 += evaluate_hint_residual(base.a[i], base.b[i], base.c[i], base.d[i], base_hints[i]);
      }
      auto t7 = clk::now();
      g_warm_bench_sink = acc3;
      t_eval_res.push_back(std::chrono::duration<double, std::nano>(t7 - t6).count() / static_cast<double>(N));
    }

    auto [ms, ses] = stats(t_sc_cold);
    auto [mc, sec] = stats(t_cold_miss);
    auto [mst, sest] = stats(t_stale_miss);
    auto [me, see] = stats(t_eval_res);
    std::cout << "  cold_miss  | scalar=" << std::fixed << std::setprecision(2) << ms << "+-" << ses << " ns"
              << " | warm_cold=" << mc << "+-" << sec << " ns"
              << " | overhead=" << std::showpos << (mc - ms) << " ns ("
              << (100.0 * (mc - ms) / ms) << "%)" << std::noshowpos << "\n";
    std::cout << "  stale_miss | scalar=" << ms << "+-" << ses << " ns"
              << " | warm_stale=" << mst << "+-" << sest << " ns"
              << " | overhead=" << std::showpos << (mst - ms) << " ns ("
              << (100.0 * (mst - ms) / ms) << "%)" << std::noshowpos << "\n";
    std::cout << "  eval_res   | residual_filter=" << me << "+-" << see << " ns\n";
  }
}

int main(int argc, char** argv) {
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--bench") == 0) {
      run_warm_benchmark();
      return 0;
    }
  }
  return qtest::run_all(argc, argv);
}
