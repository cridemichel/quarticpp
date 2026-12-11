#include "test_contracts.hpp"
#include "../quartic_batch_omp.hpp"

#include <array>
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
using cld = std::complex<long double>;

namespace {

struct WarmHintSoA {
  std::vector<double> aq, bq, cq, dq;
  std::vector<std::uint8_t> valid;

  explicit WarmHintSoA(std::size_t n = 0)
      : aq(n, 0.0), bq(n, 0.0), cq(n, 0.0), dq(n, 0.0), valid(n, 0) {}

  void clear_cold() {
    std::fill(valid.begin(), valid.end(), static_cast<std::uint8_t>(0));
  }

  QuarticBatchWarmHintsDouble view(std::size_t offset = 0) {
    QuarticBatchWarmHintsDouble h;
    if (offset < aq.size()) {
      h.aq = aq.data() + offset;
      h.bq = bq.data() + offset;
      h.cq = cq.data() + offset;
      h.dq = dq.data() + offset;
      h.valid = valid.data() + offset;
    }
    return h;
  }
};

template <class T>
bool bitwise_equal(const T& a, const T& b) {
  return std::memcmp(&a, &b, sizeof(T)) == 0;
}

// ============================================================================
// Adapters for M1 Shared Contracts
// ============================================================================
struct BatchWarmColdAdapter {
  void solve_many(std::size_t n,
                  const double* a, const double* b, const double* c, const double* d,
                  double* re0, double* re1, double* re2, double* re3,
                  double* im0, double* im1, double* im2, double* im3) const {
    WarmHintSoA hints(n);
    std::size_t hits = solve_batch_warm_double(
        n, a, b, c, d, re0, re1, re2, re3, im0, im1, im2, im3, hints.view());
    CHECK_EQ(hits, static_cast<std::size_t>(0));
  }
};

struct BatchWarmPerturbedAdapter {
  double delta = 1e-6;
  mutable std::size_t hits = 0;
  mutable std::size_t total = 0;

  explicit BatchWarmPerturbedAdapter(double d_val = 1e-6) : delta(d_val) {}

  void solve_many(std::size_t n,
                  const double* a, const double* b, const double* c, const double* d,
                  double* re0, double* re1, double* re2, double* re3,
                  double* im0, double* im1, double* im2, double* im3) const {
    std::mt19937_64 rng(13579ULL);
    std::uniform_real_distribution<double> u(-1.0, 1.0);

    std::vector<double> pa(n), pb(n), pc(n), pd(n);
    for (std::size_t i = 0; i < n; ++i) {
      pa[i] = a[i] * (1.0 + delta * u(rng));
      pb[i] = b[i] * (1.0 + delta * u(rng));
      pc[i] = c[i] * (1.0 + delta * u(rng));
      pd[i] = d[i] * (1.0 + delta * u(rng));
    }

    WarmHintSoA hints(n);
    std::vector<double> sre0(n), sre1(n), sre2(n), sre3(n);
    std::vector<double> sim0(n), sim1(n), sim2(n), sim3(n);
    (void)solve_batch_warm_double(
        n, pa.data(), pb.data(), pc.data(), pd.data(),
        sre0.data(), sre1.data(), sre2.data(), sre3.data(),
        sim0.data(), sim1.data(), sim2.data(), sim3.data(),
        hints.view());

    std::size_t h = solve_batch_warm_double(
        n, a, b, c, d,
        re0, re1, re2, re3, im0, im1, im2, im3,
        hints.view());
    hits += h;
    total += n;
  }
};

}  // namespace

// ============================================================================
// 1. M1 Shared Contracts: Table 1, Edge Cases, Differential (Cold & Perturbed)
// ============================================================================
TEST_CASE("batch_warm_m1_shared_contracts_cold_and_perturbed") {
  BatchWarmColdAdapter cold_adapter;
  BatchWarmPerturbedAdapter perturbed_adapter(1e-6);

  qtest::contracts::run_table1_contract(cold_adapter, true);

  // Warm-perturbed Table 1 (Cases 1-24) with constexpr N=24
  {
    constexpr std::size_t kTable1N = 24;
    auto cases = qtest::data::build_table1_24_cases(false);
    CHECK_EQ(cases.size(), kTable1N);

    std::mt19937_64 rng(13579ULL);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    double a[kTable1N], b[kTable1N], c[kTable1N], d[kTable1N];
    double pa[kTable1N], pb[kTable1N], pc[kTable1N], pd[kTable1N];
    double re0[kTable1N], re1[kTable1N], re2[kTable1N], re3[kTable1N];
    double im0[kTable1N], im1[kTable1N], im2[kTable1N], im3[kTable1N];
    for (std::size_t i = 0; i < kTable1N; ++i) {
      a[i] = cases[i].monic[0];
      b[i] = cases[i].monic[1];
      c[i] = cases[i].monic[2];
      d[i] = cases[i].monic[3];
      pa[i] = a[i] * (1.0 + 1e-6 * u(rng));
      pb[i] = b[i] * (1.0 + 1e-6 * u(rng));
      pc[i] = c[i] * (1.0 + 1e-6 * u(rng));
      pd[i] = d[i] * (1.0 + 1e-6 * u(rng));
    }

    WarmHintSoA hints(kTable1N);
    double* re_ptrs[4] = {re0, re1, re2, re3};
    double* im_ptrs[4] = {im0, im1, im2, im3};

    // Cold seed using pointer-array overload with compile-time-constant N=24
    std::size_t h0 = solve_batch_warm_double(kTable1N, pa, pb, pc, pd, re_ptrs, im_ptrs, hints.view());
    CHECK_EQ(h0, static_cast<std::size_t>(0));

    // Warm solve on exact Table 1 cases
    std::size_t h1 = solve_batch_warm_double(kTable1N, a, b, c, d, re_ptrs, im_ptrs, hints.view());
    CHECK(h1 >= 14);

    for (std::size_t i = 0; i < kTable1N; ++i) {
      pvector<cd, 4> rv;
      rv.v[0] = cd(re0[i], im0[i]);
      rv.v[1] = cd(re1[i], im1[i]);
      rv.v[2] = cd(re2[i], im2[i]);
      rv.v[3] = cd(re3[i], im3[i]);
      CHECK(qtest::all_roots_finite<double>(rv));
      CHECK_LE(qtest::max_root_rel_error<double>(rv, cases[i].expected),
               std::max(cases[i].max_rel_tol, 1e-12));
      if (cases[i].check_vieta) {
        std::array<cd, 5> cc = {d[i], c[i], b[i], a[i], 1.0};
        CHECK_LE(qtest::vieta_backward_error<double>(cc, rv), 1e-12);
      }
    }
  }

  qtest::contracts::run_edge_cases_contract(cold_adapter);
  qtest::contracts::run_edge_cases_contract(perturbed_adapter);

  qtest::contracts::run_differential_contract(cold_adapter);
  qtest::contracts::run_differential_contract(perturbed_adapter);
}

// ============================================================================
// 2. M1 Stability Contract (N=50k/sample x 6 samples, cold + warm-perturbed)
// ============================================================================
TEST_CASE("batch_warm_stability_contract_cold_and_warm_perturbed") {
  const std::size_t N = 50000;
  const double f12_limits_50k[6] = {
      qtest::data::kDefaultF12Limits[0] * 1.15,
      qtest::data::kDefaultF12Limits[1] * 1.15,
      qtest::data::kDefaultF12Limits[2] * 1.15,
      qtest::data::kDefaultF12Limits[3] * 1.15,
      qtest::data::kDefaultF12Limits[4] * 1.15,
      qtest::data::kDefaultF12Limits[5] * 1.15,
  };

  BatchWarmColdAdapter cold_adapter;
  qtest::contracts::run_6m_stability_contract(
      cold_adapter, N, f12_limits_50k, true, "batch-warm-cold");

  BatchWarmPerturbedAdapter perturbed_adapter(1e-6);
  qtest::contracts::run_6m_stability_contract(
      perturbed_adapter, N, f12_limits_50k, true, "batch-warm-perturbed-1e-6");

  const double hit_rate =
      static_cast<double>(perturbed_adapter.hits) / static_cast<double>(perturbed_adapter.total);
  std::cout << "  Batch-warm stability overall hit rate (delta=1e-6): "
            << std::fixed << std::setprecision(3) << (100.0 * hit_rate) << "%\n";
  CHECK(hit_rate > 0.99);
}

// ============================================================================
// 3. Perturbation Sweep Across Samples A, B, C, F
// ============================================================================
TEST_CASE("batch_warm_perturbation_sweep_samples_ABCF") {
  const int sample_ids[4] = {0, 1, 2, 5};
  const char* names[4] = {"A", "B", "C", "F"};
  const double deltas[5] = {1e-8, 1e-6, 1e-4, 1e-2, 1e-1};
  const std::size_t N = 2005;  // exercises 501 AVX2 vectors + 1 scalar tail

  std::cout << "=== O7+O8 Batch Warm Perturbation Sweep (N=" << N << "/sample) ===\n";

  std::vector<double> re0(N), re1(N), re2(N), re3(N);
  std::vector<double> im0(N), im1(N), im2(N), im3(N);
  std::vector<double> ref_re0(N), ref_re1(N), ref_re2(N), ref_re3(N);
  std::vector<double> ref_im0(N), ref_im1(N), ref_im2(N), ref_im3(N);
  std::vector<double> pa(N), pb(N), pc(N), pd(N);

  for (int si = 0; si < 4; ++si) {
    auto batch = qtest::data::generate_sample_batch(sample_ids[si], N, 5500ULL);
    WarmHintSoA base_hints(N);
    std::size_t cold_hits = solve_batch_warm_double(
        N, batch.a.data(), batch.b.data(), batch.c.data(), batch.d.data(),
        re0.data(), re1.data(), re2.data(), re3.data(),
        im0.data(), im1.data(), im2.data(), im3.data(),
        base_hints.view());
    CHECK_EQ(cold_hits, static_cast<std::size_t>(0));
    for (std::size_t i = 0; i < N; ++i) {
      CHECK_EQ(base_hints.valid[i], static_cast<std::uint8_t>(1));
    }

    for (double delta : deltas) {
      std::mt19937_64 rng(7000ULL + static_cast<uint64_t>(si) * 97ULL +
                          static_cast<uint64_t>(std::llround(-std::log10(delta) * 100.0)));
      std::uniform_real_distribution<double> u(-1.0, 1.0);
      for (std::size_t i = 0; i < N; ++i) {
        pa[i] = batch.a[i] * (1.0 + delta * u(rng));
        pb[i] = batch.b[i] * (1.0 + delta * u(rng));
        pc[i] = batch.c[i] * (1.0 + delta * u(rng));
        pd[i] = batch.d[i] * (1.0 + delta * u(rng));
      }

      WarmHintSoA hints = base_hints;
      std::size_t hits = solve_batch_warm_double(
          N, pa.data(), pb.data(), pc.data(), pd.data(),
          re0.data(), re1.data(), re2.data(), re3.data(),
          im0.data(), im1.data(), im2.data(), im3.data(),
          hints.view());

      solve_batch_double(
          N, pa.data(), pb.data(), pc.data(), pd.data(),
          ref_re0.data(), ref_re1.data(), ref_re2.data(), ref_re3.data(),
          ref_im0.data(), ref_im1.data(), ref_im2.data(), ref_im3.data());

      std::size_t gt12_diff = 0;
      std::size_t gt12_vieta = 0;
      double max_vieta = 0.0;
      double max_well_cond_diff = 0.0;

      for (std::size_t i = 0; i < N; ++i) {
        cd rw[4] = {cd(re0[i], im0[i]), cd(re1[i], im1[i]),
                    cd(re2[i], im2[i]), cd(re3[i], im3[i])};
        std::array<cd, 4> ref = {cd(ref_re0[i], ref_im0[i]), cd(ref_re1[i], ref_im1[i]),
                                 cd(ref_re2[i], ref_im2[i]), cd(ref_re3[i], ref_im3[i])};
        pvector<cd, 4> got;
        for (int k = 0; k < 4; ++k) got.v[k] = rw[k];
        CHECK(qtest::all_roots_finite<double>(got));

        double es[4];
        qtest::data::vieta_rel_errors_4<double>(pa[i], pb[i], pc[i], pd[i], rw, es);
        double ve = std::max({es[0], es[1], es[2], es[3]});
        if (ve > max_vieta) max_vieta = ve;
        if (ve > 1e-12) ++gt12_vieta;

        double rd = qtest::max_root_rel_error<double>(got, ref);
        if (rd > 1e-12) ++gt12_diff;

        double min_sep = 1e300;
        for (int p = 0; p < 4; ++p) {
          for (int q = p + 1; q < 4; ++q) {
            double sep = std::abs(ref[p] - ref[q]);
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

      if (delta <= 1e-6) {
        CHECK(hit_rate > 0.99);
      } else if (delta <= 1e-4) {
        CHECK(hit_rate > 0.95);
      }
      CHECK_LE(max_well_cond_diff, 1e-12);
      CHECK_LE(max_vieta, 1e-10);
      CHECK_LE(f12_vieta, 5e-3);
      CHECK_LE(f12_diff, 1.5e-2);
    }
  }
}

// ============================================================================
// 4. Mixed-Lane Vectors (All 16 4-bit Hit/Miss Patterns!)
// ============================================================================
TEST_CASE("batch_warm_mixed_lane_all_16_patterns") {
  // Base well-separated quartic: (x-1)(x-2)(x-3)(x-4) = x^4 - 10x^3 + 35x^2 - 50x + 24
  // Factors: (x^2 - 3x + 2)(x^2 - 7x + 12)
  const double a0 = -10.0, b0 = 35.0, c0 = -50.0, d0 = 24.0;
  // Perturbed target for hit lanes:
  const double pa = a0 * (1.0 + 1e-5);
  const double pb = b0 * (1.0 - 1e-5);
  const double pc = c0 * (1.0 + 1e-5);
  const double pd = d0 * (1.0 - 1e-5);

  cd ref_hit[4];
  solve_monic(pa, pb, pc, pd, ref_hit);

  for (int pattern = 0; pattern < 16; ++pattern) {
    double a[4], b[4], c[4], d[4];
    double re0[4], re1[4], re2[4], re3[4];
    double im0[4], im1[4], im2[4], im3[4];
    WarmHintSoA hints(4);
    std::uint8_t hit_mask[4] = {9, 9, 9, 9};

    const double sent_re[4] = {111.25, -222.5, 333.75, -444.125};
    const double sent_im[4] = {-55.5, 66.25, -77.75, 88.125};

    std::size_t expected_hits = 0;
    for (int k = 0; k < 4; ++k) {
      a[k] = pa;
      b[k] = pb;
      c[k] = pc;
      d[k] = pd;
      re0[k] = sent_re[0] + k;
      re1[k] = sent_re[1] + k;
      re2[k] = sent_re[2] + k;
      re3[k] = sent_re[3] + k;
      im0[k] = sent_im[0] - k;
      im1[k] = sent_im[1] - k;
      im2[k] = sent_im[2] - k;
      im3[k] = sent_im[3] - k;

      if (pattern & (1 << k)) {
        hints.aq[k] = -3.0;
        hints.bq[k] = 2.0;
        hints.cq[k] = -7.0;
        hints.dq[k] = 12.0;
        hints.valid[k] = static_cast<std::uint8_t>(1 + k);  // arbitrary non-zero valid byte
        ++expected_hits;
      } else {
        // Alternate cold vs stale vs singular miss types
        if (k % 3 == 0) {
          hints.aq[k] = -3.0;
          hints.bq[k] = 2.0;
          hints.cq[k] = -7.0;
          hints.dq[k] = 12.0;
          hints.valid[k] = 0;  // cold
        } else if (k % 3 == 1) {
          hints.aq[k] = 10.0;
          hints.bq[k] = 25.0;
          hints.cq[k] = -4.0;
          hints.dq[k] = 13.0;
          hints.valid[k] = 42;  // stale valid
        } else {
          // Perturbed (x^2+1)^2 with singular hint -> det == 0
          a[k] = 0.0;
          b[k] = 2.0;
          c[k] = 0.0;
          d[k] = 1.0001;
          hints.aq[k] = 0.0;
          hints.bq[k] = 1.0;
          hints.cq[k] = 0.0;
          hints.dq[k] = 1.0;
          hints.valid[k] = 255;
        }
      }
    }

    // Snapshot before try_solve_batch_warm_double
    const WarmHintSoA hints_before = hints;
    double re0_b[4], re1_b[4], re2_b[4], re3_b[4];
    double im0_b[4], im1_b[4], im2_b[4], im3_b[4];
    std::memcpy(re0_b, re0, sizeof(re0));
    std::memcpy(re1_b, re1, sizeof(re1));
    std::memcpy(re2_b, re2, sizeof(re2));
    std::memcpy(re3_b, re3, sizeof(re3));
    std::memcpy(im0_b, im0, sizeof(im0));
    std::memcpy(im1_b, im1, sizeof(im1));
    std::memcpy(im2_b, im2, sizeof(im2));
    std::memcpy(im3_b, im3, sizeof(im3));

    std::size_t got_hits = try_solve_batch_warm_double(
        4, a, b, c, d, re0, re1, re2, re3, im0, im1, im2, im3,
        hints.view(), hit_mask);
    CHECK_EQ(got_hits, expected_hits);

    for (int k = 0; k < 4; ++k) {
      if (pattern & (1 << k)) {
        CHECK_EQ(hit_mask[k], static_cast<std::uint8_t>(1));
        CHECK_EQ(hints.valid[k], static_cast<std::uint8_t>(1));
        pvector<cd, 4> got;
        got.v[0] = cd(re0[k], im0[k]);
        got.v[1] = cd(re1[k], im1[k]);
        got.v[2] = cd(re2[k], im2[k]);
        got.v[3] = cd(re3[k], im3[k]);
        std::array<cd, 4> ref_arr = {ref_hit[0], ref_hit[1], ref_hit[2], ref_hit[3]};
        CHECK_LE(qtest::max_root_rel_error<double>(got, ref_arr), 1e-12);
      } else {
        CHECK_EQ(hit_mask[k], static_cast<std::uint8_t>(0));
        // Bit-for-bit untouched roots and hints!
        CHECK(bitwise_equal(re0[k], re0_b[k]));
        CHECK(bitwise_equal(re1[k], re1_b[k]));
        CHECK(bitwise_equal(re2[k], re2_b[k]));
        CHECK(bitwise_equal(re3[k], re3_b[k]));
        CHECK(bitwise_equal(im0[k], im0_b[k]));
        CHECK(bitwise_equal(im1[k], im1_b[k]));
        CHECK(bitwise_equal(im2[k], im2_b[k]));
        CHECK(bitwise_equal(im3[k], im3_b[k]));
        CHECK(bitwise_equal(hints.aq[k], hints_before.aq[k]));
        CHECK(bitwise_equal(hints.bq[k], hints_before.bq[k]));
        CHECK(bitwise_equal(hints.cq[k], hints_before.cq[k]));
        CHECK(bitwise_equal(hints.dq[k], hints_before.dq[k]));
        CHECK_EQ(hints.valid[k], hints_before.valid[k]);
      }
    }

    // Now test solve_batch_warm_double on the exact same mixed pattern!
    WarmHintSoA hints2 = hints_before;
    std::size_t got_hits2 = solve_batch_warm_double(
        4, a, b, c, d, re0, re1, re2, re3, im0, im1, im2, im3, hints2.view());
    CHECK_EQ(got_hits2, expected_hits);
    for (int k = 0; k < 4; ++k) {
      CHECK_EQ(hints2.valid[k], static_cast<std::uint8_t>(1));
      cd rref[4];
      solve_monic(a[k], b[k], c[k], d[k], rref);
      pvector<cd, 4> got;
      got.v[0] = cd(re0[k], im0[k]);
      got.v[1] = cd(re1[k], im1[k]);
      got.v[2] = cd(re2[k], im2[k]);
      got.v[3] = cd(re3[k], im3[k]);
      std::array<cd, 4> ref_arr = {rref[0], rref[1], rref[2], rref[3]};
      CHECK(qtest::all_roots_finite<double>(got));
      CHECK_LE(qtest::max_root_rel_error<double>(got, ref_arr), 1e-10);
    }
  }
}

// ============================================================================
// 5. Bit-for-Bit Untouched Misses: NaN, Inf, Stale, Cold, Singular, Nulls
// ============================================================================
TEST_CASE("batch_warm_try_bit_for_bit_untouched_edge_rejections") {
  const double a0 = -10.0, b0 = 35.0, c0 = -50.0, d0 = 24.0;
  const double qnan = std::numeric_limits<double>::quiet_NaN();
  const double pinf = std::numeric_limits<double>::infinity();
  const double ninf = -std::numeric_limits<double>::infinity();

  struct BadCase {
    double a, b, c, d;
    double aq, bq, cq, dq;
    std::uint8_t valid;
    double err_gate;
    int max_iters;
  };

  std::vector<BadCase> cases;
  // Cold
  cases.push_back({a0, b0, c0, d0, -3.0, 2.0, -7.0, 12.0, 0, 0.25, 5});
  // Stale
  cases.push_back({a0, b0, c0, d0, 10.0, 25.0, -4.0, 13.0, 7, 0.25, 5});
  // NaN / +Inf / -Inf in each hint field and each coeff
  const double bads[3] = {qnan, pinf, ninf};
  for (double bv : bads) {
    cases.push_back({a0, b0, c0, d0, bv, 2.0, -7.0, 12.0, 1, 0.25, 5});
    cases.push_back({a0, b0, c0, d0, -3.0, bv, -7.0, 12.0, 1, 0.25, 5});
    cases.push_back({a0, b0, c0, d0, -3.0, 2.0, bv, 12.0, 1, 0.25, 5});
    cases.push_back({a0, b0, c0, d0, -3.0, 2.0, -7.0, bv, 1, 0.25, 5});
    cases.push_back({bv, b0, c0, d0, -3.0, 2.0, -7.0, 12.0, 1, 0.25, 5});
    cases.push_back({a0, bv, c0, d0, -3.0, 2.0, -7.0, 12.0, 1, 0.25, 5});
    cases.push_back({a0, b0, bv, d0, -3.0, 2.0, -7.0, 12.0, 1, 0.25, 5});
    cases.push_back({a0, b0, c0, bv, -3.0, 2.0, -7.0, 12.0, 1, 0.25, 5});
  }
  // Huge finite hint -> residual overflow
  cases.push_back({a0, b0, c0, d0, 1e200, 1e200, 1e200, 1e200, 1, 0.25, 5});
  // NaN and negative err_gate reject even exact hint
  cases.push_back({a0, b0, c0, d0, -3.0, 2.0, -7.0, 12.0, 1, qnan, 5});
  cases.push_back({a0, b0, c0, d0, -3.0, 2.0, -7.0, 12.0, 1, -1.0, 5});
  // Close hint inside err_gate with max_iters=0 fails acceptance tol
  cases.push_back({a0, b0, c0, d0, -3.001, 2.001, -6.999, 12.001, 1, 0.25, 0});
  // Singular resultant (x^2+1)^2 perturbed -> det == 0
  cases.push_back({0.0, 2.0, 0.0, 1.0001, 0.0, 1.0, 0.0, 1.0, 1, 0.25, 5});
  // Non-finite det overflow inside NR
  cases.push_back({-1.01e154, 1.00001e306, -1.1e307, 1e307, -1.01e154, 1e306, -11.0, 10.0, 1, 0.25, 5});
  // Subnormal det -> inv_det == Inf inside AVX2 NR
  {
    const double s = 1e-78;
    const double aq = -1.0 * s, bq = 1.0 * s * s;
    const double cq = -2.0 * s, dq = 2.0 * s * s;
    const double sa = aq + cq;
    const double sb = bq + aq * cq + dq;
    const double sc = bq * cq + aq * dq;
    const double sd = bq * dq;
    cases.push_back({sa, sb, sc, sd, aq * (1.0 + 1e-4), bq, cq * (1.0 - 1e-4), dq, 1, 0.25, 5});
  }

  for (const auto& tc : cases) {
    // Pack 5 lanes (4-wide vector + 1 scalar tail) with the same bad case!
    const std::size_t n = 5;
    double a[5], b[5], c[5], d[5];
    double re0[5], re1[5], re2[5], re3[5];
    double im0[5], im1[5], im2[5], im3[5];
    WarmHintSoA hints(n);
    std::uint8_t hit_mask[5] = {9, 9, 9, 9, 9};

    for (std::size_t k = 0; k < n; ++k) {
      a[k] = tc.a; b[k] = tc.b; c[k] = tc.c; d[k] = tc.d;
      hints.aq[k] = tc.aq; hints.bq[k] = tc.bq; hints.cq[k] = tc.cq; hints.dq[k] = tc.dq;
      hints.valid[k] = tc.valid;
      re0[k] = 12.5 + k; re1[k] = -34.25 + k; re2[k] = 56.75 + k; re3[k] = -78.125 + k;
      im0[k] = -1.5 - k; im1[k] = 2.25 - k; im2[k] = -3.75 - k; im3[k] = 4.125 - k;
    }

    const WarmHintSoA hb = hints;
    double re0_b[5], re1_b[5], re2_b[5], re3_b[5];
    double im0_b[5], im1_b[5], im2_b[5], im3_b[5];
    std::memcpy(re0_b, re0, sizeof(re0)); std::memcpy(re1_b, re1, sizeof(re1));
    std::memcpy(re2_b, re2, sizeof(re2)); std::memcpy(re3_b, re3, sizeof(re3));
    std::memcpy(im0_b, im0, sizeof(im0)); std::memcpy(im1_b, im1, sizeof(im1));
    std::memcpy(im2_b, im2, sizeof(im2)); std::memcpy(im3_b, im3, sizeof(im3));

    std::size_t hits = try_solve_batch_warm_double(
        n, a, b, c, d, re0, re1, re2, re3, im0, im1, im2, im3,
        hints.view(), hit_mask, tc.err_gate, tc.max_iters);

    // Note: subnormal det case may hit in scalar tail (quartic_warm handles !is_finite(inv_det))
    // while AVX2 misses cleanly; for all other cases hits must be 0!
    if (tc.a != -3.0e-78) {
      CHECK_EQ(hits, static_cast<std::size_t>(0));
    }
    for (std::size_t k = 0; k < n; ++k) {
      if (hit_mask[k] == 0) {
        CHECK(bitwise_equal(re0[k], re0_b[k]));
        CHECK(bitwise_equal(re1[k], re1_b[k]));
        CHECK(bitwise_equal(re2[k], re2_b[k]));
        CHECK(bitwise_equal(re3[k], re3_b[k]));
        CHECK(bitwise_equal(im0[k], im0_b[k]));
        CHECK(bitwise_equal(im1[k], im1_b[k]));
        CHECK(bitwise_equal(im2[k], im2_b[k]));
        CHECK(bitwise_equal(im3[k], im3_b[k]));
        CHECK(bitwise_equal(hints.aq[k], hb.aq[k]));
        CHECK(bitwise_equal(hints.bq[k], hb.bq[k]));
        CHECK(bitwise_equal(hints.cq[k], hb.cq[k]));
        CHECK(bitwise_equal(hints.dq[k], hb.dq[k]));
        CHECK_EQ(hints.valid[k], hb.valid[k]);
      }
    }
  }

  // Test hit_mask == nullptr (with all-cold vector, hit vector, and scalar tail),
  // pointer-array try overload, and null-storage hints
  {
    const std::size_t M = 9;
    double a[9], b[9], c[9], d[9];
    double re0[9], re1[9], re2[9], re3[9];
    double im0[9], im1[9], im2[9], im3[9];
    double* re_p[4] = {re0, re1, re2, re3};
    double* im_p[4] = {im0, im1, im2, im3};
    WarmHintSoA hints(M);
    for (std::size_t k = 0; k < M; ++k) {
      a[k] = a0; b[k] = b0; c[k] = c0; d[k] = d0;
      hints.aq[k] = -3.0; hints.bq[k] = 2.0; hints.cq[k] = -7.0; hints.dq[k] = 12.0;
      hints.valid[k] = (k < 4) ? 0 : 1;  // lanes 0..3 cold (v4==0), lanes 4..7 + tail 8 hit
    }
    // Exact repeat with max_iters=0 and hit_mask=nullptr
    std::size_t h_null_mask = try_solve_batch_warm_double(
        M, a, b, c, d, re_p, im_p, hints.view(), nullptr, 0.0, 0);
    CHECK_EQ(h_null_mask, static_cast<std::size_t>(5));

    // Null-storage hints in try_solve_batch_warm_double and solve_batch_warm_double
    QuarticBatchWarmHintsDouble null_hints;
    std::uint8_t hm[4] = {1, 1, 1, 1};
    CHECK_EQ(try_solve_batch_warm_double(4, a, b, c, d, re_p, im_p, null_hints, hm),
             static_cast<std::size_t>(0));
    for (int k = 0; k < 4; ++k) CHECK_EQ(hm[k], static_cast<std::uint8_t>(0));
    CHECK_EQ(try_solve_batch_warm_double(4, a, b, c, d, re_p, im_p, null_hints, nullptr),
             static_cast<std::size_t>(0));

    CHECK_EQ(solve_batch_warm_double(4, a, b, c, d, re_p, im_p, null_hints),
             static_cast<std::size_t>(0));
    for (int k = 0; k < 4; ++k) {
      pvector<cd, 4> got;
      got.v[0] = cd(re0[k], im0[k]); got.v[1] = cd(re1[k], im1[k]);
      got.v[2] = cd(re2[k], im2[k]); got.v[3] = cd(re3[k], im3[k]);
      std::array<cd, 4> exp = {cd(1.0, 0.0), cd(2.0, 0.0), cd(3.0, 0.0), cd(4.0, 0.0)};
      CHECK_LE(qtest::max_root_rel_error<double>(got, exp), 1e-13);
    }
  }
}

// ============================================================================
// 6. Sizes (0,1,2,3,4,5,24,63,64,65,300,1025), Miss-Tile Flushes, Unaligned
// ============================================================================
TEST_CASE("batch_warm_sizes_tile_boundaries_and_unaligned_buffers") {
  // N = 0 with null pointers must be a safe no-op
  QuarticBatchWarmHintsDouble empty_hints;
  CHECK_EQ(try_solve_batch_warm_double(0, nullptr, nullptr, nullptr, nullptr,
                                       nullptr, nullptr, nullptr, nullptr,
                                       nullptr, nullptr, nullptr, nullptr,
                                       empty_hints, nullptr),
           static_cast<std::size_t>(0));
  CHECK_EQ(solve_batch_warm_double(0, nullptr, nullptr, nullptr, nullptr,
                                   nullptr, nullptr, nullptr, nullptr,
                                   nullptr, nullptr, nullptr, nullptr,
                                   empty_hints),
           static_cast<std::size_t>(0));

  const std::size_t sizes[] = {1, 2, 3, 4, 5, 24, 63, 64, 65, 130, 300, 1025};
  for (std::size_t N : sizes) {
    auto batch = qtest::data::generate_sample_batch(1, N, 4242ULL + N);

    // Unaligned buffers: allocate N + 1 and offset by +1 (8-byte aligned, NOT 32-byte!)
    std::vector<double> a(N + 1), b(N + 1), c(N + 1), d(N + 1);
    std::vector<double> re0(N + 1), re1(N + 1), re2(N + 1), re3(N + 1);
    std::vector<double> im0(N + 1), im1(N + 1), im2(N + 1), im3(N + 1);
    std::vector<std::uint8_t> hm(N + 1, 9);
    WarmHintSoA hints(N + 1);

    for (std::size_t i = 0; i < N; ++i) {
      a[i + 1] = batch.a[i];
      b[i + 1] = batch.b[i];
      c[i + 1] = batch.c[i];
      d[i + 1] = batch.d[i];
    }

    // (a) Cold solve_batch_warm_double (exercises kColdChunk=256 for N=300, 1025!)
    std::size_t h0 = solve_batch_warm_double(
        N, a.data() + 1, b.data() + 1, c.data() + 1, d.data() + 1,
        re0.data() + 1, re1.data() + 1, re2.data() + 1, re3.data() + 1,
        im0.data() + 1, im1.data() + 1, im2.data() + 1, im3.data() + 1,
        hints.view(1));
    CHECK_EQ(h0, static_cast<std::size_t>(0));

    // (b) Perturbed warm pass with ~50% stale misses on N>=63 to force kMissTile=64 flushes
    std::mt19937_64 rng(9001ULL + N);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    std::vector<double> pa(N + 1), pb(N + 1), pc(N + 1), pd(N + 1);
    for (std::size_t i = 0; i < N; ++i) {
      pa[i + 1] = a[i + 1] * (1.0 + 1e-6 * u(rng));
      pb[i + 1] = b[i + 1] * (1.0 + 1e-6 * u(rng));
      pc[i + 1] = c[i + 1] * (1.0 + 1e-6 * u(rng));
      pd[i + 1] = d[i + 1] * (1.0 + 1e-6 * u(rng));
    }

    // First verify try_solve_batch_warm_double with unaligned buffers
    WarmHintSoA hints_try = hints;
    std::size_t ht = try_solve_batch_warm_double(
        N, pa.data() + 1, pb.data() + 1, pc.data() + 1, pd.data() + 1,
        re0.data() + 1, re1.data() + 1, re2.data() + 1, re3.data() + 1,
        im0.data() + 1, im1.data() + 1, im2.data() + 1, im3.data() + 1,
        hints_try.view(1), hm.data() + 1);
    std::size_t mask_sum = 0;
    for (std::size_t i = 0; i < N; ++i) mask_sum += hm[i + 1];
    CHECK_EQ(ht, mask_sum);

    // Corrupt every 2nd hint to stale (valid=1 but wrong factors) + some cold runs
    // to exercise BOTH kMissTile=64 flushes AND cold-warm-cold transitions!
    for (std::size_t i = 0; i < N; ++i) {
      if (i >= 8 && i < 16) {
        hints.valid[i + 1] = 0;  // contiguous cold sub-run inside warm batch
      } else if (i % 2 == 1) {
        hints.aq[i + 1] = 100.0;
        hints.bq[i + 1] = 200.0;
        hints.cq[i + 1] = -50.0;
        hints.dq[i + 1] = 300.0;
        hints.valid[i + 1] = 1;  // stale miss -> goes into miss tile!
      }
    }

    std::size_t hw = solve_batch_warm_double(
        N, pa.data() + 1, pb.data() + 1, pc.data() + 1, pd.data() + 1,
        re0.data() + 1, re1.data() + 1, re2.data() + 1, re3.data() + 1,
        im0.data() + 1, im1.data() + 1, im2.data() + 1, im3.data() + 1,
        hints.view(1));
    CHECK(hw <= N);

    // Verify every root against cold solve_batch_double
    std::vector<double> rre0(N), rre1(N), rre2(N), rre3(N);
    std::vector<double> rim0(N), rim1(N), rim2(N), rim3(N);
    solve_batch_double(N, pa.data() + 1, pb.data() + 1, pc.data() + 1, pd.data() + 1,
                       rre0.data(), rre1.data(), rre2.data(), rre3.data(),
                       rim0.data(), rim1.data(), rim2.data(), rim3.data());

    for (std::size_t i = 0; i < N; ++i) {
      pvector<cd, 4> got;
      got.v[0] = cd(re0[i + 1], im0[i + 1]);
      got.v[1] = cd(re1[i + 1], im1[i + 1]);
      got.v[2] = cd(re2[i + 1], im2[i + 1]);
      got.v[3] = cd(re3[i + 1], im3[i + 1]);
      std::array<cd, 4> ref = {cd(rre0[i], rim0[i]), cd(rre1[i], rim1[i]),
                               cd(rre2[i], rim2[i]), cd(rre3[i], rim3[i])};
      CHECK(qtest::all_roots_finite<double>(got));
      CHECK_LE(qtest::max_root_rel_error<double>(got, ref), 1e-10);
      CHECK_EQ(hints.valid[i + 1], static_cast<std::uint8_t>(1));
    }
  }
}

// ============================================================================
// 7. Case 2 Conjugate-Pair Hint Synthesis, Scaling Guards, & Secondary Accept
// ============================================================================
TEST_CASE("batch_warm_case2_synthesis_scaling_guards_and_secondary_accept") {
  // (a) Confirmed Case 2 (d2 > 0) quartics: cold solve_batch_warm_double
  //     synthesizes valid real quadratic factors -> perturbed warm gets 100% hits!
  {
    const std::size_t M = 68;  // 17 AVX2 vectors
    std::vector<double> a(M), b(M), c(M), d(M);
    std::mt19937_64 rng(7777ULL);
    std::uniform_real_distribution<double> u(-0.5, 0.5);
    quartic<double> Q;
    std::size_t found = 0;
    while (found < M) {
      double x1 = u(rng), y1 = u(rng), x2 = u(rng), y2 = u(rng);
      if (std::abs(y1) < 0.05 || std::abs(y2) < 0.05) continue;
      std::array<cld, 4> xr = {cld(x1, y1), cld(x1, -y1), cld(x2, y2), cld(x2, -y2)};
      auto coeff = qtest::coeffs_from_real_roots_ld<double>(xr);
      double ca = coeff[3], cb = coeff[2], cc = coeff[1], cdv = coeff[0];
      double phi0 = 0.0;
      QuarticTestAccess::calc_phi0(Q, ca, cb, cc, cdv, phi0, 0);
      double l1 = 0.5 * ca;
      double d2 = (2.0 * cb / 3.0) - phi0 - l1 * l1;
      if (d2 <= 0.1 * (std::abs(2.0 * cb / 3.0) + std::abs(phi0) + l1 * l1)) continue;
      a[found] = ca; b[found] = cb; c[found] = cc; d[found] = cdv;
      ++found;
    }

    WarmHintSoA hints(M);
    std::vector<double> re0(M), re1(M), re2(M), re3(M);
    std::vector<double> im0(M), im1(M), im2(M), im3(M);
    CHECK_EQ(solve_batch_warm_double(M, a.data(), b.data(), c.data(), d.data(),
                                     re0.data(), re1.data(), re2.data(), re3.data(),
                                     im0.data(), im1.data(), im2.data(), im3.data(),
                                     hints.view()),
             static_cast<std::size_t>(0));
    for (std::size_t i = 0; i < M; ++i) {
      CHECK_EQ(hints.valid[i], static_cast<std::uint8_t>(1));
    }

    std::vector<double> pa(M), pb(M), pc(M), pd(M);
    for (std::size_t i = 0; i < M; ++i) {
      pa[i] = a[i] * (1.0 + 1e-6 * u(rng));
      pb[i] = b[i] * (1.0 + 1e-6 * u(rng));
      pc[i] = c[i] * (1.0 + 1e-6 * u(rng));
      pd[i] = d[i] * (1.0 + 1e-6 * u(rng));
    }

    std::vector<std::uint8_t> hm(M, 0);
    std::size_t hits = try_solve_batch_warm_double(
        M, pa.data(), pb.data(), pc.data(), pd.data(),
        re0.data(), re1.data(), re2.data(), re3.data(),
        im0.data(), im1.data(), im2.data(), im3.data(),
        hints.view(), hm.data());
    CHECK_EQ(hits, M);

    for (std::size_t i = 0; i < M; ++i) {
      cd rref[4];
      solve_monic(pa[i], pb[i], pc[i], pd[i], rref);
      pvector<cd, 4> got;
      got.v[0] = cd(re0[i], im0[i]); got.v[1] = cd(re1[i], im1[i]);
      got.v[2] = cd(re2[i], im2[i]); got.v[3] = cd(re3[i], im3[i]);
      std::array<cd, 4> ref = {rref[0], rref[1], rref[2], rref[3]};
      CHECK_LE(qtest::max_root_rel_error<double>(got, ref), 1e-12);
    }
  }

  // (b) Extreme scaling in BOTH all-hit (4/4) and partial-hit (2/4) AVX2 vectors
  {
    const double s = 1e-156;
    const double taq = -3.0 * s, tbq = 2.0 * s * s;
    const double tcq = -7.0 * s, tdq = 12.0 * s * s;
    const double ta = taq + tcq;
    const double tb = tbq + taq * tcq + tdq;
    const double tc = tbq * tcq + taq * tdq;
    const double td = tbq * tdq;

    double a[4] = {-1.01e154, 0.0, ta, 1.7e308};
    double b[4] = {1e306, 1e306, tb, -1.7e308};
    double c[4] = {-1.1e307, 0.0, tc, 0.0};
    double d[4] = {1e307, 4e306, td, 0.0};
    WarmHintSoA hints(4);
    hints.aq = {-1.01e154, 0.0, taq, 1.7e308};
    hints.bq = {1e306, 1e306, tbq, -1.7e308};
    hints.cq = {-11.0, 0.0, tcq, 0.0};
    hints.dq = {10.0, 4.0, tdq, 0.0};
    hints.valid = {1, 1, 1, 1};

    double re0[4], re1[4], re2[4], re3[4];
    double im0[4], im1[4], im2[4], im3[4];
    std::uint8_t hm[4] = {0, 0, 0, 0};

    // Full 4/4 hit with extreme scale_bits != 0
    CHECK_EQ(try_solve_batch_warm_double(4, a, b, c, d, re0, re1, re2, re3,
                                         im0, im1, im2, im3, hints.view(), hm, 0.25, 0),
             static_cast<std::size_t>(4));
    for (int k = 0; k < 4; ++k) {
      pvector<cd, 4> got;
      got.v[0] = cd(re0[k], im0[k]); got.v[1] = cd(re1[k], im1[k]);
      got.v[2] = cd(re2[k], im2[k]); got.v[3] = cd(re3[k], im3[k]);
      CHECK(qtest::all_roots_finite<double>(got));
    }

    // Partial 2/4 hit with extreme scale_bits != 0
    hints.valid = {1, 0, 1, 0};
    CHECK_EQ(try_solve_batch_warm_double(4, a, b, c, d, re0, re1, re2, re3,
                                         im0, im1, im2, im3, hints.view(), hm, 0.25, 0),
             static_cast<std::size_t>(2));
    CHECK_EQ(hm[0], static_cast<std::uint8_t>(1));
    CHECK_EQ(hm[1], static_cast<std::uint8_t>(0));
    CHECK_EQ(hm[2], static_cast<std::uint8_t>(1));
    CHECK_EQ(hm[3], static_cast<std::uint8_t>(0));
  }

  // (c) Secondary backward-stability acceptance (benign additive cancellation in b)
  //     Construct exact factors with |bq + aq*cq + dq| ~ 1e-12 while |bq|,|dq| ~ 1:
  //     (x^2 + 0*x + 1)(x^2 + 0*x - (1 - 1e-12)) -> b = 1e-12, d = -(1 - 1e-12)
  //     Perturb bq by 2 ULP -> |f2|/|b| ~ 4e-4 >> 64*meps, but |f2| <= 16*meps*(|b|+|bq|+|dq|)!
  {
    const double aq = 0.0, bq = 1.0, cq = 0.0, dq = -1.0 + 1e-12;
    const double ca = aq + cq;
    const double cb = bq + aq * cq + dq;
    const double cc = bq * cq + aq * dq;
    const double cdv = bq * dq;

    double a[4] = {ca, ca, ca, ca};
    double b[4] = {cb, cb, cb, cb};
    double c[4] = {cc, cc, cc, cc};
    double d[4] = {cdv, cdv, cdv, cdv};
    WarmHintSoA hints(4);
    for (int k = 0; k < 4; ++k) {
      hints.aq[k] = aq;
      hints.bq[k] = bq + 2.0 * std::numeric_limits<double>::epsilon();
      hints.cq[k] = cq;
      hints.dq[k] = dq;
      hints.valid[k] = 1;
    }
    double re0[4], re1[4], re2[4], re3[4];
    double im0[4], im1[4], im2[4], im3[4];
    std::uint8_t hm[4] = {0, 0, 0, 0};
    // With max_iters = 0, primary errf > 64*meps due to 1/|b| ~ 1e12,
    // so secondary backward-stability check rescues all 4 lanes!
    std::size_t hits = try_solve_batch_warm_double(
        4, a, b, c, d, re0, re1, re2, re3, im0, im1, im2, im3,
        hints.view(), hm, 0.25, 0);
    CHECK_EQ(hits, static_cast<std::size_t>(4));
  }

  // (d) Direct test of extract_hints_from_roots_batch edge cases on AVX2 builds
#if defined(__AVX2__)
  {
    // Lane 0: 4R normal (adjacent pairing)
    // Lane 1: 4C non-adjacent Case 3 ordering (triggers scalar fallback lane)
    // Lane 2: Huge roots whose product overflows to Inf (fast_mask=1, ok_mask=0 -> valid=0)
    // Lane 3: NaN root (fast_mask=0 -> scalar fallback sets valid=0)
    double re0[5] = {1.0, 1.0, 1e200, std::numeric_limits<double>::quiet_NaN(), 0.0};
    double im0[5] = {0.0, 2.0, 1e200, 0.0, 0.0};
    double re1[5] = {2.0, 3.0, 1e200, 1.0, 1.0};
    double im1[5] = {0.0, 4.0, -1e200, 0.0, 0.0};
    double re2[5] = {3.0, 1.0, 1.0, 2.0, 1.0};
    double im2[5] = {0.0, -2.0, 1.0, 0.0, 0.0};
    double re3[5] = {4.0, 3.0, 1.0, 3.0, 2.0};
    double im3[5] = {0.0, -4.0, -1.0, 0.0, 0.0};

    WarmHintSoA out(5);
    oqs_batch_warm_detail::extract_hints_from_roots_batch(
        5, re0, re1, re2, re3, im0, im1, im2, im3,
        out.aq.data(), out.bq.data(), out.cq.data(), out.dq.data(), out.valid.data());

    CHECK_EQ(out.valid[0], static_cast<std::uint8_t>(1));
    CHECK_NEAR(out.aq[0], -3.0, 1e-14);
    CHECK_NEAR(out.bq[0], 2.0, 1e-14);
    CHECK_NEAR(out.cq[0], -7.0, 1e-14);
    CHECK_NEAR(out.dq[0], 12.0, 1e-14);

    CHECK_EQ(out.valid[1], static_cast<std::uint8_t>(1));
    CHECK_NEAR(out.aq[1], -2.0, 1e-14);
    CHECK_NEAR(out.bq[1], 5.0, 1e-14);
    CHECK_NEAR(out.cq[1], -6.0, 1e-14);
    CHECK_NEAR(out.dq[1], 25.0, 1e-14);

    CHECK_EQ(out.valid[2], static_cast<std::uint8_t>(0));
    CHECK_EQ(out.valid[3], static_cast<std::uint8_t>(0));
    CHECK_EQ(out.valid[4], static_cast<std::uint8_t>(1));
  }
#endif

  // (e) Vectorized smooth real <-> complex bifurcation continuation
  //     8 independent trajectories crossing double roots at different t_k!
  {
    const std::size_t K = 8;
    WarmHintSoA hints(K);
    double a[8], b[8], c[8], d[8];
    double re0[8], re1[8], re2[8], re3[8];
    double im0[8], im1[8], im2[8], im3[8];
    std::size_t total_warm_hits = 0;

    for (int step = 0; step < 41; ++step) {
      for (std::size_t k = 0; k < K; ++k) {
        const double t = (-20 + step) * 1e-4 + static_cast<double>(k) * 5e-5;
        const double aq = -2.0, bq = 1.0 + t;
        const double cq = 4.0 + 0.1 * static_cast<double>(k), dq = 5.0 + 0.2 * static_cast<double>(k);
        a[k] = aq + cq;
        b[k] = bq + aq * cq + dq;
        c[k] = bq * cq + aq * dq;
        d[k] = bq * dq;
      }
      std::size_t h = solve_batch_warm_double(K, a, b, c, d, re0, re1, re2, re3,
                                              im0, im1, im2, im3, hints.view());
      if (step == 0) {
        CHECK_EQ(h, static_cast<std::size_t>(0));
      } else {
        CHECK_EQ(h, K);
        total_warm_hits += h;
      }
    }
    CHECK_EQ(total_warm_hits, static_cast<std::size_t>(40 * K));
  }
}

// ============================================================================
// 8. OpenMP Parallel Warm-Start Batch Wrappers: Multi-Chunk Parity & Contracts
// ============================================================================
TEST_CASE("batch_warm_omp_multichunk_correctness") {
  // (a) N = 0 null-pointer no-op safety for all 4 OMP warm overloads
  QuarticBatchWarmHintsDouble empty_hints{};
  double* dnull4[4] = {nullptr, nullptr, nullptr, nullptr};
  CHECK_EQ(try_solve_batch_warm_double_omp(0, nullptr, nullptr, nullptr, nullptr,
                                           nullptr, nullptr, nullptr, nullptr,
                                           nullptr, nullptr, nullptr, nullptr,
                                           empty_hints, nullptr),
           static_cast<std::size_t>(0));
  CHECK_EQ(try_solve_batch_warm_double_omp(0, nullptr, nullptr, nullptr, nullptr,
                                           dnull4, dnull4, empty_hints, nullptr),
           static_cast<std::size_t>(0));
  CHECK_EQ(solve_batch_warm_double_omp(0, nullptr, nullptr, nullptr, nullptr,
                                       nullptr, nullptr, nullptr, nullptr,
                                       nullptr, nullptr, nullptr, nullptr,
                                       empty_hints),
           static_cast<std::size_t>(0));
  CHECK_EQ(solve_batch_warm_double_omp(0, nullptr, nullptr, nullptr, nullptr,
                                       dnull4, dnull4, empty_hints),
           static_cast<std::size_t>(0));

  // (b) Null hints fallback (try zeros hit_mask & returns 0; solve delegates to cold OMP)
  {
    const std::size_t N = 64;
    auto sb = qtest::data::generate_sample_batch(5, N, 9191ULL);
    std::vector<double> re0(N, -7.0), re1(N, -7.0), re2(N, -7.0), re3(N, -7.0);
    std::vector<double> im0(N, -7.0), im1(N, -7.0), im2(N, -7.0), im3(N, -7.0);
    std::vector<std::uint8_t> hm(N, 9);

    CHECK_EQ(try_solve_batch_warm_double_omp(
                 N, sb.a.data(), sb.b.data(), sb.c.data(), sb.d.data(),
                 re0.data(), re1.data(), re2.data(), re3.data(),
                 im0.data(), im1.data(), im2.data(), im3.data(),
                 empty_hints, hm.data(), 0.25, 5, 16),
             static_cast<std::size_t>(0));
    for (std::size_t i = 0; i < N; ++i) {
      CHECK_EQ(hm[i], static_cast<std::uint8_t>(0));
      CHECK_EQ(re0[i], -7.0);
    }

    CHECK_EQ(solve_batch_warm_double_omp(
                 N, sb.a.data(), sb.b.data(), sb.c.data(), sb.d.data(),
                 re0.data(), re1.data(), re2.data(), re3.data(),
                 im0.data(), im1.data(), im2.data(), im3.data(),
                 empty_hints, 0.25, 5, 16),
             static_cast<std::size_t>(0));

    std::vector<double> rre0(N), rre1(N), rre2(N), rre3(N);
    std::vector<double> rim0(N), rim1(N), rim2(N), rim3(N);
    solve_batch_double_omp(N, sb.a.data(), sb.b.data(), sb.c.data(), sb.d.data(),
                           rre0.data(), rre1.data(), rre2.data(), rre3.data(),
                           rim0.data(), rim1.data(), rim2.data(), rim3.data(), 16);
    for (std::size_t i = 0; i < N; ++i) {
      CHECK_EQ(re0[i], rre0[i]); CHECK_EQ(re1[i], rre1[i]);
      CHECK_EQ(re2[i], rre2[i]); CHECK_EQ(re3[i], rre3[i]);
      CHECK_EQ(im0[i], rim0[i]); CHECK_EQ(im1[i], rim1[i]);
      CHECK_EQ(im2[i], rim2[i]); CHECK_EQ(im3[i], rim3[i]);
    }
  }

  // (c) Bit-for-bit parity between _omp and single-threaded warm batch across diverse (N, min_chunk)
  struct CaseCfg {
    std::size_t n;
    std::size_t min_chunk;
    int sample_id;
  };
  const CaseCfg cfgs[] = {
      {1, 4, 0},
      {3, 4, 1},
      {8, 4, 2},
      {9, 2, 5},      // min_chunk < 4 clamps to 4, tail = 1
      {16, 0, 0},     // min_chunk == 0 clamps to 4
      {65, 16, 1},
      {1025, 64, 2},  // non-multiple of 4 across multiple threads
      {10003, 512, 5},
  };

  for (std::size_t ci = 0; ci < sizeof(cfgs) / sizeof(cfgs[0]); ++ci) {
    const auto& cfg = cfgs[ci];
    const std::size_t N = cfg.n;
    auto base = qtest::data::generate_sample_batch(cfg.sample_id, N, 7331ULL + N);

    // 1. Cold solve parity (both explicit and re[4]/im[4] overloads)
    WarmHintSoA h_ref(N), h_omp(N);
    std::vector<double> r_re0(N), r_re1(N), r_re2(N), r_re3(N);
    std::vector<double> r_im0(N), r_im1(N), r_im2(N), r_im3(N);
    std::vector<double> o_re0(N), o_re1(N), o_re2(N), o_re3(N);
    std::vector<double> o_im0(N), o_im1(N), o_im2(N), o_im3(N);

    const std::size_t cold_ref = solve_batch_warm_double(
        N, base.a.data(), base.b.data(), base.c.data(), base.d.data(),
        r_re0.data(), r_re1.data(), r_re2.data(), r_re3.data(),
        r_im0.data(), r_im1.data(), r_im2.data(), r_im3.data(),
        h_ref.view());
    std::size_t cold_omp = 0;
    if (ci % 2 == 0) {
      cold_omp = solve_batch_warm_double_omp(
          N, base.a.data(), base.b.data(), base.c.data(), base.d.data(),
          o_re0.data(), o_re1.data(), o_re2.data(), o_re3.data(),
          o_im0.data(), o_im1.data(), o_im2.data(), o_im3.data(),
          h_omp.view(), 0.25, 5, cfg.min_chunk);
    } else {
      double* re_p[4] = {o_re0.data(), o_re1.data(), o_re2.data(), o_re3.data()};
      double* im_p[4] = {o_im0.data(), o_im1.data(), o_im2.data(), o_im3.data()};
      cold_omp = solve_batch_warm_double_omp(
          N, base.a.data(), base.b.data(), base.c.data(), base.d.data(),
          re_p, im_p, h_omp.view(), 0.25, 5, cfg.min_chunk);
    }
    CHECK_EQ(cold_omp, cold_ref);
    CHECK_EQ(cold_omp, static_cast<std::size_t>(0));
    for (std::size_t i = 0; i < N; ++i) {
      CHECK(bitwise_equal(o_re0[i], r_re0[i]));
      CHECK(bitwise_equal(o_re1[i], r_re1[i]));
      CHECK(bitwise_equal(o_re2[i], r_re2[i]));
      CHECK(bitwise_equal(o_re3[i], r_re3[i]));
      CHECK(bitwise_equal(o_im0[i], r_im0[i]));
      CHECK(bitwise_equal(o_im1[i], r_im1[i]));
      CHECK(bitwise_equal(o_im2[i], r_im2[i]));
      CHECK(bitwise_equal(o_im3[i], r_im3[i]));
      CHECK_EQ(h_omp.valid[i], h_ref.valid[i]);
      if (h_ref.valid[i]) {
        CHECK(bitwise_equal(h_omp.aq[i], h_ref.aq[i]));
        CHECK(bitwise_equal(h_omp.bq[i], h_ref.bq[i]));
        CHECK(bitwise_equal(h_omp.cq[i], h_ref.cq[i]));
        CHECK(bitwise_equal(h_omp.dq[i], h_ref.dq[i]));
      }
    }

    // 2. Perturbed coefficients + injected cold/stale lanes -> try_solve_batch_warm_double_omp parity
    std::mt19937_64 rng(8844ULL + N);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    std::vector<double> pa(N), pb(N), pc(N), pd(N);
    for (std::size_t i = 0; i < N; ++i) {
      pa[i] = base.a[i] * (1.0 + 1e-6 * u(rng));
      pb[i] = base.b[i] * (1.0 + 1e-6 * u(rng));
      pc[i] = base.c[i] * (1.0 + 1e-6 * u(rng));
      pd[i] = base.d[i] * (1.0 + 1e-6 * u(rng));
      if (i % 7 == 0) {
        h_ref.valid[i] = 0;
        h_omp.valid[i] = 0;
      } else if (i % 11 == 0) {
        h_ref.aq[i] = h_omp.aq[i] = 50.0;
        h_ref.bq[i] = h_omp.bq[i] = -75.0;
      }
    }

    WarmHintSoA ht_ref = h_ref;
    WarmHintSoA ht_omp = h_omp;
    const double sent = -12345.625;
    std::fill(r_re0.begin(), r_re0.end(), sent);
    std::fill(r_re1.begin(), r_re1.end(), sent);
    std::fill(r_re2.begin(), r_re2.end(), sent);
    std::fill(r_re3.begin(), r_re3.end(), sent);
    std::fill(r_im0.begin(), r_im0.end(), sent);
    std::fill(r_im1.begin(), r_im1.end(), sent);
    std::fill(r_im2.begin(), r_im2.end(), sent);
    std::fill(r_im3.begin(), r_im3.end(), sent);
    o_re0 = r_re0; o_re1 = r_re1; o_re2 = r_re2; o_re3 = r_re3;
    o_im0 = r_im0; o_im1 = r_im1; o_im2 = r_im2; o_im3 = r_im3;

    std::vector<std::uint8_t> hm_ref(N, 9), hm_omp(N, 9);
    const std::size_t th_ref = try_solve_batch_warm_double(
        N, pa.data(), pb.data(), pc.data(), pd.data(),
        r_re0.data(), r_re1.data(), r_re2.data(), r_re3.data(),
        r_im0.data(), r_im1.data(), r_im2.data(), r_im3.data(),
        ht_ref.view(), hm_ref.data());
    std::size_t th_omp = 0;
    if (ci % 2 == 0) {
      th_omp = try_solve_batch_warm_double_omp(
          N, pa.data(), pb.data(), pc.data(), pd.data(),
          o_re0.data(), o_re1.data(), o_re2.data(), o_re3.data(),
          o_im0.data(), o_im1.data(), o_im2.data(), o_im3.data(),
          ht_omp.view(), hm_omp.data(), 0.25, 5, cfg.min_chunk);
    } else {
      double* re_p[4] = {o_re0.data(), o_re1.data(), o_re2.data(), o_re3.data()};
      double* im_p[4] = {o_im0.data(), o_im1.data(), o_im2.data(), o_im3.data()};
      th_omp = try_solve_batch_warm_double_omp(
          N, pa.data(), pb.data(), pc.data(), pd.data(),
          re_p, im_p, ht_omp.view(), hm_omp.data(), 0.25, 5, cfg.min_chunk);
    }
    CHECK_EQ(th_omp, th_ref);
    for (std::size_t i = 0; i < N; ++i) {
      CHECK_EQ(hm_omp[i], hm_ref[i]);
      CHECK(bitwise_equal(o_re0[i], r_re0[i]));
      CHECK(bitwise_equal(o_im0[i], r_im0[i]));
      if (hm_omp[i] == 0) {
        CHECK(bitwise_equal(o_re0[i], sent));
        CHECK(bitwise_equal(o_im3[i], sent));
      }
    }

    // Also test null hit_mask with try_solve_batch_warm_double_omp
    WarmHintSoA ht_null = h_omp;
    CHECK_EQ(try_solve_batch_warm_double_omp(
                 N, pa.data(), pb.data(), pc.data(), pd.data(),
                 o_re0.data(), o_re1.data(), o_re2.data(), o_re3.data(),
                 o_im0.data(), o_im1.data(), o_im2.data(), o_im3.data(),
                 ht_null.view(), nullptr, 0.25, 5, cfg.min_chunk),
             th_ref);

    // 3. Full solve_batch_warm_double_omp warm+miss parity:
    //    - Warm-hit lanes (hm_ref[i] == 1) must be 100% bit-exact.
    //    - Miss lanes (hm_ref[i] == 0) flush per-chunk miss tiles (whose <4 tail may route
    //      through scalar vs AVX2 solve_batch_double), so compare as unordered root sets.
    const std::size_t sh_ref = solve_batch_warm_double(
        N, pa.data(), pb.data(), pc.data(), pd.data(),
        r_re0.data(), r_re1.data(), r_re2.data(), r_re3.data(),
        r_im0.data(), r_im1.data(), r_im2.data(), r_im3.data(),
        h_ref.view());
    const std::size_t sh_omp = solve_batch_warm_double_omp(
        N, pa.data(), pb.data(), pc.data(), pd.data(),
        o_re0.data(), o_re1.data(), o_re2.data(), o_re3.data(),
        o_im0.data(), o_im1.data(), o_im2.data(), o_im3.data(),
        h_omp.view(), 0.25, 5, cfg.min_chunk);
    CHECK_EQ(sh_omp, sh_ref);
    for (std::size_t i = 0; i < N; ++i) {
      CHECK_EQ(h_omp.valid[i], h_ref.valid[i]);
      if (hm_ref[i] != 0) {
        CHECK(bitwise_equal(o_re0[i], r_re0[i]));
        CHECK(bitwise_equal(o_re1[i], r_re1[i]));
        CHECK(bitwise_equal(o_re2[i], r_re2[i]));
        CHECK(bitwise_equal(o_re3[i], r_re3[i]));
        CHECK(bitwise_equal(o_im0[i], r_im0[i]));
        CHECK(bitwise_equal(o_im1[i], r_im1[i]));
        CHECK(bitwise_equal(o_im2[i], r_im2[i]));
        CHECK(bitwise_equal(o_im3[i], r_im3[i]));
      } else {
        pvector<cd, 4> got_o;
        got_o.v[0] = cd(o_re0[i], o_im0[i]);
        got_o.v[1] = cd(o_re1[i], o_im1[i]);
        got_o.v[2] = cd(o_re2[i], o_im2[i]);
        got_o.v[3] = cd(o_re3[i], o_im3[i]);
        std::array<cd, 4> ref_r = {cd(r_re0[i], r_im0[i]), cd(r_re1[i], r_im1[i]),
                                   cd(r_re2[i], r_im2[i]), cd(r_re3[i], r_im3[i])};
        CHECK(qtest::all_roots_finite<double>(got_o));
        CHECK_LE(qtest::max_root_rel_error<double>(got_o, ref_r), 1e-11);
      }
    }
  }
}

// ============================================================================
// Benchmark (--bench): Batch Warm vs Cold O8 vs Scalar O7 (N=1024 and N=200k)
// ============================================================================
static volatile double g_batch_warm_sink = 0.0;

static void run_batch_warm_bench_for_n(std::size_t N, int inner_reps, int runs) {
  using clk = std::chrono::steady_clock;
  const int sample_ids[4] = {0, 1, 2, 5};
  const char* names[4] = {"A", "B", "C", "F"};
  const double deltas[5] = {1e-8, 1e-6, 1e-4, 1e-2, 1e-1};

  auto stats = [](const std::vector<double>& v) {
    double m = 0.0;
    for (double x : v) m += x;
    m /= static_cast<double>(v.size());
    double var = 0.0;
    for (double x : v) var += (x - m) * (x - m);
    double se = std::sqrt(var / static_cast<double>(v.size() * (v.size() - 1)));
    return std::pair<double, double>(m, se);
  };

  std::cout << "\n===================================================================\n";
  std::cout << "  O7+O8 Batch Warm Benchmark (N=" << N
            << ", inner_reps=" << inner_reps << ", runs=" << runs
#ifdef _OPENMP
            << ", OpenMP max_threads=" << omp_get_max_threads()
#else
            << ", OpenMP OFF"
#endif
            << ")\n";
  std::cout << "===================================================================\n";

  std::vector<double> re0(N), re1(N), re2(N), re3(N);
  std::vector<double> im0(N), im1(N), im2(N), im3(N);

  for (int si = 0; si < 4; ++si) {
    auto base = qtest::data::generate_sample_batch(sample_ids[si], N, 20260ULL);
    WarmHintSoA base_soa_hints(N);
    (void)solve_batch_warm_double(
        N, base.a.data(), base.b.data(), base.c.data(), base.d.data(),
        re0.data(), re1.data(), re2.data(), re3.data(),
        im0.data(), im1.data(), im2.data(), im3.data(),
        base_soa_hints.view());

    std::vector<QuarticFactorHint<double>> base_scalar_hints(N);
    for (std::size_t i = 0; i < N; ++i) {
      base_scalar_hints[i].aq = base_soa_hints.aq[i];
      base_scalar_hints[i].bq = base_soa_hints.bq[i];
      base_scalar_hints[i].cq = base_soa_hints.cq[i];
      base_scalar_hints[i].dq = base_soa_hints.dq[i];
      base_scalar_hints[i].valid = (base_soa_hints.valid[i] != 0);
    }

    std::cout << "\n--- Sample " << names[si] << " (N=" << N << ") ---\n";

    // Perturbation sweep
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

      std::vector<double> t_cold_o8, t_scalar_o7, t_batch_warm, t_batch_warm_omp;
      WarmHintSoA work_soa = base_soa_hints;
      std::vector<QuarticFactorHint<double>> work_sc = base_scalar_hints;
      std::size_t last_hits = 0;
      const bool bench_omp = (N >= 16384);

      for (int r = 0; r < runs; ++r) {
        // 1. Cold AVX2 batch (O8)
        auto t0 = clk::now();
        double acc0 = 0.0;
        for (int rep = 0; rep < inner_reps; ++rep) {
          solve_batch_double(N, pa.data(), pb.data(), pc.data(), pd.data(),
                             re0.data(), re1.data(), re2.data(), re3.data(),
                             im0.data(), im1.data(), im2.data(), im3.data());
          acc0 += re0[0];
        }
        auto t1 = clk::now();
        g_batch_warm_sink = acc0;
        t_cold_o8.push_back(std::chrono::duration<double, std::nano>(t1 - t0).count() /
                            static_cast<double>(N * static_cast<std::size_t>(inner_reps)));

        // 2. Scalar warm-start (O7)
        double ns_sc_total = 0.0;
        double acc1 = 0.0;
        for (int rep = 0; rep < inner_reps; ++rep) {
          work_sc = base_scalar_hints;
          auto ts0 = clk::now();
          for (std::size_t i = 0; i < N; ++i) {
            cd rr[4];
            (void)solve_monic_warm(pa[i], pb[i], pc[i], pd[i], rr, work_sc[i]);
            acc1 += rr[0].real();
          }
          auto ts1 = clk::now();
          ns_sc_total += std::chrono::duration<double, std::nano>(ts1 - ts0).count();
        }
        g_batch_warm_sink = acc1;
        t_scalar_o7.push_back(ns_sc_total /
                              static_cast<double>(N * static_cast<std::size_t>(inner_reps)));

        // 3. Vectorized warm-start batch (O7+O8)
        double ns_bw_total = 0.0;
        double acc2 = 0.0;
        std::size_t hits = 0;
        for (int rep = 0; rep < inner_reps; ++rep) {
          work_soa = base_soa_hints;
          auto tb0 = clk::now();
          hits = solve_batch_warm_double(
              N, pa.data(), pb.data(), pc.data(), pd.data(),
              re0.data(), re1.data(), re2.data(), re3.data(),
              im0.data(), im1.data(), im2.data(), im3.data(),
              work_soa.view());
          auto tb1 = clk::now();
          acc2 += re0[0];
          ns_bw_total += std::chrono::duration<double, std::nano>(tb1 - tb0).count();
        }
        g_batch_warm_sink = acc2;
        last_hits = hits;
        t_batch_warm.push_back(ns_bw_total /
                               static_cast<double>(N * static_cast<std::size_t>(inner_reps)));

        // 4. OpenMP vectorized warm-start batch (at N >= 16384)
        if (bench_omp) {
          double ns_omp_total = 0.0;
          double acc3 = 0.0;
          for (int rep = 0; rep < inner_reps; ++rep) {
            work_soa = base_soa_hints;
            auto to0 = clk::now();
            (void)solve_batch_warm_double_omp(
                N, pa.data(), pb.data(), pc.data(), pd.data(),
                re0.data(), re1.data(), re2.data(), re3.data(),
                im0.data(), im1.data(), im2.data(), im3.data(),
                work_soa.view());
            auto to1 = clk::now();
            acc3 += re0[0];
            ns_omp_total += std::chrono::duration<double, std::nano>(to1 - to0).count();
          }
          g_batch_warm_sink = acc3;
          t_batch_warm_omp.push_back(ns_omp_total /
                                     static_cast<double>(N * static_cast<std::size_t>(inner_reps)));
        }
      }

      auto [mc, sec] = stats(t_cold_o8);
      auto [ms, ses] = stats(t_scalar_o7);
      auto [mw, sew] = stats(t_batch_warm);
      double hit_pct = 100.0 * static_cast<double>(last_hits) / static_cast<double>(N);

      std::cout << "  delta=" << std::scientific << std::setprecision(0) << delta
                << " | cold_O8=" << std::fixed << std::setprecision(2) << mc << "+-" << sec << " ns"
                << " | scalar_O7=" << ms << "+-" << ses << " ns"
                << " | batch_warm=" << mw << "+-" << sew << " ns"
                << " | vs_O8=" << (mc / mw) << "x"
                << " | vs_O7=" << (ms / mw) << "x";
      if (bench_omp) {
        auto [mo, seo] = stats(t_batch_warm_omp);
        std::cout << " | omp=" << mo << "+-" << seo << " ns (" << (mw / mo) << "x vs 1T)";
      }
      std::cout << " | hit=" << hit_pct << "%\n";
    }

    // Cold-miss overhead (all valid == 0)
    std::vector<double> t_cold_ref, t_cold_warm;
    WarmHintSoA cold_hints(N);
    for (int r = 0; r < runs; ++r) {
      auto t0 = clk::now();
      double acc0 = 0.0;
      for (int rep = 0; rep < inner_reps; ++rep) {
        solve_batch_double(N, base.a.data(), base.b.data(), base.c.data(), base.d.data(),
                           re0.data(), re1.data(), re2.data(), re3.data(),
                           im0.data(), im1.data(), im2.data(), im3.data());
        acc0 += re0[0];
      }
      auto t1 = clk::now();
      g_batch_warm_sink = acc0;
      t_cold_ref.push_back(std::chrono::duration<double, std::nano>(t1 - t0).count() /
                           static_cast<double>(N * static_cast<std::size_t>(inner_reps)));

      double ns_cw = 0.0;
      double acc1 = 0.0;
      for (int rep = 0; rep < inner_reps; ++rep) {
        cold_hints.clear_cold();
        auto tc0 = clk::now();
        (void)solve_batch_warm_double(
            N, base.a.data(), base.b.data(), base.c.data(), base.d.data(),
            re0.data(), re1.data(), re2.data(), re3.data(),
            im0.data(), im1.data(), im2.data(), im3.data(),
            cold_hints.view());
        auto tc1 = clk::now();
        acc1 += re0[0];
        ns_cw += std::chrono::duration<double, std::nano>(tc1 - tc0).count();
      }
      g_batch_warm_sink = acc1;
      t_cold_warm.push_back(ns_cw /
                            static_cast<double>(N * static_cast<std::size_t>(inner_reps)));
    }

    auto [mr, ser] = stats(t_cold_ref);
    auto [mw, sew] = stats(t_cold_warm);
    std::cout << "  cold_miss | cold_O8=" << std::fixed << std::setprecision(2) << mr << "+-" << ser << " ns"
              << " | batch_warm_cold=" << mw << "+-" << sew << " ns"
              << " | overhead=" << std::showpos << (mw - mr) << " ns ("
              << (100.0 * (mw - mr) / mr) << "%)" << std::noshowpos << "\n";
  }
}

static void run_batch_warm_benchmark() {
  run_batch_warm_bench_for_n(1024, 64, 7);
  run_batch_warm_bench_for_n(200000, 1, 7);
}

int main(int argc, char** argv) {
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--bench") == 0) {
      run_batch_warm_benchmark();
      return 0;
    }
  }
  return qtest::run_all(argc, argv);
}
