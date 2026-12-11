#include "test_framework.hpp"
#include "../quartic_batch.hpp"

#include <chrono>
#include <cstring>
#include <iomanip>
#include <random>
#include <vector>

using cd = std::complex<double>;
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

struct Table1Case {
  int id;
  std::array<double, 4> monic;  // a, b, c, d for x^4 + a x^3 + b x^2 + c x + d
  std::array<cd, 4> expected;
  double max_rel_tol;
  bool check_vieta;
};

static std::vector<Table1Case> build_table1_24_cases() {
  struct RootSpec {
    int id;
    std::array<cld, 4> roots;
    double tol;
    bool vieta;
  };
  std::vector<RootSpec> specs = {
      {1,  {cld(1e9L), cld(1e6L), cld(1e3L), cld(1.0L)}, 1e-14, true},
      {2,  {cld(2.003L), cld(2.002L), cld(2.001L), cld(2.0L)}, 5e-6, true},
      {3,  {cld(1e53L), cld(1e50L), cld(1e49L), cld(1e47L)}, 1e-14, true},
      {4,  {cld(1e14L), cld(2.0L), cld(1.0L), cld(-1.0L)}, 1e-14, true},
      {5,  {cld(-2e7L), cld(1e7L), cld(1.0L), cld(-1.0L)}, 1e-14, true},
      {6,  {cld(1e7L), cld(-1e6L), cld(1.0L, 1.0L), cld(1.0L, -1.0L)}, 1e-14, true},
      {7,  {cld(-7.0L), cld(-4.0L), cld(-1e6L, 1e5L), cld(-1e6L, -1e5L)}, 1e-14, true},
      {8,  {cld(1e8L), cld(11.0L), cld(1e3L, 1.0L), cld(1e3L, -1.0L)}, 1e-14, true},
      {9,  {cld(1e7L, 1e6L), cld(1e7L, -1e6L), cld(1.0L, 2.0L), cld(1.0L, -2.0L)}, 1e-14, true},
      {10, {cld(1e4L, 3.0L), cld(1e4L, -3.0L), cld(-7.0L, 1e3L), cld(-7.0L, -1e3L)}, 1e-14, true},
      {11, {cld(1.001L, 4.998L), cld(1.001L, -4.998L), cld(1.0L, 5.001L), cld(1.0L, -5.001L)}, 1e-12, true},
      {12, {cld(1e3L, 3.0L), cld(1e3L, -3.0L), cld(1e3L, 1.0L), cld(1e3L, -1.0L)}, 1e-12, true},
      {13, {cld(2.0L, 1e4L), cld(2.0L, -1e4L), cld(1.0L, 1e3L), cld(1.0L, -1e3L)}, 1e-14, true},
      {14, {cld(1000.0L), cld(1000.0L), cld(1000.0L), cld(1000.0L)}, 1e-12, true},
      {15, {cld(1000.0L), cld(1000.0L), cld(1000.0L), cld(1e-15L)}, 1e-14, true},
      {16, {cld(1.0L, 0.1L), cld(1.0L, -0.1L), cld(1e16L, 1e7L), cld(1e16L, -1e7L)}, 1e-8, true},
      {17, {cld(10000.0L), cld(10001.0L), cld(10010.0L), cld(10100.0L)}, 5e-6, true},
      {18, {cld(40000.0L, 300.0L), cld(40000.0L, -300.0L), cld(30000.0L, 7000.0L), cld(30000.0L, -7000.0L)}, 1e-13, true},
      {19, {cld(1e44L), cld(1e30L), cld(1e30L), cld(1.0L)}, 5e-8, true},
      {20, {cld(1e14L), cld(1e7L), cld(1e7L), cld(1.0L)}, 1e-7, true},
      {21, {cld(1e15L), cld(1e7L), cld(1e7L), cld(1.0L)}, 1e-14, true},
      {22, {cld(1e154L), cld(1e152L), cld(10.0L), cld(1.0L)}, 1e-14, false},
  };

  std::vector<Table1Case> out;
  out.reserve(24);
  for (const auto& s : specs) {
    auto coeff = qtest::coeffs_from_real_roots_ld<double>(s.roots);
    Table1Case tc;
    tc.id = s.id;
    tc.monic = {coeff[3], coeff[2], coeff[1], coeff[0]};
    for (int k = 0; k < 4; ++k) {
      tc.expected[k] = cd(static_cast<double>(s.roots[k].real()),
                          static_cast<double>(s.roots[k].imag()));
    }
    tc.max_rel_tol = s.tol;
    tc.check_vieta = s.vieta;
    out.push_back(tc);
  }

  // Case 23: a=1, b=1, c=3/8, d=1e-3 (d2 ~ 0)
  out.push_back({
      23,
      {1.0, 1.0, 3.0 / 8.0, 1e-3},
      {cd(-0.25, 0.828350341238939), cd(-0.25, -0.828350341238939),
       cd(-0.4973141480600485, 0.0), cd(-0.00268585193995149, 0.0)},
      1e-13,
      true
  });

  // Case 24: S = 1e30 -> roots -S, S, 1, 1/S
  const double S = 1e30;
  out.push_back({
      24,
      {-(1.0 + 1.0 / S), 1.0 / S - S * S, S * S + S, -S},
      {cd(-S, 0.0), cd(S, 0.0), cd(1.0, 0.0), cd(1.0 / S, 0.0)},
      1e-14,
      false
  });

  return out;
}

static constexpr int kPerm[24][4] = {
    {0, 1, 2, 3}, {0, 1, 3, 2}, {0, 2, 1, 3}, {0, 2, 3, 1}, {0, 3, 1, 2}, {0, 3, 2, 1},
    {1, 0, 2, 3}, {1, 0, 3, 2}, {1, 2, 0, 3}, {1, 2, 3, 0}, {1, 3, 0, 2}, {1, 3, 2, 0},
    {2, 0, 1, 3}, {2, 0, 3, 1}, {2, 1, 0, 3}, {2, 1, 3, 0}, {2, 3, 0, 1}, {2, 3, 1, 0},
    {3, 0, 1, 2}, {3, 0, 2, 1}, {3, 1, 0, 2}, {3, 1, 2, 0}, {3, 2, 0, 1}, {3, 2, 1, 0}};

static inline void match_errors_4(const cd sol[4], const cd ex[4], double errs[4]) {
  int best = 0;
  double vmin = std::numeric_limits<double>::infinity();
  for (int p = 0; p < 24; ++p) {
    double v = 0.0;
    for (int k = 0; k < 4; ++k) {
      double ae = std::abs(ex[k]);
      double d = std::abs(sol[kPerm[p][k]] - ex[k]);
      v += (ae == 0.0) ? d : (d / ae);
    }
    if (v < vmin) {
      vmin = v;
      best = p;
    }
  }
  for (int k = 0; k < 4; ++k) {
    double ae = std::abs(ex[k]);
    double d = std::abs(sol[kPerm[best][k]] - ex[k]);
    errs[k] = (ae == 0.0) ? d : (d / ae);
  }
}

}  // namespace

// ============================================================================
// 1. All 24 Table 1 Extreme Cases Packed + Mixed with Normal Lanes
// ============================================================================
TEST_CASE("batch_table1_24_packed_and_mixed_lanes") {
  auto cases = build_table1_24_cases();
  CHECK_EQ(cases.size(), static_cast<std::size_t>(24));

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
  //     normal1: (x-1)(x-2)(x-3)(x-4) = x^4 - 10x^3 + 35x^2 - 50x + 24 (4 real)
  //     normal2: (x-1)(x+2)(x^2 - 2x + 5) = x^4 - x^3 + x^2 + 9x - 10 (2R+2C)
  //     normal3: (x^2 + 1)(x^2 - 2x + 5) = x^4 - 2x^3 + 6x^2 - 2x + 5 (4C)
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
// 2. Arbitrary Batch Sizes (including N = 0, 1, 2, 3, 4, 5, 7, 16, 63, 64, 1025)
//    + Unaligned Buffers + In-Place Aliasing
// ============================================================================
TEST_CASE("batch_arbitrary_sizes_overloads_and_unaligned") {
  // N = 0 with null pointers must be a safe no-op
  solve_batch_double(0, nullptr, nullptr, nullptr, nullptr,
                     nullptr, nullptr, nullptr, nullptr,
                     nullptr, nullptr, nullptr, nullptr);
  double* null4[4] = {nullptr, nullptr, nullptr, nullptr};
  solve_batch_double(0, nullptr, nullptr, nullptr, nullptr, null4, null4);
  CHECK(true);

  const std::size_t sizes[] = {1, 2, 3, 4, 5, 7, 16, 63, 64, 1025};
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
// 3. Edge Cases: d==0, x^4==0, (x^2+1)^2, Case 2 (d2>0), Case 3 (d2==0 / ~0),
//    Huge Roots Mixed with Normal Lanes, Cardano Cancellation (Q < 0)
// ============================================================================
TEST_CASE("batch_edge_cases_and_case2_simd") {
  // (a) Mixed special edge cases
  {
    struct EdgeSpec {
      std::array<double, 4> monic;
      std::array<cd, 4> expected;
      double tol;
    };
    std::vector<EdgeSpec> edges = {
        // d == 0: x(x-1)(x-2)(x-3) = x^4 - 6x^3 + 11x^2 - 6x
        {{-6.0, 11.0, -6.0, 0.0}, {cd(0, 0), cd(1, 0), cd(2, 0), cd(3, 0)}, 1e-13},
        // x^4 = 0
        {{0.0, 0.0, 0.0, 0.0}, {cd(0, 0), cd(0, 0), cd(0, 0), cd(0, 0)}, 0.0},
        // (x^2 + 1)^2 = x^4 + 2x^2 + 1 (Case 3, d2 == 0, complex double roots)
        {{0.0, 2.0, 0.0, 1.0}, {cd(0, 1), cd(0, 1), cd(0, -1), cd(0, -1)}, 1e-14},
        // (x - 1)^4 = x^4 - 4x^3 + 6x^2 - 4x + 1 (quadruple root)
        {{-4.0, 6.0, -4.0, 1.0}, {cd(1, 0), cd(1, 0), cd(1, 0), cd(1, 0)}, 1e-4},
        // (x^2 - 1)^2 = x^4 - 2x^2 + 1 (Case 3, d2 == 0, real double roots)
        {{0.0, -2.0, 0.0, 1.0}, {cd(1, 0), cd(1, 0), cd(-1, 0), cd(-1, 0)}, 1e-13},
        // d == 0 with complex pair: x(x+5)(x^2+4) = x^4 + 5x^3 + 4x^2 + 20x
        {{5.0, 4.0, 20.0, 0.0}, {cd(0, 0), cd(-5, 0), cd(0, 2), cd(0, -2)}, 1e-13},
        // Case 23 (near-zero d2)
        {{1.0, 1.0, 3.0 / 8.0, 1e-3},
         {cd(-0.25, 0.828350341238939), cd(-0.25, -0.828350341238939),
          cd(-0.4973141480600485, 0.0), cd(-0.00268585193995149, 0.0)},
         1e-13},
        // Huge roots triggering rescaling alongside normal lanes (Case 22)
        {{-1.01e154, 1e306, -1.1e307, 1e307},
         {cd(1e154, 0), cd(1e152, 0), cd(10.0, 0), cd(1.0, 0)},
         1e-13},
        // Biquadratic (a == 0, c == 0): 4 real roots (x^2 - 1)(x^2 - 4) = x^4 - 5x^2 + 4
        {{0.0, -5.0, 0.0, 4.0},
         {cd(1.0, 0), cd(-1.0, 0), cd(2.0, 0), cd(-2.0, 0)},
         1e-14},
        // Biquadratic: 4 pure-imaginary roots (x^2 + 1)(x^2 + 4) = x^4 + 5x^2 + 4
        {{0.0, 5.0, 0.0, 4.0},
         {cd(0.0, 1.0), cd(0.0, -1.0), cd(0.0, 2.0), cd(0.0, -2.0)},
         1e-14},
        // Biquadratic: 4 general complex roots x^4 + 4 = 0 -> +-1 +- i
        {{0.0, 0.0, 0.0, 4.0},
         {cd(1.0, 1.0), cd(1.0, -1.0), cd(-1.0, 1.0), cd(-1.0, -1.0)},
         1e-14},
        // Extreme biquadratic (overflowing b^2, exercises S6 O6b via scalar/fallback lane):
        // (x^2 - 1e150)(x^2 - 1e100) = x^4 - 1e150*x^2 + 1e250
        {{0.0, -1e150, 0.0, 1e250},
         {cd(1e75, 0), cd(-1e75, 0), cd(1e50, 0), cd(-1e50, 0)},
         1e-13},
        // Extreme d == 0 (overflowing cubic, exercises S6 O6a via scalar/fallback lane):
        // x*(x^3 - 1e306) = x^4 - 1e306*x -> 0, 1e102, 1e102*(-1/2 +- i*sqrt(3)/2)
        {{0.0, 0.0, -1e306, 0.0},
         {cd(0.0, 0.0), cd(1e102, 0.0),
          cd(-0.5e102, 0.86602540378443864676e102), cd(-0.5e102, -0.86602540378443864676e102)},
         1e-13},
        // Double zero + quadratic (d == 0, c == 0): x^2*(x - 3)*(x + 7) = x^4 + 4x^3 - 21x^2
        {{4.0, -21.0, 0.0, 0.0},
         {cd(0.0, 0.0), cd(0.0, 0.0), cd(3.0, 0.0), cd(-7.0, 0.0)},
         1e-14},
    };

    BatchBuffers buf(edges.size());
    for (std::size_t i = 0; i < edges.size(); ++i) {
      buf.set_poly(i, edges[i].monic[0], edges[i].monic[1], edges[i].monic[2], edges[i].monic[3]);
    }
    buf.solve();

    for (std::size_t i = 0; i < edges.size(); ++i) {
      auto r = buf.get_roots(i);
      CHECK(qtest::all_roots_finite<double>(r));
      CHECK_LE(qtest::max_root_rel_error<double>(r, edges[i].expected), edges[i].tol);
    }
  }

  // (b) Explicit Case 2 (d2 > 0) batch: collect 64 genuine d2 > 0 quartics from Sample C
  //     and verify both accuracy AND that AVX2 solves them without scalar fallback!
  {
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

      // Check if this quartic hits Case 2 (d2 > 0)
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
    // Also exercise the non-stats public overload on the pure Case 2 batch
    buf.solve();
    for (std::size_t i = 0; i < 64; ++i) {
      auto r = buf.get_roots(i);
      CHECK(qtest::all_roots_finite<double>(r));
      CHECK_LE(qtest::max_root_rel_error<double>(r, expected[i]), 1e-12);
    }
#if defined(__AVX2__)
    // Vectorized Case 2 should handle nearly all well-conditioned d2 > 0 lanes directly in SIMD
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
}

// ============================================================================
// 4. 6M-Root Statistical Error Stability (Samples A-F, 250k quartics/sample)
//    + Exact Fallback Rate Reporting per Sample
// ============================================================================
TEST_CASE("batch_6m_root_stability_and_fallback_rates") {
  const std::size_t N = 250000;
  const char* names[6] = {"A", "B", "C", "D", "E", "F"};
  const double thresh[6] = {1e-14, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4};
  // Gate G2 ceiling for F(>1e-12) (+5% relative above S4 baseline across -O3 and -O3 -march=native)
  const double f12_limits[6] = {2.58e-3, 5.78e-4, 2.13e-4, 5.67e-5, 2.84e-4, 9.24e-5};

  std::cout << "=== Batch 6M-Root Stability & Fallback Rates ("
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
    std::mt19937_64 rng(4242ULL + static_cast<uint64_t>(s));
    std::uniform_real_distribution<double> u(-0.5, 0.5);

    for (std::size_t i = 0; i < N; ++i) {
      cld xr[4];
      if (s == 0) {
        for (int k = 0; k < 4; ++k) xr[k] = cld(u(rng), 0.0L);
      } else if (s == 1) {
        double x = u(rng), y = u(rng);
        xr[0] = cld(u(rng), 0.0L);
        xr[1] = cld(u(rng), 0.0L);
        xr[2] = cld(x, y);
        xr[3] = cld(x, -y);
      } else if (s == 2) {
        double x1 = u(rng), y1 = u(rng), x2 = u(rng), y2 = u(rng);
        xr[0] = cld(x1, y1);
        xr[1] = cld(x1, -y1);
        xr[2] = cld(x2, y2);
        xr[3] = cld(x2, -y2);
      } else if (s == 3) {
        double x = u(rng) * 1e6, y = u(rng) * 1e6;
        xr[0] = cld(u(rng), 0.0L);
        xr[1] = cld(u(rng), 0.0L);
        xr[2] = cld(x, y);
        xr[3] = cld(x, -y);
      } else if (s == 4) {
        double x1 = u(rng) * 1e6, y1 = u(rng) * 1e6, x2 = u(rng) * 1e6, y2 = u(rng) * 1e6;
        xr[0] = cld(x1, y1);
        xr[1] = cld(x1, -y1);
        xr[2] = cld(x2, y2);
        xr[3] = cld(x2, -y2);
      }

      if (s < 5) {
        std::array<cld, 4> xarr = {xr[0], xr[1], xr[2], xr[3]};
        auto coeff = qtest::coeffs_from_real_roots_ld<double>(xarr);
        buf.set_poly(i, coeff[3], coeff[2], coeff[1], coeff[0]);
        for (int k = 0; k < 4; ++k) {
          exact_roots[i][k] = cd(static_cast<double>(xr[k].real()),
                                 static_cast<double>(xr[k].imag()));
        }
      } else {
        double d_v = u(rng), c_v = u(rng), b_v = u(rng), a_v = u(rng);
        buf.set_poly(i, a_v, b_v, c_v, d_v);
      }
    }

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
        match_errors_4(r, exact_roots[i].data(), errs);
        for (int k = 0; k < 4; ++k) {
          if (errs[k] == 0.0) ++exact_cnt;
          if (errs[k] > max_err) max_err = errs[k];
          for (int t = 0; t < 6; ++t) {
            if (errs[k] > thresh[t]) ++gt[t];
          }
        }
      } else {
        cd ra = -(r[0] + r[1] + r[2] + r[3]);
        cd rb = r[0] * r[1] + (r[0] + r[1]) * (r[2] + r[3]) + r[2] * r[3];
        cd rc = -r[0] * r[1] * (r[2] + r[3]) - r[2] * r[3] * (r[0] + r[1]);
        cd rd = r[0] * r[1] * r[2] * r[3];
        double es[4] = {
            std::abs(ra - buf.a[i]) / std::max(std::abs(buf.a[i]), 1e-300),
            std::abs(rb - buf.b[i]) / std::max(std::abs(buf.b[i]), 1e-300),
            std::abs(rc - buf.c[i]) / std::max(std::abs(buf.c[i]), 1e-300),
            std::abs(rd - buf.d[i]) / std::max(std::abs(buf.d[i]), 1e-300),
        };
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

static volatile double g_bench_sink = 0.0;

static void run_batch_benchmark() {
  using clk = std::chrono::steady_clock;
  const char* names[4] = {"A", "B", "C", "F"};
  const int sample_ids[4] = {0, 1, 2, 5};
  const std::size_t N = 1000000;
  const int runs = 10;

  std::cout << "\n=== Interleaved Batch vs Scalar Benchmark (10 x 1e6 quartics) ===\n";
  BatchBuffers buf(N);
  std::vector<double> sc_re0(N), sc_re1(N), sc_re2(N), sc_re3(N);
  std::vector<double> sc_im0(N), sc_im1(N), sc_im2(N), sc_im3(N);

  for (int si = 0; si < 4; ++si) {
    int s = sample_ids[si];
    std::mt19937_64 rng(2026ULL + static_cast<uint64_t>(s) * 131ULL);
    std::uniform_real_distribution<double> u(-0.5, 0.5);

    for (std::size_t i = 0; i < N; ++i) {
      if (s == 0) {
        double r0 = u(rng), r1 = u(rng), r2 = u(rng), r3 = u(rng);
        double s1 = r0 + r1, p1 = r0 * r1, s2 = r2 + r3, p2 = r2 * r3;
        buf.set_poly(i, -(s1 + s2), p1 + s1 * s2 + p2, -(p1 * s2 + p2 * s1), p1 * p2);
      } else if (s == 1) {
        double r0 = u(rng), r1 = u(rng), x = u(rng), y = u(rng);
        double s1 = r0 + r1, p1 = r0 * r1, s2 = 2.0 * x, p2 = x * x + y * y;
        buf.set_poly(i, -(s1 + s2), p1 + s1 * s2 + p2, -(p1 * s2 + p2 * s1), p1 * p2);
      } else if (s == 2) {
        double x1 = u(rng), y1 = u(rng), x2 = u(rng), y2 = u(rng);
        double s1 = 2.0 * x1, p1 = x1 * x1 + y1 * y1, s2 = 2.0 * x2, p2 = x2 * x2 + y2 * y2;
        buf.set_poly(i, -(s1 + s2), p1 + s1 * s2 + p2, -(p1 * s2 + p2 * s1), p1 * p2);
      } else {
        buf.set_poly(i, u(rng), u(rng), u(rng), u(rng));
      }
    }

    // Warmup
    buf.solve();

    std::vector<double> t_scalar, t_batch;
    const quartic<double> solver;

    for (int r = 0; r < runs; ++r) {
      // Scalar pass
      auto t0 = clk::now();
      double acc_s = 0.0;
      for (std::size_t i = 0; i < N; ++i) {
        cd roots[4];
        solver.solve_monic(buf.a[i], buf.b[i], buf.c[i], buf.d[i], roots);
        sc_re0[i] = roots[0].real();
        sc_im0[i] = roots[0].imag();
        sc_re1[i] = roots[1].real();
        sc_im1[i] = roots[1].imag();
        sc_re2[i] = roots[2].real();
        sc_im2[i] = roots[2].imag();
        sc_re3[i] = roots[3].real();
        sc_im3[i] = roots[3].imag();
        acc_s += roots[0].real();
      }
      auto t1 = clk::now();
      g_bench_sink = acc_s;
      t_scalar.push_back(std::chrono::duration<double, std::nano>(t1 - t0).count() / static_cast<double>(N));

      // Batch pass
      auto t2 = clk::now();
      buf.solve();
      auto t3 = clk::now();
      double acc_b = 0.0;
      for (std::size_t i = 0; i < N; i += 1024) acc_b += buf.re[0][i];
      g_bench_sink = acc_b;
      t_batch.push_back(std::chrono::duration<double, std::nano>(t3 - t2).count() / static_cast<double>(N));
    }

    auto stats = [](const std::vector<double>& v) {
      double m = 0.0;
      for (double x : v) m += x;
      m /= static_cast<double>(v.size());
      double var = 0.0;
      for (double x : v) var += (x - m) * (x - m);
      double se = std::sqrt(var / static_cast<double>(v.size() * (v.size() - 1)));
      return std::pair<double, double>(m, se);
    };
    auto [ms, ses] = stats(t_scalar);
    auto [mb, seb] = stats(t_batch);

    std::size_t fb = buf.solve_with_stats();
    double fb_pct = 100.0 * static_cast<double>(fb) / static_cast<double>(N);

    std::cout << "Sample " << names[si]
              << " | scalar=" << std::fixed << std::setprecision(2) << ms << "+-" << ses << " ns"
              << " | batch=" << mb << "+-" << seb << " ns"
              << " | speedup=" << std::setprecision(2) << (ms / mb) << "x"
              << " | fb=" << fb_pct << "%\n";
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
