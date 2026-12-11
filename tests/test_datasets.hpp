#ifndef QUARTICPP_TEST_DATASETS_HPP
#define QUARTICPP_TEST_DATASETS_HPP

#include "test_framework.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <vector>

namespace qtest {
namespace data {

using cd = std::complex<double>;
using cf = std::complex<float>;
using cld = std::complex<long double>;

// Canonical Gate G2 ceiling for F(>1e-12) (+5% relative above S4 baseline across -O3 and -march=native)
static constexpr double kDefaultF12Limits[6] = {
    2.58e-3, 5.78e-4, 2.13e-4, 5.67e-5, 2.84e-4, 9.24e-5
};

static constexpr const char* kSampleNames[6] = {"A", "B", "C", "D", "E", "F"};

struct MonicQuarticCase {
  int id;
  std::array<double, 4> monic;  // a, b, c, d for x^4 + a x^3 + b x^2 + c x + d
  std::array<cd, 4> expected;
  double max_rel_tol;
  bool check_vieta;
};

struct SampleBatch {
  std::vector<double> a, b, c, d;
  std::vector<std::array<cd, 4>> exact_roots;
  bool has_exact_roots = false;
};

static constexpr int kPerm4[24][4] = {
    {0, 1, 2, 3}, {0, 1, 3, 2}, {0, 2, 1, 3}, {0, 2, 3, 1}, {0, 3, 1, 2}, {0, 3, 2, 1},
    {1, 0, 2, 3}, {1, 0, 3, 2}, {1, 2, 0, 3}, {1, 2, 3, 0}, {1, 3, 0, 2}, {1, 3, 2, 0},
    {2, 0, 1, 3}, {2, 0, 3, 1}, {2, 1, 0, 3}, {2, 1, 3, 0}, {2, 3, 0, 1}, {2, 3, 1, 0},
    {3, 0, 1, 2}, {3, 0, 2, 1}, {3, 1, 0, 2}, {3, 1, 2, 0}, {3, 2, 0, 1}, {3, 2, 1, 0}
};

template <typename Real>
inline void match_errors_4(const std::complex<Real> sol[4],
                           const std::complex<Real> ex[4],
                           Real errs[4]) {
  int best = 0;
  Real vmin = std::numeric_limits<Real>::infinity();
  for (int p = 0; p < 24; ++p) {
    Real v = Real(0);
    for (int k = 0; k < 4; ++k) {
      Real ae = std::abs(ex[k]);
      Real diff = std::abs(sol[kPerm4[p][k]] - ex[k]);
      v += (ae == Real(0)) ? diff : (diff / ae);
    }
    if (v < vmin) {
      vmin = v;
      best = p;
    }
  }
  for (int k = 0; k < 4; ++k) {
    Real ae = std::abs(ex[k]);
    Real diff = std::abs(sol[kPerm4[best][k]] - ex[k]);
    errs[k] = (ae == Real(0)) ? diff : (diff / ae);
  }
}

template <typename Real>
inline void vieta_rel_errors_4(Real a, Real b, Real c, Real d,
                               const std::complex<Real> r[4],
                               Real es[4]) {
  using C = std::complex<Real>;
  const C ra = -(r[0] + r[1] + r[2] + r[3]);
  const C rb = r[0] * r[1] + (r[0] + r[1]) * (r[2] + r[3]) + r[2] * r[3];
  const C rc = -r[0] * r[1] * (r[2] + r[3]) - r[2] * r[3] * (r[0] + r[1]);
  const C rd = r[0] * r[1] * r[2] * r[3];
  const Real floor_val = (sizeof(Real) <= 4) ? Real(1e-35f) : Real(1e-300);
  es[0] = std::abs(ra - a) / std::max(std::abs(a), floor_val);
  es[1] = std::abs(rb - b) / std::max(std::abs(b), floor_val);
  es[2] = std::abs(rc - c) / std::max(std::abs(c), floor_val);
  es[3] = std::abs(rd - d) / std::max(std::abs(d), floor_val);
}

// Canonical 24 benchmark cases from Table 1 of ACM TOMS Algorithm 1010
// (optionally appending Cases 115 & 118 from accuracytest.cpp).
inline std::vector<MonicQuarticCase> build_table1_24_cases(
    bool include_accuracytest_variants = false) {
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
  if (include_accuracytest_variants) {
    specs.push_back({115, {cld(1000.0L), cld(1000.0L), cld(1000.0L), cld(std::pow(2.0L, -48))}, 1e-14, true});
    specs.push_back({118, {cld(4e5L, 300.0L), cld(4e5L, -300.0L), cld(30000.0L, 7000.0L), cld(30000.0L, -7000.0L)}, 1e-14, true});
  }

  std::vector<MonicQuarticCase> out;
  out.reserve(specs.size() + 2);
  for (const auto& s : specs) {
    auto coeff = qtest::coeffs_from_real_roots_ld<double>(s.roots);
    MonicQuarticCase tc;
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

// Canonical degenerate & extreme edge cases shared across all real-quartic entry points
inline std::vector<MonicQuarticCase> build_edge_cases() {
  return {
      // d == 0: x(x-1)(x-2)(x-3) = x^4 - 6x^3 + 11x^2 - 6x
      {201, {-6.0, 11.0, -6.0, 0.0},
       {cd(0, 0), cd(1, 0), cd(2, 0), cd(3, 0)}, 1e-13, true},
      // x^4 = 0
      {202, {0.0, 0.0, 0.0, 0.0},
       {cd(0, 0), cd(0, 0), cd(0, 0), cd(0, 0)}, 0.0, true},
      // (x^2 + 1)^2 = x^4 + 2x^2 + 1 (Case 3, d2 == 0, complex double roots)
      {203, {0.0, 2.0, 0.0, 1.0},
       {cd(0, 1), cd(0, 1), cd(0, -1), cd(0, -1)}, 1e-14, true},
      // (x - 1)^4 = x^4 - 4x^3 + 6x^2 - 4x + 1 (quadruple root)
      {204, {-4.0, 6.0, -4.0, 1.0},
       {cd(1, 0), cd(1, 0), cd(1, 0), cd(1, 0)}, 1e-4, true},
      // (x^2 - 1)^2 = x^4 - 2x^2 + 1 (Case 3, d2 == 0, real double roots)
      {205, {0.0, -2.0, 0.0, 1.0},
       {cd(1, 0), cd(1, 0), cd(-1, 0), cd(-1, 0)}, 1e-13, true},
      // d == 0 with complex pair: x(x+5)(x^2+4) = x^4 + 5x^3 + 4x^2 + 20x
      {206, {5.0, 4.0, 20.0, 0.0},
       {cd(0, 0), cd(-5, 0), cd(0, 2), cd(0, -2)}, 1e-13, true},
      // Case 23 (near-zero d2)
      {207, {1.0, 1.0, 3.0 / 8.0, 1e-3},
       {cd(-0.25, 0.828350341238939), cd(-0.25, -0.828350341238939),
        cd(-0.4973141480600485, 0.0), cd(-0.00268585193995149, 0.0)}, 1e-13, true},
      // Huge roots triggering rescaling (Case 22)
      {208, {-1.01e154, 1e306, -1.1e307, 1e307},
       {cd(1e154, 0), cd(1e152, 0), cd(10.0, 0), cd(1.0, 0)}, 1e-13, false},
      // Biquadratic (a == 0, c == 0): 4 real roots (x^2 - 1)(x^2 - 4)
      {209, {0.0, -5.0, 0.0, 4.0},
       {cd(1.0, 0), cd(-1.0, 0), cd(2.0, 0), cd(-2.0, 0)}, 1e-14, true},
      // Biquadratic: 4 pure-imaginary roots (x^2 + 1)(x^2 + 4)
      {210, {0.0, 5.0, 0.0, 4.0},
       {cd(0.0, 1.0), cd(0.0, -1.0), cd(0.0, 2.0), cd(0.0, -2.0)}, 1e-14, true},
      // Biquadratic: 4 general complex roots x^4 + 4 = 0 -> +-1 +- i
      {211, {0.0, 0.0, 0.0, 4.0},
       {cd(1.0, 1.0), cd(1.0, -1.0), cd(-1.0, 1.0), cd(-1.0, -1.0)}, 1e-14, true},
      // Extreme biquadratic (overflowing b^2): (x^2 - 1e150)(x^2 - 1e100)
      {212, {0.0, -1e150, 0.0, 1e250},
       {cd(1e75, 0), cd(-1e75, 0), cd(1e50, 0), cd(-1e50, 0)}, 1e-13, false},
      // Extreme d == 0 (overflowing cubic): x*(x^3 - 1e306)
      {213, {0.0, 0.0, -1e306, 0.0},
       {cd(0.0, 0.0), cd(1e102, 0.0),
        cd(-0.5e102, 0.86602540378443864676e102),
        cd(-0.5e102, -0.86602540378443864676e102)}, 1e-13, false},
      // Double zero + quadratic (d == 0, c == 0): x^2*(x - 3)*(x + 7)
      {214, {4.0, -21.0, 0.0, 0.0},
       {cd(0.0, 0.0), cd(0.0, 0.0), cd(3.0, 0.0), cd(-7.0, 0.0)}, 1e-14, true},
  };
}

// Deterministic ACM TOMS Table 4 sample generator:
//   sample_id = 0 (A: 4 real), 1 (B: 2R+2C), 2 (C: 4C), 3 (D: 2R+2C wide),
//               4 (E: 4C wide), 5 (F: random coeffs)
inline SampleBatch generate_sample_batch(int sample_id, std::size_t n,
                                         uint64_t base_seed = 4242ULL) {
  SampleBatch out;
  out.a.resize(n);
  out.b.resize(n);
  out.c.resize(n);
  out.d.resize(n);
  out.has_exact_roots = (sample_id < 5);
  if (out.has_exact_roots) out.exact_roots.resize(n);

  std::mt19937_64 rng(base_seed + static_cast<uint64_t>(sample_id));
  std::uniform_real_distribution<double> u(-0.5, 0.5);

  for (std::size_t i = 0; i < n; ++i) {
    if (sample_id < 5) {
      std::array<cld, 4> xr;
      if (sample_id == 0) {
        for (int k = 0; k < 4; ++k) xr[k] = cld(u(rng), 0.0L);
      } else if (sample_id == 1) {
        double x = u(rng), y = u(rng);
        xr = {cld(u(rng), 0.0L), cld(u(rng), 0.0L), cld(x, y), cld(x, -y)};
      } else if (sample_id == 2) {
        double x1 = u(rng), y1 = u(rng), x2 = u(rng), y2 = u(rng);
        xr = {cld(x1, y1), cld(x1, -y1), cld(x2, y2), cld(x2, -y2)};
      } else if (sample_id == 3) {
        double x = u(rng) * 1e6, y = u(rng) * 1e6;
        xr = {cld(u(rng), 0.0L), cld(u(rng), 0.0L), cld(x, y), cld(x, -y)};
      } else {
        double x1 = u(rng) * 1e6, y1 = u(rng) * 1e6, x2 = u(rng) * 1e6, y2 = u(rng) * 1e6;
        xr = {cld(x1, y1), cld(x1, -y1), cld(x2, y2), cld(x2, -y2)};
      }
      auto coeff = qtest::coeffs_from_real_roots_ld<double>(xr);
      out.a[i] = coeff[3];
      out.b[i] = coeff[2];
      out.c[i] = coeff[1];
      out.d[i] = coeff[0];
      for (int k = 0; k < 4; ++k) {
        out.exact_roots[i][k] = cd(static_cast<double>(xr[k].real()),
                                   static_cast<double>(xr[k].imag()));
      }
    } else {
      double d_v = u(rng), c_v = u(rng), b_v = u(rng), a_v = u(rng);
      out.a[i] = a_v;
      out.b[i] = b_v;
      out.c[i] = c_v;
      out.d[i] = d_v;
    }
  }
  return out;
}

}  // namespace data
}  // namespace qtest

#endif  // QUARTICPP_TEST_DATASETS_HPP
