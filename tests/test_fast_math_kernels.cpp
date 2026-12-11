// Exhaustive 10M-point ULP accuracy tests for O4m3 fast math kernels:
//   - O4a: oqs_detail::fast_cos_acos3_poly(t) on [0, 1] (<= 2 ULP)
//   - O4c: oqs_detail::fast_cbrt_nonneg(x) and oqs_detail::fast_cbrt(x)
//          across [1e-300, 1e300] (<= 1 ULP) + edge values (0, +-1, subnormals, huge, inf, NaN)

#include "test_framework.hpp"

#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>

namespace {

inline std::int64_t double_to_ordered_int(double x) noexcept {
  std::uint64_t u = 0;
  std::memcpy(&u, &x, sizeof(u));
  if (u & 0x8000000000000000ULL) {
    return -static_cast<std::int64_t>(u & 0x7FFFFFFFFFFFFFFFULL);
  }
  return static_cast<std::int64_t>(u);
}

inline std::uint64_t ulp_distance(double a, double b) noexcept {
  if (a == b) return 0;
  std::int64_t ia = double_to_ordered_int(a);
  std::int64_t ib = double_to_ordered_int(b);
  return (ia >= ib) ? static_cast<std::uint64_t>(ia - ib)
                    : static_cast<std::uint64_t>(ib - ia);
}

// 80-bit long double reference for cos(acos(t)/3), Newton-refined on 4y^3 - 3y - t = 0
// so reference accuracy is < 1e-19 (< 0.001 double ULP).
inline double ref_cos_acos3(double t) noexcept {
  const long double tl = static_cast<long double>(t);
  long double y = std::cos(std::acos(tl) / 3.0L);
  // 2 Newton steps in extended precision guarantee full 64-bit significand accuracy
  for (int k = 0; k < 2; ++k) {
    const long double g = y * (4.0L * y * y - 3.0L) - tl;
    const long double gp = 12.0L * y * y - 3.0L;
    y -= g / gp;
  }
  return static_cast<double>(y);
}

// 80-bit long double reference for cbrt(x), Halley-refined for full 64-bit significand accuracy.
inline double ref_cbrt(double x) noexcept {
  if (x == 0.0 || !std::isfinite(x)) return std::cbrt(x);
  const long double xl = static_cast<long double>(std::abs(x));
  long double y = std::cbrt(xl);
  const long double y3 = y * y * y;
  y -= y * ((y3 - xl) / (2.0L * y3 + xl));
  return std::copysign(static_cast<double>(y), x);
}

}  // namespace

TEST_CASE("o4a_fast_cos_acos3_poly_10m_ulp") {
  constexpr std::uint64_t kN = 10000000ULL;
  std::uint64_t max_ulp = 0;
  double worst_t = 0.0;
  std::uint64_t hist[4] = {0, 0, 0, 0};  // 0, 1, 2, >=3 ULP

  // Uniform 10,000,001 grid over [0, 1]
  const double inv_n = 1.0 / static_cast<double>(kN);
  for (std::uint64_t i = 0; i <= kN; ++i) {
    const double t = (i == kN) ? 1.0 : static_cast<double>(i) * inv_n;
    const double got = oqs_detail::fast_cos_acos3_poly(t);
    const double ref = ref_cos_acos3(t);
    const std::uint64_t u = ulp_distance(got, ref);
    if (u > max_ulp) {
      max_ulp = u;
      worst_t = t;
    }
    hist[(u < 3) ? u : 3]++;
  }

  // Boundary neighbors
  const double edges[] = {
      0.0,
      std::nextafter(0.0, 1.0),
      1e-300,
      1e-16,
      1e-8,
      0.5,
      std::nextafter(1.0, 0.0),
      1.0
  };
  for (double t : edges) {
    const double got = oqs_detail::fast_cos_acos3_poly(t);
    const double ref = ref_cos_acos3(t);
    const std::uint64_t u = ulp_distance(got, ref);
    CHECK(std::isfinite(got));
    CHECK_LE(u, 2ULL);
    if (u > max_ulp) {
      max_ulp = u;
      worst_t = t;
    }
  }

  std::cout << "  [O4a poly] N=" << (kN + 1) << " max_ulp=" << max_ulp
            << " worst_t=" << std::setprecision(17) << worst_t
            << " hist[0,1,2,>=3]=(" << hist[0] << "," << hist[1]
            << "," << hist[2] << "," << hist[3] << ")\n";
  CHECK_LE(max_ulp, 2ULL);
  CHECK_EQ(hist[3], 0ULL);
}

TEST_CASE("o4c_fast_cbrt_10m_ulp_and_edges") {
  // 10,000,000 points spanning all binary exponents in [1e-300, 1e300]
  // (e_biased in [27, 2019] -> 1993 distinct binary exponents covering all 601 decimal decades).
  constexpr std::uint64_t kN = 10000000ULL;
  std::uint64_t max_ulp = 0;
  double worst_x = 0.0;
  std::uint64_t hist[4] = {0, 0, 0, 0};

  // Biased exponents for [1e-300, 1e300]:
  //   1e-300 ~ 2^-996.58 -> e_biased = 27
  //   1e+300 ~ 2^+996.58 -> e_biased = 2019
  std::mt19937_64 rng(0x04C2026ULL);
  std::uniform_int_distribution<std::uint64_t> exp_dist(27, 2019);
  std::uniform_int_distribution<std::uint64_t> mant_dist(0ULL, 0x000FFFFFFFFFFFFFULL);

  for (std::uint64_t i = 0; i < kN; ++i) {
    // Ensure systematic sweep over all exponents on first ~2000*1000 samples + random everywhere
    const std::uint64_t e = (i < 1993ULL * 1000ULL) ? (27ULL + (i % 1993ULL)) : exp_dist(rng);
    const std::uint64_t m = mant_dist(rng);
    const std::uint64_t ux = (e << 52) | m;
    double ax = 0.0;
    std::memcpy(&ax, &ux, sizeof(ax));
    if (!(ax >= 1e-300 && ax <= 1e300)) {
      ax = (e < 1023) ? 1e-300 : 1e300;
    }

    // Test non-negative kernel on even i, signed kernel (negative) on odd i
    double got = 0.0;
    double ref = 0.0;
    double x = ax;
    if ((i & 1ULL) == 0ULL) {
      got = oqs_detail::fast_cbrt_nonneg(ax);
      ref = ref_cbrt(ax);
    } else {
      x = -ax;
      got = oqs_detail::fast_cbrt(x);
      ref = ref_cbrt(x);
    }

    const std::uint64_t u = ulp_distance(got, ref);
    if (u > max_ulp) {
      max_ulp = u;
      worst_x = x;
    }
    hist[(u < 3) ? u : 3]++;
  }

  std::cout << "  [O4c cbrt] N=" << kN << " max_ulp=" << max_ulp
            << " worst_x=" << std::setprecision(17) << worst_x
            << " hist[0,1,2,>=3]=(" << hist[0] << "," << hist[1]
            << "," << hist[2] << "," << hist[3] << ")\n";
  CHECK_LE(max_ulp, 1ULL);
  CHECK_EQ(hist[2], 0ULL);
  CHECK_EQ(hist[3], 0ULL);

  // Edge values: 0, -0, +-1, exact cubes, range boundaries, subnormals, huge values, inf, NaN
  CHECK_EQ(oqs_detail::fast_cbrt_nonneg(0.0), 0.0);
  CHECK_EQ(oqs_detail::fast_cbrt(0.0), 0.0);
  CHECK(!std::signbit(oqs_detail::fast_cbrt(0.0)));
  CHECK_EQ(oqs_detail::fast_cbrt(-0.0), 0.0);
  CHECK(std::signbit(oqs_detail::fast_cbrt(-0.0)));

  const double special_vals[] = {
      1.0, -1.0, 8.0, -8.0, 27.0, -27.0, 64.0, -64.0,
      1e-300, -1e-300, std::nextafter(1e-300, 0.0), std::nextafter(1e-300, 1.0),
      1e300, -1e300, std::nextafter(1e300, 0.0), std::nextafter(1e300, 1e308),
      1e-305, -1e-305, 1e305, -1e305,
      std::numeric_limits<double>::min(),
      std::numeric_limits<double>::min() * 0.5,       // subnormal
      std::numeric_limits<double>::denorm_min(),      // smallest subnormal
      -std::numeric_limits<double>::denorm_min(),
      std::numeric_limits<double>::max(),
      -std::numeric_limits<double>::max()
  };
  for (double x : special_vals) {
    const double got = oqs_detail::fast_cbrt(x);
    const double ref = ref_cbrt(x);
    CHECK(std::isfinite(got));
    CHECK_LE(ulp_distance(got, ref), 1ULL);
    if (x >= 0.0) {
      const double got_nn = oqs_detail::fast_cbrt_nonneg(x);
      CHECK(std::isfinite(got_nn));
      CHECK_LE(ulp_distance(got_nn, ref), 1ULL);
    }
  }

  // Inf and NaN fallback
  const double pinf = std::numeric_limits<double>::infinity();
  const double ninf = -pinf;
  const double qnan = std::numeric_limits<double>::quiet_NaN();
  CHECK(std::isinf(oqs_detail::fast_cbrt(pinf)) && oqs_detail::fast_cbrt(pinf) > 0.0);
  CHECK(std::isinf(oqs_detail::fast_cbrt(ninf)) && oqs_detail::fast_cbrt(ninf) < 0.0);
  CHECK(std::isnan(oqs_detail::fast_cbrt(qnan)));
  CHECK(std::isinf(oqs_detail::fast_cbrt_nonneg(pinf)));
  CHECK(std::isnan(oqs_detail::fast_cbrt_nonneg(qnan)));
}

int main(int argc, char** argv) {
  return qtest::run_all(argc, argv);
}
