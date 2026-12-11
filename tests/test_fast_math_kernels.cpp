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

namespace {

template <class T>
void verify_o5_helpers_basic() {
  // Basic arithmetic identities across float, double, and long double
  CHECK_NEAR(oqs_detail::fma_add(T(3.0), T(4.0), T(5.0)), T(17.0), T(1e-6));
  CHECK_NEAR(oqs_detail::fma_sub(T(3.0), T(4.0), T(5.0)), T(7.0), T(1e-6));
  CHECK_NEAR(oqs_detail::fma_nsub(T(3.0), T(4.0), T(20.0)), T(8.0), T(1e-6));
  CHECK_NEAR(oqs_detail::diff_of_products(T(7.0), T(6.0), T(5.0), T(4.0)), T(22.0), T(1e-6));
  CHECK_NEAR(oqs_detail::sum_of_products(T(7.0), T(6.0), T(5.0), T(4.0)), T(62.0), T(1e-6));
  CHECK_NEAR(oqs_detail::sum_of_products_sub(T(7.0), T(6.0), T(5.0), T(4.0), T(60.0)), T(2.0), T(1e-6));
  CHECK_NEAR(oqs_detail::fma_add_pair_sub(T(3.0), T(5.0), T(2.0), T(4.0), T(20.0)), T(1.0), T(1e-6));
  CHECK_NEAR(oqs_detail::fma_prod_residual(T(3.0), T(4.0), T(10.0)), T(2.0), T(1e-6));
  CHECK_EQ(oqs_detail::fma_prod_residual(T(3.0), T(4.0), T(12.0)), T(0.0));

  // Sign-exact zero cancellation: a*b - a*b == 0 and a*b + (-a)*b == 0
  const T a = T(1.3333333333333333L);
  const T b = T(1.7777777777777777L);
  CHECK_EQ(oqs_detail::diff_of_products(a, b, a, b), T(0.0));
  CHECK_EQ(oqs_detail::sum_of_products(a, b, -a, b), T(0.0));
  CHECK_EQ(oqs_detail::fma_add(T(0.0), a, T(0.0)), T(0.0));
  CHECK_EQ(oqs_detail::fma_sub(T(0.0), a, T(0.0)), T(0.0));
  CHECK_EQ(oqs_detail::fma_nsub(T(0.0), a, T(0.0)), T(0.0));
}

}  // namespace

TEST_CASE("o5_fma_and_compensated_helpers_accuracy_and_types") {
  // Template generality: long double never uses HW FMA (always portable fallback)
  static_assert(!oqs_detail::has_hw_fma_v<long double>,
                "long double must use portable fallback");

  verify_o5_helpers_basic<float>();
  verify_o5_helpers_basic<double>();
  verify_o5_helpers_basic<long double>();

  // Catastrophic cancellation tests in double
  {
    // Exact (1 + 2^-26)^2 - 4*(1/4 + 2^-27) = (1 + 2^-25 + 2^-52) - (1 + 2^-25) = 2^-52
    const double d26 = std::ldexp(1.0, -26);
    const double d27 = std::ldexp(1.0, -27);
    const double exact_disc = std::ldexp(1.0, -52);
    const double qa = 1.0 + d26;
    const double qb = 0.25 + d27;
    const double diskr = oqs_detail::fma_sub(qa, qa, 4.0 * qb);
    if constexpr (oqs_detail::has_hw_fma_v<double>) {
      CHECK_EQ(diskr, exact_disc);
    } else {
      CHECK(std::isfinite(diskr));
      CHECK_LE(std::abs(diskr - exact_disc), 4.0 * exact_disc);
    }

    // Kahan diff_of_products: (1 + 2^-26)*(1 - 2^-26) - 1*1 = -2^-52
    const double dop = oqs_detail::diff_of_products(1.0 + d26, 1.0 - d26, 1.0, 1.0);
    if constexpr (oqs_detail::has_hw_fma_v<double>) {
      CHECK_EQ(dop, -exact_disc);
    } else {
      CHECK(std::isfinite(dop));
    }

    // Kahan sum_of_products: (1 + 2^-26)*(1 - 2^-26) + (-1)*1 = -2^-52
    const double sop = oqs_detail::sum_of_products(1.0 + d26, 1.0 - d26, -1.0, 1.0);
    if constexpr (oqs_detail::has_hw_fma_v<double>) {
      CHECK_EQ(sop, -exact_disc);
    } else {
      CHECK(std::isfinite(sop));
    }

    // sum_of_products_sub: (1 + 2^-26)*(1 - 2^-26) + 1*1 - 2 = -2^-52
    const double sops = oqs_detail::sum_of_products_sub(1.0 + d26, 1.0 - d26, 1.0, 1.0, 2.0);
    if constexpr (oqs_detail::has_hw_fma_v<double>) {
      CHECK_EQ(sops, -exact_disc);
    } else {
      CHECK(std::isfinite(sops));
    }

    // fma_add_pair_sub: (1 + 2^-26)*(1 - 2^-26) + 0.5 + 0.5 - 2.0 = -2^-52
    const double faps = oqs_detail::fma_add_pair_sub(1.0 + d26, 1.0 - d26, 0.5, 0.5, 2.0);
    if constexpr (oqs_detail::has_hw_fma_v<double>) {
      CHECK_EQ(faps, -exact_disc);
    } else {
      CHECK(std::isfinite(faps));
    }

    // fma_prod_residual: fl(1e15 * 2e15) == d -> exact 0 (no sub-ULP phantom residual)
    const double big_a = 1e15, big_b = 2e15;
    const double big_d = big_a * big_b;
    CHECK_EQ(oqs_detail::fma_prod_residual(big_a, big_b, big_d), 0.0);
    const double big_d_off = std::nextafter(big_d, 0.0);
    CHECK_LT(0.0, oqs_detail::fma_prod_residual(big_a, big_b, big_d_off));

    // Near-equal non-power-of-two products (tests non-zero Kahan error term e)
    const double x1 = 3.141592653589793;
    const double y1 = 2.718281828459045;
    const double x2 = std::nextafter(x1, 4.0);
    const double y2 = std::nextafter(y1, 2.0);
    // Exact cancellation-free identity: x1*y1 - x2*y2 = (x1 - x2)*y1 + x2*(y1 - y2)
    const long double ref_d =
        (static_cast<long double>(x1) - static_cast<long double>(x2)) * static_cast<long double>(y1) +
        static_cast<long double>(x2) * (static_cast<long double>(y1) - static_cast<long double>(y2));
    const double got_d = oqs_detail::diff_of_products(x1, y1, x2, y2);
    if constexpr (oqs_detail::has_hw_fma_v<double>) {
      CHECK_LE(std::abs(static_cast<long double>(got_d) - ref_d),
               2.0L * std::numeric_limits<double>::epsilon() * std::abs(ref_d));
    } else {
      CHECK(std::isfinite(got_d));
    }
  }

  // Float precision cancellation check
  {
    const float f12 = std::ldexp(1.0f, -12);
    const float exact_f = std::ldexp(1.0f, -24);
    const float dop_f = oqs_detail::diff_of_products(1.0f + f12, 1.0f - f12, 1.0f, 1.0f);
    if constexpr (oqs_detail::has_hw_fma_v<float>) {
      CHECK_EQ(dop_f, -exact_f);
    } else {
      CHECK(std::isfinite(dop_f));
    }
  }
}

TEST_CASE("o5_near_multiple_roots_and_discriminant_cancellation") {
  // Exercise O5 compensated discriminants, shifted cubic, and factored NRabcd across
  // near-double/near-quadruple real and complex quartics in float, double, and long double.
  using cd = std::complex<double>;
  using cf = std::complex<float>;
  using cld = std::complex<long double>;

  // Near-double real roots (quadratic discriminant a^2 - 4b ~= 0, cubic R^2 - Q^3 ~= 0)
  {
    std::array<cld, 4> exact_ld = {cld(1.0L), cld(1.0L + 1e-6L), cld(-2.0L), cld(-2.0L + 1e-6L)};
    auto c = qtest::coeffs_from_real_roots_ld<double>(exact_ld);
    pvector<cd, 4> r;
    solve_monic(c[3], c[2], c[1], c[0], r);
    CHECK(qtest::all_roots_finite<double>(r));
    std::array<cd, 4> expected;
    for (int i = 0; i < 4; ++i)
      expected[i] = cd(static_cast<double>(exact_ld[i].real()), 0.0);
    CHECK_LE(qtest::max_root_rel_error<double>(r, expected), 1e-8);
    std::array<cd, 5> cc = {c[0], c[1], c[2], c[3], c[4]};
    CHECK_LE(qtest::vieta_backward_error<double>(cc, r), 1e-13);
  }

  // Near-double complex conjugate pairs (exercises Case 2 & NRabcd det cancellation)
  {
    std::array<cld, 4> exact_ld = {
        cld(1.0L, 2.0L), cld(1.0L, -2.0L),
        cld(1.0L + 1e-4L, 2.0L + 1e-4L), cld(1.0L + 1e-4L, -(2.0L + 1e-4L))
    };
    auto c = qtest::coeffs_from_real_roots_ld<double>(exact_ld);
    pvector<cd, 4> r;
    solve_monic(c[3], c[2], c[1], c[0], r);
    CHECK(qtest::all_roots_finite<double>(r));
    std::array<cd, 4> expected;
    for (int i = 0; i < 4; ++i)
      expected[i] = cd(static_cast<double>(exact_ld[i].real()),
                       static_cast<double>(exact_ld[i].imag()));
    CHECK_LE(qtest::max_root_rel_error<double>(r, expected), 1e-10);
  }

  // Float & long double instantiation of full O5 solver path
  {
    // (x - 1)(x - 2)(x + 3)(x + 4) = x^4 + 4x^3 - 7x^2 - 22x + 24
    pvector<cf, 4> rf;
    solve_monic<float>(4.0f, -7.0f, -22.0f, 24.0f, rf);
    CHECK(qtest::all_roots_finite<float>(rf));
    std::array<cf, 4> exp_f = {cf(1.0f), cf(2.0f), cf(-3.0f), cf(-4.0f)};
    CHECK_LE(qtest::max_root_rel_error<float>(rf, exp_f), 1e-5f);

    pvector<cld, 4> rld;
    solve_monic<long double>(4.0L, -7.0L, -22.0L, 24.0L, rld);
    CHECK(qtest::all_roots_finite<long double>(rld));
    std::array<cld, 4> exp_ld = {cld(1.0L), cld(2.0L), cld(-3.0L), cld(-4.0L)};
    CHECK_LE(qtest::max_root_rel_error<long double>(rld, exp_ld), 1e-16L);
  }

  // Complex-coefficient quartic exercising refactored NRabcdCCmplx
  {
    quartic<double> Qc;
    pvector<cd, 5> cpvc;
    // (x - (1+i))(x - (2-i))(x - (-1+2i))(x - (-2-2i))
    std::array<cd, 4> roots_c = {cd(1.0, 1.0), cd(2.0, -1.0), cd(-1.0, 2.0), cd(-2.0, -2.0)};
    cd s1 = -(roots_c[0] + roots_c[1] + roots_c[2] + roots_c[3]);
    cd s2 = roots_c[0]*roots_c[1] + (roots_c[0]+roots_c[1])*(roots_c[2]+roots_c[3]) + roots_c[2]*roots_c[3];
    cd s3 = -roots_c[0]*roots_c[1]*(roots_c[2]+roots_c[3]) - roots_c[2]*roots_c[3]*(roots_c[0]+roots_c[1]);
    cd s4 = roots_c[0]*roots_c[1]*roots_c[2]*roots_c[3];
    cpvc << s4, s3, s2, s1, cd(1.0, 0.0);
    Qc.set_coeff(cpvc);
    pvector<cd, 4> rc;
    Qc.find_roots(rc);
    CHECK(qtest::all_roots_finite<double>(rc));
    CHECK_LE(qtest::max_root_rel_error<double>(rc, roots_c), 1e-14);
  }
}

int main(int argc, char** argv) {
  return qtest::run_all(argc, argv);
}
