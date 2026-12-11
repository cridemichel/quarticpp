#include "test_contracts.hpp"

#include <random>
#include <sstream>

using cd = std::complex<double>;
using cld = std::complex<long double>;

// ============================================================================
// Helper to solve a real quartic given 5 coefficients (c0..c4) in double
// ============================================================================
static pvector<cd, 4> solve_real_double(const std::array<double, 5>& c,
                                        bool always_d20 = false) {
  quartic<double> Q;
  if (always_d20) Q.set_check_always_d20(true);
  pvector<double, 5> cpv;
  cpv << c[0], c[1], c[2], c[3], c[4];
  Q.set_coeff(cpv);
  pvector<cd, 4> r;
  Q.find_roots(r);
  return r;
}

// ============================================================================
// 1. All 24 Benchmark Cases from Table 1 of ACM TOMS Algorithm 1010 + Shared Contracts
// ============================================================================
TEST_CASE("real_table1_and_shared_contracts") {
  // Run shared Table 1 (1-24 + accuracytest variants 115, 118), edge cases, and
  // differential oracle contracts across both find_roots and solve_monic.
  qtest::contracts::ScalarFindRootsDoubleAdapter find_roots_adapter;
  qtest::contracts::ScalarMonicDoubleAdapter monic_adapter;
  qtest::contracts::ScalarMonicRealDoubleAdapter real_only_adapter;

  qtest::contracts::run_table1_contract(find_roots_adapter, /*include_variants=*/true);
  qtest::contracts::run_table1_contract(monic_adapter, /*include_variants=*/true);
  qtest::contracts::run_edge_cases_contract(monic_adapter);
  qtest::contracts::run_differential_contract(find_roots_adapter, monic_adapter, 300);
  qtest::contracts::run_real_only_contract(real_only_adapter, real_only_adapter, 300);

  // GitHub regression polynomials commented in quartic.cpp (non-monic biquadratic / d2=0 cases)
  {
    std::array<double, 5> cg1 = {10147.0, 0.0, -30266.0, 0.0, -40413.0};
    auto r1 = solve_real_double(cg1);
    CHECK(qtest::all_roots_finite<double>(r1));
    std::array<cd, 5> cg1c = {cg1[0], cg1[1], cg1[2], cg1[3], cg1[4]};
    CHECK_LE(qtest::vieta_backward_error<double>(cg1c, r1), 1e-13);

    std::array<double, 5> cg2 = {17654.0, 0.0, -15252.0, 0.0, -32906.0};
    auto r2 = solve_real_double(cg2);
    CHECK(qtest::all_roots_finite<double>(r2));
    std::array<cd, 5> cg2c = {cg2[0], cg2[1], cg2[2], cg2[3], cg2[4]};
    CHECK_LE(qtest::vieta_backward_error<double>(cg2c, r2), 1e-13);
  }
}

// ============================================================================
// 2. Bug Detection: Missing meps* in oqs_calc_phi0 Newton-Raphson Trigger
//    (quartic.hpp:923 checks `abs(f) > maxtt` instead of `abs(f) > meps*maxtt`)
// ============================================================================
TEST_CASE("bug_oqs_calc_phi0_nr_refinement_active") {
  quartic<double> Q;
  const double meps = QuarticTestAccess::get_meps<quartic<double>, double>(Q);

  // Test across multiple quartics where analytic depressed cubic root has residual > meps*maxtt
  // (e.g., Case 2, Case 12, Case 17, and synthetic ill-conditioned cubics).
  std::vector<std::array<cld, 4>> root_sets = {
      {cld(2.003L), cld(2.002L), cld(2.001L), cld(2.0L)},
      {cld(1e3L, 3.0L), cld(1e3L, -3.0L), cld(1e3L, 1.0L), cld(1e3L, -1.0L)},
      {cld(10000.0L), cld(10001.0L), cld(10010.0L), cld(10100.0L)},
      {cld(1.0L), cld(1.0L + 1e-7L), cld(-1.0L), cld(-1.0L + 2e-7L)},
      {cld(50.0L, 0.01L), cld(50.0L, -0.01L), cld(50.001L, 0.02L), cld(50.001L, -0.02L)},
  };

  int improved_count = 0;
  for (const auto& rs : root_sets) {
    auto c = qtest::coeffs_from_real_roots_ld<double>(rs);
    double a = c[3], b = c[2], cc = c[1], d = c[0];

    // Recompute exact shifted g, h as oqs_calc_phi0 does
    double diskr;
    if constexpr (oqs_detail::has_hw_fma_v<double>) {
      const double a2 = a * a;
      const double a2_lo = std::fma(a, a, -a2);
      diskr = 3.0 * std::fma(3.0, a2_lo, std::fma(3.0, a2, -8.0 * b));
    } else {
      diskr = 9.0 * a * a - 24.0 * b;
    }
    double s = (diskr > 0.0)
                   ? ((a > 0.0) ? -2.0 * b / (3.0 * a + std::sqrt(diskr))
                                : -2.0 * b / (3.0 * a - std::sqrt(diskr)))
                   : -a / 4.0;
    double aq = oqs_detail::fma_add(4.0, s, a);
    double bq = oqs_detail::fma_add(3.0 * s, oqs_detail::fma_add(2.0, s, a), b);
    double cq = oqs_detail::fma_add(
        s, oqs_detail::fma_add(s, oqs_detail::fma_add(4.0, s, 3.0 * a), 2.0 * b), cc);
    double dq = oqs_detail::fma_add(
        s, oqs_detail::fma_add(s, oqs_detail::fma_add(s, a + s, b), cc), d);
    double gg = bq * bq / 9.0;
    double hh = aq * cq;
    double g = oqs_detail::fma_sub(aq, cq, 4.0 * dq) - 3.0 * gg;
    double h = oqs_detail::fma_add(8.0, dq, hh - 2.0 * gg) * bq / 3.0 -
               oqs_detail::sum_of_products(cq, cq, dq * aq, aq);

    double phi_analytic = 0.0;
    QuarticTestAccess::solve_cubic_depressed(Q, g, h, phi_analytic);
    double f_analytic = oqs_detail::fma_add(phi_analytic, phi_analytic * phi_analytic + g, h);

    double phi0 = 0.0;
    QuarticTestAccess::calc_phi0(Q, a, b, cc, d, phi0, 0);
    double f_refined = oqs_detail::fma_add(phi0, phi0 * phi0 + g, h);

    double maxtt = std::max({std::abs(phi0 * phi0 * phi0), std::abs(g * phi0), std::abs(h)});
    if (std::abs(f_analytic) > meps * maxtt) {
      // NR MUST have refined phi0 when analytic residual exceeded machine eps
      if (std::abs(f_refined) < std::abs(f_analytic)) {
        improved_count++;
      }
      CHECK_LE(std::abs(f_refined), 4.0 * meps * maxtt);
    }
  }
  // Ensure at least one test case actually exercised NR improvement
  CHECK_LT(0, improved_count);
}

// ============================================================================
// 3. Bug Detection: oqs_NRabcd relative vs. absolute error tracking
//    (quartic.hpp:1117-1126 updates xmin on errfa instead of errf)
// ============================================================================
TEST_CASE("bug_nr_abcd_tracks_relative_error_on_scaled_quartic") {
  quartic<double> Q;
  // Exact factors: (x^2 + 1*x + 1e15)(x^2 - 2*x + 2e15)
  // => d = 2e30, c = 0, b = 3e15 - 2, a = -1.
  // Perturb aq = 1 + 1e-3, cq = -2 - 2e-3 (keeping bq = 1e15, dq = 2e15):
  //   fvec[0] = 0, fvec[1] = 0, fvec[2] = -4.002e-3, fvec[3] = -1e-3
  //   => initial errfa = 5e-3, initial errf = 1e-3.
  // On NR step 1, relative error errf drops to ~1e-16, while roundoff in bq*dq - d (~1e14)
  // makes absolute error errfa jump by 10^16! Tracking errfa rejects the improvement.
  double aq0 = 1.0, bq0 = 1e15, cq0 = -2.0, dq0 = 2e15;
  double a = aq0 + cq0;
  double b = bq0 + aq0 * cq0 + dq0;
  double c = bq0 * cq0 + aq0 * dq0;
  double d = bq0 * dq0;

  double aq = aq0 + 1e-3;
  double bq = bq0;
  double cq = cq0 - 2e-3;
  double dq = dq0;

  QuarticTestAccess::nr_abcd(Q, a, b, c, d, aq, bq, cq, dq);

  // After NR, aq and cq must be refined close to 1.0 and -2.0, not stuck at 1e-3 error!
  CHECK_NEAR(aq, aq0, 1e-10);
  CHECK_NEAR(cq, cq0, 1e-10);
}

// ============================================================================
// 4. White-Box Depressed Cubic Solver & handle_inf Branch Coverage
// ============================================================================
TEST_CASE("depressed_cubic_all_branches_and_handle_inf") {
  quartic<double> Q;
  const double maxf2 = QuarticTestAccess::get_maxf2<quartic<double>, double>(Q);
  const double maxf3 = QuarticTestAccess::get_maxf3<quartic<double>, double>(Q);

  auto verify_cubic_root = [](double b, double c, double sol, double tol) {
    CHECK(std::isfinite(sol));
    double res = sol * (sol * sol + b) + c;
    double scale = std::max({std::abs(sol * sol * sol), std::abs(b * sol), std::abs(c), 1.0});
    CHECK_LE(std::abs(res) / scale, tol);
  };

  // Standard path: R^2 < Q^3 (3 real roots), theta < pi/2 (c > 0) and theta >= pi/2 (c < 0)
  {
    double sol = 0.0;
    QuarticTestAccess::solve_cubic_depressed(Q, -12.0, 4.0, sol);   // theta < pi/2
    verify_cubic_root(-12.0, 4.0, sol, 1e-14);
    CHECK_LT(sol, 0.0);  // dominant root is negative when c > 0

    QuarticTestAccess::solve_cubic_depressed(Q, -12.0, -4.0, sol);  // theta > pi/2
    verify_cubic_root(-12.0, -4.0, sol, 1e-14);
    CHECK_LT(0.0, sol);  // dominant root is positive when c < 0

    // R = 0, Q > 0 -> theta = pi/2
    QuarticTestAccess::solve_cubic_depressed(Q, -9.0, 0.0, sol);
    verify_cubic_root(-9.0, 0.0, sol, 1e-14);
    CHECK_NEAR(std::abs(sol), 3.0, 1e-14);
  }

  // Standard path: R^2 >= Q^3 (1 real root): R > 0, R < 0, A == 0 (b=0, c=0)
  {
    double sol = 0.0;
    QuarticTestAccess::solve_cubic_depressed(Q, 3.0, 10.0, sol);
    verify_cubic_root(3.0, 10.0, sol, 1e-14);

    QuarticTestAccess::solve_cubic_depressed(Q, 3.0, -10.0, sol);
    verify_cubic_root(3.0, -10.0, sol, 1e-14);

    QuarticTestAccess::solve_cubic_depressed(Q, 0.0, 0.0, sol);
    CHECK_EQ(sol, 0.0);

    // Cancellation in standard path when Q < 0 and |R| << |Q|^(3/2):
    // x^3 + 3e20*x + 2e10 = 0 => root ~ -2e10 / 3e20 = -6.666666666666667e-11
    QuarticTestAccess::solve_cubic_depressed(Q, 3e20, 2e10, sol);
    verify_cubic_root(3e20, 2e10, sol, 1e-14);
    CHECK_NEAR(sol / (-2e10 / 3e20), 1.0, 1e-14);
  }

  // Overflow-safe path (handle_inf): triggered via |Q| > maxf3 or |R| > maxf2, AND directly
  {
    double sol = 0.0;
    // R == 0, b <= 0 (sqrt(-b)) and b > 0 (sol = 0)
    QuarticTestAccess::solve_cubic_depressed(Q, -1e120, 0.0, sol);
    CHECK_NEAR(sol / 1e60, 1.0, 1e-14);

    QuarticTestAccess::solve_cubic_depressed(Q, 1e120, 0.0, sol);
    CHECK_EQ(sol, 0.0);

    // |Q| < |R|, KK < 0 (3 real roots, theta < pi/2 and theta >= pi/2)
    // Need Q > 0, Q < |R| < Q^(3/2): e.g., Q = 1e110 => b = -3e110, R = +-1e150 => c = +-2e150
    QuarticTestAccess::solve_cubic_depressed(Q, -3e110, 2e150, sol);
    CHECK(std::isfinite(sol));
    CHECK_NEAR(sol / (-std::sqrt(3e110)), 1.0, 1e-12);

    QuarticTestAccess::solve_cubic_depressed(Q, -3e110, -2e150, sol);
    CHECK(std::isfinite(sol));
    CHECK_NEAR(sol / std::sqrt(3e110), 1.0, 1e-12);

    // |Q| < |R|, KK >= 0 (1 real root): e.g., b = -3e10, c = 2e160 (|R| > maxf2)
    QuarticTestAccess::solve_cubic_depressed(Q, -3e10, 2e160, sol);
    CHECK(std::isfinite(sol));
    CHECK_NEAR(sol / (-std::cbrt(2e160)), 1.0, 1e-14);

    // |Q| >= |R|, Q > 0 (KK < 0): b = -3e110, c = 2e105 (R/Q^(3/2) ~ 1e-60, so +-sqrt(3e110) are equally dominant)
    QuarticTestAccess::solve_cubic_depressed(Q, -3e110, 2e105, sol);
    CHECK(std::isfinite(sol));
    CHECK_NEAR(std::abs(sol) / std::sqrt(3e110), 1.0, 1e-14);

    // |Q| >= |R|, Q < 0 (KK >= 0): b = 3e110, c = 2e105
    QuarticTestAccess::solve_cubic_depressed(Q, 3e110, 2e105, sol);
    CHECK(std::isfinite(sol));
    // For x^3 + b*x + c = 0 with huge positive b >> c^(2/3), real root ~ -c/b
    CHECK_NEAR(sol / (-2e105 / 3e110), 1.0, 1e-12);

    // Direct handle_inf with A == 0 edge case (tiny R, b=0, c=0 handled above; also check maxf2/maxf3 positive)
    CHECK_LT(0.0, maxf2);
    CHECK_LT(0.0, maxf3);
  }
}

#ifdef FAST_MATH
// ============================================================================
// 5. Bug Detection: FAST_MATH theta = 1.0 instead of 0.0 when rq3 > 1.0
//    (quartic.hpp:467-468 and 707-708)
// ============================================================================
TEST_CASE("bug_fast_math_rq3_clamping") {
  quartic<double> Q;
  // Find a (b, c) pair where R2 < Q3 (or KK < 0) yet rq3 > 1.0 due to rounding,
  // and verify that every boundary cubic near R = +sqrt(Q^3) solves accurately!
  double b = -3.0;  // Q = 1.0 -> try many Q values where sqrt(Q^3) rounds down
  int hit_count = 0;
  for (int k = 1; k <= 500; ++k) {
    double Qval = 1.0 + k * 0.00731;
    double bval = -3.0 * Qval;
    double Q3 = Qval * Qval * Qval;
    double R = std::sqrt(Q3);
    // Step down 1..3 ULPs from R until R^2 < Q3
    for (int u = 0; u < 5; ++u) {
      double Rtry = std::nextafter(R, 0.0);
      R = Rtry;
      if (R * R < Q3 && (R / std::sqrt(Q3)) >= 1.0) {
        hit_count++;
      }
      double sol = 0.0;
      QuarticTestAccess::solve_cubic_depressed(Q, bval, 2.0 * R, sol);
      // Dominant root of x^3 - 3*Q*x + 2*Q^(3/2) = (x - sqrt(Q))^2 (x + 2*sqrt(Q)) is -2*sqrt(Q)
      double expected = -2.0 * std::sqrt(Qval);
      CHECK_NEAR(sol / expected, 1.0, 1e-6);

      // Also scan negative R = -sqrt(Q^3) to cover rq3 < -1.0 clamping (theta = pi)
      double sol_neg = 0.0;
      QuarticTestAccess::solve_cubic_depressed(Q, bval, -2.0 * R, sol_neg);
      CHECK_NEAR(sol_neg / (-expected), 1.0, 1e-6);
    }
  }
  // Also scan handle_inf where (R / abs(Q)) / sqrt(Q) > 1.0 or < -1.0 while KK < 0
  for (int k = 1; k <= 500; ++k) {
    double Qval = 1e110 * (1.0 + k * 0.00731);
    double bval = -3.0 * Qval;
    double sqrtQ = std::sqrt(Qval);
    double R = Qval * sqrtQ;
    for (int u = 0; u < 5; ++u) {
      double Rtry = R * (1.0 + (u - 2) * 1e-16);
      double sol = 0.0;
      QuarticTestAccess::solve_cubic_handle_inf(Q, bval, 2.0 * Rtry, sol);
      double expected = -2.0 * sqrtQ;
      CHECK_NEAR(sol / expected, 1.0, 1e-6);

      double sol_neg = 0.0;
      QuarticTestAccess::solve_cubic_handle_inf(Q, bval, -2.0 * Rtry, sol_neg);
      CHECK_NEAR(sol_neg / (-expected), 1.0, 1e-6);
    }
  }
  // Also exercise float and long double non-double FAST_MATH rq3 clamping (>1 and <-1)
  {
    quartic<float> Qf;
    for (int k = 1; k <= 1200; ++k) {
      float Qval = 1.0f + static_cast<float>(k) * 0.00137f;
      float bval = -3.0f * Qval;
      float Q3 = Qval * Qval * Qval;
      float R = std::sqrt(Q3);
      for (int u = 0; u < 4; ++u) {
        R = std::nextafter(R, 0.0f);
        float sol = 0.0f, sol_neg = 0.0f;
        QuarticTestAccess::solve_cubic_depressed(Qf, bval, 2.0f * R, sol);
        QuarticTestAccess::solve_cubic_depressed(Qf, bval, -2.0f * R, sol_neg);
        float expected = -2.0f * std::sqrt(Qval);
        CHECK_NEAR(sol / expected, 1.0f, 1e-3f);
        CHECK_NEAR(sol_neg / (-expected), 1.0f, 1e-3f);
      }
    }
    quartic<long double> Ql;
    for (int k = 1; k <= 400; ++k) {
      long double Qval = 1.0L + static_cast<long double>(k) * 0.00731L;
      long double bval = -3.0L * Qval;
      long double Q3 = Qval * Qval * Qval;
      long double R = std::sqrt(Q3);
      for (int u = 0; u < 4; ++u) {
        R = std::nextafter(R, 0.0L);
        long double sol = 0.0L, sol_neg = 0.0L;
        QuarticTestAccess::solve_cubic_depressed(Ql, bval, 2.0L * R, sol);
        QuarticTestAccess::solve_cubic_depressed(Ql, bval, -2.0L * R, sol_neg);
        long double expected = -2.0L * std::sqrt(Qval);
        CHECK_NEAR(static_cast<double>(sol / expected), 1.0, 1e-6);
        CHECK_NEAR(static_cast<double>(sol_neg / (-expected)), 1.0, 1e-6);
      }
    }
  }
  (void)b;
  (void)hit_count;
}
#endif

// ============================================================================
// 6. Factorization Cases: Case 2 (d2 > 0), Case 3 (d2 == 0, near 0, d3 > 0),
//    nsol == 0, and Quadratic Solver Edge Cases
// ============================================================================
TEST_CASE("real_factorization_cases_and_edge_branches") {
  // Exact d2 == 0 with distinct real roots: (x^2 + 2x - 3)(x^2 + 2x - 8)
  {
    std::array<cld, 4> roots = {cld(1.0L), cld(-3.0L), cld(2.0L), cld(-4.0L)};
    auto c = qtest::coeffs_from_real_roots_ld<double>(roots);
    auto r = solve_real_double(c);
    std::array<cd, 4> ex = {cd(1), cd(-3), cd(2), cd(-4)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex), 1e-14);
  }

  // Exact d2 == 0 with 4 complex roots (biquadratic): (x^2 + 1)(x^2 + 4) = x^4 + 5x^2 + 4
  {
    std::array<double, 5> c = {4.0, 0.0, 5.0, 0.0, 1.0};
    auto r = solve_real_double(c);
    std::array<cd, 4> ex = {cd(0, 1), cd(0, -1), cd(0, 2), cd(0, -2)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex), 1e-14);
  }

  // Identical quadratic factors (nsol == 0 and NR det == 0): (x^2 + 1)^2 = x^4 + 2x^2 + 1
  {
    std::array<double, 5> c = {1.0, 0.0, 2.0, 0.0, 1.0};
    auto r = solve_real_double(c);
    std::array<cd, 4> ex = {cd(0, 1), cd(0, -1), cd(0, 1), cd(0, -1)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex), 1e-14);
  }

  // Perturbed (x^2 + 1)^2 + 1e-14 -> forces Case 3 with d3 > 0 (quartic.hpp:1478-1486 & 1538-1561)
  {
    std::array<double, 5> c = {1.0 + 1e-14, 0.0, 2.0, 0.0, 1.0};
    auto r = solve_real_double(c, true);
    CHECK(qtest::all_roots_finite<double>(r));
    std::array<cd, 5> cc = {c[0], c[1], c[2], c[3], c[4]};
    CHECK_LE(qtest::vieta_backward_error<double>(cc, r), 1e-12);

    // x^4 + 2x^2 + 2 with check_always_d20 = true exercises d3 > 0 branch directly
    std::array<double, 5> c_d3pos = {2.0, 0.0, 2.0, 0.0, 1.0};
    auto r_d3pos = solve_real_double(c_d3pos, true);
    CHECK(qtest::all_roots_finite<double>(r_d3pos));
    std::array<cd, 5> cc_d3pos = {2.0, 0.0, 2.0, 0.0, 1.0};
    CHECK_LE(qtest::vieta_backward_error<double>(cc_d3pos, r_d3pos), 1e-14);

    // x^4 - x^2 = 0 with check_always_d20 = true exercises oqs_calc_err_d with d == 0
    std::array<double, 5> c_d0 = {0.0, 0.0, -1.0, 0.0, 1.0};
    auto r_d0 = solve_real_double(c_d0, true);
    std::array<cd, 4> ex_d0 = {cd(1), cd(-1), cd(0), cd(0)};
    CHECK_LE(qtest::max_root_rel_error<double>(r_d0, ex_d0), 1e-15);

    // Direct NR singular Jacobian (det == 0): identical factors (x^2 + 2x + 3)^2 with slight residual
    quartic<double> Qnr;
    double aq = 2.0, bq = 3.0, cq = 2.0, dq = 3.0;
    QuarticTestAccess::nr_abcd(Qnr, 4.0, 10.0, 12.0, 9.0 + 1e-6, aq, bq, cq, dq);
    CHECK_EQ(aq, 2.0);
  }

  // Case 2 (d2 > 0): 4 complex roots such as (x^2 + 2x + 5)(x^2 - 2x + 5) = x^4 + 6x^2 + 25
  // and asymmetric (x^2 + 0.1x + 1)(x^2 - 0.1x + 1.01)
  {
    std::array<double, 5> c1 = {25.0, 0.0, 6.0, 0.0, 1.0};
    auto r1 = solve_real_double(c1);
    std::array<cd, 4> ex1 = {cd(-1, 2), cd(-1, -2), cd(1, 2), cd(1, -2)};
    CHECK_LE(qtest::max_root_rel_error<double>(r1, ex1), 1e-14);

    std::array<cld, 4> rs2 = {cld(-0.05L, 1.0L), cld(-0.05L, -1.0L),
                              cld(0.05L, 1.005L), cld(0.05L, -1.005L)};
    auto c2 = qtest::coeffs_from_real_roots_ld<double>(rs2);
    auto r2 = solve_real_double(c2);
    std::array<cd, 4> ex2 = {cd(-0.05, 1.0), cd(-0.05, -1.0), cd(0.05, 1.005), cd(0.05, -1.005)};
    CHECK_LE(qtest::max_root_rel_error<double>(r2, ex2), 1e-13);
  }

  // Test set_check_always_d20(true) and set_fact_d0
  {
    quartic<double> Q;
    Q.set_check_always_d20(true);
    Q.set_fact_d0(1e-6);
    pvector<double, 5> c;
    c << 1e-3, 3.0 / 8.0, 1.0, 1.0, 1.0;
    Q.set_coeff(c);
    pvector<cd, 4> r;
    Q.find_roots(r);
    CHECK(qtest::all_roots_finite<double>(r));
    std::array<cd, 5> cc = {c[0], c[1], c[2], c[3], c[4]};
    CHECK_LE(qtest::vieta_backward_error<double>(cc, r), 1e-14);
  }

  // Direct oqs_solve_quadratic branches: diskr>=0 (a>=0, a<0, zmax==0), diskr<0
  {
    quartic<double> Q;
    cd qr[2];
    QuarticTestAccess::solve_quadratic(Q, 0.0, 0.0, qr);  // zmax == 0
    CHECK_EQ(qr[0], cd(0.0, 0.0));
    CHECK_EQ(qr[1], cd(0.0, 0.0));

    QuarticTestAccess::solve_quadratic(Q, 5.0, 6.0, qr);  // a >= 0, diskr > 0 -> -3, -2
    CHECK_NEAR(qr[0].real(), -3.0, 1e-15);
    CHECK_NEAR(qr[1].real(), -2.0, 1e-15);

    QuarticTestAccess::solve_quadratic(Q, -5.0, 6.0, qr);  // a < 0, diskr > 0 -> 3, 2
    CHECK_NEAR(qr[0].real(), 3.0, 1e-15);
    CHECK_NEAR(qr[1].real(), 2.0, 1e-15);

    QuarticTestAccess::solve_quadratic(Q, 2.0, 5.0, qr);  // diskr < 0 -> -1 +- 2i
    CHECK_NEAR(qr[0], cd(-1.0, 2.0), 1e-15);
    CHECK_NEAR(qr[1], cd(-1.0, -2.0), 1e-15);
  }
}

// ============================================================================
// 7. Zero Roots, Non-Monic Leading Coefficient, Degenerate c4 == 0
// ============================================================================
TEST_CASE("real_zero_roots_non_monic_and_degenerate") {
  // Quadruple zero root: x^4 = 0
  {
    std::array<double, 5> c = {0.0, 0.0, 0.0, 0.0, 1.0};
    auto r = solve_real_double(c);
    std::array<cd, 4> ex = {cd(0), cd(0), cd(0), cd(0)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex), 1e-15);
  }

  // Triple zero root: x^4 - 5x^3 = 0
  {
    std::array<double, 5> c = {0.0, 0.0, 0.0, -5.0, 1.0};
    auto r = solve_real_double(c);
    std::array<cd, 4> ex = {cd(5), cd(0), cd(0), cd(0)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex), 1e-14);
  }

  // Double zero root: x^4 - 3x^3 + 2x^2 = 0 -> 0, 0, 1, 2
  {
    std::array<double, 5> c = {0.0, 0.0, 2.0, -3.0, 1.0};
    auto r = solve_real_double(c);
    std::array<cd, 4> ex = {cd(2), cd(1), cd(0), cd(0)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex), 1e-14);
  }

  // Single zero root: x(x-1)(x-2)(x+3) = x^4 - 7x^2 + 6x = 0
  {
    std::array<double, 5> c = {0.0, 6.0, -7.0, 0.0, 1.0};
    auto r = solve_real_double(c);
    std::array<cd, 4> ex = {cd(0), cd(1), cd(2), cd(-3)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex), 1e-14);
  }

  // Non-monic leading coefficients: negative, tiny (1e-100), huge (1e100)
  for (double lead : {-7.5, 1e-100, 1e100}) {
    std::array<cld, 4> rs = {cld(1.0L), cld(-2.0L), cld(3.0L, 4.0L), cld(3.0L, -4.0L)};
    auto c = qtest::coeffs_from_real_roots_ld<double>(rs);
    for (auto& ci : c) ci *= lead;
    auto r = solve_real_double(c);
    std::array<cd, 4> ex = {cd(1), cd(-2), cd(3, 4), cd(3, -4)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex), 1e-14);
  }

  // Degenerate c4 == 0: should not crash
  {
    quartic<double> Q;
    pvector<double, 5> c;
    c << 1.0, 2.0, 3.0, 4.0, 0.0;
    Q.set_coeff(c);
    pvector<cd, 4> r;
    r << cd(0), cd(0), cd(0), cd(0);
    // Redirect stdout briefly so test output stays clean
    std::streambuf* old = std::cout.rdbuf();
    std::ostringstream sink;
    std::cout.rdbuf(sink.rdbuf());
    Q.find_roots(r);
    std::cout.rdbuf(old);
    CHECK(sink.str().find("not a quartic") != std::string::npos);

    // Dynamic=true degenerate c4 == 0 (real and complex)
    quartic<double, cd, true> Qdyn;
    pvector<double, -1> cdyn(5);
    cdyn << 1.0, 2.0, 3.0, 4.0, 0.0;
    Qdyn.set_coeff(cdyn);
    pvector<cd, -1> cdync(5);
    cdync << cd(1), cd(2), cd(3), cd(4), cd(0);
    Qdyn.set_coeff(cdync);
  }
}

// ============================================================================
// 8. Public Utility Methods & Template Precision / Dynamic Matrix
// ============================================================================
TEST_CASE("real_utilities_and_template_instantiations") {
  // evalpoly, evaldpoly, evalddpoly (real & complex), show, set_show_digits
  {
    quartic<double> Q;
    pvector<double, 5> c;
    // P(x) = 2*(x^4 - 10x^3 + 35x^2 - 50x + 24) -> monic roots 1, 2, 3, 4
    c << 48.0, -100.0, 70.0, -20.0, 2.0;
    Q.set_coeff(c);
    Q.set_show_digits(6);

    // P_monic(0) = 24, P'_monic(0) = -50, P''_monic(0) = 70
    CHECK_NEAR(Q.evalpoly(0.0), 24.0, 1e-14);
    CHECK_NEAR(Q.evaldpoly(0.0), -50.0, 1e-14);
    CHECK_NEAR(Q.evalddpoly(0.0), 70.0, 1e-14);
    CHECK_NEAR(Q.evalpoly(1.0), 0.0, 1e-14);

    // Complex argument overloads
    CHECK_NEAR(Q.evalpoly(cd(0.0, 1.0)), cd(24.0 - 35.0 + 1.0, -50.0 + 10.0), 1e-13);
    // P'(i) = 4i^3 - 30i^2 + 70i - 50 = -4i + 30 + 70i - 50 = -20 + 66i
    CHECK_NEAR(Q.evaldpoly(cd(0.0, 1.0)), cd(-20.0, 66.0), 1e-13);
    // P''(i) = 12i^2 - 60i + 70 = 58 - 60i
    CHECK_NEAR(Q.evalddpoly(cd(0.0, 1.0)), cd(58.0, -60.0), 1e-13);

    // Exercise show() and show(str)
    std::streambuf* old = std::cout.rdbuf();
    std::ostringstream sink;
    std::cout.rdbuf(sink.rdbuf());
    Q.show();
    Q.show("P(x)=");
    std::cout.rdbuf(old);
    CHECK(sink.str().find("x^4") != std::string::npos);

    // Exercise real eval*poly error branch when polynomial is complex
    pvector<cd, 5> cc;
    cc << cd(1, 1), cd(0), cd(0), cd(0), cd(1);
    Q.set_coeff(cc);
    std::ostringstream sink2;
    std::cout.rdbuf(sink2.rdbuf());
    CHECK_EQ(Q.evalpoly(1.0), 0.0);
    CHECK_EQ(Q.evaldpoly(1.0), 0.0);
    CHECK_EQ(Q.evalddpoly(1.0), 0.0);
    std::cout.rdbuf(old);
    CHECK(sink2.str().find("complex") != std::string::npos);
  }

  // float precision (static & dynamic)
  {
    quartic<float, std::complex<float>, false> Qf;
    pvector<float, 5> cf;
    cf << 24.0f, -50.0f, 35.0f, -10.0f, 1.0f;
    Qf.set_coeff(cf);
    pvector<std::complex<float>, 4> rf;
    Qf.find_roots(rf);
    std::array<std::complex<float>, 4> ex = {1.0f, 2.0f, 3.0f, 4.0f};
    CHECK_LE(qtest::max_root_rel_error<float>(rf, ex), 1e-5f);

    // Large roots in float to trigger float rescaling (maxf ~ 3.4e38, scalfact ~ 2.6e9)
    quartic<float, std::complex<float>, true> Qfd;
    pvector<float, -1> cfd(5);
    cfd << 1e36f, -1e27f, 1e18f, -1e9f, 1.0f;  // well within float but triggers overflow in cubic
    Qfd.set_coeff(cfd);
    pvector<std::complex<float>, -1> rfd(4);
    Qfd.find_roots(rfd);
    CHECK(qtest::all_roots_finite<float>(rfd));
  }

  // long double precision (static & dynamic)
  {
    quartic<long double, cld, true> Qld;
    pvector<long double, -1> cld_v(5);
    // Case 2 in long double
    std::array<cld, 4> rs = {cld(2.003L), cld(2.002L), cld(2.001L), cld(2.0L)};
    auto c = qtest::coeffs_from_real_roots_ld<long double>(rs);
    cld_v << c[0], c[1], c[2], c[3], c[4];
    Qld.set_coeff(cld_v);
    pvector<cld, -1> rld(4);
    Qld.find_roots(rld);
    CHECK_LE(qtest::max_root_rel_error<long double>(rld, rs), 1e-8L);
  }
}

// ============================================================================
// 9. Property-Based & Randomized Tests (Samples A-F + Algebraic Invariances)
// ============================================================================
TEST_CASE("real_randomized_samples_and_invariances") {
  std::mt19937_64 rng(20201010ULL);
  std::uniform_real_distribution<double> u(-0.5, 0.5);

  const int N_PER_SAMPLE = 200;
  for (int sample = 0; sample < 6; ++sample) {
    for (int t = 0; t < N_PER_SAMPLE; ++t) {
      std::array<double, 5> c;
      std::array<cd, 4> expected;
      bool has_exact = (sample < 5);

      if (sample == 0) {  // A: 4 small real
        std::array<cld, 4> rs = {cld(u(rng)), cld(u(rng)), cld(u(rng)), cld(u(rng))};
        c = qtest::coeffs_from_real_roots_ld<double>(rs);
        for (int i = 0; i < 4; ++i) expected[i] = cd(double(rs[i].real()), 0.0);
      } else if (sample == 1) {  // B: 2 small real, 2 small complex
        double x = u(rng), y = u(rng);
        std::array<cld, 4> rs = {cld(u(rng)), cld(u(rng)), cld(x, y), cld(x, -y)};
        c = qtest::coeffs_from_real_roots_ld<double>(rs);
        for (int i = 0; i < 4; ++i) expected[i] = cd(double(rs[i].real()), double(rs[i].imag()));
      } else if (sample == 2) {  // C: 4 small complex
        double x1 = u(rng), y1 = u(rng), x2 = u(rng), y2 = u(rng);
        std::array<cld, 4> rs = {cld(x1, y1), cld(x1, -y1), cld(x2, y2), cld(x2, -y2)};
        c = qtest::coeffs_from_real_roots_ld<double>(rs);
        for (int i = 0; i < 4; ++i) expected[i] = cd(double(rs[i].real()), double(rs[i].imag()));
      } else if (sample == 3) {  // D: 2 small real, 2 large complex (1e6)
        double x = u(rng) * 1e6, y = u(rng) * 1e6;
        std::array<cld, 4> rs = {cld(u(rng)), cld(u(rng)), cld(x, y), cld(x, -y)};
        c = qtest::coeffs_from_real_roots_ld<double>(rs);
        for (int i = 0; i < 4; ++i) expected[i] = cd(double(rs[i].real()), double(rs[i].imag()));
      } else if (sample == 4) {  // E: 4 large complex (1e6)
        double x1 = u(rng) * 1e6, y1 = u(rng) * 1e6;
        double x2 = u(rng) * 1e6, y2 = u(rng) * 1e6;
        std::array<cld, 4> rs = {cld(x1, y1), cld(x1, -y1), cld(x2, y2), cld(x2, -y2)};
        c = qtest::coeffs_from_real_roots_ld<double>(rs);
        for (int i = 0; i < 4; ++i) expected[i] = cd(double(rs[i].real()), double(rs[i].imag()));
      } else {  // F: random coefficients
        c = {u(rng), u(rng), u(rng), u(rng), 1.0};
      }

      auto r = solve_real_double(c);
      CHECK(qtest::all_roots_finite<double>(r));

      std::array<cd, 5> cc = {c[0], c[1], c[2], c[3], c[4]};
      double berr = qtest::vieta_backward_error<double>(cc, r);
      CHECK_LE(berr, 1e-10);

      // Conjugate symmetry check: sum of imaginary parts of all roots must be ~0
      double sum_im = r[0].imag() + r[1].imag() + r[2].imag() + r[3].imag();
      double max_mag = std::max({std::abs(r[0]), std::abs(r[1]), std::abs(r[2]), std::abs(r[3]), 1.0});
      CHECK_LE(std::abs(sum_im) / max_mag, 1e-12);

      if (has_exact) {
        double ferr = qtest::max_root_rel_error<double>(r, expected);
        // Allow relaxed bound for randomly colliding near-multiple roots
        CHECK_LE(ferr, 1e-4);
      }
    }
  }

  // Algebraic invariances: negation P(-x), scaling P(kx), reciprocal x^4 P(1/x)
  for (int t = 0; t < 50; ++t) {
    std::array<double, 5> c = {u(rng) + 1.5, u(rng), u(rng), u(rng), 1.0};  // d != 0
    auto r = solve_real_double(c);

    // Negation: P(-x) = x^4 - a x^3 + b x^2 - c x + d has roots -r_i
    std::array<double, 5> c_neg = {c[0], -c[1], c[2], -c[3], c[4]};
    auto r_neg = solve_real_double(c_neg);
    std::array<cd, 4> ex_neg = {-r[0], -r[1], -r[2], -r[3]};
    CHECK_LE(qtest::max_root_rel_error<double>(r_neg, ex_neg), 1e-11);

    // Scaling: roots of k^4 x^4 + k^3 a x^3 + ... + d = 0 are r_i / k
    double k = 7.0;
    std::array<double, 5> c_scl = {c[0], c[1] * k, c[2] * k * k, c[3] * k * k * k,
                                   c[4] * k * k * k * k};
    auto r_scl = solve_real_double(c_scl);
    std::array<cd, 4> ex_scl = {r[0] / k, r[1] / k, r[2] / k, r[3] / k};
    CHECK_LE(qtest::max_root_rel_error<double>(r_scl, ex_scl), 1e-11);

    // Reciprocal: d x^4 + c x^3 + b x^2 + a x + 1 = 0 has roots 1/r_i
    std::array<double, 5> c_rec = {c[4], c[3], c[2], c[1], c[0]};
    auto r_rec = solve_real_double(c_rec);
    std::array<cd, 4> ex_rec = {1.0 / r[0], 1.0 / r[1], 1.0 / r[2], 1.0 / r[3]};
    CHECK_LE(qtest::max_root_rel_error<double>(r_rec, ex_rec), 1e-11);
  }
}

// ============================================================================
// 10. O1 Tests: Stateless solve_monic, Lazy eval*poly(cmplx), and set_coeff Fast Paths
// ============================================================================
TEST_CASE("o1_solve_monic_stateless_and_overloads") {
  // Verify statelessness: Q holds P1(x) = (x-1)(x-2)(x-3)(x-4), while solve_monic
  // solves different quartics (Case 1, Case 2, Case 3, rescaling) without mutating Q.
  quartic<double> Q;
  pvector<double, 5> c1;
  c1 << 24.0, -50.0, 35.0, -10.0, 1.0;
  Q.set_coeff(c1);

  // Member solve_monic with raw cmplx[4] (Case 1: 4 real roots)
  {
    cd r_arr[4];
    Q.solve_monic(-10.0, 35.0, -50.0, 24.0, r_arr);
    pvector<cd, 4> rp;
    for (int i = 0; i < 4; ++i) rp[i] = r_arr[i];
    std::array<cd, 4> ex = {cd(1), cd(2), cd(3), cd(4)};
    CHECK_LE(qtest::max_root_rel_error<double>(rp, ex), 1e-14);
  }

  // Member solve_monic with pvector<cd, 4> (Case 2: 4 complex roots)
  {
    pvector<cd, 4> rp;
    Q.solve_monic(0.0, 6.0, 0.0, 25.0, rp);
    std::array<cd, 4> ex = {cd(-1, 2), cd(-1, -2), cd(1, 2), cd(1, -2)};
    CHECK_LE(qtest::max_root_rel_error<double>(rp, ex), 1e-14);
  }

  // Member solve_monic on Case 3 (d2 ~ 0, Table 1 Case 23) and Case 22 (rescaling)
  {
    cd r23[4];
    Q.solve_monic(1.0, 1.0, 3.0 / 8.0, 1e-3, r23);
    pvector<cd, 4> rp23;
    for (int i = 0; i < 4; ++i) rp23[i] = r23[i];
    std::array<cd, 4> ref23 = {
        cd(-0.25, 0.828350341238939),
        cd(-0.25, -0.828350341238939),
        cd(-0.4973141480600485, 0.0),
        cd(-0.00268585193995149, 0.0)
    };
    CHECK_LE(qtest::max_root_rel_error<double>(rp23, ref23), 1e-13);

    std::array<cld, 4> rs22 = {cld(1e154L), cld(1e152L), cld(10.0L), cld(1.0L)};
    auto c22 = qtest::coeffs_from_real_roots_ld<double>(rs22);
    pvector<cd, 4> rp22;
    Q.solve_monic(c22[3], c22[2], c22[1], c22[0], rp22);
    std::array<cd, 4> ex22 = {cd(1e154), cd(1e152), cd(10.0), cd(1.0)};
    CHECK(qtest::all_roots_finite<double>(rp22));
    CHECK_LE(qtest::max_root_rel_error<double>(rp22, ex22), 1e-14);
  }

  // Verify Q's internal state was NOT mutated by any solve_monic calls
  CHECK_EQ(QuarticTestAccess::get_is_cmplx(Q), 0);
  CHECK_EQ(QuarticTestAccess::get_coeff(Q, 0), 24.0);
  CHECK_EQ(QuarticTestAccess::get_cmon(Q, 0), 24.0);
  CHECK_NEAR(Q.evalpoly(1.0), 0.0, 1e-14);
  {
    pvector<cd, 4> r_orig;
    Q.find_roots(r_orig);
    std::array<cd, 4> ex = {cd(1), cd(2), cd(3), cd(4)};
    CHECK_LE(qtest::max_root_rel_error<double>(r_orig, ex), 1e-14);
  }

  // Free solve_monic overloads (raw array + pvector, float + double + long double)
  {
    cd r_free[4];
    solve_monic(-10.0, 35.0, -50.0, 24.0, r_free);
    pvector<cd, 4> rp;
    for (int i = 0; i < 4; ++i) rp[i] = r_free[i];
    std::array<cd, 4> ex = {cd(1), cd(2), cd(3), cd(4)};
    CHECK_LE(qtest::max_root_rel_error<double>(rp, ex), 1e-14);

    pvector<cd, 4> rp_free;
    solve_monic(0.0, 5.0, 0.0, 4.0, rp_free);
    std::array<cd, 4> ex_biq = {cd(0, 1), cd(0, -1), cd(0, 2), cd(0, -2)};
    CHECK_LE(qtest::max_root_rel_error<double>(rp_free, ex_biq), 1e-14);

    std::complex<float> rf_arr[4];
    solve_monic(-10.0f, 35.0f, -50.0f, 24.0f, rf_arr);
    pvector<std::complex<float>, 4> rfp;
    for (int i = 0; i < 4; ++i) rfp[i] = rf_arr[i];
    std::array<std::complex<float>, 4> exf = {1.0f, 2.0f, 3.0f, 4.0f};
    CHECK_LE(qtest::max_root_rel_error<float>(rfp, exf), 1e-5f);

    pvector<cld, -1> rld_dyn(4);
    solve_monic(-10.0L, 35.0L, -50.0L, 24.0L, rld_dyn);
    std::array<cld, 4> exld = {cld(1.0L), cld(2.0L), cld(3.0L), cld(4.0L)};
    CHECK_LE(qtest::max_root_rel_error<long double>(rld_dyn, exld), 1e-16L);

    // Dynamic quartic member solve_monic
    quartic<double, cd, true> Qdyn;
    pvector<cd, -1> rdyn(4);
    Qdyn.solve_monic(-10.0, 35.0, -50.0, 24.0, rdyn);
    CHECK_LE(qtest::max_root_rel_error<double>(rdyn, ex), 1e-14);
  }
}

TEST_CASE("o1_lazy_cmonc_eval_and_non_monic_extremes") {
  // Verify set_coeff(real) does NOT write cmonc, and eval*poly(cmplx) computes
  // accurately on demand from cmon even after a previous complex set_coeff.
  auto check_lazy = [](auto& Q, auto make_real_v, auto make_cmplx_v) {
    // 1. Populate cmonc with distinct sentinel complex coefficients
    auto vc = make_cmplx_v(cd(100.0, 7.0), cd(200.0, -3.0), cd(300.0, 5.0), cd(400.0, -9.0), cd(1.0, 0.0));
    Q.set_coeff(vc);
    CHECK_EQ(QuarticTestAccess::get_is_cmplx(Q), 1);
    CHECK_EQ(QuarticTestAccess::get_cmonc(Q, 0), cd(100.0, 7.0));
    CHECK_EQ(QuarticTestAccess::get_cmonc(Q, 3), cd(400.0, -9.0));

    // 2. Now set a real non-monic polynomial: 3 * (x^4 - 10x^3 + 35x^2 - 50x + 24)
    auto vr = make_real_v(72.0, -150.0, 105.0, -30.0, 3.0);
    Q.set_coeff(vr);
    CHECK_EQ(QuarticTestAccess::get_is_cmplx(Q), 0);

    // cmonc MUST remain untouched by set_coeff(real)
    CHECK_EQ(QuarticTestAccess::get_cmonc(Q, 0), cd(100.0, 7.0));
    CHECK_EQ(QuarticTestAccess::get_cmonc(Q, 3), cd(400.0, -9.0));

    // eval*poly(cmplx) MUST use cmon and evaluate the real polynomial at z = i
    // P_monic(i)   = 1 - 10i^3 + 35i^2 - 50i + 24 = (1 - 35 + 24) + (10 - 50)i = -10 - 40i
    // P'_monic(i)  = 4i^3 - 30i^2 + 70i - 50 = (30 - 50) + (70 - 4)i = -20 + 66i
    // P''_monic(i) = 12i^2 - 60i + 70 = 58 - 60i
    CHECK_NEAR(Q.evalpoly(cd(0.0, 1.0)), cd(-10.0, -40.0), 1e-13);
    CHECK_NEAR(Q.evaldpoly(cd(0.0, 1.0)), cd(-20.0, 66.0), 1e-13);
    CHECK_NEAR(Q.evalddpoly(cd(0.0, 1.0)), cd(58.0, -60.0), 1e-13);

    // Also evaluate at a root (2 + 0i) -> P(2) = 0
    CHECK_NEAR(Q.evalpoly(cd(2.0, 0.0)), cd(0.0, 0.0), 1e-13);

    // 3. Switch back to complex and verify eval*poly(cmplx) uses cmonc again
    auto vc2 = make_cmplx_v(cd(2.0, 4.0), cd(0.0, 0.0), cd(0.0, 0.0), cd(0.0, 0.0), cd(2.0, 0.0));
    Q.set_coeff(vc2);
    CHECK_EQ(QuarticTestAccess::get_is_cmplx(Q), 1);
    // Monic is x^4 + (1 + 2i): at z = 0, P(0) = 1 + 2i, P'(1) = 4, P''(1) = 12
    CHECK_NEAR(Q.evalpoly(cd(0.0, 0.0)), cd(1.0, 2.0), 1e-14);
    CHECK_NEAR(Q.evaldpoly(cd(1.0, 0.0)), cd(4.0, 0.0), 1e-14);
    CHECK_NEAR(Q.evalddpoly(cd(1.0, 0.0)), cd(12.0, 0.0), 1e-14);
  };

  quartic<double, cd, false> Qsta;
  check_lazy(
      Qsta,
      [](double c0, double c1, double c2, double c3, double c4) {
        pvector<double, 5> v;
        v << c0, c1, c2, c3, c4;
        return v;
      },
      [](cd c0, cd c1, cd c2, cd c3, cd c4) {
        pvector<cd, 5> v;
        v << c0, c1, c2, c3, c4;
        return v;
      });

  quartic<double, cd, true> Qdyn;
  check_lazy(
      Qdyn,
      [](double c0, double c1, double c2, double c3, double c4) {
        pvector<double, -1> v(5);
        v << c0, c1, c2, c3, c4;
        return v;
      },
      [](cd c0, cd c1, cd c2, cd c3, cd c4) {
        pvector<cd, -1> v(5);
        v << c0, c1, c2, c3, c4;
        return v;
      });

  // Extreme non-monic leading coefficients (including subnormal where 1/c4 overflows to inf)
  for (double lead : {1e-310, 1e305, -3.7}) {
    std::array<double, 5> c = {24.0 * lead, -50.0 * lead, 35.0 * lead, -10.0 * lead, lead};
    auto r = solve_real_double(c);
    std::array<cd, 4> ex = {cd(1), cd(2), cd(3), cd(4)};
    CHECK(qtest::all_roots_finite<double>(r));
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex), 1e-12);
  }
}

// ============================================================================
// 11. O6a Tests: Exact d == 0 Cubic Deflation Fast Path
// ============================================================================
TEST_CASE("o6a_exact_d0_cubic_deflation") {
  auto has_exact_zero = [](const pvector<cd, 4>& r) {
    for (int i = 0; i < 4; ++i) {
      if (r.v[i] == cd(0.0, 0.0)) return true;
    }
    return false;
  };

  struct D0Spec {
    const char* label;
    std::array<cld, 4> roots;
    double tol;
    bool check_vieta;
  };

  std::vector<D0Spec> specs = {
      {"quadruple_zero",       {cld(0), cld(0), cld(0), cld(0)}, 1e-15, true},
      {"triple_zero",          {cld(0), cld(0), cld(0), cld(5.0L)}, 1e-15, true},
      {"double_zero_real",     {cld(0), cld(0), cld(1.0L), cld(2.0L)}, 1e-15, true},
      {"double_zero_cmplx",    {cld(0), cld(0), cld(-1.0L, 2.0L), cld(-1.0L, -2.0L)}, 1e-15, true},
      {"single_zero_distinct", {cld(0), cld(1.0L), cld(2.0L), cld(-3.0L)}, 1e-14, true},
      {"single_zero_spread",   {cld(0), cld(1e9L), cld(1e3L), cld(1.0L)}, 1e-14, true},
      {"single_zero_sym_big",  {cld(0), cld(-1e9L), cld(1e9L), cld(1.0L)}, 1e-14, true},
      {"single_zero_small_2big",{cld(0), cld(1.0L), cld(1e9L), cld(2e9L)}, 1e-13, true},
      {"single_zero_clustered",{cld(0), cld(2.003L), cld(2.002L), cld(2.001L)}, 1e-8, true},
      {"single_zero_triple",   {cld(0), cld(1000.0L), cld(1000.0L), cld(1000.0L)}, 1e-14, true},
      {"single_zero_dbl_tiny", {cld(0), cld(1000.0L), cld(1000.0L), cld(1e-15L)}, 1e-13, true},
      {"single_zero_dbl_big",  {cld(0), cld(1e14L), cld(1e7L), cld(1e7L)}, 1e-7, true},
      {"single_zero_pure_cub", {cld(0), cld(-2.0L), cld(1.0L, std::sqrt(3.0L)), cld(1.0L, -std::sqrt(3.0L))}, 1e-14, true},
      {"single_zero_big_r_cmplx",{cld(0), cld(1e7L), cld(1.0L, 2.0L), cld(1.0L, -2.0L)}, 1e-14, true},
      {"single_zero_sml_r_cmplx",{cld(0), cld(1e-6L), cld(1e6L, 1e5L), cld(1e6L, -1e5L)}, 1e-13, true},
      {"single_zero_huge_rescale",{cld(0), cld(1e154L), cld(1e152L), cld(10.0L)}, 1e-13, false},
      {"single_zero_huge_tiny_dbl",{cld(0), cld(1e154L), cld(1e-10L), cld(1e-10L)}, 1e-7, false},
  };

  for (const auto& sp : specs) {
    auto coeff = qtest::coeffs_from_real_roots_ld<double>(sp.roots);
    coeff[0] = 0.0;  // ensure exact d == 0
    auto r = solve_real_double(coeff);
    CHECK(qtest::all_roots_finite<double>(r));
    CHECK(has_exact_zero(r));
    std::array<cd, 4> ex;
    for (int i = 0; i < 4; ++i) {
      ex[i] = cd(static_cast<double>(sp.roots[i].real()), static_cast<double>(sp.roots[i].imag()));
    }
    double err = qtest::max_root_rel_error<double>(r, ex);
    if (err > sp.tol) {
      std::cerr << "  O6a case " << sp.label << " max rel err = " << err << " > tol " << sp.tol << "\n";
    }
    CHECK_LE(err, sp.tol);
    if (sp.check_vieta) {
      std::array<cd, 5> cc = {coeff[0], coeff[1], coeff[2], coeff[3], coeff[4]};
      CHECK_LE(qtest::vieta_backward_error<double>(cc, r), 1e-12);
    }
  }

  // Overflow/underflow edge cases directly in cubic & quadratic deflation
  {
    // x(x^3 + 1e307) = 0 (ac > maxf2)
    pvector<cd, 4> r;
    solve_monic(0.0, 0.0, 1e307, 0.0, r);
    CHECK(qtest::all_roots_finite<double>(r));
    CHECK(has_exact_zero(r));
    double cr = std::cbrt(1e307);
    std::array<cd, 4> ex = {cd(0), cd(-cr), cd(0.5 * cr, 0.5 * std::sqrt(3.0) * cr),
                            cd(0.5 * cr, -0.5 * std::sqrt(3.0) * cr)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex), 1e-13);

    // x(x^3 + 1e-300) = 0 (underflow scaling: aa < minf3 && ab < minf2 && ac < minf2)
    solve_monic(0.0, 0.0, 1e-300, 0.0, r);
    CHECK(qtest::all_roots_finite<double>(r));
    CHECK(has_exact_zero(r));
    double cr_s = 1e-100;
    std::array<cd, 4> ex_s = {cd(0), cd(-cr_s), cd(0.5 * cr_s, 0.5 * std::sqrt(3.0) * cr_s),
                              cd(0.5 * cr_s, -0.5 * std::sqrt(3.0) * cr_s)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex_s), 1e-13);

    // x^2(x^2 + 1e200*x + 1.0) = 0 (quadratic overflow safe, real)
    solve_monic(1e200, 1.0, 0.0, 0.0, r);
    CHECK(qtest::all_roots_finite<double>(r));
    std::array<cd, 4> ex_q1 = {cd(0), cd(0), cd(-1e200), cd(-1e-200)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex_q1), 1e-14);

    // x^2(x^2 + 1e307) = 0 (quadratic overflow safe, complex)
    solve_monic(0.0, 1e307, 0.0, 0.0, r);
    CHECK(qtest::all_roots_finite<double>(r));
    double sq = std::sqrt(1e307);
    std::array<cd, 4> ex_q2 = {cd(0), cd(0), cd(0, sq), cd(0, -sq)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex_q2), 1e-14);

    // x^2(x^2 - 1e-200*x - 1e-200) = 0 (quadratic underflow safe, real)
    solve_monic(-1e-200, -1e-200, 0.0, 0.0, r);
    CHECK(qtest::all_roots_finite<double>(r));
    std::array<cd, 4> ex_q3 = {cd(0), cd(0), cd(1e-100), cd(-1e-100)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex_q3), 1e-14);

    // x^2(x^2 + 1e-300) = 0 (quadratic underflow safe, complex)
    solve_monic(0.0, 1e-300, 0.0, 0.0, r);
    CHECK(qtest::all_roots_finite<double>(r));
    std::array<cd, 4> ex_q4 = {cd(0), cd(0), cd(0, 1e-150), cd(0, -1e-150)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex_q4), 1e-14);

    // Extreme underflow of cs after rescaling: x(x - 1e153)^2(x - 1e-200) = 0
    // a = -2e153, b = 1e306, c = -1e106
    solve_monic(-2e153, 1e306, -1e106, 0.0, r);
    CHECK(qtest::all_roots_finite<double>(r));
    CHECK(has_exact_zero(r));
    std::array<cd, 4> ex_u = {cd(0), cd(1e-200), cd(1e153), cd(1e153)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex_u), 1e-13);

    // Non-monic d == 0 with negative/huge/tiny leading coefficient
    for (double lead : {-5.0, 1e-100, 1e100}) {
      std::array<double, 5> cn = {0.0, 6.0 * lead, -7.0 * lead, 0.0, lead};
      auto rn = solve_real_double(cn);
      CHECK(has_exact_zero(rn));
      std::array<cd, 4> exn = {cd(0), cd(1), cd(2), cd(-3)};
      CHECK_LE(qtest::max_root_rel_error<double>(rn, exn), 1e-14);
    }

    // float & long double precision
    pvector<std::complex<float>, 4> rf;
    solve_monic(0.0f, -7.0f, 6.0f, 0.0f, rf);
    std::array<std::complex<float>, 4> exf = {0.0f, 1.0f, 2.0f, -3.0f};
    CHECK_LE(qtest::max_root_rel_error<float>(rf, exf), 1e-6f);

    pvector<cld, 4> rld;
    solve_monic(0.0L, -7.0L, 6.0L, 0.0L, rld);
    std::array<cld, 4> exld = {cld(0.0L), cld(1.0L), cld(2.0L), cld(-3.0L)};
    CHECK_LE(qtest::max_root_rel_error<long double>(rld, exld), 1e-16L);
  }

  // Randomized d == 0 stress test
  {
    std::mt19937_64 rng(60601ULL);
    std::uniform_real_distribution<double> u(-5.0, 5.0);
    for (int t = 0; t < 100; ++t) {
      double a = u(rng), b = u(rng), c = u(rng);
      pvector<cd, 4> r;
      solve_monic(a, b, c, 0.0, r);
      CHECK(qtest::all_roots_finite<double>(r));
      CHECK(has_exact_zero(r));
      std::array<cd, 5> cc = {0.0, c, b, a, 1.0};
      CHECK_LE(qtest::vieta_backward_error<double>(cc, r), 1e-12);
    }
  }
}

// ============================================================================
// 12. O6b Tests: Biquadratic Fast Path (a == 0 && c == 0) & Non-Biquadratic Case 3
// ============================================================================
TEST_CASE("o6b_biquadratic_fast_path_and_case3_coverage") {
  // Exact & near-degenerate biquadratics across all discriminant/sign combinations
  {
    pvector<cd, 4> r;

    // x^4 + 6x^2 + 25 = 0 (b > 0, diskr < 0)
    solve_monic(0.0, 6.0, 0.0, 25.0, r);
    std::array<cd, 4> ex1 = {cd(1, 2), cd(1, -2), cd(-1, 2), cd(-1, -2)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex1), 1e-15);

    // x^4 - 6x^2 + 25 = 0 (b < 0, diskr < 0)
    solve_monic(0.0, -6.0, 0.0, 25.0, r);
    std::array<cd, 4> ex2 = {cd(2, 1), cd(2, -1), cd(-2, 1), cd(-2, -1)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex2), 1e-15);

    // x^4 + 1 = 0 (b == 0, d > 0)
    solve_monic(0.0, 0.0, 0.0, 1.0, r);
    double s2 = std::sqrt(0.5);
    std::array<cd, 4> ex3 = {cd(s2, s2), cd(s2, -s2), cd(-s2, s2), cd(-s2, -s2)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex3), 1e-15);

    // x^4 - 16 = 0 (b == 0, d < 0)
    solve_monic(0.0, 0.0, 0.0, -16.0, r);
    std::array<cd, 4> ex4 = {cd(2, 0), cd(-2, 0), cd(0, 2), cd(0, -2)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex4), 1e-15);

    // (x^2 - 1)(x^2 - 4) = x^4 - 5x^2 + 4 (4 real roots)
    solve_monic(0.0, -5.0, 0.0, 4.0, r);
    std::array<cd, 4> ex5 = {cd(2, 0), cd(-2, 0), cd(1, 0), cd(-1, 0)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex5), 1e-15);

    // (x^2 - 1)^2 = x^4 - 2x^2 + 1 (two double real roots)
    solve_monic(0.0, -2.0, 0.0, 1.0, r);
    std::array<cd, 4> ex6 = {cd(1, 0), cd(-1, 0), cd(1, 0), cd(-1, 0)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex6), 1e-15);

    // (x^2 + 1)^2 = x^4 + 2x^2 + 1 (two double imaginary roots)
    solve_monic(0.0, 2.0, 0.0, 1.0, r);
    std::array<cd, 4> ex7 = {cd(0, 1), cd(0, -1), cd(0, 1), cd(0, -1)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex7), 1e-15);

    // (x^2 - 9)(x^2 + 4) = x^4 - 5x^2 - 36 (2 real + 2 purely imaginary)
    solve_monic(0.0, -5.0, 0.0, -36.0, r);
    std::array<cd, 4> ex8 = {cd(3, 0), cd(-3, 0), cd(0, 2), cd(0, -2)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex8), 1e-15);

    // Near-double complex biquadratics (test cancellation-free u, v for both b > 0 and b < 0)
    solve_monic(0.0, 2.0, 0.0, 1.0 + 1e-14, r);
    CHECK(qtest::all_roots_finite<double>(r));
    std::array<cd, 5> cnd1 = {1.0 + 1e-14, 0.0, 2.0, 0.0, 1.0};
    CHECK_LE(qtest::vieta_backward_error<double>(cnd1, r), 1e-14);

    solve_monic(0.0, -2.0, 0.0, 1.0 + 1e-14, r);
    CHECK(qtest::all_roots_finite<double>(r));
    std::array<cd, 5> cnd2 = {1.0 + 1e-14, 0.0, -2.0, 0.0, 1.0};
    CHECK_LE(qtest::vieta_backward_error<double>(cnd2, r), 1e-14);

    // Overflow rescaling in biquadratic: huge real, huge imag, huge complex (b>0 and b<0)
    solve_monic(0.0, -1e300, 0.0, 1.0, r);
    CHECK(qtest::all_roots_finite<double>(r));
    std::array<cd, 4> exh1 = {cd(1e150), cd(-1e150), cd(1e-150), cd(-1e-150)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, exh1), 1e-14);

    solve_monic(0.0, 1e300, 0.0, 1.0, r);
    CHECK(qtest::all_roots_finite<double>(r));
    std::array<cd, 4> exh2 = {cd(0, 1e150), cd(0, -1e150), cd(0, 1e-150), cd(0, -1e-150)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, exh2), 1e-14);

    solve_monic(0.0, 6e150, 0.0, 25e300, r);
    CHECK(qtest::all_roots_finite<double>(r));
    std::array<cd, 4> exh3 = {cd(1e75, 2e75), cd(1e75, -2e75), cd(-1e75, 2e75), cd(-1e75, -2e75)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, exh3), 1e-14);

    solve_monic(0.0, -6e150, 0.0, 25e300, r);
    CHECK(qtest::all_roots_finite<double>(r));
    std::array<cd, 4> exh4 = {cd(2e75, 1e75), cd(2e75, -1e75), cd(-2e75, 1e75), cd(-2e75, -1e75)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, exh4), 1e-14);

    // Underflow rescaling in biquadratic: normal tiny b, d (< minf2 = 1.49e-153)
    solve_monic(0.0, -5e-154, 0.0, 4e-308, r);
    CHECK(qtest::all_roots_finite<double>(r));
    std::array<cd, 4> ext1 = {cd(2e-77), cd(-2e-77), cd(1e-77), cd(-1e-77)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ext1), 1e-14);

    solve_monic(0.0, 6e-154, 0.0, 25e-308, r);
    CHECK(qtest::all_roots_finite<double>(r));
    std::array<cd, 4> ext2 = {cd(1e-77, 2e-77), cd(1e-77, -2e-77), cd(-1e-77, 2e-77), cd(-1e-77, -2e-77)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ext2), 1e-14);

    // Subnormal d (~13-bit input mantissa precision) still stays finite and accurate to input precision
    solve_monic(0.0, -5e-160, 0.0, 4e-320, r);
    CHECK(qtest::all_roots_finite<double>(r));
    std::array<cd, 4> ext_sub = {cd(2e-80), cd(-2e-80), cd(1e-80), cd(-1e-80)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ext_sub), 1e-4);

    // Extreme underflow of y2 = d / y1 -> 0: b = -1e300, d = 1e-100
    solve_monic(0.0, -1e300, 0.0, 1e-100, r);
    CHECK(qtest::all_roots_finite<double>(r));
    std::array<cd, 4> ex_y2z = {cd(1e150), cd(-1e150), cd(0.0), cd(0.0)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex_y2z), 1e-14);

    // float & long double precision
    pvector<std::complex<float>, 4> rf;
    solve_monic(0.0f, 6.0f, 0.0f, 25.0f, rf);
    std::array<std::complex<float>, 4> exf = {
        std::complex<float>(1, 2), std::complex<float>(1, -2),
        std::complex<float>(-1, 2), std::complex<float>(-1, -2)
    };
    CHECK_LE(qtest::max_root_rel_error<float>(rf, exf), 1e-6f);

    pvector<cld, 4> rld;
    solve_monic(0.0L, 6.0L, 0.0L, 25.0L, rld);
    std::array<cld, 4> exld = {cld(1, 2), cld(1, -2), cld(-1, 2), cld(-1, -2)};
    CHECK_LE(qtest::max_root_rel_error<long double>(rld, exld), 1e-16L);
  }

  // Non-biquadratic Case 3 (d2 == 0, d3 > 0): (x^2 + 2x + 2)^2 + 1 = x^4 + 4x^3 + 8x^2 + 8x + 5
  {
    std::array<double, 5> c = {5.0, 8.0, 8.0, 4.0, 1.0};
    auto r = solve_real_double(c, true);
    CHECK(qtest::all_roots_finite<double>(r));
    std::array<cd, 5> cc = {5.0, 8.0, 8.0, 4.0, 1.0};
    CHECK_LE(qtest::vieta_backward_error<double>(cc, r), 1e-14);
  }
}

// ============================================================================
// 13. O6c Tests: Real-Roots-Only API (find_real_roots & solve_monic_real)
// ============================================================================
TEST_CASE("o6c_find_real_roots_and_solve_monic_real") {
  auto check_real_set = [](const double* got, int n, std::vector<double> expected, double tol) {
    CHECK_EQ(n, static_cast<int>(expected.size()));
    if (n != static_cast<int>(expected.size())) return;
    std::vector<double> g(got, got + n);
    std::sort(g.begin(), g.end());
    std::sort(expected.begin(), expected.end());
    for (int i = 0; i < n; ++i) {
      CHECK(std::isfinite(g[i]));
      double denom = std::abs(expected[i]);
      double err = (denom == 0.0) ? std::abs(g[i] - expected[i]) : std::abs(g[i] - expected[i]) / denom;
      CHECK_LE(err, tol);
    }
  };

  double rr[4];

  // 1. O6a (d == 0) via solve_monic_real: 4 real, 2 real, quadruple zero, overflow/underflow
  {
    int n = solve_monic_real(0.0, 0.0, 0.0, 0.0, rr);
    check_real_set(rr, n, {0.0, 0.0, 0.0, 0.0}, 1e-15);

    n = solve_monic_real(0.0, -7.0, 6.0, 0.0, rr);
    check_real_set(rr, n, {-3.0, 0.0, 1.0, 2.0}, 1e-14);

    n = solve_monic_real(0.0, 0.0, 8.0, 0.0, rr);  // x(x^3 + 8) -> 0, -2
    check_real_set(rr, n, {-2.0, 0.0}, 1e-14);

    n = solve_monic_real(-3.0, 2.0, 0.0, 0.0, rr);  // x^2(x-1)(x-2)
    check_real_set(rr, n, {0.0, 0.0, 1.0, 2.0}, 1e-15);

    n = solve_monic_real(0.0, 4.0, 0.0, 0.0, rr);  // x^2(x^2 + 4) -> 0, 0
    check_real_set(rr, n, {0.0, 0.0}, 1e-15);

    // Overflow & underflow in d == 0 real quadratic
    n = solve_monic_real(1e200, 1.0, 0.0, 0.0, rr);
    check_real_set(rr, n, {-1e200, -1e-200, 0.0, 0.0}, 1e-14);

    n = solve_monic_real(0.0, 1e307, 0.0, 0.0, rr);
    check_real_set(rr, n, {0.0, 0.0}, 1e-14);

    n = solve_monic_real(-1e-200, -1e-200, 0.0, 0.0, rr);
    check_real_set(rr, n, {-1e-100, 0.0, 0.0, 1e-100}, 1e-14);
  }

  // 2. O6b (biquadratic) via solve_monic_real: 0, 2, 4 real + overflow/underflow
  {
    CHECK_EQ(solve_monic_real(0.0, 6.0, 0.0, 25.0, rr), 0);   // diskr < 0
    CHECK_EQ(solve_monic_real(0.0, 2.0, 0.0, 1.0, rr), 0);    // (x^2 + 1)^2
    CHECK_EQ(solve_monic_real(0.0, 5.0, 0.0, 4.0, rr), 0);    // (x^2+1)(x^2+4)
    CHECK_EQ(solve_monic_real(0.0, 6e150, 0.0, 25e300, rr), 0);

    int n = solve_monic_real(0.0, -5.0, 0.0, -36.0, rr);  // (x^2 - 9)(x^2 + 4)
    check_real_set(rr, n, {-3.0, 3.0}, 1e-15);

    n = solve_monic_real(0.0, 0.0, 0.0, -16.0, rr);
    check_real_set(rr, n, {-2.0, 2.0}, 1e-15);

    n = solve_monic_real(0.0, -5.0, 0.0, 4.0, rr);
    check_real_set(rr, n, {-2.0, -1.0, 1.0, 2.0}, 1e-15);

    n = solve_monic_real(0.0, -1e300, 0.0, 1.0, rr);
    check_real_set(rr, n, {-1e150, -1e-150, 1e-150, 1e150}, 1e-14);

    n = solve_monic_real(0.0, -5e-154, 0.0, 4e-308, rr);
    check_real_set(rr, n, {-2e-77, -1e-77, 1e-77, 2e-77}, 1e-14);

    n = solve_monic_real(0.0, -1e300, 0.0, 1e-100, rr);
    check_real_set(rr, n, {-1e150, 0.0, 0.0, 1e150}, 1e-14);
  }

  // 3. General quartics: Case 1 (4R, 2R+2C, 0R), Case 2 (0R & double real root), Case 3 (d3 <= 0 & d3 > 0)
  {
    // Case 1: 4 real roots (1, 2, 3, 4)
    int n = solve_monic_real(-10.0, 35.0, -50.0, 24.0, rr);
    check_real_set(rr, n, {1.0, 2.0, 3.0, 4.0}, 1e-14);

    // Case 1: 2 real + 2 complex: (x-1)(x+2)(x^2 - 6x + 25) = (x^2 + x - 2)(x^2 - 6x + 25)
    std::array<cld, 4> rs2r = {cld(1.0L), cld(-2.0L), cld(3.0L, 4.0L), cld(3.0L, -4.0L)};
    auto c2r = qtest::coeffs_from_real_roots_ld<double>(rs2r);
    n = solve_monic_real(c2r[3], c2r[2], c2r[1], c2r[0], rr);
    check_real_set(rr, n, {-2.0, 1.0}, 1e-14);

    // Case 1: 0 real roots (well-separated complex conjugate pairs -> Case 1 with both diskr < 0)
    std::array<cld, 4> rs0r_c1 = {cld(10.0L, 1.0L), cld(10.0L, -1.0L),
                                  cld(-10.0L, 2.0L), cld(-10.0L, -2.0L)};
    auto c0r_c1 = qtest::coeffs_from_real_roots_ld<double>(rs0r_c1);
    CHECK_EQ(solve_monic_real(c0r_c1[3], c0r_c1[2], c0r_c1[1], c0r_c1[0], rr), 0);

    // Case 2 (d2 > 0, early exit with 0 real roots): shifted x^4 + 6x^2 + 25 and asymmetric 4C
    std::array<cld, 4> rs0r_c2 = {cld(-0.05L, 1.0L), cld(-0.05L, -1.0L),
                                  cld(0.05L, 1.005L), cld(0.05L, -1.005L)};
    auto c0r_c2 = qtest::coeffs_from_real_roots_ld<double>(rs0r_c2);
    CHECK_EQ(solve_monic_real(c0r_c2[3], c0r_c2[2], c0r_c2[1], c0r_c2[0], rr), 0);

    // Case 3: d2 == 0, d3 <= 0 -> 4 real: (x^2 + 2x - 3)(x^2 + 2x - 8)
    std::array<cld, 4> rsc3 = {cld(1.0L), cld(-3.0L), cld(2.0L), cld(-4.0L)};
    auto cc3 = qtest::coeffs_from_real_roots_ld<double>(rsc3);
    n = solve_monic_real(cc3[3], cc3[2], cc3[1], cc3[0], rr);
    check_real_set(rr, n, {-4.0, -3.0, 1.0, 2.0}, 1e-14);

    // Case 3: Table 1 Case 23 (d2 ~ 0, 2 real + 2 complex)
    n = solve_monic_real(1.0, 1.0, 3.0 / 8.0, 1e-3, rr);
    check_real_set(rr, n, {-0.4973141480600485, -0.00268585193995149}, 1e-13);

    // Case 3: d2 == 0, d3 > 0 (non-biquadratic): (x^2 + 2x + 2)^2 + 1 = x^4 + 4x^3 + 8x^2 + 8x + 5
    {
      quartic<double> Qc3;
      Qc3.set_check_always_d20(true);
      CHECK_EQ(Qc3.solve_monic_real(4.0, 8.0, 8.0, 5.0, rr), 0);
    }

    // Multiple real roots (double real + complex conjugate, and quadruple real)
    // (x - 3)^2 * (x^2 + 2x + 5) = x^4 - 4x^3 + 2x^2 - 12x + 45
    n = solve_monic_real(-4.0, 2.0, -12.0, 45.0, rr);
    check_real_set(rr, n, {3.0, 3.0}, 1e-7);

    // (x - 3)^2 * ((x - 3)^2 + 4) = x^4 - 12x^3 + 58x^2 - 132x + 117
    n = solve_monic_real(-12.0, 58.0, -132.0, 117.0, rr);
    check_real_set(rr, n, {3.0, 3.0}, 1e-7);

    // Table 1 Case 14: (x - 1000)^4
    std::array<cld, 4> rs14 = {cld(1000.0L), cld(1000.0L), cld(1000.0L), cld(1000.0L)};
    auto c14 = qtest::coeffs_from_real_roots_ld<double>(rs14);
    n = solve_monic_real(c14[3], c14[2], c14[1], c14[0], rr);
    check_real_set(rr, n, {1000.0, 1000.0, 1000.0, 1000.0}, 1e-12);

    // Table 1 Case 22 (rescaling in solve_monic_real)
    std::array<cld, 4> rs22 = {cld(1e154L), cld(1e152L), cld(10.0L), cld(1.0L)};
    auto c22 = qtest::coeffs_from_real_roots_ld<double>(rs22);
    n = solve_monic_real(c22[3], c22[2], c22[1], c22[0], rr);
    check_real_set(rr, n, {1.0, 10.0, 1e152, 1e154}, 1e-14);
  }

  // 4. White-box Case 2 double real root check (P(x) = (x^2 + l1*x + l3)^2 + d2*(x + l2)^2)
  {
    quartic<double> Q;
    // Exact double real root at x = -l2 = 3: (x^2 - 2x - 3)^2 + 4*(x - 3)^2 -> l1=-2, l2=-3, l3=-3
    int n = QuarticTestAccess::check_case2_double_real_root(Q, -2.0, -3.0, -3.0, 1.0, rr);
    check_real_set(rr, n, {3.0, 3.0}, 1e-15);

    // With rfact scaling
    n = QuarticTestAccess::check_case2_double_real_root(Q, -2.0, -3.0, -3.0, 10.0, rr);
    check_real_set(rr, n, {30.0, 30.0}, 1e-15);

    // Non-root (l2^2 - l1*l2 + l3 = 0.1 != 0)
    n = QuarticTestAccess::check_case2_double_real_root(Q, -2.0, -3.0, -2.9, 1.0, rr);
    CHECK_EQ(n, 0);
  }

  // 5. Member find_real_roots (non-monic, pvector, dynamic, float, long double, degenerate/complex)
  {
    quartic<double> Q;
    pvector<double, 5> cpv;
    // -3 * (x-1)(x-2)(x-3)(x-4)
    cpv << -72.0, 150.0, -105.0, 30.0, -3.0;
    Q.set_coeff(cpv);
    int n = Q.find_real_roots(rr);
    check_real_set(rr, n, {1.0, 2.0, 3.0, 4.0}, 1e-14);

    pvector<double, 4> rpv;
    n = Q.find_real_roots(rpv);
    check_real_set(&rpv[0], n, {1.0, 2.0, 3.0, 4.0}, 1e-14);

    n = solve_monic_real(-10.0, 35.0, -50.0, 24.0, rpv);
    check_real_set(&rpv[0], n, {1.0, 2.0, 3.0, 4.0}, 1e-14);

    // Degenerate c4 == 0 and complex polynomial error guards
    cpv << 1.0, 2.0, 3.0, 4.0, 0.0;
    Q.set_coeff(cpv);
    std::streambuf* old = std::cout.rdbuf();
    std::ostringstream sink;
    std::cout.rdbuf(sink.rdbuf());
    CHECK_EQ(Q.find_real_roots(rr), 0);
    pvector<cd, 5> cc;
    cc << cd(1, 1), cd(0), cd(0), cd(0), cd(1);
    Q.set_coeff(cc);
    CHECK_EQ(Q.find_real_roots(rr), 0);
    std::cout.rdbuf(old);
    CHECK(sink.str().find("not a quartic") != std::string::npos);
    CHECK(sink.str().find("complex") != std::string::npos);

    // Dynamic quartic<double, cd, true>
    quartic<double, cd, true> Qdyn;
    pvector<double, -1> cdyn(5);
    cdyn << 24.0, -50.0, 35.0, -10.0, 1.0;
    Qdyn.set_coeff(cdyn);
    pvector<double, -1> rdyn(4);
    n = Qdyn.find_real_roots(rdyn);
    check_real_set(&rdyn[0], n, {1.0, 2.0, 3.0, 4.0}, 1e-14);

    // float & long double
    float rrf[4];
    int nf = solve_monic_real(-10.0f, 35.0f, -50.0f, 24.0f, rrf);
    CHECK_EQ(nf, 4);
    if (nf == 4) {
      std::vector<float> vf(rrf, rrf + 4);
      std::sort(vf.begin(), vf.end());
      CHECK_NEAR(vf[0], 1.0f, 1e-5f);
      CHECK_NEAR(vf[3], 4.0f, 1e-5f);
    }

    long double rrld[4];
    int nld = solve_monic_real(-10.0L, 35.0L, -50.0L, 24.0L, rrld);
    CHECK_EQ(nld, 4);
    if (nld == 4) {
      std::vector<long double> vld(rrld, rrld + 4);
      std::sort(vld.begin(), vld.end());
      CHECK_NEAR(vld[0], 1.0L, 1e-14L);
      CHECK_NEAR(vld[3], 4.0L, 1e-14L);
    }
  }

  // 6. Randomized cross-validation: solve_monic_real must match solve_monic's real roots across Samples A-F
  {
    std::mt19937_64 rng(60603ULL);
    std::uniform_real_distribution<double> u(-0.5, 0.5);
    for (int sample = 0; sample < 6; ++sample) {
      for (int t = 0; t < 80; ++t) {
        std::array<double, 5> c;
        if (sample == 0) {
          std::array<cld, 4> rs = {cld(u(rng)), cld(u(rng)), cld(u(rng)), cld(u(rng))};
          c = qtest::coeffs_from_real_roots_ld<double>(rs);
        } else if (sample == 1) {
          double x = u(rng), y = u(rng);
          std::array<cld, 4> rs = {cld(u(rng)), cld(u(rng)), cld(x, y), cld(x, -y)};
          c = qtest::coeffs_from_real_roots_ld<double>(rs);
        } else if (sample == 2) {
          double x1 = u(rng), y1 = u(rng), x2 = u(rng), y2 = u(rng);
          std::array<cld, 4> rs = {cld(x1, y1), cld(x1, -y1), cld(x2, y2), cld(x2, -y2)};
          c = qtest::coeffs_from_real_roots_ld<double>(rs);
        } else if (sample == 3) {
          double x = u(rng) * 1e6, y = u(rng) * 1e6;
          std::array<cld, 4> rs = {cld(u(rng)), cld(u(rng)), cld(x, y), cld(x, -y)};
          c = qtest::coeffs_from_real_roots_ld<double>(rs);
        } else if (sample == 4) {
          double x1 = u(rng) * 1e6, y1 = u(rng) * 1e6;
          double x2 = u(rng) * 1e6, y2 = u(rng) * 1e6;
          std::array<cld, 4> rs = {cld(x1, y1), cld(x1, -y1), cld(x2, y2), cld(x2, -y2)};
          c = qtest::coeffs_from_real_roots_ld<double>(rs);
        } else {
          c = {u(rng), u(rng), u(rng), u(rng), 1.0};
        }

        cd r_all[4];
        solve_monic(c[3], c[2], c[1], c[0], r_all);
        std::vector<double> expected_real;
        for (int i = 0; i < 4; ++i) {
          if (r_all[i].imag() == 0.0) expected_real.push_back(r_all[i].real());
        }

        double r_only[4];
        int nreal = solve_monic_real(c[3], c[2], c[1], c[0], r_only);
        check_real_set(r_only, nreal, expected_real, 1e-13);
      }
    }
  }
}

// ============================================================================
// 14. Targeted Coverage: Case 2 d2~0 Complex Factors, Dynamic Extreme c4,
//     and Depressed Cubic handle_inf / NR Edge Branches
// ============================================================================
TEST_CASE("real_coverage_edge_branches") {
  // 1. Dynamic quartic_base_dynamic::set_coeff extreme c4 overflow/underflow fallback
  {
    quartic<double, cd, true> Qdyn;
    pvector<double, -1> c_tiny(5), c_huge(5);
    pvector<cd, -1> r(4);
    // Tiny leading coeff: 1/c4 == inf -> direct division fallback
    const double s_tiny = 1e-315;
    c_tiny << 24.0 * s_tiny, -50.0 * s_tiny, 35.0 * s_tiny, -10.0 * s_tiny, s_tiny;
    Qdyn.set_coeff(c_tiny);
    Qdyn.find_roots(r);
    CHECK(qtest::all_roots_finite<double>(r));
    CHECK_LE(qtest::max_root_rel_error<double>(r, {cd(1.0), cd(2.0), cd(3.0), cd(4.0)}), 1e-12);

    // Huge leading coeff: 1/c4 == 0 -> direct division fallback
    const double s_huge = 1e305;
    c_huge << 24.0 * s_huge, -50.0 * s_huge, 35.0 * s_huge, -10.0 * s_huge, s_huge;
    Qdyn.set_coeff(c_huge);
    Qdyn.find_roots(r);
    CHECK(qtest::all_roots_finite<double>(r));
    CHECK_LE(qtest::max_root_rel_error<double>(r, {cd(1.0), cd(2.0), cd(3.0), cd(4.0)}), 1e-12);
  }

  // 2. Case 2 d2 ~ 0 complex-factor branch (whichcase == 1 && realcase[1] == 0)
  //    for both solve_monic (!RealOnly) and solve_monic_real (RealOnly)
  {
    quartic<double> Q;
    Q.set_check_always_d20(true);
    const double eps_list[] = {0.0, 1e-15, 1e-14, 1e-13, 1e-12, 1e-10};
    const double del_list[] = {1e-15, 1e-14, 1e-12, 1e-8, 1e-4};
    for (double eps : eps_list) {
      for (double del : del_list) {
        // (x + 1)^4 + 2*eps*(x + 1)^2 + (eps^2 + del^2)
        const double a = 4.0;
        const double b = 6.0 + 2.0 * eps;
        const double c = 4.0 + 4.0 * eps;
        const double d = 1.0 + 2.0 * eps + eps * eps + del * del;
        cd r[4];
        Q.solve_monic(a, b, c, d, r);
        pvector<cd, 4> rpv;
        for (int k = 0; k < 4; ++k) rpv.v[k] = r[k];
        CHECK(qtest::all_roots_finite<double>(rpv));
        std::array<cd, 5> cc = {cd(d), cd(c), cd(b), cd(a), cd(1.0)};
        CHECK_LE(qtest::vieta_backward_error<double>(cc, rpv), 1e-11);

        double rr[4];
        int nr = Q.solve_monic_real(a, b, c, d, rr);
        if (del >= 1e-4) {
          CHECK_EQ(nr, 0);
        } else {
          CHECK(nr >= 0 && nr <= 4);
        }
      }
    }
    // Also exercise near-exact d2 == 0 with asymmetric tiny c perturbation favoring whichcase == 1
    for (int k = -4; k <= 4; ++k) {
      const double a = 4.0;
      const double b = 6.0 + 1e-15;
      const double c = 4.0 + static_cast<double>(k) * 1e-15;
      const double d = 1.0 + 1e-12;
      cd r[4];
      Q.solve_monic(a, b, c, d, r);
      pvector<cd, 4> rpv;
      for (int j = 0; j < 4; ++j) rpv.v[j] = r[j];
      CHECK(qtest::all_roots_finite<double>(rpv));
      double rr[4];
      int nr = Q.solve_monic_real(a, b, c, d, rr);
      CHECK_LE(nr, 4);
    }
  }

  // 3. White-box depressed cubic handle_inf edges: Ar == 0 (B = 0) & subnormal Q -> A == 0
  {
    quartic<double> Q;
    double sol = 1.0;
    QuarticTestAccess::solve_cubic_handle_inf(Q, 0.0, 0.0, sol);
    CHECK_EQ(sol, 0.0);

    // Non-zero subnormal Q = -1e-320, R = 0 -> sqrt(|Q|)*|Q| underflows to 0 -> A == 0 -> B = 0
    sol = 1.0;
    QuarticTestAccess::solve_cubic_handle_inf(Q, 3e-320, 0.0, sol);
    CHECK_EQ(sol, 0.0);

    // Q = -b/3 = -1e200 < 0, R = c/2 = 1e200
    sol = 0.0;
    QuarticTestAccess::solve_cubic_handle_inf(Q, 3e200, 2e200, sol);
    CHECK(std::isfinite(sol));
    CHECK_NEAR(sol, -2.0 / 3.0, 1e-12);
  }

  // 4. White-box calc_phi0 rescaled secondary handle_inf (scaled = 1):
  //    unscaled gg=b^2/9 overflows -> rescales by cubic_rescal_fact (~3.49e102)
  //    -> rescaled g~-2.7e200, h~-1.7e300 finite but Q^3/R^2 overflow -> secondary handle_inf!
  {
    quartic<double> Q;
    double phi0 = 0.0;
    QuarticTestAccess::calc_phi0(Q, 0.0, 1e203, 0.0, 1e305, phi0, 1);
    CHECK(std::isfinite(phi0));
  }
}

int main(int argc, char** argv) {
  return qtest::run_all(argc, argv);
}
