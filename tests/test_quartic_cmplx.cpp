#include "test_framework.hpp"

#include <random>
#include <sstream>

using cd = std::complex<double>;
using cld = std::complex<long double>;

static pvector<cd, 4> solve_cmplx_double(const std::array<cd, 5>& c,
                                         bool always_d20 = false) {
  quartic<double> Q;
  if (always_d20) Q.set_check_always_d20(true);
  pvector<cd, 5> cpv;
  cpv << c[0], c[1], c[2], c[3], c[4];
  Q.set_coeff(cpv);
  pvector<cd, 4> r;
  Q.find_roots(r);
  return r;
}

// ============================================================================
// 1. Complex-Coefficient Benchmark & Extreme Root Configurations
// ============================================================================
TEST_CASE("cmplx_distinct_clustered_multiple_and_spread_roots") {
  struct CaseSpec {
    const char* label;
    std::array<cd, 4> roots;
    double tol;
  };

  std::vector<CaseSpec> cases = {
      {"general_non_conjugate",
       {cd(10.0, 1.0), cd(1.0, 10.0), cd(-1.0, 0.1), cd(2.0, -0.001)}, 1e-13},
      {"widely_spread_complex",
       {cd(1e9, 2e8), cd(-3e5, 4e5), cd(10.0, -20.0), cd(1e-3, 2e-3)}, 1e-12},
      {"clustered_complex",
       {cd(2.003, 1.001), cd(2.002, 1.002), cd(2.001, 1.003), cd(2.0, 1.0)}, 1e-5},
      {"quadruple_complex_root",
       {cd(3.0, -4.0), cd(3.0, -4.0), cd(3.0, -4.0), cd(3.0, -4.0)}, 1e-3},
      {"triple_plus_small_complex",
       {cd(100.0, 50.0), cd(100.0, 50.0), cd(100.0, 50.0), cd(1e-6, -2e-6)}, 1e-3},
      {"two_double_complex_roots",
       {cd(1.0, 2.0), cd(1.0, 2.0), cd(-3.0, 4.0), cd(-3.0, 4.0)}, 1e-6},
      {"purely_imaginary_roots",
       {cd(0.0, 1.0), cd(0.0, 3.0), cd(0.0, -2.0), cd(0.0, 5.0)}, 1e-13},
      {"large_complex_rescaling",
       {cd(1e150, 2e149), cd(-1e148, 3e148), cd(10.0, -5.0), cd(1.0, 2.0)}, 1e-12},
  };

  for (const auto& cs : cases) {
    // Build coefficients in long double to avoid input rounding loss
    std::array<cld, 4> rld = {
        cld(cs.roots[0].real(), cs.roots[0].imag()),
        cld(cs.roots[1].real(), cs.roots[1].imag()),
        cld(cs.roots[2].real(), cs.roots[2].imag()),
        cld(cs.roots[3].real(), cs.roots[3].imag())
    };
    auto cld_c = qtest::coeffs_from_cmplx_roots<long double, cld>(rld);
    std::array<cd, 5> c;
    for (int i = 0; i < 5; ++i) {
      c[i] = cd(static_cast<double>(cld_c[i].real()), static_cast<double>(cld_c[i].imag()));
    }
    auto r = solve_cmplx_double(c);
    CHECK(qtest::all_roots_finite<double>(r));
    double err = qtest::max_root_rel_error<double>(r, cs.roots);
    if (err > cs.tol) {
      std::cerr << "  Complex case " << cs.label << " max rel err = " << err
                << " > tol " << cs.tol << "\n";
    }
    CHECK_LE(err, cs.tol);
  }
}

// ============================================================================
// 2. Bug Detection: handle_inf_cmplx Overflows in |Q| >= |R| Branch
//    (quartic.hpp:579 computes `KK *= Q*Q*Q` when |Q| > maxf^(1/3)!)
// ============================================================================
TEST_CASE("bug_handle_inf_cmplx_large_Q_ge_R_overflow") {
  quartic<double> Q;
  // Choose complex b with |Q| = |b/3| > maxf3 (~5.64e101) and |R| < |Q|,
  // e.g., Q = (1e110, 2e110), b = -3*Q, R = (1e100, -1e100), c = 2*R.
  // Exact dominant root of x^3 + b x + c = 0 is approximately +-sqrt(-b) = +-sqrt(3*Q)
  // with magnitude ~ sqrt(3 * sqrt(5) * 1e110) ~ 2.59e55 (completely finite!).
  cd b(-3e110, -6e110);
  cd c(2e100, -2e100);
  cd sol(0.0, 0.0);
  QuarticTestAccess::solve_cubic_depressed_cmplx(Q, b, c, sol);

  CHECK(std::isfinite(sol.real()));
  CHECK(std::isfinite(sol.imag()));

  // Verify dominant root satisfies sol^2 + b ~ 0 (since |c| << |b|^(3/2))
  cd expected = std::sqrt(-b);
  double rel_err = std::min(std::abs(sol - expected), std::abs(sol + expected)) / std::abs(expected);
  CHECK_LE(rel_err, 1e-12);
}

// ============================================================================
// 3. Bug Detection: oqs_calc_phi0_cmplx Misses Imaginary Inf/NaN Check
//    (quartic.hpp:781-787 checks rmax.real() twice and never rmax.imag())
// ============================================================================
TEST_CASE("bug_calc_phi0_cmplx_detects_imag_overflow") {
  quartic<double> Q;
  // Construct complex quartic (already scaled=1 or unscaled) whose cubic resolvent
  // produces a purely imaginary (or finite-real, infinite-imag) overflow in g, h.
  // E.g. a = 0, b = 0, c = 0, d = i * 1e200:
  //   g = -4*d = -4e200 * i (|Q| ~ 1.33e200 > maxf3)
  //   h = 0 -> R = 0 -> handled directly.
  // To make rmax.real() finite (e.g. 0) and rmax.imag() = inf/nan if unscaled,
  // consider a = (0, 1e160), b = 0, c = 0, d = (0, 1e200):
  //   Shift s = -a/4 (imag) -> aq = 0, bq = 3/8 * a^2 = -3/8 * 1e320 (overflows!)
  // Better: test a quartic with huge purely imaginary roots:
  //   (x - 1e154*i)(x - 1e152*i)(x - 10*i)(x - 1*i)
  //   c3 ~ -1e154*i (purely imaginary), c2 ~ -1e306 (real), c1 ~ 1.1e307*i (imag), c0 ~ 1e307 (real)
  // And also test scaled=1 cubic rescaling where g is real/complex and h has huge imaginary part:
  //   a = (0, 1e78), b = (-1e154, 0), c = (0, -1e155), d = (1e155, 0)
  std::array<cd, 5> c_huge_im = {
      cd(1e307, 0.0),
      cd(0.0, 1.1e307),
      cd(-1e306, 0.0),
      cd(0.0, -1.01e154),
      cd(1.0, 0.0)
  };
  auto r = solve_cmplx_double(c_huge_im);
  CHECK(qtest::all_roots_finite<double>(r));

  // Direct call to calc_phi0_cmplx with scaled=1 where aq, bq, cq, dq are large enough
  // that g or h has infinite imaginary part before cubic rescaling, but finite after cubic rescaling:
  // a = (0, 1e100), b = (0, 0), c = (0, 0), d = (0, 1e200) ->
  // Let's choose a = (1e80, 1e80), b = (0, 0), c = (1e100, -1e100), d = (0, 1e160):
  //   s = 0 (since b = 0 -> s = 0), so aq = a, bq = 0, cq = c, dq = d.
  //   g = aq*cq - 4*dq = (2e180, -4e160)
  //   h = -cq^2 - dq*aq^2 = (0, 2e200) - (0, 1e160)*(0, 2e160) = (2e320, 2e200) -> real Inf!
  // Now flip phase so h has FINITE real part and INFINITE imaginary part:
  //   a = (1e80, 0), b = (0, 0), c = (1e80, 0), d = (0, 1e160) ->
  //   s = 0, aq = 1e80, bq = 0, cq = 1e80, dq = 1e160*i.
  //   g = 1e160 - 4e160*i (finite!), h = -1e160 - (1e160*i)*(1e160) = (-1e160, -1e320) -> real FINITE, imag -INF!
  // Wait: in solve_cubic_depressed_cmplx, R = (-0.5e160, -0.5e320) -> |R| = inf -> handle_inf_cmplx ->
  // log(R*(1+sqrt(KK))) -> real=inf, imag=finite -> exp(inf + i*theta) -> (inf, -inf) or (nan, inf).
  // Even sharper: a = 0, b = 0, c = (1e160, 1e160), d = (0, 0):
  //   g = 0, h = -c^2 = (0, -2e320) -> R = (0, -inf)!
  //   handle_inf_cmplx: |Q|=0 < |R|=inf, QR = 0, KK = 1, R*(1+1) = (0, -inf),
  //   log((0, -inf)) = (inf, -pi/2), /3 -> (inf, -pi/6), exp -> (+inf, -inf).
  // What about cubic rescaling with scaled=1 for a=(1e80,0), b=(0,0), c=(1e80,0), d=(0,1e160)?
  // After cubic rescaling by k_c ~ 3.49e102:
  //   g_s ~ 1e160 / 1.2e205 ~ 1e-45, h_s ~ -i * 1e320 / 4.25e307 ~ -2.35e12 * i -> FINITE!
  //   phi0 = k_c * cbrt(-h_s) ~ 3.49e102 * 1.33e4 * exp(i*pi/6) ~ 4.6e106!
  // Direct test where rmax.real() == 0 (finite!) while rmax.imag() == +inf:
  // a = 0, b = 0, c = 0, d = (-1e308, 0) with scaled = 1:
  //   g = -4*d = (+inf, 0), h = 0 => R = 0 => rmax = sqrt(-g) = (0.0, +inf)!
  // Because quartic.hpp:781-787 checks rmax.real() twice and misses rmax.imag(),
  // it skips cubic rescaling and leaves phi0 infinite/NaN.
  cd phi_im(0.0, 0.0);
  QuarticTestAccess::calc_phi0_cmplx(Q, cd(0.0, 0.0), cd(0.0, 0.0), cd(0.0, 0.0),
                                     cd(-1e308, 0.0), phi_im, 1);
  CHECK(std::isfinite(phi_im.real()));
  CHECK(std::isfinite(phi_im.imag()));
  // Exact dominant root of phi^3 + 4e308*phi = 0 is +-2e154*i
  CHECK_NEAR(std::abs(phi_im) / 2e154, 1.0, 1e-12);

  cd phi0(0.0, 0.0);
  QuarticTestAccess::calc_phi0_cmplx(Q, cd(1e80, 0.0), cd(0.0, 0.0), cd(1e80, 0.0),
                                     cd(0.0, 1e160), phi0, 1);
  CHECK(std::isfinite(phi0.real()));
  CHECK(std::isfinite(phi0.imag()));
  // Dominant root magnitude of phi^3 + g*phi + h = 0 with h ~ -i*1e320 is |phi0| ~ 10^(320/3) ~ 4.6415888e106
  CHECK_NEAR(std::abs(phi0) / std::pow(10.0, 320.0 / 3.0), 1.0, 1e-12);
}

// ============================================================================
// 4. Bug Detection: NRabcdCCmplx Relative vs. Absolute Error Tracking
//    (quartic.hpp:1218-1229 updates xmin on errfa instead of errf)
// ============================================================================
TEST_CASE("bug_nr_abcd_cmplx_tracks_relative_error") {
  quartic<double> Q;
  cd aq0(1.0, 0.5), bq0(1e15, 0.0), cq0(-2.0, -1.0), dq0(2e15, 0.0);
  cd a = aq0 + cq0;
  cd b = bq0 + aq0 * cq0 + dq0;
  cd c = bq0 * cq0 + aq0 * dq0;
  cd d = bq0 * dq0;

  // Perturb aq and cq while keeping bq*cq + aq*dq == c and bq*dq == d exact:
  cd aq = aq0 + cd(1e-3, 1e-3);
  cd bq = bq0;
  cd cq = cq0 - cd(2e-3, 2e-3);
  cd dq = dq0;

  QuarticTestAccess::nr_abcd_cmplx(Q, a, b, c, d, aq, bq, cq, dq);
  CHECK_NEAR(aq, aq0, 1e-10);
  CHECK_NEAR(cq, cq0, 1e-10);
}

// ============================================================================
// 5. Complex Branch Coverage: arereal, all-real factors, Case 3 (d2==0/near 0),
//    handle_inf_cmplx all branches, zero roots, non-monic, degenerate, dynamic
// ============================================================================
TEST_CASE("cmplx_all_internal_branches_and_edge_cases") {
  quartic<double> Q;

  // Mixed real a, b with complex c, d -> hits (a.imag()==0 && b.imag()==0) in oqs_calc_phi0_cmplx
  // covering diskr > 0 (a > 0 and a <= 0) and diskr <= 0
  {
    std::array<cd, 5> c1 = {cd(1.0, 2.0), cd(0.5, -0.5), cd(-2.0, 0.0), cd(4.0, 0.0), cd(1.0, 0.0)};
    auto r1 = solve_cmplx_double(c1);
    CHECK(qtest::all_roots_finite<double>(r1));
    CHECK_LE(qtest::vieta_backward_error<double>(c1, r1), 1e-13);

    std::array<cd, 5> c2 = {cd(1.0, -1.0), cd(-0.5, 0.25), cd(-2.0, 0.0), cd(-4.0, 0.0), cd(1.0, 0.0)};
    auto r2 = solve_cmplx_double(c2);
    CHECK(qtest::all_roots_finite<double>(r2));
    CHECK_LE(qtest::vieta_backward_error<double>(c2, r2), 1e-13);

    std::array<cd, 5> c3 = {cd(2.0, 1.0), cd(0.0, 1.0), cd(10.0, 0.0), cd(1.0, 0.0), cd(1.0, 0.0)};
    auto r3 = solve_cmplx_double(c3);
    CHECK(qtest::all_roots_finite<double>(r3));
    CHECK_LE(qtest::vieta_backward_error<double>(c3, r3), 1e-13);
  }

  // Real coefficients passed via complex API -> hits all-real factor fallback (quartic.hpp:1754-1768)
  // and arereal==1 in oqs_solve_cubic_analytic_depressed_cmplx
  {
    std::array<cd, 5> cr = {cd(24.0, 0.0), cd(-50.0, 0.0), cd(35.0, 0.0), cd(-10.0, 0.0), cd(1.0, 0.0)};
    auto r = solve_cmplx_double(cr);
    std::array<cd, 4> ex = {cd(1), cd(2), cd(3), cd(4)};
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex), 1e-14);
  }

  // Complex Case 3 (exact d2 == 0): (x^2 + (1+i)x + (2-i))(x^2 + (1+i)x + (-3+4i))
  {
    cd alpha(1.0, 1.0), b1(2.0, -1.0), b2(-3.0, 4.0);
    std::array<cd, 5> c = {
        b1 * b2,
        alpha * (b1 + b2),
        b1 + b2 + alpha * alpha,
        cd(2.0, 0.0) * alpha,
        cd(1.0, 0.0)
    };
    auto r = solve_cmplx_double(c, false);
    CHECK(qtest::all_roots_finite<double>(r));
    CHECK_LE(qtest::vieta_backward_error<double>(c, r), 1e-13);

    // Also with check_always_d20 = true and swapped/positive b1, b2 so |dcx1| < |bcx1|
    auto r2 = solve_cmplx_double(c, true);
    CHECK(qtest::all_roots_finite<double>(r2));
    CHECK_LE(qtest::vieta_backward_error<double>(c, r2), 1e-13);

    cd b1p(10.0, 2.0), b2p(2.0, -1.0);
    std::array<cd, 5> c_swap = {
        b1p * b2p,
        alpha * (b1p + b2p),
        b1p + b2p + alpha * alpha,
        cd(2.0, 0.0) * alpha,
        cd(1.0, 0.0)
    };
    auto r_swap = solve_cmplx_double(c_swap, true);
    CHECK(qtest::all_roots_finite<double>(r_swap));
    CHECK_LE(qtest::vieta_backward_error<double>(c_swap, r_swap), 1e-13);

    // Direct NRabcdCCmplx singular Jacobian (det == 0)
    cd naq(2.0, 1.0), nbq(3.0, -1.0), ncq(2.0, 1.0), ndq(3.0, -1.0);
    QuarticTestAccess::nr_abcd_cmplx(Q, cd(4.0, 2.0), cd(9.0, 2.0), cd(14.0, 2.0),
                                     cd(8.0, -6.0) + cd(1e-6, 0.0), naq, nbq, ncq, ndq);
    CHECK_EQ(naq, cd(2.0, 1.0));
  }

  // Direct handle_inf_cmplx branch coverage:
  // R == 0, arereal==1 (KKr < 0 both theta branches, KKr >= 0 both |Q|<|R| & |Q|>=|R|),
  // arereal==0 (|Q| < |R| and |Q| >= |R|)
  {
    cd sol;
    // R == 0
    QuarticTestAccess::solve_cubic_handle_inf_cmplx(Q, cd(-1e120, 2e120), cd(0.0, 0.0), sol);
    CHECK(std::isfinite(sol.real()) && std::isfinite(sol.imag()));
    CHECK_NEAR(sol / std::sqrt(cd(1e120, -2e120)), cd(1.0, 0.0), 1e-13);

    // arereal == 1, |Q| < |R|, KKr < 0 (theta < pi/2 and theta >= pi/2)
    QuarticTestAccess::solve_cubic_handle_inf_cmplx(Q, cd(-3e110, 0.0), cd(2e150, 0.0), sol);
    CHECK_NEAR(sol.real() / (-std::sqrt(3e110)), 1.0, 1e-12);

    QuarticTestAccess::solve_cubic_handle_inf_cmplx(Q, cd(-3e110, 0.0), cd(-2e150, 0.0), sol);
    CHECK_NEAR(sol.real() / std::sqrt(3e110), 1.0, 1e-12);

    // arereal == 1, |Q| < |R|, KKr >= 0
    QuarticTestAccess::solve_cubic_handle_inf_cmplx(Q, cd(-3e10, 0.0), cd(2e160, 0.0), sol);
    CHECK_NEAR(sol.real() / (-std::cbrt(2e160)), 1.0, 1e-14);

    // arereal == 1, |Q| >= |R|, KKr >= 0 (Q < 0)
    QuarticTestAccess::solve_cubic_handle_inf_cmplx(Q, cd(3e110, 0.0), cd(2e105, 0.0), sol);
    CHECK_NEAR(sol.real() / (-2e105 / 3e110), 1.0, 1e-12);

    // arereal == 0, |Q| < |R| and |Q| >= |R| across multiple phases (covers Ap/Am and asol[0..2])
    QuarticTestAccess::solve_cubic_handle_inf_cmplx(Q, cd(1e10, -2e10), cd(2e160, 2e160), sol);
    CHECK(std::isfinite(sol.real()) && std::isfinite(sol.imag()));
    cd expected_cbrt = -std::pow(cd(2e160, 2e160), 1.0 / 3.0);
    CHECK_NEAR(std::abs(sol) / std::abs(expected_cbrt), 1.0, 1e-12);

    for (double ang : {0.3, 1.2, 2.4, 3.7, 5.1}) {
      cd bq_ph = std::polar(3e110, ang);
      cd cq_ph = std::polar(2e100, ang * 1.7 + 0.5);
      QuarticTestAccess::solve_cubic_handle_inf_cmplx(Q, bq_ph, cq_ph, sol);
      CHECK(std::isfinite(sol.real()) && std::isfinite(sol.imag()));
      cd exp_s = std::sqrt(-bq_ph);
      double re = std::min(std::abs(sol - exp_s), std::abs(sol + exp_s)) / std::abs(exp_s);
      CHECK_LE(re, 1e-11);
    }

    // x^4 + (0, 0)*x^3 + (0,0)*x^2 + (1+i)*x + 0 = 0 (hits zxmax == 0 in complex quadratic extraction)
    std::array<cd, 4> ex_dz = {cd(0.0, 0.0), cd(0.0, 0.0), cd(1.0, 1.0), cd(2.0, -1.0)};
    auto c_dz = qtest::coeffs_from_cmplx_roots<double, cd>(ex_dz);
    auto r_dz = solve_cmplx_double(c_dz);
    CHECK_LE(qtest::max_root_rel_error<double>(r_dz, ex_dz), 1e-13);
  }

  // Zero roots & non-monic complex leading coeff & degenerate c4 == 0
  {
    // x^4 = 0 (complex) -> hits nsol == 0 and zxmax == 0 guards
    std::array<cd, 5> cz4 = {cd(0), cd(0), cd(0), cd(0), cd(3.0, -4.0)};
    auto rz4 = solve_cmplx_double(cz4);
    std::array<cd, 4> ex0 = {cd(0), cd(0), cd(0), cd(0)};
    CHECK_LE(qtest::max_root_rel_error<double>(rz4, ex0), 1e-15);

    // Double zero root + 2 complex roots with non-monic lead (3 - 4i)
    std::array<cd, 4> ex2 = {cd(0), cd(0), cd(2.0, -3.0), cd(-1.0, 5.0)};
    auto c = qtest::coeffs_from_cmplx_roots<double, cd>(ex2);
    for (auto& ci : c) ci *= cd(3.0, -4.0);
    auto r = solve_cmplx_double(c);
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex2), 1e-13);

    // Degenerate coeffc[4] == 0
    quartic<double> Qd;
    pvector<cd, 5> cdg;
    cdg << cd(1), cd(2), cd(3), cd(4), cd(0);
    Qd.set_coeff(cdg);
    pvector<cd, 4> rdg;
    rdg << cd(0), cd(0), cd(0), cd(0);
    // Just verify it returns cleanly without crashing
    Qd.find_roots(rdg);
  }

  // Dynamic=true complex solver + float complex + long double complex
  {
    quartic<double, cd, true> Qdyn;
    pvector<cd, -1> cdyn(5);
    std::array<cd, 4> ex = {cd(1.0, 2.0), cd(-2.0, 0.5), cd(0.3, -1.7), cd(4.0, 4.0)};
    auto c = qtest::coeffs_from_cmplx_roots<double, cd>(ex);
    cdyn << c[0], c[1], c[2], c[3], c[4];
    Qdyn.set_coeff(cdyn);
    pvector<cd, -1> rdyn(4);
    Qdyn.find_roots(rdyn);
    CHECK_LE(qtest::max_root_rel_error<double>(rdyn, ex), 1e-13);

    quartic<float, std::complex<float>, false> Qf;
    pvector<std::complex<float>, 5> cf;
    cf << std::complex<float>(c[0]), std::complex<float>(c[1]),
        std::complex<float>(c[2]), std::complex<float>(c[3]), std::complex<float>(c[4]);
    Qf.set_coeff(cf);
    pvector<std::complex<float>, 4> rf;
    Qf.find_roots(rf);
    CHECK(qtest::all_roots_finite<float>(rf));
  }
}

// ============================================================================
// 6. Complex Property-Based Randomized Tests & Algebraic Invariances
// ============================================================================
TEST_CASE("cmplx_randomized_and_invariances") {
  std::mt19937_64 rng(99887766ULL);
  std::uniform_real_distribution<double> u(-1.0, 1.0);

  for (int t = 0; t < 300; ++t) {
    std::array<cd, 4> ex = {
        cd(u(rng), u(rng)),
        cd(u(rng), u(rng)),
        cd(u(rng), u(rng)),
        cd(u(rng), u(rng))
    };
    auto c = qtest::coeffs_from_cmplx_roots<double, cd>(ex);
    auto r = solve_cmplx_double(c);
    CHECK(qtest::all_roots_finite<double>(r));
    CHECK_LE(qtest::vieta_backward_error<double>(c, r), 1e-10);
    CHECK_LE(qtest::max_root_rel_error<double>(r, ex), 1e-5);
  }

  // Random complex coefficients + complex scaling / negation / reciprocal invariance
  for (int t = 0; t < 50; ++t) {
    std::array<cd, 5> c = {
        cd(u(rng) + 2.0, u(rng)),
        cd(u(rng), u(rng)),
        cd(u(rng), u(rng)),
        cd(u(rng), u(rng)),
        cd(1.0, 0.0)
    };
    auto r = solve_cmplx_double(c);
    CHECK(qtest::all_roots_finite<double>(r));
    CHECK_LE(qtest::vieta_backward_error<double>(c, r), 1e-11);

    // Complex scaling by k = (2, -1): roots become r_i / k
    cd k(2.0, -1.0);
    cd k2 = k * k, k3 = k2 * k, k4 = k2 * k2;
    std::array<cd, 5> cs = {c[0], c[1] * k, c[2] * k2, c[3] * k3, c[4] * k4};
    auto rs = solve_cmplx_double(cs);
    std::array<cd, 4> ex_s = {r[0] / k, r[1] / k, r[2] / k, r[3] / k};
    CHECK_LE(qtest::max_root_rel_error<double>(rs, ex_s), 1e-11);

    // Reciprocal: roots become 1 / r_i
    std::array<cd, 5> cr = {c[4], c[3], c[2], c[1], c[0]};
    auto rr = solve_cmplx_double(cr);
    std::array<cd, 4> ex_r = {cd(1.0) / r[0], cd(1.0) / r[1], cd(1.0) / r[2], cd(1.0) / r[3]};
    CHECK_LE(qtest::max_root_rel_error<double>(rr, ex_r), 1e-11);
  }
}

// ============================================================================
// 7. O6a & O6b Complex Fast Paths: d == 0 Cubic Deflation & Biquadratic
// ============================================================================
TEST_CASE("o6_cmplx_d0_and_biquadratic_fast_paths") {
  auto has_exact_zero = [](const pvector<cd, 4>& r) {
    for (int i = 0; i < 4; ++i) {
      if (r.v[i] == cd(0.0, 0.0)) return true;
    }
    return false;
  };

  // Complex d == 0: quadruple/triple/double zero, general/spread/clustered/overflow/underflow
  {
    std::array<cd, 5> c0 = {cd(0), cd(0), cd(0), cd(0), cd(1)};
    auto r0 = solve_cmplx_double(c0);
    std::array<cd, 4> ex0 = {cd(0), cd(0), cd(0), cd(0)};
    CHECK_LE(qtest::max_root_rel_error<double>(r0, ex0), 1e-15);

    // Double zero + complex quadratic
    std::array<cd, 4> ex_c0 = {cd(0), cd(0), cd(1.0, 2.0), cd(-3.0, 4.0)};
    auto cc0 = qtest::coeffs_from_cmplx_roots<double, cd>(ex_c0);
    cc0[0] = cd(0);
    cc0[1] = cd(0);
    auto rc0 = solve_cmplx_double(cc0);
    CHECK(has_exact_zero(rc0));
    CHECK_LE(qtest::max_root_rel_error<double>(rc0, ex_c0), 1e-14);

    // Double zero + overflow & underflow complex quadratic
    std::array<cd, 5> cq_ov = {cd(0), cd(0), cd(1.0, 1.0), cd(1e200, 1e200), cd(1)};
    auto rq_ov = solve_cmplx_double(cq_ov);
    CHECK(qtest::all_roots_finite<double>(rq_ov));
    CHECK(has_exact_zero(rq_ov));

    std::array<cd, 5> cq_un = {cd(0), cd(0), cd(1e-300, -1e-300), cd(1e-200, 1e-200), cd(1)};
    auto rq_un = solve_cmplx_double(cq_un);
    CHECK(qtest::all_roots_finite<double>(rq_un));
    CHECK(has_exact_zero(rq_un));

    // Single zero + general, spread, small+2big, clustered, triple complex roots
    std::vector<std::pair<std::array<cd, 4>, double>> d0_cases = {
        {{cd(0), cd(1.0, 2.0), cd(-3.0, 1.5), cd(2.0, -4.0)}, 1e-13},
        {{cd(0), cd(1e9, 2e8), cd(-1e3, 2e3), cd(1.0, -0.5)}, 1e-12},
        {{cd(0), cd(1.0, -0.5), cd(1e9, 2e8), cd(-2e9, 1e9)}, 1e-11},
        {{cd(0), cd(1e-6, 2e-7), cd(1e6, 1e5), cd(1e6, 1.0001e5)}, 1e-9},
        {{cd(0), cd(2.003, 1.0), cd(2.002, 1.001), cd(2.001, 1.002)}, 1e-7},
        {{cd(0), cd(5.0, -3.0), cd(5.0, -3.0), cd(5.0, -3.0)}, 1e-4},
    };
    for (const auto& dc : d0_cases) {
      std::array<cld, 4> rld = {
          cld(dc.first[0].real(), dc.first[0].imag()),
          cld(dc.first[1].real(), dc.first[1].imag()),
          cld(dc.first[2].real(), dc.first[2].imag()),
          cld(dc.first[3].real(), dc.first[3].imag())
      };
      auto cld_c = qtest::coeffs_from_cmplx_roots<long double, cld>(rld);
      std::array<cd, 5> c;
      for (int i = 0; i < 5; ++i) {
        c[i] = cd(static_cast<double>(cld_c[i].real()), static_cast<double>(cld_c[i].imag()));
      }
      c[0] = cd(0.0, 0.0);
      auto r = solve_cmplx_double(c);
      CHECK(qtest::all_roots_finite<double>(r));
      CHECK(has_exact_zero(r));
      CHECK_LE(qtest::max_root_rel_error<double>(r, dc.first), dc.second);
      CHECK_LE(qtest::vieta_backward_error<double>(c, r), 1e-11);
    }

    // Overflow & underflow scaling in complex d == 0 cubic
    std::array<cd, 5> c_huge = {cd(0), cd(1e307, -1e307), cd(0), cd(0), cd(1)};
    auto r_huge = solve_cmplx_double(c_huge);
    CHECK(qtest::all_roots_finite<double>(r_huge));
    CHECK(has_exact_zero(r_huge));

    std::array<cd, 5> c_tiny = {cd(0), cd(1e-300, 1e-300), cd(0), cd(0), cd(1)};
    auto r_tiny = solve_cmplx_double(c_tiny);
    CHECK(qtest::all_roots_finite<double>(r_tiny));
    CHECK(has_exact_zero(r_tiny));

    // Extreme cs underflow guard in complex d == 0: x*(x - 1e153)^2*(x - 1e-200)
    std::array<cd, 5> c_ux = {cd(0), cd(-1e106, 0.0), cd(1e306, 0.0), cd(-2e153, 0.0), cd(1)};
    auto r_ux = solve_cmplx_double(c_ux);
    CHECK(qtest::all_roots_finite<double>(r_ux));
    CHECK(has_exact_zero(r_ux));
  }

  // Complex biquadratic (a == 0 && c == 0)
  {
    std::vector<std::array<cd, 5>> biq_cases = {
        {cd(3.0, -4.0), cd(0), cd(1.0, 2.0), cd(0), cd(1)},
        {cd(3.0, 4.0), cd(0), cd(0.0, 0.0), cd(0), cd(1)},
        {cd(0.0, 2.0), cd(0), cd(2.0, 2.0), cd(0), cd(1)},  // (x^2 + 1 + i)^2
        {cd(1.0, 2.0), cd(0), cd(1e200, 1e200), cd(0), cd(1)},
        {cd(1e-300, -1e-300), cd(0), cd(1e-200, 1e-200), cd(0), cd(1)},
    };
    for (const auto& bc : biq_cases) {
      auto r = solve_cmplx_double(bc);
      CHECK(qtest::all_roots_finite<double>(r));
      // Check Vieta backward error for non-extreme cases
      if (std::abs(bc[2]) < 1e100 && std::abs(bc[0]) > 1e-100) {
        CHECK_LE(qtest::vieta_backward_error<double>(bc, r), 1e-13);
      }
    }
  }
}

int main(int argc, char** argv) {
  return qtest::run_all(argc, argv);
}
