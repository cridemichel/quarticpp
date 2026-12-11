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

// ============================================================================
// 8. Unit Tests for oqs_detail Complex Arithmetic Helpers (double/float/ld)
// ============================================================================
TEST_CASE("cmplx_detail_helpers_double_float_ld") {
  // --- 8a. Double helpers: normal, axes, negative real axis, zero, extremes, subnormals, Inf/NaN ---
  {
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();

    // Scale, div_real, mul, mul_acc, sqr
    const cd a(3.5, -2.25), b(-1.75, 4.5);
    CHECK_NEAR(oqs_detail::cmplx_scale(a, 2.5), a * cd(2.5, 0.0), 1e-15);
    CHECK_NEAR(oqs_detail::cmplx_div_real(a, 3.0), a / cd(3.0, 0.0), 1e-15);
    CHECK_NEAR(oqs_detail::cmplx_mul(a, b), a * b, 1e-14);
    CHECK_NEAR(oqs_detail::cmplx_mul_acc(a, b), a * b, 1e-14);
    CHECK_NEAR(oqs_detail::cmplx_sqr(a), a * a, 1e-14);
    // Near-diagonal cancellation in cmplx_sqr: exact binary delta 2^-33
    const double d_eps = std::ldexp(1.0, -33);
    const cd diag(1.0 + d_eps, 1.0);
    const cd diag_sq = oqs_detail::cmplx_sqr(diag);
    CHECK_NEAR(diag_sq.real(), 2.0 * d_eps + d_eps * d_eps, 1e-24);
    CHECK_NEAR(diag_sq.imag(), 2.0 + 2.0 * d_eps, 1e-15);

    // cmplx_abs: normal, zero, extremes 1e+-150..308, subnormal, Inf/NaN
    CHECK_NEAR(oqs_detail::cmplx_abs(cd(3.0, -4.0)), 5.0, 1e-15);
    CHECK_EQ(oqs_detail::cmplx_abs(cd(0.0, 0.0)), 0.0);
    CHECK_NEAR(oqs_detail::cmplx_abs(cd(3e150, 4e150)) / 5e150, 1.0, 1e-14);
    CHECK_NEAR(oqs_detail::cmplx_abs(cd(3e300, -4e300)) / 5e300, 1.0, 1e-14);
    CHECK_NEAR(oqs_detail::cmplx_abs(cd(3e-150, 4e-150)) / 5e-150, 1.0, 1e-14);
    CHECK_NEAR(oqs_detail::cmplx_abs(cd(3e-300, -4e-300)) / 5e-300, 1.0, 1e-14);
    CHECK_NEAR(oqs_detail::cmplx_abs(cd(3e-320, 4e-320)) / 5e-320, 1.0, 1e-3);
    CHECK(std::isinf(oqs_detail::cmplx_abs(cd(inf, nan))));
    CHECK(std::isinf(oqs_detail::cmplx_abs(cd(nan, -inf))));
    CHECK(std::isnan(oqs_detail::cmplx_abs(cd(nan, 1.0))));
    CHECK(std::isnan(oqs_detail::cmplx_abs(cd(1.0, nan))));

    // cmplx_abs_gt: normal, zero, extreme high/low, Inf/NaN
    CHECK(oqs_detail::cmplx_abs_gt(cd(3.0, 4.0), cd(2.0, 4.0)));
    CHECK(!oqs_detail::cmplx_abs_gt(cd(2.0, 4.0), cd(3.0, 4.0)));
    CHECK(!oqs_detail::cmplx_abs_gt(cd(0.0, 0.0), cd(0.0, 0.0)));
    CHECK(oqs_detail::cmplx_abs_gt(cd(1e200, 1e200), cd(1e200, 0.0)));
    CHECK(!oqs_detail::cmplx_abs_gt(cd(1e-200, 0.0), cd(1e-200, 1e-200)));
    CHECK(oqs_detail::cmplx_abs_gt(cd(inf, nan), cd(1.0, 0.0)));
    CHECK(!oqs_detail::cmplx_abs_gt(cd(nan, 0.0), cd(1.0, 0.0)));

    // cmplx_inv: normal, extreme 1e+-150..308, subnormal, zero, Inf/NaN
    for (cd w : {cd(3.0, 4.0), cd(-2.0, 5.0), cd(1e150, -2e150), cd(3e300, 4e300),
                 cd(-4e300, 3e300), cd(1e-150, 2e-150), cd(3e-300, -4e-300)}) {
      cd inv_w = oqs_detail::cmplx_inv(w);
      CHECK(std::isfinite(inv_w.real()) && std::isfinite(inv_w.imag()));
      cd prod = oqs_detail::cmplx_mul(w, inv_w);
      CHECK_NEAR(prod, cd(1.0, 0.0), 1e-14);
    }
    // 1 / (1e308 + 1e308 i) -> subnormal (5e-309, -5e-309)
    {
      cd inv_huge = oqs_detail::cmplx_inv(cd(1e308, 1e308));
      CHECK(std::isfinite(inv_huge.real()) && std::isfinite(inv_huge.imag()));
      CHECK_NEAR(inv_huge.real() / 5e-309, 1.0, 1e-12);
      CHECK_NEAR(inv_huge.imag() / (-5e-309), 1.0, 1e-12);
    }
    CHECK(std::isinf(oqs_detail::cmplx_inv(cd(0.0, 0.0)).real()));
    CHECK_EQ(oqs_detail::cmplx_inv(cd(inf, 1.0)), cd(0.0, 0.0));
    CHECK(std::isnan(oqs_detail::cmplx_inv(cd(nan, 1.0)).real()));

    // cmplx_div: normal, zero numerator/denominator, extreme high/low/mixed, subnormal, Inf/NaN
    for (cd z : {cd(2.0, -3.0), cd(-5.0, 1.0), cd(0.0, 0.0)}) {
      for (cd w : {cd(3.0, 4.0), cd(-1.0, 2.0), cd(0.0, -5.0)}) {
        cd q = oqs_detail::cmplx_div(z, w);
        CHECK_NEAR(q, z / w, 1e-14);
      }
    }
    // Extreme divisions (matching exact analytic quotients)
    CHECK_NEAR(oqs_detail::cmplx_div(cd(1e308, 1e308), cd(1e308, 1e308)), cd(1.0, 0.0), 1e-14);
    CHECK_NEAR(oqs_detail::cmplx_div(cd(1e308, 1e308), cd(1e200, 1e200)) / 1e108, cd(1.0, 0.0), 1e-14);
    CHECK_NEAR(oqs_detail::cmplx_div(cd(3e-320, 4e-320), cd(3e-320, 4e-320)), cd(1.0, 0.0), 1e-3);
    CHECK_NEAR(oqs_detail::cmplx_div(cd(1e-150, 1e200), cd(1e100, 0.0)).real() / 1e-250, 1.0, 1e-14);
    CHECK_NEAR(oqs_detail::cmplx_div(cd(1e-150, 1e200), cd(1e100, 0.0)).imag() / 1e100, 1.0, 1e-14);
    CHECK_NEAR(oqs_detail::cmplx_div(cd(1e-300, -2e-300), cd(1e-300, 2e-300)), cd(-0.6, -0.8), 1e-14);
    CHECK_EQ(oqs_detail::cmplx_div(cd(0.0, 0.0), cd(1e200, 1e200)), cd(0.0, 0.0));
    CHECK_EQ(oqs_detail::cmplx_div(cd(1.0, 2.0), cd(inf, 0.0)), cd(0.0, 0.0));
    CHECK(std::isnan(oqs_detail::cmplx_div(cd(inf, 0.0), cd(inf, 0.0)).real()));
    CHECK(std::isnan(oqs_detail::cmplx_div(cd(0.0, 0.0), cd(0.0, 0.0)).real()));
    CHECK(std::isinf(oqs_detail::cmplx_div(cd(1.0, 2.0), cd(0.0, 0.0)).real()));

    // cmplx_sqrt: all quadrants, axes, negative real axis +-0, zero, extremes, subnormals, Inf/NaN
    for (cd z : {cd(3.0, 4.0), cd(-3.0, 4.0), cd(-3.0, -4.0), cd(3.0, -4.0),
                 cd(9.0, 0.0), cd(-9.0, +0.0), cd(-9.0, -0.0), cd(0.0, 8.0), cd(0.0, -8.0),
                 cd(3e200, 4e200), cd(-3e200, 4e200), cd(-3e200, -4e200),
                 cd(1.5e308, 1.5e308), cd(3e-200, -4e-200), cd(-3e-200, 4e-200),
                 cd(3e-320, 4e-320)}) {
      cd s = oqs_detail::cmplx_sqrt(z);
      CHECK(std::isfinite(s.real()) && std::isfinite(s.imag()));
      CHECK(s.real() >= 0.0);
      cld zld(static_cast<long double>(z.real()), static_cast<long double>(z.imag()));
      cld rld = std::sqrt(zld);
      cd ref(static_cast<double>(rld.real()), static_cast<double>(rld.imag()));
      double scale = std::max(std::abs(ref), 1e-300);
      double tol = (std::abs(z) < 1e-308) ? 1e-2 : 1e-14;
      CHECK_LE(std::abs(s - ref) / scale, tol);
    }
    // Branch cut sign on negative real axis
    CHECK(oqs_detail::cmplx_sqrt(cd(-4.0, +0.0)).imag() > 0.0);
    CHECK(oqs_detail::cmplx_sqrt(cd(-4.0, -0.0)).imag() < 0.0);
    CHECK_EQ(oqs_detail::cmplx_sqrt(cd(0.0, 0.0)), cd(0.0, 0.0));
    CHECK(std::isinf(oqs_detail::cmplx_sqrt(cd(1.0, inf)).real()));
    CHECK(std::isinf(oqs_detail::cmplx_sqrt(cd(nan, -inf)).real()));
    CHECK_EQ(oqs_detail::cmplx_sqrt(cd(-inf, 1.0)).real(), 0.0);
    CHECK(std::isinf(oqs_detail::cmplx_sqrt(cd(-inf, 1.0)).imag()));
    CHECK(std::isnan(oqs_detail::cmplx_sqrt(cd(-inf, nan)).real()));
    CHECK(std::isinf(oqs_detail::cmplx_sqrt(cd(inf, -1.0)).real()));
    CHECK(std::isnan(oqs_detail::cmplx_sqrt(cd(inf, nan)).imag()));
    CHECK(std::isnan(oqs_detail::cmplx_sqrt(cd(nan, 1.0)).real()));

    // cmplx_cbrt: all quadrants, axes, negative real axis +-0, zero, extremes, subnormals, Inf/NaN
    auto cbrt_ref_ld = [](cd w) -> cd {
      long double wr = static_cast<long double>(w.real());
      long double wi = static_cast<long double>(w.imag());
      long double r = std::cbrt(std::hypot(wr, wi));
      long double ang = std::atan2(wi, wr) / 3.0L;
      return cd(static_cast<double>(r * std::cos(ang)), static_cast<double>(r * std::sin(ang)));
    };
    for (cd w : {cd(8.0, 0.0), cd(-8.0, +0.0), cd(-8.0, -0.0), cd(0.0, 8.0), cd(0.0, -8.0),
                 cd(3.0, 4.0), cd(-3.0, 4.0), cd(-3.0, -4.0), cd(3.0, -4.0),
                 cd(1e250, -2e250), cd(-2e300, 1e300), cd(1e-250, 2e-250), cd(-1e-320, 2e-320)}) {
      cd r = oqs_detail::cmplx_cbrt(w);
      CHECK(std::isfinite(r.real()) && std::isfinite(r.imag()));
      cd ref = cbrt_ref_ld(w);
      double tol = (std::abs(w) < 1e-308) ? 1e-2 : 2e-15;
      CHECK_LE(std::abs(r - ref) / std::abs(ref), tol);
    }
    CHECK_EQ(oqs_detail::cmplx_cbrt(cd(0.0, 0.0)), cd(0.0, 0.0));
    CHECK(std::isinf(oqs_detail::cmplx_cbrt(cd(inf, 1.0)).real()));
    CHECK(std::isnan(oqs_detail::cmplx_cbrt(cd(nan, 1.0)).real()));
    // Randomized angle sweep for cmplx_cbrt across 200 decades
    std::mt19937_64 rng_cb(55443322ULL);
    std::uniform_real_distribution<double> u_ang(-3.14159265358979323846, 3.14159265358979323846);
    std::uniform_real_distribution<double> u_exp(-100.0, 100.0);
    for (int i = 0; i < 500; ++i) {
      cd w = std::polar(std::pow(10.0, u_exp(rng_cb)), u_ang(rng_cb));
      cd r = oqs_detail::cmplx_cbrt(w);
      cd ref = cbrt_ref_ld(w);
      CHECK_LE(std::abs(r - ref) / std::abs(ref), 2e-15);
    }
  }

  // --- 8b. Float helpers: normal, zero, extreme 1e+-25..37, subnormal 1e-42f, Inf/NaN ---
  {
    using cf = std::complex<float>;
    const float finf = std::numeric_limits<float>::infinity();
    const float fnan = std::numeric_limits<float>::quiet_NaN();
    const cf af(3.0f, -4.0f), bf(-2.0f, 5.0f);
    CHECK_NEAR(oqs_detail::cmplx_scale(af, 2.0f), af * cf(2.0f, 0.0f), 1e-6f);
    CHECK_NEAR(oqs_detail::cmplx_div_real(af, 3.0f), af / cf(3.0f, 0.0f), 1e-6f);
    CHECK_NEAR(oqs_detail::cmplx_mul(af, bf), af * bf, 1e-5f);
    CHECK_NEAR(oqs_detail::cmplx_mul_acc(af, bf), af * bf, 1e-5f);
    CHECK_NEAR(oqs_detail::cmplx_sqr(af), af * af, 1e-5f);
    CHECK_NEAR(oqs_detail::cmplx_abs(af), 5.0f, 1e-6f);
    CHECK_EQ(oqs_detail::cmplx_abs(cf(0.0f, 0.0f)), 0.0f);
    CHECK_NEAR(oqs_detail::cmplx_abs(cf(3e30f, 4e30f)) / 5e30f, 1.0f, 1e-6f);
    CHECK_NEAR(oqs_detail::cmplx_abs(cf(3e-30f, 4e-30f)) / 5e-30f, 1.0f, 1e-6f);
    CHECK(std::isinf(oqs_detail::cmplx_abs(cf(finf, fnan))));
    CHECK(std::isnan(oqs_detail::cmplx_abs(cf(fnan, 1.0f))));
    CHECK(oqs_detail::cmplx_abs_gt(bf, af));
    CHECK(!oqs_detail::cmplx_abs_gt(cf(0.0f, 0.0f), cf(0.0f, 0.0f)));
    CHECK(oqs_detail::cmplx_abs_gt(cf(3e30f, 4e30f), cf(3e30f, 0.0f)));
    CHECK_NEAR(oqs_detail::cmplx_inv(af), cf(1.0f, 0.0f) / af, 1e-6f);
    CHECK_NEAR(oqs_detail::cmplx_mul(cf(3e30f, 4e30f), oqs_detail::cmplx_inv(cf(3e30f, 4e30f))),
               cf(1.0f, 0.0f), 1e-6f);
    CHECK(std::isinf(oqs_detail::cmplx_inv(cf(0.0f, 0.0f)).real()));
    CHECK_EQ(oqs_detail::cmplx_inv(cf(finf, 1.0f)), cf(0.0f, 0.0f));
    CHECK(std::isnan(oqs_detail::cmplx_inv(cf(fnan, 1.0f)).real()));
    CHECK_NEAR(oqs_detail::cmplx_div(af, bf), af / bf, 1e-6f);
    CHECK_NEAR(oqs_detail::cmplx_div(cf(3e37f, 4e37f), cf(3e37f, 4e37f)), cf(1.0f, 0.0f), 1e-6f);
    CHECK_NEAR(oqs_detail::cmplx_div(cf(3e-42f, 4e-42f), cf(3e-42f, 4e-42f)), cf(1.0f, 0.0f), 1e-2f);
    CHECK_EQ(oqs_detail::cmplx_div(cf(0.0f, 0.0f), cf(3e30f, 4e30f)), cf(0.0f, 0.0f));
    CHECK_EQ(oqs_detail::cmplx_div(cf(1.0f, 2.0f), cf(finf, 0.0f)), cf(0.0f, 0.0f));
    CHECK(std::isnan(oqs_detail::cmplx_div(cf(finf, 0.0f), cf(finf, 0.0f)).real()));
    CHECK(std::isnan(oqs_detail::cmplx_div(cf(0.0f, 0.0f), cf(0.0f, 0.0f)).real()));
    CHECK(std::isinf(oqs_detail::cmplx_div(cf(1.0f, 2.0f), cf(0.0f, 0.0f)).real()));
    CHECK_NEAR(oqs_detail::cmplx_sqrt(cf(-3.0f, 4.0f)), std::sqrt(cf(-3.0f, 4.0f)), 1e-6f);
    CHECK_NEAR(oqs_detail::cmplx_sqrt(cf(3e30f, -4e30f)) / 1e15f,
               std::sqrt(cf(3.0f, -4.0f)), 1e-6f);
    CHECK_NEAR(oqs_detail::cmplx_sqrt(cf(-3e30f, 4e30f)) / 1e15f,
               std::sqrt(cf(-3.0f, 4.0f)), 1e-6f);
    CHECK_EQ(oqs_detail::cmplx_sqrt(cf(0.0f, 0.0f)), cf(0.0f, 0.0f));
    CHECK(std::isinf(oqs_detail::cmplx_sqrt(cf(1.0f, finf)).real()));
    CHECK_EQ(oqs_detail::cmplx_sqrt(cf(-finf, 1.0f)).real(), 0.0f);
    CHECK(std::isinf(oqs_detail::cmplx_sqrt(cf(finf, -1.0f)).real()));
    CHECK(std::isnan(oqs_detail::cmplx_sqrt(cf(fnan, 1.0f)).real()));
    CHECK_NEAR(oqs_detail::cmplx_cbrt(cf(-8.0f, 0.0f)),
               std::exp(std::log(cf(-8.0f, 0.0f)) / cf(3.0f, 0.0f)), 1e-6f);
    CHECK_NEAR(oqs_detail::cmplx_cbrt(cf(3.0f, -4.0f)),
               std::exp(std::log(cf(3.0f, -4.0f)) / cf(3.0f, 0.0f)), 1e-6f);
  }

  // --- 8c. Long double generic fallback helpers + full quartic<long double> complex solve ---
  {
    const cld al(3.0L, -4.0L), bl(-2.0L, 5.0L);
    CHECK_NEAR(oqs_detail::cmplx_scale(al, 2.0L), al * cld(2.0L, 0.0L), 1e-17L);
    CHECK_NEAR(oqs_detail::cmplx_div_real(al, 3.0L), al / cld(3.0L, 0.0L), 1e-17L);
    CHECK_NEAR(oqs_detail::cmplx_mul(al, bl), al * bl, 1e-16L);
    CHECK_NEAR(oqs_detail::cmplx_mul_acc(al, bl), al * bl, 1e-16L);
    CHECK_NEAR(oqs_detail::cmplx_sqr(al), al * al, 1e-16L);
    CHECK_NEAR(oqs_detail::cmplx_abs(al), 5.0L, 1e-17L);
    CHECK(oqs_detail::cmplx_abs_gt(bl, al));
    CHECK_NEAR(oqs_detail::cmplx_inv(al), cld(1.0L, 0.0L) / al, 1e-17L);
    CHECK_NEAR(oqs_detail::cmplx_div(al, bl), al / bl, 1e-17L);
    CHECK_NEAR(oqs_detail::cmplx_sqrt(al), std::sqrt(al), 1e-17L);
    CHECK_NEAR(oqs_detail::cmplx_cbrt(al), std::exp(std::log(al) / cld(3.0L, 0.0L)), 1e-17L);

    quartic<long double, cld, false> Qld;
    std::array<cld, 4> ex = {cld(1.5L, 2.5L), cld(-2.25L, 0.5L), cld(0.75L, -1.75L), cld(4.0L, 3.0L)};
    auto cl = qtest::coeffs_from_cmplx_roots<long double, cld>(ex);
    pvector<cld, 5> pv;
    pv << cl[0], cl[1], cl[2], cl[3], cl[4];
    Qld.set_coeff(pv);
    pvector<cld, 4> rld;
    Qld.find_roots(rld);
    CHECK(qtest::all_roots_finite<long double>(rld));
    CHECK_LE(qtest::max_root_rel_error<long double>(rld, ex), 1e-15L);
  }
}

// ============================================================================
// 9. 1M-Root Complex Stability Regression Test (S7 baseline match/beat)
// ============================================================================
TEST_CASE("cmplx_1m_root_stability") {
  static constexpr int kPerm[24][4] = {
      {0, 1, 2, 3}, {0, 1, 3, 2}, {0, 2, 1, 3}, {0, 2, 3, 1}, {0, 3, 1, 2}, {0, 3, 2, 1},
      {1, 0, 2, 3}, {1, 0, 3, 2}, {1, 2, 0, 3}, {1, 2, 3, 0}, {1, 3, 0, 2}, {1, 3, 2, 0},
      {2, 0, 1, 3}, {2, 0, 3, 1}, {2, 1, 0, 3}, {2, 1, 3, 0}, {2, 3, 0, 1}, {2, 3, 1, 0},
      {3, 0, 1, 2}, {3, 0, 2, 1}, {3, 1, 0, 2}, {3, 1, 2, 0}, {3, 2, 0, 1}, {3, 2, 1, 0}};

  quartic<double> Q;
  pvector<cd, 5> cpv;
  pvector<cd, 4> r;

  // 250,000 complex quartics = 1,000,000 roots in [-0.5, 0.5]^2
  const int N = 250000;
  std::mt19937_64 rng(77777ULL);
  std::uniform_real_distribution<double> u(-0.5, 0.5);
  long long nonfin = 0;
  long long gt12 = 0;
  long long gt10 = 0;

  for (int i = 0; i < N; ++i) {
    cld xr[4] = {
        cld(u(rng), u(rng)), cld(u(rng), u(rng)),
        cld(u(rng), u(rng)), cld(u(rng), u(rng))
    };
    cld s1 = -(xr[0] + xr[1] + xr[2] + xr[3]);
    cld s2 = xr[0] * xr[1] + (xr[0] + xr[1]) * (xr[2] + xr[3]) + xr[2] * xr[3];
    cld s3 = -xr[0] * xr[1] * (xr[2] + xr[3]) - xr[2] * xr[3] * (xr[0] + xr[1]);
    cld s4 = xr[0] * xr[1] * xr[2] * xr[3];
    cpv.v[0] = cd(static_cast<double>(s4.real()), static_cast<double>(s4.imag()));
    cpv.v[1] = cd(static_cast<double>(s3.real()), static_cast<double>(s3.imag()));
    cpv.v[2] = cd(static_cast<double>(s2.real()), static_cast<double>(s2.imag()));
    cpv.v[3] = cd(static_cast<double>(s1.real()), static_cast<double>(s1.imag()));
    cpv.v[4] = cd(1.0, 0.0);

    Q.set_coeff(cpv);
    Q.find_roots(r);

    bool ok = true;
    for (int k = 0; k < 4; ++k) {
      if (!std::isfinite(r.v[k].real()) || !std::isfinite(r.v[k].imag())) {
        nonfin++;
        ok = false;
      }
    }
    if (!ok) continue;

    cd ex[4];
    for (int k = 0; k < 4; ++k) {
      ex[k] = cd(static_cast<double>(xr[k].real()), static_cast<double>(xr[k].imag()));
    }
    int best = 0;
    double vmin = std::numeric_limits<double>::infinity();
    for (int p = 0; p < 24; ++p) {
      double v = 0.0;
      for (int k = 0; k < 4; ++k) {
        double ae = std::abs(ex[k]);
        double d = std::abs(r.v[kPerm[p][k]] - ex[k]);
        v += (ae == 0.0) ? d : (d / ae);
      }
      if (v < vmin) {
        vmin = v;
        best = p;
      }
    }
    for (int k = 0; k < 4; ++k) {
      double ae = std::abs(ex[k]);
      double d = std::abs(r.v[kPerm[best][k]] - ex[k]);
      double err = (ae == 0.0) ? d : (d / ae);
      if (err > 1e-12) gt12++;
      if (err > 1e-10) gt10++;
    }
  }

  const double f12 = static_cast<double>(gt12) / (4.0 * N);
  CHECK_EQ(nonfin, 0LL);
  CHECK_EQ(gt10, 0LL);
  CHECK_LE(f12, 6.0e-6);  // S7 baseline: 5.0e-6 (5 / 1,000,000 roots)
}

// ============================================================================
// 10. Targeted Coverage: Extreme Complex c4 Fallbacks & handle_inf_cmplx Edges
// ============================================================================
TEST_CASE("cmplx_coverage_edge_branches") {
  // 1. Static & dynamic set_coeff extreme complex c4 (inv_c4 overflow/underflow -> cmplx_div fallback)
  {
    const std::array<cd, 4> exact = {
        cd(1.0, 1.0), cd(-2.0, 0.5), cd(0.5, -1.5), cd(2.0, -0.25)
    };
    auto base = qtest::coeffs_from_cmplx_roots<double>(exact);

    // 1e-309 overflows 1/c4 (> DBL_MAX) while preserving ~50 bits of mantissa precision
    const cd scales[] = {cd(1e-309, 0.0), cd(1e305, 1e305)};
    for (const cd& sc : scales) {
      // Static quartic
      quartic<double, cd, false> Qs;
      pvector<cd, 5> cs;
      for (int i = 0; i < 5; ++i) cs[i] = base[i] * sc;
      Qs.set_coeff(cs);
      pvector<cd, 4> rs;
      Qs.find_roots(rs);
      CHECK(qtest::all_roots_finite<double>(rs));
      CHECK_LE(qtest::max_root_rel_error<double>(rs, exact), 1e-11);

      // Dynamic quartic
      quartic<double, cd, true> Qd;
      pvector<cd, -1> cdy(5);
      for (int i = 0; i < 5; ++i) cdy[i] = base[i] * sc;
      Qd.set_coeff(cdy);
      pvector<cd, -1> rdy(4);
      Qd.find_roots(rdy);
      CHECK(qtest::all_roots_finite<double>(rdy));
      CHECK_LE(qtest::max_root_rel_error<double>(rdy, exact), 1e-11);
    }
  }

  // 2. White-box solve_cubic_handle_inf_cmplx branches (real Ar==0, real isinf(denom),
  //    complex |R|>|Q|, complex |Q|>=|R|, A==0, asol[2] max, and long double non-IEEE path)
  {
    quartic<double, cd> Q;
    cd sol(1.0, 1.0);
    // Real-only zero and subnormal Q (Ar == 0 -> Br = 0)
    QuarticTestAccess::solve_cubic_handle_inf_cmplx(Q, cd(0.0, 0.0), cd(0.0, 0.0), sol);
    CHECK_EQ(sol.real(), 0.0);
    CHECK_EQ(sol.imag(), 0.0);
    sol = cd(1.0, 1.0);
    QuarticTestAccess::solve_cubic_handle_inf_cmplx(Q, cd(3e-320, 0.0), cd(0.0, 0.0), sol);
    CHECK(std::isfinite(sol.real()) && std::isfinite(sol.imag()));
    CHECK_LE(std::abs(sol), 1e-159);

    // Zero depressed cubic (A == 0 -> B = 0 in solve_cubic_depressed_cmplx)
    sol = cd(1.0, 1.0);
    QuarticTestAccess::solve_cubic_depressed_cmplx(Q, cd(0.0, 0.0), cd(0.0, 0.0), sol);
    CHECK_EQ(sol.real(), 0.0);
    CHECK_EQ(sol.imag(), 0.0);

    // cmplx_cbrt_double_normal rounding clamp (t = ar/r > 1.0)
    {
      cd zc = oqs_detail::cmplx_cbrt_double_normal(1.0, 0.0, std::nextafter(1.0, 0.0));
      CHECK_NEAR(zc.real(), 1.0, 1e-14);
      CHECK_NEAR(zc.imag(), 0.0, 1e-14);
    }

    // Real-only huge negative Q
    QuarticTestAccess::solve_cubic_handle_inf_cmplx(Q, cd(3e200, 0.0), cd(2e200, 0.0), sol);
    CHECK(std::isfinite(sol.real()) && std::isfinite(sol.imag()));
    CHECK_NEAR(sol.real(), -2.0 / 3.0, 1e-12);

    // Complex |R| > |Q| and |Q| >= |R| across multiple phases (exercises asol[0..2] selection)
    const double angles[] = {0.3, 1.1, 2.2, 3.5, 4.7, 5.8};
    for (double th : angles) {
      cd b1 = std::polar(1e120, th);
      cd c1 = std::polar(1e200, 2.0 * th + 0.5);  // |R| > |Q|
      QuarticTestAccess::solve_cubic_handle_inf_cmplx(Q, b1, c1, sol);
      CHECK(std::isfinite(sol.real()) && std::isfinite(sol.imag()));

      cd b2 = std::polar(1e200, th);
      cd c2 = std::polar(1e120, th + 1.0);  // |Q| >= |R|
      QuarticTestAccess::solve_cubic_handle_inf_cmplx(Q, b2, c2, sol);
      CHECK(std::isfinite(sol.real()) && std::isfinite(sol.imag()));
    }

    // Complex non-IEEE (long double) path inside handle_inf_cmplx
    quartic<long double, cld> Ql;
    cld soll(0.0L, 0.0L);
    QuarticTestAccess::solve_cubic_handle_inf_cmplx(Ql, cld(1e200L, 2e200L), cld(3e250L, -1e250L), soll);
    CHECK(std::isfinite(static_cast<double>(soll.real())) &&
          std::isfinite(static_cast<double>(soll.imag())));
    QuarticTestAccess::solve_cubic_handle_inf_cmplx(Ql, cld(3e250L, -2e250L), cld(1e200L, 1e200L), soll);
    CHECK(std::isfinite(static_cast<double>(soll.real())) &&
          std::isfinite(static_cast<double>(soll.imag())));
  }

  // 3. White-box calc_phi0_cmplx with scaled = 1, plus ah > maxtt branch
  {
    quartic<double, cd> Q;
    cd phi0(0.0, 0.0);
    QuarticTestAccess::calc_phi0_cmplx(Q, cd(0.0, 0.0), cd(1e202, 0.0),
                                       cd(0.0, 0.0), cd(1e304, -1e303), phi0, 1);
    CHECK(std::isfinite(phi0.real()) && std::isfinite(phi0.imag()));

    // Trigger ah > maxtt in phi0 NR residual scaling
    QuarticTestAccess::calc_phi0_cmplx(Q, cd(1e-2, 1e-2), cd(1e-2, -1e-2),
                                       cd(1e-1, 2e-1), cd(1e-3, -1e-3), phi0, 0);
    CHECK(std::isfinite(phi0.real()) && std::isfinite(phi0.imag()));
  }

  // 4. Complex Case 3 |bcx1| > |dcx1| branch (dcx1 = d / bcx1)
  {
    quartic<double, cd> Q;
    Q.set_check_always_d20(true);
    // (x^2 + 2x + (7+i))(x^2 + 2x + (3+i)) = x^4 + 4x^3 + (14+2i)x^2 + (20+4i)x + (20+10i)
    pvector<cd, 5> c;
    c << cd(20.0, 10.0), cd(20.0, 4.0), cd(14.0, 2.0), cd(4.0, 0.0), cd(1.0, 0.0);
    Q.set_coeff(c);
    pvector<cd, 4> r;
    Q.find_roots(r);
    CHECK(qtest::all_roots_finite<double>(r));
    std::array<cd, 5> cc = {c[0], c[1], c[2], c[3], c[4]};
    CHECK_LE(qtest::vieta_backward_error<double>(cc, r), 1e-12);
  }

  // 5. Float complex fast paths & handle_inf_cmplx (d==0, biquadratic, scaled quadratic, handle_inf)
  {
    using cf = std::complex<float>;
    quartic<float, cf> Qf;
    pvector<cf, 5> c;
    pvector<cf, 4> r;

    // d == 0 with c != 0: x*(x - (1+i))*(x + (2-i))*(x - (0.5-0.5i))
    const std::array<cf, 4> ex_d0 = {cf(0.0f, 0.0f), cf(1.0f, 1.0f), cf(-2.0f, 1.0f), cf(0.5f, -0.5f)};
    auto cd0 = qtest::coeffs_from_cmplx_roots<float>(ex_d0);
    for (int i = 0; i < 5; ++i) c[i] = cd0[i];
    c[0] = cf(0.0f, 0.0f);
    Qf.set_coeff(c);
    Qf.find_roots(r);
    CHECK(qtest::all_roots_finite<float>(r));
    CHECK_LE(qtest::max_root_rel_error<float>(r, ex_d0), 1e-4f);

    // Biquadratic: x^4 + (2+i)x^2 + (1-2i) = 0
    c << cf(1.0f, -2.0f), cf(0.0f, 0.0f), cf(2.0f, 1.0f), cf(0.0f, 0.0f), cf(1.0f, 0.0f);
    Qf.set_coeff(c);
    Qf.find_roots(r);
    CHECK(qtest::all_roots_finite<float>(r));
    std::array<cf, 5> cbi = {c[0], c[1], c[2], c[3], c[4]};
    CHECK_LE(qtest::vieta_backward_error<float>(cbi, r), 1e-4f);

    // Scaled complex quadratic in float (d==0, c==0, huge b -> oqs_solve_quadratic_cmplx_safe scaling)
    c << cf(0.0f, 0.0f), cf(0.0f, 0.0f), cf(1e25f, -1e25f), cf(1e22f, 1e22f), cf(1.0f, 0.0f);
    Qf.set_coeff(c);
    Qf.find_roots(r);
    CHECK(qtest::all_roots_finite<float>(r));

    // handle_inf_cmplx in float for |R| > |Q| and |Q| >= |R|
    cf solf(0.0f, 0.0f);
    QuarticTestAccess::solve_cubic_handle_inf_cmplx(Qf, cf(1e15f, 2e15f), cf(3e25f, -1e25f), solf);
    CHECK(std::isfinite(solf.real()) && std::isfinite(solf.imag()));
    QuarticTestAccess::solve_cubic_handle_inf_cmplx(Qf, cf(3e25f, -2e25f), cf(1e15f, 1e15f), solf);
    CHECK(std::isfinite(solf.real()) && std::isfinite(solf.imag()));
  }
}

int main(int argc, char** argv) {
  return qtest::run_all(argc, argv);
}
