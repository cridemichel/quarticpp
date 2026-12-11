#include "test_datasets.hpp"
#include "../quartic_batch_omp.hpp"

#include <chrono>
#include <cmath>
#include <cstring>
#include <iomanip>
#include <random>
#include <vector>

using cd = std::complex<double>;
using cld = std::complex<long double>;

namespace {

struct BatchCmplxBuffers {
  std::vector<double> ar, ai, br, bi, cr, ci, dr, di;
  std::vector<double> re[4], im[4];

  explicit BatchCmplxBuffers(std::size_t n)
      : ar(n, 0.0), ai(n, 0.0), br(n, 0.0), bi(n, 0.0),
        cr(n, 0.0), ci(n, 0.0), dr(n, 0.0), di(n, 0.0) {
    for (int k = 0; k < 4; ++k) {
      re[k].assign(n, 0.0);
      im[k].assign(n, 0.0);
    }
  }

  void set_poly(std::size_t idx, cd a, cd b, cd c, cd d) {
    ar[idx] = a.real();
    ai[idx] = a.imag();
    br[idx] = b.real();
    bi[idx] = b.imag();
    cr[idx] = c.real();
    ci[idx] = c.imag();
    dr[idx] = d.real();
    di[idx] = d.imag();
  }

  pvector<cd, 4> get_roots(std::size_t idx) const {
    pvector<cd, 4> r;
    for (int k = 0; k < 4; ++k) {
      r.v[k] = cd(re[k][idx], im[k][idx]);
    }
    return r;
  }

  void solve() {
    solve_batch_cmplx_double(ar.size(),
                             ar.data(), ai.data(), br.data(), bi.data(),
                             cr.data(), ci.data(), dr.data(), di.data(),
                             re[0].data(), re[1].data(), re[2].data(), re[3].data(),
                             im[0].data(), im[1].data(), im[2].data(), im[3].data());
  }

  void solve_ptr_overload() {
    double* re_ptrs[4] = {re[0].data(), re[1].data(), re[2].data(), re[3].data()};
    double* im_ptrs[4] = {im[0].data(), im[1].data(), im[2].data(), im[3].data()};
    solve_batch_cmplx_double(ar.size(),
                             ar.data(), ai.data(), br.data(), bi.data(),
                             cr.data(), ci.data(), dr.data(), di.data(),
                             re_ptrs, im_ptrs);
  }

  std::size_t solve_with_stats() {
    std::size_t fb = 0;
    oqs_batch_cmplx_detail::solve_batch_cmplx_double_impl<true>(
        ar.size(),
        ar.data(), ai.data(), br.data(), bi.data(),
        cr.data(), ci.data(), dr.data(), di.data(),
        re[0].data(), re[1].data(), re[2].data(), re[3].data(),
        im[0].data(), im[1].data(), im[2].data(), im[3].data(),
        &fb);
    return fb;
  }
};

pvector<cd, 4> solve_scalar_cmplx_ref(cd a, cd b, cd c, cd d) {
  quartic<double> Q;
  pvector<cd, 5> cpv;
  cpv << d, c, b, a, cd(1.0, 0.0);
  Q.set_coeff(cpv);
  pvector<cd, 4> r;
  Q.find_roots(r);
  return r;
}

std::array<cd, 4> monic_from_cmplx_roots_ld(const std::array<cld, 4>& xr) {
  cld s1 = -(xr[0] + xr[1] + xr[2] + xr[3]);
  cld s2 = xr[0] * xr[1] + (xr[0] + xr[1]) * (xr[2] + xr[3]) + xr[2] * xr[3];
  cld s3 = -xr[0] * xr[1] * (xr[2] + xr[3]) - xr[2] * xr[3] * (xr[0] + xr[1]);
  cld s4 = xr[0] * xr[1] * xr[2] * xr[3];
  return {
      cd(static_cast<double>(s1.real()), static_cast<double>(s1.imag())),
      cd(static_cast<double>(s2.real()), static_cast<double>(s2.imag())),
      cd(static_cast<double>(s3.real()), static_cast<double>(s3.imag())),
      cd(static_cast<double>(s4.real()), static_cast<double>(s4.imag())),
  };
}

void cmplx_vieta_rel_errors_4(cd a, cd b, cd c, cd d, const cd r[4], double es[4]) {
  const cd ra = -(r[0] + r[1] + r[2] + r[3]);
  const cd rb = r[0] * r[1] + (r[0] + r[1]) * (r[2] + r[3]) + r[2] * r[3];
  const cd rc = -r[0] * r[1] * (r[2] + r[3]) - r[2] * r[3] * (r[0] + r[1]);
  const cd rd = r[0] * r[1] * r[2] * r[3];
  const double floor_val = 1e-300;
  es[0] = std::abs(ra - a) / std::max(std::abs(a), floor_val);
  es[1] = std::abs(rb - b) / std::max(std::abs(b), floor_val);
  es[2] = std::abs(rc - c) / std::max(std::abs(c), floor_val);
  es[3] = std::abs(rd - d) / std::max(std::abs(d), floor_val);
}

struct CmplxSampleBatch {
  std::vector<double> ar, ai, br, bi, cr, ci, dr, di;
  std::vector<std::array<cd, 4>> exact_roots;
  bool has_exact_roots = false;
};

// Complex benchmark datasets:
//   cid = 0 (C1): 4 complex roots in [-0.5, 0.5]^2
//   cid = 1 (C2): 4 complex roots in [-0.5e6, 0.5e6]^2 (wide)
//   cid = 2 (C3): random monic complex coefficients in [-0.5, 0.5]^2 (Vieta)
CmplxSampleBatch generate_cmplx_sample(int cid, std::size_t n, uint64_t seed) {
  CmplxSampleBatch out;
  out.ar.resize(n); out.ai.resize(n);
  out.br.resize(n); out.bi.resize(n);
  out.cr.resize(n); out.ci.resize(n);
  out.dr.resize(n); out.di.resize(n);
  out.has_exact_roots = (cid < 2);
  if (out.has_exact_roots) out.exact_roots.resize(n);

  std::mt19937_64 rng(seed + static_cast<uint64_t>(cid) * 1009ULL);
  std::uniform_real_distribution<double> u(-0.5, 0.5);

  for (std::size_t i = 0; i < n; ++i) {
    if (cid < 2) {
      const double scale = (cid == 0) ? 1.0 : 1e6;
      std::array<cld, 4> xr = {
          cld(u(rng) * scale, u(rng) * scale),
          cld(u(rng) * scale, u(rng) * scale),
          cld(u(rng) * scale, u(rng) * scale),
          cld(u(rng) * scale, u(rng) * scale),
      };
      auto m = monic_from_cmplx_roots_ld(xr);
      out.ar[i] = m[0].real(); out.ai[i] = m[0].imag();
      out.br[i] = m[1].real(); out.bi[i] = m[1].imag();
      out.cr[i] = m[2].real(); out.ci[i] = m[2].imag();
      out.dr[i] = m[3].real(); out.di[i] = m[3].imag();
      for (int k = 0; k < 4; ++k) {
        out.exact_roots[i][k] = cd(static_cast<double>(xr[k].real()),
                                   static_cast<double>(xr[k].imag()));
      }
    } else {
      out.ar[i] = u(rng); out.ai[i] = u(rng);
      out.br[i] = u(rng); out.bi[i] = u(rng);
      out.cr[i] = u(rng); out.ci[i] = u(rng);
      out.dr[i] = u(rng); out.di[i] = u(rng);
    }
  }
  return out;
}

}  // namespace

// ============================================================================
// 1. Direct Unit Tests for 4-Wide AVX2 Complex Math Primitives
// ============================================================================
TEST_CASE("cmplx_batch_avx2_math_primitives") {
#if defined(__AVX2__)
  using namespace oqs_batch_cmplx_detail;

  const __m256d v_zero = _mm256_setzero_pd();
  const __m256d v_all = _mm256_cmp_pd(v_zero, v_zero, _CMP_EQ_OQ);

  auto load_c = [](const cd x[4], CmplxPd& out) {
    double re[4] = {x[0].real(), x[1].real(), x[2].real(), x[3].real()};
    double im[4] = {x[0].imag(), x[1].imag(), x[2].imag(), x[3].imag()};
    out.re = _mm256_loadu_pd(re);
    out.im = _mm256_loadu_pd(im);
  };
  auto store_c = [](const CmplxPd& v, cd out[4]) {
    double re[4], im[4];
    _mm256_storeu_pd(re, v.re);
    _mm256_storeu_pd(im, v.im);
    for (int k = 0; k < 4; ++k) out[k] = cd(re[k], im[k]);
  };

  // mul, mul_acc, sqr, inv, div, abs
  {
    const cd a[4] = {cd(3.5, -2.25), cd(-1.25, 4.0), cd(1.0 + std::ldexp(1.0, -30), 1.0), cd(0.0, -5.0)};
    const cd b[4] = {cd(-1.75, 4.5), cd(2.0, -3.0), cd(1.0, -1.0), cd(3.0, 4.0)};
    CmplxPd va, vb, tmp;
    load_c(a, va);
    load_c(b, vb);

    cd out[4];
    tmp = cmplx_mul(va, vb);
    store_c(tmp, out);
    for (int k = 0; k < 4; ++k) CHECK_NEAR(out[k], a[k] * b[k], 1e-14);

    tmp = cmplx_mul_acc(va, vb);
    store_c(tmp, out);
    for (int k = 0; k < 4; ++k) CHECK_NEAR(out[k], a[k] * b[k], 1e-14);

    tmp = cmplx_sqr(va);
    store_c(tmp, out);
    for (int k = 0; k < 4; ++k) CHECK_NEAR(out[k], a[k] * a[k], 1e-14);

    __m256d fb = v_zero;
    tmp = cmplx_inv(vb, v_all, fb);
    store_c(tmp, out);
    CHECK_EQ(_mm256_movemask_pd(fb), 0);
    for (int k = 0; k < 4; ++k) CHECK_NEAR(out[k], cd(1.0, 0.0) / b[k], 1e-14);

    fb = v_zero;
    tmp = cmplx_div(va, vb, v_all, fb);
    store_c(tmp, out);
    CHECK_EQ(_mm256_movemask_pd(fb), 0);
    for (int k = 0; k < 4; ++k) CHECK_NEAR(out[k], a[k] / b[k], 1e-14);

    fb = v_zero;
    double abs_out[4];
    _mm256_storeu_pd(abs_out, cmplx_abs(va, v_all, fb));
    CHECK_EQ(_mm256_movemask_pd(fb), 0);
    for (int k = 0; k < 4; ++k) CHECK_NEAR(abs_out[k], std::abs(a[k]), 1e-14);

    // Fallback mask triggering on zero/extreme denominators in cmplx_inv / cmplx_div / cmplx_abs
    const cd bad[4] = {cd(1.0, 2.0), cd(0.0, 0.0), cd(1e200, 1e200), cd(1e-200, -1e-200)};
    CmplxPd vbad;
    load_c(bad, vbad);
    fb = v_zero;
    (void)cmplx_inv(vbad, v_all, fb);
    CHECK_EQ(_mm256_movemask_pd(fb), 0xE);  // lanes 1, 2, 3 set; lane 0 clean

    fb = v_zero;
    (void)cmplx_div(va, vbad, v_all, fb);
    CHECK_EQ(_mm256_movemask_pd(fb), 0xE);

    fb = v_zero;
    (void)cmplx_abs(vbad, v_all, fb);
    CHECK_EQ(_mm256_movemask_pd(fb), 0xC);  // lanes 2, 3 set; zero (lane 1) & normal (lane 0) ok
  }

  // cmplx_sqrt: all 4 quadrants, axes, negative real axis (+-0), zero, extreme fallback
  {
    const cd sq_in[8] = {
        cd(3.0, 4.0), cd(-3.0, 4.0), cd(-3.0, -4.0), cd(3.0, -4.0),
        cd(9.0, 0.0), cd(-9.0, +0.0), cd(-9.0, -0.0), cd(0.0, 0.0),
    };
    for (int b = 0; b < 8; b += 4) {
      __m256d fb = v_zero;
      cd out[4];
      CmplxPd vin, vout;
      load_c(&sq_in[b], vin);
      vout = cmplx_sqrt(vin, v_all, fb);
      store_c(vout, out);
      CHECK_EQ(_mm256_movemask_pd(fb), 0);
      for (int k = 0; k < 4; ++k) {
        cd ref = std::sqrt(sq_in[b + k]);
        double scale = std::max(std::abs(ref), 1.0);
        CHECK_LE(std::abs(out[k] - ref) / scale, 1e-14);
      }
      if (b == 4) {
        CHECK(out[1].imag() > 0.0);
        CHECK(out[2].imag() < 0.0);
        CHECK_EQ(out[3], cd(0.0, 0.0));
      }
    }
    const cd sq_ext[4] = {cd(1.0, 1.0), cd(1e200, 0.0), cd(1e-200, 0.0), cd(0.0, 8.0)};
    __m256d fb = v_zero;
    CmplxPd vext;
    load_c(sq_ext, vext);
    (void)cmplx_sqrt(vext, v_all, fb);
    CHECK_EQ(_mm256_movemask_pd(fb), 0x6);  // lanes 1, 2 flagged
  }

  // cmplx_cbrt: all quadrants, negative real axis, zero, and 200-decade random sweep
  {
    auto cbrt_ref_ld = [](cd w) -> cd {
      if (w == cd(0.0, 0.0)) return cd(0.0, 0.0);
      long double wr = static_cast<long double>(w.real());
      long double wi = static_cast<long double>(w.imag());
      long double r = std::cbrt(std::hypot(wr, wi));
      long double ang = std::atan2(wi, wr) / 3.0L;
      return cd(static_cast<double>(r * std::cos(ang)), static_cast<double>(r * std::sin(ang)));
    };
    const cd cb_spec[8] = {
        cd(8.0, 0.0), cd(-8.0, +0.0), cd(-8.0, -0.0), cd(0.0, 0.0),
        cd(3.0, 4.0), cd(-3.0, 4.0), cd(-3.0, -4.0), cd(3.0, -4.0),
    };
    for (int b = 0; b < 8; b += 4) {
      __m256d fb = v_zero;
      cd out[4];
      CmplxPd vin, vout;
      load_c(&cb_spec[b], vin);
      vout = cmplx_cbrt(vin, v_all, fb);
      store_c(vout, out);
      CHECK_EQ(_mm256_movemask_pd(fb), 0);
      for (int k = 0; k < 4; ++k) {
        cd ref = cbrt_ref_ld(cb_spec[b + k]);
        double scale = std::max(std::abs(ref), 1.0);
        CHECK_LE(std::abs(out[k] - ref) / scale, 2e-15);
      }
    }

    std::mt19937_64 rng(717171ULL);
    std::uniform_real_distribution<double> u_ang(-3.14159265358979323846, 3.14159265358979323846);
    std::uniform_real_distribution<double> u_exp(-100.0, 100.0);
    for (int i = 0; i < 200; ++i) {
      cd in4[4], out4[4];
      for (int k = 0; k < 4; ++k) {
        in4[k] = std::polar(std::pow(10.0, u_exp(rng)), u_ang(rng));
      }
      __m256d fb = v_zero;
      CmplxPd vin, vout;
      load_c(in4, vin);
      vout = cmplx_cbrt(vin, v_all, fb);
      store_c(vout, out4);
      CHECK_EQ(_mm256_movemask_pd(fb), 0);
      for (int k = 0; k < 4; ++k) {
        cd ref = cbrt_ref_ld(in4[k]);
        CHECK_LE(std::abs(out4[k] - ref) / std::abs(ref), 2e-15);
      }
    }

    const cd cb_ext[4] = {cd(1.0, -2.0), cd(1e200, 0.0), cd(0.0, 1e-200), cd(-8.0, 1.0)};
    __m256d fb = v_zero;
    CmplxPd vext;
    load_c(cb_ext, vext);
    (void)cmplx_cbrt(vext, v_all, fb);
    CHECK_EQ(_mm256_movemask_pd(fb), 0x6);
  }
#else
  CHECK(true);
#endif
}

// ============================================================================
// 2. Arbitrary Sizes, Constexpr N=24, Pointer Overload, Unaligned & Aliasing
// ============================================================================
TEST_CASE("cmplx_batch_sizes_overloads_unaligned_and_aliasing") {
  // N = 0 no-op safety (both overloads and TrackStats with null/non-null)
  solve_batch_cmplx_double(0, nullptr, nullptr, nullptr, nullptr,
                           nullptr, nullptr, nullptr, nullptr,
                           nullptr, nullptr, nullptr, nullptr,
                           nullptr, nullptr, nullptr, nullptr);
  double* null4[4] = {nullptr, nullptr, nullptr, nullptr};
  solve_batch_cmplx_double(0, nullptr, nullptr, nullptr, nullptr,
                           nullptr, nullptr, nullptr, nullptr,
                           null4, null4);
  std::size_t fb0 = 99;
  oqs_batch_cmplx_detail::solve_batch_cmplx_double_impl<true>(
      0, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
      nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &fb0);
  CHECK_EQ(fb0, static_cast<std::size_t>(0));
  oqs_batch_cmplx_detail::solve_batch_cmplx_double_impl<true>(
      0, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
      nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);

  // Compile-time constant N = 24 (guards -Waggressive-loop-optimizations)
  {
    constexpr std::size_t kN24 = 24;
    double ar[kN24], ai[kN24], br[kN24], bi[kN24], cr[kN24], ci[kN24], dr[kN24], di[kN24];
    double re[4][kN24], im[4][kN24];
    std::mt19937_64 rng(242424ULL);
    std::uniform_real_distribution<double> u(-3.0, 3.0);
    std::array<cd, 4> ref24[kN24];

    for (std::size_t i = 0; i < kN24; ++i) {
      cd a(u(rng), u(rng)), b(u(rng), u(rng)), c(u(rng), u(rng)), d(u(rng), u(rng));
      ar[i] = a.real(); ai[i] = a.imag();
      br[i] = b.real(); bi[i] = b.imag();
      cr[i] = c.real(); ci[i] = c.imag();
      dr[i] = d.real(); di[i] = d.imag();
      auto rref = solve_scalar_cmplx_ref(a, b, c, d);
      for (int k = 0; k < 4; ++k) ref24[i][k] = rref.v[k];
    }

    solve_batch_cmplx_double(kN24, ar, ai, br, bi, cr, ci, dr, di,
                             re[0], re[1], re[2], re[3],
                             im[0], im[1], im[2], im[3]);

    for (std::size_t i = 0; i < kN24; ++i) {
      pvector<cd, 4> got;
      for (int k = 0; k < 4; ++k) got.v[k] = cd(re[k][i], im[k][i]);
      CHECK(qtest::all_roots_finite<double>(got));
      CHECK_LE(qtest::max_root_rel_error<double>(got, ref24[i]), 1e-11);
    }
  }

  // Arbitrary sizes: 1, 2, 3, 4, 5, 7, 16, 63, 64, 1025
  const std::size_t sizes[] = {1, 2, 3, 4, 5, 7, 16, 63, 64, 1025};
  std::mt19937_64 rng(90019001ULL);
  std::uniform_real_distribution<double> u(-5.0, 5.0);

  for (std::size_t n : sizes) {
    BatchCmplxBuffers buf(n);
    std::vector<std::array<cd, 4>> ref_roots(n);
    for (std::size_t i = 0; i < n; ++i) {
      cd a(u(rng), u(rng)), b(u(rng), u(rng)), c(u(rng), u(rng)), d(u(rng), u(rng));
      buf.set_poly(i, a, b, c, d);
      auto r_sc = solve_scalar_cmplx_ref(a, b, c, d);
      for (int k = 0; k < 4; ++k) ref_roots[i][k] = r_sc.v[k];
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
    CHECK_LE(worst_err, 1e-10);
  }

  // Unaligned (+1 double) buffers + full in-place aliasing (re0..3 == ar..dr, im0..3 == ai..di)
  // including fallback lanes inside the aliased vector!
  {
    const std::size_t n = 13;
    std::vector<double> ar(n + 1), ai(n + 1), br(n + 1), bi(n + 1);
    std::vector<double> cr(n + 1), ci(n + 1), dr(n + 1), di(n + 1);
    std::vector<std::array<cd, 4>> expected(n);

    for (std::size_t i = 0; i < n; ++i) {
      cd a(u(rng), u(rng)), b(u(rng), u(rng)), c(u(rng), u(rng)), d(u(rng), u(rng));
      if (i == 4) {
        // Biquadratic fallback lane inside vector 1 (lanes 4..7)
        a = cd(0.0, 0.0);
        b = cd(1.0, 2.0);
        c = cd(0.0, 0.0);
        d = cd(3.0, -4.0);
      } else if (i == 9) {
        // d == 0 fallback lane inside vector 2 (lanes 8..11)
        d = cd(0.0, 0.0);
      }
      ar[i + 1] = a.real(); ai[i + 1] = a.imag();
      br[i + 1] = b.real(); bi[i + 1] = b.imag();
      cr[i + 1] = c.real(); ci[i + 1] = c.imag();
      dr[i + 1] = d.real(); di[i + 1] = d.imag();
      auto r_sc = solve_scalar_cmplx_ref(a, b, c, d);
      for (int k = 0; k < 4; ++k) expected[i][k] = r_sc.v[k];
    }

    solve_batch_cmplx_double(n,
                             ar.data() + 1, ai.data() + 1, br.data() + 1, bi.data() + 1,
                             cr.data() + 1, ci.data() + 1, dr.data() + 1, di.data() + 1,
                             ar.data() + 1, br.data() + 1, cr.data() + 1, dr.data() + 1,
                             ai.data() + 1, bi.data() + 1, ci.data() + 1, di.data() + 1);

    for (std::size_t i = 0; i < n; ++i) {
      pvector<cd, 4> got;
      got.v[0] = cd(ar[i + 1], ai[i + 1]);
      got.v[1] = cd(br[i + 1], bi[i + 1]);
      got.v[2] = cd(cr[i + 1], ci[i + 1]);
      got.v[3] = cd(dr[i + 1], di[i + 1]);
      CHECK(qtest::all_roots_finite<double>(got));
      CHECK_LE(qtest::max_root_rel_error<double>(got, expected[i]), 1e-11);
    }
  }
}

// ============================================================================
// 3. Edge Cases, Extreme 1e+-150 in All 4 Lane Positions, & Internal Branches
// ============================================================================
TEST_CASE("cmplx_batch_edge_cases_and_mixed_lane_positions") {
  struct EdgeSpec {
    const char* label;
    std::array<cd, 4> coeffs;  // a, b, c, d
    std::array<cd, 4> expected;
    bool has_expected;
    double tol;
    bool check_vieta;
  };

  auto from_roots = [](const char* label, const std::array<cld, 4>& xr, double tol, bool vieta) -> EdgeSpec {
    auto m = monic_from_cmplx_roots_ld(xr);
    std::array<cd, 4> ex;
    for (int k = 0; k < 4; ++k) {
      ex[k] = cd(static_cast<double>(xr[k].real()), static_cast<double>(xr[k].imag()));
    }
    return {label, m, ex, true, tol, vieta};
  };

  std::vector<EdgeSpec> edges;
  edges.push_back(from_roots("general_non_conjugate",
                 {cld(10.0L, 1.0L), cld(1.0L, 10.0L), cld(-1.0L, 0.1L), cld(2.0L, -0.001L)}, 1e-12, true));
  edges.push_back(from_roots("widely_spread_complex",
                 {cld(1e9L, 2e8L), cld(-3e5L, 4e5L), cld(10.0L, -20.0L), cld(1e-3L, 2e-3L)}, 1e-11, true));
  edges.push_back(from_roots("clustered_complex",
                 {cld(2.003L, 1.001L), cld(2.002L, 1.002L), cld(2.001L, 1.003L), cld(2.0L, 1.0L)}, 1e-5, true));
  edges.push_back(from_roots("quadruple_complex_root",
                 {cld(3.0L, -4.0L), cld(3.0L, -4.0L), cld(3.0L, -4.0L), cld(3.0L, -4.0L)}, 1e-3, true));
  edges.push_back(from_roots("triple_plus_small_complex",
                 {cld(100.0L, 50.0L), cld(100.0L, 50.0L), cld(100.0L, 50.0L), cld(1e-6L, -2e-6L)}, 1e-3, true));
  edges.push_back(from_roots("two_double_complex_roots",
                 {cld(1.0L, 2.0L), cld(1.0L, 2.0L), cld(-3.0L, 4.0L), cld(-3.0L, 4.0L)}, 1e-6, true));
  edges.push_back(from_roots("purely_imaginary_roots",
                 {cld(0.0L, 1.0L), cld(0.0L, 3.0L), cld(0.0L, -2.0L), cld(0.0L, 5.0L)}, 1e-12, true));
  edges.push_back(from_roots("all_real_via_cmplx",
                 {cld(1.0L, 0.0L), cld(2.0L, 0.0L), cld(3.0L, 0.0L), cld(4.0L, 0.0L)}, 1e-13, true));
  edges.push_back(from_roots("d_zero_single",
                 {cld(0.0L, 0.0L), cld(1.0L, 2.0L), cld(-3.0L, 1.5L), cld(2.0L, -4.0L)}, 1e-12, true));
  edges.push_back(from_roots("d_zero_double",
                 {cld(0.0L, 0.0L), cld(0.0L, 0.0L), cld(2.0L, -3.0L), cld(-1.0L, 5.0L)}, 1e-13, true));
  edges.push_back({"x4_zero",
       {cd(0.0, 0.0), cd(0.0, 0.0), cd(0.0, 0.0), cd(0.0, 0.0)},
       {cd(0.0, 0.0), cd(0.0, 0.0), cd(0.0, 0.0), cd(0.0, 0.0)}, true, 0.0, true});
  edges.push_back({"biquadratic_complex",
       {cd(0.0, 0.0), cd(1.0, 2.0), cd(0.0, 0.0), cd(3.0, -4.0)},
       {}, false, 1e-12, true});
  edges.push_back({"biquadratic_double",
       {cd(0.0, 0.0), cd(2.0, 2.0), cd(0.0, 0.0), cd(0.0, 2.0)},
       {}, false, 1e-12, true});
  // Complex Case 3 (exact d2 == 0): (x^2 + (1+i)x + (2-i))(x^2 + (1+i)x + (-3+4i))
  edges.push_back({"case3_d2_zero",
       {cd(2.0, 2.0), cd(-1.0, 5.0), cd(-4.0, 2.0), cd(-2.0, 11.0)},
       {}, false, 1e-12, true});
  // b == 0 non-biquadratic
  edges.push_back({"b_zero_general",
       {cd(2.0, -1.0), cd(0.0, 0.0), cd(-3.0, 2.0), cd(1.0, -4.0)},
       {}, false, 1e-12, true});
  // Extreme large 1e150 roots
  edges.push_back(from_roots("extreme_1e150",
                 {cld(1e150L, 2e149L), cld(-1e148L, 3e148L), cld(10.0L, -5.0L), cld(1.0L, 2.0L)}, 1e-11, false));
  // Extreme tiny 1e-150 coefficients
  edges.push_back({"extreme_1e_minus_150",
       {cd(1e-150, -2e-150), cd(3e-150, 1e-150), cd(-1e-150, 2e-150), cd(4e-150, -3e-150)},
       {}, false, 1e-11, false});
  // Extreme mixed scale (normal a, tiny d = 1e-200)
  edges.push_back({"extreme_mixed_tiny_d",
       {cd(2.0, -1.0), cd(-3.0, 2.0), cd(1.0, 1.0), cd(1e-200, -1e-200)},
       {}, false, 1e-11, false});

  // Three well-conditioned normal complex quartics to fill the other 3 SIMD lanes
  const std::array<cld, 4> norm_xr[3] = {
      {cld(1.0L, 0.5L), cld(-2.0L, 1.5L), cld(0.5L, -3.0L), cld(3.0L, 2.0L)},
      {cld(-1.5L, -0.5L), cld(2.5L, -1.0L), cld(0.25L, 2.25L), cld(-3.5L, 0.75L)},
      {cld(4.0L, -2.0L), cld(-1.0L, 3.0L), cld(2.0L, 1.0L), cld(-2.0L, -4.0L)},
  };
  std::array<cd, 4> norm_coeffs[3];
  std::array<cd, 4> norm_roots[3];
  for (int j = 0; j < 3; ++j) {
    norm_coeffs[j] = monic_from_cmplx_roots_ld(norm_xr[j]);
    for (int k = 0; k < 4; ++k) {
      norm_roots[j][k] = cd(static_cast<double>(norm_xr[j][k].real()),
                            static_cast<double>(norm_xr[j][k].imag()));
    }
  }

  // Place every edge case in EVERY lane position (0, 1, 2, 3) alongside 3 normal lanes
  BatchCmplxBuffers mixed(edges.size() * 4 * 4);
  std::size_t pos = 0;
  for (std::size_t ei = 0; ei < edges.size(); ++ei) {
    for (int lane = 0; lane < 4; ++lane) {
      int ni = 0;
      for (int k = 0; k < 4; ++k) {
        if (k == lane) {
          mixed.set_poly(pos + k, edges[ei].coeffs[0], edges[ei].coeffs[1],
                         edges[ei].coeffs[2], edges[ei].coeffs[3]);
        } else {
          mixed.set_poly(pos + k, norm_coeffs[ni][0], norm_coeffs[ni][1],
                         norm_coeffs[ni][2], norm_coeffs[ni][3]);
          ++ni;
        }
      }
      pos += 4;
    }
  }

  const std::size_t fb_mixed = mixed.solve_with_stats();
  CHECK(fb_mixed > 0);  // Extreme / special lanes must trigger fallback

  pos = 0;
  for (std::size_t ei = 0; ei < edges.size(); ++ei) {
    for (int lane = 0; lane < 4; ++lane) {
      int ni = 0;
      for (int k = 0; k < 4; ++k) {
        auto r = mixed.get_roots(pos + k);
        CHECK(qtest::all_roots_finite<double>(r));
        if (k == lane) {
          if (edges[ei].has_expected) {
            double err = qtest::max_root_rel_error<double>(r, edges[ei].expected);
            if (err > edges[ei].tol) {
              std::cerr << "  Edge " << edges[ei].label << " lane " << lane
                        << " err=" << err << " > tol=" << edges[ei].tol << "\n";
            }
            CHECK_LE(err, edges[ei].tol);
          } else {
            auto ref = solve_scalar_cmplx_ref(edges[ei].coeffs[0], edges[ei].coeffs[1],
                                              edges[ei].coeffs[2], edges[ei].coeffs[3]);
            std::array<cd, 4> ref_arr = {ref.v[0], ref.v[1], ref.v[2], ref.v[3]};
            CHECK_LE(qtest::max_root_rel_error<double>(r, ref_arr), edges[ei].tol);
          }
          if (edges[ei].check_vieta) {
            std::array<cd, 5> cc = {edges[ei].coeffs[3], edges[ei].coeffs[2],
                                    edges[ei].coeffs[1], edges[ei].coeffs[0], cd(1.0, 0.0)};
            CHECK_LE(qtest::vieta_backward_error<double>(cc, r), 1e-11);
          }
        } else {
          CHECK_LE(qtest::max_root_rel_error<double>(r, norm_roots[ni]), 1e-12);
          ++ni;
        }
      }
      pos += 4;
    }
  }

  // All-4-fallback vector (fb_mask == 0xF) + single-element scalar tail (N = 5)
  {
    BatchCmplxBuffers allfb(5);
    allfb.set_poly(0, cd(0.0, 0.0), cd(0.0, 0.0), cd(0.0, 0.0), cd(0.0, 0.0));
    allfb.set_poly(1, cd(0.0, 0.0), cd(1.0, 2.0), cd(0.0, 0.0), cd(3.0, -4.0));
    allfb.set_poly(2, cd(1.0, 1.0), cd(2.0, -1.0), cd(-1.0, 3.0), cd(0.0, 0.0));
    allfb.set_poly(3, cd(1e150, 0.0), cd(1e200, 1e200), cd(1.0, 0.0), cd(1.0, 1.0));
    allfb.set_poly(4, norm_coeffs[0][0], norm_coeffs[0][1], norm_coeffs[0][2], norm_coeffs[0][3]);

    const std::size_t fb = allfb.solve_with_stats();
#if defined(__AVX2__)
    CHECK_EQ(fb, static_cast<std::size_t>(4));
#else
    CHECK_EQ(fb, static_cast<std::size_t>(5));
#endif
    for (std::size_t i = 0; i < 5; ++i) {
      CHECK(qtest::all_roots_finite<double>(allfb.get_roots(i)));
    }
    CHECK_LE(qtest::max_root_rel_error<double>(allfb.get_roots(4), norm_roots[0]), 1e-12);
  }

  // Targeted stress for LDLT alt candidates (near-cancellation in bl311), abc alt candidates,
  // and NR singular/difficult lanes via widely-spread & near-multiple complex quartics
  {
    std::mt19937_64 rng_alt(13579ULL);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    const std::size_t M = 256;
    BatchCmplxBuffers alt(M);
    std::vector<std::array<cd, 4>> ref_roots(M);

    for (std::size_t i = 0; i < M; ++i) {
      std::array<cld, 4> xr;
      if (i % 4 == 0) {
        // Near-double roots (stresses bl311 cancellation & NR det)
        cld r0(u(rng_alt), u(rng_alt));
        cld r1(u(rng_alt), u(rng_alt));
        xr = {r0, r0 + cld(1e-7L, -1e-7L), r1, r1 + cld(-1e-7L, 1e-7L)};
      } else if (i % 4 == 1) {
        // Large scale spread 1e8 : 1 (stresses abc alt candidates)
        xr = {cld(u(rng_alt) * 1e8L, u(rng_alt) * 1e8L),
              cld(u(rng_alt) * 1e4L, u(rng_alt) * 1e4L),
              cld(u(rng_alt), u(rng_alt)),
              cld(u(rng_alt) * 1e-4L, u(rng_alt) * 1e-4L)};
      } else if (i % 4 == 2) {
        // Perturbed Case 3 (d2 ~ 1e-6 * d2_scale -> triggers need_ldlt_alt)
        cd alpha(1.0 + 0.1 * u(rng_alt), 1.0 + 0.1 * u(rng_alt));
        cd b1(2.0 + u(rng_alt), -1.0 + u(rng_alt));
        cd b2(-3.0 + u(rng_alt), 4.0 + u(rng_alt));
        cd eps_a(1e-5 * u(rng_alt), 1e-5 * u(rng_alt));
        cd a1 = alpha + eps_a, a2 = alpha - eps_a;
        cd a = a1 + a2;
        cd b = b1 + b2 + a1 * a2;
        cd c = a1 * b2 + a2 * b1;
        cd d = b1 * b2;
        alt.set_poly(i, a, b, c, d);
        auto rref = solve_scalar_cmplx_ref(a, b, c, d);
        for (int k = 0; k < 4; ++k) ref_roots[i][k] = rref.v[k];
        continue;
      } else {
        // Perturbed quadruple root (stresses NRabcdCCmplx det & residual)
        cld r0(1.0L + 0.5L * u(rng_alt), -1.0L + 0.5L * u(rng_alt));
        xr = {r0 + cld(1e-3L, 0.0L), r0 + cld(0.0L, 1e-3L),
              r0 - cld(1e-3L, 0.0L), r0 - cld(0.0L, 1e-3L)};
      }
      auto m = monic_from_cmplx_roots_ld(xr);
      alt.set_poly(i, m[0], m[1], m[2], m[3]);
      auto rref = solve_scalar_cmplx_ref(m[0], m[1], m[2], m[3]);
      for (int k = 0; k < 4; ++k) ref_roots[i][k] = rref.v[k];
    }

    (void)alt.solve_with_stats();
    for (std::size_t i = 0; i < M; ++i) {
      auto r = alt.get_roots(i);
      CHECK(qtest::all_roots_finite<double>(r));
      CHECK_LE(qtest::max_root_rel_error<double>(r, ref_roots[i]), 1e-5);
    }
  }
}

// ============================================================================
// 4. 1M-Root Complex Stability Across C1 (Unit), C2 (Wide 1e6), C3 (Vieta)
// ============================================================================
TEST_CASE("cmplx_batch_1m_root_stability_c1_c2_c3") {
  const std::size_t N = 250000;  // 250k quartics = 1,000,000 roots per sample
  const char* names[3] = {"C1 (unit [-0.5,0.5]^2)", "C2 (wide 1e6)", "C3 (random coeffs Vieta)"};
  const double thresh[6] = {1e-14, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4};
  // M2 scalar baseline F(>1e-12) is ~5e-6 on C1/C2 and ~0 on C3 Vieta; allow tight headroom
  const double f12_limits[3] = {1.5e-5, 1.5e-5, 1.0e-5};

  std::cout << "=== Complex Batch FP64 1M-Root Stability ("
#if defined(__AVX2__)
            << "AVX2"
#if defined(__FMA__)
            << "+FMA"
#endif
#else
            << "Portable Scalar"
#endif
            << ", N=" << N << "/sample) ===\n";

  BatchCmplxBuffers buf(N);

  for (int cid = 0; cid < 3; ++cid) {
    auto sample = generate_cmplx_sample(cid, N, 77777ULL);
    buf.ar = std::move(sample.ar); buf.ai = std::move(sample.ai);
    buf.br = std::move(sample.br); buf.bi = std::move(sample.bi);
    buf.cr = std::move(sample.cr); buf.ci = std::move(sample.ci);
    buf.dr = std::move(sample.dr); buf.di = std::move(sample.di);

    const std::size_t fb_lanes = buf.solve_with_stats();
    const double fb_pct = 100.0 * static_cast<double>(fb_lanes) / static_cast<double>(N);

    long long nonfinite = 0;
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

      double errs[4];
      if (cid < 2) {
        qtest::data::match_errors_4<double>(r, sample.exact_roots[i].data(), errs);
      } else {
        cmplx_vieta_rel_errors_4(cd(buf.ar[i], buf.ai[i]), cd(buf.br[i], buf.bi[i]),
                                 cd(buf.cr[i], buf.ci[i]), cd(buf.dr[i], buf.di[i]), r, errs);
      }
      for (int k = 0; k < 4; ++k) {
        if (errs[k] > max_err) max_err = errs[k];
        for (int t = 0; t < 6; ++t) {
          if (errs[k] > thresh[t]) ++gt[t];
        }
      }
    }

    const double denom = 4.0 * static_cast<double>(N);
    std::cout << names[cid]
              << " | fb=" << std::fixed << std::setprecision(3) << fb_pct << "%"
              << " | nonfin=" << nonfinite
              << " | max=" << std::scientific << std::setprecision(2) << max_err
              << " | F(>1e-14)=" << (gt[0] / denom)
              << " F(>1e-12)=" << (gt[1] / denom)
              << " F(>1e-10)=" << (gt[2] / denom)
              << " F(>1e-8)=" << (gt[3] / denom)
              << " F(>1e-6)=" << (gt[4] / denom) << "\n";

    CHECK_EQ(nonfinite, 0LL);
    CHECK_EQ(gt[4], 0LL);
    CHECK_LE(gt[1] / denom, f12_limits[cid]);
#if defined(__AVX2__)
    CHECK_LE(fb_pct, 3.0);
#else
    CHECK_EQ(fb_lanes, N);
#endif
  }
}

// ============================================================================
// 5. OpenMP Parallel Complex Batch Wrapper: Multi-Chunk Bit-Exact Parity
// ============================================================================
TEST_CASE("cmplx_batch_omp_multichunk_correctness") {
  // N = 0 null-pointer no-op safety for both overloads
  double* dnull4[4] = {nullptr, nullptr, nullptr, nullptr};
  solve_batch_cmplx_double_omp(0,
                               nullptr, nullptr, nullptr, nullptr,
                               nullptr, nullptr, nullptr, nullptr,
                               nullptr, nullptr, nullptr, nullptr,
                               nullptr, nullptr, nullptr, nullptr);
  solve_batch_cmplx_double_omp(0,
                               nullptr, nullptr, nullptr, nullptr,
                               nullptr, nullptr, nullptr, nullptr,
                               dnull4, dnull4);
  CHECK(true);

  struct CaseCfg {
    std::size_t n;
    std::size_t min_chunk;
    int sample_id;
  };
  const CaseCfg cfgs[] = {
      {1, 8, 0},
      {7, 8, 1},
      {16, 8, 2},
      {17, 4, 0},     // min_chunk < 8 clamps to 8, tail = 1
      {24, 0, 1},     // min_chunk == 0 clamps to 8
      {65, 16, 2},
      {1025, 64, 0},  // non-multiple of 8 across multiple threads
      {10003, 512, 2},
  };

  for (std::size_t ci = 0; ci < sizeof(cfgs) / sizeof(cfgs[0]); ++ci) {
    const auto& cfg = cfgs[ci];
    auto sample = generate_cmplx_sample(cfg.sample_id, cfg.n, 5150ULL + cfg.n);

    BatchCmplxBuffers ref(cfg.n), omp_buf(cfg.n);
    ref.ar = omp_buf.ar = sample.ar;
    ref.ai = omp_buf.ai = sample.ai;
    ref.br = omp_buf.br = sample.br;
    ref.bi = omp_buf.bi = sample.bi;
    ref.cr = omp_buf.cr = sample.cr;
    ref.ci = omp_buf.ci = sample.ci;
    ref.dr = omp_buf.dr = sample.dr;
    ref.di = omp_buf.di = sample.di;

    // Inject a degenerate fallback lane when cfg.n >= 5 to exercise thread-local scalar fallback
    if (cfg.n >= 5) {
      ref.set_poly(cfg.n / 2, cd(0.0, 0.0), cd(1.0, 2.0), cd(0.0, 0.0), cd(3.0, -4.0));
      omp_buf.set_poly(cfg.n / 2, cd(0.0, 0.0), cd(1.0, 2.0), cd(0.0, 0.0), cd(3.0, -4.0));
    }

    ref.solve();
    if (ci % 2 == 0) {
      solve_batch_cmplx_double_omp(
          cfg.n,
          omp_buf.ar.data(), omp_buf.ai.data(), omp_buf.br.data(), omp_buf.bi.data(),
          omp_buf.cr.data(), omp_buf.ci.data(), omp_buf.dr.data(), omp_buf.di.data(),
          omp_buf.re[0].data(), omp_buf.re[1].data(), omp_buf.re[2].data(), omp_buf.re[3].data(),
          omp_buf.im[0].data(), omp_buf.im[1].data(), omp_buf.im[2].data(), omp_buf.im[3].data(),
          cfg.min_chunk);
    } else {
      double* re_p[4] = {omp_buf.re[0].data(), omp_buf.re[1].data(), omp_buf.re[2].data(), omp_buf.re[3].data()};
      double* im_p[4] = {omp_buf.im[0].data(), omp_buf.im[1].data(), omp_buf.im[2].data(), omp_buf.im[3].data()};
      solve_batch_cmplx_double_omp(
          cfg.n,
          omp_buf.ar.data(), omp_buf.ai.data(), omp_buf.br.data(), omp_buf.bi.data(),
          omp_buf.cr.data(), omp_buf.ci.data(), omp_buf.dr.data(), omp_buf.di.data(),
          re_p, im_p, cfg.min_chunk);
    }

    for (std::size_t i = 0; i < cfg.n; ++i) {
      for (int k = 0; k < 4; ++k) {
        CHECK_EQ(omp_buf.re[k][i], ref.re[k][i]);
        CHECK_EQ(omp_buf.im[k][i], ref.im[k][i]);
      }
    }
  }
}

static volatile double g_cmplx_bench_sink = 0.0;

static void run_cmplx_batch_benchmark() {
  using clk = std::chrono::steady_clock;
  const char* names[3] = {"C1 (unit)", "C2 (wide 1e6)", "C3 (rand coeffs)"};
  const std::size_t bench_sizes[5] = {4, 16, 64, 1024, 500000};

  std::cout << "\n=== Complex Batch FP64 Interleaved A/B Benchmark vs M2 Scalar ("
#if defined(__AVX2__)
            << "AVX2"
#if defined(__FMA__)
            << "+FMA"
#else
            << " no-FMA"
#endif
#else
            << "Portable Scalar"
#endif
#ifdef _OPENMP
            << ", OpenMP max_threads=" << omp_get_max_threads()
#else
            << ", OpenMP OFF"
#endif
            << ") ===\n";

  auto stats = [](const std::vector<double>& v) {
    double m = 0.0;
    for (double x : v) m += x;
    m /= static_cast<double>(v.size());
    double var = 0.0;
    for (double x : v) var += (x - m) * (x - m);
    double se = (v.size() > 1) ? std::sqrt(var / static_cast<double>(v.size() * (v.size() - 1))) : 0.0;
    return std::pair<double, double>(m, se);
  };

  quartic<double, cd, false> solver;

  for (int cid = 0; cid < 3; ++cid) {
    std::cout << "\nSample " << names[cid] << ":\n";
    for (std::size_t N : bench_sizes) {
      auto sample = generate_cmplx_sample(cid, N, 20261211ULL);
      BatchCmplxBuffers buf(N);
      buf.ar = sample.ar; buf.ai = sample.ai;
      buf.br = sample.br; buf.bi = sample.bi;
      buf.cr = sample.cr; buf.ci = sample.ci;
      buf.dr = sample.dr; buf.di = sample.di;

      std::vector<double> sc_re0(N), sc_re1(N), sc_re2(N), sc_re3(N);
      std::vector<double> sc_im0(N), sc_im1(N), sc_im2(N), sc_im3(N);

      const std::size_t reps = (N >= 100000) ? 1 : (std::max<std::size_t>(1, 100000 / N));
      const int runs = 7;

      // Warmup
      buf.solve();
      solve_batch_cmplx_double_omp(
          N,
          buf.ar.data(), buf.ai.data(), buf.br.data(), buf.bi.data(),
          buf.cr.data(), buf.ci.data(), buf.dr.data(), buf.di.data(),
          buf.re[0].data(), buf.re[1].data(), buf.re[2].data(), buf.re[3].data(),
          buf.im[0].data(), buf.im[1].data(), buf.im[2].data(), buf.im[3].data());

      std::vector<double> t_sc, t_bt, t_omp;
      for (int run = 0; run < runs; ++run) {
        // Interleave A/B order across runs to cancel drift
        auto run_scalar = [&]() {
          auto t0 = clk::now();
          double acc = 0.0;
          pvector<cd, 5> cpv;
          cpv.v[4] = cd(1.0, 0.0);
          pvector<cd, 4> roots;
          for (std::size_t rep = 0; rep < reps; ++rep) {
            for (std::size_t i = 0; i < N; ++i) {
              cpv.v[0] = cd(buf.dr[i], buf.di[i]);
              cpv.v[1] = cd(buf.cr[i], buf.ci[i]);
              cpv.v[2] = cd(buf.br[i], buf.bi[i]);
              cpv.v[3] = cd(buf.ar[i], buf.ai[i]);
              solver.set_coeff(cpv);
              solver.find_roots(roots);
              sc_re0[i] = roots.v[0].real(); sc_im0[i] = roots.v[0].imag();
              sc_re1[i] = roots.v[1].real(); sc_im1[i] = roots.v[1].imag();
              sc_re2[i] = roots.v[2].real(); sc_im2[i] = roots.v[2].imag();
              sc_re3[i] = roots.v[3].real(); sc_im3[i] = roots.v[3].imag();
            }
            acc += sc_re0[0] + sc_im3[N - 1];
          }
          auto t1 = clk::now();
          g_cmplx_bench_sink = acc;
          return std::chrono::duration<double, std::nano>(t1 - t0).count() /
                 static_cast<double>(N * reps);
        };

        auto run_batch = [&]() {
          auto t0 = clk::now();
          double acc = 0.0;
          for (std::size_t rep = 0; rep < reps; ++rep) {
            buf.solve();
            acc += buf.re[0][0] + buf.im[3][N - 1];
          }
          auto t1 = clk::now();
          g_cmplx_bench_sink = acc;
          return std::chrono::duration<double, std::nano>(t1 - t0).count() /
                 static_cast<double>(N * reps);
        };

        auto run_omp = [&]() {
          auto t0 = clk::now();
          double acc = 0.0;
          for (std::size_t rep = 0; rep < reps; ++rep) {
            solve_batch_cmplx_double_omp(
                N,
                buf.ar.data(), buf.ai.data(), buf.br.data(), buf.bi.data(),
                buf.cr.data(), buf.ci.data(), buf.dr.data(), buf.di.data(),
                buf.re[0].data(), buf.re[1].data(), buf.re[2].data(), buf.re[3].data(),
                buf.im[0].data(), buf.im[1].data(), buf.im[2].data(), buf.im[3].data());
            acc += buf.re[0][0] + buf.im[3][N - 1];
          }
          auto t1 = clk::now();
          g_cmplx_bench_sink = acc;
          return std::chrono::duration<double, std::nano>(t1 - t0).count() /
                 static_cast<double>(N * reps);
        };

        if (run % 2 == 0) {
          t_sc.push_back(run_scalar());
          t_bt.push_back(run_batch());
          t_omp.push_back(run_omp());
        } else {
          t_omp.push_back(run_omp());
          t_bt.push_back(run_batch());
          t_sc.push_back(run_scalar());
        }
      }

      auto [ms, ses] = stats(t_sc);
      auto [mb, seb] = stats(t_bt);
      auto [mo, seo] = stats(t_omp);
      const double fb_pct = 100.0 * static_cast<double>(buf.solve_with_stats()) / static_cast<double>(N);

      std::cout << "  N=" << std::setw(6) << N
                << " | scalar=" << std::fixed << std::setprecision(2) << std::setw(6) << ms << "+-" << ses
                << " ns/q | batch=" << std::setw(6) << mb << "+-" << seb
                << " ns/q (" << (ms / mb) << "x)"
                << " | omp=" << std::setw(6) << mo << "+-" << seo
                << " ns/q (" << (mb / mo) << "x vs 1T, " << (ms / mo) << "x vs sc)"
                << " | fb=" << std::setprecision(3) << fb_pct << "%\n";
    }
  }
}

int main(int argc, char** argv) {
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--bench") == 0) {
      run_cmplx_batch_benchmark();
      return 0;
    }
  }
  return qtest::run_all(argc, argv);
}
