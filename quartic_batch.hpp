// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-quarticpp-Commercial
// Copyright (c) 2026 Cristiano De Michele
// See LICENSE (GPL-3.0) and LICENSE-COMMERCIAL.md for commercial licensing.

#ifndef QUARTIC_BATCH_HPP
#define QUARTIC_BATCH_HPP

#include "./quartic.hpp"

#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <limits>

#if defined(__AVX2__)
#include <immintrin.h>
#endif

namespace oqs_batch_detail {

inline void solve_scalar_lane(const quartic<double>& solver,
                              double a, double b, double c, double d,
                              double* re0, double* re1, double* re2, double* re3,
                              double* im0, double* im1, double* im2, double* im3,
                              std::size_t idx) noexcept
{
  std::complex<double> r[4];
  solver.solve_monic(a, b, c, d, r);
  re0[idx] = r[0].real();
  im0[idx] = r[0].imag();
  re1[idx] = r[1].real();
  im1[idx] = r[1].imag();
  re2[idx] = r[2].real();
  im2[idx] = r[2].imag();
  re3[idx] = r[3].real();
  im3[idx] = r[3].imag();
}

inline void solve_scalar_real_lane(const quartic<double>& solver,
                                   double a, double b, double c, double d,
                                   double* r0, double* r1, double* r2, double* r3,
                                   int* nreal, std::size_t idx) noexcept
{
  double r[4] = {0.0, 0.0, 0.0, 0.0};
  const int nr = solver.solve_monic_real(a, b, c, d, r);
  r0[idx] = r[0];
  r1[idx] = r[1];
  r2[idx] = r[2];
  r3[idx] = r[3];
  nreal[idx] = nr;
}

inline void solve_scalar_float_lane(const quartic<float>& solver,
                                    float a, float b, float c, float d,
                                    float* re0, float* re1, float* re2, float* re3,
                                    float* im0, float* im1, float* im2, float* im3,
                                    std::size_t idx) noexcept
{
  std::complex<float> r[4];
  solver.solve_monic(a, b, c, d, r);
  re0[idx] = r[0].real();
  im0[idx] = r[0].imag();
  re1[idx] = r[1].real();
  im1[idx] = r[1].imag();
  re2[idx] = r[2].real();
  im2[idx] = r[2].imag();
  re3[idx] = r[3].real();
  im3[idx] = r[3].imag();
}

#if defined(__AVX2__)

#if defined(__GNUC__) || defined(__clang__)
#define OQS_BATCH_FORCEINLINE __attribute__((always_inline)) inline
#elif defined(_MSC_VER)
#define OQS_BATCH_FORCEINLINE __forceinline
#else
#define OQS_BATCH_FORCEINLINE inline
#endif

// ============================================================================
// FP64 (4-wide __m256d) AVX2 helpers
// ============================================================================

OQS_BATCH_FORCEINLINE __m256d fmadd_pd(__m256d a, __m256d b, __m256d c) noexcept
{
#if defined(__FMA__)
  return _mm256_fmadd_pd(a, b, c);
#else
  return _mm256_add_pd(_mm256_mul_pd(a, b), c);
#endif
}

OQS_BATCH_FORCEINLINE __m256d fmsub_pd(__m256d a, __m256d b, __m256d c) noexcept
{
#if defined(__FMA__)
  return _mm256_fmsub_pd(a, b, c);
#else
  return _mm256_sub_pd(_mm256_mul_pd(a, b), c);
#endif
}

OQS_BATCH_FORCEINLINE __m256d fnmadd_pd(__m256d a, __m256d b, __m256d c) noexcept
{
#if defined(__FMA__)
  return _mm256_fnmadd_pd(a, b, c);
#else
  return _mm256_sub_pd(c, _mm256_mul_pd(a, b));
#endif
}

OQS_BATCH_FORCEINLINE __m256d abs_pd(__m256d x) noexcept
{
  const __m256d abs_mask = _mm256_castsi256_pd(_mm256_set1_epi64x(0x7FFFFFFFFFFFFFFFLL));
  return _mm256_and_pd(x, abs_mask);
}

OQS_BATCH_FORCEINLINE __m256d neg_pd(__m256d x) noexcept
{
  const __m256d sign_mask = _mm256_set1_pd(-0.0);
  return _mm256_xor_pd(x, sign_mask);
}

OQS_BATCH_FORCEINLINE __m256d copysign_pd(__m256d mag, __m256d sgn) noexcept
{
  const __m256d sign_mask = _mm256_set1_pd(-0.0);
  return _mm256_or_pd(abs_pd(mag), _mm256_and_pd(sgn, sign_mask));
}

// Vectorized O4m3: degree-4 minimax polynomial on [0, 1] + 1 Halley step for cos(acos(t)/3).
OQS_BATCH_FORCEINLINE __m256d fast_cos_acos3_avx2(__m256d t) noexcept
{
  const __m256d c0 = _mm256_set1_pd(0.86602900272388428);
  const __m256d c1 = _mm256_set1_pd(0.16645664973701546);
  const __m256d c2 = _mm256_set1_pd(-0.04614461905928581);
  const __m256d c3 = _mm256_set1_pd(0.017866602478104711);
  const __m256d c4 = _mm256_set1_pd(-0.0042119728577506687);

  const __m256d t2 = _mm256_mul_pd(t, t);
  const __m256d p01 = fmadd_pd(c1, t, c0);
  const __m256d p23 = fmadd_pd(c3, t, c2);
  const __m256d p234 = fmadd_pd(c4, t2, p23);
  const __m256d y = fmadd_pd(t2, p234, p01);

  // One Halley step on g(y) = 4*y^3 - 3*y - t = 0
  const __m256d v4 = _mm256_set1_pd(4.0);
  const __m256d v3 = _mm256_set1_pd(3.0);
  const __m256d v1 = _mm256_set1_pd(1.0);
  const __m256d f4 = _mm256_mul_pd(v4, _mm256_mul_pd(y, y));
  const __m256d g = fmsub_pd(y, _mm256_sub_pd(f4, v3), t);
  const __m256d d = _mm256_sub_pd(f4, v1);
  const __m256d num = _mm256_mul_pd(g, d);
  const __m256d den = fnmadd_pd(_mm256_mul_pd(v4, y), g, _mm256_mul_pd(v3, _mm256_mul_pd(d, d)));
  return _mm256_sub_pd(y, _mm256_div_pd(num, den));
}

// Vectorized O4c: IEEE-754 double bit-hack exponent/mantissa split + 2 Halley steps for cbrt(ax).
// Caller guarantees ax is in [1e-300, 1e300] (no subnormals, zero, inf, or NaN).
OQS_BATCH_FORCEINLINE __m256d fast_cbrt_pos_avx2(__m256d ax) noexcept
{
  const __m256i ux = _mm256_castpd_si256(ax);

  // e = ux >> 52 in [0, 2047]; q = floor(e / 3) = (e * 0xAAAB) >> 17; r = e - 3*q
  const __m256i e = _mm256_srli_epi64(ux, 52);
  const __m256i q = _mm256_srli_epi64(_mm256_mul_epu32(e, _mm256_set1_epi64x(0xAAABLL)), 17);
  const __m256i q3 = _mm256_add_epi64(q, _mm256_add_epi64(q, q));
  const __m256i r = _mm256_sub_epi64(e, q3);

  // Normalized mantissa xm in [1.0, 2.0)
  const __m256i um = _mm256_or_si256(
      _mm256_and_si256(ux, _mm256_set1_epi64x(0x000FFFFFFFFFFFFFLL)),
      _mm256_set1_epi64x(0x3FF0000000000000LL));
  const __m256d xm = _mm256_castsi256_pd(um);

  // Select kCbrt2Base[r] for r in {0, 1, 2} without gather
  const __m256d b0 = _mm256_castsi256_pd(_mm256_set1_epi64x(0x2AA0000000000000LL));
  const __m256d b1 = _mm256_castsi256_pd(_mm256_set1_epi64x(0x2AA428A2F98D728BLL));
  const __m256d b2 = _mm256_castsi256_pd(_mm256_set1_epi64x(0x2AA965FEA53D6E3CLL));
  const __m256d m1 = _mm256_castsi256_pd(_mm256_cmpeq_epi64(r, _mm256_set1_epi64x(1)));
  const __m256d m2 = _mm256_castsi256_pd(_mm256_cmpeq_epi64(r, _mm256_set1_epi64x(2)));
  const __m256i base = _mm256_castpd_si256(_mm256_blendv_pd(_mm256_blendv_pd(b0, b1, m1), b2, m2));

  const __m256i us = _mm256_add_epi64(base, _mm256_slli_epi64(q, 52));
  const __m256d scale = _mm256_castsi256_pd(us);

  // Minimax linear seed on [1, 2]
  __m256d y = _mm256_mul_pd(
      scale,
      fmadd_pd(_mm256_set1_pd(0.26164653910292862), xm, _mm256_set1_pd(0.74499197366374936)));

  // Two scale-invariant Halley steps: y -= y * ((y^3 - ax) / (2*y^3 + ax))
  const __m256d v2 = _mm256_set1_pd(2.0);
  __m256d y3 = _mm256_mul_pd(_mm256_mul_pd(y, y), y);
  y = fnmadd_pd(y, _mm256_div_pd(_mm256_sub_pd(y3, ax), fmadd_pd(v2, y3, ax)), y);
  y3 = _mm256_mul_pd(_mm256_mul_pd(y, y), y);
  y = fnmadd_pd(y, _mm256_div_pd(_mm256_sub_pd(y3, ax), fmadd_pd(v2, y3, ax)), y);
  return y;
}

OQS_BATCH_FORCEINLINE __m256d inv_abs_avx2(__m256d x, __m256d v_zero, __m256d v_one, __m256d v_maxf) noexcept
{
  const __m256d ax = abs_pd(x);
  const __m256d nz = _mm256_cmp_pd(ax, v_zero, _CMP_NEQ_OQ);
  const __m256d denom = _mm256_blendv_pd(v_one, ax, nz);
  const __m256d inv = _mm256_div_pd(v_one, denom);
  // Clamp Inf to maxf (minpd(Inf, maxf) == maxf)
  return _mm256_min_pd(_mm256_blendv_pd(v_one, inv, nz), v_maxf);
}

OQS_BATCH_FORCEINLINE __m256d err_ldlt_avx2(__m256d vb, __m256d vc, __m256d vd,
                                            __m256d inv_b, __m256d inv_c, __m256d inv_d,
                                            __m256d d2, __m256d l1, __m256d l1sq,
                                            __m256d l2, __m256d l3, __m256d v_two) noexcept
{
  const __m256d r_b = abs_pd(_mm256_sub_pd(fmadd_pd(v_two, l3, _mm256_add_pd(d2, l1sq)), vb));
  const __m256d r_c = abs_pd(_mm256_sub_pd(
      _mm256_mul_pd(v_two, fmadd_pd(d2, l2, _mm256_mul_pd(l1, l3))), vc));
  const __m256d r_d = abs_pd(_mm256_sub_pd(
      fmadd_pd(_mm256_mul_pd(d2, l2), l2, _mm256_mul_pd(l3, l3)), vd));
  return fmadd_pd(r_d, inv_d, fmadd_pd(r_c, inv_c, _mm256_mul_pd(r_b, inv_b)));
}

OQS_BATCH_FORCEINLINE __m256d err_abc_sym_avx2(__m256d va, __m256d vb, __m256d vc,
                                               __m256d inv_a, __m256d inv_b, __m256d inv_c,
                                               __m256d var_a, __m256d fix_a, __m256d fix_b, __m256d oth_b) noexcept
{
  const __m256d r_c = abs_pd(_mm256_sub_pd(fmadd_pd(fix_b, fix_a, _mm256_mul_pd(var_a, oth_b)), vc));
  const __m256d r_b = abs_pd(_mm256_sub_pd(_mm256_add_pd(fmadd_pd(var_a, fix_a, fix_b), oth_b), vb));
  const __m256d r_a = abs_pd(_mm256_sub_pd(_mm256_add_pd(var_a, fix_a), va));
  return fmadd_pd(r_a, inv_a, fmadd_pd(r_b, inv_b, _mm256_mul_pd(r_c, inv_c)));
}

OQS_BATCH_FORCEINLINE void solve_quadratic_avx2(__m256d p, __m256d q,
                                                __m256d& r0_re, __m256d& r0_im,
                                                __m256d& r1_re, __m256d& r1_im) noexcept
{
  const __m256d v_zero = _mm256_setzero_pd();
  const __m256d v_one = _mm256_set1_pd(1.0);
  const __m256d v_half = _mm256_set1_pd(0.5);
  const __m256d v_four = _mm256_set1_pd(4.0);

  const __m256d diskr = fmsub_pd(p, p, _mm256_mul_pd(v_four, q));
  const __m256d m_real = _mm256_cmp_pd(diskr, v_zero, _CMP_GE_OQ);
  const __m256d sqrtd = _mm256_sqrt_pd(abs_pd(diskr));

  // Real roots branch (diskr >= 0)
  const __m256d m_p_ge0 = _mm256_cmp_pd(p, v_zero, _CMP_GE_OQ);
  const __m256d neg_p = neg_pd(p);
  const __m256d signed_sq = _mm256_blendv_pd(sqrtd, neg_pd(sqrtd), m_p_ge0);
  const __m256d zmax = _mm256_mul_pd(v_half, _mm256_add_pd(neg_p, signed_sq));
  const __m256d m_zmax_nz = _mm256_cmp_pd(zmax, v_zero, _CMP_NEQ_OQ);
  const __m256d zmin = _mm256_blendv_pd(
      v_zero,
      _mm256_div_pd(q, _mm256_blendv_pd(v_one, zmax, m_zmax_nz)),
      m_zmax_nz);

  // Complex conjugate branch (diskr < 0)
  const __m256d half_neg_p = _mm256_mul_pd(v_half, neg_p);
  const __m256d half_sq = _mm256_mul_pd(v_half, sqrtd);

  r0_re = _mm256_blendv_pd(half_neg_p, zmax, m_real);
  r0_im = _mm256_blendv_pd(half_sq, v_zero, m_real);
  r1_re = _mm256_blendv_pd(half_neg_p, zmin, m_real);
  r1_im = _mm256_blendv_pd(neg_pd(half_sq), v_zero, m_real);
}

// Real-roots-only vectorized quadratic solve for active Case 1 lanes.
// Flags near-double-root or non-finite discriminants in fb so scalar solve_monic_real handles them.
OQS_BATCH_FORCEINLINE void solve_quadratic_real_avx2(__m256d p, __m256d q, __m256d m_active,
                                                     __m256d& fb, __m256d& m_has_real,
                                                     __m256d& r0, __m256d& r1) noexcept
{
  const __m256d v_zero = _mm256_setzero_pd();
  const __m256d v_one = _mm256_set1_pd(1.0);
  const __m256d v_half = _mm256_set1_pd(0.5);
  const __m256d v_four = _mm256_set1_pd(4.0);
  const __m256d v_maxf = _mm256_set1_pd(std::numeric_limits<double>::max());
  const __m256d v_disc_tol = _mm256_set1_pd(1e-10);

  const __m256d diskr = fmsub_pd(p, p, _mm256_mul_pd(v_four, q));
  const __m256d scale = fmadd_pd(p, p, _mm256_mul_pd(v_four, abs_pd(q)));
  const __m256d disc_ok = _mm256_and_pd(
      _mm256_cmp_pd(abs_pd(diskr), v_maxf, _CMP_LE_OQ),
      _mm256_cmp_pd(abs_pd(diskr), _mm256_mul_pd(v_disc_tol, scale), _CMP_GT_OQ));
  fb = _mm256_or_pd(fb, _mm256_andnot_pd(disc_ok, m_active));

  m_has_real = _mm256_and_pd(m_active, _mm256_cmp_pd(diskr, v_zero, _CMP_GE_OQ));
  r0 = v_zero;
  r1 = v_zero;

  if (_mm256_movemask_pd(m_has_real) != 0)
    {
      const __m256d sqrtd = _mm256_sqrt_pd(_mm256_max_pd(diskr, v_zero));
      const __m256d m_p_ge0 = _mm256_cmp_pd(p, v_zero, _CMP_GE_OQ);
      const __m256d neg_p = neg_pd(p);
      const __m256d signed_sq = _mm256_blendv_pd(sqrtd, neg_pd(sqrtd), m_p_ge0);
      const __m256d zmax = _mm256_mul_pd(v_half, _mm256_add_pd(neg_p, signed_sq));
      const __m256d m_zmax_nz = _mm256_cmp_pd(zmax, v_zero, _CMP_NEQ_OQ);
      const __m256d zmin = _mm256_blendv_pd(
          v_zero,
          _mm256_div_pd(q, _mm256_blendv_pd(v_one, zmax, m_zmax_nz)),
          m_zmax_nz);
      r0 = zmax;
      r1 = zmin;
    }
}

struct LdltStatePd {
  __m256d inv_a, inv_b, inv_c, inv_d;
  __m256d l1, l2, l3, d2;
  __m256d fb;
};

// Shared Steps 1-4 for 4-wide FP64 batch kernels: shift, depressed cubic, phi0 NR, LDLT.
OQS_BATCH_FORCEINLINE LdltStatePd solve_ldlt_stage_pd(__m256d va, __m256d vb,
                                                      __m256d vc, __m256d vd) noexcept
{
  const double meps_s = std::numeric_limits<double>::epsilon();
  const double maxf_s = std::numeric_limits<double>::max();
  const double maxf2_s = std::sqrt(maxf_s) / 10.0;
  const double maxf3_s = std::cbrt(maxf_s) / 10.0;
  const double fact_d0_s = std::sqrt(meps_s);

  const __m256d v_zero = _mm256_setzero_pd();
  const __m256d v_one = _mm256_set1_pd(1.0);
  const __m256d v_two = _mm256_set1_pd(2.0);
  const __m256d v_three = _mm256_set1_pd(3.0);
  const __m256d v_four = _mm256_set1_pd(4.0);
  const __m256d v_eight = _mm256_set1_pd(8.0);
  const __m256d v_nine = _mm256_set1_pd(9.0);
  const __m256d v_24 = _mm256_set1_pd(24.0);
  const __m256d v_half = _mm256_set1_pd(0.5);
  const __m256d v_neg_quarter = _mm256_set1_pd(-0.25);
  const __m256d v_inv3 = _mm256_set1_pd(1.0 / 3.0);
  const __m256d v_inv6 = _mm256_set1_pd(1.0 / 6.0);
  const __m256d v_inv9 = _mm256_set1_pd(1.0 / 9.0);
  const __m256d v_2_3 = _mm256_set1_pd(2.0 / 3.0);
  const __m256d v_meps = _mm256_set1_pd(meps_s);
  const __m256d v_tol64 = _mm256_set1_pd(64.0 * meps_s);
  const __m256d v_cancel_k = _mm256_set1_pd(0.0625);
  const __m256d v_fact_d0 = _mm256_set1_pd(fact_d0_s);
  const __m256d v_maxf = _mm256_set1_pd(maxf_s);
  const __m256d v_maxf2 = _mm256_set1_pd(maxf2_s);
  const __m256d v_maxf3 = _mm256_set1_pd(maxf3_s);
  const __m256d v_cbrt_lo = _mm256_set1_pd(1e-300);
  const __m256d v_cbrt_hi = _mm256_set1_pd(1e300);
  const __m256d v_sign_mask = _mm256_set1_pd(-0.0);

  // Step 1: Shift s and Horner-shifted coefficients aq, bq, cq, dq, g, h
  const __m256d diskr_s = fmsub_pd(_mm256_mul_pd(v_nine, va), va, _mm256_mul_pd(v_24, vb));
  const __m256d m_diskr_pos = _mm256_cmp_pd(diskr_s, v_zero, _CMP_GT_OQ);
  const __m256d sqd_s = _mm256_sqrt_pd(_mm256_max_pd(diskr_s, v_zero));
  const __m256d m_a_pos = _mm256_cmp_pd(va, v_zero, _CMP_GT_OQ);
  const __m256d denom_s = _mm256_add_pd(
      _mm256_mul_pd(v_three, va),
      _mm256_blendv_pd(neg_pd(sqd_s), sqd_s, m_a_pos));
  const __m256d s_pos = _mm256_div_pd(
      _mm256_mul_pd(neg_pd(v_two), vb),
      _mm256_blendv_pd(v_one, denom_s, m_diskr_pos));
  const __m256d s = _mm256_blendv_pd(_mm256_mul_pd(va, v_neg_quarter), s_pos, m_diskr_pos);

  const __m256d aq_s = fmadd_pd(v_four, s, va);
  const __m256d bq_s = fmadd_pd(_mm256_mul_pd(v_three, s), fmadd_pd(v_two, s, va), vb);
  const __m256d cq_s = fmadd_pd(
      s, fmadd_pd(s, fmadd_pd(v_four, s, _mm256_mul_pd(v_three, va)), _mm256_mul_pd(v_two, vb)), vc);
  const __m256d dq_s = fmadd_pd(s, fmadd_pd(s, fmadd_pd(s, _mm256_add_pd(va, s), vb), vc), vd);

  const __m256d gg = _mm256_mul_pd(_mm256_mul_pd(bq_s, bq_s), v_inv9);
  const __m256d hh = _mm256_mul_pd(aq_s, cq_s);
  const __m256d g = fnmadd_pd(v_three, gg, fnmadd_pd(v_four, dq_s, hh));
  const __m256d h_t1 = _mm256_mul_pd(
      _mm256_mul_pd(fnmadd_pd(v_two, gg, fmadd_pd(v_eight, dq_s, hh)), bq_s), v_inv3);
  const __m256d h = fnmadd_pd(_mm256_mul_pd(dq_s, aq_s), aq_s, fnmadd_pd(cq_s, cq_s, h_t1));

  // Step 2: Depressed cubic x^3 + g*x + h = 0 (vectorized O4m3 + O4c)
  const __m256d Q = _mm256_mul_pd(neg_pd(g), v_inv3);
  const __m256d R = _mm256_mul_pd(v_half, h);

  __m256d fb = _mm256_or_pd(
      _mm256_cmp_pd(abs_pd(Q), v_maxf3, _CMP_NLE_UQ),
      _mm256_cmp_pd(abs_pd(R), v_maxf2, _CMP_NLE_UQ));

  const __m256d Q3 = _mm256_mul_pd(_mm256_mul_pd(Q, Q), Q);
  const __m256d R2 = _mm256_mul_pd(R, R);
  const __m256d m_trig = _mm256_andnot_pd(fb, _mm256_cmp_pd(R2, Q3, _CMP_LT_OQ));
  const __m256d m_card = _mm256_andnot_pd(_mm256_or_pd(fb, m_trig), _mm256_cmp_pd(R2, Q3, _CMP_GE_OQ));
  const int mask_trig_bits = _mm256_movemask_pd(m_trig);
  const int mask_card_bits = _mm256_movemask_pd(m_card);

  __m256d sol_trig = v_zero;
  if (mask_trig_bits != 0)
    {
      const __m256d Q_safe = _mm256_blendv_pd(v_one, Q, m_trig);
      const __m256d sqrtQ = _mm256_sqrt_pd(Q_safe);
      const __m256d denom = _mm256_mul_pd(Q_safe, sqrtQ);
      const __m256d t_raw = _mm256_div_pd(abs_pd(R), denom);
      const __m256d t = _mm256_min_pd(_mm256_max_pd(t_raw, v_zero), v_one);
      const __m256d f_val = fast_cos_acos3_avx2(t);
      const __m256d neg_sgn2 = _mm256_xor_pd(_mm256_and_pd(R, v_sign_mask), neg_pd(v_two));
      sol_trig = _mm256_mul_pd(_mm256_mul_pd(neg_sgn2, sqrtQ), f_val);
    }

  __m256d sol_card = v_zero;
  if (mask_card_bits != 0)
    {
      const __m256d diff_rq = _mm256_max_pd(_mm256_sub_pd(R2, Q3), v_zero);
      const __m256d arg = _mm256_add_pd(abs_pd(R), _mm256_sqrt_pd(diff_rq));
      const __m256d m_arg_zero = _mm256_cmp_pd(arg, v_zero, _CMP_EQ_OQ);
      const __m256d m_arg_inrange = _mm256_and_pd(
          _mm256_cmp_pd(arg, v_cbrt_lo, _CMP_GE_OQ),
          _mm256_cmp_pd(arg, v_cbrt_hi, _CMP_LE_OQ));
      const __m256d m_cbrt_bad = _mm256_andnot_pd(_mm256_or_pd(m_arg_zero, m_arg_inrange), m_card);
      fb = _mm256_or_pd(fb, m_cbrt_bad);

      const __m256d arg_safe = _mm256_blendv_pd(v_one, arg, _mm256_and_pd(m_card, m_arg_inrange));
      const __m256d cbrt_v = _mm256_blendv_pd(fast_cbrt_pos_avx2(arg_safe), v_zero, m_arg_zero);
      const __m256d A = _mm256_xor_pd(_mm256_and_pd(R, v_sign_mask), neg_pd(cbrt_v));
      const __m256d m_A_nz = _mm256_cmp_pd(A, v_zero, _CMP_NEQ_OQ);
      const __m256d B = _mm256_blendv_pd(
          v_zero,
          _mm256_div_pd(Q, _mm256_blendv_pd(v_one, A, m_A_nz)),
          m_A_nz);

      const __m256d m_cancel = _mm256_and_pd(_mm256_cmp_pd(Q, v_zero, _CMP_LT_OQ), m_A_nz);
      const __m256d den_c = _mm256_add_pd(fmsub_pd(A, A, Q), _mm256_mul_pd(B, B));
      const __m256d sol_c = _mm256_div_pd(neg_pd(h), _mm256_blendv_pd(v_one, den_c, m_cancel));
      sol_card = _mm256_blendv_pd(_mm256_add_pd(A, B), sol_c, m_cancel);
    }

  __m256d x = _mm256_blendv_pd(sol_card, sol_trig, m_trig);

  // Step 3: Vectorized phi0 Newton-Raphson refinement (up to 8 iters)
  __m256d xsq = _mm256_mul_pd(x, x);
  __m256d f = fmadd_pd(x, _mm256_add_pd(xsq, g), h);
  const __m256d maxtt = _mm256_max_pd(
      abs_pd(_mm256_mul_pd(x, xsq)),
      _mm256_max_pd(abs_pd(_mm256_mul_pd(g, x)), abs_pd(h)));
  __m256d active_phi = _mm256_andnot_pd(
      fb, _mm256_cmp_pd(abs_pd(f), _mm256_mul_pd(v_meps, maxtt), _CMP_GT_OQ));

  if (_mm256_movemask_pd(active_phi) != 0)
    {
      for (int iter = 0; iter < 8; ++iter)
        {
          const __m256d df = fmadd_pd(v_three, xsq, g);
          active_phi = _mm256_and_pd(active_phi, _mm256_cmp_pd(df, v_zero, _CMP_NEQ_OQ));
          if (_mm256_movemask_pd(active_phi) == 0)
            break;

          const __m256d x_new = _mm256_sub_pd(
              x, _mm256_div_pd(f, _mm256_blendv_pd(v_one, df, active_phi)));
          const __m256d xsq_new = _mm256_mul_pd(x_new, x_new);
          const __m256d f_new = fmadd_pd(x_new, _mm256_add_pd(xsq_new, g), h);

          const __m256d improved = _mm256_and_pd(
              active_phi, _mm256_cmp_pd(abs_pd(f_new), abs_pd(f), _CMP_LT_OQ));
          x = _mm256_blendv_pd(x, x_new, improved);
          xsq = _mm256_blendv_pd(xsq, xsq_new, improved);
          f = _mm256_blendv_pd(f, f_new, improved);
          active_phi = _mm256_and_pd(improved, _mm256_cmp_pd(f, v_zero, _CMP_NEQ_OQ));
          if (_mm256_movemask_pd(active_phi) == 0)
            break;
        }
    }

  const __m256d phi0 = x;
  fb = _mm256_or_pd(fb, _mm256_cmp_pd(abs_pd(phi0), v_maxf, _CMP_NLE_UQ));

  // Step 4: Precomputed reciprocals & LDLT (Candidate 1 fast path + 2/3)
  LdltStatePd st;
  st.inv_a = inv_abs_avx2(va, v_zero, v_one, v_maxf);
  st.inv_b = inv_abs_avx2(vb, v_zero, v_one, v_maxf);
  st.inv_c = inv_abs_avx2(vc, v_zero, v_one, v_maxf);
  st.inv_d = inv_abs_avx2(vd, v_zero, v_one, v_maxf);

  const __m256d l1 = _mm256_mul_pd(va, v_half);
  const __m256d l3 = fmadd_pd(phi0, v_half, _mm256_mul_pd(vb, v_inv6));
  const __m256d del2 = fnmadd_pd(va, l3, vc);
  const __m256d b23 = _mm256_mul_pd(vb, v_2_3);
  const __m256d l1sq = _mm256_mul_pd(l1, l1);
  const __m256d bl311 = _mm256_sub_pd(_mm256_sub_pd(b23, phi0), l1sq);
  const __m256d d2_scale = _mm256_add_pd(_mm256_add_pd(abs_pd(b23), abs_pd(phi0)), l1sq);

  const __m256d m_bl_nz = _mm256_cmp_pd(bl311, v_zero, _CMP_NEQ_OQ);
  __m256d d2 = bl311;
  __m256d l2 = _mm256_div_pd(del2, _mm256_mul_pd(v_two, _mm256_blendv_pd(v_one, bl311, m_bl_nz)));
  const __m256d res0 = err_ldlt_avx2(vb, vc, vd, st.inv_b, st.inv_c, st.inv_d,
                                     d2, l1, l1sq, l2, l3, v_two);

  const __m256d ldlt_fast = _mm256_and_pd(
      _mm256_and_pd(m_bl_nz, _mm256_cmp_pd(res0, v_tol64, _CMP_LE_OQ)),
      _mm256_cmp_pd(abs_pd(bl311), _mm256_mul_pd(v_cancel_k, d2_scale), _CMP_GE_OQ));
  const __m256d need_ldlt_alt = _mm256_andnot_pd(_mm256_or_pd(fb, ldlt_fast),
                                                 _mm256_cmp_pd(v_zero, v_zero, _CMP_EQ_OQ));

  if (_mm256_movemask_pd(need_ldlt_alt) != 0)
    {
      const __m256d v_inf = _mm256_set1_pd(std::numeric_limits<double>::infinity());
      __m256d best_res = _mm256_blendv_pd(v_inf, res0, m_bl_nz);
      __m256d best_d2 = _mm256_blendv_pd(v_zero, bl311, m_bl_nz);
      __m256d best_l2 = _mm256_blendv_pd(v_zero, l2, m_bl_nz);

      const __m256d dml3l3 = fnmadd_pd(l3, l3, vd);
      const __m256d m_del2_nz = _mm256_cmp_pd(del2, v_zero, _CMP_NEQ_OQ);
      const __m256d l2_alt = _mm256_div_pd(
          _mm256_mul_pd(v_two, dml3l3),
          _mm256_blendv_pd(v_one, del2, m_del2_nz));

      const __m256d m_c2_ok = _mm256_and_pd(m_del2_nz, _mm256_cmp_pd(l2_alt, v_zero, _CMP_NEQ_OQ));
      const __m256d d2_c2 = _mm256_div_pd(
          del2, _mm256_mul_pd(v_two, _mm256_blendv_pd(v_one, l2_alt, m_c2_ok)));
      const __m256d res_c2 = err_ldlt_avx2(vb, vc, vd, st.inv_b, st.inv_c, st.inv_d,
                                           d2_c2, l1, l1sq, l2_alt, l3, v_two);
      const __m256d take_c2 = _mm256_and_pd(m_c2_ok, _mm256_cmp_pd(res_c2, best_res, _CMP_LT_OQ));
      best_res = _mm256_blendv_pd(best_res, res_c2, take_c2);
      best_d2 = _mm256_blendv_pd(best_d2, d2_c2, take_c2);
      best_l2 = _mm256_blendv_pd(best_l2, l2_alt, take_c2);

      const __m256d res_c3 = err_ldlt_avx2(vb, vc, vd, st.inv_b, st.inv_c, st.inv_d,
                                           bl311, l1, l1sq, l2_alt, l3, v_two);
      const __m256d take_c3 = _mm256_and_pd(m_del2_nz, _mm256_cmp_pd(res_c3, best_res, _CMP_LT_OQ));
      best_d2 = _mm256_blendv_pd(best_d2, bl311, take_c3);
      best_l2 = _mm256_blendv_pd(best_l2, l2_alt, take_c3);

      d2 = _mm256_blendv_pd(d2, best_d2, need_ldlt_alt);
      l2 = _mm256_blendv_pd(l2, best_l2, need_ldlt_alt);
    }

  // Flag Case 3 (|d2| <= fact_d0 * d2_scale, including d2 == 0) or non-finite d2/l2
  const __m256d d2_valid = _mm256_and_pd(
      _mm256_cmp_pd(abs_pd(d2), _mm256_mul_pd(v_fact_d0, d2_scale), _CMP_GT_OQ),
      _mm256_and_pd(
          _mm256_cmp_pd(abs_pd(d2), v_maxf, _CMP_LE_OQ),
          _mm256_cmp_pd(abs_pd(l2), v_maxf, _CMP_LE_OQ)));
  fb = _mm256_or_pd(fb, _mm256_andnot_pd(d2_valid, _mm256_cmp_pd(v_zero, v_zero, _CMP_EQ_OQ)));

  st.l1 = l1;
  st.l2 = l2;
  st.l3 = l3;
  st.d2 = d2;
  st.fb = fb;
  return st;
}

// Shared Case 1 (d2 < 0) real quadratic factor assembly + 4D Newton-Raphson for 4-wide FP64.
OQS_BATCH_FORCEINLINE void solve_case1_nr_pd(__m256d va, __m256d vb, __m256d vc, __m256d vd,
                                             const LdltStatePd& st, __m256d m_case1,
                                             __m256d& fb,
                                             __m256d& xm0, __m256d& xm1,
                                             __m256d& xm2, __m256d& xm3) noexcept
{
  const double meps_s = std::numeric_limits<double>::epsilon();
  const double maxf_s = std::numeric_limits<double>::max();
  const __m256d v_zero = _mm256_setzero_pd();
  const __m256d v_one = _mm256_set1_pd(1.0);
  const __m256d v_two = _mm256_set1_pd(2.0);
  const __m256d v_tol64 = _mm256_set1_pd(64.0 * meps_s);
  const __m256d v_maxf = _mm256_set1_pd(maxf_s);

  const __m256d gamma = _mm256_sqrt_pd(_mm256_max_pd(neg_pd(st.d2), v_zero));
  const __m256d gl2 = _mm256_mul_pd(gamma, st.l2);
  __m256d aq = _mm256_add_pd(st.l1, gamma);
  __m256d bq = _mm256_add_pd(st.l3, gl2);
  __m256d cq = _mm256_sub_pd(st.l1, gamma);
  __m256d dq = _mm256_sub_pd(st.l3, gl2);

  // Single-division refinement of bq / dq via d
  const __m256d abs_bq = abs_pd(bq);
  const __m256d abs_dq = abs_pd(dq);
  const __m256d m_dq_lt = _mm256_cmp_pd(abs_dq, abs_bq, _CMP_LT_OQ);
  const __m256d m_dq_gt = _mm256_cmp_pd(abs_dq, abs_bq, _CMP_GT_OQ);
  const __m256d m_bd_any = _mm256_or_pd(m_dq_lt, m_dq_gt);
  const __m256d den_bd = _mm256_blendv_pd(v_one, _mm256_blendv_pd(dq, bq, m_dq_lt), m_bd_any);
  const __m256d quot_bd = _mm256_div_pd(vd, den_bd);
  dq = _mm256_blendv_pd(dq, quot_bd, m_dq_lt);
  bq = _mm256_blendv_pd(bq, quot_bd, m_dq_gt);

  // Fast division-free alpha candidate (O3), with vectorized 2-candidate backup
  const __m256d m_aq_lt = _mm256_cmp_pd(abs_pd(aq), abs_pd(cq), _CMP_LT_OQ);
  const __m256d fix_a = _mm256_blendv_pd(aq, cq, m_aq_lt);
  const __m256d fix_b = _mm256_blendv_pd(dq, bq, m_aq_lt);
  const __m256d oth_b = _mm256_blendv_pd(bq, dq, m_aq_lt);

  __m256d best_var = _mm256_sub_pd(va, fix_a);
  __m256d best_err = err_abc_sym_avx2(va, vb, vc, st.inv_a, st.inv_b, st.inv_c,
                                      best_var, fix_a, fix_b, oth_b);
  const __m256d need_abc_alt = _mm256_and_pd(
      m_case1, _mm256_cmp_pd(best_err, v_tol64, _CMP_NLE_UQ));

  if (_mm256_movemask_pd(need_abc_alt) != 0)
    {
      const __m256d m_ob_nz = _mm256_cmp_pd(oth_b, v_zero, _CMP_NEQ_OQ);
      const __m256d v2 = _mm256_div_pd(
          fnmadd_pd(fix_b, fix_a, vc), _mm256_blendv_pd(v_one, oth_b, m_ob_nz));
      const __m256d e2 = err_abc_sym_avx2(va, vb, vc, st.inv_a, st.inv_b, st.inv_c,
                                          v2, fix_a, fix_b, oth_b);
      const __m256d take2 = _mm256_and_pd(
          _mm256_and_pd(need_abc_alt, m_ob_nz),
          _mm256_cmp_pd(e2, best_err, _CMP_LT_OQ));
      best_err = _mm256_blendv_pd(best_err, e2, take2);
      best_var = _mm256_blendv_pd(best_var, v2, take2);

      const __m256d m_fa_nz = _mm256_cmp_pd(fix_a, v_zero, _CMP_NEQ_OQ);
      const __m256d v3 = _mm256_div_pd(
          _mm256_sub_pd(_mm256_sub_pd(vb, oth_b), fix_b),
          _mm256_blendv_pd(v_one, fix_a, m_fa_nz));
      const __m256d e3 = err_abc_sym_avx2(va, vb, vc, st.inv_a, st.inv_b, st.inv_c,
                                          v3, fix_a, fix_b, oth_b);
      const __m256d take3 = _mm256_and_pd(
          _mm256_and_pd(need_abc_alt, m_fa_nz),
          _mm256_cmp_pd(e3, best_err, _CMP_LT_OQ));
      best_var = _mm256_blendv_pd(best_var, v3, take3);
    }

  aq = _mm256_blendv_pd(aq, best_var, m_aq_lt);
  cq = _mm256_blendv_pd(best_var, cq, m_aq_lt);

  // Vectorized 4D Newton-Raphson (oqs_NRabcd), masked up to 8 iterations
  __m256d x0 = aq, x1 = bq, x2 = cq, x3 = dq;
  xm0 = x0;
  xm1 = x1;
  xm2 = x2;
  xm3 = x3;

  __m256d f0 = fmsub_pd(x1, x3, vd);
  __m256d f1 = _mm256_sub_pd(fmadd_pd(x1, x2, _mm256_mul_pd(x0, x3)), vc);
  __m256d f2 = _mm256_sub_pd(_mm256_add_pd(fmadd_pd(x0, x2, x1), x3), vb);
  __m256d f3 = _mm256_sub_pd(_mm256_add_pd(x0, x2), va);

  __m256d errf = fmadd_pd(abs_pd(f3), st.inv_a,
                 fmadd_pd(abs_pd(f2), st.inv_b,
                 fmadd_pd(abs_pd(f1), st.inv_c,
                          _mm256_mul_pd(abs_pd(f0), st.inv_d))));
  __m256d errfmin = errf;

  const __m256d m_c1_live = _mm256_andnot_pd(fb, m_case1);
  __m256d active_nr = _mm256_and_pd(m_c1_live, _mm256_cmp_pd(errf, v_zero, _CMP_GT_OQ));

  if (_mm256_movemask_pd(active_nr) != 0)
    {
      for (int iter = 0; iter < 8; ++iter)
        {
          const __m256d x02 = _mm256_sub_pd(x0, x2);
          const __m256d det = fmadd_pd(
              x3, fmadd_pd(x0, x02, x3),
              fmadd_pd(x1, fnmadd_pd(x2, x02, _mm256_mul_pd(neg_pd(v_two), x3)),
                       _mm256_mul_pd(x1, x1)));

          const __m256d det_nz = _mm256_cmp_pd(det, v_zero, _CMP_NEQ_OQ);
          const __m256d inv_det = _mm256_div_pd(v_one, _mm256_blendv_pd(v_one, det, det_nz));
          const __m256d det_ok = _mm256_and_pd(det_nz, _mm256_cmp_pd(abs_pd(inv_det), v_maxf, _CMP_LE_OQ));

          fb = _mm256_or_pd(fb, _mm256_andnot_pd(det_ok, active_nr));
          active_nr = _mm256_and_pd(active_nr, det_ok);
          if (_mm256_movemask_pd(active_nr) == 0)
            break;

          const __m256d j00 = x02;
          const __m256d j01 = _mm256_sub_pd(x3, x1);
          const __m256d j02 = fmsub_pd(x1, x2, _mm256_mul_pd(x0, x3));
          const __m256d j03 = fnmadd_pd(x0, j02, _mm256_mul_pd(neg_pd(x1), j01));

          const __m256d t012 = fmadd_pd(j02, f2, fmadd_pd(j01, f1, _mm256_mul_pd(j00, f0)));
          const __m256d s123 = fmadd_pd(j02, f3, fmadd_pd(j01, f2, _mm256_mul_pd(j00, f1)));

          const __m256d dx0 = fmadd_pd(j03, f3, t012);
          const __m256d dx1 = fnmadd_pd(x1, s123, _mm256_mul_pd(fmadd_pd(x0, j00, j01), f0));
          const __m256d dx2 = fmsub_pd(fmadd_pd(j02, x2, _mm256_mul_pd(j01, x3)), f3, t012);
          const __m256d dx3 = fnmadd_pd(fmadd_pd(x2, j00, j01), f0, _mm256_mul_pd(x3, s123));

          x0 = fnmadd_pd(dx0, inv_det, x0);
          x1 = fnmadd_pd(dx1, inv_det, x1);
          x2 = fnmadd_pd(dx2, inv_det, x2);
          x3 = fnmadd_pd(dx3, inv_det, x3);

          f0 = fmsub_pd(x1, x3, vd);
          f1 = _mm256_sub_pd(fmadd_pd(x1, x2, _mm256_mul_pd(x0, x3)), vc);
          f2 = _mm256_sub_pd(_mm256_add_pd(fmadd_pd(x0, x2, x1), x3), vb);
          f3 = _mm256_sub_pd(_mm256_add_pd(x0, x2), va);

          const __m256d errfold = errf;
          errf = fmadd_pd(abs_pd(f3), st.inv_a,
                 fmadd_pd(abs_pd(f2), st.inv_b,
                 fmadd_pd(abs_pd(f1), st.inv_c,
                          _mm256_mul_pd(abs_pd(f0), st.inv_d))));

          const __m256d better = _mm256_and_pd(active_nr, _mm256_cmp_pd(errf, errfmin, _CMP_LT_OQ));
          errfmin = _mm256_blendv_pd(errfmin, errf, better);
          xm0 = _mm256_blendv_pd(xm0, x0, better);
          xm1 = _mm256_blendv_pd(xm1, x1, better);
          xm2 = _mm256_blendv_pd(xm2, x2, better);
          xm3 = _mm256_blendv_pd(xm3, x3, better);

          active_nr = _mm256_and_pd(
              active_nr,
              _mm256_and_pd(
                  _mm256_cmp_pd(errf, v_zero, _CMP_GT_OQ),
                  _mm256_cmp_pd(errf, errfold, _CMP_LT_OQ)));
          if (_mm256_movemask_pd(active_nr) == 0)
            break;
        }
    }

  fb = _mm256_or_pd(fb, _mm256_and_pd(m_c1_live, _mm256_cmp_pd(errfmin, v_tol64, _CMP_NLE_UQ)));
}

template <bool TrackStats>
inline void solve_batch_double_avx2(std::size_t N,
                                    const double* a_ptr, const double* b_ptr,
                                    const double* c_ptr, const double* d_ptr,
                                    double* re0, double* re1, double* re2, double* re3,
                                    double* im0, double* im1, double* im2, double* im3,
                                    std::size_t* fallback_count) noexcept
{
  static const quartic<double, std::complex<double>, false> scalar_solver;

  const __m256d v_zero = _mm256_setzero_pd();
  const __m256d v_one = _mm256_set1_pd(1.0);
  const __m256d v_two = _mm256_set1_pd(2.0);
  const __m256d v_half = _mm256_set1_pd(0.5);
  const __m256d v_maxf = _mm256_set1_pd(std::numeric_limits<double>::max());
  const __m256d v_sq_lo = _mm256_set1_pd(1e-290);
  const __m256d v_sq_hi = _mm256_set1_pd(1e290);

  std::size_t fb_total = 0;
  const std::size_t n_vec = N & ~std::size_t(3);

  for (std::size_t i = 0; i < n_vec; i += 4)
    {
      const __m256d va = _mm256_loadu_pd(a_ptr + i);
      const __m256d vb = _mm256_loadu_pd(b_ptr + i);
      const __m256d vc = _mm256_loadu_pd(c_ptr + i);
      const __m256d vd = _mm256_loadu_pd(d_ptr + i);

      const LdltStatePd st = solve_ldlt_stage_pd(va, vb, vc, vd);
      __m256d fb = st.fb;

      const __m256d m_case1 = _mm256_andnot_pd(fb, _mm256_cmp_pd(st.d2, v_zero, _CMP_LT_OQ));
      const __m256d m_case2 = _mm256_andnot_pd(fb, _mm256_cmp_pd(st.d2, v_zero, _CMP_GT_OQ));
      const int c1_bits = _mm256_movemask_pd(m_case1);
      const int c2_bits = _mm256_movemask_pd(m_case2);

      __m256d out_re0 = v_zero, out_re1 = v_zero, out_re2 = v_zero, out_re3 = v_zero;
      __m256d out_im0 = v_zero, out_im1 = v_zero, out_im2 = v_zero, out_im3 = v_zero;

      if (c1_bits != 0)
        {
          __m256d xm0, xm1, xm2, xm3;
          solve_case1_nr_pd(va, vb, vc, vd, st, m_case1, fb, xm0, xm1, xm2, xm3);
          solve_quadratic_avx2(xm0, xm1, out_re0, out_im0, out_re1, out_im1);
          solve_quadratic_avx2(xm2, xm3, out_re2, out_im2, out_re3, out_im3);
        }

      if (c2_bits != 0)
        {
          const __m256d gamma = _mm256_sqrt_pd(_mm256_max_pd(st.d2, v_zero));
          const __m256d ha_re = _mm256_mul_pd(v_half, st.l1);
          const __m256d ha_im = _mm256_mul_pd(v_half, gamma);
          const __m256d bcx_re = st.l3;
          const __m256d bcx_im = _mm256_mul_pd(gamma, st.l2);

          const __m256d cd_re = _mm256_sub_pd(
              _mm256_mul_pd(_mm256_sub_pd(ha_re, ha_im), _mm256_add_pd(ha_re, ha_im)), bcx_re);
          const __m256d cd_im = fmsub_pd(_mm256_mul_pd(v_two, ha_re), ha_im, bcx_im);

          const __m256d cd_sq = fmadd_pd(cd_re, cd_re, _mm256_mul_pd(cd_im, cd_im));
          const __m256d cd_zero = _mm256_and_pd(
              _mm256_cmp_pd(cd_re, v_zero, _CMP_EQ_OQ),
              _mm256_cmp_pd(cd_im, v_zero, _CMP_EQ_OQ));
          const __m256d cd_ok = _mm256_or_pd(
              cd_zero,
              _mm256_and_pd(
                  _mm256_cmp_pd(cd_sq, v_sq_lo, _CMP_GE_OQ),
                  _mm256_cmp_pd(cd_sq, v_sq_hi, _CMP_LE_OQ)));
          fb = _mm256_or_pd(fb, _mm256_andnot_pd(cd_ok, m_case2));

          const __m256d r_cd = _mm256_sqrt_pd(_mm256_max_pd(cd_sq, v_zero));
          const __m256d w = _mm256_sqrt_pd(_mm256_mul_pd(v_half, _mm256_add_pd(r_cd, abs_pd(cd_re))));
          const __m256d m_w_nz = _mm256_cmp_pd(w, v_zero, _CMP_NEQ_OQ);
          const __m256d t = _mm256_blendv_pd(
              v_zero,
              _mm256_div_pd(_mm256_mul_pd(v_half, abs_pd(cd_im)), _mm256_blendv_pd(v_one, w, m_w_nz)),
              m_w_nz);
          const __m256d m_cd_re_ge0 = _mm256_cmp_pd(cd_re, v_zero, _CMP_GE_OQ);
          const __m256d sc_re = _mm256_blendv_pd(t, w, m_cd_re_ge0);
          const __m256d sc_im = copysign_pd(_mm256_blendv_pd(w, t, m_cd_re_ge0), cd_im);

          const __m256d nh_re = neg_pd(ha_re);
          const __m256d nh_im = neg_pd(ha_im);
          const __m256d zx1_re = _mm256_add_pd(nh_re, sc_re);
          const __m256d zx1_im = _mm256_add_pd(nh_im, sc_im);
          const __m256d zx2_re = _mm256_sub_pd(nh_re, sc_re);
          const __m256d zx2_im = _mm256_sub_pd(nh_im, sc_im);

          const __m256d n1 = fmadd_pd(zx1_re, zx1_re, _mm256_mul_pd(zx1_im, zx1_im));
          const __m256d n2 = fmadd_pd(zx2_re, zx2_re, _mm256_mul_pd(zx2_im, zx2_im));
          const __m256d m_n1_gt = _mm256_cmp_pd(n1, n2, _CMP_GT_OQ);
          const __m256d zm_re = _mm256_blendv_pd(zx2_re, zx1_re, m_n1_gt);
          const __m256d zm_im = _mm256_blendv_pd(zx2_im, zx1_im, m_n1_gt);
          const __m256d zm_n2 = _mm256_blendv_pd(n2, n1, m_n1_gt);

          const __m256d zm_zero = _mm256_and_pd(
              _mm256_cmp_pd(zm_re, v_zero, _CMP_EQ_OQ),
              _mm256_cmp_pd(zm_im, v_zero, _CMP_EQ_OQ));
          const __m256d zm_ok = _mm256_or_pd(
              zm_zero,
              _mm256_and_pd(
                  _mm256_cmp_pd(zm_n2, v_sq_lo, _CMP_GE_OQ),
                  _mm256_cmp_pd(zm_n2, v_sq_hi, _CMP_LE_OQ)));
          fb = _mm256_or_pd(fb, _mm256_andnot_pd(zm_ok, m_case2));

          const __m256d m_zm_nz = _mm256_cmp_pd(zm_n2, v_zero, _CMP_GT_OQ);
          const __m256d inv_zm_n2 = _mm256_div_pd(v_one, _mm256_blendv_pd(v_one, zm_n2, m_zm_nz));
          const __m256d zmin_re = _mm256_blendv_pd(
              v_zero,
              _mm256_mul_pd(fmadd_pd(bcx_re, zm_re, _mm256_mul_pd(bcx_im, zm_im)), inv_zm_n2),
              m_zm_nz);
          const __m256d zmin_im = _mm256_blendv_pd(
              v_zero,
              _mm256_mul_pd(fmsub_pd(bcx_im, zm_re, _mm256_mul_pd(bcx_re, zm_im)), inv_zm_n2),
              m_zm_nz);

          if (c1_bits == 0)
            {
              out_re0 = zmin_re;
              out_im0 = zmin_im;
              out_re1 = zmin_re;
              out_im1 = neg_pd(zmin_im);
              out_re2 = zm_re;
              out_im2 = zm_im;
              out_re3 = zm_re;
              out_im3 = neg_pd(zm_im);
            }
          else
            {
              out_re0 = _mm256_blendv_pd(out_re0, zmin_re, m_case2);
              out_im0 = _mm256_blendv_pd(out_im0, zmin_im, m_case2);
              out_re1 = _mm256_blendv_pd(out_re1, zmin_re, m_case2);
              out_im1 = _mm256_blendv_pd(out_im1, neg_pd(zmin_im), m_case2);
              out_re2 = _mm256_blendv_pd(out_re2, zm_re, m_case2);
              out_im2 = _mm256_blendv_pd(out_im2, zm_im, m_case2);
              out_re3 = _mm256_blendv_pd(out_re3, zm_re, m_case2);
              out_im3 = _mm256_blendv_pd(out_im3, neg_pd(zm_im), m_case2);
            }
        }

      const __m256d sum_abs = _mm256_add_pd(
          _mm256_add_pd(_mm256_add_pd(abs_pd(out_re0), abs_pd(out_im0)),
                        _mm256_add_pd(abs_pd(out_re1), abs_pd(out_im1))),
          _mm256_add_pd(_mm256_add_pd(abs_pd(out_re2), abs_pd(out_im2)),
                        _mm256_add_pd(abs_pd(out_re3), abs_pd(out_im3))));
      fb = _mm256_or_pd(fb, _mm256_cmp_pd(sum_abs, v_maxf, _CMP_NLE_UQ));

      const int fb_mask = _mm256_movemask_pd(fb);

      if (fb_mask == 0)
        {
          _mm256_storeu_pd(re0 + i, out_re0);
          _mm256_storeu_pd(re1 + i, out_re1);
          _mm256_storeu_pd(re2 + i, out_re2);
          _mm256_storeu_pd(re3 + i, out_re3);
          _mm256_storeu_pd(im0 + i, out_im0);
          _mm256_storeu_pd(im1 + i, out_im1);
          _mm256_storeu_pd(im2 + i, out_im2);
          _mm256_storeu_pd(im3 + i, out_im3);
        }
      else
        {
          double sa[4], sb[4], sc[4], sd[4];
          _mm256_storeu_pd(sa, va);
          _mm256_storeu_pd(sb, vb);
          _mm256_storeu_pd(sc, vc);
          _mm256_storeu_pd(sd, vd);

          if (fb_mask != 0xF)
            {
              _mm256_storeu_pd(re0 + i, out_re0);
              _mm256_storeu_pd(re1 + i, out_re1);
              _mm256_storeu_pd(re2 + i, out_re2);
              _mm256_storeu_pd(re3 + i, out_re3);
              _mm256_storeu_pd(im0 + i, out_im0);
              _mm256_storeu_pd(im1 + i, out_im1);
              _mm256_storeu_pd(im2 + i, out_im2);
              _mm256_storeu_pd(im3 + i, out_im3);
            }

          for (int lane = 0; lane < 4; ++lane)
            {
              if (fb_mask & (1 << lane))
                {
                  if constexpr (TrackStats)
                    ++fb_total;
                  solve_scalar_lane(scalar_solver, sa[lane], sb[lane], sc[lane], sd[lane],
                                    re0, re1, re2, re3, im0, im1, im2, im3, i + static_cast<std::size_t>(lane));
                }
            }
        }
    }

  for (std::size_t i = n_vec; i < N; ++i)
    {
      solve_scalar_lane(scalar_solver, a_ptr[i], b_ptr[i], c_ptr[i], d_ptr[i],
                        re0, re1, re2, re3, im0, im1, im2, im3, i);
    }

  if constexpr (TrackStats)
    {
      if (fallback_count != nullptr)
        *fallback_count = fb_total;
    }
}

// 4-wide AVX2 real-roots-only FP64 batch kernel (O8b).
template <bool TrackStats>
inline void solve_batch_real_double_avx2(std::size_t N,
                                         const double* a_ptr, const double* b_ptr,
                                         const double* c_ptr, const double* d_ptr,
                                         double* r0, double* r1, double* r2, double* r3,
                                         int* nreal,
                                         std::size_t* fallback_count) noexcept
{
  static_assert(sizeof(int) == 4, "AVX2 nreal store expects 32-bit int");
  static const quartic<double, std::complex<double>, false> scalar_solver;

  const __m256d v_zero = _mm256_setzero_pd();
  const __m256d v_tol64 = _mm256_set1_pd(64.0 * std::numeric_limits<double>::epsilon());
  const __m256d v_maxf = _mm256_set1_pd(std::numeric_limits<double>::max());
  const __m256i v_two_i64 = _mm256_set1_epi64x(2);
  const __m256i v_pack_idx = _mm256_setr_epi32(0, 2, 4, 6, 0, 0, 0, 0);

  std::size_t fb_total = 0;
  const std::size_t n_vec = N & ~std::size_t(3);

  for (std::size_t i = 0; i < n_vec; i += 4)
    {
      const __m256d va = _mm256_loadu_pd(a_ptr + i);
      const __m256d vb = _mm256_loadu_pd(b_ptr + i);
      const __m256d vc = _mm256_loadu_pd(c_ptr + i);
      const __m256d vd = _mm256_loadu_pd(d_ptr + i);

      // Delegate exact d == 0 or biquadratic (a == 0 && c == 0) to scalar O6 special paths
      const __m256d m_special = _mm256_or_pd(
          _mm256_cmp_pd(vd, v_zero, _CMP_EQ_OQ),
          _mm256_and_pd(_mm256_cmp_pd(va, v_zero, _CMP_EQ_OQ),
                        _mm256_cmp_pd(vc, v_zero, _CMP_EQ_OQ)));

      const LdltStatePd st = solve_ldlt_stage_pd(va, vb, vc, vd);
      __m256d fb = _mm256_or_pd(st.fb, m_special);

      const __m256d m_case1 = _mm256_andnot_pd(fb, _mm256_cmp_pd(st.d2, v_zero, _CMP_LT_OQ));
      const __m256d m_case2 = _mm256_andnot_pd(fb, _mm256_cmp_pd(st.d2, v_zero, _CMP_GT_OQ));
      const int c1_bits = _mm256_movemask_pd(m_case1);
      const int c2_bits = _mm256_movemask_pd(m_case2);

      // Case 2 real double-root guard: |l2^2 - l1*l2 + l3| > 64*meps*(l2^2 + |l1*l2| + |l3|)
      if (c2_bits != 0)
        {
          const __m256d l2sq = _mm256_mul_pd(st.l2, st.l2);
          const __m256d l1l2 = _mm256_mul_pd(st.l1, st.l2);
          const __m256d q_val = _mm256_add_pd(fnmadd_pd(st.l1, st.l2, l2sq), st.l3);
          const __m256d q_scale = _mm256_add_pd(_mm256_add_pd(l2sq, abs_pd(l1l2)), abs_pd(st.l3));
          const __m256d c2_safe = _mm256_and_pd(
              _mm256_cmp_pd(abs_pd(q_val), v_maxf, _CMP_LE_OQ),
              _mm256_cmp_pd(abs_pd(q_val), _mm256_mul_pd(v_tol64, q_scale), _CMP_GT_OQ));
          fb = _mm256_or_pd(fb, _mm256_andnot_pd(c2_safe, m_case2));
        }

      // Fast exit when no Case 1 lanes exist (pure Case 2 = 0 real roots, zero quadratic solves!)
      if (c1_bits == 0)
        {
          const int fb_mask = _mm256_movemask_pd(fb);
          if (fb_mask == 0)
            {
              _mm256_storeu_pd(r0 + i, v_zero);
              _mm256_storeu_pd(r1 + i, v_zero);
              _mm256_storeu_pd(r2 + i, v_zero);
              _mm256_storeu_pd(r3 + i, v_zero);
              _mm_storeu_si128(reinterpret_cast<__m128i*>(nreal + i), _mm_setzero_si128());
              continue;
            }
          double sa[4], sb[4], sc[4], sd[4];
          _mm256_storeu_pd(sa, va);
          _mm256_storeu_pd(sb, vb);
          _mm256_storeu_pd(sc, vc);
          _mm256_storeu_pd(sd, vd);
          if (fb_mask != 0xF)
            {
              _mm256_storeu_pd(r0 + i, v_zero);
              _mm256_storeu_pd(r1 + i, v_zero);
              _mm256_storeu_pd(r2 + i, v_zero);
              _mm256_storeu_pd(r3 + i, v_zero);
              _mm_storeu_si128(reinterpret_cast<__m128i*>(nreal + i), _mm_setzero_si128());
            }
          for (int lane = 0; lane < 4; ++lane)
            {
              if (fb_mask & (1 << lane))
                {
                  if constexpr (TrackStats)
                    ++fb_total;
                  solve_scalar_real_lane(scalar_solver, sa[lane], sb[lane], sc[lane], sd[lane],
                                         r0, r1, r2, r3, nreal, i + static_cast<std::size_t>(lane));
                }
            }
          continue;
        }

      // Case 1: factor refinement + 4D NR + real-only quadratic solves + branchless packing
      __m256d xm0, xm1, xm2, xm3;
      solve_case1_nr_pd(va, vb, vc, vd, st, m_case1, fb, xm0, xm1, xm2, xm3);

      const __m256d m_c1_active = _mm256_andnot_pd(fb, m_case1);
      __m256d m_r0, a0, a1;
      __m256d m_r1, b0, b1;
      solve_quadratic_real_avx2(xm0, xm1, m_c1_active, fb, m_r0, a0, a1);
      solve_quadratic_real_avx2(xm2, xm3, m_c1_active, fb, m_r1, b0, b1);

      // Pack active real roots into r0..r(nreal-1) and zero unused slots
      const __m256d m_both = _mm256_and_pd(m_r0, m_r1);
      const __m256d out_r0 = _mm256_blendv_pd(_mm256_and_pd(m_r1, b0), a0, m_r0);
      const __m256d out_r1 = _mm256_blendv_pd(_mm256_and_pd(m_r1, b1), a1, m_r0);
      const __m256d out_r2 = _mm256_and_pd(m_both, b0);
      const __m256d out_r3 = _mm256_and_pd(m_both, b1);

      const __m256i cnt64 = _mm256_add_epi64(
          _mm256_and_si256(_mm256_castpd_si256(m_r0), v_two_i64),
          _mm256_and_si256(_mm256_castpd_si256(m_r1), v_two_i64));
      const __m128i v_nreal = _mm256_castsi256_si128(_mm256_permutevar8x32_epi32(cnt64, v_pack_idx));

      const __m256d sum_abs = _mm256_add_pd(
          _mm256_add_pd(abs_pd(out_r0), abs_pd(out_r1)),
          _mm256_add_pd(abs_pd(out_r2), abs_pd(out_r3)));
      fb = _mm256_or_pd(fb, _mm256_cmp_pd(sum_abs, v_maxf, _CMP_NLE_UQ));

      const int fb_mask = _mm256_movemask_pd(fb);
      if (fb_mask == 0)
        {
          _mm256_storeu_pd(r0 + i, out_r0);
          _mm256_storeu_pd(r1 + i, out_r1);
          _mm256_storeu_pd(r2 + i, out_r2);
          _mm256_storeu_pd(r3 + i, out_r3);
          _mm_storeu_si128(reinterpret_cast<__m128i*>(nreal + i), v_nreal);
        }
      else
        {
          double sa[4], sb[4], sc[4], sd[4];
          _mm256_storeu_pd(sa, va);
          _mm256_storeu_pd(sb, vb);
          _mm256_storeu_pd(sc, vc);
          _mm256_storeu_pd(sd, vd);

          if (fb_mask != 0xF)
            {
              _mm256_storeu_pd(r0 + i, out_r0);
              _mm256_storeu_pd(r1 + i, out_r1);
              _mm256_storeu_pd(r2 + i, out_r2);
              _mm256_storeu_pd(r3 + i, out_r3);
              _mm_storeu_si128(reinterpret_cast<__m128i*>(nreal + i), v_nreal);
            }

          for (int lane = 0; lane < 4; ++lane)
            {
              if (fb_mask & (1 << lane))
                {
                  if constexpr (TrackStats)
                    ++fb_total;
                  solve_scalar_real_lane(scalar_solver, sa[lane], sb[lane], sc[lane], sd[lane],
                                         r0, r1, r2, r3, nreal, i + static_cast<std::size_t>(lane));
                }
            }
        }
    }

  for (std::size_t i = n_vec; i < N; ++i)
    {
      solve_scalar_real_lane(scalar_solver, a_ptr[i], b_ptr[i], c_ptr[i], d_ptr[i],
                             r0, r1, r2, r3, nreal, i);
    }

  if constexpr (TrackStats)
    {
      if (fallback_count != nullptr)
        *fallback_count = fb_total;
    }
}

// ============================================================================
// FP32 (8-wide __m256) AVX2 helpers and kernel (O8c)
// ============================================================================

OQS_BATCH_FORCEINLINE __m256 fmadd_ps(__m256 a, __m256 b, __m256 c) noexcept
{
#if defined(__FMA__)
  return _mm256_fmadd_ps(a, b, c);
#else
  return _mm256_add_ps(_mm256_mul_ps(a, b), c);
#endif
}

OQS_BATCH_FORCEINLINE __m256 fmsub_ps(__m256 a, __m256 b, __m256 c) noexcept
{
#if defined(__FMA__)
  return _mm256_fmsub_ps(a, b, c);
#else
  return _mm256_sub_ps(_mm256_mul_ps(a, b), c);
#endif
}

OQS_BATCH_FORCEINLINE __m256 fnmadd_ps(__m256 a, __m256 b, __m256 c) noexcept
{
#if defined(__FMA__)
  return _mm256_fnmadd_ps(a, b, c);
#else
  return _mm256_sub_ps(c, _mm256_mul_ps(a, b));
#endif
}

OQS_BATCH_FORCEINLINE __m256 abs_ps(__m256 x) noexcept
{
  const __m256 abs_mask = _mm256_castsi256_ps(_mm256_set1_epi32(0x7FFFFFFF));
  return _mm256_and_ps(x, abs_mask);
}

OQS_BATCH_FORCEINLINE __m256 neg_ps(__m256 x) noexcept
{
  const __m256 sign_mask = _mm256_set1_ps(-0.0f);
  return _mm256_xor_ps(x, sign_mask);
}

OQS_BATCH_FORCEINLINE __m256 copysign_ps(__m256 mag, __m256 sgn) noexcept
{
  const __m256 sign_mask = _mm256_set1_ps(-0.0f);
  return _mm256_or_ps(abs_ps(mag), _mm256_and_ps(sgn, sign_mask));
}

// 8-wide FP32 minimax polynomial + 1 Halley step for cos(acos(t)/3) on [0, 1] (<= 1 ULP).
OQS_BATCH_FORCEINLINE __m256 fast_cos_acos3_ps_avx2(__m256 t) noexcept
{
  const __m256 c0 = _mm256_set1_ps(0.86602900f);
  const __m256 c1 = _mm256_set1_ps(0.16645665f);
  const __m256 c2 = _mm256_set1_ps(-0.04614462f);
  const __m256 c3 = _mm256_set1_ps(0.01786660f);
  const __m256 c4 = _mm256_set1_ps(-0.00421197f);

  const __m256 t2 = _mm256_mul_ps(t, t);
  const __m256 p01 = fmadd_ps(c1, t, c0);
  const __m256 p23 = fmadd_ps(c3, t, c2);
  const __m256 p234 = fmadd_ps(c4, t2, p23);
  const __m256 y = fmadd_ps(t2, p234, p01);

  const __m256 v4 = _mm256_set1_ps(4.0f);
  const __m256 v3 = _mm256_set1_ps(3.0f);
  const __m256 v1 = _mm256_set1_ps(1.0f);
  const __m256 f4 = _mm256_mul_ps(v4, _mm256_mul_ps(y, y));
  const __m256 g = fmsub_ps(y, _mm256_sub_ps(f4, v3), t);
  const __m256 d = _mm256_sub_ps(f4, v1);
  const __m256 num = _mm256_mul_ps(g, d);
  const __m256 den = fnmadd_ps(_mm256_mul_ps(v4, y), g, _mm256_mul_ps(v3, _mm256_mul_ps(d, d)));
  return _mm256_sub_ps(y, _mm256_div_ps(num, den));
}

// 8-wide FP32 IEEE-754 bit-hack exponent/mantissa split + quadratic seed + 1 Halley step (<= 1 ULP).
// Caller guarantees ax is in [1e-35f, 1e35f] (normal positive floats, safe for 2*y^3 + ax).
OQS_BATCH_FORCEINLINE __m256 fast_cbrt_pos_ps_avx2(__m256 ax) noexcept
{
  const __m256i ux = _mm256_castps_si256(ax);

  // Biased exponent e = exp + 127 in [1, 254]; e1 = e - 1 = exp + 126 = 3*q + r, 126 = 3*42.
  // Magic multiplier 0xAAAB >> 17 computes floor(e1 / 3) exactly for all e1 in [0, 253].
  const __m256i e1 = _mm256_sub_epi32(_mm256_srli_epi32(ux, 23), _mm256_set1_epi32(1));
  const __m256i q = _mm256_srli_epi32(_mm256_mullo_epi32(e1, _mm256_set1_epi32(0xAAAB)), 17);
  const __m256i q3 = _mm256_add_epi32(q, _mm256_add_epi32(q, q));
  const __m256i r = _mm256_sub_epi32(e1, q3);

  // Normalized mantissa xm in [1.0f, 2.0f)
  const __m256i um = _mm256_or_si256(
      _mm256_and_si256(ux, _mm256_set1_epi32(0x007FFFFF)),
      _mm256_set1_epi32(0x3F800000));
  const __m256 xm = _mm256_castsi256_ps(um);

  // bits(2^(r/3)) - (42 << 23) for r in {0, 1, 2}
  const __m256 b0 = _mm256_castsi256_ps(_mm256_set1_epi32(0x2A800000));
  const __m256 b1 = _mm256_castsi256_ps(_mm256_set1_epi32(0x2AA14516));
  const __m256 b2 = _mm256_castsi256_ps(_mm256_set1_epi32(0x2ACB2FF5));
  const __m256 m1 = _mm256_castsi256_ps(_mm256_cmpeq_epi32(r, _mm256_set1_epi32(1)));
  const __m256 m2 = _mm256_castsi256_ps(_mm256_cmpeq_epi32(r, _mm256_set1_epi32(2)));
  const __m256i base = _mm256_castps_si256(_mm256_blendv_ps(_mm256_blendv_ps(b0, b1, m1), b2, m2));

  const __m256i us = _mm256_add_epi32(base, _mm256_slli_epi32(q, 23));
  const __m256 scale = _mm256_castsi256_ps(us);

  // Quadratic seed on [1, 2] (max rel err < 9e-4 -> 1 Halley step reaches <= 1 ULP float)
  const __m256 poly = fmadd_ps(
      xm,
      fmadd_ps(_mm256_set1_ps(-0.05836321f), xm, _mm256_set1_ps(0.43356565f)),
      _mm256_set1_ps(0.62568299f));
  __m256 y = _mm256_mul_ps(scale, poly);

  const __m256 v2 = _mm256_set1_ps(2.0f);
  const __m256 y3 = _mm256_mul_ps(_mm256_mul_ps(y, y), y);
  y = fnmadd_ps(y, _mm256_div_ps(_mm256_sub_ps(y3, ax), fmadd_ps(v2, y3, ax)), y);
  return y;
}

OQS_BATCH_FORCEINLINE __m256 inv_abs_ps_avx2(__m256 x, __m256 v_zero, __m256 v_one, __m256 v_maxf) noexcept
{
  const __m256 ax = abs_ps(x);
  const __m256 nz = _mm256_cmp_ps(ax, v_zero, _CMP_NEQ_OQ);
  const __m256 denom = _mm256_blendv_ps(v_one, ax, nz);
  const __m256 inv = _mm256_div_ps(v_one, denom);
  return _mm256_min_ps(_mm256_blendv_ps(v_one, inv, nz), v_maxf);
}

OQS_BATCH_FORCEINLINE __m256 err_ldlt_ps_avx2(__m256 vb, __m256 vc, __m256 vd,
                                              __m256 inv_b, __m256 inv_c, __m256 inv_d,
                                              __m256 d2, __m256 l1, __m256 l1sq,
                                              __m256 l2, __m256 l3, __m256 v_two) noexcept
{
  const __m256 r_b = abs_ps(_mm256_sub_ps(fmadd_ps(v_two, l3, _mm256_add_ps(d2, l1sq)), vb));
  const __m256 r_c = abs_ps(_mm256_sub_ps(
      _mm256_mul_ps(v_two, fmadd_ps(d2, l2, _mm256_mul_ps(l1, l3))), vc));
  const __m256 r_d = abs_ps(_mm256_sub_ps(
      fmadd_ps(_mm256_mul_ps(d2, l2), l2, _mm256_mul_ps(l3, l3)), vd));
  return fmadd_ps(r_d, inv_d, fmadd_ps(r_c, inv_c, _mm256_mul_ps(r_b, inv_b)));
}

OQS_BATCH_FORCEINLINE __m256 err_abc_sym_ps_avx2(__m256 va, __m256 vb, __m256 vc,
                                                 __m256 inv_a, __m256 inv_b, __m256 inv_c,
                                                 __m256 var_a, __m256 fix_a, __m256 fix_b, __m256 oth_b) noexcept
{
  const __m256 r_c = abs_ps(_mm256_sub_ps(fmadd_ps(fix_b, fix_a, _mm256_mul_ps(var_a, oth_b)), vc));
  const __m256 r_b = abs_ps(_mm256_sub_ps(_mm256_add_ps(fmadd_ps(var_a, fix_a, fix_b), oth_b), vb));
  const __m256 r_a = abs_ps(_mm256_sub_ps(_mm256_add_ps(var_a, fix_a), va));
  return fmadd_ps(r_a, inv_a, fmadd_ps(r_b, inv_b, _mm256_mul_ps(r_c, inv_c)));
}

OQS_BATCH_FORCEINLINE void solve_quadratic_ps_avx2(__m256 p, __m256 q,
                                                   __m256& r0_re, __m256& r0_im,
                                                   __m256& r1_re, __m256& r1_im) noexcept
{
  const __m256 v_zero = _mm256_setzero_ps();
  const __m256 v_one = _mm256_set1_ps(1.0f);
  const __m256 v_half = _mm256_set1_ps(0.5f);
  const __m256 v_four = _mm256_set1_ps(4.0f);

  const __m256 diskr = fmsub_ps(p, p, _mm256_mul_ps(v_four, q));
  const __m256 m_real = _mm256_cmp_ps(diskr, v_zero, _CMP_GE_OQ);
  const __m256 sqrtd = _mm256_sqrt_ps(abs_ps(diskr));

  const __m256 m_p_ge0 = _mm256_cmp_ps(p, v_zero, _CMP_GE_OQ);
  const __m256 neg_p = neg_ps(p);
  const __m256 signed_sq = _mm256_blendv_ps(sqrtd, neg_ps(sqrtd), m_p_ge0);
  const __m256 zmax = _mm256_mul_ps(v_half, _mm256_add_ps(neg_p, signed_sq));
  const __m256 m_zmax_nz = _mm256_cmp_ps(zmax, v_zero, _CMP_NEQ_OQ);
  const __m256 zmin = _mm256_blendv_ps(
      v_zero,
      _mm256_div_ps(q, _mm256_blendv_ps(v_one, zmax, m_zmax_nz)),
      m_zmax_nz);

  const __m256 half_neg_p = _mm256_mul_ps(v_half, neg_p);
  const __m256 half_sq = _mm256_mul_ps(v_half, sqrtd);

  r0_re = _mm256_blendv_ps(half_neg_p, zmax, m_real);
  r0_im = _mm256_blendv_ps(half_sq, v_zero, m_real);
  r1_re = _mm256_blendv_ps(half_neg_p, zmin, m_real);
  r1_im = _mm256_blendv_ps(neg_ps(half_sq), v_zero, m_real);
}

template <bool TrackStats>
inline void solve_batch_float_avx2(std::size_t N,
                                   const float* a_ptr, const float* b_ptr,
                                   const float* c_ptr, const float* d_ptr,
                                   float* re0, float* re1, float* re2, float* re3,
                                   float* im0, float* im1, float* im2, float* im3,
                                   std::size_t* fallback_count) noexcept
{
  static const quartic<float, std::complex<float>, false> scalar_solver;

  const float meps_s = std::numeric_limits<float>::epsilon();
  const float maxf_s = std::numeric_limits<float>::max();
  const float maxf2_s = std::sqrt(maxf_s) / 10.0f;
  const float maxf3_s = std::cbrt(maxf_s) / 10.0f;
  const float fact_d0_s = std::sqrt(meps_s);

  const __m256 v_zero = _mm256_setzero_ps();
  const __m256 v_one = _mm256_set1_ps(1.0f);
  const __m256 v_two = _mm256_set1_ps(2.0f);
  const __m256 v_three = _mm256_set1_ps(3.0f);
  const __m256 v_four = _mm256_set1_ps(4.0f);
  const __m256 v_eight = _mm256_set1_ps(8.0f);
  const __m256 v_nine = _mm256_set1_ps(9.0f);
  const __m256 v_24 = _mm256_set1_ps(24.0f);
  const __m256 v_half = _mm256_set1_ps(0.5f);
  const __m256 v_neg_quarter = _mm256_set1_ps(-0.25f);
  const __m256 v_inv3 = _mm256_set1_ps(1.0f / 3.0f);
  const __m256 v_inv6 = _mm256_set1_ps(1.0f / 6.0f);
  const __m256 v_inv9 = _mm256_set1_ps(1.0f / 9.0f);
  const __m256 v_2_3 = _mm256_set1_ps(2.0f / 3.0f);
  const __m256 v_meps = _mm256_set1_ps(meps_s);
  const __m256 v_tol64 = _mm256_set1_ps(64.0f * meps_s);
  const __m256 v_cancel_k = _mm256_set1_ps(0.0625f);
  const __m256 v_fact_d0 = _mm256_set1_ps(fact_d0_s);
  const __m256 v_maxf = _mm256_set1_ps(maxf_s);
  const __m256 v_maxf2 = _mm256_set1_ps(maxf2_s);
  const __m256 v_maxf3 = _mm256_set1_ps(maxf3_s);
  const __m256 v_cbrt_lo = _mm256_set1_ps(1e-35f);
  const __m256 v_cbrt_hi = _mm256_set1_ps(1e35f);
  const __m256 v_sq_lo = _mm256_set1_ps(1e-34f);
  const __m256 v_sq_hi = _mm256_set1_ps(1e34f);
  const __m256 v_sign_mask = _mm256_set1_ps(-0.0f);

  std::size_t fb_total = 0;
  const std::size_t n_vec = N & ~std::size_t(7);

  for (std::size_t i = 0; i < n_vec; i += 8)
    {
      const __m256 va = _mm256_loadu_ps(a_ptr + i);
      const __m256 vb = _mm256_loadu_ps(b_ptr + i);
      const __m256 vc = _mm256_loadu_ps(c_ptr + i);
      const __m256 vd = _mm256_loadu_ps(d_ptr + i);

      // Step 1: Shift s and Horner-shifted coefficients aq, bq, cq, dq, g, h
      const __m256 diskr_s = fmsub_ps(_mm256_mul_ps(v_nine, va), va, _mm256_mul_ps(v_24, vb));
      const __m256 m_diskr_pos = _mm256_cmp_ps(diskr_s, v_zero, _CMP_GT_OQ);
      const __m256 sqd_s = _mm256_sqrt_ps(_mm256_max_ps(diskr_s, v_zero));
      const __m256 m_a_pos = _mm256_cmp_ps(va, v_zero, _CMP_GT_OQ);
      const __m256 denom_s = _mm256_add_ps(
          _mm256_mul_ps(v_three, va),
          _mm256_blendv_ps(neg_ps(sqd_s), sqd_s, m_a_pos));
      const __m256 s_pos = _mm256_div_ps(
          _mm256_mul_ps(neg_ps(v_two), vb),
          _mm256_blendv_ps(v_one, denom_s, m_diskr_pos));
      const __m256 s = _mm256_blendv_ps(_mm256_mul_ps(va, v_neg_quarter), s_pos, m_diskr_pos);

      const __m256 aq_s = fmadd_ps(v_four, s, va);
      const __m256 bq_s = fmadd_ps(_mm256_mul_ps(v_three, s), fmadd_ps(v_two, s, va), vb);
      const __m256 cq_s = fmadd_ps(
          s, fmadd_ps(s, fmadd_ps(v_four, s, _mm256_mul_ps(v_three, va)), _mm256_mul_ps(v_two, vb)), vc);
      const __m256 dq_s = fmadd_ps(s, fmadd_ps(s, fmadd_ps(s, _mm256_add_ps(va, s), vb), vc), vd);

      const __m256 gg = _mm256_mul_ps(_mm256_mul_ps(bq_s, bq_s), v_inv9);
      const __m256 hh = _mm256_mul_ps(aq_s, cq_s);
      const __m256 g = fnmadd_ps(v_three, gg, fnmadd_ps(v_four, dq_s, hh));
      const __m256 h_t1 = _mm256_mul_ps(
          _mm256_mul_ps(fnmadd_ps(v_two, gg, fmadd_ps(v_eight, dq_s, hh)), bq_s), v_inv3);
      const __m256 h = fnmadd_ps(_mm256_mul_ps(dq_s, aq_s), aq_s, fnmadd_ps(cq_s, cq_s, h_t1));

      // Step 2: Depressed cubic x^3 + g*x + h = 0
      const __m256 Q = _mm256_mul_ps(neg_ps(g), v_inv3);
      const __m256 R = _mm256_mul_ps(v_half, h);

      __m256 fb = _mm256_or_ps(
          _mm256_cmp_ps(abs_ps(Q), v_maxf3, _CMP_NLE_UQ),
          _mm256_cmp_ps(abs_ps(R), v_maxf2, _CMP_NLE_UQ));

      const __m256 Q3 = _mm256_mul_ps(_mm256_mul_ps(Q, Q), Q);
      const __m256 R2 = _mm256_mul_ps(R, R);
      const __m256 m_trig = _mm256_andnot_ps(fb, _mm256_cmp_ps(R2, Q3, _CMP_LT_OQ));
      const __m256 m_card = _mm256_andnot_ps(_mm256_or_ps(fb, m_trig), _mm256_cmp_ps(R2, Q3, _CMP_GE_OQ));
      const int mask_trig_bits = _mm256_movemask_ps(m_trig);
      const int mask_card_bits = _mm256_movemask_ps(m_card);

      __m256 sol_trig = v_zero;
      if (mask_trig_bits != 0)
        {
          const __m256 Q_safe = _mm256_blendv_ps(v_one, Q, m_trig);
          const __m256 sqrtQ = _mm256_sqrt_ps(Q_safe);
          const __m256 denom = _mm256_mul_ps(Q_safe, sqrtQ);
          const __m256 t_raw = _mm256_div_ps(abs_ps(R), denom);
          const __m256 t = _mm256_min_ps(_mm256_max_ps(t_raw, v_zero), v_one);
          const __m256 f_val = fast_cos_acos3_ps_avx2(t);
          const __m256 neg_sgn2 = _mm256_xor_ps(_mm256_and_ps(R, v_sign_mask), neg_ps(v_two));
          sol_trig = _mm256_mul_ps(_mm256_mul_ps(neg_sgn2, sqrtQ), f_val);
        }

      __m256 sol_card = v_zero;
      if (mask_card_bits != 0)
        {
          const __m256 diff_rq = _mm256_max_ps(_mm256_sub_ps(R2, Q3), v_zero);
          const __m256 arg = _mm256_add_ps(abs_ps(R), _mm256_sqrt_ps(diff_rq));
          const __m256 m_arg_zero = _mm256_cmp_ps(arg, v_zero, _CMP_EQ_OQ);
          const __m256 m_arg_inrange = _mm256_and_ps(
              _mm256_cmp_ps(arg, v_cbrt_lo, _CMP_GE_OQ),
              _mm256_cmp_ps(arg, v_cbrt_hi, _CMP_LE_OQ));
          const __m256 m_cbrt_bad = _mm256_andnot_ps(_mm256_or_ps(m_arg_zero, m_arg_inrange), m_card);
          fb = _mm256_or_ps(fb, m_cbrt_bad);

          const __m256 arg_safe = _mm256_blendv_ps(v_one, arg, _mm256_and_ps(m_card, m_arg_inrange));
          const __m256 cbrt_v = _mm256_blendv_ps(fast_cbrt_pos_ps_avx2(arg_safe), v_zero, m_arg_zero);
          const __m256 A = _mm256_xor_ps(_mm256_and_ps(R, v_sign_mask), neg_ps(cbrt_v));
          const __m256 m_A_nz = _mm256_cmp_ps(A, v_zero, _CMP_NEQ_OQ);
          const __m256 B = _mm256_blendv_ps(
              v_zero,
              _mm256_div_ps(Q, _mm256_blendv_ps(v_one, A, m_A_nz)),
              m_A_nz);

          const __m256 m_cancel = _mm256_and_ps(_mm256_cmp_ps(Q, v_zero, _CMP_LT_OQ), m_A_nz);
          const __m256 den_c = _mm256_add_ps(fmsub_ps(A, A, Q), _mm256_mul_ps(B, B));
          const __m256 sol_c = _mm256_div_ps(neg_ps(h), _mm256_blendv_ps(v_one, den_c, m_cancel));
          sol_card = _mm256_blendv_ps(_mm256_add_ps(A, B), sol_c, m_cancel);
        }

      __m256 x = _mm256_blendv_ps(sol_card, sol_trig, m_trig);

      // Step 3: Vectorized phi0 Newton-Raphson refinement (up to 8 iters)
      __m256 xsq = _mm256_mul_ps(x, x);
      __m256 f = fmadd_ps(x, _mm256_add_ps(xsq, g), h);
      const __m256 maxtt = _mm256_max_ps(
          abs_ps(_mm256_mul_ps(x, xsq)),
          _mm256_max_ps(abs_ps(_mm256_mul_ps(g, x)), abs_ps(h)));
      __m256 active_phi = _mm256_andnot_ps(
          fb, _mm256_cmp_ps(abs_ps(f), _mm256_mul_ps(v_meps, maxtt), _CMP_GT_OQ));

      if (_mm256_movemask_ps(active_phi) != 0)
        {
          for (int iter = 0; iter < 8; ++iter)
            {
              const __m256 df = fmadd_ps(v_three, xsq, g);
              active_phi = _mm256_and_ps(active_phi, _mm256_cmp_ps(df, v_zero, _CMP_NEQ_OQ));
              if (_mm256_movemask_ps(active_phi) == 0)
                break;

              const __m256 x_new = _mm256_sub_ps(
                  x, _mm256_div_ps(f, _mm256_blendv_ps(v_one, df, active_phi)));
              const __m256 xsq_new = _mm256_mul_ps(x_new, x_new);
              const __m256 f_new = fmadd_ps(x_new, _mm256_add_ps(xsq_new, g), h);

              const __m256 improved = _mm256_and_ps(
                  active_phi, _mm256_cmp_ps(abs_ps(f_new), abs_ps(f), _CMP_LT_OQ));
              x = _mm256_blendv_ps(x, x_new, improved);
              xsq = _mm256_blendv_ps(xsq, xsq_new, improved);
              f = _mm256_blendv_ps(f, f_new, improved);
              active_phi = _mm256_and_ps(improved, _mm256_cmp_ps(f, v_zero, _CMP_NEQ_OQ));
              if (_mm256_movemask_ps(active_phi) == 0)
                break;
            }
        }

      const __m256 phi0 = x;
      fb = _mm256_or_ps(fb, _mm256_cmp_ps(abs_ps(phi0), v_maxf, _CMP_NLE_UQ));

      // Step 4: Precomputed reciprocals & LDLT (Candidate 1 fast path + 2/3)
      const __m256 inv_a = inv_abs_ps_avx2(va, v_zero, v_one, v_maxf);
      const __m256 inv_b = inv_abs_ps_avx2(vb, v_zero, v_one, v_maxf);
      const __m256 inv_c = inv_abs_ps_avx2(vc, v_zero, v_one, v_maxf);
      const __m256 inv_d = inv_abs_ps_avx2(vd, v_zero, v_one, v_maxf);

      const __m256 l1 = _mm256_mul_ps(va, v_half);
      const __m256 l3 = fmadd_ps(phi0, v_half, _mm256_mul_ps(vb, v_inv6));
      const __m256 del2 = fnmadd_ps(va, l3, vc);
      const __m256 b23 = _mm256_mul_ps(vb, v_2_3);
      const __m256 l1sq = _mm256_mul_ps(l1, l1);
      const __m256 bl311 = _mm256_sub_ps(_mm256_sub_ps(b23, phi0), l1sq);
      const __m256 d2_scale = _mm256_add_ps(_mm256_add_ps(abs_ps(b23), abs_ps(phi0)), l1sq);

      const __m256 m_bl_nz = _mm256_cmp_ps(bl311, v_zero, _CMP_NEQ_OQ);
      __m256 d2 = bl311;
      __m256 l2 = _mm256_div_ps(del2, _mm256_mul_ps(v_two, _mm256_blendv_ps(v_one, bl311, m_bl_nz)));
      const __m256 res0 = err_ldlt_ps_avx2(vb, vc, vd, inv_b, inv_c, inv_d,
                                           d2, l1, l1sq, l2, l3, v_two);

      const __m256 ldlt_fast = _mm256_and_ps(
          _mm256_and_ps(m_bl_nz, _mm256_cmp_ps(res0, v_tol64, _CMP_LE_OQ)),
          _mm256_cmp_ps(abs_ps(bl311), _mm256_mul_ps(v_cancel_k, d2_scale), _CMP_GE_OQ));
      const __m256 need_ldlt_alt = _mm256_andnot_ps(_mm256_or_ps(fb, ldlt_fast),
                                                    _mm256_cmp_ps(v_zero, v_zero, _CMP_EQ_OQ));

      if (_mm256_movemask_ps(need_ldlt_alt) != 0)
        {
          const __m256 v_inf = _mm256_set1_ps(std::numeric_limits<float>::infinity());
          __m256 best_res = _mm256_blendv_ps(v_inf, res0, m_bl_nz);
          __m256 best_d2 = _mm256_blendv_ps(v_zero, bl311, m_bl_nz);
          __m256 best_l2 = _mm256_blendv_ps(v_zero, l2, m_bl_nz);

          const __m256 dml3l3 = fnmadd_ps(l3, l3, vd);
          const __m256 m_del2_nz = _mm256_cmp_ps(del2, v_zero, _CMP_NEQ_OQ);
          const __m256 l2_alt = _mm256_div_ps(
              _mm256_mul_ps(v_two, dml3l3),
              _mm256_blendv_ps(v_one, del2, m_del2_nz));

          const __m256 m_c2_ok = _mm256_and_ps(m_del2_nz, _mm256_cmp_ps(l2_alt, v_zero, _CMP_NEQ_OQ));
          const __m256 d2_c2 = _mm256_div_ps(
              del2, _mm256_mul_ps(v_two, _mm256_blendv_ps(v_one, l2_alt, m_c2_ok)));
          const __m256 res_c2 = err_ldlt_ps_avx2(vb, vc, vd, inv_b, inv_c, inv_d,
                                                 d2_c2, l1, l1sq, l2_alt, l3, v_two);
          const __m256 take_c2 = _mm256_and_ps(m_c2_ok, _mm256_cmp_ps(res_c2, best_res, _CMP_LT_OQ));
          best_res = _mm256_blendv_ps(best_res, res_c2, take_c2);
          best_d2 = _mm256_blendv_ps(best_d2, d2_c2, take_c2);
          best_l2 = _mm256_blendv_ps(best_l2, l2_alt, take_c2);

          const __m256 res_c3 = err_ldlt_ps_avx2(vb, vc, vd, inv_b, inv_c, inv_d,
                                                 bl311, l1, l1sq, l2_alt, l3, v_two);
          const __m256 take_c3 = _mm256_and_ps(m_del2_nz, _mm256_cmp_ps(res_c3, best_res, _CMP_LT_OQ));
          best_d2 = _mm256_blendv_ps(best_d2, bl311, take_c3);
          best_l2 = _mm256_blendv_ps(best_l2, l2_alt, take_c3);

          d2 = _mm256_blendv_ps(d2, best_d2, need_ldlt_alt);
          l2 = _mm256_blendv_ps(l2, best_l2, need_ldlt_alt);
        }

      // Flag Case 3 (|d2| <= fact_d0 * d2_scale, including d2 == 0) or non-finite d2/l2
      const __m256 d2_valid = _mm256_and_ps(
          _mm256_cmp_ps(abs_ps(d2), _mm256_mul_ps(v_fact_d0, d2_scale), _CMP_GT_OQ),
          _mm256_and_ps(
              _mm256_cmp_ps(abs_ps(d2), v_maxf, _CMP_LE_OQ),
              _mm256_cmp_ps(abs_ps(l2), v_maxf, _CMP_LE_OQ)));
      fb = _mm256_or_ps(fb, _mm256_andnot_ps(d2_valid, _mm256_cmp_ps(v_zero, v_zero, _CMP_EQ_OQ)));

      // Step 5: Split remaining valid lanes into Case 1 (d2 < 0) and Case 2 (d2 > 0)
      const __m256 m_case1 = _mm256_andnot_ps(fb, _mm256_cmp_ps(d2, v_zero, _CMP_LT_OQ));
      const __m256 m_case2 = _mm256_andnot_ps(fb, _mm256_cmp_ps(d2, v_zero, _CMP_GT_OQ));
      const int c1_bits = _mm256_movemask_ps(m_case1);
      const int c2_bits = _mm256_movemask_ps(m_case2);

      __m256 out_re0 = v_zero, out_re1 = v_zero, out_re2 = v_zero, out_re3 = v_zero;
      __m256 out_im0 = v_zero, out_im1 = v_zero, out_im2 = v_zero, out_im3 = v_zero;

      if (c1_bits != 0)
        {
          const __m256 gamma = _mm256_sqrt_ps(_mm256_max_ps(neg_ps(d2), v_zero));
          const __m256 gl2 = _mm256_mul_ps(gamma, l2);
          __m256 aq = _mm256_add_ps(l1, gamma);
          __m256 bq = _mm256_add_ps(l3, gl2);
          __m256 cq = _mm256_sub_ps(l1, gamma);
          __m256 dq = _mm256_sub_ps(l3, gl2);

          const __m256 abs_bq = abs_ps(bq);
          const __m256 abs_dq = abs_ps(dq);
          const __m256 m_dq_lt = _mm256_cmp_ps(abs_dq, abs_bq, _CMP_LT_OQ);
          const __m256 m_dq_gt = _mm256_cmp_ps(abs_dq, abs_bq, _CMP_GT_OQ);
          const __m256 m_bd_any = _mm256_or_ps(m_dq_lt, m_dq_gt);
          const __m256 den_bd = _mm256_blendv_ps(v_one, _mm256_blendv_ps(dq, bq, m_dq_lt), m_bd_any);
          const __m256 quot_bd = _mm256_div_ps(vd, den_bd);
          dq = _mm256_blendv_ps(dq, quot_bd, m_dq_lt);
          bq = _mm256_blendv_ps(bq, quot_bd, m_dq_gt);

          const __m256 m_aq_lt = _mm256_cmp_ps(abs_ps(aq), abs_ps(cq), _CMP_LT_OQ);
          const __m256 fix_a = _mm256_blendv_ps(aq, cq, m_aq_lt);
          const __m256 fix_b = _mm256_blendv_ps(dq, bq, m_aq_lt);
          const __m256 oth_b = _mm256_blendv_ps(bq, dq, m_aq_lt);

          __m256 best_var = _mm256_sub_ps(va, fix_a);
          __m256 best_err = err_abc_sym_ps_avx2(va, vb, vc, inv_a, inv_b, inv_c,
                                                best_var, fix_a, fix_b, oth_b);
          const __m256 need_abc_alt = _mm256_and_ps(
              m_case1, _mm256_cmp_ps(best_err, v_tol64, _CMP_NLE_UQ));

          if (_mm256_movemask_ps(need_abc_alt) != 0)
            {
              const __m256 m_ob_nz = _mm256_cmp_ps(oth_b, v_zero, _CMP_NEQ_OQ);
              const __m256 v2 = _mm256_div_ps(
                  fnmadd_ps(fix_b, fix_a, vc), _mm256_blendv_ps(v_one, oth_b, m_ob_nz));
              const __m256 e2 = err_abc_sym_ps_avx2(va, vb, vc, inv_a, inv_b, inv_c,
                                                    v2, fix_a, fix_b, oth_b);
              const __m256 take2 = _mm256_and_ps(
                  _mm256_and_ps(need_abc_alt, m_ob_nz),
                  _mm256_cmp_ps(e2, best_err, _CMP_LT_OQ));
              best_err = _mm256_blendv_ps(best_err, e2, take2);
              best_var = _mm256_blendv_ps(best_var, v2, take2);

              const __m256 m_fa_nz = _mm256_cmp_ps(fix_a, v_zero, _CMP_NEQ_OQ);
              const __m256 v3 = _mm256_div_ps(
                  _mm256_sub_ps(_mm256_sub_ps(vb, oth_b), fix_b),
                  _mm256_blendv_ps(v_one, fix_a, m_fa_nz));
              const __m256 e3 = err_abc_sym_ps_avx2(va, vb, vc, inv_a, inv_b, inv_c,
                                                    v3, fix_a, fix_b, oth_b);
              const __m256 take3 = _mm256_and_ps(
                  _mm256_and_ps(need_abc_alt, m_fa_nz),
                  _mm256_cmp_ps(e3, best_err, _CMP_LT_OQ));
              best_var = _mm256_blendv_ps(best_var, v3, take3);
            }

          aq = _mm256_blendv_ps(aq, best_var, m_aq_lt);
          cq = _mm256_blendv_ps(best_var, cq, m_aq_lt);

          __m256 x0 = aq, x1 = bq, x2 = cq, x3 = dq;
          __m256 xm0 = x0, xm1 = x1, xm2 = x2, xm3 = x3;

          __m256 f0 = fmsub_ps(x1, x3, vd);
          __m256 f1 = _mm256_sub_ps(fmadd_ps(x1, x2, _mm256_mul_ps(x0, x3)), vc);
          __m256 f2 = _mm256_sub_ps(_mm256_add_ps(fmadd_ps(x0, x2, x1), x3), vb);
          __m256 f3 = _mm256_sub_ps(_mm256_add_ps(x0, x2), va);

          __m256 errf = fmadd_ps(abs_ps(f3), inv_a,
                        fmadd_ps(abs_ps(f2), inv_b,
                        fmadd_ps(abs_ps(f1), inv_c,
                                 _mm256_mul_ps(abs_ps(f0), inv_d))));
          __m256 errfmin = errf;

          const __m256 m_c1_live = _mm256_andnot_ps(fb, m_case1);
          __m256 active_nr = _mm256_and_ps(m_c1_live, _mm256_cmp_ps(errf, v_zero, _CMP_GT_OQ));

          if (_mm256_movemask_ps(active_nr) != 0)
            {
              for (int iter = 0; iter < 8; ++iter)
                {
                  const __m256 x02 = _mm256_sub_ps(x0, x2);
                  const __m256 det = fmadd_ps(
                      x3, fmadd_ps(x0, x02, x3),
                      fmadd_ps(x1, fnmadd_ps(x2, x02, _mm256_mul_ps(neg_ps(v_two), x3)),
                               _mm256_mul_ps(x1, x1)));

                  const __m256 det_nz = _mm256_cmp_ps(det, v_zero, _CMP_NEQ_OQ);
                  const __m256 inv_det = _mm256_div_ps(v_one, _mm256_blendv_ps(v_one, det, det_nz));
                  const __m256 det_ok = _mm256_and_ps(det_nz, _mm256_cmp_ps(abs_ps(inv_det), v_maxf, _CMP_LE_OQ));

                  fb = _mm256_or_ps(fb, _mm256_andnot_ps(det_ok, active_nr));
                  active_nr = _mm256_and_ps(active_nr, det_ok);
                  if (_mm256_movemask_ps(active_nr) == 0)
                    break;

                  const __m256 j00 = x02;
                  const __m256 j01 = _mm256_sub_ps(x3, x1);
                  const __m256 j02 = fmsub_ps(x1, x2, _mm256_mul_ps(x0, x3));
                  const __m256 j03 = fnmadd_ps(x0, j02, _mm256_mul_ps(neg_ps(x1), j01));

                  const __m256 t012 = fmadd_ps(j02, f2, fmadd_ps(j01, f1, _mm256_mul_ps(j00, f0)));
                  const __m256 s123 = fmadd_ps(j02, f3, fmadd_ps(j01, f2, _mm256_mul_ps(j00, f1)));

                  const __m256 dx0 = fmadd_ps(j03, f3, t012);
                  const __m256 dx1 = fnmadd_ps(x1, s123, _mm256_mul_ps(fmadd_ps(x0, j00, j01), f0));
                  const __m256 dx2 = fmsub_ps(fmadd_ps(j02, x2, _mm256_mul_ps(j01, x3)), f3, t012);
                  const __m256 dx3 = fnmadd_ps(fmadd_ps(x2, j00, j01), f0, _mm256_mul_ps(x3, s123));

                  x0 = fnmadd_ps(dx0, inv_det, x0);
                  x1 = fnmadd_ps(dx1, inv_det, x1);
                  x2 = fnmadd_ps(dx2, inv_det, x2);
                  x3 = fnmadd_ps(dx3, inv_det, x3);

                  f0 = fmsub_ps(x1, x3, vd);
                  f1 = _mm256_sub_ps(fmadd_ps(x1, x2, _mm256_mul_ps(x0, x3)), vc);
                  f2 = _mm256_sub_ps(_mm256_add_ps(fmadd_ps(x0, x2, x1), x3), vb);
                  f3 = _mm256_sub_ps(_mm256_add_ps(x0, x2), va);

                  const __m256 errfold = errf;
                  errf = fmadd_ps(abs_ps(f3), inv_a,
                         fmadd_ps(abs_ps(f2), inv_b,
                         fmadd_ps(abs_ps(f1), inv_c,
                                  _mm256_mul_ps(abs_ps(f0), inv_d))));

                  const __m256 better = _mm256_and_ps(active_nr, _mm256_cmp_ps(errf, errfmin, _CMP_LT_OQ));
                  errfmin = _mm256_blendv_ps(errfmin, errf, better);
                  xm0 = _mm256_blendv_ps(xm0, x0, better);
                  xm1 = _mm256_blendv_ps(xm1, x1, better);
                  xm2 = _mm256_blendv_ps(xm2, x2, better);
                  xm3 = _mm256_blendv_ps(xm3, x3, better);

                  active_nr = _mm256_and_ps(
                      active_nr,
                      _mm256_and_ps(
                          _mm256_cmp_ps(errf, v_zero, _CMP_GT_OQ),
                          _mm256_cmp_ps(errf, errfold, _CMP_LT_OQ)));
                  if (_mm256_movemask_ps(active_nr) == 0)
                    break;
                }
            }

          fb = _mm256_or_ps(fb, _mm256_and_ps(m_c1_live, _mm256_cmp_ps(errfmin, v_tol64, _CMP_NLE_UQ)));

          // Delegate FP32 Case 1 lanes with catastrophic discriminant cancellation (near-double root)
          const __m256 v_disc_tol = _mm256_set1_ps(16.0f * meps_s);
          const __m256 d0_chk = abs_ps(fmsub_ps(xm0, xm0, _mm256_mul_ps(v_four, xm1)));
          const __m256 s0_chk = fmadd_ps(xm0, xm0, _mm256_mul_ps(v_four, abs_ps(xm1)));
          const __m256 d1_chk = abs_ps(fmsub_ps(xm2, xm2, _mm256_mul_ps(v_four, xm3)));
          const __m256 s1_chk = fmadd_ps(xm2, xm2, _mm256_mul_ps(v_four, abs_ps(xm3)));
          const __m256 disc_cancel = _mm256_or_ps(
              _mm256_cmp_ps(d0_chk, _mm256_mul_ps(v_disc_tol, s0_chk), _CMP_LE_OQ),
              _mm256_cmp_ps(d1_chk, _mm256_mul_ps(v_disc_tol, s1_chk), _CMP_LE_OQ));
          fb = _mm256_or_ps(fb, _mm256_and_ps(m_c1_live, disc_cancel));

          solve_quadratic_ps_avx2(xm0, xm1, out_re0, out_im0, out_re1, out_im1);
          solve_quadratic_ps_avx2(xm2, xm3, out_re2, out_im2, out_re3, out_im3);
        }

      if (c2_bits != 0)
        {
          const __m256 gamma = _mm256_sqrt_ps(_mm256_max_ps(d2, v_zero));
          const __m256 ha_re = _mm256_mul_ps(v_half, l1);
          const __m256 ha_im = _mm256_mul_ps(v_half, gamma);
          const __m256 bcx_re = l3;
          const __m256 bcx_im = _mm256_mul_ps(gamma, l2);

          const __m256 cd_re = _mm256_sub_ps(
              _mm256_mul_ps(_mm256_sub_ps(ha_re, ha_im), _mm256_add_ps(ha_re, ha_im)), bcx_re);
          const __m256 cd_im = fmsub_ps(_mm256_mul_ps(v_two, ha_re), ha_im, bcx_im);

          const __m256 cd_sq = fmadd_ps(cd_re, cd_re, _mm256_mul_ps(cd_im, cd_im));
          const __m256 cd_zero = _mm256_and_ps(
              _mm256_cmp_ps(cd_re, v_zero, _CMP_EQ_OQ),
              _mm256_cmp_ps(cd_im, v_zero, _CMP_EQ_OQ));
          const __m256 cd_ok = _mm256_or_ps(
              cd_zero,
              _mm256_and_ps(
                  _mm256_cmp_ps(cd_sq, v_sq_lo, _CMP_GE_OQ),
                  _mm256_cmp_ps(cd_sq, v_sq_hi, _CMP_LE_OQ)));
          fb = _mm256_or_ps(fb, _mm256_andnot_ps(cd_ok, m_case2));

          const __m256 r_cd = _mm256_sqrt_ps(_mm256_max_ps(cd_sq, v_zero));
          const __m256 w = _mm256_sqrt_ps(_mm256_mul_ps(v_half, _mm256_add_ps(r_cd, abs_ps(cd_re))));
          const __m256 m_w_nz = _mm256_cmp_ps(w, v_zero, _CMP_NEQ_OQ);
          const __m256 t = _mm256_blendv_ps(
              v_zero,
              _mm256_div_ps(_mm256_mul_ps(v_half, abs_ps(cd_im)), _mm256_blendv_ps(v_one, w, m_w_nz)),
              m_w_nz);
          const __m256 m_cd_re_ge0 = _mm256_cmp_ps(cd_re, v_zero, _CMP_GE_OQ);
          const __m256 sc_re = _mm256_blendv_ps(t, w, m_cd_re_ge0);
          const __m256 sc_im = copysign_ps(_mm256_blendv_ps(w, t, m_cd_re_ge0), cd_im);

          const __m256 nh_re = neg_ps(ha_re);
          const __m256 nh_im = neg_ps(ha_im);
          const __m256 zx1_re = _mm256_add_ps(nh_re, sc_re);
          const __m256 zx1_im = _mm256_add_ps(nh_im, sc_im);
          const __m256 zx2_re = _mm256_sub_ps(nh_re, sc_re);
          const __m256 zx2_im = _mm256_sub_ps(nh_im, sc_im);

          const __m256 n1 = fmadd_ps(zx1_re, zx1_re, _mm256_mul_ps(zx1_im, zx1_im));
          const __m256 n2 = fmadd_ps(zx2_re, zx2_re, _mm256_mul_ps(zx2_im, zx2_im));
          const __m256 m_n1_gt = _mm256_cmp_ps(n1, n2, _CMP_GT_OQ);
          const __m256 zm_re = _mm256_blendv_ps(zx2_re, zx1_re, m_n1_gt);
          const __m256 zm_im = _mm256_blendv_ps(zx2_im, zx1_im, m_n1_gt);
          const __m256 zm_n2 = _mm256_blendv_ps(n2, n1, m_n1_gt);

          const __m256 zm_zero = _mm256_and_ps(
              _mm256_cmp_ps(zm_re, v_zero, _CMP_EQ_OQ),
              _mm256_cmp_ps(zm_im, v_zero, _CMP_EQ_OQ));
          const __m256 zm_ok = _mm256_or_ps(
              zm_zero,
              _mm256_and_ps(
                  _mm256_cmp_ps(zm_n2, v_sq_lo, _CMP_GE_OQ),
                  _mm256_cmp_ps(zm_n2, v_sq_hi, _CMP_LE_OQ)));
          fb = _mm256_or_ps(fb, _mm256_andnot_ps(zm_ok, m_case2));

          const __m256 m_zm_nz = _mm256_cmp_ps(zm_n2, v_zero, _CMP_GT_OQ);
          const __m256 inv_zm_n2 = _mm256_div_ps(v_one, _mm256_blendv_ps(v_one, zm_n2, m_zm_nz));
          const __m256 zmin_re = _mm256_blendv_ps(
              v_zero,
              _mm256_mul_ps(fmadd_ps(bcx_re, zm_re, _mm256_mul_ps(bcx_im, zm_im)), inv_zm_n2),
              m_zm_nz);
          const __m256 zmin_im = _mm256_blendv_ps(
              v_zero,
              _mm256_mul_ps(fmsub_ps(bcx_im, zm_re, _mm256_mul_ps(bcx_re, zm_im)), inv_zm_n2),
              m_zm_nz);

          if (c1_bits == 0)
            {
              out_re0 = zmin_re;
              out_im0 = zmin_im;
              out_re1 = zmin_re;
              out_im1 = neg_ps(zmin_im);
              out_re2 = zm_re;
              out_im2 = zm_im;
              out_re3 = zm_re;
              out_im3 = neg_ps(zm_im);
            }
          else
            {
              out_re0 = _mm256_blendv_ps(out_re0, zmin_re, m_case2);
              out_im0 = _mm256_blendv_ps(out_im0, zmin_im, m_case2);
              out_re1 = _mm256_blendv_ps(out_re1, zmin_re, m_case2);
              out_im1 = _mm256_blendv_ps(out_im1, neg_ps(zmin_im), m_case2);
              out_re2 = _mm256_blendv_ps(out_re2, zm_re, m_case2);
              out_im2 = _mm256_blendv_ps(out_im2, zm_im, m_case2);
              out_re3 = _mm256_blendv_ps(out_re3, zm_re, m_case2);
              out_im3 = _mm256_blendv_ps(out_im3, neg_ps(zm_im), m_case2);
            }
        }

      const __m256 sum_abs = _mm256_add_ps(
          _mm256_add_ps(_mm256_add_ps(abs_ps(out_re0), abs_ps(out_im0)),
                        _mm256_add_ps(abs_ps(out_re1), abs_ps(out_im1))),
          _mm256_add_ps(_mm256_add_ps(abs_ps(out_re2), abs_ps(out_im2)),
                        _mm256_add_ps(abs_ps(out_re3), abs_ps(out_im3))));
      fb = _mm256_or_ps(fb, _mm256_cmp_ps(sum_abs, v_maxf, _CMP_NLE_UQ));

      const int fb_mask = _mm256_movemask_ps(fb);

      if (fb_mask == 0)
        {
          _mm256_storeu_ps(re0 + i, out_re0);
          _mm256_storeu_ps(re1 + i, out_re1);
          _mm256_storeu_ps(re2 + i, out_re2);
          _mm256_storeu_ps(re3 + i, out_re3);
          _mm256_storeu_ps(im0 + i, out_im0);
          _mm256_storeu_ps(im1 + i, out_im1);
          _mm256_storeu_ps(im2 + i, out_im2);
          _mm256_storeu_ps(im3 + i, out_im3);
        }
      else
        {
          float sa[8], sb[8], sc[8], sd[8];
          _mm256_storeu_ps(sa, va);
          _mm256_storeu_ps(sb, vb);
          _mm256_storeu_ps(sc, vc);
          _mm256_storeu_ps(sd, vd);

          if (fb_mask != 0xFF)
            {
              _mm256_storeu_ps(re0 + i, out_re0);
              _mm256_storeu_ps(re1 + i, out_re1);
              _mm256_storeu_ps(re2 + i, out_re2);
              _mm256_storeu_ps(re3 + i, out_re3);
              _mm256_storeu_ps(im0 + i, out_im0);
              _mm256_storeu_ps(im1 + i, out_im1);
              _mm256_storeu_ps(im2 + i, out_im2);
              _mm256_storeu_ps(im3 + i, out_im3);
            }

          for (int lane = 0; lane < 8; ++lane)
            {
              if (fb_mask & (1 << lane))
                {
                  if constexpr (TrackStats)
                    ++fb_total;
                  solve_scalar_float_lane(scalar_solver, sa[lane], sb[lane], sc[lane], sd[lane],
                                          re0, re1, re2, re3, im0, im1, im2, im3,
                                          i + static_cast<std::size_t>(lane));
                }
            }
        }
    }

  for (std::size_t i = n_vec; i < N; ++i)
    {
      solve_scalar_float_lane(scalar_solver, a_ptr[i], b_ptr[i], c_ptr[i], d_ptr[i],
                              re0, re1, re2, re3, im0, im1, im2, im3, i);
    }

  if constexpr (TrackStats)
    {
      if (fallback_count != nullptr)
        *fallback_count = fb_total;
    }
}

#endif // defined(__AVX2__)

// ============================================================================
// Portable dispatch implementations
// ============================================================================

template <bool TrackStats>
inline void solve_batch_double_impl(std::size_t N,
                                    const double* a, const double* b,
                                    const double* c, const double* d,
                                    double* re0, double* re1, double* re2, double* re3,
                                    double* im0, double* im1, double* im2, double* im3,
                                    std::size_t* fallback_count) noexcept
{
#if defined(__AVX2__)
  solve_batch_double_avx2<TrackStats>(N, a, b, c, d, re0, re1, re2, re3,
                                      im0, im1, im2, im3, fallback_count);
#else
  static const quartic<double, std::complex<double>, false> scalar_solver;
  for (std::size_t i = 0; i < N; ++i)
    {
      solve_scalar_lane(scalar_solver, a[i], b[i], c[i], d[i],
                        re0, re1, re2, re3, im0, im1, im2, im3, i);
    }
  if constexpr (TrackStats)
    {
      if (fallback_count != nullptr)
        *fallback_count = N;
    }
#endif
}

template <bool TrackStats>
inline void solve_batch_real_double_impl(std::size_t N,
                                         const double* a, const double* b,
                                         const double* c, const double* d,
                                         double* r0, double* r1, double* r2, double* r3,
                                         int* nreal,
                                         std::size_t* fallback_count) noexcept
{
#if defined(__AVX2__)
  solve_batch_real_double_avx2<TrackStats>(N, a, b, c, d, r0, r1, r2, r3,
                                           nreal, fallback_count);
#else
  static const quartic<double, std::complex<double>, false> scalar_solver;
  for (std::size_t i = 0; i < N; ++i)
    {
      solve_scalar_real_lane(scalar_solver, a[i], b[i], c[i], d[i],
                             r0, r1, r2, r3, nreal, i);
    }
  if constexpr (TrackStats)
    {
      if (fallback_count != nullptr)
        *fallback_count = N;
    }
#endif
}

template <bool TrackStats>
inline void solve_batch_float_impl(std::size_t N,
                                   const float* a, const float* b,
                                   const float* c, const float* d,
                                   float* re0, float* re1, float* re2, float* re3,
                                   float* im0, float* im1, float* im2, float* im3,
                                   std::size_t* fallback_count) noexcept
{
#if defined(__AVX2__)
  solve_batch_float_avx2<TrackStats>(N, a, b, c, d, re0, re1, re2, re3,
                                     im0, im1, im2, im3, fallback_count);
#else
  static const quartic<float, std::complex<float>, false> scalar_solver;
  for (std::size_t i = 0; i < N; ++i)
    {
      solve_scalar_float_lane(scalar_solver, a[i], b[i], c[i], d[i],
                              re0, re1, re2, re3, im0, im1, im2, im3, i);
    }
  if constexpr (TrackStats)
    {
      if (fallback_count != nullptr)
        *fallback_count = N;
    }
#endif
}

} // namespace oqs_batch_detail

// ============================================================================
// Public Batch APIs
// ============================================================================

inline void solve_batch_double(std::size_t N,
                               const double* a, const double* b,
                               const double* c, const double* d,
                               double* re0, double* re1, double* re2, double* re3,
                               double* im0, double* im1, double* im2, double* im3) noexcept
{
  oqs_batch_detail::solve_batch_double_impl<false>(
      N, a, b, c, d, re0, re1, re2, re3, im0, im1, im2, im3, nullptr);
}

inline void solve_batch_double(std::size_t N,
                               const double* a, const double* b,
                               const double* c, const double* d,
                               double* const re[4], double* const im[4]) noexcept
{
  oqs_batch_detail::solve_batch_double_impl<false>(
      N, a, b, c, d,
      re[0], re[1], re[2], re[3],
      im[0], im[1], im[2], im[3],
      nullptr);
}

inline void solve_batch_real_double(std::size_t N,
                                    const double* a, const double* b,
                                    const double* c, const double* d,
                                    double* r0, double* r1, double* r2, double* r3,
                                    int* nreal) noexcept
{
  oqs_batch_detail::solve_batch_real_double_impl<false>(
      N, a, b, c, d, r0, r1, r2, r3, nreal, nullptr);
}

inline void solve_batch_real_double(std::size_t N,
                                    const double* a, const double* b,
                                    const double* c, const double* d,
                                    double* const r[4], int* nreal) noexcept
{
  oqs_batch_detail::solve_batch_real_double_impl<false>(
      N, a, b, c, d,
      r[0], r[1], r[2], r[3],
      nreal, nullptr);
}

inline void solve_batch_float(std::size_t N,
                              const float* a, const float* b,
                              const float* c, const float* d,
                              float* re0, float* re1, float* re2, float* re3,
                              float* im0, float* im1, float* im2, float* im3) noexcept
{
  oqs_batch_detail::solve_batch_float_impl<false>(
      N, a, b, c, d, re0, re1, re2, re3, im0, im1, im2, im3, nullptr);
}

inline void solve_batch_float(std::size_t N,
                              const float* a, const float* b,
                              const float* c, const float* d,
                              float* const re[4], float* const im[4]) noexcept
{
  oqs_batch_detail::solve_batch_float_impl<false>(
      N, a, b, c, d,
      re[0], re[1], re[2], re[3],
      im[0], im[1], im[2], im[3],
      nullptr);
}

#endif // QUARTIC_BATCH_HPP
