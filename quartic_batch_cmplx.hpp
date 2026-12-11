// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-quarticpp-Commercial
// Copyright (c) 2026 Cristiano De Michele
// See LICENSE (GPL-3.0) and LICENSE-COMMERCIAL.md for commercial licensing.

#ifndef QUARTIC_BATCH_CMPLX_HPP
#define QUARTIC_BATCH_CMPLX_HPP

#include "./quartic.hpp"

#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <limits>

#if defined(__AVX2__)
#include <immintrin.h>
#endif

namespace oqs_batch_cmplx_detail {

inline void solve_scalar_cmplx_lane(quartic<double, std::complex<double>, false>& solver,
                                    double ar, double ai, double br, double bi,
                                    double cr, double ci, double dr, double di,
                                    double* re0, double* re1, double* re2, double* re3,
                                    double* im0, double* im1, double* im2, double* im3,
                                    std::size_t idx) noexcept
{
  pvector<std::complex<double>, 5> cpv;
  cpv.v[0] = std::complex<double>(dr, di);
  cpv.v[1] = std::complex<double>(cr, ci);
  cpv.v[2] = std::complex<double>(br, bi);
  cpv.v[3] = std::complex<double>(ar, ai);
  cpv.v[4] = std::complex<double>(1.0, 0.0);
  solver.set_coeff(cpv);
  pvector<std::complex<double>, 4> r;
  solver.find_roots(r);
  re0[idx] = r.v[0].real();
  im0[idx] = r.v[0].imag();
  re1[idx] = r.v[1].real();
  im1[idx] = r.v[1].imag();
  re2[idx] = r.v[2].real();
  im2[idx] = r.v[2].imag();
  re3[idx] = r.v[3].real();
  im3[idx] = r.v[3].imag();
}

#if defined(__AVX2__)

#if defined(__GNUC__) || defined(__clang__)
#define OQS_CMPLX_BATCH_FORCEINLINE __attribute__((always_inline)) inline
#elif defined(_MSC_VER)
#define OQS_CMPLX_BATCH_FORCEINLINE __forceinline
#else
#define OQS_CMPLX_BATCH_FORCEINLINE inline
#endif

// ============================================================================
// FP64 (4-wide __m256d) AVX2 scalar & complex primitives
// ============================================================================

OQS_CMPLX_BATCH_FORCEINLINE __m256d fmadd_pd(__m256d a, __m256d b, __m256d c) noexcept
{
#if defined(__FMA__)
  return _mm256_fmadd_pd(a, b, c);
#else
  return _mm256_add_pd(_mm256_mul_pd(a, b), c);
#endif
}

OQS_CMPLX_BATCH_FORCEINLINE __m256d fmsub_pd(__m256d a, __m256d b, __m256d c) noexcept
{
#if defined(__FMA__)
  return _mm256_fmsub_pd(a, b, c);
#else
  return _mm256_sub_pd(_mm256_mul_pd(a, b), c);
#endif
}

OQS_CMPLX_BATCH_FORCEINLINE __m256d fnmadd_pd(__m256d a, __m256d b, __m256d c) noexcept
{
#if defined(__FMA__)
  return _mm256_fnmadd_pd(a, b, c);
#else
  return _mm256_sub_pd(c, _mm256_mul_pd(a, b));
#endif
}

OQS_CMPLX_BATCH_FORCEINLINE __m256d diff_of_products_pd(__m256d a, __m256d b,
                                                        __m256d c, __m256d d) noexcept
{
#if defined(__FMA__)
  const __m256d w = _mm256_mul_pd(c, d);
  const __m256d e = _mm256_fnmadd_pd(c, d, w);
  const __m256d f = _mm256_fmsub_pd(a, b, w);
  return _mm256_add_pd(f, e);
#else
  return _mm256_sub_pd(_mm256_mul_pd(a, b), _mm256_mul_pd(c, d));
#endif
}

OQS_CMPLX_BATCH_FORCEINLINE __m256d sum_of_products_pd(__m256d a, __m256d b,
                                                       __m256d c, __m256d d) noexcept
{
#if defined(__FMA__)
  const __m256d w = _mm256_mul_pd(c, d);
  const __m256d e = _mm256_fmsub_pd(c, d, w);
  const __m256d f = _mm256_fmadd_pd(a, b, w);
  return _mm256_add_pd(f, e);
#else
  return _mm256_add_pd(_mm256_mul_pd(a, b), _mm256_mul_pd(c, d));
#endif
}

OQS_CMPLX_BATCH_FORCEINLINE __m256d abs_pd(__m256d x) noexcept
{
  const __m256d abs_mask = _mm256_castsi256_pd(_mm256_set1_epi64x(0x7FFFFFFFFFFFFFFFLL));
  return _mm256_and_pd(x, abs_mask);
}

OQS_CMPLX_BATCH_FORCEINLINE __m256d neg_pd(__m256d x) noexcept
{
  const __m256d sign_mask = _mm256_set1_pd(-0.0);
  return _mm256_xor_pd(x, sign_mask);
}

OQS_CMPLX_BATCH_FORCEINLINE __m256d copysign_pd(__m256d mag, __m256d sgn) noexcept
{
  const __m256d sign_mask = _mm256_set1_pd(-0.0);
  return _mm256_or_pd(abs_pd(mag), _mm256_and_pd(sgn, sign_mask));
}

// Vectorized O4m3: degree-4 minimax polynomial on [0, 1] + 1 Halley step for cos(acos(t)/3).
OQS_CMPLX_BATCH_FORCEINLINE __m256d fast_cos_acos3_avx2(__m256d t) noexcept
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
OQS_CMPLX_BATCH_FORCEINLINE __m256d fast_cbrt_pos_avx2(__m256d ax) noexcept
{
  const __m256i ux = _mm256_castpd_si256(ax);

  const __m256i e = _mm256_srli_epi64(ux, 52);
  const __m256i q = _mm256_srli_epi64(_mm256_mul_epu32(e, _mm256_set1_epi64x(0xAAABLL)), 17);
  const __m256i q3 = _mm256_add_epi64(q, _mm256_add_epi64(q, q));
  const __m256i r = _mm256_sub_epi64(e, q3);

  const __m256i um = _mm256_or_si256(
      _mm256_and_si256(ux, _mm256_set1_epi64x(0x000FFFFFFFFFFFFFLL)),
      _mm256_set1_epi64x(0x3FF0000000000000LL));
  const __m256d xm = _mm256_castsi256_pd(um);

  const __m256d b0 = _mm256_castsi256_pd(_mm256_set1_epi64x(0x2AA0000000000000LL));
  const __m256d b1 = _mm256_castsi256_pd(_mm256_set1_epi64x(0x2AA428A2F98D728BLL));
  const __m256d b2 = _mm256_castsi256_pd(_mm256_set1_epi64x(0x2AA965FEA53D6E3CLL));
  const __m256d m1 = _mm256_castsi256_pd(_mm256_cmpeq_epi64(r, _mm256_set1_epi64x(1)));
  const __m256d m2 = _mm256_castsi256_pd(_mm256_cmpeq_epi64(r, _mm256_set1_epi64x(2)));
  const __m256i base = _mm256_castpd_si256(_mm256_blendv_pd(_mm256_blendv_pd(b0, b1, m1), b2, m2));

  const __m256i us = _mm256_add_epi64(base, _mm256_slli_epi64(q, 52));
  const __m256d scale = _mm256_castsi256_pd(us);

  __m256d y = _mm256_mul_pd(
      scale,
      fmadd_pd(_mm256_set1_pd(0.26164653910292862), xm, _mm256_set1_pd(0.74499197366374936)));

  const __m256d v2 = _mm256_set1_pd(2.0);
  __m256d y3 = _mm256_mul_pd(_mm256_mul_pd(y, y), y);
  y = fnmadd_pd(y, _mm256_div_pd(_mm256_sub_pd(y3, ax), fmadd_pd(v2, y3, ax)), y);
  y3 = _mm256_mul_pd(_mm256_mul_pd(y, y), y);
  y = fnmadd_pd(y, _mm256_div_pd(_mm256_sub_pd(y3, ax), fmadd_pd(v2, y3, ax)), y);
  return y;
}

struct CmplxPd {
  __m256d re;
  __m256d im;
};

OQS_CMPLX_BATCH_FORCEINLINE CmplxPd c_add(CmplxPd a, CmplxPd b) noexcept
{
  return {_mm256_add_pd(a.re, b.re), _mm256_add_pd(a.im, b.im)};
}

OQS_CMPLX_BATCH_FORCEINLINE CmplxPd c_sub(CmplxPd a, CmplxPd b) noexcept
{
  return {_mm256_sub_pd(a.re, b.re), _mm256_sub_pd(a.im, b.im)};
}

OQS_CMPLX_BATCH_FORCEINLINE CmplxPd c_neg(CmplxPd a) noexcept
{
  return {neg_pd(a.re), neg_pd(a.im)};
}

OQS_CMPLX_BATCH_FORCEINLINE CmplxPd c_scale(CmplxPd a, __m256d s) noexcept
{
  return {_mm256_mul_pd(a.re, s), _mm256_mul_pd(a.im, s)};
}

OQS_CMPLX_BATCH_FORCEINLINE CmplxPd c_blendv(CmplxPd a, CmplxPd b, __m256d mask) noexcept
{
  return {_mm256_blendv_pd(a.re, b.re, mask), _mm256_blendv_pd(a.im, b.im, mask)};
}

OQS_CMPLX_BATCH_FORCEINLINE CmplxPd cmplx_mul(CmplxPd a, CmplxPd b) noexcept
{
  return {fmsub_pd(a.re, b.re, _mm256_mul_pd(a.im, b.im)),
          fmadd_pd(a.re, b.im, _mm256_mul_pd(a.im, b.re))};
}

OQS_CMPLX_BATCH_FORCEINLINE CmplxPd cmplx_mul_acc(CmplxPd a, CmplxPd b) noexcept
{
  return {diff_of_products_pd(a.re, b.re, a.im, b.im),
          sum_of_products_pd(a.re, b.im, a.im, b.re)};
}

OQS_CMPLX_BATCH_FORCEINLINE CmplxPd cmplx_sqr(CmplxPd a) noexcept
{
  return {_mm256_mul_pd(_mm256_sub_pd(a.re, a.im), _mm256_add_pd(a.re, a.im)),
          _mm256_mul_pd(_mm256_add_pd(a.re, a.re), a.im)};
}

OQS_CMPLX_BATCH_FORCEINLINE __m256d cmplx_norm2(CmplxPd z) noexcept
{
  return fmadd_pd(z.re, z.re, _mm256_mul_pd(z.im, z.im));
}

OQS_CMPLX_BATCH_FORCEINLINE __m256d cmplx_abs_fast(CmplxPd z) noexcept
{
  return _mm256_sqrt_pd(cmplx_norm2(z));
}

OQS_CMPLX_BATCH_FORCEINLINE __m256d cmplx_abs(CmplxPd z, __m256d m_active, __m256d& fb) noexcept
{
  const __m256d v_zero = _mm256_setzero_pd();
  const __m256d v_sq_lo = _mm256_set1_pd(1e-280);
  const __m256d v_sq_hi = _mm256_set1_pd(1e280);
  const __m256d n2 = cmplx_norm2(z);
  const __m256d z_zero = _mm256_and_pd(_mm256_cmp_pd(z.re, v_zero, _CMP_EQ_OQ),
                                       _mm256_cmp_pd(z.im, v_zero, _CMP_EQ_OQ));
  const __m256d ok = _mm256_or_pd(
      z_zero,
      _mm256_and_pd(_mm256_cmp_pd(n2, v_sq_lo, _CMP_GE_OQ),
                    _mm256_cmp_pd(n2, v_sq_hi, _CMP_LE_OQ)));
  fb = _mm256_or_pd(fb, _mm256_andnot_pd(ok, m_active));
  return _mm256_sqrt_pd(_mm256_max_pd(n2, v_zero));
}

OQS_CMPLX_BATCH_FORCEINLINE CmplxPd cmplx_inv(CmplxPd w, __m256d m_active, __m256d& fb) noexcept
{
  const __m256d v_one = _mm256_set1_pd(1.0);
  const __m256d v_sq_lo = _mm256_set1_pd(1e-280);
  const __m256d v_sq_hi = _mm256_set1_pd(1e280);
  const __m256d nw = cmplx_norm2(w);
  const __m256d ok = _mm256_and_pd(_mm256_cmp_pd(nw, v_sq_lo, _CMP_GE_OQ),
                                   _mm256_cmp_pd(nw, v_sq_hi, _CMP_LE_OQ));
  fb = _mm256_or_pd(fb, _mm256_andnot_pd(ok, m_active));
  const __m256d inv_nw = _mm256_div_pd(v_one, _mm256_blendv_pd(v_one, nw, ok));
  return {_mm256_mul_pd(w.re, inv_nw), _mm256_mul_pd(neg_pd(w.im), inv_nw)};
}

// Fast normal-range complex division using precomputed nw = |w|^2.
// Sets fallback bits for active lanes whose denominator or numerator norm leaves normal range.
OQS_CMPLX_BATCH_FORCEINLINE CmplxPd cmplx_div_with_nw(CmplxPd z, CmplxPd w, __m256d nw,
                                                      __m256d m_active, __m256d& fb) noexcept
{
  const __m256d v_one = _mm256_set1_pd(1.0);
  const __m256d v_sq_lo = _mm256_set1_pd(1e-280);
  const __m256d v_sq_hi = _mm256_set1_pd(1e280);
  const __m256d nz = cmplx_norm2(z);
  const __m256d ok = _mm256_and_pd(
      _mm256_and_pd(_mm256_cmp_pd(nw, v_sq_lo, _CMP_GE_OQ),
                    _mm256_cmp_pd(nw, v_sq_hi, _CMP_LE_OQ)),
      _mm256_cmp_pd(nz, v_sq_hi, _CMP_LE_OQ));
  fb = _mm256_or_pd(fb, _mm256_andnot_pd(ok, m_active));
  const __m256d inv_nw = _mm256_div_pd(v_one, _mm256_blendv_pd(v_one, nw, ok));
  const __m256d nr = fmadd_pd(z.re, w.re, _mm256_mul_pd(z.im, w.im));
  const __m256d ni = fmsub_pd(z.im, w.re, _mm256_mul_pd(z.re, w.im));
  return {_mm256_mul_pd(nr, inv_nw), _mm256_mul_pd(ni, inv_nw)};
}

OQS_CMPLX_BATCH_FORCEINLINE CmplxPd cmplx_div(CmplxPd z, CmplxPd w,
                                              __m256d m_active, __m256d& fb) noexcept
{
  return cmplx_div_with_nw(z, w, cmplx_norm2(w), m_active, fb);
}

// Non-faulting complex division for candidate selection (does not set fb; caller checks m_ok).
OQS_CMPLX_BATCH_FORCEINLINE CmplxPd cmplx_div_safe_cand(CmplxPd z, CmplxPd w,
                                                        __m256d nw, __m256d m_ok) noexcept
{
  const __m256d v_one = _mm256_set1_pd(1.0);
  const __m256d inv_nw = _mm256_div_pd(v_one, _mm256_blendv_pd(v_one, nw, m_ok));
  const __m256d nr = fmadd_pd(z.re, w.re, _mm256_mul_pd(z.im, w.im));
  const __m256d ni = fmsub_pd(z.im, w.re, _mm256_mul_pd(z.re, w.im));
  return {_mm256_mul_pd(nr, inv_nw), _mm256_mul_pd(ni, inv_nw)};
}

OQS_CMPLX_BATCH_FORCEINLINE CmplxPd cmplx_sqrt(CmplxPd z, __m256d m_active, __m256d& fb) noexcept
{
  const __m256d v_zero = _mm256_setzero_pd();
  const __m256d v_one = _mm256_set1_pd(1.0);
  const __m256d v_half = _mm256_set1_pd(0.5);
  const __m256d v_sq_lo = _mm256_set1_pd(1e-280);
  const __m256d v_sq_hi = _mm256_set1_pd(1e280);

  const __m256d n2 = cmplx_norm2(z);
  const __m256d z_zero = _mm256_and_pd(_mm256_cmp_pd(z.re, v_zero, _CMP_EQ_OQ),
                                       _mm256_cmp_pd(z.im, v_zero, _CMP_EQ_OQ));
  const __m256d ok = _mm256_or_pd(
      z_zero,
      _mm256_and_pd(_mm256_cmp_pd(n2, v_sq_lo, _CMP_GE_OQ),
                    _mm256_cmp_pd(n2, v_sq_hi, _CMP_LE_OQ)));
  fb = _mm256_or_pd(fb, _mm256_andnot_pd(ok, m_active));

  const __m256d r = _mm256_sqrt_pd(_mm256_max_pd(n2, v_zero));
  const __m256d w = _mm256_sqrt_pd(_mm256_mul_pd(v_half, _mm256_add_pd(r, abs_pd(z.re))));
  const __m256d m_w_nz = _mm256_cmp_pd(w, v_zero, _CMP_NEQ_OQ);
  const __m256d t = _mm256_blendv_pd(
      v_zero,
      _mm256_div_pd(_mm256_mul_pd(v_half, abs_pd(z.im)), _mm256_blendv_pd(v_one, w, m_w_nz)),
      m_w_nz);
  const __m256d m_re_ge0 = _mm256_cmp_pd(z.re, v_zero, _CMP_GE_OQ);
  return {_mm256_blendv_pd(t, w, m_re_ge0),
          copysign_pd(_mm256_blendv_pd(w, t, m_re_ge0), z.im)};
}

// Vectorized 4-wide principal complex cube root reusing fast_cbrt_pos_avx2 + fast_cos_acos3_avx2
// and the cancellation-free identity sin(a) = sin(3a) / (4*cos^2(a) - 1).
OQS_CMPLX_BATCH_FORCEINLINE CmplxPd cmplx_cbrt(CmplxPd w, __m256d m_active, __m256d& fb) noexcept
{
  const __m256d v_zero = _mm256_setzero_pd();
  const __m256d v_one = _mm256_set1_pd(1.0);
  const __m256d v_half = _mm256_set1_pd(0.5);
  const __m256d v_four = _mm256_set1_pd(4.0);
  const __m256d v_hsqrt3 = _mm256_set1_pd(0.86602540378443864676372317075294);
  const __m256d v_sq_lo = _mm256_set1_pd(1e-280);
  const __m256d v_sq_hi = _mm256_set1_pd(1e280);

  const __m256d n2 = cmplx_norm2(w);
  const __m256d w_zero = _mm256_and_pd(_mm256_cmp_pd(w.re, v_zero, _CMP_EQ_OQ),
                                       _mm256_cmp_pd(w.im, v_zero, _CMP_EQ_OQ));
  const __m256d in_range = _mm256_and_pd(_mm256_cmp_pd(n2, v_sq_lo, _CMP_GE_OQ),
                                         _mm256_cmp_pd(n2, v_sq_hi, _CMP_LE_OQ));
  const __m256d ok = _mm256_or_pd(w_zero, in_range);
  fb = _mm256_or_pd(fb, _mm256_andnot_pd(ok, m_active));

  const __m256d r = _mm256_sqrt_pd(_mm256_blendv_pd(v_one, n2, in_range));
  const __m256d inv_r = _mm256_div_pd(v_one, r);
  const __m256d t = _mm256_min_pd(_mm256_mul_pd(abs_pd(w.re), inv_r), v_one);
  const __m256d u = _mm256_mul_pd(abs_pd(w.im), inv_r);

  const __m256d r3 = _mm256_blendv_pd(fast_cbrt_pos_avx2(r), v_zero, w_zero);
  const __m256d ca = fast_cos_acos3_avx2(t);
  const __m256d sa = _mm256_div_pd(u, fmsub_pd(_mm256_mul_pd(v_four, ca), ca, v_one));

  const __m256d m_wr_ge0 = _mm256_cmp_pd(w.re, v_zero, _CMP_GE_OQ);
  const __m256d c_neg = fmadd_pd(v_hsqrt3, sa, _mm256_mul_pd(v_half, ca));
  const __m256d s_neg = fmsub_pd(v_hsqrt3, ca, _mm256_mul_pd(v_half, sa));
  const __m256d c_phi = _mm256_blendv_pd(c_neg, ca, m_wr_ge0);
  const __m256d s_phi = copysign_pd(_mm256_blendv_pd(s_neg, sa, m_wr_ge0), w.im);

  return {_mm256_mul_pd(r3, c_phi), _mm256_mul_pd(r3, s_phi)};
}

OQS_CMPLX_BATCH_FORCEINLINE void inv_abs_cmplx_avx2(CmplxPd z, __m256d m_active, __m256d& fb,
                                                    __m256d& abs_out, __m256d& inv_out) noexcept
{
  const __m256d v_zero = _mm256_setzero_pd();
  const __m256d v_one = _mm256_set1_pd(1.0);
  const __m256d v_sq_lo = _mm256_set1_pd(1e-280);
  const __m256d v_sq_hi = _mm256_set1_pd(1e280);

  const __m256d n2 = cmplx_norm2(z);
  const __m256d z_zero = _mm256_and_pd(_mm256_cmp_pd(z.re, v_zero, _CMP_EQ_OQ),
                                       _mm256_cmp_pd(z.im, v_zero, _CMP_EQ_OQ));
  const __m256d in_range = _mm256_and_pd(_mm256_cmp_pd(n2, v_sq_lo, _CMP_GE_OQ),
                                         _mm256_cmp_pd(n2, v_sq_hi, _CMP_LE_OQ));
  fb = _mm256_or_pd(fb, _mm256_andnot_pd(_mm256_or_pd(z_zero, in_range), m_active));

  const __m256d abs_nz = _mm256_sqrt_pd(_mm256_blendv_pd(v_one, n2, in_range));
  abs_out = _mm256_blendv_pd(abs_nz, v_zero, z_zero);
  inv_out = _mm256_blendv_pd(_mm256_div_pd(v_one, abs_nz), v_one, z_zero);
}

OQS_CMPLX_BATCH_FORCEINLINE __m256d err_ldlt_cmplx_avx2(CmplxPd vb, CmplxPd vc, CmplxPd vd,
                                                        __m256d inv_b, __m256d inv_c, __m256d inv_d,
                                                        CmplxPd d2, CmplxPd l1, CmplxPd l1sq,
                                                        CmplxPd l2, CmplxPd l3, __m256d v_two) noexcept
{
  const CmplxPd d2l2 = cmplx_mul(d2, l2);
  const CmplxPd r_b = c_sub(c_add(c_add(d2, l1sq), c_scale(l3, v_two)), vb);
  const CmplxPd r_c = c_sub(c_scale(c_add(d2l2, cmplx_mul(l1, l3)), v_two), vc);
  const CmplxPd r_d = c_sub(c_add(cmplx_mul(d2l2, l2), cmplx_sqr(l3)), vd);
  return fmadd_pd(cmplx_abs_fast(r_d), inv_d,
         fmadd_pd(cmplx_abs_fast(r_c), inv_c,
                  _mm256_mul_pd(cmplx_abs_fast(r_b), inv_b)));
}

OQS_CMPLX_BATCH_FORCEINLINE __m256d err_abc_cmplx_sym_avx2(CmplxPd va, CmplxPd vb, CmplxPd vc,
                                                           __m256d inv_a, __m256d inv_b, __m256d inv_c,
                                                           CmplxPd var_a, CmplxPd fix_a,
                                                           CmplxPd fix_b, CmplxPd oth_b) noexcept
{
  const CmplxPd r_c = c_sub(c_add(cmplx_mul(fix_b, fix_a), cmplx_mul(var_a, oth_b)), vc);
  const CmplxPd r_b = c_sub(c_add(c_add(fix_b, cmplx_mul(var_a, fix_a)), oth_b), vb);
  const CmplxPd r_a = c_sub(c_add(var_a, fix_a), va);
  return fmadd_pd(cmplx_abs_fast(r_a), inv_a,
         fmadd_pd(cmplx_abs_fast(r_b), inv_b,
                  _mm256_mul_pd(cmplx_abs_fast(r_c), inv_c)));
}

OQS_CMPLX_BATCH_FORCEINLINE void solve_quadratic_cmplx_avx2(CmplxPd p, CmplxPd q,
                                                            __m256d m_live, __m256d& fb,
                                                            CmplxPd& r0, CmplxPd& r1) noexcept
{
  const __m256d v_zero = _mm256_setzero_pd();
  const __m256d v_four = _mm256_set1_pd(4.0);
  const __m256d v_neg_half = _mm256_set1_pd(-0.5);

  const CmplxPd disc = c_sub(cmplx_sqr(p), c_scale(q, v_four));
  const CmplxPd sc = cmplx_sqrt(disc, m_live, fb);

  const CmplxPd zx1 = c_scale(c_add(p, sc), v_neg_half);
  const CmplxPd zx2 = c_scale(c_sub(p, sc), v_neg_half);

  const __m256d n1 = cmplx_norm2(zx1);
  const __m256d n2 = cmplx_norm2(zx2);
  const __m256d m_n1_gt = _mm256_cmp_pd(n1, n2, _CMP_GT_OQ);
  const CmplxPd zmax = c_blendv(zx2, zx1, m_n1_gt);
  const __m256d zm_n2 = _mm256_blendv_pd(n2, n1, m_n1_gt);

  const __m256d zm_zero = _mm256_and_pd(
      _mm256_cmp_pd(zmax.re, v_zero, _CMP_EQ_OQ),
      _mm256_cmp_pd(zmax.im, v_zero, _CMP_EQ_OQ));
  const __m256d m_div = _mm256_andnot_pd(zm_zero, m_live);
  CmplxPd zmin = cmplx_div_with_nw(q, zmax, zm_n2, m_div, fb);
  zmin.re = _mm256_andnot_pd(zm_zero, zmin.re);
  zmin.im = _mm256_andnot_pd(zm_zero, zmin.im);

  r0 = zmax;
  r1 = zmin;
}

template <bool TrackStats>
inline void solve_batch_cmplx_double_avx2(std::size_t N,
                                          const double* ar, const double* ai,
                                          const double* br, const double* bi,
                                          const double* cr, const double* ci,
                                          const double* dr, const double* di,
                                          double* re0, double* re1, double* re2, double* re3,
                                          double* im0, double* im1, double* im2, double* im3,
                                          std::size_t* fallback_count) noexcept
{
  thread_local quartic<double, std::complex<double>, false> scalar_solver;

  const double meps_s = std::numeric_limits<double>::epsilon();
  const double maxf_s = std::numeric_limits<double>::max();
  const double maxf2_s = std::sqrt(maxf_s) / 10.0;
  const double maxf3_s = std::cbrt(maxf_s) / 10.0;
  const double fact_d0_s = std::sqrt(meps_s);

  const __m256d v_zero = _mm256_setzero_pd();
  const __m256d v_one = _mm256_set1_pd(1.0);
  const __m256d v_two = _mm256_set1_pd(2.0);
  const __m256d v_three = _mm256_set1_pd(3.0);
  const __m256d v_neg_three = _mm256_set1_pd(-3.0);
  const __m256d v_four = _mm256_set1_pd(4.0);
  const __m256d v_eight = _mm256_set1_pd(8.0);
  const __m256d v_nine = _mm256_set1_pd(9.0);
  const __m256d v_24 = _mm256_set1_pd(24.0);
  const __m256d v_half = _mm256_set1_pd(0.5);
  const __m256d v_neg_half = _mm256_set1_pd(-0.5);
  const __m256d v_quarter = _mm256_set1_pd(0.25);
  const __m256d v_inv3 = _mm256_set1_pd(1.0 / 3.0);
  const __m256d v_neg_inv3 = _mm256_set1_pd(-1.0 / 3.0);
  const __m256d v_inv6 = _mm256_set1_pd(1.0 / 6.0);
  const __m256d v_inv9 = _mm256_set1_pd(1.0 / 9.0);
  const __m256d v_2_3 = _mm256_set1_pd(2.0 / 3.0);
  const __m256d v_hsqrt3 = _mm256_set1_pd(0.86602540378443864676372317075294);
  const __m256d v_meps_sq = _mm256_set1_pd(meps_s * meps_s);
  const __m256d v_tol64 = _mm256_set1_pd(64.0 * meps_s);
  const __m256d v_cancel_k = _mm256_set1_pd(0.0625);
  const __m256d v_fact_d0 = _mm256_set1_pd(fact_d0_s);
  const __m256d v_maxf = _mm256_set1_pd(maxf_s);
  const __m256d v_maxf2 = _mm256_set1_pd(maxf2_s);
  const __m256d v_maxf3 = _mm256_set1_pd(maxf3_s);
  const __m256d v_in_hi = _mm256_set1_pd(1e130);
  const __m256d v_in_lo = _mm256_set1_pd(1e-130);
  const __m256d v_sq_lo = _mm256_set1_pd(1e-280);
  const __m256d v_sq_hi = _mm256_set1_pd(1e280);
  const __m256d v_all_ones = _mm256_cmp_pd(v_zero, v_zero, _CMP_EQ_OQ);

  std::size_t fb_total = 0;
  const std::size_t n_vec = N & ~std::size_t(3);

  for (std::size_t i = 0; i < n_vec; i += 4)
    {
      const CmplxPd va = {_mm256_loadu_pd(ar + i), _mm256_loadu_pd(ai + i)};
      const CmplxPd vb = {_mm256_loadu_pd(br + i), _mm256_loadu_pd(bi + i)};
      const CmplxPd vc = {_mm256_loadu_pd(cr + i), _mm256_loadu_pd(ci + i)};
      const CmplxPd vd = {_mm256_loadu_pd(dr + i), _mm256_loadu_pd(di + i)};

      // Step 0: Extreme scaling, non-finite inputs, d == 0, and biquadratic (a == 0 && c == 0) guards
      const __m256d max_ab = _mm256_max_pd(
          _mm256_max_pd(abs_pd(va.re), abs_pd(va.im)),
          _mm256_max_pd(abs_pd(vb.re), abs_pd(vb.im)));
      const __m256d max_cd = _mm256_max_pd(
          _mm256_max_pd(abs_pd(vc.re), abs_pd(vc.im)),
          _mm256_max_pd(abs_pd(vd.re), abs_pd(vd.im)));
      const __m256d max_in = _mm256_max_pd(max_ab, max_cd);

      const __m256d m_d_zero = _mm256_and_pd(
          _mm256_cmp_pd(vd.re, v_zero, _CMP_EQ_OQ),
          _mm256_cmp_pd(vd.im, v_zero, _CMP_EQ_OQ));
      const __m256d m_biquad = _mm256_and_pd(
          _mm256_and_pd(_mm256_cmp_pd(va.re, v_zero, _CMP_EQ_OQ),
                        _mm256_cmp_pd(va.im, v_zero, _CMP_EQ_OQ)),
          _mm256_and_pd(_mm256_cmp_pd(vc.re, v_zero, _CMP_EQ_OQ),
                        _mm256_cmp_pd(vc.im, v_zero, _CMP_EQ_OQ)));
      const __m256d m_extreme = _mm256_or_pd(
          _mm256_cmp_pd(max_in, v_in_hi, _CMP_NLE_UQ),
          _mm256_cmp_pd(max_in, v_in_lo, _CMP_LT_OQ));

      __m256d fb = _mm256_or_pd(m_extreme, _mm256_or_pd(m_d_zero, m_biquad));
      __m256d m_live = _mm256_andnot_pd(fb, v_all_ones);

      // Step 1: Complex shift s and Horner-shifted coefficients aq, bq, cq, dq, g, h
      const CmplxPd diskr_s = cmplx_sqrt(
          c_sub(c_scale(cmplx_sqr(va), v_nine), c_scale(vb, v_24)), m_live, fb);
      const CmplxPd m3a = c_scale(va, v_neg_three);
      const CmplxPd sp = c_add(m3a, diskr_s);
      const CmplxPd sm = c_sub(m3a, diskr_s);
      const __m256d n_sp = cmplx_norm2(sp);
      const __m256d n_sm = cmplx_norm2(sm);
      const __m256d m_sp_gt = _mm256_cmp_pd(n_sp, n_sm, _CMP_GT_OQ);
      const CmplxPd s_den = c_blendv(sm, sp, m_sp_gt);
      const __m256d s_den_n2 = _mm256_blendv_pd(n_sm, n_sp, m_sp_gt);

      const __m256d m_b_nz = _mm256_or_pd(_mm256_cmp_pd(vb.re, v_zero, _CMP_NEQ_OQ),
                                          _mm256_cmp_pd(vb.im, v_zero, _CMP_NEQ_OQ));
      m_live = _mm256_andnot_pd(fb, v_all_ones);
      CmplxPd s = cmplx_div_with_nw(c_scale(vb, v_two), s_den, s_den_n2,
                                    _mm256_and_pd(m_live, m_b_nz), fb);
      s.re = _mm256_and_pd(s.re, m_b_nz);
      s.im = _mm256_and_pd(s.im, m_b_nz);

      const CmplxPd aq_s = c_add(va, c_scale(s, v_four));
      const CmplxPd bq_s = c_add(vb, cmplx_mul(c_scale(s, v_three), c_add(va, c_scale(s, v_two))));
      const CmplxPd cq_s = c_add(
          vc, cmplx_mul(s, c_add(c_scale(vb, v_two),
                                 cmplx_mul(s, c_add(c_scale(va, v_three), c_scale(s, v_four))))));
      const CmplxPd dq_s = c_add(
          vd, cmplx_mul(s, c_add(vc, cmplx_mul(s, c_add(vb, cmplx_mul(s, c_add(va, s)))))));

      const CmplxPd gg = c_scale(cmplx_sqr(bq_s), v_inv9);
      const CmplxPd hh = cmplx_mul(aq_s, cq_s);
      const CmplxPd g = c_sub(c_sub(hh, c_scale(dq_s, v_four)), c_scale(gg, v_three));
      const CmplxPd h_num = cmplx_mul(c_sub(c_add(c_scale(dq_s, v_eight), hh), c_scale(gg, v_two)), bq_s);
      const CmplxPd h = c_sub(c_sub(c_scale(h_num, v_inv3), cmplx_sqr(cq_s)),
                              cmplx_mul(dq_s, cmplx_sqr(aq_s)));

      // Step 2: Depressed complex cubic x^3 + g*x + h = 0
      const CmplxPd Q = c_scale(g, v_neg_inv3);
      const CmplxPd R = c_scale(h, v_half);

      const __m256d q_l1 = _mm256_add_pd(abs_pd(Q.re), abs_pd(Q.im));
      const __m256d r_l1 = _mm256_add_pd(abs_pd(R.re), abs_pd(R.im));
      fb = _mm256_or_pd(fb, _mm256_or_pd(_mm256_cmp_pd(q_l1, v_maxf3, _CMP_NLE_UQ),
                                         _mm256_cmp_pd(r_l1, v_maxf2, _CMP_NLE_UQ)));
      m_live = _mm256_andnot_pd(fb, v_all_ones);

      const CmplxPd Q3 = cmplx_mul(cmplx_sqr(Q), Q);
      const CmplxPd R2 = cmplx_sqr(R);
      const CmplxPd K = cmplx_sqrt(c_sub(R2, Q3), m_live, fb);
      const __m256d dot = fmadd_pd(R.re, K.re, _mm256_mul_pd(R.im, K.im));
      const __m256d m_dot_ge0 = _mm256_cmp_pd(dot, v_zero, _CMP_GE_OQ);
      const CmplxPd w_cb = c_blendv(c_sub(R, K), c_add(R, K), m_dot_ge0);

      m_live = _mm256_andnot_pd(fb, v_all_ones);
      const CmplxPd A = c_neg(cmplx_cbrt(w_cb, m_live, fb));
      const __m256d m_A_nz = _mm256_or_pd(_mm256_cmp_pd(A.re, v_zero, _CMP_NEQ_OQ),
                                          _mm256_cmp_pd(A.im, v_zero, _CMP_NEQ_OQ));
      m_live = _mm256_andnot_pd(fb, v_all_ones);
      CmplxPd B = cmplx_div(Q, A, _mm256_and_pd(m_live, m_A_nz), fb);
      B.re = _mm256_and_pd(B.re, m_A_nz);
      B.im = _mm256_and_pd(B.im, m_A_nz);

      const CmplxPd ApB = c_add(A, B);
      const CmplxPd AmB = c_sub(A, B);
      const CmplxPd half_ApB = c_scale(ApB, v_neg_half);
      const CmplxPd i_s3_AmB = {neg_pd(_mm256_mul_pd(v_hsqrt3, AmB.im)),
                                _mm256_mul_pd(v_hsqrt3, AmB.re)};
      const CmplxPd asol1 = c_add(half_ApB, i_s3_AmB);
      const CmplxPd asol2 = c_sub(half_ApB, i_s3_AmB);

      const __m256d n_a0 = cmplx_norm2(ApB);
      const __m256d n_a1 = cmplx_norm2(asol1);
      const __m256d n_a2 = cmplx_norm2(asol2);
      const __m256d m_a1_gt = _mm256_cmp_pd(n_a1, n_a0, _CMP_GT_OQ);
      CmplxPd x = c_blendv(ApB, asol1, m_a1_gt);
      const __m256d n_best01 = _mm256_blendv_pd(n_a0, n_a1, m_a1_gt);
      const __m256d m_a2_gt = _mm256_cmp_pd(n_a2, n_best01, _CMP_GT_OQ);
      x = c_blendv(x, asol2, m_a2_gt);

      // Step 3: Vectorized complex phi0 Newton-Raphson refinement (up to 8 iters)
      CmplxPd xsq = cmplx_sqr(x);
      const CmplxPd xxx = cmplx_mul(x, xsq);
      const CmplxPd gx = cmplx_mul(g, x);
      CmplxPd f = c_add(cmplx_mul(x, c_add(xsq, g)), h);
      __m256d fn2 = cmplx_norm2(f);
      const __m256d maxtt_n2 = _mm256_max_pd(
          cmplx_norm2(xxx), _mm256_max_pd(cmplx_norm2(gx), cmplx_norm2(h)));
      __m256d active_phi = _mm256_andnot_pd(
          fb, _mm256_cmp_pd(fn2, _mm256_mul_pd(v_meps_sq, maxtt_n2), _CMP_GT_OQ));

      if (_mm256_movemask_pd(active_phi) != 0)
        {
          for (int iter = 0; iter < 8; ++iter)
            {
              const CmplxPd df = c_add(c_scale(xsq, v_three), g);
              const __m256d df_n2 = cmplx_norm2(df);
              const __m256d df_ok = _mm256_and_pd(
                  _mm256_cmp_pd(df_n2, v_sq_lo, _CMP_GE_OQ),
                  _mm256_cmp_pd(df_n2, v_sq_hi, _CMP_LE_OQ));
              active_phi = _mm256_and_pd(active_phi, df_ok);
              if (_mm256_movemask_pd(active_phi) == 0)
                break;

              const CmplxPd step = cmplx_div_safe_cand(f, df, df_n2, active_phi);
              const CmplxPd x_new = c_sub(x, step);
              const CmplxPd xsq_new = cmplx_sqr(x_new);
              const CmplxPd f_new = c_add(cmplx_mul(x_new, c_add(xsq_new, g)), h);
              const __m256d fn2_new = cmplx_norm2(f_new);

              const __m256d improved = _mm256_and_pd(
                  active_phi, _mm256_cmp_pd(fn2_new, fn2, _CMP_LT_OQ));
              x = c_blendv(x, x_new, improved);
              xsq = c_blendv(xsq, xsq_new, improved);
              f = c_blendv(f, f_new, improved);
              fn2 = _mm256_blendv_pd(fn2, fn2_new, improved);
              active_phi = _mm256_and_pd(improved, _mm256_cmp_pd(fn2, v_zero, _CMP_GT_OQ));
              if (_mm256_movemask_pd(active_phi) == 0)
                break;
            }
        }

      const CmplxPd phi0 = x;
      fb = _mm256_or_pd(
          fb, _mm256_cmp_pd(_mm256_add_pd(abs_pd(phi0.re), abs_pd(phi0.im)), v_maxf, _CMP_NLE_UQ));
      m_live = _mm256_andnot_pd(fb, v_all_ones);

      // Step 4: Precomputed reciprocals & Complex LDLT (Candidate 1 fast path + 2/3)
      __m256d abs_a, inv_a, abs_b, inv_b, abs_c, inv_c, abs_d, inv_d;
      inv_abs_cmplx_avx2(va, m_live, fb, abs_a, inv_a);
      inv_abs_cmplx_avx2(vb, m_live, fb, abs_b, inv_b);
      inv_abs_cmplx_avx2(vc, m_live, fb, abs_c, inv_c);
      inv_abs_cmplx_avx2(vd, m_live, fb, abs_d, inv_d);
      (void)abs_c;
      (void)abs_d;
      const __m256d abs_phi0 = cmplx_abs(phi0, m_live, fb);

      const CmplxPd l1 = c_scale(va, v_half);
      const CmplxPd l3 = c_add(c_scale(vb, v_inv6), c_scale(phi0, v_half));
      const CmplxPd del2 = c_sub(vc, cmplx_mul(va, l3));
      const CmplxPd b23 = c_scale(vb, v_2_3);
      const CmplxPd l1sq = cmplx_sqr(l1);
      const CmplxPd bl311 = c_sub(c_sub(b23, phi0), l1sq);
      const __m256d d2_scale = fmadd_pd(
          v_quarter, _mm256_mul_pd(abs_a, abs_a),
          fmadd_pd(v_2_3, abs_b, abs_phi0));

      const CmplxPd two_bl = c_scale(bl311, v_two);
      const __m256d two_bl_n2 = cmplx_norm2(two_bl);
      const __m256d m_bl_ok = _mm256_and_pd(
          _mm256_cmp_pd(two_bl_n2, v_sq_lo, _CMP_GE_OQ),
          _mm256_cmp_pd(two_bl_n2, v_sq_hi, _CMP_LE_OQ));

      CmplxPd d2 = bl311;
      CmplxPd l2 = cmplx_div_safe_cand(del2, two_bl, two_bl_n2, m_bl_ok);
      const __m256d res0 = err_ldlt_cmplx_avx2(vb, vc, vd, inv_b, inv_c, inv_d,
                                               d2, l1, l1sq, l2, l3, v_two);
      __m256d d2_n2 = cmplx_norm2(d2);
      __m256d abs_d2 = _mm256_sqrt_pd(_mm256_max_pd(d2_n2, v_zero));

      const __m256d ldlt_fast = _mm256_and_pd(
          _mm256_and_pd(m_bl_ok, _mm256_cmp_pd(res0, v_tol64, _CMP_LE_OQ)),
          _mm256_cmp_pd(abs_d2, _mm256_mul_pd(v_cancel_k, d2_scale), _CMP_GE_OQ));
      const __m256d need_ldlt_alt = _mm256_andnot_pd(_mm256_or_pd(fb, ldlt_fast), v_all_ones);

      if (_mm256_movemask_pd(need_ldlt_alt) != 0)
        {
          const __m256d v_inf = _mm256_set1_pd(std::numeric_limits<double>::infinity());
          __m256d best_res = _mm256_blendv_pd(v_inf, res0, m_bl_ok);
          CmplxPd best_d2 = {_mm256_and_pd(bl311.re, m_bl_ok), _mm256_and_pd(bl311.im, m_bl_ok)};
          CmplxPd best_l2 = {_mm256_and_pd(l2.re, m_bl_ok), _mm256_and_pd(l2.im, m_bl_ok)};

          const CmplxPd dml3l3 = c_sub(vd, cmplx_sqr(l3));
          const __m256d del2_n2 = cmplx_norm2(del2);
          const __m256d m_del2_ok = _mm256_and_pd(
              _mm256_cmp_pd(del2_n2, v_sq_lo, _CMP_GE_OQ),
              _mm256_cmp_pd(del2_n2, v_sq_hi, _CMP_LE_OQ));
          const CmplxPd l2_alt = cmplx_div_safe_cand(c_scale(dml3l3, v_two), del2, del2_n2, m_del2_ok);

          const CmplxPd two_l2_alt = c_scale(l2_alt, v_two);
          const __m256d two_l2_n2 = cmplx_norm2(two_l2_alt);
          const __m256d m_c2_ok = _mm256_and_pd(
              m_del2_ok,
              _mm256_and_pd(_mm256_cmp_pd(two_l2_n2, v_sq_lo, _CMP_GE_OQ),
                            _mm256_cmp_pd(two_l2_n2, v_sq_hi, _CMP_LE_OQ)));
          const CmplxPd d2_c2 = cmplx_div_safe_cand(del2, two_l2_alt, two_l2_n2, m_c2_ok);
          const __m256d res_c2 = err_ldlt_cmplx_avx2(vb, vc, vd, inv_b, inv_c, inv_d,
                                                     d2_c2, l1, l1sq, l2_alt, l3, v_two);
          const __m256d take_c2 = _mm256_and_pd(m_c2_ok, _mm256_cmp_pd(res_c2, best_res, _CMP_LT_OQ));
          best_res = _mm256_blendv_pd(best_res, res_c2, take_c2);
          best_d2 = c_blendv(best_d2, d2_c2, take_c2);
          best_l2 = c_blendv(best_l2, l2_alt, take_c2);

          const __m256d res_c3 = err_ldlt_cmplx_avx2(vb, vc, vd, inv_b, inv_c, inv_d,
                                                     bl311, l1, l1sq, l2_alt, l3, v_two);
          const __m256d take_c3 = _mm256_and_pd(m_del2_ok, _mm256_cmp_pd(res_c3, best_res, _CMP_LT_OQ));
          best_d2 = c_blendv(best_d2, bl311, take_c3);
          best_l2 = c_blendv(best_l2, l2_alt, take_c3);

          d2 = c_blendv(d2, best_d2, need_ldlt_alt);
          l2 = c_blendv(l2, best_l2, need_ldlt_alt);
          d2_n2 = cmplx_norm2(d2);
          abs_d2 = _mm256_sqrt_pd(_mm256_max_pd(d2_n2, v_zero));
        }

      // Flag Case 3 (|d2| <= fact_d0 * d2_scale, including d2 == 0) or out-of-range d2/l2
      const __m256d d2_valid = _mm256_and_pd(
          _mm256_cmp_pd(abs_d2, _mm256_mul_pd(v_fact_d0, d2_scale), _CMP_GT_OQ),
          _mm256_and_pd(
              _mm256_and_pd(_mm256_cmp_pd(d2_n2, v_sq_lo, _CMP_GE_OQ),
                            _mm256_cmp_pd(d2_n2, v_sq_hi, _CMP_LE_OQ)),
              _mm256_cmp_pd(_mm256_add_pd(abs_pd(l2.re), abs_pd(l2.im)), v_maxf, _CMP_LE_OQ)));
      fb = _mm256_or_pd(fb, _mm256_andnot_pd(d2_valid, v_all_ones));
      m_live = _mm256_andnot_pd(fb, v_all_ones);

      // Step 5: Complex quadratic factor assembly (acx, bcx, ccx, dcx)
      const CmplxPd gamma = cmplx_sqrt(c_neg(d2), m_live, fb);
      const CmplxPd gl2 = cmplx_mul(gamma, l2);
      CmplxPd acx = c_add(l1, gamma);
      CmplxPd bcx = c_add(l3, gl2);
      CmplxPd ccx = c_sub(l1, gamma);
      CmplxPd dcx = c_sub(l3, gl2);

      // Single-division refinement of bcx / dcx via vd
      const __m256d n_bcx = cmplx_norm2(bcx);
      const __m256d n_dcx = cmplx_norm2(dcx);
      const __m256d m_dcx_lt = _mm256_cmp_pd(n_dcx, n_bcx, _CMP_LT_OQ);
      const __m256d m_dcx_gt = _mm256_cmp_pd(n_dcx, n_bcx, _CMP_GT_OQ);
      const __m256d m_bd_any = _mm256_or_pd(m_dcx_lt, m_dcx_gt);
      const CmplxPd den_bd = c_blendv(dcx, bcx, m_dcx_lt);
      const __m256d den_bd_n2 = _mm256_blendv_pd(n_dcx, n_bcx, m_dcx_lt);
      m_live = _mm256_andnot_pd(fb, v_all_ones);
      const CmplxPd quot_bd = cmplx_div_with_nw(vd, den_bd, den_bd_n2,
                                                _mm256_and_pd(m_live, m_bd_any), fb);
      dcx = c_blendv(dcx, quot_bd, m_dcx_lt);
      bcx = c_blendv(bcx, quot_bd, m_dcx_gt);

      // Fast division-free alpha candidate (O3), with vectorized 2-candidate backup
      const __m256d m_acx_lt = _mm256_cmp_pd(cmplx_norm2(acx), cmplx_norm2(ccx), _CMP_LT_OQ);
      const CmplxPd fix_a = c_blendv(acx, ccx, m_acx_lt);
      const CmplxPd fix_b = c_blendv(dcx, bcx, m_acx_lt);
      const CmplxPd oth_b = c_blendv(bcx, dcx, m_acx_lt);

      CmplxPd best_var = c_sub(va, fix_a);
      __m256d best_err = err_abc_cmplx_sym_avx2(va, vb, vc, inv_a, inv_b, inv_c,
                                                best_var, fix_a, fix_b, oth_b);
      m_live = _mm256_andnot_pd(fb, v_all_ones);
      const __m256d need_abc_alt = _mm256_and_pd(
          m_live, _mm256_cmp_pd(best_err, v_tol64, _CMP_NLE_UQ));

      if (_mm256_movemask_pd(need_abc_alt) != 0)
        {
          const __m256d ob_n2 = cmplx_norm2(oth_b);
          const __m256d m_ob_ok = _mm256_and_pd(
              need_abc_alt,
              _mm256_and_pd(_mm256_cmp_pd(ob_n2, v_sq_lo, _CMP_GE_OQ),
                            _mm256_cmp_pd(ob_n2, v_sq_hi, _CMP_LE_OQ)));
          const CmplxPd v2 = cmplx_div_safe_cand(c_sub(vc, cmplx_mul(fix_b, fix_a)), oth_b, ob_n2, m_ob_ok);
          const __m256d e2 = err_abc_cmplx_sym_avx2(va, vb, vc, inv_a, inv_b, inv_c,
                                                    v2, fix_a, fix_b, oth_b);
          const __m256d take2 = _mm256_and_pd(m_ob_ok, _mm256_cmp_pd(e2, best_err, _CMP_LT_OQ));
          best_err = _mm256_blendv_pd(best_err, e2, take2);
          best_var = c_blendv(best_var, v2, take2);

          const __m256d fa_n2 = cmplx_norm2(fix_a);
          const __m256d m_fa_ok = _mm256_and_pd(
              need_abc_alt,
              _mm256_and_pd(_mm256_cmp_pd(fa_n2, v_sq_lo, _CMP_GE_OQ),
                            _mm256_cmp_pd(fa_n2, v_sq_hi, _CMP_LE_OQ)));
          const CmplxPd v3 = cmplx_div_safe_cand(c_sub(c_sub(vb, oth_b), fix_b), fix_a, fa_n2, m_fa_ok);
          const __m256d e3 = err_abc_cmplx_sym_avx2(va, vb, vc, inv_a, inv_b, inv_c,
                                                    v3, fix_a, fix_b, oth_b);
          const __m256d take3 = _mm256_and_pd(m_fa_ok, _mm256_cmp_pd(e3, best_err, _CMP_LT_OQ));
          best_var = c_blendv(best_var, v3, take3);
        }

      acx = c_blendv(acx, best_var, m_acx_lt);
      ccx = c_blendv(best_var, ccx, m_acx_lt);

      // Step 6: Vectorized 4D complex Newton-Raphson (NRabcdCCmplx), up to 8 iterations
      CmplxPd x0 = acx, x1 = bcx, x2 = ccx, x3 = dcx;
      CmplxPd xm0 = x0, xm1 = x1, xm2 = x2, xm3 = x3;

      CmplxPd f0 = c_sub(cmplx_mul_acc(x1, x3), vd);
      CmplxPd f1 = c_sub(c_add(cmplx_mul_acc(x1, x2), cmplx_mul_acc(x0, x3)), vc);
      CmplxPd f2 = c_sub(c_add(c_add(x1, cmplx_mul_acc(x0, x2)), x3), vb);
      CmplxPd f3 = c_sub(c_add(x0, x2), va);

      __m256d errf = fmadd_pd(cmplx_abs_fast(f3), inv_a,
                     fmadd_pd(cmplx_abs_fast(f2), inv_b,
                     fmadd_pd(cmplx_abs_fast(f1), inv_c,
                              _mm256_mul_pd(cmplx_abs_fast(f0), inv_d))));
      __m256d errfmin = errf;

      m_live = _mm256_andnot_pd(fb, v_all_ones);
      __m256d active_nr = _mm256_and_pd(m_live, _mm256_cmp_pd(errf, v_zero, _CMP_GT_OQ));

      if (_mm256_movemask_pd(active_nr) != 0)
        {
          for (int iter = 0; iter < 8; ++iter)
            {
              const CmplxPd x02 = c_sub(x0, x2);
              const CmplxPd x31 = c_sub(x3, x1);
              const CmplxPd j02 = c_sub(cmplx_mul(x1, x2), cmplx_mul(x0, x3));
              const CmplxPd det = c_sub(cmplx_sqr(x31), cmplx_mul(x02, j02));

              const __m256d det_n2 = cmplx_norm2(det);
              const __m256d det_ok = _mm256_and_pd(
                  _mm256_cmp_pd(det_n2, v_sq_lo, _CMP_GE_OQ),
                  _mm256_cmp_pd(det_n2, v_sq_hi, _CMP_LE_OQ));
              fb = _mm256_or_pd(fb, _mm256_andnot_pd(det_ok, active_nr));
              active_nr = _mm256_and_pd(active_nr, det_ok);
              if (_mm256_movemask_pd(active_nr) == 0)
                break;

              const __m256d inv_det_n2 = _mm256_div_pd(
                  v_one, _mm256_blendv_pd(v_one, det_n2, active_nr));
              const CmplxPd inv_det = {_mm256_mul_pd(det.re, inv_det_n2),
                                       _mm256_mul_pd(neg_pd(det.im), inv_det_n2)};

              const CmplxPd j03 = c_neg(c_add(cmplx_mul(x1, x31), cmplx_mul(x0, j02)));
              const CmplxPd j10 = c_add(cmplx_mul(x0, x02), x31);
              const CmplxPd j23 = c_add(cmplx_mul(j02, x2), cmplx_mul(x31, x3));
              const CmplxPd j30 = c_neg(c_add(cmplx_mul(x2, x02), x31));

              const CmplxPd t = c_add(c_add(cmplx_mul(x02, f0), cmplx_mul(x31, f1)),
                                      cmplx_mul(j02, f2));
              const CmplxPd s_nr = c_add(c_add(cmplx_mul(x02, f1), cmplx_mul(x31, f2)),
                                         cmplx_mul(j02, f3));

              const CmplxPd dx0 = c_add(t, cmplx_mul(j03, f3));
              const CmplxPd dx1 = c_sub(cmplx_mul(j10, f0), cmplx_mul(x1, s_nr));
              const CmplxPd dx2 = c_sub(cmplx_mul(j23, f3), t);
              const CmplxPd dx3 = c_add(cmplx_mul(j30, f0), cmplx_mul(x3, s_nr));

              x0 = c_sub(x0, cmplx_mul(dx0, inv_det));
              x1 = c_sub(x1, cmplx_mul(dx1, inv_det));
              x2 = c_sub(x2, cmplx_mul(dx2, inv_det));
              x3 = c_sub(x3, cmplx_mul(dx3, inv_det));

              f0 = c_sub(cmplx_mul_acc(x1, x3), vd);
              f1 = c_sub(c_add(cmplx_mul_acc(x1, x2), cmplx_mul_acc(x0, x3)), vc);
              f2 = c_sub(c_add(c_add(x1, cmplx_mul_acc(x0, x2)), x3), vb);
              f3 = c_sub(c_add(x0, x2), va);

              const __m256d errfold = errf;
              errf = fmadd_pd(cmplx_abs_fast(f3), inv_a,
                     fmadd_pd(cmplx_abs_fast(f2), inv_b,
                     fmadd_pd(cmplx_abs_fast(f1), inv_c,
                              _mm256_mul_pd(cmplx_abs_fast(f0), inv_d))));

              const __m256d better = _mm256_and_pd(
                  active_nr, _mm256_cmp_pd(errf, errfmin, _CMP_LT_OQ));
              errfmin = _mm256_blendv_pd(errfmin, errf, better);
              xm0 = c_blendv(xm0, x0, better);
              xm1 = c_blendv(xm1, x1, better);
              xm2 = c_blendv(xm2, x2, better);
              xm3 = c_blendv(xm3, x3, better);

              active_nr = _mm256_and_pd(
                  active_nr,
                  _mm256_and_pd(
                      _mm256_cmp_pd(errf, v_zero, _CMP_GT_OQ),
                      _mm256_cmp_pd(errf, errfold, _CMP_LT_OQ)));
              if (_mm256_movemask_pd(active_nr) == 0)
                break;
            }
        }

      fb = _mm256_or_pd(fb, _mm256_and_pd(m_live, _mm256_cmp_pd(errfmin, v_tol64, _CMP_NLE_UQ)));
      m_live = _mm256_andnot_pd(fb, v_all_ones);

      // Step 7: Two vectorized complex quadratic solves
      CmplxPd r0, r1, r2, r3;
      solve_quadratic_cmplx_avx2(xm0, xm1, m_live, fb, r0, r1);
      solve_quadratic_cmplx_avx2(xm2, xm3, m_live, fb, r2, r3);

      // Step 8: Final finiteness guard, store, and selective scalar fallback
      const __m256d sum_abs = _mm256_add_pd(
          _mm256_add_pd(_mm256_add_pd(abs_pd(r0.re), abs_pd(r0.im)),
                        _mm256_add_pd(abs_pd(r1.re), abs_pd(r1.im))),
          _mm256_add_pd(_mm256_add_pd(abs_pd(r2.re), abs_pd(r2.im)),
                        _mm256_add_pd(abs_pd(r3.re), abs_pd(r3.im))));
      fb = _mm256_or_pd(fb, _mm256_cmp_pd(sum_abs, v_maxf, _CMP_NLE_UQ));

      const int fb_mask = _mm256_movemask_pd(fb);

      if (fb_mask == 0)
        {
          _mm256_storeu_pd(re0 + i, r0.re);
          _mm256_storeu_pd(re1 + i, r1.re);
          _mm256_storeu_pd(re2 + i, r2.re);
          _mm256_storeu_pd(re3 + i, r3.re);
          _mm256_storeu_pd(im0 + i, r0.im);
          _mm256_storeu_pd(im1 + i, r1.im);
          _mm256_storeu_pd(im2 + i, r2.im);
          _mm256_storeu_pd(im3 + i, r3.im);
        }
      else
        {
          double sar[4], sai[4], sbr[4], sbi[4], scr[4], sci[4], sdr[4], sdi[4];
          _mm256_storeu_pd(sar, va.re);
          _mm256_storeu_pd(sai, va.im);
          _mm256_storeu_pd(sbr, vb.re);
          _mm256_storeu_pd(sbi, vb.im);
          _mm256_storeu_pd(scr, vc.re);
          _mm256_storeu_pd(sci, vc.im);
          _mm256_storeu_pd(sdr, vd.re);
          _mm256_storeu_pd(sdi, vd.im);

          if (fb_mask != 0xF)
            {
              _mm256_storeu_pd(re0 + i, r0.re);
              _mm256_storeu_pd(re1 + i, r1.re);
              _mm256_storeu_pd(re2 + i, r2.re);
              _mm256_storeu_pd(re3 + i, r3.re);
              _mm256_storeu_pd(im0 + i, r0.im);
              _mm256_storeu_pd(im1 + i, r1.im);
              _mm256_storeu_pd(im2 + i, r2.im);
              _mm256_storeu_pd(im3 + i, r3.im);
            }

          for (int lane = 0; lane < 4; ++lane)
            {
              if (fb_mask & (1 << lane))
                {
                  if constexpr (TrackStats)
                    ++fb_total;
                  solve_scalar_cmplx_lane(scalar_solver,
                                          sar[lane], sai[lane], sbr[lane], sbi[lane],
                                          scr[lane], sci[lane], sdr[lane], sdi[lane],
                                          re0, re1, re2, re3, im0, im1, im2, im3,
                                          i + static_cast<std::size_t>(lane));
                }
            }
        }
    }

  for (std::size_t i = n_vec; i < N; ++i)
    {
      solve_scalar_cmplx_lane(scalar_solver,
                              ar[i], ai[i], br[i], bi[i],
                              cr[i], ci[i], dr[i], di[i],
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
// Portable dispatch implementation
// ============================================================================

template <bool TrackStats>
inline void solve_batch_cmplx_double_impl(std::size_t N,
                                          const double* ar, const double* ai,
                                          const double* br, const double* bi,
                                          const double* cr, const double* ci,
                                          const double* dr, const double* di,
                                          double* re0, double* re1, double* re2, double* re3,
                                          double* im0, double* im1, double* im2, double* im3,
                                          std::size_t* fallback_count) noexcept
{
#if defined(__AVX2__)
  solve_batch_cmplx_double_avx2<TrackStats>(N, ar, ai, br, bi, cr, ci, dr, di,
                                            re0, re1, re2, re3, im0, im1, im2, im3,
                                            fallback_count);
#else
  thread_local quartic<double, std::complex<double>, false> scalar_solver;
  for (std::size_t i = 0; i < N; ++i)
    {
      solve_scalar_cmplx_lane(scalar_solver,
                              ar[i], ai[i], br[i], bi[i],
                              cr[i], ci[i], dr[i], di[i],
                              re0, re1, re2, re3, im0, im1, im2, im3, i);
    }
  if constexpr (TrackStats)
    {
      if (fallback_count != nullptr)
        *fallback_count = N;
    }
#endif
}

} // namespace oqs_batch_cmplx_detail

// ============================================================================
// Public Complex Batch APIs
// ============================================================================

inline void solve_batch_cmplx_double(std::size_t N,
                                     const double* ar, const double* ai,
                                     const double* br, const double* bi,
                                     const double* cr, const double* ci,
                                     const double* dr, const double* di,
                                     double* re0, double* re1, double* re2, double* re3,
                                     double* im0, double* im1, double* im2, double* im3) noexcept
{
  oqs_batch_cmplx_detail::solve_batch_cmplx_double_impl<false>(
      N, ar, ai, br, bi, cr, ci, dr, di,
      re0, re1, re2, re3, im0, im1, im2, im3, nullptr);
}

inline void solve_batch_cmplx_double(std::size_t N,
                                     const double* ar, const double* ai,
                                     const double* br, const double* bi,
                                     const double* cr, const double* ci,
                                     const double* dr, const double* di,
                                     double* const re[4], double* const im[4]) noexcept
{
  oqs_batch_cmplx_detail::solve_batch_cmplx_double_impl<false>(
      N, ar, ai, br, bi, cr, ci, dr, di,
      re[0], re[1], re[2], re[3],
      im[0], im[1], im[2], im[3],
      nullptr);
}

#endif // QUARTIC_BATCH_CMPLX_HPP
