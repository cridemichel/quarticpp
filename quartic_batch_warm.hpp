// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-quarticpp-Commercial
// Copyright (c) 2026 Cristiano De Michele
// See LICENSE (GPL-3.0) and LICENSE-COMMERCIAL.md for commercial licensing.

#ifndef QUARTIC_BATCH_WARM_HPP
#define QUARTIC_BATCH_WARM_HPP

// ============================================================================
// quartic_batch_warm.hpp — Vectorized AVX2+FMA Warm-Start Batch Solver (O7+O8)
// ============================================================================
//
// Combines caller-owned SoA real quadratic factor hints (O7) with 4-wide
// AVX2+FMA batched Newton-Raphson refinement and SIMD miss-tile fallback (O8):
//
//   x^4 + a*x^3 + b*x^2 + c*x + d = (x^2 + aq*x + bq)(x^2 + cq*x + dq)
//
// Properties:
//   - Stateless, thread-safe, order-independent (all hint state is caller-owned).
//   - Zero heap allocations inside hot solve loops (fixed 64-lane stack tile).
//   - Compile-time-constant-N safe (n_vec = N & ~std::size_t(3)).
//   - Full portability: AVX2+FMA, AVX2 without FMA (-mavx2 -mno-fma), and
//     scalar fallback via quartic_warm.hpp when AVX2 is unavailable.
// ============================================================================

#include "./quartic_batch.hpp"
#include "./quartic_warm.hpp"

#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>

#if defined(__AVX2__)
#include <immintrin.h>
#endif

struct QuarticBatchWarmHintsDouble {
  double* aq = nullptr;
  double* bq = nullptr;
  double* cq = nullptr;
  double* dq = nullptr;
  std::uint8_t* valid = nullptr; // 0 = cold, non-zero = valid unscaled real factors
};

namespace oqs_batch_warm_detail {

OQS_ALWAYS_INLINE bool hints_have_storage(const QuarticBatchWarmHintsDouble& h) noexcept
{
  return (h.aq != nullptr) && (h.bq != nullptr) && (h.cq != nullptr) &&
         (h.dq != nullptr) && (h.valid != nullptr);
}

inline void extract_hint_lane_scalar(double r0, double i0,
                                     double r1, double i1,
                                     double r2, double i2,
                                     double r3, double i3,
                                     double& out_aq, double& out_bq,
                                     double& out_cq, double& out_dq,
                                     std::uint8_t& out_valid) noexcept
{
  const std::complex<double> roots[4] = {
      std::complex<double>(r0, i0),
      std::complex<double>(r1, i1),
      std::complex<double>(r2, i2),
      std::complex<double>(r3, i3)
  };
  QuarticFactorHint<double> h;
  oqs_warm_detail::extract_hint_from_roots<double, std::complex<double>>(roots, h);
  if (h.valid)
    {
      out_aq = h.aq;
      out_bq = h.bq;
      out_cq = h.cq;
      out_dq = h.dq;
      out_valid = 1;
    }
  else
    {
      out_valid = 0;
    }
}

inline bool try_solve_lane_scalar(double a, double b, double c, double d,
                                  double* re0, double* re1, double* re2, double* re3,
                                  double* im0, double* im1, double* im2, double* im3,
                                  const QuarticBatchWarmHintsDouble& hints,
                                  std::size_t idx,
                                  double err_gate, int max_iters) noexcept
{
  if (hints.valid[idx] == 0)
    return false;

  QuarticFactorHint<double> h;
  h.aq = hints.aq[idx];
  h.bq = hints.bq[idx];
  h.cq = hints.cq[idx];
  h.dq = hints.dq[idx];
  h.valid = true;

  std::complex<double> r[4];
  if (!try_solve_monic_warm<double, std::complex<double>>(a, b, c, d, r, h, err_gate, max_iters))
    return false;

  re0[idx] = r[0].real();
  im0[idx] = r[0].imag();
  re1[idx] = r[1].real();
  im1[idx] = r[1].imag();
  re2[idx] = r[2].real();
  im2[idx] = r[2].imag();
  re3[idx] = r[3].real();
  im3[idx] = r[3].imag();

  hints.aq[idx] = h.aq;
  hints.bq[idx] = h.bq;
  hints.cq[idx] = h.cq;
  hints.dq[idx] = h.dq;
  hints.valid[idx] = 1;
  return true;
}

#if defined(__AVX2__)

#if defined(__GNUC__) || defined(__clang__)
#define OQS_BATCH_WARM_NOINLINE __attribute__((noinline))
#elif defined(_MSC_VER)
#define OQS_BATCH_WARM_NOINLINE __declspec(noinline)
#else
#define OQS_BATCH_WARM_NOINLINE
#endif

OQS_BATCH_FORCEINLINE __m256d fma_prod_residual_pd(__m256d a, __m256d b, __m256d c) noexcept
{
#if defined(__FMA__)
  const __m256d p = _mm256_mul_pd(a, b);
  const __m256d eq = _mm256_cmp_pd(p, c, _CMP_EQ_OQ);
  return _mm256_andnot_pd(eq, _mm256_fmsub_pd(a, b, c));
#else
  return _mm256_sub_pd(_mm256_mul_pd(a, b), c);
#endif
}

OQS_BATCH_FORCEINLINE __m256d sum_of_products_sub_pd(__m256d a, __m256d b,
                                                     __m256d c, __m256d d,
                                                     __m256d s) noexcept
{
#if defined(__FMA__)
  const __m256d w = _mm256_mul_pd(c, d);
  const __m256d e = _mm256_fmsub_pd(c, d, w);
  const __m256d f = _mm256_fmadd_pd(a, b, w);
  return _mm256_add_pd(_mm256_sub_pd(f, s), e);
#else
  return _mm256_sub_pd(_mm256_add_pd(_mm256_mul_pd(a, b), _mm256_mul_pd(c, d)), s);
#endif
}

OQS_BATCH_FORCEINLINE __m256d fma_add_pair_sub_pd(__m256d a, __m256d b,
                                                  __m256d x, __m256d y,
                                                  __m256d s) noexcept
{
#if defined(__FMA__)
  return _mm256_fmadd_pd(a, b, _mm256_sub_pd(_mm256_add_pd(x, y), s));
#else
  return _mm256_sub_pd(_mm256_add_pd(_mm256_add_pd(x, _mm256_mul_pd(a, b)), y), s);
#endif
}

OQS_BATCH_FORCEINLINE __m256d inv_abs_from_abs_pd(__m256d ax, __m256d v_zero,
                                                  __m256d v_one, __m256d v_maxf) noexcept
{
  const __m256d nz = _mm256_cmp_pd(ax, v_zero, _CMP_NEQ_OQ);
  const __m256d denom = _mm256_blendv_pd(v_one, ax, nz);
  return _mm256_min_pd(_mm256_div_pd(v_one, denom), v_maxf);
}

OQS_BATCH_FORCEINLINE std::size_t popcount4(int mask) noexcept
{
  static constexpr std::uint8_t kPop4[16] = {
      0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4
  };
  return static_cast<std::size_t>(kPop4[mask & 0xF]);
}

// Vectorized 4-wide real quadratic factor extraction from solved roots.
// Handles Case 1 (4R with optimal resultant pairing, 2R+2C, 4C) and Case 2
// (2 complex conjugate pairs in (0,1) and (2,3)) in AVX2, delegating any
// non-adjacent ordering (e.g. Case 3 scalar fallback) to scalar extraction.
OQS_BATCH_WARM_NOINLINE inline void extract_hints_from_roots_batch(std::size_t n,
                                           const double* re0, const double* re1,
                                           const double* re2, const double* re3,
                                           const double* im0, const double* im1,
                                           const double* im2, const double* im3,
                                           double* aq_out, double* bq_out,
                                           double* cq_out, double* dq_out,
                                           std::uint8_t* valid_out) noexcept
{
  using oqs_batch_detail::abs_pd;
  using oqs_batch_detail::fmsub_pd;
  using oqs_batch_detail::neg_pd;

  const __m256d v_zero = _mm256_setzero_pd();
  const __m256d v_one = _mm256_set1_pd(1.0);
  const __m256d v_half = _mm256_set1_pd(0.5);
  const __m256d v_maxf = _mm256_set1_pd(std::numeric_limits<double>::max());
  const __m256d v_min_norm = _mm256_set1_pd(std::numeric_limits<double>::min());

  const std::size_t n_vec = n & ~std::size_t(3);
  for (std::size_t i = 0; i < n_vec; i += 4)
    {
      const __m256d r0 = _mm256_loadu_pd(re0 + i);
      const __m256d r1 = _mm256_loadu_pd(re1 + i);
      const __m256d r2 = _mm256_loadu_pd(re2 + i);
      const __m256d r3 = _mm256_loadu_pd(re3 + i);
      const __m256d i0 = _mm256_loadu_pd(im0 + i);
      const __m256d i1 = _mm256_loadu_pd(im1 + i);
      const __m256d i2 = _mm256_loadu_pd(im2 + i);
      const __m256d i3 = _mm256_loadu_pd(im3 + i);

      const __m256d fin_r = _mm256_and_pd(
          _mm256_and_pd(_mm256_cmp_pd(abs_pd(r0), v_maxf, _CMP_LE_OQ),
                        _mm256_cmp_pd(abs_pd(r1), v_maxf, _CMP_LE_OQ)),
          _mm256_and_pd(_mm256_cmp_pd(abs_pd(r2), v_maxf, _CMP_LE_OQ),
                        _mm256_cmp_pd(abs_pd(r3), v_maxf, _CMP_LE_OQ)));
      const __m256d fin_i = _mm256_and_pd(
          _mm256_and_pd(_mm256_cmp_pd(abs_pd(i0), v_maxf, _CMP_LE_OQ),
                        _mm256_cmp_pd(abs_pd(i1), v_maxf, _CMP_LE_OQ)),
          _mm256_and_pd(_mm256_cmp_pd(abs_pd(i2), v_maxf, _CMP_LE_OQ),
                        _mm256_cmp_pd(abs_pd(i3), v_maxf, _CMP_LE_OQ)));
      const __m256d m_fin = _mm256_and_pd(fin_r, fin_i);

      const __m256d z_i0 = _mm256_cmp_pd(i0, v_zero, _CMP_EQ_OQ);
      const __m256d z_i1 = _mm256_cmp_pd(i1, v_zero, _CMP_EQ_OQ);
      const __m256d z_i2 = _mm256_cmp_pd(i2, v_zero, _CMP_EQ_OQ);
      const __m256d z_i3 = _mm256_cmp_pd(i3, v_zero, _CMP_EQ_OQ);

      const __m256d m_01_real = _mm256_and_pd(z_i0, z_i1);
      const __m256d m_23_real = _mm256_and_pd(z_i2, z_i3);
      const __m256d m_all_real = _mm256_and_pd(m_01_real, m_23_real);

      const __m256d m_01_conj = _mm256_and_pd(
          _mm256_andnot_pd(z_i0, _mm256_cmp_pd(r0, r1, _CMP_EQ_OQ)),
          _mm256_cmp_pd(i0, neg_pd(i1), _CMP_EQ_OQ));
      const __m256d m_23_conj = _mm256_and_pd(
          _mm256_andnot_pd(z_i2, _mm256_cmp_pd(r2, r3, _CMP_EQ_OQ)),
          _mm256_cmp_pd(i2, neg_pd(i3), _CMP_EQ_OQ));

      const __m256d m_fast = _mm256_and_pd(
          m_fin,
          _mm256_and_pd(_mm256_or_pd(m_01_real, m_01_conj),
                        _mm256_or_pd(m_23_real, m_23_conj)));

      __m256d aq = neg_pd(_mm256_add_pd(r0, r1));
      __m256d bq = fmsub_pd(r0, r1, _mm256_mul_pd(i0, i1));
      __m256d cq = neg_pd(_mm256_add_pd(r2, r3));
      __m256d dq = fmsub_pd(r2, r3, _mm256_mul_pd(i2, i3));

      const __m256d m_4r = _mm256_and_pd(m_fast, m_all_real);
      if (_mm256_movemask_pd(m_4r) != 0)
        {
          // 5-comparator sorting network on r0..r3
          __m256d s0 = _mm256_min_pd(r0, r1);
          __m256d s1 = _mm256_max_pd(r0, r1);
          __m256d s2 = _mm256_min_pd(r2, r3);
          __m256d s3 = _mm256_max_pd(r2, r3);

          const __m256d t0 = _mm256_min_pd(s0, s2);
          const __m256d t2 = _mm256_max_pd(s0, s2);
          const __m256d t1 = _mm256_min_pd(s1, s3);
          const __m256d t3 = _mm256_max_pd(s1, s3);

          s0 = t0;
          s1 = _mm256_min_pd(t1, t2);
          s2 = _mm256_max_pd(t1, t2);
          s3 = t3;

          // Optimal resultant pairing matching oqs_warm_detail::extract_hint_from_roots.
          // Division-free fast path for normal root spans [1e-150, 1e150]:
          //   (h2 - h1) * hspan >= (h1 - h0) * (h3 - h2)
          const __m256d h0 = _mm256_mul_pd(s0, v_half);
          const __m256d h1 = _mm256_mul_pd(s1, v_half);
          const __m256d h2 = _mm256_mul_pd(s2, v_half);
          const __m256d h3 = _mm256_mul_pd(s3, v_half);
          const __m256d hspan = _mm256_sub_pd(h3, h0);
          const __m256d dh01 = _mm256_sub_pd(h1, h0);
          const __m256d dh12 = _mm256_sub_pd(h2, h1);
          const __m256d dh23 = _mm256_sub_pd(h3, h2);
          __m256d m_use_adj = _mm256_cmp_pd(
              _mm256_mul_pd(dh12, hspan), _mm256_mul_pd(dh01, dh23), _CMP_GE_OQ);

          const __m256d v_span_lo = _mm256_set1_pd(1e-150);
          const __m256d v_span_hi = _mm256_set1_pd(1e150);
          const __m256d m_span_normal = _mm256_and_pd(
              _mm256_cmp_pd(hspan, v_span_lo, _CMP_GE_OQ),
              _mm256_cmp_pd(hspan, v_span_hi, _CMP_LE_OQ));
          if (OQS_UNLIKELY(_mm256_movemask_pd(_mm256_andnot_pd(m_span_normal, m_4r)) != 0))
            {
              const __m256d m_hpos = _mm256_cmp_pd(hspan, v_min_norm, _CMP_GE_OQ);
              const __m256d inv_hspan = _mm256_div_pd(v_one, _mm256_blendv_pd(v_one, hspan, m_hpos));
              const __m256d g01 = _mm256_mul_pd(dh01, inv_hspan);
              const __m256d g12 = _mm256_mul_pd(dh12, inv_hspan);
              const __m256d g23 = _mm256_mul_pd(dh23, inv_hspan);
              const __m256d m_use_adj_ext = _mm256_or_pd(
                  _mm256_cmp_pd(hspan, v_min_norm, _CMP_LT_OQ),
                  _mm256_cmp_pd(g12, _mm256_mul_pd(g01, g23), _CMP_GE_OQ));
              m_use_adj = _mm256_blendv_pd(m_use_adj_ext, m_use_adj, m_span_normal);
            }

          const __m256d p1_b = _mm256_blendv_pd(s3, s1, m_use_adj);
          const __m256d p2_a = _mm256_blendv_pd(s1, s2, m_use_adj);
          const __m256d p2_b = _mm256_blendv_pd(s2, s3, m_use_adj);

          const __m256d aq_4r = neg_pd(_mm256_add_pd(s0, p1_b));
          const __m256d bq_4r = _mm256_mul_pd(s0, p1_b);
          const __m256d cq_4r = neg_pd(_mm256_add_pd(p2_a, p2_b));
          const __m256d dq_4r = _mm256_mul_pd(p2_a, p2_b);

          aq = _mm256_blendv_pd(aq, aq_4r, m_4r);
          bq = _mm256_blendv_pd(bq, bq_4r, m_4r);
          cq = _mm256_blendv_pd(cq, cq_4r, m_4r);
          dq = _mm256_blendv_pd(dq, dq_4r, m_4r);
        }

      const __m256d m_out_fin = _mm256_and_pd(
          _mm256_and_pd(_mm256_cmp_pd(abs_pd(aq), v_maxf, _CMP_LE_OQ),
                        _mm256_cmp_pd(abs_pd(bq), v_maxf, _CMP_LE_OQ)),
          _mm256_and_pd(_mm256_cmp_pd(abs_pd(cq), v_maxf, _CMP_LE_OQ),
                        _mm256_cmp_pd(abs_pd(dq), v_maxf, _CMP_LE_OQ)));
      const int fast_mask = _mm256_movemask_pd(m_fast);
      const int ok_mask = _mm256_movemask_pd(_mm256_and_pd(m_fast, m_out_fin));

      if (!OQS_UNLIKELY(ok_mask != 0xF))
        {
          _mm256_storeu_pd(aq_out + i, aq);
          _mm256_storeu_pd(bq_out + i, bq);
          _mm256_storeu_pd(cq_out + i, cq);
          _mm256_storeu_pd(dq_out + i, dq);
          const std::uint32_t ones = 0x01010101u;
          std::memcpy(valid_out + i, &ones, sizeof(ones));
        }
      else
        {
          double saq[4], sbq[4], scq[4], sdq[4];
          _mm256_storeu_pd(saq, aq);
          _mm256_storeu_pd(sbq, bq);
          _mm256_storeu_pd(scq, cq);
          _mm256_storeu_pd(sdq, dq);
          for (int k = 0; k < 4; ++k)
            {
              const std::size_t idx = i + static_cast<std::size_t>(k);
              if (ok_mask & (1 << k))
                {
                  aq_out[idx] = saq[k];
                  bq_out[idx] = sbq[k];
                  cq_out[idx] = scq[k];
                  dq_out[idx] = sdq[k];
                  valid_out[idx] = 1;
                }
              else if (fast_mask & (1 << k))
                {
                  valid_out[idx] = 0;
                }
              else
                {
                  extract_hint_lane_scalar(re0[idx], im0[idx], re1[idx], im1[idx],
                                           re2[idx], im2[idx], re3[idx], im3[idx],
                                           aq_out[idx], bq_out[idx], cq_out[idx], dq_out[idx],
                                           valid_out[idx]);
                }
            }
        }
    }

  for (std::size_t i = n_vec; i < n; ++i)
    {
      extract_hint_lane_scalar(re0[i], im0[i], re1[i], im1[i],
                               re2[i], im2[i], re3[i], im3[i],
                               aq_out[i], bq_out[i], cq_out[i], dq_out[i],
                               valid_out[i]);
    }
}

// Core 4-wide AVX2+FMA warm-start step for lanes [i .. i+3] (caller ensures v4 != 0).
// Returns 4-bit hit mask (bit k == 1 iff lane i+k converged and was written).
// Missed lanes leave re0..im3 and hints bit-for-bit untouched.
template <bool WriteHitMask>
OQS_BATCH_FORCEINLINE int warm_step_4_avx2(
    std::size_t i, std::uint32_t v4,
    const double* a_ptr, const double* b_ptr,
    const double* c_ptr, const double* d_ptr,
    double* re0, double* re1, double* re2, double* re3,
    double* im0, double* im1, double* im2, double* im3,
    double* h_aq, double* h_bq, double* h_cq, double* h_dq, std::uint8_t* h_valid,
    std::uint8_t* hit_mask,
    __m256d v_err_gate, int max_iters) noexcept
{
  using oqs_batch_detail::abs_pd;
  using oqs_batch_detail::fmadd_pd;
  using oqs_batch_detail::fmsub_pd;
  using oqs_batch_detail::fnmadd_pd;
  using oqs_batch_detail::neg_pd;
  using oqs_batch_detail::solve_quadratic_avx2;

  const double meps_s = std::numeric_limits<double>::epsilon();
  const __m256d v_zero = _mm256_setzero_pd();
  const __m256d v_one = _mm256_set1_pd(1.0);
  const __m256d v_maxf = _mm256_set1_pd(std::numeric_limits<double>::max());
  const __m256d v_accept_tol = _mm256_set1_pd(64.0 * meps_s);
#if defined(__FMA__)
  const __m256d v_stop_tol = _mm256_set1_pd(16.0 * meps_s);
#else
  const __m256d v_stop_tol = v_zero;
#endif

  // Convert 4 validity bytes into 4 x 64-bit AVX2 lane mask (non-zero -> all-1s).
  const __m128i vb4 = _mm_cvtsi32_si128(static_cast<int>(v4));
  const __m256i v64 = _mm256_cvtepu8_epi64(vb4);
  const __m256d m_valid = _mm256_castsi256_pd(_mm256_cmpgt_epi64(v64, _mm256_setzero_si256()));

  const __m256d va = _mm256_loadu_pd(a_ptr + i);
  const __m256d vb = _mm256_loadu_pd(b_ptr + i);
  const __m256d vc = _mm256_loadu_pd(c_ptr + i);
  const __m256d vd = _mm256_loadu_pd(d_ptr + i);

  __m256d x0 = _mm256_loadu_pd(h_aq + i);
  __m256d x1 = _mm256_loadu_pd(h_bq + i);
  __m256d x2 = _mm256_loadu_pd(h_cq + i);
  __m256d x3 = _mm256_loadu_pd(h_dq + i);

  const __m256d aa = abs_pd(va);
  const __m256d ab = abs_pd(vb);
  const __m256d ac = abs_pd(vc);
  const __m256d ad = abs_pd(vd);

  const __m256d fin_c = _mm256_and_pd(
      _mm256_and_pd(_mm256_cmp_pd(aa, v_maxf, _CMP_LE_OQ),
                    _mm256_cmp_pd(ab, v_maxf, _CMP_LE_OQ)),
      _mm256_and_pd(_mm256_cmp_pd(ac, v_maxf, _CMP_LE_OQ),
                    _mm256_cmp_pd(ad, v_maxf, _CMP_LE_OQ)));
  const __m256d fin_h = _mm256_and_pd(
      _mm256_and_pd(_mm256_cmp_pd(abs_pd(x0), v_maxf, _CMP_LE_OQ),
                    _mm256_cmp_pd(abs_pd(x1), v_maxf, _CMP_LE_OQ)),
      _mm256_and_pd(_mm256_cmp_pd(abs_pd(x2), v_maxf, _CMP_LE_OQ),
                    _mm256_cmp_pd(abs_pd(x3), v_maxf, _CMP_LE_OQ)));
  const __m256d m_finite = _mm256_and_pd(fin_c, fin_h);

  const __m256d inv_a = inv_abs_from_abs_pd(aa, v_zero, v_one, v_maxf);
  const __m256d inv_b = inv_abs_from_abs_pd(ab, v_zero, v_one, v_maxf);
  const __m256d inv_c = inv_abs_from_abs_pd(ac, v_zero, v_one, v_maxf);
  const __m256d inv_d = inv_abs_from_abs_pd(ad, v_zero, v_one, v_maxf);

  __m256d f0 = fma_prod_residual_pd(x1, x3, vd);
  __m256d f1 = sum_of_products_sub_pd(x1, x2, x0, x3, vc);
  __m256d f2 = fma_add_pair_sub_pd(x0, x2, x1, x3, vb);
  __m256d f3 = _mm256_sub_pd(_mm256_add_pd(x0, x2), va);

  __m256d errf = fmadd_pd(abs_pd(f3), inv_a,
                 fmadd_pd(abs_pd(f2), inv_b,
                 fmadd_pd(abs_pd(f1), inv_c,
                          _mm256_mul_pd(abs_pd(f0), inv_d))));

  const __m256d m_err0_ok = _mm256_and_pd(
      _mm256_cmp_pd(errf, v_maxf, _CMP_LE_OQ),
      _mm256_cmp_pd(errf, v_err_gate, _CMP_LE_OQ));
  const __m256d m_eligible = _mm256_and_pd(_mm256_and_pd(m_valid, m_finite), m_err0_ok);

  if (_mm256_movemask_pd(m_eligible) == 0)
    {
      if constexpr (WriteHitMask)
        {
          const std::uint32_t zeros = 0u;
          std::memcpy(hit_mask + i, &zeros, sizeof(zeros));
        }
      return 0;
    }

  __m256d errfmin = errf;
  __m256d xm0 = x0, xm1 = x1, xm2 = x2, xm3 = x3;

  __m256d active_nr = _mm256_and_pd(m_eligible, _mm256_cmp_pd(errf, v_zero, _CMP_GT_OQ));
  if (max_iters > 0 && _mm256_movemask_pd(active_nr) != 0)
    {
      for (int iter = 0; iter < max_iters; ++iter)
        {
          // Factored 4D Newton-Raphson (identical algebra to oqs_NRabcd / warm_refine_factors)
          const __m256d x02 = _mm256_sub_pd(x0, x2);
          const __m256d x31 = _mm256_sub_pd(x3, x1);
          const __m256d j02 = fmsub_pd(x1, x2, _mm256_mul_pd(x0, x3));
          const __m256d det = fmsub_pd(x31, x31, _mm256_mul_pd(x02, j02));

          const __m256d det_fin = _mm256_and_pd(
              _mm256_cmp_pd(det, v_zero, _CMP_NEQ_OQ),
              _mm256_cmp_pd(abs_pd(det), v_maxf, _CMP_LE_OQ));
          const __m256d inv_det = _mm256_div_pd(v_one, _mm256_blendv_pd(v_one, det, det_fin));
          const __m256d det_ok = _mm256_and_pd(
              det_fin, _mm256_cmp_pd(abs_pd(inv_det), v_maxf, _CMP_LE_OQ));

          active_nr = _mm256_and_pd(active_nr, det_ok);
          if (_mm256_movemask_pd(active_nr) == 0)
            break;

          const __m256d j03 = neg_pd(fmadd_pd(x1, x31, _mm256_mul_pd(x0, j02)));
          const __m256d j10 = fmadd_pd(x0, x02, x31);
          const __m256d j23 = fmadd_pd(j02, x2, _mm256_mul_pd(x31, x3));
          const __m256d j30 = fnmadd_pd(x2, x02, neg_pd(x31));

          const __m256d t = fmadd_pd(j02, f2, fmadd_pd(x02, f0, _mm256_mul_pd(x31, f1)));
          const __m256d s = fmadd_pd(j02, f3, fmadd_pd(x02, f1, _mm256_mul_pd(x31, f2)));

          const __m256d dx0 = fmadd_pd(j03, f3, t);
          const __m256d dx1 = fnmadd_pd(x1, s, _mm256_mul_pd(j10, f0));
          const __m256d dx2 = fmsub_pd(j23, f3, t);
          const __m256d dx3 = fmadd_pd(x3, s, _mm256_mul_pd(j30, f0));

          x0 = fnmadd_pd(dx0, inv_det, x0);
          x1 = fnmadd_pd(dx1, inv_det, x1);
          x2 = fnmadd_pd(dx2, inv_det, x2);
          x3 = fnmadd_pd(dx3, inv_det, x3);

          f0 = fma_prod_residual_pd(x1, x3, vd);
          f1 = sum_of_products_sub_pd(x1, x2, x0, x3, vc);
          f2 = fma_add_pair_sub_pd(x0, x2, x1, x3, vb);
          f3 = _mm256_sub_pd(_mm256_add_pd(x0, x2), va);

          const __m256d errfold = errf;
          errf = fmadd_pd(abs_pd(f3), inv_a,
                 fmadd_pd(abs_pd(f2), inv_b,
                 fmadd_pd(abs_pd(f1), inv_c,
                          _mm256_mul_pd(abs_pd(f0), inv_d))));

          const __m256d step_ok = _mm256_and_pd(
              active_nr, _mm256_cmp_pd(errf, v_maxf, _CMP_LE_OQ));
          const __m256d better = _mm256_and_pd(
              step_ok, _mm256_cmp_pd(errf, errfmin, _CMP_LT_OQ));

          errfmin = _mm256_blendv_pd(errfmin, errf, better);
          xm0 = _mm256_blendv_pd(xm0, x0, better);
          xm1 = _mm256_blendv_pd(xm1, x1, better);
          xm2 = _mm256_blendv_pd(xm2, x2, better);
          xm3 = _mm256_blendv_pd(xm3, x3, better);

          const __m256d improving = _mm256_and_pd(
              step_ok,
              _mm256_and_pd(
                  _mm256_cmp_pd(errf, v_zero, _CMP_GT_OQ),
                  _mm256_cmp_pd(errf, errfold, _CMP_LT_OQ)));
          const __m256d above_stop = _mm256_and_pd(
              improving, _mm256_cmp_pd(errf, v_stop_tol, _CMP_GT_OQ));
          if (_mm256_movemask_pd(above_stop) == 0)
            {
              // All active lanes reached errf <= 16*meps (or stalled/exact 0).
              // Only continue polishing lanes with a near-double-root quadratic factor
              // where 1 ULP of factor error would yield sqrt(ULP) ~ 1.5e-8 root error.
              if (_mm256_movemask_pd(improving) == 0)
                break;
              const __m256d v_four = _mm256_set1_pd(4.0);
              const __m256d v_dbl_tol = _mm256_set1_pd(1e-6);
              const __m256d v_wide = _mm256_set1_pd(1e4);
              const __m256d ax1 = abs_pd(x1);
              const __m256d ax3 = abs_pd(x3);
              const __m256d d01 = abs_pd(fmsub_pd(x0, x0, _mm256_mul_pd(v_four, x1)));
              const __m256d s01 = fmadd_pd(x0, x0, _mm256_mul_pd(v_four, ax1));
              const __m256d d23 = abs_pd(fmsub_pd(x2, x2, _mm256_mul_pd(v_four, x3)));
              const __m256d s23 = fmadd_pd(x2, x2, _mm256_mul_pd(v_four, ax3));
              const __m256d near_dbl = _mm256_or_pd(
                  _mm256_cmp_pd(d01, _mm256_mul_pd(v_dbl_tol, s01), _CMP_LE_OQ),
                  _mm256_cmp_pd(d23, _mm256_mul_pd(v_dbl_tol, s23), _CMP_LE_OQ));
              const __m256d wide_sep = _mm256_or_pd(
                  _mm256_cmp_pd(ax1, _mm256_mul_pd(v_wide, ax3), _CMP_GT_OQ),
                  _mm256_cmp_pd(ax3, _mm256_mul_pd(v_wide, ax1), _CMP_GT_OQ));
              active_nr = _mm256_and_pd(improving, _mm256_or_pd(near_dbl, wide_sep));
              if (_mm256_movemask_pd(active_nr) == 0)
                break;
            }
          else
            {
              active_nr = improving;
            }
        }
    }

  __m256d m_accepted = _mm256_and_pd(
      m_eligible, _mm256_cmp_pd(errfmin, v_accept_tol, _CMP_LE_OQ));

  // Secondary backward-stability acceptance for benign additive cancellation
  // (matches warm_refine_factors when |b| or |c| is tiny relative to factor terms).
  const __m256d m_unacc = _mm256_andnot_pd(m_accepted, m_eligible);
  if (OQS_UNLIKELY(_mm256_movemask_pd(m_unacc) != 0))
    {
      const __m256d bf0 = abs_pd(fma_prod_residual_pd(xm1, xm3, vd));
      const __m256d bf1 = abs_pd(sum_of_products_sub_pd(xm1, xm2, xm0, xm3, vc));
      const __m256d bf2 = abs_pd(fma_add_pair_sub_pd(xm0, xm2, xm1, xm3, vb));
      const __m256d bf3 = abs_pd(_mm256_sub_pd(_mm256_add_pd(xm0, xm2), va));

      const __m256d s0 = _mm256_add_pd(ad, abs_pd(_mm256_mul_pd(xm1, xm3)));
      const __m256d s1 = _mm256_add_pd(
          ac, _mm256_add_pd(abs_pd(_mm256_mul_pd(xm1, xm2)), abs_pd(_mm256_mul_pd(xm0, xm3))));
      const __m256d s2 = _mm256_add_pd(
          _mm256_add_pd(ab, abs_pd(xm1)),
          _mm256_add_pd(abs_pd(_mm256_mul_pd(xm0, xm2)), abs_pd(xm3)));
      const __m256d s3 = _mm256_add_pd(aa, _mm256_add_pd(abs_pd(xm0), abs_pd(xm2)));

      const __m256d v_scale_tol = _mm256_set1_pd(16.0 * meps_s);
      const __m256d m_sec = _mm256_and_pd(
          _mm256_and_pd(_mm256_cmp_pd(bf0, _mm256_mul_pd(v_scale_tol, s0), _CMP_LE_OQ),
                        _mm256_cmp_pd(bf1, _mm256_mul_pd(v_scale_tol, s1), _CMP_LE_OQ)),
          _mm256_and_pd(_mm256_cmp_pd(bf2, _mm256_mul_pd(v_scale_tol, s2), _CMP_LE_OQ),
                        _mm256_cmp_pd(bf3, _mm256_mul_pd(v_scale_tol, s3), _CMP_LE_OQ)));
      m_accepted = _mm256_or_pd(m_accepted, _mm256_and_pd(m_unacc, m_sec));
    }

  const int hit_bits = _mm256_movemask_pd(m_accepted);
  if (hit_bits == 0)
    {
      if constexpr (WriteHitMask)
        {
          const std::uint32_t zeros = 0u;
          std::memcpy(hit_mask + i, &zeros, sizeof(zeros));
        }
      return 0;
    }

  // 4-wide AVX2 cancellation-free quadratic solves for (xm0, xm1) and (xm2, xm3)
  __m256d out_re0, out_im0, out_re1, out_im1;
  __m256d out_re2, out_im2, out_re3, out_im3;
  solve_quadratic_avx2(xm0, xm1, out_re0, out_im0, out_re1, out_im1);
  solve_quadratic_avx2(xm2, xm3, out_re2, out_im2, out_re3, out_im3);

  // Overflow/underflow scale guard matching oqs_warm_detail::solve_quadratic_safe
  const __m256d v_maxf2 = _mm256_set1_pd(oqs_warm_detail::quad_maxf2<double>());
  const __m256d v_minf2 = _mm256_set1_pd(oqs_warm_detail::quad_minf2<double>());
  const __m256d m01 = _mm256_max_pd(abs_pd(xm0), abs_pd(xm1));
  const __m256d m23 = _mm256_max_pd(abs_pd(xm2), abs_pd(xm3));
  const __m256d m_big = _mm256_cmp_pd(_mm256_max_pd(m01, m23), v_maxf2, _CMP_GT_OQ);
  const __m256d m_tiny01 = _mm256_and_pd(
      _mm256_cmp_pd(m01, v_minf2, _CMP_LT_OQ), _mm256_cmp_pd(m01, v_zero, _CMP_GT_OQ));
  const __m256d m_tiny23 = _mm256_and_pd(
      _mm256_cmp_pd(m23, v_minf2, _CMP_LT_OQ), _mm256_cmp_pd(m23, v_zero, _CMP_GT_OQ));
  const int scale_bits = _mm256_movemask_pd(
      _mm256_and_pd(m_accepted, _mm256_or_pd(m_big, _mm256_or_pd(m_tiny01, m_tiny23))));

  if (!OQS_UNLIKELY(hit_bits != 0xF))
    {
      _mm256_storeu_pd(re0 + i, out_re0);
      _mm256_storeu_pd(re1 + i, out_re1);
      _mm256_storeu_pd(re2 + i, out_re2);
      _mm256_storeu_pd(re3 + i, out_re3);
      _mm256_storeu_pd(im0 + i, out_im0);
      _mm256_storeu_pd(im1 + i, out_im1);
      _mm256_storeu_pd(im2 + i, out_im2);
      _mm256_storeu_pd(im3 + i, out_im3);

      _mm256_storeu_pd(h_aq + i, xm0);
      _mm256_storeu_pd(h_bq + i, xm1);
      _mm256_storeu_pd(h_cq + i, xm2);
      _mm256_storeu_pd(h_dq + i, xm3);
      const std::uint32_t ones = 0x01010101u;
      if (OQS_UNLIKELY(v4 != ones))
        std::memcpy(h_valid + i, &ones, sizeof(ones));
      if constexpr (WriteHitMask)
        {
          std::memcpy(hit_mask + i, &ones, sizeof(ones));
        }

      if (OQS_UNLIKELY(scale_bits != 0))
        {
          for (int k = 0; k < 4; ++k)
            {
              if (scale_bits & (1 << k))
                {
                  const std::size_t idx = i + static_cast<std::size_t>(k);
                  std::complex<double> r[4];
                  oqs_warm_detail::solve_quadratic_safe(h_aq[idx], h_bq[idx], &r[0]);
                  oqs_warm_detail::solve_quadratic_safe(h_cq[idx], h_dq[idx], &r[2]);
                  re0[idx] = r[0].real();
                  im0[idx] = r[0].imag();
                  re1[idx] = r[1].real();
                  im1[idx] = r[1].imag();
                  re2[idx] = r[2].real();
                  im2[idx] = r[2].imag();
                  re3[idx] = r[3].real();
                  im3[idx] = r[3].imag();
                }
            }
        }
      return 0xF;
    }

  // Partial hit (1..3 lanes): write ONLY converged lanes; leave missed lanes untouched!
  double tre0[4], tre1[4], tre2[4], tre3[4];
  double tim0[4], tim1[4], tim2[4], tim3[4];
  double tx0[4], tx1[4], tx2[4], tx3[4];
  _mm256_storeu_pd(tre0, out_re0);
  _mm256_storeu_pd(tre1, out_re1);
  _mm256_storeu_pd(tre2, out_re2);
  _mm256_storeu_pd(tre3, out_re3);
  _mm256_storeu_pd(tim0, out_im0);
  _mm256_storeu_pd(tim1, out_im1);
  _mm256_storeu_pd(tim2, out_im2);
  _mm256_storeu_pd(tim3, out_im3);
  _mm256_storeu_pd(tx0, xm0);
  _mm256_storeu_pd(tx1, xm1);
  _mm256_storeu_pd(tx2, xm2);
  _mm256_storeu_pd(tx3, xm3);

  for (int k = 0; k < 4; ++k)
    {
      const std::size_t idx = i + static_cast<std::size_t>(k);
      if (hit_bits & (1 << k))
        {
          if (OQS_UNLIKELY(scale_bits & (1 << k)))
            {
              std::complex<double> r[4];
              oqs_warm_detail::solve_quadratic_safe(tx0[k], tx1[k], &r[0]);
              oqs_warm_detail::solve_quadratic_safe(tx2[k], tx3[k], &r[2]);
              re0[idx] = r[0].real();
              im0[idx] = r[0].imag();
              re1[idx] = r[1].real();
              im1[idx] = r[1].imag();
              re2[idx] = r[2].real();
              im2[idx] = r[2].imag();
              re3[idx] = r[3].real();
              im3[idx] = r[3].imag();
            }
          else
            {
              re0[idx] = tre0[k];
              im0[idx] = tim0[k];
              re1[idx] = tre1[k];
              im1[idx] = tim1[k];
              re2[idx] = tre2[k];
              im2[idx] = tim2[k];
              re3[idx] = tre3[k];
              im3[idx] = tim3[k];
            }
          h_aq[idx] = tx0[k];
          h_bq[idx] = tx1[k];
          h_cq[idx] = tx2[k];
          h_dq[idx] = tx3[k];
          h_valid[idx] = 1;
          if constexpr (WriteHitMask)
            hit_mask[idx] = 1;
        }
      else
        {
          if constexpr (WriteHitMask)
            hit_mask[idx] = 0;
        }
    }
  return hit_bits;
}

template <bool WriteHitMask>
OQS_BATCH_WARM_NOINLINE inline std::size_t try_solve_batch_warm_avx2(
    std::size_t N,
    const double* a, const double* b, const double* c, const double* d,
    double* re0, double* re1, double* re2, double* re3,
    double* im0, double* im1, double* im2, double* im3,
    double* h_aq, double* h_bq, double* h_cq, double* h_dq, std::uint8_t* h_valid,
    std::uint8_t* hit_mask,
    double err_gate, int max_iters) noexcept
{
  const __m256d v_err_gate = _mm256_set1_pd(err_gate);
  const std::size_t n_vec = N & ~std::size_t(3);
  std::size_t total_hits = 0;

  for (std::size_t i = 0; i < n_vec; i += 4)
    {
      std::uint32_t v4 = 0;
      std::memcpy(&v4, h_valid + i, sizeof(v4));
      if (v4 == 0)
        {
          if constexpr (WriteHitMask)
            {
              const std::uint32_t zeros = 0u;
              std::memcpy(hit_mask + i, &zeros, sizeof(zeros));
            }
          continue;
        }
      const int hit_bits = warm_step_4_avx2<WriteHitMask>(
          i, v4, a, b, c, d,
          re0, re1, re2, re3, im0, im1, im2, im3,
          h_aq, h_bq, h_cq, h_dq, h_valid,
          hit_mask, v_err_gate, max_iters);
      total_hits += popcount4(hit_bits);
    }

  const QuarticBatchWarmHintsDouble tail_hints{h_aq, h_bq, h_cq, h_dq, h_valid};
  for (std::size_t i = n_vec; i < N; ++i)
    {
      const bool hit = try_solve_lane_scalar(
          a[i], b[i], c[i], d[i],
          re0, re1, re2, re3, im0, im1, im2, im3,
          tail_hints, i, err_gate, max_iters);
      if constexpr (WriteHitMask)
        hit_mask[i] = hit ? 1 : 0;
      if (hit)
        ++total_hits;
    }

  return total_hits;
}

OQS_BATCH_WARM_NOINLINE inline std::size_t solve_batch_warm_avx2(
    std::size_t N,
    const double* a, const double* b, const double* c, const double* d,
    double* re0, double* re1, double* re2, double* re3,
    double* im0, double* im1, double* im2, double* im3,
    double* h_aq, double* h_bq, double* h_cq, double* h_dq, std::uint8_t* h_valid,
    double err_gate, int max_iters) noexcept
{
  constexpr std::size_t kMissTile = 64;
  constexpr std::size_t kColdChunk = 256;

  std::size_t miss_idx[kMissTile];
  double ma[kMissTile], mb[kMissTile], mc[kMissTile], md[kMissTile];
  double mre0[kMissTile], mre1[kMissTile], mre2[kMissTile], mre3[kMissTile];
  double mim0[kMissTile], mim1[kMissTile], mim2[kMissTile], mim3[kMissTile];
  double maq[kMissTile], mbq[kMissTile], mcq[kMissTile], mdq[kMissTile];
  std::uint8_t mvalid[kMissTile];
  std::size_t miss_cnt = 0;

  auto flush_misses = [&]() noexcept {
    if (miss_cnt == 0)
      return;
    solve_batch_double(miss_cnt, ma, mb, mc, md,
                       mre0, mre1, mre2, mre3,
                       mim0, mim1, mim2, mim3);
    extract_hints_from_roots_batch(miss_cnt,
                                   mre0, mre1, mre2, mre3,
                                   mim0, mim1, mim2, mim3,
                                   maq, mbq, mcq, mdq, mvalid);
    for (std::size_t j = 0; j < miss_cnt; ++j)
      {
        const std::size_t idx = miss_idx[j];
        re0[idx] = mre0[j];
        im0[idx] = mim0[j];
        re1[idx] = mre1[j];
        im1[idx] = mim1[j];
        re2[idx] = mre2[j];
        im2[idx] = mim2[j];
        re3[idx] = mre3[j];
        im3[idx] = mim3[j];
        h_valid[idx] = mvalid[j];
        if (mvalid[j] != 0)
          {
            h_aq[idx] = maq[j];
            h_bq[idx] = mbq[j];
            h_cq[idx] = mcq[j];
            h_dq[idx] = mdq[j];
          }
      }
    miss_cnt = 0;
  };

  auto push_miss = [&](std::size_t idx) noexcept {
    miss_idx[miss_cnt] = idx;
    ma[miss_cnt] = a[idx];
    mb[miss_cnt] = b[idx];
    mc[miss_cnt] = c[idx];
    md[miss_cnt] = d[idx];
    ++miss_cnt;
    if (miss_cnt == kMissTile)
      flush_misses();
  };

  const __m256d v_err_gate = _mm256_set1_pd(err_gate);
  const std::size_t n_vec = N & ~std::size_t(3);
  std::size_t total_hits = 0;

  for (std::size_t i = 0; i < n_vec;)
    {
      std::uint32_t v4 = 0;
      std::memcpy(&v4, h_valid + i, sizeof(v4));
      if (v4 == 0)
        {
          // Fast zero-copy path for contiguous cold runs (L1-resident chunks)
          std::size_t run_end = i + 4;
          const std::size_t limit = (n_vec - i < kColdChunk) ? n_vec : (i + kColdChunk);
          while (run_end < limit)
            {
              std::uint32_t vn = 0;
              std::memcpy(&vn, h_valid + run_end, sizeof(vn));
              if (vn != 0)
                break;
              run_end += 4;
            }
          const std::size_t run_len = run_end - i;
          solve_batch_double(run_len,
                             a + i, b + i, c + i, d + i,
                             re0 + i, re1 + i, re2 + i, re3 + i,
                             im0 + i, im1 + i, im2 + i, im3 + i);
          extract_hints_from_roots_batch(run_len,
                                         re0 + i, re1 + i, re2 + i, re3 + i,
                                         im0 + i, im1 + i, im2 + i, im3 + i,
                                         h_aq + i, h_bq + i,
                                         h_cq + i, h_dq + i,
                                         h_valid + i);
          i = run_end;
          continue;
        }

      const int hit_bits = warm_step_4_avx2<false>(
          i, v4, a, b, c, d,
          re0, re1, re2, re3, im0, im1, im2, im3,
          h_aq, h_bq, h_cq, h_dq, h_valid,
          nullptr, v_err_gate, max_iters);

      if (!OQS_UNLIKELY(hit_bits != 0xF))
        {
          total_hits += 4;
        }
      else
        {
          total_hits += popcount4(hit_bits);
          for (int k = 0; k < 4; ++k)
            {
              if ((hit_bits & (1 << k)) == 0)
                push_miss(i + static_cast<std::size_t>(k));
            }
        }
      i += 4;
    }

  const QuarticBatchWarmHintsDouble tail_hints{h_aq, h_bq, h_cq, h_dq, h_valid};
  for (std::size_t i = n_vec; i < N; ++i)
    {
      if (try_solve_lane_scalar(a[i], b[i], c[i], d[i],
                                re0, re1, re2, re3, im0, im1, im2, im3,
                                tail_hints, i, err_gate, max_iters))
        {
          ++total_hits;
        }
      else
        {
          push_miss(i);
        }
    }

  flush_misses();
  return total_hits;
}

#endif // defined(__AVX2__)

} // namespace oqs_batch_warm_detail

// ============================================================================
// Public Warm-Start Batch APIs
// ============================================================================

OQS_ALWAYS_INLINE std::size_t try_solve_batch_warm_double(
    std::size_t N,
    const double* a, const double* b, const double* c, const double* d,
    double* re0, double* re1, double* re2, double* re3,
    double* im0, double* im1, double* im2, double* im3,
    const QuarticBatchWarmHintsDouble& hints,
    std::uint8_t* hit_mask,
    double err_gate = 0.25,
    int max_iters = 5) noexcept
{
  if (N == 0)
    return 0;

  if (!oqs_batch_warm_detail::hints_have_storage(hints))
    {
      if (hit_mask != nullptr)
        std::memset(hit_mask, 0, N);
      return 0;
    }

#if defined(__AVX2__)
  if (hit_mask != nullptr)
    {
      return oqs_batch_warm_detail::try_solve_batch_warm_avx2<true>(
          N, a, b, c, d, re0, re1, re2, re3, im0, im1, im2, im3,
          hints.aq, hints.bq, hints.cq, hints.dq, hints.valid,
          hit_mask, err_gate, max_iters);
    }
  return oqs_batch_warm_detail::try_solve_batch_warm_avx2<false>(
      N, a, b, c, d, re0, re1, re2, re3, im0, im1, im2, im3,
      hints.aq, hints.bq, hints.cq, hints.dq, hints.valid,
      nullptr, err_gate, max_iters);
#else
  std::size_t total_hits = 0;
  for (std::size_t i = 0; i < N; ++i)
    {
      const bool hit = oqs_batch_warm_detail::try_solve_lane_scalar(
          a[i], b[i], c[i], d[i],
          re0, re1, re2, re3, im0, im1, im2, im3,
          hints, i, err_gate, max_iters);
      if (hit_mask != nullptr)
        hit_mask[i] = hit ? 1 : 0;
      if (hit)
        ++total_hits;
    }
  return total_hits;
#endif
}

OQS_ALWAYS_INLINE std::size_t try_solve_batch_warm_double(
    std::size_t N,
    const double* a, const double* b, const double* c, const double* d,
    double* const re[4], double* const im[4],
    const QuarticBatchWarmHintsDouble& hints,
    std::uint8_t* hit_mask,
    double err_gate = 0.25,
    int max_iters = 5) noexcept
{
  return try_solve_batch_warm_double(
      N, a, b, c, d,
      re[0], re[1], re[2], re[3],
      im[0], im[1], im[2], im[3],
      hints, hit_mask, err_gate, max_iters);
}

OQS_ALWAYS_INLINE std::size_t solve_batch_warm_double(
    std::size_t N,
    const double* a, const double* b, const double* c, const double* d,
    double* re0, double* re1, double* re2, double* re3,
    double* im0, double* im1, double* im2, double* im3,
    const QuarticBatchWarmHintsDouble& hints,
    double err_gate = 0.25,
    int max_iters = 5) noexcept
{
  if (N == 0)
    return 0;

  if (!oqs_batch_warm_detail::hints_have_storage(hints))
    {
      solve_batch_double(N, a, b, c, d, re0, re1, re2, re3, im0, im1, im2, im3);
      return 0;
    }

#if defined(__AVX2__)
  return oqs_batch_warm_detail::solve_batch_warm_avx2(
      N, a, b, c, d, re0, re1, re2, re3, im0, im1, im2, im3,
      hints.aq, hints.bq, hints.cq, hints.dq, hints.valid,
      err_gate, max_iters);
#else
  std::size_t total_hits = 0;
  for (std::size_t i = 0; i < N; ++i)
    {
      QuarticFactorHint<double> h;
      if (hints.valid[i] != 0)
        {
          h.aq = hints.aq[i];
          h.bq = hints.bq[i];
          h.cq = hints.cq[i];
          h.dq = hints.dq[i];
          h.valid = true;
        }
      std::complex<double> r[4];
      const bool hit = solve_monic_warm<double, std::complex<double>>(
          a[i], b[i], c[i], d[i], r, h, err_gate, max_iters);
      if (hit)
        ++total_hits;
      re0[i] = r[0].real();
      im0[i] = r[0].imag();
      re1[i] = r[1].real();
      im1[i] = r[1].imag();
      re2[i] = r[2].real();
      im2[i] = r[2].imag();
      re3[i] = r[3].real();
      im3[i] = r[3].imag();
      hints.valid[i] = h.valid ? 1 : 0;
      if (h.valid)
        {
          hints.aq[i] = h.aq;
          hints.bq[i] = h.bq;
          hints.cq[i] = h.cq;
          hints.dq[i] = h.dq;
        }
    }
  return total_hits;
#endif
}

OQS_ALWAYS_INLINE std::size_t solve_batch_warm_double(
    std::size_t N,
    const double* a, const double* b, const double* c, const double* d,
    double* const re[4], double* const im[4],
    const QuarticBatchWarmHintsDouble& hints,
    double err_gate = 0.25,
    int max_iters = 5) noexcept
{
  return solve_batch_warm_double(
      N, a, b, c, d,
      re[0], re[1], re[2], re[3],
      im[0], im[1], im[2], im[3],
      hints, err_gate, max_iters);
}

#endif // QUARTIC_BATCH_WARM_HPP
