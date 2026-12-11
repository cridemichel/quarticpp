// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-quarticpp-Commercial
// Copyright (c) 2026 Cristiano De Michele
// See LICENSE (GPL-3.0) and LICENSE-COMMERCIAL.md for commercial licensing.

#ifndef QUARTIC_WARM_HPP
#define QUARTIC_WARM_HPP

// ============================================================================
// quartic_warm.hpp — Caller-Owned Scalar Continuation / Warm-Start Quartic API
// ============================================================================
//
// Provides a stateless, thread-safe, order-independent warm-start interface
// (O7) for **scalar continuation loops** (N = 1 per step), such as:
//   - adaptive ODE / DAE integrators,
//   - serial event-driven molecular dynamics (EDMD),
//   - robotics inverse kinematics and trajectory tracking,
//   - multiprecision continuation (float / double / long double / MPFR).
//
// All warm-start state lives exclusively in the caller-owned
// `QuarticFactorHint<ntype>` struct storing the unscaled monic real quadratic
// factors:
//     x^4 + a*x^3 + b*x^2 + c*x + d = (x^2 + aq*x + bq)(x^2 + cq*x + dq).
//
// Note on vectorization / hybrid batching:
//   The exact same caller-owned quadratic factor-hint concept generalizes
//   naturally to a vectorized warm-start batch (SoA hint arrays aq[i], bq[i],
//   cq[i], dq[i], valid[i]) if needed in the future. The non-fallback
//   `try_solve_monic_warm` primitive also directly supports hybrid O7 + O8
//   pipelines: run `try_solve_monic_warm` over a sequence, collect warm misses,
//   and dispatch the compacted misses to `solve_batch_double` (`quartic_batch.hpp`).
// ============================================================================

#include "./quartic.hpp"

#include <cmath>
#include <complex>
#include <limits>
#include <type_traits>

template <class ntype>
struct QuarticFactorHint {
  ntype aq = ntype(0), bq = ntype(0), cq = ntype(0), dq = ntype(0);
  bool valid = false;
};

namespace oqs_warm_detail {

template <class ntype>
OQS_ALWAYS_INLINE bool is_finite(const ntype& x)
{
  if constexpr (std::is_floating_point_v<ntype>)
    {
      return std::abs(x) <= std::numeric_limits<ntype>::max();
    }
  else
    {
      using std::isinf;
      using std::isnan;
      return !(isnan(x) || isinf(x));
    }
}

template <class ntype>
OQS_ALWAYS_INLINE bool all_finite_4(const ntype& a, const ntype& b,
                                    const ntype& c, const ntype& d)
{
  if constexpr (std::is_floating_point_v<ntype>)
    {
      const ntype z = ntype(0);
      return ((a * z + b * z) + (c * z + d * z)) == z;
    }
  else
    {
      return is_finite(a) && is_finite(b) && is_finite(c) && is_finite(d);
    }
}

template <class ntype>
OQS_ALWAYS_INLINE ntype abs_val(const ntype& x)
{
  using std::abs;
  return abs(x);
}

template <class ntype>
OQS_ALWAYS_INLINE ntype sqrt_val(const ntype& x)
{
  using std::sqrt;
  return sqrt(x);
}

template <class ntype>
OQS_ALWAYS_INLINE ntype pos_inf()
{
  if constexpr (std::numeric_limits<ntype>::has_infinity)
    return std::numeric_limits<ntype>::infinity();
  else
    return std::numeric_limits<ntype>::max();
}

template <class ntype>
OQS_ALWAYS_INLINE ntype inv_abs(const ntype& x)
{
  if constexpr (std::is_floating_point_v<ntype>)
    {
      const ntype ax = std::abs(x);
      const ntype denom = (ax == ntype(0)) ? ntype(1) : ax;
      const ntype inv = ntype(1) / denom;
      const ntype maxf = std::numeric_limits<ntype>::max();
      return (inv > maxf) ? maxf : inv;
    }
  else
    {
      using std::isinf;
      const ntype ax = abs_val(x);
      if (ax == ntype(0))
        return ntype(1);
      const ntype inv = ntype(1) / ax;
      return isinf(inv) ? std::numeric_limits<ntype>::max() : inv;
    }
}

template <class ntype>
OQS_ALWAYS_INLINE ntype quad_maxf2()
{
  if constexpr (std::is_same_v<ntype, float>)
    return 1.8446744e18f;
  else if constexpr (std::is_same_v<ntype, double>)
    return 1.3407807929942596e153;
  else if constexpr (std::is_same_v<ntype, long double>)
    return (std::numeric_limits<long double>::max_exponent > 1024)
               ? 1.0e2460L
               : 1.3407807929942596e153L;
  else
    return sqrt_val(std::numeric_limits<ntype>::max()) / ntype(10.0);
}

template <class ntype>
OQS_ALWAYS_INLINE ntype quad_minf2()
{
  if constexpr (std::is_same_v<ntype, float>)
    return 1.0842022e-18f;
  else if constexpr (std::is_same_v<ntype, double>)
    return 1.4916681462400413e-153;
  else if constexpr (std::is_same_v<ntype, long double>)
    return (std::numeric_limits<long double>::max_exponent > 1024)
               ? 1.0e-2460L
               : 1.4916681462400413e-153L;
  else
    {
      const ntype minf = std::numeric_limits<ntype>::min();
      return (minf > ntype(0.0)) ? (sqrt_val(minf) * ntype(10.0)) : ntype(0.0);
    }
}

template <class ntype, class cmplx>
OQS_COLD void solve_quadratic_scaled(const ntype& a, const ntype& b,
                                     const ntype& aa, const ntype& ab,
                                     cmplx roots[2])
{
  const ntype sb = sqrt_val(ab);
  const ntype s = (aa > sb) ? aa : sb;
  const ntype as = a / s;
  const ntype bs = (b / s) / s;
  const ntype diskr = oqs_detail::fma_sub(as, as, ntype(4.0) * bs);
  if (diskr >= ntype(0.0))
    {
      const ntype div = (as >= ntype(0.0)) ? (-as - sqrt_val(diskr)) : (-as + sqrt_val(diskr));
      const ntype zmax = (div * ntype(0.5)) * s;
      const ntype zmin = (zmax == ntype(0.0)) ? ntype(0.0) : (b / zmax);
      roots[0] = cmplx(zmax, ntype(0.0));
      roots[1] = cmplx(zmin, ntype(0.0));
    }
  else
    {
      const ntype sqrtd = sqrt_val(-diskr);
      const ntype re = (-as * ntype(0.5)) * s;
      const ntype im = (sqrtd * ntype(0.5)) * s;
      roots[0] = cmplx(re, im);
      roots[1] = cmplx(re, -im);
    }
}

template <class ntype, class cmplx>
OQS_ALWAYS_INLINE void solve_quadratic_safe(const ntype& a, const ntype& b, cmplx roots[2])
{
  const ntype maxf2 = quad_maxf2<ntype>();
  const ntype minf2 = quad_minf2<ntype>();
  const ntype aa = abs_val(a);
  const ntype ab = abs_val(b);
  if (OQS_UNLIKELY(aa > maxf2 || ab > maxf2 ||
                   (aa < minf2 && ab < minf2 && (aa != ntype(0.0) || ab != ntype(0.0)))))
    {
      solve_quadratic_scaled(a, b, aa, ab, roots);
      return;
    }
  const ntype diskr = oqs_detail::fma_sub(a, a, ntype(4.0) * b);
  if (diskr >= ntype(0.0))
    {
      const ntype div = (a >= ntype(0.0)) ? (-a - sqrt_val(diskr)) : (-a + sqrt_val(diskr));
      const ntype zmax = div * ntype(0.5);
      const ntype zmin = (zmax == ntype(0.0)) ? ntype(0.0) : (b / zmax);
      roots[0] = cmplx(zmax, ntype(0.0));
      roots[1] = cmplx(zmin, ntype(0.0));
    }
  else
    {
      const ntype sqrtd = sqrt_val(-diskr);
      const ntype re = -a * ntype(0.5);
      const ntype im = sqrtd * ntype(0.5);
      roots[0] = cmplx(re, im);
      roots[1] = cmplx(re, -im);
    }
}

template <class ntype>
OQS_COLD int solve_quadratic_real_scaled(const ntype& a, const ntype& b,
                                         const ntype& aa, const ntype& ab,
                                         ntype roots[2])
{
  const ntype sb = sqrt_val(ab);
  const ntype s = (aa > sb) ? aa : sb;
  const ntype as = a / s;
  const ntype bs = (b / s) / s;
  const ntype diskr = oqs_detail::fma_sub(as, as, ntype(4.0) * bs);
  if (diskr >= ntype(0.0))
    {
      const ntype div = (as >= ntype(0.0)) ? (-as - sqrt_val(diskr)) : (-as + sqrt_val(diskr));
      const ntype zmax = (div * ntype(0.5)) * s;
      const ntype zmin = (zmax == ntype(0.0)) ? ntype(0.0) : (b / zmax);
      roots[0] = zmax;
      roots[1] = zmin;
      return 2;
    }
  return 0;
}

template <class ntype>
OQS_ALWAYS_INLINE int solve_quadratic_real_safe(const ntype& a, const ntype& b, ntype roots[2])
{
  const ntype maxf2 = quad_maxf2<ntype>();
  const ntype minf2 = quad_minf2<ntype>();
  const ntype aa = abs_val(a);
  const ntype ab = abs_val(b);
  if (OQS_UNLIKELY(aa > maxf2 || ab > maxf2 ||
                   (aa < minf2 && ab < minf2 && (aa != ntype(0.0) || ab != ntype(0.0)))))
    {
      return solve_quadratic_real_scaled(a, b, aa, ab, roots);
    }
  const ntype diskr = oqs_detail::fma_sub(a, a, ntype(4.0) * b);
  if (diskr >= ntype(0.0))
    {
      const ntype div = (a >= ntype(0.0)) ? (-a - sqrt_val(diskr)) : (-a + sqrt_val(diskr));
      const ntype zmax = div * ntype(0.5);
      const ntype zmin = (zmax == ntype(0.0)) ? ntype(0.0) : (b / zmax);
      roots[0] = zmax;
      roots[1] = zmin;
      return 2;
    }
  return 0;
}

template <class ntype>
OQS_ALWAYS_INLINE ntype evaluate_residual_impl(const ntype& a, const ntype& b,
                                               const ntype& c, const ntype& d,
                                               const QuarticFactorHint<ntype>& hint)
{
  if (!hint.valid)
    return pos_inf<ntype>();
  if (OQS_UNLIKELY(!all_finite_4(a, b, c, d) ||
                   !all_finite_4(hint.aq, hint.bq, hint.cq, hint.dq)))
    return pos_inf<ntype>();

  const ntype inv_a = inv_abs(a);
  const ntype inv_b = inv_abs(b);
  const ntype inv_c = inv_abs(c);
  const ntype inv_d = inv_abs(d);

  const ntype f0 = oqs_detail::fma_sub(hint.bq, hint.dq, d);
  const ntype f1 = oqs_detail::sum_of_products_sub(hint.bq, hint.cq, hint.aq, hint.dq, c);
  const ntype f2 = oqs_detail::fma_add_pair_sub(hint.aq, hint.cq, hint.bq, hint.dq, b);
  const ntype f3 = (hint.aq + hint.cq) - a;

  const ntype errf = abs_val(f0) * inv_d + abs_val(f1) * inv_c +
                     abs_val(f2) * inv_b + abs_val(f3) * inv_a;
  return is_finite(errf) ? errf : pos_inf<ntype>();
}

template <class ntype>
OQS_ALWAYS_INLINE bool warm_refine_factors(const ntype& a, const ntype& b,
                                           const ntype& c, const ntype& d,
                                           const QuarticFactorHint<ntype>& hint,
                                           const ntype& err_gate, int max_iters,
                                           ntype& out_aq, ntype& out_bq,
                                           ntype& out_cq, ntype& out_dq)
{
  if (!hint.valid)
    return false;
  if (OQS_UNLIKELY(!all_finite_4(a, b, c, d) ||
                   !all_finite_4(hint.aq, hint.bq, hint.cq, hint.dq)))
    return false;

  const ntype inv_a = inv_abs(a);
  const ntype inv_b = inv_abs(b);
  const ntype inv_c = inv_abs(c);
  const ntype inv_d = inv_abs(d);

  ntype x0 = hint.aq;
  ntype x1 = hint.bq;
  ntype x2 = hint.cq;
  ntype x3 = hint.dq;

  ntype f0 = oqs_detail::fma_prod_residual(x1, x3, d);
  ntype f1 = oqs_detail::sum_of_products_sub(x1, x2, x0, x3, c);
  ntype f2 = oqs_detail::fma_add_pair_sub(x0, x2, x1, x3, b);
  ntype f3 = (x0 + x2) - a;

  ntype errf = abs_val(f0) * inv_d + abs_val(f1) * inv_c +
               abs_val(f2) * inv_b + abs_val(f3) * inv_a;
  if (!is_finite(errf) || !(errf <= err_gate))
    return false;

  const ntype meps = std::numeric_limits<ntype>::epsilon();
  const ntype accept_tol = ntype(64.0) * meps;

  ntype errfmin = errf;
  ntype xmin0 = x0, xmin1 = x1, xmin2 = x2, xmin3 = x3;

  if (errf > ntype(0.0) && max_iters > 0)
    {
      for (int iter = 0; iter < max_iters; ++iter)
        {
          const ntype x02 = x0 - x2;
          const ntype x31 = x3 - x1;
          const ntype j02 = oqs_detail::fma_sub(x1, x2, x0 * x3);
          const ntype det = oqs_detail::fma_sub(x31, x31, x02 * j02);
          if (det == ntype(0.0) || !is_finite(det))
            break;

          const ntype inv_det = ntype(1.0) / det;
          const ntype j03 = -oqs_detail::fma_add(x1, x31, x0 * j02);
          const ntype j10 = oqs_detail::fma_add(x0, x02, x31);
          const ntype j23 = oqs_detail::fma_add(j02, x2, x31 * x3);
          const ntype j30 = oqs_detail::fma_nsub(x2, x02, -x31);
          const ntype t = oqs_detail::fma_add(j02, f2, oqs_detail::fma_add(x02, f0, x31 * f1));
          const ntype s = oqs_detail::fma_add(j02, f3, oqs_detail::fma_add(x02, f1, x31 * f2));
          const ntype dx0 = oqs_detail::fma_add(j03, f3, t);
          const ntype dx1 = oqs_detail::fma_nsub(x1, s, j10 * f0);
          const ntype dx2 = oqs_detail::fma_sub(j23, f3, t);
          const ntype dx3 = oqs_detail::fma_add(x3, s, j30 * f0);

          ntype nx0, nx1, nx2, nx3;
          if (is_finite(inv_det))
            {
              nx0 = oqs_detail::fma_nsub(dx0, inv_det, x0);
              nx1 = oqs_detail::fma_nsub(dx1, inv_det, x1);
              nx2 = oqs_detail::fma_nsub(dx2, inv_det, x2);
              nx3 = oqs_detail::fma_nsub(dx3, inv_det, x3);
            }
          else
            {
              nx0 = x0 - dx0 / det;
              nx1 = x1 - dx1 / det;
              nx2 = x2 - dx2 / det;
              nx3 = x3 - dx3 / det;
            }

          if (!all_finite_4(nx0, nx1, nx2, nx3))
            break;

          x0 = nx0;
          x1 = nx1;
          x2 = nx2;
          x3 = nx3;

          f0 = oqs_detail::fma_prod_residual(x1, x3, d);
          f1 = oqs_detail::sum_of_products_sub(x1, x2, x0, x3, c);
          f2 = oqs_detail::fma_add_pair_sub(x0, x2, x1, x3, b);
          f3 = (x0 + x2) - a;

          const ntype errfold = errf;
          errf = abs_val(f0) * inv_d + abs_val(f1) * inv_c +
                 abs_val(f2) * inv_b + abs_val(f3) * inv_a;
          if (!is_finite(errf))
            break;

          if (errf < errfmin)
            {
              errfmin = errf;
              xmin0 = x0;
              xmin1 = x1;
              xmin2 = x2;
              xmin3 = x3;
            }
          if (errf == ntype(0.0))
            break;
          if (errf >= errfold)
            break;
        }
    }

  bool accepted = (errfmin <= accept_tol);
  if (!accepted)
    {
      // Secondary backward-stability acceptance for benign additive cancellation
      // (e.g. |b| ~ 1e-4 while |bq| + |aq*cq| + |dq| ~ 1, where 0.5 ULP of the
      // factor terms already exceeds 64*meps*|b| even at the exact fixed point).
      const ntype bf0 = abs_val(oqs_detail::fma_prod_residual(xmin1, xmin3, d));
      const ntype bf1 = abs_val(oqs_detail::sum_of_products_sub(xmin1, xmin2, xmin0, xmin3, c));
      const ntype bf2 = abs_val(oqs_detail::fma_add_pair_sub(xmin0, xmin2, xmin1, xmin3, b));
      const ntype bf3 = abs_val((xmin0 + xmin2) - a);
      const ntype s0 = abs_val(d) + abs_val(xmin1 * xmin3);
      const ntype s1 = abs_val(c) + abs_val(xmin1 * xmin2) + abs_val(xmin0 * xmin3);
      const ntype s2 = abs_val(b) + abs_val(xmin1) + abs_val(xmin0 * xmin2) + abs_val(xmin3);
      const ntype s3 = abs_val(a) + abs_val(xmin0) + abs_val(xmin2);
      const ntype scale_tol = ntype(16.0) * meps;
      accepted = (bf0 <= scale_tol * s0) && (bf1 <= scale_tol * s1) &&
                 (bf2 <= scale_tol * s2) && (bf3 <= scale_tol * s3);
    }
  if (!accepted)
    return false;

  out_aq = xmin0;
  out_bq = xmin1;
  out_cq = xmin2;
  out_dq = xmin3;
  return true;
}

// Extract two real monic quadratic factors (x^2 + aq*x + bq)(x^2 + cq*x + dq)
// from 4 solved roots of a real quartic:
//  - 4 real roots: sort r0 <= r1 <= r2 <= r3 and pick the pairing that maximizes
//    the resultant |Res(p1, p2)| = |det(J)| (either (r0,r1)&(r2,r3) or (r0,r3)&(r1,r2)),
//    keeping extreme clusters or interior double/near-double pairs together.
//  - 2 real + 2 complex conjugate roots: real pair + conjugate pair.
//  - 4 complex roots (including OQS Case 2 & Case 3): pair each root with its
//    closest complex conjugate (z, conj(z)) -> (-2*re, |z|^2).
template <class ntype, class cmplx>
inline void extract_hint_from_roots(const cmplx roots[4], QuarticFactorHint<ntype>& hint)
{
  for (int k = 0; k < 4; ++k)
    {
      if (!is_finite(roots[k].real()) || !is_finite(roots[k].imag()))
        {
          hint.valid = false;
          return;
        }
    }

  int real_idx[4];
  int cmplx_idx[4];
  int n_real = 0;
  int n_cmplx = 0;
  for (int k = 0; k < 4; ++k)
    {
      if (roots[k].imag() == ntype(0.0))
        real_idx[n_real++] = k;
      else
        cmplx_idx[n_cmplx++] = k;
    }

  ntype aq, bq, cq, dq;
  if (n_real == 4)
    {
      ntype r[4] = {roots[0].real(), roots[1].real(), roots[2].real(), roots[3].real()};
      // 4-element sorting network (5 comparisons)
      auto cswap = [](ntype& u, ntype& v) {
        if (v < u)
          {
            ntype tmp = u;
            u = v;
            v = tmp;
          }
      };
      cswap(r[0], r[1]);
      cswap(r[2], r[3]);
      cswap(r[0], r[2]);
      cswap(r[1], r[3]);
      cswap(r[1], r[2]);

      // Maximize |Res(p1, p2)| between Pairing 1: (r0,r1)&(r2,r3) and
      // Pairing 2: (r0,r3)&(r1,r2). Scaling by 0.5 prevents overflow of r3 - r0
      // even near numeric_limits<ntype>::max(). With hspan = (r3 - r0)/2 > 0:
      //   |Res1| >= |Res2|  <=>  g12 >= g01 * g23.
      bool use_adjacent = true;
      const ntype h0 = r[0] * ntype(0.5);
      const ntype h1 = r[1] * ntype(0.5);
      const ntype h2 = r[2] * ntype(0.5);
      const ntype h3 = r[3] * ntype(0.5);
      const ntype hspan = h3 - h0;
      if (hspan > ntype(0.0))
        {
          const ntype g01 = (h1 - h0) / hspan;
          const ntype g12 = (h2 - h1) / hspan;
          const ntype g23 = (h3 - h2) / hspan;
          use_adjacent = (g12 >= g01 * g23);
        }

      if (use_adjacent)
        {
          aq = -(r[0] + r[1]);
          bq = r[0] * r[1];
          cq = -(r[2] + r[3]);
          dq = r[2] * r[3];
        }
      else
        {
          aq = -(r[0] + r[3]);
          bq = r[0] * r[3];
          cq = -(r[1] + r[2]);
          dq = r[1] * r[2];
        }
    }
  else if (n_real == 2)
    {
      const ntype r0 = roots[real_idx[0]].real();
      const ntype r1 = roots[real_idx[1]].real();
      aq = -(r0 + r1);
      bq = r0 * r1;

      const cmplx& z0 = roots[cmplx_idx[0]];
      const cmplx& z1 = roots[cmplx_idx[1]];
      cq = -(z0.real() + z1.real());
      dq = oqs_detail::fma_sub(z0.real(), z1.real(), z0.imag() * z1.imag());
    }
  else
    {
      // Pair roots[0] with its closest complex conjugate among {1, 2, 3}.
      int mate = 1;
      ntype best_dist = abs_val(roots[0].real() - roots[1].real()) +
                        abs_val(roots[0].imag() + roots[1].imag());
      for (int j = 2; j < 4; ++j)
        {
          const ntype dist = abs_val(roots[0].real() - roots[j].real()) +
                             abs_val(roots[0].imag() + roots[j].imag());
          if (dist < best_dist)
            {
              best_dist = dist;
              mate = j;
            }
        }
      int o0 = (mate == 1) ? 2 : 1;
      int o1 = (mate == 3) ? 2 : 3;

      const cmplx& za = roots[0];
      const cmplx& zb = roots[mate];
      aq = -(za.real() + zb.real());
      bq = oqs_detail::fma_sub(za.real(), zb.real(), za.imag() * zb.imag());

      const cmplx& zc = roots[o0];
      const cmplx& zd = roots[o1];
      cq = -(zc.real() + zd.real());
      dq = oqs_detail::fma_sub(zc.real(), zd.real(), zc.imag() * zd.imag());
    }

  if (is_finite(aq) && is_finite(bq) && is_finite(cq) && is_finite(dq))
    {
      hint.aq = aq;
      hint.bq = bq;
      hint.cq = cq;
      hint.dq = dq;
      hint.valid = true;
    }
  else
    {
      hint.valid = false;
    }
}

template <class ntype, class cmplx>
inline bool try_solve_monic_impl(const ntype& a, const ntype& b,
                                 const ntype& c, const ntype& d,
                                 cmplx roots[4],
                                 QuarticFactorHint<ntype>& hint,
                                 const ntype& err_gate, int max_iters)
{
  ntype aq, bq, cq, dq;
  if (!warm_refine_factors(a, b, c, d, hint, err_gate, max_iters, aq, bq, cq, dq))
    return false;

  solve_quadratic_safe(aq, bq, &roots[0]);
  solve_quadratic_safe(cq, dq, &roots[2]);
  hint.aq = aq;
  hint.bq = bq;
  hint.cq = cq;
  hint.dq = dq;
  hint.valid = true;
  return true;
}

template <class ntype>
inline int try_solve_monic_real_impl(const ntype& a, const ntype& b,
                                     const ntype& c, const ntype& d,
                                     ntype roots[4],
                                     QuarticFactorHint<ntype>& hint,
                                     const ntype& err_gate, int max_iters)
{
  ntype aq, bq, cq, dq;
  if (!warm_refine_factors(a, b, c, d, hint, err_gate, max_iters, aq, bq, cq, dq))
    return -1;

  int nreal = solve_quadratic_real_safe(aq, bq, &roots[0]);
  nreal += solve_quadratic_real_safe(cq, dq, &roots[nreal]);
  hint.aq = aq;
  hint.bq = bq;
  hint.cq = cq;
  hint.dq = dq;
  hint.valid = true;
  return nreal;
}

template <class ntype, class cmplx>
inline int solve_monic_real_fallback(const quartic<ntype, cmplx, false>& solver,
                                     const ntype& a, const ntype& b,
                                     const ntype& c, const ntype& d,
                                     ntype roots[4],
                                     QuarticFactorHint<ntype>& hint)
{
  cmplx croots[4];
  solver.solve_monic(a, b, c, d, croots);
  extract_hint_from_roots<ntype, cmplx>(croots, hint);

  int nreal = 0;
  for (int k = 0; k < 4; ++k)
    {
      if (croots[k].imag() == ntype(0.0))
        roots[nreal++] = croots[k].real();
    }

  // Guard against Case 2 double real root where complex branch may emit tiny
  // non-zero imaginary part while solve_monic_real detects the double real root.
  if (nreal == 0)
    {
      const ntype near_tol = ntype(64.0) * std::numeric_limits<ntype>::epsilon();
      bool possible_double_real = false;
      for (int k = 0; k < 4; ++k)
        {
          const ntype re = croots[k].real();
          const ntype im = croots[k].imag();
          const ntype im2 = im * im;
          const ntype mag2 = oqs_detail::fma_add(re, re, im2);
          if (im2 <= near_tol * mag2)
            {
              possible_double_real = true;
              break;
            }
        }
      if (OQS_UNLIKELY(possible_double_real))
        return solver.solve_monic_real(a, b, c, d, roots);
    }

  return nreal;
}

} // namespace oqs_warm_detail

// Thin stateless solver class (caches quartic constants once for multiprecision
// types while keeping all per-problem hint state strictly caller-owned).
template <class ntype, class cmplx = std::complex<ntype>>
class quartic_warm {
  quartic<ntype, cmplx, false> solver_;

public:
  quartic_warm() = default;

  static inline ntype evaluate_hint_residual(ntype a, ntype b, ntype c, ntype d,
                                             const QuarticFactorHint<ntype>& hint)
  {
    return oqs_warm_detail::evaluate_residual_impl(a, b, c, d, hint);
  }

  static inline bool try_solve_monic(ntype a, ntype b, ntype c, ntype d,
                                     cmplx roots[4],
                                     QuarticFactorHint<ntype>& hint,
                                     ntype err_gate = ntype(0.25),
                                     int max_iters = 5)
  {
    return oqs_warm_detail::try_solve_monic_impl(a, b, c, d, roots, hint, err_gate, max_iters);
  }

  inline bool solve_monic(ntype a, ntype b, ntype c, ntype d,
                          cmplx roots[4],
                          QuarticFactorHint<ntype>& hint,
                          ntype err_gate = ntype(0.25),
                          int max_iters = 5) const
  {
    if (oqs_warm_detail::try_solve_monic_impl(a, b, c, d, roots, hint, err_gate, max_iters))
      return true;
    solver_.solve_monic(a, b, c, d, roots);
    oqs_warm_detail::extract_hint_from_roots<ntype, cmplx>(roots, hint);
    return false;
  }

  static inline int try_solve_monic_real(ntype a, ntype b, ntype c, ntype d,
                                         ntype roots[4],
                                         QuarticFactorHint<ntype>& hint,
                                         ntype err_gate = ntype(0.25),
                                         int max_iters = 5)
  {
    return oqs_warm_detail::try_solve_monic_real_impl(a, b, c, d, roots, hint, err_gate, max_iters);
  }

  inline int solve_monic_real(ntype a, ntype b, ntype c, ntype d,
                              ntype roots[4],
                              QuarticFactorHint<ntype>& hint,
                              bool* was_hit = nullptr,
                              ntype err_gate = ntype(0.25),
                              int max_iters = 5) const
  {
    const int nr = oqs_warm_detail::try_solve_monic_real_impl(a, b, c, d, roots, hint, err_gate, max_iters);
    if (nr >= 0)
      {
        if (was_hit != nullptr)
          *was_hit = true;
        return nr;
      }
    if (was_hit != nullptr)
      *was_hit = false;
    return oqs_warm_detail::solve_monic_real_fallback(solver_, a, b, c, d, roots, hint);
  }
};

// ============================================================================
// Stateless Free-Function API
// ============================================================================

template <class ntype>
inline ntype evaluate_hint_residual(ntype a, ntype b, ntype c, ntype d,
                                    const QuarticFactorHint<ntype>& hint)
{
  return oqs_warm_detail::evaluate_residual_impl(a, b, c, d, hint);
}

template <class ntype, class cmplx = std::complex<ntype>>
inline bool try_solve_monic_warm(ntype a, ntype b, ntype c, ntype d,
                                 cmplx roots[4],
                                 QuarticFactorHint<ntype>& hint,
                                 ntype err_gate = ntype(0.25),
                                 int max_iters = 5)
{
  return oqs_warm_detail::try_solve_monic_impl(a, b, c, d, roots, hint, err_gate, max_iters);
}

template <class ntype, class cmplx = std::complex<ntype>, int N = 4>
inline bool try_solve_monic_warm(ntype a, ntype b, ntype c, ntype d,
                                 pvector<cmplx, N>& roots,
                                 QuarticFactorHint<ntype>& hint,
                                 ntype err_gate = ntype(0.25),
                                 int max_iters = 5)
{
  return try_solve_monic_warm<ntype, cmplx>(a, b, c, d, &roots[0], hint, err_gate, max_iters);
}

template <class ntype, class cmplx = std::complex<ntype>>
inline bool solve_monic_warm(ntype a, ntype b, ntype c, ntype d,
                             cmplx roots[4],
                             QuarticFactorHint<ntype>& hint,
                             ntype err_gate = ntype(0.25),
                             int max_iters = 5)
{
  if (oqs_warm_detail::try_solve_monic_impl(a, b, c, d, roots, hint, err_gate, max_iters))
    return true;
  if constexpr (std::is_floating_point_v<ntype>)
    {
      static const quartic<ntype, cmplx, false> solver;
      solver.solve_monic(a, b, c, d, roots);
    }
  else
    {
      const quartic<ntype, cmplx, false> solver;
      solver.solve_monic(a, b, c, d, roots);
    }
  oqs_warm_detail::extract_hint_from_roots<ntype, cmplx>(roots, hint);
  return false;
}

template <class ntype, class cmplx = std::complex<ntype>, int N = 4>
inline bool solve_monic_warm(ntype a, ntype b, ntype c, ntype d,
                             pvector<cmplx, N>& roots,
                             QuarticFactorHint<ntype>& hint,
                             ntype err_gate = ntype(0.25),
                             int max_iters = 5)
{
  return solve_monic_warm<ntype, cmplx>(a, b, c, d, &roots[0], hint, err_gate, max_iters);
}

template <class ntype>
inline int try_solve_monic_real_warm(ntype a, ntype b, ntype c, ntype d,
                                     ntype roots[4],
                                     QuarticFactorHint<ntype>& hint,
                                     ntype err_gate = ntype(0.25),
                                     int max_iters = 5)
{
  return oqs_warm_detail::try_solve_monic_real_impl(a, b, c, d, roots, hint, err_gate, max_iters);
}

template <class ntype, int N = 4>
inline int try_solve_monic_real_warm(ntype a, ntype b, ntype c, ntype d,
                                     pvector<ntype, N>& roots,
                                     QuarticFactorHint<ntype>& hint,
                                     ntype err_gate = ntype(0.25),
                                     int max_iters = 5)
{
  return try_solve_monic_real_warm<ntype>(a, b, c, d, &roots[0], hint, err_gate, max_iters);
}

template <class ntype, class cmplx = std::complex<ntype>>
inline int solve_monic_real_warm(ntype a, ntype b, ntype c, ntype d,
                                 ntype roots[4],
                                 QuarticFactorHint<ntype>& hint,
                                 bool* was_hit = nullptr,
                                 ntype err_gate = ntype(0.25),
                                 int max_iters = 5)
{
  const int nr = oqs_warm_detail::try_solve_monic_real_impl(a, b, c, d, roots, hint, err_gate, max_iters);
  if (nr >= 0)
    {
      if (was_hit != nullptr)
        *was_hit = true;
      return nr;
    }
  if (was_hit != nullptr)
    *was_hit = false;
  if constexpr (std::is_floating_point_v<ntype>)
    {
      static const quartic<ntype, cmplx, false> solver;
      return oqs_warm_detail::solve_monic_real_fallback(solver, a, b, c, d, roots, hint);
    }
  else
    {
      const quartic<ntype, cmplx, false> solver;
      return oqs_warm_detail::solve_monic_real_fallback(solver, a, b, c, d, roots, hint);
    }
}

template <class ntype, class cmplx = std::complex<ntype>, int N = 4>
inline int solve_monic_real_warm(ntype a, ntype b, ntype c, ntype d,
                                 pvector<ntype, N>& roots,
                                 QuarticFactorHint<ntype>& hint,
                                 bool* was_hit = nullptr,
                                 ntype err_gate = ntype(0.25),
                                 int max_iters = 5)
{
  return solve_monic_real_warm<ntype, cmplx>(a, b, c, d, &roots[0], hint, was_hit, err_gate, max_iters);
}

#endif // QUARTIC_WARM_HPP
