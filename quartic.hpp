// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-quarticpp-Commercial
// Copyright (c) 2026 Cristiano De Michele
// See LICENSE (GPL-3.0) and LICENSE-COMMERCIAL.md for commercial licensing.

#ifndef _QUARTIC_
#define _QUARTIC_
#include "./pvector.hpp"
#include<cstdlib>
#include<iostream>
#include<iomanip>
#include<cmath>
#include <algorithm> 
#include <cstdint>
#include <cstring>
#include <limits>
#include <cstdlib>
#include <vector>
#include <array>
#include <type_traits>
#define Sqr(x) ((x)*(x))

#ifndef OQS_ENABLE_O6A
#define OQS_ENABLE_O6A 1
#endif
#ifndef OQS_ENABLE_O6B
#define OQS_ENABLE_O6B 1
#endif

#if defined(__GNUC__) || defined(__clang__)
#define OQS_UNLIKELY(x) __builtin_expect(!!(x), 0)
#define OQS_NOINLINE __attribute__((noinline))
#define OQS_COLD __attribute__((noinline, cold))
#define OQS_ALWAYS_INLINE __attribute__((always_inline)) inline
#elif defined(_MSC_VER)
#define OQS_UNLIKELY(x) (x)
#define OQS_NOINLINE __declspec(noinline)
#define OQS_COLD __declspec(noinline)
#define OQS_ALWAYS_INLINE __forceinline
#else
#define OQS_UNLIKELY(x) (x)
#define OQS_NOINLINE
#define OQS_COLD
#define OQS_ALWAYS_INLINE inline
#endif

namespace oqs_detail {

#if defined(__FMA__) || defined(FP_FAST_FMA) || defined(__FP_FAST_FMA) || defined(__ARM_FEATURE_FMA)
#define OQS_HAS_HW_FMA_DOUBLE 1
#else
#define OQS_HAS_HW_FMA_DOUBLE 0
#endif

#if defined(__FMA__) || defined(FP_FAST_FMAF) || defined(__FP_FAST_FMAF) || defined(__ARM_FEATURE_FMA)
#define OQS_HAS_HW_FMA_FLOAT 1
#else
#define OQS_HAS_HW_FMA_FLOAT 0
#endif

template <class T>
inline constexpr bool has_hw_fma_v =
    (std::is_same_v<T, double> && OQS_HAS_HW_FMA_DOUBLE) ||
    (std::is_same_v<T, float> && OQS_HAS_HW_FMA_FLOAT);

// Hardware-FMA multiply-add/sub helpers; fall back to standard arithmetic when
// hardware FMA is not enabled at compile time (never calling slow software libm fma).
template <class T>
OQS_ALWAYS_INLINE T fma_add(T a, T b, T c) noexcept
{
  if constexpr (has_hw_fma_v<T>)
    return std::fma(a, b, c);
  else
    return a * b + c;
}

template <class T>
OQS_ALWAYS_INLINE T fma_sub(T a, T b, T c) noexcept
{
  if constexpr (has_hw_fma_v<T>)
    return std::fma(a, b, -c);
  else
    return a * b - c;
}

template <class T>
OQS_ALWAYS_INLINE T fma_nsub(T a, T b, T c) noexcept
{
  if constexpr (has_hw_fma_v<T>)
    return std::fma(-a, b, c);
  else
    return c - a * b;
}

// Kahan compensated difference of products: a*b - c*d (<= 1.5 ULP with HW FMA).
template <class T>
OQS_ALWAYS_INLINE T diff_of_products(T a, T b, T c, T d) noexcept
{
  if constexpr (has_hw_fma_v<T>)
    {
      const T w = c * d;
      const T e = std::fma(-c, d, w);
      const T f = std::fma(a, b, -w);
      return f + e;
    }
  else
    {
      // Separate statements prevent Clang's default -ffp-contract=on from
      // asymmetrically contracting a*b - c*d into fma(a, b, -(c*d)), which
      // would violate exact zero cancellation when (a, b) == (c, d).
      const T ab = a * b;
      const T cd = c * d;
      return ab - cd;
    }
}

// Kahan compensated sum of products: a*b + c*d (<= 1.5 ULP with HW FMA).
template <class T>
OQS_ALWAYS_INLINE T sum_of_products(T a, T b, T c, T d) noexcept
{
  if constexpr (has_hw_fma_v<T>)
    {
      const T w = c * d;
      const T e = std::fma(c, d, -w);
      const T f = std::fma(a, b, w);
      return f + e;
    }
  else
    {
      const T ab = a * b;
      const T cd = c * d;
      return ab + cd;
    }
}

// Residual a*b - c for Newton-Raphson: returns exact 0 when fl(a*b) == c so
// unrepresentable sub-ULP rounding error in a*b does not pollute other variables.
template <class T>
OQS_ALWAYS_INLINE T fma_prod_residual(T a, T b, T c) noexcept
{
  const T p = a * b;
  if (p == c)
    return T(0);
  if constexpr (has_hw_fma_v<T>)
    return std::fma(a, b, -c);
  else
    return p - c;
}

// Hardware-FMA (x + a*b + y) - s: fuses a*b with (x + y - s) when HW FMA is enabled,
// preserving exact left-to-right S4 evaluation order on portable non-FMA builds.
template <class T>
OQS_ALWAYS_INLINE T fma_add_pair_sub(T a, T b, T x, T y, T s) noexcept
{
  if constexpr (has_hw_fma_v<T>)
    return std::fma(a, b, (x + y) - s);
  else
    return (x + a * b + y) - s;
}
// Lightweight 2-FMA compensated (a*b + c*d) - s: preserves low-order error e
// across cancellation when a*b + c*d ~= s, with only 1 mul + 2 FMAs + 2 adds.
template <class T>
OQS_ALWAYS_INLINE T sum_of_products_sub(T a, T b, T c, T d, T s) noexcept
{
  if constexpr (has_hw_fma_v<T>)
    {
      const T w = c * d;
      const T e = std::fma(c, d, -w);
      const T f = std::fma(a, b, w);
      return (f - s) + e;
    }
  else
    {
      return (a * b + c * d) - s;
    }
}

// Single Halley iteration on g(y) = 4*y^3 - 3*y - t = 0 for y in [sqrt(3)/2, 1]:
//   g'(y) = 3*(4*y^2 - 1), g''(y)/2 = 12*y
//   step = (g * d) / (3*d^2 - 4*y*g), where d = 4*y^2 - 1.
inline double halley_cos_acos3_step(double y, double t) noexcept
{
  if constexpr (has_hw_fma_v<double>)
    {
      const double y4 = 4.0 * y;
      const double f4_m3 = std::fma(y4, y, -3.0);
      const double g = std::fma(y, f4_m3, -t);
      const double d = f4_m3 + 2.0;
      const double denom = diff_of_products(3.0 * d, d, y4, g);
      return y - (g * d) / denom;
    }
  else
    {
      const double f4 = 4.0 * (y * y);
      const double g = y * (f4 - 3.0) - t;
      const double d = f4 - 1.0;
      return y - (g * d) / (3.0 * d * d - 4.0 * y * g);
    }
}

// Halley-weighted degree-4 minimax polynomial on [0, 1] + 1 Halley step.
// Evaluates f(t) = cos(acos(t) / 3) to <= 2 ULP over [0, 1] with zero LUT footprint.
inline double fast_cos_acos3_poly(double t) noexcept
{
  constexpr double c0 =  0.86602900272388428;
  constexpr double c1 =  0.16645664973701546;
  constexpr double c2 = -0.04614461905928581;
  constexpr double c3 =  0.017866602478104711;
  constexpr double c4 = -0.0042119728577506687;
  const double t2 = t * t;
  const double y = fma_add(t2, fma_add(t2, c4, fma_add(t, c3, c2)), fma_add(t, c1, c0));
  return halley_cos_acos3_step(y, t);
}

// Fast IEEE-754 double cube root for non-negative x in [1e-300, 1e300].
// Uses strict-aliasing-safe std::memcpy exponent/mantissa extraction + minimax linear
// seed on [1, 2) (max rel err 0.66%) + 2 scale-invariant Halley steps
// y -= y * ((y^3 - x) / (2*y^3 + x)) achieving <= 1 ULP across all normal decades.
inline double fast_cbrt_nonneg(double ax) noexcept
{
  if constexpr (std::numeric_limits<double>::is_iec559 && sizeof(double) == 8)
    {
      if (!(ax >= 1e-300 && ax <= 1e300))
        return (ax == 0.0) ? 0.0 : std::cbrt(ax);

      std::uint64_t ux = 0;
      std::memcpy(&ux, &ax, sizeof(ux));

      // Biased exponent e = exp + 1023 = 3*q + r (since 1023 = 3*341 exactly).
      // Magic multiplier 0xAAAB >> 17 computes floor(e / 3) exactly for all e in [0, 2047].
      const std::uint32_t e = static_cast<std::uint32_t>(ux >> 52);
      const std::uint32_t q = (e * 0xAAABu) >> 17;
      const std::uint32_t r = e - 3u * q;

      // Normalized mantissa xm in [1.0, 2.0)
      const std::uint64_t um = (ux & 0x000FFFFFFFFFFFFFULL) | 0x3FF0000000000000ULL;
      double xm = 0.0;
      std::memcpy(&xm, &um, sizeof(xm));

      // bits(2^(r/3)) - (341ULL << 52) for r = 0, 1, 2 so adding (q << 52) yields 2^(q - 341 + r/3)
      static constexpr std::uint64_t kCbrt2Base[3] = {
          0x2AA0000000000000ULL,
          0x2AA428A2F98D728BULL,
          0x2AA965FEA53D6E3CULL
      };
      const std::uint64_t us = kCbrt2Base[r] + (static_cast<std::uint64_t>(q) << 52);
      double scale = 0.0;
      std::memcpy(&scale, &us, sizeof(scale));

      // Minimax linear relative-error approximation of xm^(1/3) on [1, 2]
      double y = scale * fma_add(0.26164653910292862, xm, 0.74499197366374936);

      // Two Halley steps in residual form (divides rounding error by 3; scale-invariant ratio)
      if constexpr (has_hw_fma_v<double>)
        {
          double y2 = y * y;
          double y3 = y2 * y;
          y -= y * (std::fma(y2, y, -ax) / std::fma(2.0, y3, ax));
          y2 = y * y;
          y3 = y2 * y;
          y -= y * (std::fma(y2, y, -ax) / std::fma(2.0, y3, ax));
        }
      else
        {
          double y3 = y * y * y;
          y -= y * ((y3 - ax) / (2.0 * y3 + ax));
          y3 = y * y * y;
          y -= y * ((y3 - ax) / (2.0 * y3 + ax));
        }
      return y;
    }
  else
    {
      return std::cbrt(ax);
    }
}

inline double fast_cbrt(double x) noexcept
{
  const double ax = std::abs(x);
  if (!(ax >= 1e-300 && ax <= 1e300))
    return std::cbrt(x);
  return std::copysign(fast_cbrt_nonneg(ax), x);
}

// Fast IEEE-754 complex arithmetic helpers for std::complex<double> and std::complex<float>.
// Eliminates libgcc __divdc3 / __muldc3 and libm cabs / csqrt / clog / cexp overhead on the
// hot normal-exponent path while preserving full overflow/underflow/subnormal/IEEE safety via
// cold scaled fallbacks. Non-IEEE types (long double, MPFR/MPC) fall back to standard ops.
template <class C>
struct fast_ieee_cmplx_traits : std::false_type {};

template <>
struct fast_ieee_cmplx_traits<std::complex<double>>
    : std::bool_constant<std::numeric_limits<double>::is_iec559 && sizeof(double) == 8> {
  using real_type = double;
  static constexpr double safe_hi = 1e140;
  static constexpr double safe_lo = 1e-140;
  static constexpr double safe_hi2 = 1e280;
  static constexpr double safe_lo2 = 1e-280;
  static constexpr int sub_shift = 64;
};

template <>
struct fast_ieee_cmplx_traits<std::complex<float>>
    : std::bool_constant<std::numeric_limits<float>::is_iec559 && sizeof(float) == 4> {
  using real_type = float;
  static constexpr float safe_hi = 1e16f;
  static constexpr float safe_lo = 1e-16f;
  static constexpr float safe_hi2 = 1e32f;
  static constexpr float safe_lo2 = 1e-32f;
  static constexpr int sub_shift = 32;
};

template <class C>
inline constexpr bool is_fast_ieee_cmplx_v = fast_ieee_cmplx_traits<C>::value;

template <class cmplx, class ntype>
OQS_ALWAYS_INLINE cmplx cmplx_scale(const cmplx& z, ntype s) noexcept(is_fast_ieee_cmplx_v<cmplx>)
{
  if constexpr (is_fast_ieee_cmplx_v<cmplx>)
    {
      using R = typename fast_ieee_cmplx_traits<cmplx>::real_type;
      const R sr = static_cast<R>(s);
      return cmplx(z.real() * sr, z.imag() * sr);
    }
  else
    {
      return z * cmplx(s);
    }
}

template <class cmplx, class ntype>
OQS_ALWAYS_INLINE cmplx cmplx_div_real(const cmplx& z, ntype s) noexcept(is_fast_ieee_cmplx_v<cmplx>)
{
  if constexpr (is_fast_ieee_cmplx_v<cmplx>)
    {
      using R = typename fast_ieee_cmplx_traits<cmplx>::real_type;
      const R sr = static_cast<R>(s);
      return cmplx(z.real() / sr, z.imag() / sr);
    }
  else
    {
      return z / cmplx(s);
    }
}

template <class cmplx>
OQS_ALWAYS_INLINE cmplx cmplx_mul(const cmplx& a, const cmplx& b) noexcept(is_fast_ieee_cmplx_v<cmplx>)
{
  if constexpr (is_fast_ieee_cmplx_v<cmplx>)
    {
      using R = typename fast_ieee_cmplx_traits<cmplx>::real_type;
      const R ar = a.real(), ai = a.imag();
      const R br = b.real(), bi = b.imag();
      return cmplx(fma_sub(ar, br, ai * bi), fma_add(ar, bi, ai * br));
    }
  else
    {
      return a * b;
    }
}

template <class cmplx>
OQS_ALWAYS_INLINE cmplx cmplx_mul_acc(const cmplx& a, const cmplx& b) noexcept(is_fast_ieee_cmplx_v<cmplx>)
{
  if constexpr (is_fast_ieee_cmplx_v<cmplx>)
    {
      using R = typename fast_ieee_cmplx_traits<cmplx>::real_type;
      const R ar = a.real(), ai = a.imag();
      const R br = b.real(), bi = b.imag();
      return cmplx(diff_of_products(ar, br, ai, bi), sum_of_products(ar, bi, ai, br));
    }
  else
    {
      return a * b;
    }
}

template <class cmplx>
OQS_ALWAYS_INLINE cmplx cmplx_sqr(const cmplx& a) noexcept(is_fast_ieee_cmplx_v<cmplx>)
{
  if constexpr (is_fast_ieee_cmplx_v<cmplx>)
    {
      using R = typename fast_ieee_cmplx_traits<cmplx>::real_type;
      const R ar = a.real(), ai = a.imag();
      return cmplx((ar - ai) * (ar + ai), (ar + ar) * ai);
    }
  else
    {
      return a * a;
    }
}

template <class R>
OQS_COLD R cmplx_abs_slow(R ar, R ai) noexcept
{
  if (ar == R(0) && ai == R(0))
    return R(0);
  if (!std::isfinite(ar) || !std::isfinite(ai))
    {
      if (std::isinf(ar) || std::isinf(ai))
        return std::numeric_limits<R>::infinity();
      return std::numeric_limits<R>::quiet_NaN();
    }
  const R hi = (ar > ai) ? ar : ai;
  const R lo = (ar > ai) ? ai : ar;
  const R t = lo / hi;
  return hi * std::sqrt(fma_add(t, t, R(1)));
}

template <class cmplx>
OQS_ALWAYS_INLINE auto cmplx_abs(const cmplx& z) noexcept(is_fast_ieee_cmplx_v<cmplx>)
{
  if constexpr (is_fast_ieee_cmplx_v<cmplx>)
    {
      using R = typename fast_ieee_cmplx_traits<cmplx>::real_type;
      constexpr R safe_hi2 = fast_ieee_cmplx_traits<cmplx>::safe_hi2;
      constexpr R safe_lo2 = fast_ieee_cmplx_traits<cmplx>::safe_lo2;
      const R zr = z.real();
      const R zi = z.imag();
      const R n2 = fma_add(zr, zr, zi * zi);
      if (OQS_UNLIKELY(!(n2 <= safe_hi2 && n2 >= safe_lo2)))
        {
          if (zr == R(0) && zi == R(0))
            return R(0);
          return cmplx_abs_slow(std::abs(zr), std::abs(zi));
        }
      return std::sqrt(n2);
    }
  else
    {
      using std::abs;
      return abs(z);
    }
}

template <class R>
OQS_COLD bool cmplx_abs_gt_slow(std::complex<R> a, std::complex<R> b) noexcept
{
  return cmplx_abs_slow(std::abs(a.real()), std::abs(a.imag())) >
         cmplx_abs_slow(std::abs(b.real()), std::abs(b.imag()));
}

template <class cmplx>
OQS_ALWAYS_INLINE bool cmplx_abs_gt(const cmplx& a, const cmplx& b) noexcept(is_fast_ieee_cmplx_v<cmplx>)
{
  if constexpr (is_fast_ieee_cmplx_v<cmplx>)
    {
      using R = typename fast_ieee_cmplx_traits<cmplx>::real_type;
      constexpr R safe_hi2 = fast_ieee_cmplx_traits<cmplx>::safe_hi2;
      constexpr R safe_lo2 = fast_ieee_cmplx_traits<cmplx>::safe_lo2;
      const R ar = a.real(), ai = a.imag();
      const R br = b.real(), bi = b.imag();
      const R na = fma_add(ar, ar, ai * ai);
      const R nb = fma_add(br, br, bi * bi);
      if (OQS_UNLIKELY(!(na <= safe_hi2 && nb <= safe_hi2 && (na >= safe_lo2 || nb >= safe_lo2))))
        return cmplx_abs_gt_slow(a, b);
      return na > nb;
    }
  else
    {
      using std::abs;
      return abs(a) > abs(b);
    }
}

template <class R>
OQS_COLD std::complex<R> cmplx_inv_slow(std::complex<R> w) noexcept
{
  const R wr = w.real(), wi = w.imag();
  if (!std::isfinite(wr) || !std::isfinite(wi))
    {
      if (std::isinf(wr) || std::isinf(wi))
        return std::complex<R>(R(0), R(0));
      return std::complex<R>(std::numeric_limits<R>::quiet_NaN(),
                             std::numeric_limits<R>::quiet_NaN());
    }
  const R aw = (std::abs(wr) > std::abs(wi)) ? std::abs(wr) : std::abs(wi);
  if (aw == R(0))
    return std::complex<R>(std::numeric_limits<R>::infinity(), R(0));
  int ew = 0;
  (void)std::frexp(aw, &ew);
  const R wsr = std::ldexp(wr, -ew);
  const R wsi = std::ldexp(wi, -ew);
  const R inv_n2 = R(1) / fma_add(wsr, wsr, wsi * wsi);
  return std::complex<R>(std::ldexp(wsr * inv_n2, -ew), std::ldexp(-wsi * inv_n2, -ew));
}

template <class cmplx>
OQS_ALWAYS_INLINE cmplx cmplx_inv(const cmplx& w) noexcept(is_fast_ieee_cmplx_v<cmplx>)
{
  if constexpr (is_fast_ieee_cmplx_v<cmplx>)
    {
      using R = typename fast_ieee_cmplx_traits<cmplx>::real_type;
      constexpr R safe_hi2 = fast_ieee_cmplx_traits<cmplx>::safe_hi2;
      constexpr R safe_lo2 = fast_ieee_cmplx_traits<cmplx>::safe_lo2;
      const R wr = w.real(), wi = w.imag();
      const R n2 = fma_add(wr, wr, wi * wi);
      if (OQS_UNLIKELY(!(n2 <= safe_hi2 && n2 >= safe_lo2)))
        return cmplx_inv_slow(w);
      const R inv_n2 = R(1) / n2;
      return cmplx(wr * inv_n2, -wi * inv_n2);
    }
  else
    {
      return cmplx(1) / w;
    }
}

template <class R>
OQS_COLD std::complex<R> cmplx_div_slow(std::complex<R> z, std::complex<R> w) noexcept
{
  const R zr = z.real(), zi = z.imag();
  const R wr = w.real(), wi = w.imag();
  if (!std::isfinite(zr) || !std::isfinite(zi) ||
      !std::isfinite(wr) || !std::isfinite(wi))
    {
      if (std::isfinite(zr) && std::isfinite(zi) && (std::isinf(wr) || std::isinf(wi)))
        return std::complex<R>(R(0), R(0));
      return std::complex<R>(std::numeric_limits<R>::quiet_NaN(),
                             std::numeric_limits<R>::quiet_NaN());
    }
  const R aw = (std::abs(wr) > std::abs(wi)) ? std::abs(wr) : std::abs(wi);
  const R az = (std::abs(zr) > std::abs(zi)) ? std::abs(zr) : std::abs(zi);
  if (aw == R(0))
    {
      if (az == R(0))
        return std::complex<R>(std::numeric_limits<R>::quiet_NaN(),
                               std::numeric_limits<R>::quiet_NaN());
      return std::complex<R>(zr / R(0), zi / R(0));
    }
  if (az == R(0))
    return std::complex<R>(R(0), R(0));

  int ew = 0;
  (void)std::frexp(aw, &ew);
  const R wsr = std::ldexp(wr, -ew);
  const R wsi = std::ldexp(wi, -ew);
  const R inv_n2 = R(1) / fma_add(wsr, wsr, wsi * wsi);

  int ez = 0;
  R zsr = zr, zsi = zi;
  if (az > std::numeric_limits<R>::max() / R(16))
    {
      ez = 4;
      zsr = std::ldexp(zr, -4);
      zsi = std::ldexp(zi, -4);
    }
  else if (az < std::numeric_limits<R>::min() * R(16))
    {
      constexpr int sh = fast_ieee_cmplx_traits<std::complex<R>>::sub_shift;
      ez = -sh;
      zsr = std::ldexp(zr, sh);
      zsi = std::ldexp(zi, sh);
    }
  const R qr = fma_add(zsr, wsr, zsi * wsi) * inv_n2;
  const R qi = fma_sub(zsi, wsr, zsr * wsi) * inv_n2;
  return std::complex<R>(std::ldexp(qr, ez - ew), std::ldexp(qi, ez - ew));
}

template <class cmplx>
OQS_ALWAYS_INLINE cmplx cmplx_div(const cmplx& z, const cmplx& w) noexcept(is_fast_ieee_cmplx_v<cmplx>)
{
  if constexpr (is_fast_ieee_cmplx_v<cmplx>)
    {
      using R = typename fast_ieee_cmplx_traits<cmplx>::real_type;
      constexpr R safe_hi2 = fast_ieee_cmplx_traits<cmplx>::safe_hi2;
      constexpr R safe_lo2 = fast_ieee_cmplx_traits<cmplx>::safe_lo2;
      const R zr = z.real(), zi = z.imag();
      const R wr = w.real(), wi = w.imag();
      const R nw = fma_add(wr, wr, wi * wi);
      const R nz = fma_add(zr, zr, zi * zi);
      if (OQS_UNLIKELY(!(nw <= safe_hi2 && nw >= safe_lo2 &&
                         nz <= safe_hi2 && (nz >= safe_lo2 || (zr == R(0) && zi == R(0))))))
        return cmplx_div_slow(z, w);
      const R nr = fma_add(zr, wr, zi * wi);
      const R ni = fma_sub(zi, wr, zr * wi);
      return cmplx(nr / nw, ni / nw);
    }
  else
    {
      return z / w;
    }
}

template <class R>
OQS_COLD std::complex<R> cmplx_sqrt_slow(std::complex<R> z) noexcept
{
  const R zr = z.real(), zi = z.imag();
  if (zr == R(0) && zi == R(0))
    return std::complex<R>(R(0), zi);
  if (!std::isfinite(zr) || !std::isfinite(zi))
    {
      if (std::isinf(zi))
        return std::complex<R>(std::numeric_limits<R>::infinity(), zi);
      if (std::isinf(zr))
        {
          if (zr < R(0))
            return std::complex<R>(std::isnan(zi) ? zi : R(0),
                                   std::copysign(std::numeric_limits<R>::infinity(), zi));
          return std::complex<R>(std::numeric_limits<R>::infinity(),
                                 std::isnan(zi) ? zi : std::copysign(R(0), zi));
        }
      return std::complex<R>(std::numeric_limits<R>::quiet_NaN(),
                             std::numeric_limits<R>::quiet_NaN());
    }
  const R az = (std::abs(zr) > std::abs(zi)) ? std::abs(zr) : std::abs(zi);
  int e = 0;
  (void)std::frexp(az, &e);
  const int k = e / 2;
  const R zsr = std::ldexp(zr, -2 * k);
  const R zsi = std::ldexp(zi, -2 * k);
  const R r = std::sqrt(fma_add(zsr, zsr, zsi * zsi));
  if (zsr >= R(0))
    {
      const R u = std::sqrt(R(0.5) * (r + zsr));
      return std::complex<R>(std::ldexp(u, k), std::ldexp((R(0.5) * zsi) / u, k));
    }
  const R v_abs = std::sqrt(R(0.5) * (r - zsr));
  return std::complex<R>(std::ldexp((R(0.5) * std::abs(zsi)) / v_abs, k),
                         std::ldexp(std::copysign(v_abs, zsi), k));
}

template <class cmplx>
OQS_ALWAYS_INLINE cmplx cmplx_sqrt(const cmplx& z) noexcept(is_fast_ieee_cmplx_v<cmplx>)
{
  if constexpr (is_fast_ieee_cmplx_v<cmplx>)
    {
      using R = typename fast_ieee_cmplx_traits<cmplx>::real_type;
      constexpr R safe_hi2 = fast_ieee_cmplx_traits<cmplx>::safe_hi2;
      constexpr R safe_lo2 = fast_ieee_cmplx_traits<cmplx>::safe_lo2;
      const R zr = z.real(), zi = z.imag();
      const R n2 = fma_add(zr, zr, zi * zi);
      if (OQS_UNLIKELY(!(n2 <= safe_hi2 && n2 >= safe_lo2)))
        return cmplx_sqrt_slow(z);
      const R r = std::sqrt(n2);
      if (zr >= R(0))
        {
          const R u = std::sqrt(R(0.5) * (r + zr));
          return cmplx(u, (R(0.5) * zi) / u);
        }
      else
        {
          const R v_abs = std::sqrt(R(0.5) * (r - zr));
          return cmplx((R(0.5) * std::abs(zi)) / v_abs, std::copysign(v_abs, zi));
        }
    }
  else
    {
      using std::sqrt;
      return sqrt(z);
    }
}

// Fast principal complex cube root for normal IEEE double inputs (|w|^2 in [1e-280, 1e280]).
// Avoids libm clog/cexp/atan2/sincos completely via fast_cbrt_nonneg + fast_cos_acos3_poly
// and the cancellation-free identity sin(alpha) = sin(3*alpha) / (4*cos^2(alpha) - 1).
OQS_ALWAYS_INLINE std::complex<double> cmplx_cbrt_double_normal(double wr, double wi, double r) noexcept
{
  const double ar = std::abs(wr), ai = std::abs(wi);
  const double inv_r = 1.0 / r;
  double t = ar * inv_r;
  if (t > 1.0)
    t = 1.0;
  const double u = ai * inv_r;
  const double r3 = fast_cbrt_nonneg(r);
  const double ca = fast_cos_acos3_poly(t);
  const double sa = u / fma_sub(4.0 * ca, ca, 1.0);
  constexpr double kHalfSqrt3 = 0.86602540378443864676372317075294;
  double c_phi, s_phi;
  if (wr >= 0.0)
    {
      c_phi = ca;
      s_phi = std::copysign(sa, wi);
    }
  else
    {
      c_phi = fma_add(kHalfSqrt3, sa, 0.5 * ca);
      s_phi = std::copysign(fma_sub(kHalfSqrt3, ca, 0.5 * sa), wi);
    }
  return std::complex<double>(r3 * c_phi, r3 * s_phi);
}

OQS_COLD inline std::complex<double> cmplx_cbrt_slow_double(std::complex<double> w) noexcept
{
  const double wr = w.real(), wi = w.imag();
  if (wr == 0.0 && wi == 0.0)
    return std::complex<double>(0.0, 0.0);
  if (!std::isfinite(wr) || !std::isfinite(wi))
    {
      if (std::isnan(wr) || std::isnan(wi))
        return std::complex<double>(std::numeric_limits<double>::quiet_NaN(),
                                    std::numeric_limits<double>::quiet_NaN());
      return std::complex<double>(std::numeric_limits<double>::infinity(),
                                  std::numeric_limits<double>::infinity());
    }
  const double aw = (std::abs(wr) > std::abs(wi)) ? std::abs(wr) : std::abs(wi);
  int e = 0;
  (void)std::frexp(aw, &e);
  const int k = e / 3;
  const double wsr = std::ldexp(wr, -3 * k);
  const double wsi = std::ldexp(wi, -3 * k);
  const double rs = std::sqrt(fma_add(wsr, wsr, wsi * wsi));
  const std::complex<double> res = cmplx_cbrt_double_normal(wsr, wsi, rs);
  return std::complex<double>(std::ldexp(res.real(), k), std::ldexp(res.imag(), k));
}

template <class cmplx>
OQS_ALWAYS_INLINE cmplx cmplx_cbrt(const cmplx& w) noexcept(is_fast_ieee_cmplx_v<cmplx>)
{
  if constexpr (std::is_same_v<cmplx, std::complex<double>> && is_fast_ieee_cmplx_v<cmplx>)
    {
      constexpr double safe_hi2 = fast_ieee_cmplx_traits<cmplx>::safe_hi2;
      constexpr double safe_lo2 = fast_ieee_cmplx_traits<cmplx>::safe_lo2;
      const double wr = w.real(), wi = w.imag();
      const double n2 = fma_add(wr, wr, wi * wi);
      if (OQS_UNLIKELY(!(n2 <= safe_hi2 && n2 >= safe_lo2)))
        return cmplx_cbrt_slow_double(w);
      return cmplx_cbrt_double_normal(wr, wi, std::sqrt(n2));
    }
  else if constexpr (std::is_same_v<cmplx, std::complex<float>> &&
                     is_fast_ieee_cmplx_v<std::complex<double>>)
    {
      const std::complex<double> wd(static_cast<double>(w.real()), static_cast<double>(w.imag()));
      const std::complex<double> rd = cmplx_cbrt(wd);
      return cmplx(static_cast<float>(rd.real()), static_cast<float>(rd.imag()));
    }
  else
    {
      using std::exp;
      using std::log;
      return exp(log(w) / cmplx(3));
    }
}

} // namespace oqs_detail
using namespace std;

template <class ntype, class cmplx> 
class quartic_base_static 
{
  static constexpr int n=4;
public:
  constexpr static int dynamic = false;
  pvector<ntype, 5> coeff;
  pvector<ntype, 5> cmon;
  pvector<cmplx, 5> coeffc;
  pvector<cmplx, 5> cmonc;
  int is_cmplx;

  inline void set_coeff(const pvector<ntype,5>& v)
    {
      is_cmplx = 0;
      for (int i=0; i <= n; ++i)
        coeff.v[i] = v.v[i];
      if (coeff.v[n] == ntype(0.0))
        return;
      cmon.v[n] = ntype(1.0);
      if (coeff.v[n] == ntype(1.0))
        {
          for (int i=0; i < n; ++i)
            cmon.v[i] = coeff.v[i];
        }
      else
        {
          const ntype inv_c4 = ntype(1.0) / coeff.v[n];
          if (isinf(inv_c4) || inv_c4 == ntype(0.0))
            {
              for (int i=0; i < n; ++i)
                cmon.v[i] = coeff.v[i] / coeff.v[n];
            }
          else
            {
              for (int i=0; i < n; ++i)
                cmon.v[i] = coeff.v[i] * inv_c4;
            }
        }
    }
  inline void set_coeff(const pvector<cmplx,5>& v)
    {
      is_cmplx = 1;
      for (int i=0; i <= n; ++i)
        coeffc.v[i] = v.v[i];
      if (coeffc.v[n] == cmplx(0.0))
        return;
      cmonc.v[n] = cmplx(1.0);
      if (coeffc.v[n] == cmplx(1.0))
        {
          for (int i=0; i < n; ++i)
            cmonc.v[i] = coeffc.v[i];
        }
      else
        {
          const cmplx inv_c4 = oqs_detail::cmplx_inv(coeffc.v[n]);
          if (isinf(inv_c4.real()) || isinf(inv_c4.imag()) ||
              isnan(inv_c4.real()) || isnan(inv_c4.imag()) ||
              inv_c4 == cmplx(0.0))
            {
              for (int i=0; i < n; ++i)
                cmonc.v[i] = oqs_detail::cmplx_div(coeffc.v[i], coeffc.v[n]);
            }
          else
            {
              for (int i=0; i < n; ++i)
                cmonc.v[i] = oqs_detail::cmplx_mul(coeffc.v[i], inv_c4);
            }
        }
    }

  quartic_base_static()
    {
       // empty
    }
};
template <class ntype, class cmplx> 
class quartic_base_dynamic 
{
  static constexpr int n=4;
public:
  constexpr static int dynamic = true;
  pvector<ntype> coeff;
  pvector<ntype> cmon;
  pvector<cmplx> cmonc;
  pvector<cmplx> coeffc;
  int is_cmplx;
  quartic_base_dynamic()
    {
      coeff.allocate(5);
      cmon.allocate(5);
      cmonc.allocate(5);
      coeffc.allocate(5);
    }
  inline void set_coeff(const pvector<ntype,-1>& v)
    {
      is_cmplx = 0;
      for (int i=0; i <= n; ++i)
        coeff.v[i] = v.v[i];
      if (coeff.v[n] == ntype(0.0))
        return;
      cmon.v[n] = ntype(1.0);
      if (coeff.v[n] == ntype(1.0))
        {
          for (int i=0; i < n; ++i)
            cmon.v[i] = coeff.v[i];
        }
      else
        {
          const ntype inv_c4 = ntype(1.0) / coeff.v[n];
          if (isinf(inv_c4) || inv_c4 == ntype(0.0))
            {
              for (int i=0; i < n; ++i)
                cmon.v[i] = coeff.v[i] / coeff.v[n];
            }
          else
            {
              for (int i=0; i < n; ++i)
                cmon.v[i] = coeff.v[i] * inv_c4;
            }
        }
    }
  inline void set_coeff(const pvector<cmplx,-1>& v)
    {
      is_cmplx = 1;
      for (int i=0; i <= n; ++i)
        coeffc.v[i] = v.v[i];
      if (coeffc.v[n] == cmplx(0.0))
        return;
      cmonc.v[n] = cmplx(1.0);
      if (coeffc.v[n] == cmplx(1.0))
        {
          for (int i=0; i < n; ++i)
            cmonc.v[i] = coeffc.v[i];
        }
      else
        {
          const cmplx inv_c4 = oqs_detail::cmplx_inv(coeffc.v[n]);
          if (isinf(inv_c4.real()) || isinf(inv_c4.imag()) ||
              isnan(inv_c4.real()) || isnan(inv_c4.imag()) ||
              inv_c4 == cmplx(0.0))
            {
              for (int i=0; i < n; ++i)
                cmonc.v[i] = oqs_detail::cmplx_div(coeffc.v[i], coeffc.v[n]);
            }
          else
            {
              for (int i=0; i < n; ++i)
                cmonc.v[i] = oqs_detail::cmplx_mul(coeffc.v[i], inv_c4);
            }
        }
    }


  ~quartic_base_dynamic() = default;
};

template <class ntype, class cmplx, bool dynamic> using quarticbase = 
typename std::conditional<(dynamic==false), quartic_base_static <ntype, cmplx>,
	 quartic_base_dynamic <ntype, cmplx>>::type;

template <class ntype, class cmplx=complex<ntype>, bool dynamic=false> 
class quartic: public numeric_limits<ntype>, public quarticbase<ntype,cmplx, dynamic> {
  friend struct QuarticTestAccess;
  const int n=4, N=4;
  using quarticbase<ntype,cmplx,dynamic>::coeff;
  using quarticbase<ntype,cmplx,dynamic>::cmon;
  using quarticbase<ntype,cmplx,dynamic>::coeffc;
  using quarticbase<ntype,cmplx,dynamic>::cmonc;
  using quarticbase<ntype,cmplx,dynamic>::is_cmplx;
  using roots_vtype = typename std::conditional<(dynamic==false), pvector<cmplx, 4>,
        pvector<cmplx, -1>>::type;
  using real_roots_vtype = typename std::conditional<(dynamic==false), pvector<ntype, 4>,
        pvector<ntype, -1>>::type;

  const ntype pigr=acos(ntype(-1.0));
  ntype eps05, meps, maxf, maxf2, maxf3, scalfact, cubic_rescal_fact;
  bool check_always_d20;
  int maxdigits;
  ntype goaleps;
  const cmplx I = cmplx(0.0,1.0);
  ntype fact_d0;
  ntype minf2, minf3;

  inline void oqs_quartic_solver(roots_vtype& roots);
  inline void oqs_quartic_solver_cmplx(roots_vtype& roots);      
  inline void oqs_solve_cubic_analytic_depressed_handle_inf(ntype b, ntype c, ntype& sol) const;
  inline void oqs_solve_cubic_analytic_depressed_handle_inf_cmplx(cmplx b, cmplx c, cmplx& sol);
  template <int Caller = 0>
  inline void oqs_solve_cubic_analytic_depressed(ntype b, ntype c, ntype& sol) const;
  inline void oqs_solve_cubic_analytic_depressed_cmplx(cmplx b, cmplx c, cmplx& sol);
  inline void oqs_calc_phi0(ntype a, ntype b, ntype c, ntype d, ntype& phi0, int scaled) const;
  inline void oqs_calc_phi0_cmplx(cmplx a, cmplx b, cmplx c, cmplx d, cmplx& phi0, int scaled);
  inline void oqs_solve_quadratic_safe(ntype a, ntype b, cmplx roots[2]) const;
  inline int oqs_solve_quadratic_real(ntype a, ntype b, ntype roots[2]) const;
  inline int oqs_solve_quadratic_real_safe(ntype a, ntype b, ntype roots[2]) const;
  inline void oqs_solve_quadratic_cmplx_safe(cmplx a, cmplx b, cmplx roots[2]) const;
  OQS_NOINLINE void oqs_deflate_cubic_real(ntype a, ntype b, ntype c, ntype& x1, ntype& p1, ntype& q1) const;
  OQS_NOINLINE void oqs_solve_d0(ntype a, ntype b, ntype c, cmplx roots[4]) const;
  OQS_NOINLINE void oqs_solve_biquadratic(ntype b, ntype d, cmplx roots[4]) const;
  OQS_COLD void oqs_solve_special(ntype a, ntype b, ntype c, ntype d, cmplx roots[4]) const;
  OQS_NOINLINE int oqs_solve_d0_real(ntype a, ntype b, ntype c, ntype roots[4]) const;
  OQS_NOINLINE int oqs_solve_biquadratic_real(ntype b, ntype d, ntype roots[4]) const;
  OQS_COLD int oqs_solve_special_real(ntype a, ntype b, ntype c, ntype d, ntype roots[4]) const;
  OQS_NOINLINE void oqs_solve_d0_cmplx(cmplx a, cmplx b, cmplx c, cmplx roots[4]);
  OQS_NOINLINE void oqs_solve_biquadratic_cmplx(cmplx b, cmplx d, cmplx roots[4]) const;
  OQS_COLD void oqs_solve_special_cmplx(cmplx a, cmplx b, cmplx c, cmplx d, cmplx roots[4]);
  template <bool RealOnly, class RootOut>
  inline typename std::conditional<RealOnly, int, void>::type
  oqs_solve_monic_impl(ntype a, ntype b, ntype c, ntype d, RootOut* roots) const;
  inline int oqs_check_case2_double_real_root(ntype l1, ntype l2, ntype l3, ntype rfact, ntype roots[4]) const
    {
      const ntype l2sq = l2 * l2;
      const ntype q_val = oqs_detail::fma_nsub(l1, l2, l2sq) + l3;
      const ntype q_scale = l2sq + abs(l1 * l2) + abs(l3);
      if (OQS_UNLIKELY(!(isnan(q_val) || isinf(q_val)) &&
                       abs(q_val) <= ntype(64.0) * meps * q_scale))
        {
          const ntype r = -l2 * rfact;
          roots[0] = r;
          roots[1] = r;
          return 2;
        }
      return 0;
    }
  inline ntype oqs_inv_abs(ntype x) const
    {
      ntype ax = abs(x);
      ntype inv = (ax == ntype(0)) ? ntype(1) : (ntype(1) / ax);
      return isinf(inv) ? maxf : inv;
    }
  inline ntype oqs_inv_abs_cmplx(cmplx x) const
    {
      if (x == cmplx(0))
        return ntype(1);
      ntype inv = ntype(1) / oqs_detail::cmplx_abs(x);
      return isinf(inv) ? maxf : inv;
    }
  inline ntype oqs_calc_err_ldlt(ntype b, ntype c, ntype d,
                                 ntype inv_b, ntype inv_c, ntype inv_d,
                                 ntype d2, ntype l1, ntype l2, ntype l3) const;
  inline ntype oqs_calc_err_abcd_cmplx(ntype a, ntype b, ntype c, ntype d,
                                       ntype inv_a, ntype inv_b, ntype inv_c, ntype inv_d,
                                       cmplx aq, cmplx bq, cmplx cq, cmplx dq) const;
  inline ntype oqs_calc_err_d(ntype errmin, ntype d, ntype inv_d, ntype bq, ntype dq) const;
  inline ntype oqs_calc_err_abcd(ntype a, ntype b, ntype c, ntype d,
                                 ntype inv_a, ntype inv_b, ntype inv_c, ntype inv_d,
                                 ntype aq, ntype bq, ntype cq, ntype dq) const;
  inline ntype oqs_calc_err_abc(ntype a, ntype b, ntype c,
                                ntype inv_a, ntype inv_b, ntype inv_c,
                                ntype aq, ntype bq, ntype cq, ntype dq) const;
  inline void NRabcdCCmplx(cmplx a, cmplx b, cmplx c, cmplx d,
                           ntype inv_a, ntype inv_b, ntype inv_c, ntype inv_d,
                           cmplx& AQ, cmplx& BQ, cmplx& CQ, cmplx& DQ);
  inline void NRabcdCCmplx(cmplx a, cmplx b, cmplx c, cmplx d, cmplx& AQ, cmplx& BQ, cmplx& CQ, cmplx& DQ);
  OQS_ALWAYS_INLINE void oqs_NRabcd(ntype a, ntype b, ntype c, ntype d,
                         ntype inv_a, ntype inv_b, ntype inv_c, ntype inv_d,
                         ntype& AQ, ntype& BQ, ntype& CQ, ntype& DQ) const;
  inline void oqs_NRabcd(ntype a, ntype b, ntype c, ntype d, ntype& AQ, ntype& BQ, ntype& CQ, ntype& DQ) const;
  inline void oqs_solve_quadratic(ntype a, ntype b, cmplx roots[2]) const;
  inline ntype oqs_calc_err_ldlt_cmplx(cmplx b, cmplx c, cmplx d,
                                       ntype inv_b, ntype inv_c, ntype inv_d,
                                       cmplx d2, cmplx l1, cmplx l2, cmplx l3)
    {
      /* Eqs. (29) and (30) in the manuscript */
      const cmplx d2l2 = oqs_detail::cmplx_mul(d2, l2);
      ntype sum = oqs_detail::cmplx_abs((d2 + oqs_detail::cmplx_sqr(l1) + oqs_detail::cmplx_scale(l3, ntype(2.0))) - b) * inv_b;
      sum += oqs_detail::cmplx_abs(oqs_detail::cmplx_scale(d2l2 + oqs_detail::cmplx_mul(l1, l3), ntype(2.0)) - c) * inv_c;
      sum += oqs_detail::cmplx_abs((oqs_detail::cmplx_mul(d2l2, l2) + oqs_detail::cmplx_sqr(l3)) - d) * inv_d;
      return sum;
    }
  inline ntype oqs_calc_err_abc_cmplx(cmplx a, cmplx b, cmplx c,
                                      ntype inv_a, ntype inv_b, ntype inv_c,
                                      cmplx aq, cmplx bq, cmplx cq, cmplx dq)
    {
      /* Eqs. (48)-(51) in the manuscript */
      ntype sum = oqs_detail::cmplx_abs((oqs_detail::cmplx_mul(bq, cq) + oqs_detail::cmplx_mul(aq, dq)) - c) * inv_c;
      sum += oqs_detail::cmplx_abs((bq + oqs_detail::cmplx_mul(aq, cq) + dq) - b) * inv_b;
      sum += oqs_detail::cmplx_abs((aq + cq) - a) * inv_a;
      return sum;
    }

  inline ntype oqs_calc_err_d_ccmplx(ntype errmin, cmplx d, ntype inv_d, cmplx bq, cmplx dq)
    {
      /* Eqs. (68) and (69) in the manuscript */
      return oqs_detail::cmplx_abs(oqs_detail::cmplx_mul(bq, dq) - d) * inv_d + errmin;
    }

  inline ntype oqs_calc_err_abcd_ccmplx(cmplx a, cmplx b, cmplx c, cmplx d,
                                        ntype inv_a, ntype inv_b, ntype inv_c, ntype inv_d,
                                        cmplx aq, cmplx bq, cmplx cq, cmplx dq)
    {
      /* Eqs. (68) and (69) in the manuscript */
      ntype sum = oqs_detail::cmplx_abs(oqs_detail::cmplx_mul(bq, dq) - d) * inv_d;
      sum += oqs_detail::cmplx_abs((oqs_detail::cmplx_mul(bq, cq) + oqs_detail::cmplx_mul(aq, dq)) - c) * inv_c;
      sum += oqs_detail::cmplx_abs((bq + oqs_detail::cmplx_mul(aq, cq) + dq) - b) * inv_b;
      sum += oqs_detail::cmplx_abs((aq + cq) - a) * inv_a;
      return sum;
    }

public:

  void set_fact_d0(ntype K)
    {
      fact_d0 = K;
    }

  void show(void)
    {
      show(NULL);
    }

  void set_show_digits(int p)
    {
      maxdigits=p;
    }
  void show(const char* str)
    {
      int i;
      if (str!=NULL)
        cout <<  str;
      for (i=n; i >= 0; i--)
        {
          if (coeff[i] > 0)
            {
              if (i < n)
                cout << "+";
            }
          else
            { 
              cout << "-";
            }
          if (i==0)
            cout << setprecision(maxdigits) << abs(coeff[i]);
          else if (i > 0 && abs(coeff[i]) != 1.0)
            cout << setprecision(maxdigits) << abs(coeff[i])<< "*";

          if ( i > 1)
            {
              cout << "x^" << i;
            }
          else if (i==1)
            cout << "x";
        }
      cout << "\n";
    }
  cmplx evalpoly(cmplx x)
    {
      // evaluate polynomail via Horner's formula 
      cmplx bn=cmplx(0.0);
      if (is_cmplx == 0)
        {
          for (int i=n; i >= 0; i--)
            {
              bn = cmplx(cmon[i]) + bn*x;
            }
        }
      else
        {
          for (int i=n; i >= 0; i--)
            {
              bn = cmonc[i] + bn*x;
            }
        }

      return bn;
    }
  cmplx evaldpoly(cmplx x)
    {
      // evaluate first derivative of polynomial via Horner's formula 
      cmplx bn=cmplx(0.0);
      if (is_cmplx == 0)
        {
          for (int i=n-1; i >= 0; i--)
            {
              bn = cmplx(ntype(i+1)*cmon[i+1]) + bn*x;
            }
        }
      else
        {
          for (int i=n-1; i >= 0; i--)
            {
              bn = cmplx(ntype(i+1))*cmonc[i+1] + bn*x;
            }
        }
      return bn;
    }
  cmplx evalddpoly(cmplx x)
    {
      // evaluate second derivative of polynomial via Horner's formula 
      cmplx bn=cmplx(0.0);
      if (n == 1)
        return cmplx(0.0);
      if (is_cmplx == 0)
        {
          for (int i=n-2; i >= 0; i--)
            {
              bn = cmplx(ntype((i+2)*(i+1))*cmon[i+2]) + bn*x;
            }
        }
      else
        {
          for (int i=n-2; i >= 0; i--)
            {
              bn = cmplx(ntype((i+2)*(i+1)))*cmonc[i+2] + bn*x;
            }
        }
      return bn;
    }

  ntype evalpoly(ntype x)
    {
      // evaluate polynomail via Horner's formula 
      if (is_cmplx)
        {
          cout << "[evalpoly] for a complex polynomial argument must be a complex number";
          return 0.0;
        }
      ntype bn=0.0;
      for (int i=n; i >= 0; i--)
        {
          bn = cmon[i] + bn*x;
        }
      return bn;
    }

  ntype evaldpoly(ntype x)
    {
      // evaluate first derivative of polynomail via Horner's formula 
      ntype bn=0.0;
      if (is_cmplx)
        {
          cout << "[evaldpoly] for a complex polynomial argument must be a complex number";
          return 0.0;
        }

      for (int i=n-1; i >= 0; i--)
        {
          bn = (i+1)*cmon[i+1] + bn*x;
        }
      return bn;
    }
  ntype evalddpoly(ntype x)
    {
      // evaluate second derivative of polynomail via Horner's formula 
      ntype bn=0.0;
      if (is_cmplx)
        {
          cout << "[evalddpoly] for a complex polynomial argument must be a complex number";
          return 0.0;
        }

      if (n == 1)
        return 0;
      for (int i=n-2; i >= 0; i--)
        {
          bn = (i+2)*(i+1)*cmon[i+2] + bn*x;
        }
      return bn;
    }
  inline void solve_monic(ntype a, ntype b, ntype c, ntype d, cmplx roots[4]) const;
  inline void solve_monic(ntype a, ntype b, ntype c, ntype d, roots_vtype& roots) const
    {
      solve_monic(a, b, c, d, &roots[0]);
    }
  inline int solve_monic_real(ntype a, ntype b, ntype c, ntype d, ntype roots[4]) const;
  inline int solve_monic_real(ntype a, ntype b, ntype c, ntype d, real_roots_vtype& roots) const
    {
      return solve_monic_real(a, b, c, d, &roots[0]);
    }
  inline int find_real_roots(ntype roots[4])
    {
      if (is_cmplx == -1)
        {
          cout << "[ERROR] You have to set the quartic coefficients with set_coeff method first!\n";
          exit(-1);
        }
      else if (is_cmplx != 0)
        {
          cout << "[find_real_roots] for a complex polynomial use find_roots instead!\n";
          return 0;
        }
      if (coeff[4] == ntype(0.0))
        {
          cout << "That's not a quartic!\n";
          return 0;
        }
      return solve_monic_real(cmon[3], cmon[2], cmon[1], cmon[0], roots);
    }
  inline int find_real_roots(real_roots_vtype& roots)
    {
      return find_real_roots(&roots[0]);
    }
  inline void find_roots(roots_vtype& roots)
    {
      if (is_cmplx == -1)
        {
          cout << "[ERROR] You have to set the quartic coefficients with set_coeff method first!\n";
          exit(-1);
        }
      else if (is_cmplx == 0)
        {
          oqs_quartic_solver(roots);
        }
      else
        {
          oqs_quartic_solver_cmplx(roots);
        }
    }
  // get machine precision for "ntype" type (ntype can float, double, long double)
  ntype epsilon()
    {
      return numeric_limits<ntype>::epsilon(); 
    }

  void set_check_always_d20(bool b)
    {
      check_always_d20 = b;
    }

  ntype getmax()
    {
      return numeric_limits<ntype>::max();
    }
  void init_const(void)
    {
      meps = epsilon();
      // cout << setprecision(50) << "meps=" << meps << "\n";
      eps05 = pow(numeric_limits<ntype>::epsilon(),0.5);
      maxf= getmax();
      //cout << setprecision(50) << "maxf=" << maxf << "\n";
      maxdigits = (numeric_limits<ntype>::digits10)-1;
      //cout << "numeric digits=" << maxdigits << "\n";
      maxf2 = pow(maxf,0.5)/10.0;
      maxf3 = pow(maxf,1.0/3.0)/10.0;
      const ntype minf = numeric_limits<ntype>::min();
      if (minf > ntype(0.0))
        {
          minf2 = pow(minf, 0.5) * ntype(10.0);
          minf3 = pow(minf, 1.0 / 3.0) * ntype(10.0);
        }
      else
        {
          minf2 = ntype(0.0);
          minf3 = ntype(0.0);
        }
      scalfact = pow(maxf,1.0/4.0)/1.618034;
      cubic_rescal_fact = pow(maxf, 1.0/3.0)/1.618034;
      goaleps=numeric_limits<ntype>::epsilon();   
      is_cmplx=-1;
      check_always_d20 = false;
      fact_d0 = eps05;
      //cout << setprecision(16) << "fact_d0=" << fact_d0 << "\n";
    }

  quartic() 
    {
      init_const();
    }
};
// quartics with OQS
template <class ntype, class cmplx, bool dynamic> void quartic<ntype,cmplx,dynamic>::oqs_solve_cubic_analytic_depressed_handle_inf(ntype b, ntype c, ntype& sol) const
{
 /* find analytically the dominant root of a depressed cubic x^3+b*x+c 
  * where coefficients b and c are large (see sec. 2.2 in the manuscript) */ 
  ntype Q, R, theta, A, B, QR, QRSQ, KK, sqrtQ, RQ;;
  const ntype PI2=pigr/2.0, TWOPI=2.0*pigr;
#ifdef FAST_MATH
  ntype rq3;
#endif
  Q = -b/3.0;
  R = 0.5*c;
  if (R==0)
    {
      if (b <= 0)
	{
	  sol=sqrt(-b);
	}
      else
	{
	  sol=0;
	}
      return;
    }
  
  if (abs(Q) < abs(R))
    {
      QR=Q/R;
      QRSQ=QR*QR; 
      KK=oqs_detail::fma_nsub(Q, QRSQ, ntype(1.0));
    }
  else
    {
      RQ = R/Q;
      KK = copysign((ntype)1.0,Q)*oqs_detail::fma_sub(RQ, RQ/Q, ntype(1.0));
    }

  if (KK < 0.0)
    {
      sqrtQ=sqrt(Q);
#ifdef FAST_MATH
      // se si use -Ofast rq3 può essere >1 o < -1 di quantità minori di machine epsilon 
      // causando dei NaN
      rq3 = (R/abs(Q))/sqrtQ;
      if (rq3 > 1.0)
        theta = 0.0;
      else if (rq3 < -1.0)
        theta  = pigr;
      else
        theta = acos(rq3);
#else
      theta = acos((R/abs(Q))/sqrtQ);
#endif
      if (theta < PI2) 
	sol = -2.0*sqrtQ*cos(theta/3.0);
      else 
	sol = -2.0*sqrtQ*cos((theta+TWOPI)/3.0);
    }
  else
    {
      if (abs(Q) < abs(R))
	A = -copysign((ntype)1.0,R)*cbrt(abs(R)*(1.0+sqrt(KK)));
      else
	{
	  A = -copysign((ntype)1.0,R)*cbrt(abs(R)+sqrt(abs(Q))*abs(Q)*sqrt(KK));
	}
      if (A==0.0)
	B=0.0;
      else
	B = Q/A;
      if (Q < ntype(0.0) && A != ntype(0.0))
        {
          // Avoid catastrophic cancellation in A + B when Q < 0 (A and B have opposite signs):
          // (A + B)(A^2 - AB + B^2) = A^3 + B^3 = -c, with AB = Q and all denominator terms > 0.
          ntype denom = oqs_detail::fma_add(A, A, oqs_detail::fma_add(B, B, -Q));
          if (isinf(denom))
            sol = (-c/ntype(3.0)) / ((A/ntype(3.0))*A - Q/ntype(3.0) + (B/ntype(3.0))*B);
          else
            sol = -c / denom;
        }
      else
        sol = A+B;
    }
}

template <class ntype, class cmplx, bool dynamic> void quartic<ntype,cmplx, dynamic>::oqs_solve_cubic_analytic_depressed_handle_inf_cmplx(cmplx b, cmplx c, cmplx& sol)
{
  /* find analytically the dominant root of a depressed cubic x^3+b*x+c 
   * where coefficients b and c are large (see sec. 2.2 in the manuscript) */ 
  cmplx asol[3], ApB, AmB, Q, R, A, B, QR, QRSQ, KK, RQ;
  const ntype PI2=pigr/2.0, TWOPI=2.0*pigr;
  ntype theta, sqrtQr, Ar, Br, QRr, QRSQr, KKr, RQr;
  const ntype sqrt3=sqrt(ntype(3.0))/ntype(2.0);
  int arereal=0;
  Q = oqs_detail::cmplx_div_real(-b, ntype(3.0));
  R = oqs_detail::cmplx_scale(c, ntype(0.5));
  if (R==cmplx(0))
    {
      sol=oqs_detail::cmplx_sqrt(-b);
      return;
    }
  if (Q.imag()==0 && R.imag()==0)
    {
      arereal=1;
    }
  else
    {
      arereal=0;
    }
  if (arereal)
    {
      if (abs(Q.real()) < abs(R.real()))
        {
          QRr=Q.real()/R.real();
          QRSQr=QRr*QRr; 
          KKr=ntype(1.0) - Q.real()*QRSQr;
        }
      else
        {
          RQr = R.real()/Q.real();
          KKr = copysign(ntype(1.0),ntype(Q.real()))*(RQr*RQr/Q.real()-ntype(1.0));
        }

      if (KKr < ntype(0.0))
        {
          sqrtQr=sqrt(Q.real());
          theta = acos((R.real()/abs(Q.real()))/sqrtQr);
          if (theta < PI2) 
            sol = -ntype(2.0)*sqrtQr*cos(theta/ntype(3.0));
          else 
            sol = -ntype(2.0)*sqrtQr*cos((theta+TWOPI)/ntype(3.0));
        }
      else
        {
          if (abs(Q.real()) < abs(R.real()))
            Ar = -copysign(ntype(1.0),ntype(R.real()))*cbrt(abs(R.real())*(ntype(1.0)+sqrt(KKr)));
          else
            {
              Ar = -copysign(ntype(1.0),ntype(R.real()))*cbrt(abs(R.real())+sqrt(abs(Q.real()))*abs(Q.real())*sqrt(KKr));
            }
          if (Ar==ntype(0.0))
            Br=ntype(0.0);
          else
            Br = Q.real()/Ar;
          if (Q.real() < ntype(0.0) && Ar != ntype(0.0))
            {
              ntype denom = Ar*Ar - Q.real() + Br*Br;
              if (isinf(denom))
                sol = (-c.real()/ntype(3.0)) / ((Ar/ntype(3.0))*Ar - Q.real()/ntype(3.0) + (Br/ntype(3.0))*Br);
              else
                sol = -c.real() / denom;
            }
          else
            sol = Ar+Br;
        }
    }
  else
    {
      if (oqs_detail::cmplx_abs_gt(R, Q))
        {
          QR=oqs_detail::cmplx_div(Q, R);
          QRSQ=oqs_detail::cmplx_sqr(QR); 
          KK=cmplx(ntype(1.0)) - oqs_detail::cmplx_mul(Q, QRSQ);
          cmplx sKK = oqs_detail::cmplx_sqrt(KK);
          cmplx w1 = (sKK.real() >= ntype(0.0)) ? (cmplx(ntype(1.0)) + sKK) : (cmplx(ntype(1.0)) - sKK);
          A = -oqs_detail::cmplx_mul(oqs_detail::cmplx_cbrt(R), oqs_detail::cmplx_cbrt(w1));
        }
      else
        {
          // Avoid overflowing Q^3: factor (R +- sqrt(R^2 - Q^3))^(1/3) = sqrt(Q) * (r_scaled +- sqrt(KK))^(1/3)
          // where r_scaled = (R/Q)/sqrt(Q) and KK = (R/Q)^2/Q - 1 are O(1).
          RQ = oqs_detail::cmplx_div(R, Q);
          cmplx sqrtQ = oqs_detail::cmplx_sqrt(Q);
          cmplx r_scaled = oqs_detail::cmplx_div(RQ, sqrtQ);
          KK = oqs_detail::cmplx_mul(RQ, oqs_detail::cmplx_div(RQ, Q)) - cmplx(ntype(1.0));
          cmplx sKK = oqs_detail::cmplx_sqrt(KK);
          const ntype dot = oqs_detail::fma_add(r_scaled.real(), sKK.real(), r_scaled.imag() * sKK.imag());
          cmplx w1 = (dot >= ntype(0.0)) ? (r_scaled + sKK) : (r_scaled - sKK);
          A = -oqs_detail::cmplx_mul(sqrtQ, oqs_detail::cmplx_cbrt(w1));
        }
      if (A==cmplx(0.0))
        B=cmplx(0.0);
      else
        B = oqs_detail::cmplx_div(Q, A);
      ApB=A+B;
      AmB=A-B;
      asol[0] = ApB; /* this is always largest root even if A=B */
      const cmplx half_ApB = oqs_detail::cmplx_scale(ApB, ntype(-0.5));
      cmplx i_s3_AmB;
      if constexpr (oqs_detail::is_fast_ieee_cmplx_v<cmplx>)
        i_s3_AmB = cmplx(-sqrt3 * AmB.imag(), sqrt3 * AmB.real());
      else
        i_s3_AmB = I * cmplx(sqrt3) * AmB;
      asol[1] = half_ApB + i_s3_AmB;
      asol[2] = half_ApB - i_s3_AmB;
      sol=asol[0];
      if (oqs_detail::cmplx_abs_gt(asol[1], sol))
        sol=asol[1];
      if (oqs_detail::cmplx_abs_gt(asol[2], sol))
        sol=asol[2];
    }
}
template <class ntype, class cmplx, bool dynamic> void quartic<ntype,cmplx, dynamic>::oqs_solve_cubic_analytic_depressed_cmplx(cmplx b, cmplx c, cmplx& sol)
{
  /* find analytically the dominant root of a depressed cubic x^3+b*x+c 
   * (see sec. 2.2 in the manuscript) */ 
  cmplx K, Q, R, Q3, R2, A, B, asol[3], ApB, AmB;
  ntype sqrt3;
  if constexpr (std::is_same_v<ntype, double>)
    sqrt3 = 0.86602540378443864676372317075294;
  else if constexpr (std::is_same_v<ntype, float>)
    sqrt3 = 0.86602540378443864676f;
  else
    sqrt3 = sqrt(ntype(3.0)) / ntype(2.0);
  if constexpr (oqs_detail::is_fast_ieee_cmplx_v<cmplx>)
    Q = oqs_detail::cmplx_scale(b, -ntype(1.0) / ntype(3.0));
  else
    Q = oqs_detail::cmplx_div_real(-b, ntype(3.0));
  R = oqs_detail::cmplx_scale(c, ntype(0.5));
  if (OQS_UNLIKELY(abs(Q.real()) + abs(Q.imag()) > maxf3 ||
                   abs(R.real()) + abs(R.imag()) > maxf2))
    {
      if (oqs_detail::cmplx_abs(Q) > maxf3 || oqs_detail::cmplx_abs(R) > maxf2)
        {
          oqs_solve_cubic_analytic_depressed_handle_inf_cmplx(b, c, sol);
          return;
        }
    }
  if (OQS_UNLIKELY(Q.imag()==ntype(0) && R.imag()==ntype(0)))
    {
      ntype solr = ntype(0);
      oqs_solve_cubic_analytic_depressed(b.real(), c.real(), solr);
      sol = cmplx(solr, ntype(0));
      return;
    }
  Q3 = oqs_detail::cmplx_mul(oqs_detail::cmplx_sqr(Q), Q);
  R2 = oqs_detail::cmplx_sqr(R);
  K = oqs_detail::cmplx_sqrt(R2 - Q3);
  const ntype dot = oqs_detail::fma_add(R.real(), K.real(), R.imag() * K.imag());
  const cmplx w = (dot >= ntype(0.0)) ? (R + K) : (R - K);
  A = -oqs_detail::cmplx_cbrt(w);
  if (A==cmplx(0.0))
    B=cmplx(0.0);
  else
    B = oqs_detail::cmplx_div(Q, A);
  ApB=A+B;
  AmB=A-B;
  asol[0] = ApB; /* this is always largest root even if A=B */
  const cmplx half_ApB = oqs_detail::cmplx_scale(ApB, ntype(-0.5));
  cmplx i_s3_AmB;
  if constexpr (oqs_detail::is_fast_ieee_cmplx_v<cmplx>)
    i_s3_AmB = cmplx(-sqrt3 * AmB.imag(), sqrt3 * AmB.real());
  else
    i_s3_AmB = I * cmplx(sqrt3) * AmB;
  asol[1] = half_ApB + i_s3_AmB;
  asol[2] = half_ApB - i_s3_AmB;
  sol=asol[0];
  if (oqs_detail::cmplx_abs_gt(asol[1], sol))
    sol=asol[1];
  if (oqs_detail::cmplx_abs_gt(asol[2], sol))
    sol=asol[2];
}


template <class ntype, class cmplx, bool dynamic>
template <int Caller>
void quartic<ntype,cmplx,dynamic>::oqs_solve_cubic_analytic_depressed(ntype b, ntype c, ntype& sol) const
{
  /* find analytically the dominant root of a depressed cubic x^3+b*x+c 
   * (see sec. 2.2 in the manuscript) */ 
  ntype Q, R, A, B;
  Q = -b/3.0;
  R = 0.5*c;
  // these number could be made larger for long double */
  if (abs(Q) > maxf3 || abs(R) > maxf2)
    {
      oqs_solve_cubic_analytic_depressed_handle_inf(b, c, sol);
      return;
    }
  const ntype Q2 = Q * Q;
  ntype disc;
  if constexpr (oqs_detail::has_hw_fma_v<ntype>)
    {
      const ntype q2_err = std::fma(Q, Q, -Q2);
      disc = std::fma(-q2_err, Q, oqs_detail::diff_of_products(R, R, Q2, Q));
    }
  else
    {
      disc = R * R - Q2 * Q;
    }
  if (disc < ntype(0.0))
    {
      if constexpr (std::is_same_v<ntype, double>)
        {
          const double sqrtQ = std::sqrt(Q);
          double t = std::abs(R) / (Q * sqrtQ);
          if (t > 1.0)
            t = 1.0;
          const double f = oqs_detail::fast_cos_acos3_poly(t);
          sol = -std::copysign(2.0, R) * sqrtQ * f;
        }
      else
        {
          const ntype Q3 = Q2 * Q;
          ntype theta;
#ifdef FAST_MATH
          // if one uses -Ofast rq3 can be > 1 o < -1 
          // causing NaN
          ntype rq3 = R/sqrt(Q3);
          if (rq3 > 1.0)
            theta = 0.0;
          else if (rq3 < -1.0)
            theta  = pigr;
          else
            theta = acos(rq3);
#else
          theta = acos(R/sqrt(Q3));
#endif
          ntype sqrtQ = -2.0*sqrt(Q);
          if (theta < pigr/2.0) 
            sol = sqrtQ*cos(theta/3.0);
          else 
            sol = sqrtQ*cos((theta+2.0*pigr)/3.0);
        }
    }
  else
    {
      if constexpr (std::is_same_v<ntype, double> &&
                    std::numeric_limits<double>::is_iec559 &&
                    sizeof(double) == 8)
        {
          const double arg = std::abs(R) + std::sqrt(disc);
          A = -std::copysign(1.0, R) * oqs_detail::fast_cbrt_nonneg(arg);
        }
      else
        {
          A = -copysign((ntype)1.0,R)*cbrt(abs(R) + sqrt(disc));
        }
      if (A==0.0)
	B=0.0;
      else
	B = Q/A;
      if (Q < ntype(0.0) && A != ntype(0.0))
        sol = -c / oqs_detail::fma_add(A, A, oqs_detail::fma_add(B, B, -Q));
      else
        sol = A+B; /* this is always largest root even if A=B */
    }
}
template <class ntype, class cmplx, bool dynamic> void quartic<ntype,cmplx, dynamic>::oqs_calc_phi0_cmplx(cmplx a, cmplx b, cmplx c, cmplx d, cmplx& phi0, int scaled)
{
  /* find phi0 as the dominant root of the depressed and shifted cubic 
   * in eq. (79) (see also the discussion in sec. 2.2 of the manuscript) */
  cmplx rmax, g,h,gg,hh,aq,bq,cq,dq,s,diskr, sp, sm;
  cmplx xxx, gx, x, xold, f, fold, df, xsq;
  cmplx ggss, hhss, dqss, aqs, bqs, cqs;
  ntype rfact, rfactsq;
  ntype maxtt, diskrr;
  int iter;

  /* eq. (87) */ 
  if (a.imag()==ntype(0) && b.imag()==ntype(0))
    {
      diskrr=oqs_detail::fma_sub(ntype(9.0)*a.real(), a.real(), ntype(24.0)*b.real());                    
      if(diskrr > ntype(0.0))
        { 
          diskrr=sqrt(diskrr);
          if(a.real() > ntype(0.0))
            s=-ntype(2.0)*b.real()/(ntype(3.0)*a.real()+diskrr);                     
          else
            s=-ntype(2.0)*b.real()/(ntype(3.0)*a.real()-diskrr);                      
        }
      else
        {      
          s=-a.real()/ntype(4.0);                                    
        }
    }
  else
    {
      diskr=oqs_detail::cmplx_sqrt(oqs_detail::cmplx_scale(oqs_detail::cmplx_sqr(a), ntype(9.0)) -
                                   oqs_detail::cmplx_scale(b, ntype(24.0)));                    
      const cmplx m3a = oqs_detail::cmplx_scale(a, ntype(-3.0));
      sp = m3a+diskr;
      sm = m3a-diskr;
      s = oqs_detail::cmplx_div(oqs_detail::cmplx_scale(b, ntype(2.0)),
                                oqs_detail::cmplx_abs_gt(sp, sm) ? sp : sm);
    }
  /* eqs. (83) */
  aq=a+oqs_detail::cmplx_scale(s, ntype(4.0));                                      
  bq=b+oqs_detail::cmplx_mul(oqs_detail::cmplx_scale(s, ntype(3.0)),
                             a+oqs_detail::cmplx_scale(s, ntype(2.0)));                              
  cq=c+oqs_detail::cmplx_mul(s, oqs_detail::cmplx_scale(b, ntype(2.0)) +
                                oqs_detail::cmplx_mul(s, oqs_detail::cmplx_scale(a, ntype(3.0)) +
                                                         oqs_detail::cmplx_scale(s, ntype(4.0))));                      
  dq=d+oqs_detail::cmplx_mul(s, c+oqs_detail::cmplx_mul(s, b+oqs_detail::cmplx_mul(s, a+s)));                      
  if constexpr (oqs_detail::is_fast_ieee_cmplx_v<cmplx>)
    gg=oqs_detail::cmplx_scale(oqs_detail::cmplx_sqr(bq), ntype(1.0) / ntype(9.0));
  else
    gg=oqs_detail::cmplx_div_real(oqs_detail::cmplx_sqr(bq), ntype(9.0));
  hh=oqs_detail::cmplx_mul(aq, cq);      
  g=hh-oqs_detail::cmplx_scale(dq, ntype(4.0))-oqs_detail::cmplx_scale(gg, ntype(3.0)); /* eq. (85) */                             
  {
    const cmplx hnum = oqs_detail::cmplx_mul(oqs_detail::cmplx_scale(dq, ntype(8.0))+hh-oqs_detail::cmplx_scale(gg, ntype(2.0)), bq);
    const cmplx hterm = oqs_detail::is_fast_ieee_cmplx_v<cmplx>
                            ? oqs_detail::cmplx_scale(hnum, ntype(1.0) / ntype(3.0))
                            : oqs_detail::cmplx_div_real(hnum, ntype(3.0));
    h = hterm - oqs_detail::cmplx_sqr(cq) - oqs_detail::cmplx_mul(dq, oqs_detail::cmplx_sqr(aq)); /* eq. (86) */
  }
  oqs_solve_cubic_analytic_depressed_cmplx(g, h, rmax);
  if (OQS_UNLIKELY(isnan(rmax.real()) || isinf(rmax.real()) ||
                   isnan(rmax.imag()) || isinf(rmax.imag())))
    {
      oqs_solve_cubic_analytic_depressed_handle_inf_cmplx(g, h, rmax);
      if ((isnan(rmax.real()) || isinf(rmax.real())||
           isnan(rmax.imag()) || isinf(rmax.imag())) && scaled)
        {
          // try harder: rescale also the depressed cubic if quartic has been already rescaled
          rfact = cubic_rescal_fact;
          rfactsq = rfact*rfact;
          dqss = oqs_detail::cmplx_div_real(dq, rfactsq);
          aqs = oqs_detail::cmplx_div_real(aq, rfact);
          bqs = oqs_detail::cmplx_div_real(bq, rfact);
          cqs = oqs_detail::cmplx_div_real(cq, rfact);
          ggss=oqs_detail::cmplx_div_real(oqs_detail::cmplx_sqr(bqs), ntype(9.0));
          hhss=oqs_detail::cmplx_mul(aqs, cqs);  
          g=hhss-oqs_detail::cmplx_scale(dqss, ntype(4.0))-oqs_detail::cmplx_scale(ggss, ntype(3.0));                       
          h=oqs_detail::cmplx_div_real(oqs_detail::cmplx_mul(oqs_detail::cmplx_scale(dqss, ntype(8.0))+hhss-oqs_detail::cmplx_scale(ggss, ntype(2.0)), bqs), ntype(3.0))
            - oqs_detail::cmplx_mul(cqs, oqs_detail::cmplx_div_real(cqs, rfact))
            - oqs_detail::cmplx_mul(oqs_detail::cmplx_div_real(dq, rfact), oqs_detail::cmplx_sqr(aqs)); 
          oqs_solve_cubic_analytic_depressed_cmplx(g, h, rmax);
          if (isnan(rmax.real()) || isinf(rmax.real())||
              isnan(rmax.imag()) || isinf(rmax.imag()))
            {
              oqs_solve_cubic_analytic_depressed_handle_inf_cmplx(g, h, rmax);
            }
          rmax = oqs_detail::cmplx_scale(rmax, rfact);
        }
    }
  /* Newton-Raphson used to refine phi0 (see end of sec. 2.2 in the manuscript) */
  x = rmax;
  xsq=oqs_detail::cmplx_sqr(x);
  xxx=oqs_detail::cmplx_mul(x, xsq);
  gx=oqs_detail::cmplx_mul(g, x);
  f = oqs_detail::cmplx_mul(x, xsq + g) + h;
  const ntype axxx = oqs_detail::cmplx_abs(xxx);
  const ntype agx = oqs_detail::cmplx_abs(gx);
  const ntype ah = oqs_detail::cmplx_abs(h);
  maxtt = (axxx > agx) ? axxx : agx;
  if (ah > maxtt)
    maxtt = ah;
  if (oqs_detail::cmplx_abs(f) > meps*maxtt)
    {
      for (iter=0; iter < 8; iter++)
        {   
          df = oqs_detail::cmplx_scale(xsq, ntype(3.0)) + g;
          if (df==cmplx(0))
            {
              break;
            }
          xold = x;
          x -= oqs_detail::cmplx_div(f, df);
          fold = f;
          xsq = oqs_detail::cmplx_sqr(x);
          f = oqs_detail::cmplx_mul(x, xsq + g) + h;
          if (f==cmplx(0))
            {
              break;
            } 

          if (!oqs_detail::cmplx_abs_gt(fold, f))
            {
              x = xold;
              break;
            }
        }
    }
  phi0 = x;
}
template <class ntype, class cmplx, bool dynamic> void quartic<ntype, cmplx, dynamic>::oqs_calc_phi0(ntype a, ntype b, ntype c, ntype d, ntype& phi0, int scaled) const
{
  /* find phi0 as the dominant root of the depressed and shifted cubic 
   * in eq. (64) (see also the discussion in sec. 2.2 of the manuscript) */
  ntype rmax, g,h,gg,hh,aq,bq,cq,dq,s,diskr;
  ntype maxtt, xxx, gx, x, xold, f, fold, df, xsq;
  ntype ggss, hhss, dqss, aqs, bqs, cqs, rfact, rfactsq; 
  int iter;

  if constexpr (oqs_detail::has_hw_fma_v<ntype>)
    {
      const ntype a2 = a * a;
      const ntype a2_lo = std::fma(a, a, -a2);
      diskr = ntype(3.0) * std::fma(ntype(3.0), a2_lo, std::fma(ntype(3.0), a2, ntype(-8.0) * b));
    }
  else
    {
      diskr=9.0*a*a-24.0*b;                    
    }
  /* eq. (67) */
  if(diskr > 0.0)
    { 
      diskr=sqrt(diskr);
      if(a > 0.0)
	s=-2.0*b/(3.0*a+diskr);                     
      else
	s=-2.0*b/(3.0*a-diskr);                      
    }
  else
    {      
      s=-a/4.0;                                    
    }
  /* eqs. (63) */
  aq=oqs_detail::fma_add(ntype(4.0), s, a);                                      
  bq=oqs_detail::fma_add(ntype(3.0)*s, oqs_detail::fma_add(ntype(2.0), s, a), b);                              
  cq=oqs_detail::fma_add(s, oqs_detail::fma_add(s, oqs_detail::fma_add(ntype(4.0), s, ntype(3.0)*a), ntype(2.0)*b), c);                      
  dq=oqs_detail::fma_add(s, oqs_detail::fma_add(s, oqs_detail::fma_add(s, a+s, b), c), d);                      
  gg=bq*bq/9.0;
  hh=aq*cq;     
  g=oqs_detail::fma_sub(aq, cq, ntype(4.0)*dq) - ntype(3.0)*gg;                       /* eq. (60) */  
  h=oqs_detail::fma_add(ntype(8.0), dq, hh - ntype(2.0)*gg)*bq/ntype(3.0)
    - oqs_detail::sum_of_products(cq, cq, dq*aq, aq); /* eq. (61) */          
  oqs_solve_cubic_analytic_depressed(g, h, rmax);
  if (isnan(rmax) || isinf(rmax))
    {
      oqs_solve_cubic_analytic_depressed_handle_inf(g, h, rmax);
      if ((isnan(rmax) || isinf(rmax)) && scaled)
	{
	  // try harder: rescale also the depressed cubic if quartic has been already rescaled
	  rfact = cubic_rescal_fact; 
	  rfactsq = rfact*rfact;
	  dqss = dq/rfactsq;
	  aqs = aq/rfact;
	  bqs = bq/rfact;
	  cqs = cq/rfact;
	  ggss=bqs*bqs/9.0;
	  hhss=aqs*cqs;   
	  g=oqs_detail::fma_sub(aqs, cqs, ntype(4.0)*dqss) - ntype(3.0)*ggss;                       
	  h=oqs_detail::fma_add(ntype(8.0), dqss, hhss - ntype(2.0)*ggss)*bqs/ntype(3.0)
	    - oqs_detail::sum_of_products(cqs, cqs/rfact, (dq/rfact)*aqs, aqs); 
	  oqs_solve_cubic_analytic_depressed(g, h, rmax);
	  if (isnan(rmax) || isinf(rmax))
	    {
	      oqs_solve_cubic_analytic_depressed_handle_inf(g, h, rmax);
	    }
	  rmax *= rfact;
	}
    }
  /* Newton-Raphson used to refine phi0 (see end of sec. 2.2 in the manuscript) */
  x = rmax;
  xsq=x*x;
  xxx=x*xsq;
  gx=g*x;
  f = oqs_detail::fma_add(x, xsq + g, h);
  if (abs(xxx) > abs(gx))
    maxtt = abs(xxx);
  else
    maxtt = abs(gx);
  if (abs(h) > maxtt)
    maxtt = abs(h);

  if (abs(f) > meps*maxtt)
    {
      for (iter=0; iter < 8; iter++)
	{   
	  df =  oqs_detail::fma_add(ntype(3.0), xsq, g);
	  if (df==0)
	    {
	      break;
	    }
	  xold = x;
	  x += -f/df;
	  fold = f;
	  xsq = x*x;
	  f = oqs_detail::fma_add(x, xsq + g, h);
	  if (f==0)
	    {
	      break;
	    } 

	  if (abs(f) >= abs(fold))
	    {
	      x = xold;
	      break;
	    }
    	}
    }
  phi0 = x;
}
template <class ntype, class cmplx, bool dynamic>
ntype quartic<ntype,cmplx, dynamic>::oqs_calc_err_ldlt(ntype b, ntype c, ntype d,
                                                       ntype inv_b, ntype inv_c, ntype inv_d,
                                                       ntype d2, ntype l1, ntype l2, ntype l3) const
{
  /* Eq. (21) in the manuscript */
  ntype sum = abs(oqs_detail::fma_add_pair_sub(l1, l1, d2, ntype(2.0)*l3, b)) * inv_b;
  sum += abs(oqs_detail::sum_of_products_sub(ntype(2.0)*d2, l2, ntype(2.0)*l1, l3, c)) * inv_c;
  sum += abs(oqs_detail::sum_of_products_sub(d2*l2, l2, l3, l3, d)) * inv_d;
  return sum;
}
template <class ntype, class cmplx, bool dynamic> 
ntype quartic<ntype, cmplx, dynamic>::oqs_calc_err_abcd_cmplx(ntype a, ntype b, ntype c, ntype d,
                                                              ntype inv_a, ntype inv_b, ntype inv_c, ntype inv_d,
                                                              cmplx aq, cmplx bq, cmplx cq, cmplx dq) const
{
  /* Eq. (53) in the manuscript for complex alpha1 (aq), beta1 (bq), alpha2 (cq) and beta2 (dq) */
  ntype sum = abs(bq*dq - d) * inv_d;
  sum += abs((bq*cq + aq*dq) - c) * inv_c;
  sum += abs((bq + aq*cq + dq) - b) * inv_b;
  sum += abs((aq + cq) - a) * inv_a;
  return sum;
}
template <class ntype, class cmplx, bool dynamic>
ntype quartic<ntype, cmplx, dynamic>::oqs_calc_err_d(ntype errmin, ntype d, ntype inv_d, ntype bq, ntype dq) const
{
  /* Eq. (53) in the manuscript for real alpha1 (aq), beta1 (bq), alpha2 (cq) and beta2 (dq)*/
  return abs(oqs_detail::fma_sub(bq, dq, d)) * inv_d + errmin;
}
template <class ntype, class cmplx, bool dynamic>
ntype quartic<ntype, cmplx, dynamic>::oqs_calc_err_abcd(ntype a, ntype b, ntype c, ntype d,
                                                        ntype inv_a, ntype inv_b, ntype inv_c, ntype inv_d,
                                                        ntype aq, ntype bq, ntype cq, ntype dq) const
{
  /* Eq. (53) in the manuscript for real alpha1 (aq), beta1 (bq), alpha2 (cq) and beta2 (dq)*/
  ntype sum = abs(oqs_detail::fma_sub(bq, dq, d)) * inv_d;
  sum += abs(oqs_detail::sum_of_products_sub(bq, cq, aq, dq, c)) * inv_c;
  sum += abs(oqs_detail::fma_add_pair_sub(aq, cq, bq, dq, b)) * inv_b;
  sum += abs((aq + cq) - a) * inv_a;
  return sum;
}
template <class ntype, class cmplx, bool dynamic>
ntype quartic<ntype,cmplx, dynamic>::oqs_calc_err_abc(ntype a, ntype b, ntype c,
                                                      ntype inv_a, ntype inv_b, ntype inv_c,
                                                      ntype aq, ntype bq, ntype cq, ntype dq) const
{
  /* Eq. (40) in the manuscript */
  ntype sum = abs(oqs_detail::sum_of_products_sub(bq, cq, aq, dq, c)) * inv_c;
  sum += abs(oqs_detail::fma_add_pair_sub(aq, cq, bq, dq, b)) * inv_b;
  sum += abs((aq + cq) - a) * inv_a;
  return sum;
}
template <class ntype, class cmplx, bool dynamic>
void quartic<ntype,cmplx, dynamic>::oqs_NRabcd(ntype a, ntype b, ntype c, ntype d,
                                               ntype inv_a, ntype inv_b, ntype inv_c, ntype inv_d,
                                               ntype& AQ, ntype& BQ, ntype& CQ, ntype& DQ) const
{
  /* Newton-Raphson described in sec. 2.3 of the manuscript for real
   * coefficients a,b,c,d */
  int iter, k1;
  ntype errf, errfold, x[4], dx[4], fvec[4], inv_vr[4];
  ntype errfmin;
  ntype xmin[4];

  x[0] = AQ;
  x[1] = BQ;
  x[2] = CQ;
  x[3] = DQ;
  inv_vr[0] = inv_d;
  inv_vr[1] = inv_c;
  inv_vr[2] = inv_b;
  inv_vr[3] = inv_a;
  fvec[0] = oqs_detail::fma_prod_residual(x[1], x[3], d);
  fvec[1] = oqs_detail::sum_of_products_sub(x[1], x[2], x[0], x[3], c);
  fvec[2] = oqs_detail::fma_add_pair_sub(x[0], x[2], x[1], x[3], b);
  fvec[3] = x[0] + x[2] - a; 
  errf = ntype(0);
  for (k1=0; k1 < 4; k1++)
    {
      errf += abs(fvec[k1]) * inv_vr[k1];
      xmin[k1]=x[k1];
    }
  errfmin=errf;
  if (errf==ntype(0))
    return;
  for (iter = 0; iter < 20; iter++)
    {
      const ntype x02 = x[0] - x[2];
      const ntype x31 = x[3] - x[1];
      const ntype j02 = oqs_detail::fma_sub(x[1], x[2], x[0] * x[3]);
      const ntype det = oqs_detail::fma_sub(x31, x31, x02 * j02);
      if (det==ntype(0.0))
	break;
      const ntype inv_det = ntype(1.0) / det;
      const ntype j03 = -oqs_detail::fma_add(x[1], x31, x[0] * j02);
      const ntype j10 = oqs_detail::fma_add(x[0], x02, x31);
      const ntype j23 = oqs_detail::fma_add(j02, x[2], x31 * x[3]);
      const ntype j30 = oqs_detail::fma_nsub(x[2], x02, -x31);
      const ntype t = oqs_detail::fma_add(j02, fvec[2], oqs_detail::fma_add(x02, fvec[0], x31 * fvec[1]));
      const ntype s = oqs_detail::fma_add(j02, fvec[3], oqs_detail::fma_add(x02, fvec[1], x31 * fvec[2]));
      dx[0] = oqs_detail::fma_add(j03, fvec[3], t);
      dx[1] = oqs_detail::fma_nsub(x[1], s, j10 * fvec[0]);
      dx[2] = oqs_detail::fma_sub(j23, fvec[3], t);
      dx[3] = oqs_detail::fma_add(x[3], s, j30 * fvec[0]);
      if (!isinf(inv_det))
	{
	  for (k1=0; k1 < 4; k1++)
	    x[k1] = oqs_detail::fma_nsub(dx[k1], inv_det, x[k1]);
	}
      else
	{
	  for (k1=0; k1 < 4; k1++)
	    x[k1] += -dx[k1]/det;
	}
      fvec[0] = oqs_detail::fma_prod_residual(x[1], x[3], d);
      fvec[1] = oqs_detail::sum_of_products_sub(x[1], x[2], x[0], x[3], c);
      fvec[2] = oqs_detail::fma_add_pair_sub(x[0], x[2], x[1], x[3], b);
      fvec[3] = x[0] + x[2] - a; 
      errfold = errf;
      errf = ntype(0);
      for (k1=0; k1 < 4; k1++)
	{
	  errf += abs(fvec[k1]) * inv_vr[k1];
	}
      if (errf < errfmin)
        {
          errfmin = errf;
          for (k1=0; k1 < 4; k1++)
            xmin[k1]=x[k1];
        }
      if (errf==ntype(0))
	break;
      if (errf >= errfold)
        break;
    }
  AQ=xmin[0];
  BQ=xmin[1];
  CQ=xmin[2];
  DQ=xmin[3];
}
template <class ntype, class cmplx, bool dynamic>
void quartic<ntype,cmplx, dynamic>::oqs_NRabcd(ntype a, ntype b, ntype c, ntype d, ntype& AQ, ntype& BQ, ntype& CQ, ntype& DQ) const
{
  oqs_NRabcd(a, b, c, d, oqs_inv_abs(a), oqs_inv_abs(b), oqs_inv_abs(c), oqs_inv_abs(d), AQ, BQ, CQ, DQ);
}

template <class ntype, class cmplx, bool dynamic>
void quartic<ntype,cmplx, dynamic>::NRabcdCCmplx(cmplx a, cmplx b, cmplx c, cmplx d,
                                                 ntype inv_a, ntype inv_b, ntype inv_c, ntype inv_d,
                                                 cmplx& AQ, cmplx& BQ, cmplx& CQ, cmplx& DQ)
{
  /* Newton-Raphson described in sec. 2.3 of the manuscript for complex
   * coefficients a,b,c,d */
  int iter, k1;
  cmplx dx[4], x[4], fvec[4];
  ntype inv_vr[4];
  ntype errf, errfold;
  ntype errfmin;
  cmplx xmin[4];
  x[0] = AQ;
  x[1] = BQ;
  x[2] = CQ;
  x[3] = DQ;
  inv_vr[0] = inv_d;
  inv_vr[1] = inv_c;
  inv_vr[2] = inv_b;
  inv_vr[3] = inv_a;
  fvec[0] = oqs_detail::cmplx_mul_acc(x[1], x[3]) - d;
  fvec[1] = oqs_detail::cmplx_mul_acc(x[1], x[2]) + oqs_detail::cmplx_mul_acc(x[0], x[3]) - c;
  fvec[2] = x[1] + oqs_detail::cmplx_mul_acc(x[0], x[2]) + x[3] - b;
  fvec[3] = x[0] + x[2] - a; 
  errf = ntype(0);
  for (k1=0; k1 < 4; k1++)
    {
      errf += oqs_detail::cmplx_abs(fvec[k1]) * inv_vr[k1];
      xmin[k1]=x[k1];
    }

  errfmin = errf;
  if (errf==ntype(0))
    return;

  for (iter = 0; iter < 20; iter++)
    {
      const cmplx x02 = x[0] - x[2];
      const cmplx x31 = x[3] - x[1];
      const cmplx j02 = oqs_detail::cmplx_mul(x[1], x[2]) - oqs_detail::cmplx_mul(x[0], x[3]);
      const cmplx det = oqs_detail::cmplx_sqr(x31) - oqs_detail::cmplx_mul(x02, j02);
      if (OQS_UNLIKELY(det==cmplx(0.0)))
        break;
      const cmplx inv_det = oqs_detail::cmplx_inv(det);
      const cmplx j03 = -oqs_detail::cmplx_mul(x[1], x31) - oqs_detail::cmplx_mul(x[0], j02);
      const cmplx j10 = oqs_detail::cmplx_mul(x[0], x02) + x31;
      const cmplx j23 = oqs_detail::cmplx_mul(j02, x[2]) + oqs_detail::cmplx_mul(x31, x[3]);
      const cmplx j30 = -oqs_detail::cmplx_mul(x[2], x02) - x31;
      const cmplx t = oqs_detail::cmplx_mul(x02, fvec[0]) +
                      oqs_detail::cmplx_mul(x31, fvec[1]) +
                      oqs_detail::cmplx_mul(j02, fvec[2]);
      const cmplx s = oqs_detail::cmplx_mul(x02, fvec[1]) +
                      oqs_detail::cmplx_mul(x31, fvec[2]) +
                      oqs_detail::cmplx_mul(j02, fvec[3]);
      dx[0] = t + oqs_detail::cmplx_mul(j03, fvec[3]);
      dx[1] = oqs_detail::cmplx_mul(j10, fvec[0]) - oqs_detail::cmplx_mul(x[1], s);
      dx[2] = oqs_detail::cmplx_mul(j23, fvec[3]) - t;
      dx[3] = oqs_detail::cmplx_mul(j30, fvec[0]) + oqs_detail::cmplx_mul(x[3], s);
      if (OQS_UNLIKELY(isinf(inv_det.real()) || isinf(inv_det.imag()) ||
                       isnan(inv_det.real()) || isnan(inv_det.imag())))
        {
          for (k1=0; k1 < 4; k1++)
            {
              if constexpr (oqs_detail::is_fast_ieee_cmplx_v<cmplx>)
                x[k1] -= oqs_detail::cmplx_div_slow(dx[k1], det);
              else
                x[k1] -= dx[k1] / det;
            }
        }
      else
        {
          for (k1=0; k1 < 4; k1++)
            x[k1] -= oqs_detail::cmplx_mul(dx[k1], inv_det);
        }

      fvec[0] = oqs_detail::cmplx_mul_acc(x[1], x[3]) - d;
      fvec[1] = oqs_detail::cmplx_mul_acc(x[1], x[2]) + oqs_detail::cmplx_mul_acc(x[0], x[3]) - c;
      fvec[2] = x[1] + oqs_detail::cmplx_mul_acc(x[0], x[2]) + x[3] - b;
      fvec[3] = x[0] + x[2] - a; 

      errfold = errf;
      errf = ntype(0);
      for (k1=0; k1 < 4; k1++)
        {
          errf += oqs_detail::cmplx_abs(fvec[k1]) * inv_vr[k1];
        }
      if (errf < errfmin)
        {
          errfmin = errf;
          for (k1=0; k1 < 4; k1++)
            xmin[k1]=x[k1];
        }
      if (errf==ntype(0))
        break;
      if (errf >= errfold)
        {
          break;
        }
    }
  AQ=xmin[0];
  BQ=xmin[1];
  CQ=xmin[2];
  DQ=xmin[3];
}
template <class ntype, class cmplx, bool dynamic>
void quartic<ntype,cmplx, dynamic>::NRabcdCCmplx(cmplx a, cmplx b, cmplx c, cmplx d,
                                                 cmplx& AQ, cmplx& BQ, cmplx& CQ, cmplx& DQ)
{
  NRabcdCCmplx(a, b, c, d,
               oqs_inv_abs_cmplx(a), oqs_inv_abs_cmplx(b), oqs_inv_abs_cmplx(c), oqs_inv_abs_cmplx(d),
               AQ, BQ, CQ, DQ);
}

template <class ntype, class cmplx, bool dynamic> void  quartic<ntype,cmplx, dynamic>::oqs_solve_quadratic(ntype a, ntype b, cmplx roots[2]) const
{ 
  ntype div,sqrtd,diskr,zmax,zmin;
  diskr = oqs_detail::fma_sub(a, a, ntype(4.0) * b);   
  if(diskr>=0.0)
    {
      if(a>=0.0)
	div=-a-sqrt(diskr);
      else
	div=-a+sqrt(diskr);

      zmax=div/2.0;

      if(zmax==0.0)
	zmin=0.0;
      else
	zmin=b/zmax;
      roots[0]=cmplx(zmax,0.0);
      roots[1]=cmplx(zmin,0.0);
    } 
  else
    {   
      sqrtd = sqrt(-diskr);
      roots[0]=cmplx(-a/2.0,sqrtd/2.0);
      roots[1]=cmplx(-a/2.0,-sqrtd/2.0);      
    }   
}
template <class ntype, class cmplx, bool dynamic>
void quartic<ntype, cmplx, dynamic>::oqs_solve_quadratic_safe(ntype a, ntype b, cmplx roots[2]) const
{
  const ntype aa = abs(a);
  const ntype ab = abs(b);
  if (aa > maxf2 || ab > maxf2 ||
      (aa < minf2 && ab < minf2 && (aa != ntype(0.0) || ab != ntype(0.0))))
    {
      const ntype sb = sqrt(ab);
      const ntype s = (aa > sb) ? aa : sb;
      const ntype as = a / s;
      const ntype bs = (b / s) / s;
      const ntype diskr = oqs_detail::fma_sub(as, as, ntype(4.0) * bs);
      if (diskr >= ntype(0.0))
        {
          const ntype div = (as >= ntype(0.0)) ? (-as - sqrt(diskr)) : (-as + sqrt(diskr));
          const ntype zmax = (div / ntype(2.0)) * s;
          const ntype zmin = (zmax == ntype(0.0)) ? ntype(0.0) : (b / zmax);
          roots[0] = cmplx(zmax, ntype(0.0));
          roots[1] = cmplx(zmin, ntype(0.0));
        }
      else
        {
          const ntype sqrtd = sqrt(-diskr);
          roots[0] = cmplx((-as / ntype(2.0)) * s, (sqrtd / ntype(2.0)) * s);
          roots[1] = cmplx((-as / ntype(2.0)) * s, (-sqrtd / ntype(2.0)) * s);
        }
      return;
    }
  oqs_solve_quadratic(a, b, roots);
}

template <class ntype, class cmplx, bool dynamic>
int quartic<ntype, cmplx, dynamic>::oqs_solve_quadratic_real(ntype a, ntype b, ntype roots[2]) const
{
  const ntype diskr = oqs_detail::fma_sub(a, a, ntype(4.0) * b);
  if (diskr >= ntype(0.0))
    {
      const ntype div = (a >= ntype(0.0)) ? (-a - sqrt(diskr)) : (-a + sqrt(diskr));
      const ntype zmax = div / ntype(2.0);
      const ntype zmin = (zmax == ntype(0.0)) ? ntype(0.0) : (b / zmax);
      roots[0] = zmax;
      roots[1] = zmin;
      return 2;
    }
  return 0;
}

template <class ntype, class cmplx, bool dynamic>
int quartic<ntype, cmplx, dynamic>::oqs_solve_quadratic_real_safe(ntype a, ntype b, ntype roots[2]) const
{
  const ntype aa = abs(a);
  const ntype ab = abs(b);
  if (aa > maxf2 || ab > maxf2 ||
      (aa < minf2 && ab < minf2 && (aa != ntype(0.0) || ab != ntype(0.0))))
    {
      const ntype sb = sqrt(ab);
      const ntype s = (aa > sb) ? aa : sb;
      const ntype as = a / s;
      const ntype bs = (b / s) / s;
      const ntype diskr = oqs_detail::fma_sub(as, as, ntype(4.0) * bs);
      if (diskr >= ntype(0.0))
        {
          const ntype div = (as >= ntype(0.0)) ? (-as - sqrt(diskr)) : (-as + sqrt(diskr));
          const ntype zmax = (div / ntype(2.0)) * s;
          const ntype zmin = (zmax == ntype(0.0)) ? ntype(0.0) : (b / zmax);
          roots[0] = zmax;
          roots[1] = zmin;
          return 2;
        }
      return 0;
    }
  return oqs_solve_quadratic_real(a, b, roots);
}

template <class ntype, class cmplx, bool dynamic>
void quartic<ntype, cmplx, dynamic>::oqs_solve_quadratic_cmplx_safe(cmplx a, cmplx b, cmplx roots[2]) const
{
  const ntype aa = oqs_detail::cmplx_abs(a);
  const ntype ab = oqs_detail::cmplx_abs(b);
  if (aa > maxf2 || ab > maxf2 ||
      (aa < minf2 && ab < minf2 && (aa != ntype(0.0) || ab != ntype(0.0))))
    {
      const ntype sb = sqrt(ab);
      const ntype s = (aa > sb) ? aa : sb;
      const cmplx as = oqs_detail::cmplx_div_real(a, s);
      const cmplx bs = oqs_detail::cmplx_div_real(oqs_detail::cmplx_div_real(b, s), s);
      const cmplx cdiskr = oqs_detail::cmplx_sqrt(oqs_detail::cmplx_sqr(as) - oqs_detail::cmplx_scale(bs, ntype(4.0)));
      const cmplx zx1 = oqs_detail::cmplx_scale(as + cdiskr, ntype(-0.5));
      const cmplx zx2 = oqs_detail::cmplx_scale(as - cdiskr, ntype(-0.5));
      const cmplx zxmax = oqs_detail::cmplx_scale(oqs_detail::cmplx_abs_gt(zx1, zx2) ? zx1 : zx2, s);
      const cmplx zxmin = (zxmax == cmplx(0.0)) ? cmplx(0.0) : oqs_detail::cmplx_div(b, zxmax);
      roots[0] = zxmax;
      roots[1] = zxmin;
      return;
    }
  const cmplx cdiskr = oqs_detail::cmplx_sqrt(oqs_detail::cmplx_sqr(a) - oqs_detail::cmplx_scale(b, ntype(4.0)));
  const cmplx zx1 = oqs_detail::cmplx_scale(a + cdiskr, ntype(-0.5));
  const cmplx zx2 = oqs_detail::cmplx_scale(a - cdiskr, ntype(-0.5));
  const cmplx zxmax = oqs_detail::cmplx_abs_gt(zx1, zx2) ? zx1 : zx2;
  const cmplx zxmin = (zxmax == cmplx(0.0)) ? cmplx(0.0) : oqs_detail::cmplx_div(b, zxmax);
  roots[0] = zxmax;
  roots[1] = zxmin;
}

template <class ntype, class cmplx, bool dynamic>
OQS_NOINLINE void quartic<ntype, cmplx, dynamic>::oqs_deflate_cubic_real(ntype a, ntype b, ntype c,
                                                            ntype& x1, ntype& p1, ntype& q1) const
{
  /* Solve monic cubic x^3 + a*x^2 + b*x + c = (x - x1)*(x^2 + p1*x + q1) for c != 0. */
  ntype rfact = ntype(1.0);
  ntype as = a, bs = b, cs = c;
  const ntype aa = abs(a), ab = abs(b), ac = abs(c);
  if (aa > maxf3 || ab > maxf2 || ac > maxf2 ||
      (aa < minf3 && ab < minf2 && ac < minf2))
    {
      const ntype sb = sqrt(ab);
      const ntype sc = cbrt(ac);
      rfact = (aa > sb) ? ((aa > sc) ? aa : sc) : ((sb > sc) ? sb : sc);
      as = a / rfact;
      bs = (b / rfact) / rfact;
      cs = ((c / rfact) / rfact) / rfact;
    }

  const ntype a3 = as / ntype(3.0);
  const ntype p = oqs_detail::fma_nsub(as, a3, bs);
  const ntype q = oqs_detail::fma_add(a3, oqs_detail::fma_sub(ntype(2.0) * a3, a3, bs), cs);
  ntype y = ntype(0.0);
  oqs_solve_cubic_analytic_depressed<1>(p, q, y);
  ntype u = y - a3;

  /* Refine real root u via Newton-Raphson on u^3 + as*u^2 + bs*u + cs = 0 */
  ntype pu = oqs_detail::fma_add(u, oqs_detail::fma_add(u, u + as, bs), cs);
  const ntype u2 = u * u;
  const ntype pscale = abs(u * u2) + abs(as * u2) + abs(bs * u) + abs(cs);
  if (abs(pu) > meps * pscale)
    {
      for (int iter = 0; iter < 8; ++iter)
        {
          const ntype dpu = oqs_detail::fma_add(u, oqs_detail::fma_add(ntype(3.0), u, ntype(2.0) * as), bs);
          if (dpu == ntype(0.0))
            break;
          const ntype uold = u;
          const ntype pold = pu;
          u -= pu / dpu;
          if (isnan(u) || isinf(u))
            {
              u = uold;
              break;
            }
          pu = oqs_detail::fma_add(u, oqs_detail::fma_add(u, u + as, bs), cs);
          if (pu == ntype(0.0))
            break;
          if (abs(pu) >= abs(pold))
            {
              u = uold;
              break;
            }
        }
    }

  x1 = u * rfact;
  if (x1 == ntype(0.0) && b != ntype(0.0))
    {
      x1 = -c / b;
    }

  /* Select best deflation among Forward, Composite, and Backward synthetic division */
  const ntype inv_a = oqs_inv_abs(a);
  const ntype inv_b = oqs_inv_abs(b);
  const ntype inv_c = oqs_inv_abs(c);
  auto eval_defl_err = [&](ntype pc, ntype qc) -> ntype {
    const ntype tot = abs((pc - x1) - a) * inv_a +
                      abs(oqs_detail::fma_nsub(pc, x1, qc) - b) * inv_b +
                      abs(oqs_detail::fma_nsub(qc, x1, -c)) * inv_c;
    return (isnan(tot) || isinf(tot)) ? maxf : tot;
  };

  p1 = a + x1;
  q1 = oqs_detail::fma_add(p1, x1, b);
  ntype best_err = eval_defl_err(p1, q1);

  if (x1 != ntype(0.0) && best_err > ntype(16.0) * meps)
    {
      const ntype q_bwd = -c / x1;
      if (!isnan(q_bwd) && !isinf(q_bwd))
        {
          const ntype p_comp = a + x1;
          const ntype err_comp = eval_defl_err(p_comp, q_bwd);
          if (err_comp < best_err)
            {
              best_err = err_comp;
              p1 = p_comp;
              q1 = q_bwd;
            }
          const ntype p_bwd = (q_bwd - b) / x1;
          if (!isnan(p_bwd) && !isinf(p_bwd))
            {
              const ntype err_bwd = eval_defl_err(p_bwd, q_bwd);
              if (err_bwd < best_err)
                {
                  p1 = p_bwd;
                  q1 = q_bwd;
                }
            }
        }
    }
}

template <class ntype, class cmplx, bool dynamic>
OQS_NOINLINE void quartic<ntype, cmplx, dynamic>::oqs_solve_d0(ntype a, ntype b, ntype c, cmplx roots[4]) const
{
  roots[0] = cmplx(ntype(0.0), ntype(0.0));
  if (c == ntype(0.0))
    {
      roots[1] = cmplx(ntype(0.0), ntype(0.0));
      oqs_solve_quadratic_safe(a, b, &roots[2]);
      return;
    }
  ntype x1, p1, q1;
  oqs_deflate_cubic_real(a, b, c, x1, p1, q1);
  roots[1] = cmplx(x1, ntype(0.0));
  oqs_solve_quadratic_safe(p1, q1, &roots[2]);
}

template <class ntype, class cmplx, bool dynamic>
OQS_NOINLINE int quartic<ntype, cmplx, dynamic>::oqs_solve_d0_real(ntype a, ntype b, ntype c, ntype roots[4]) const
{
  roots[0] = ntype(0.0);
  if (c == ntype(0.0))
    {
      roots[1] = ntype(0.0);
      return 2 + oqs_solve_quadratic_real_safe(a, b, &roots[2]);
    }
  ntype x1, p1, q1;
  oqs_deflate_cubic_real(a, b, c, x1, p1, q1);
  roots[1] = x1;
  return 2 + oqs_solve_quadratic_real_safe(p1, q1, &roots[2]);
}

template <class ntype, class cmplx, bool dynamic>
OQS_NOINLINE void quartic<ntype, cmplx, dynamic>::oqs_solve_biquadratic(ntype b, ntype d, cmplx roots[4]) const
{
  /* Solve biquadratic x^4 + b*x^2 + d = 0 via y = x^2: y^2 + b*y + d = 0. */
  const ntype ab = abs(b);
  const ntype ad = abs(d);
  ntype sy = ntype(1.0);
  ntype s = ntype(1.0);
  ntype bs = b;
  ntype ds = d;
  if (ab > maxf2 || ad > maxf2 ||
      (ab < minf2 && ad < minf2 && (ab != ntype(0.0) || ad != ntype(0.0))))
    {
      const ntype sd = sqrt(ad);
      sy = (ab > sd) ? ab : sd;
      s = sqrt(sy);
      bs = b / sy;
      ds = (d / sy) / sy;
    }

  const ntype diskr = oqs_detail::fma_sub(bs, bs, ntype(4.0) * ds);
  if (diskr >= ntype(0.0))
    {
      const ntype div = (bs >= ntype(0.0)) ? (-bs - sqrt(diskr)) : (-bs + sqrt(diskr));
      const ntype y1 = (div / ntype(2.0)) * sy;
      const ntype y2 = (y1 == ntype(0.0)) ? ntype(0.0) : (d / y1);
      const ntype ys[2] = {y1, y2};
      for (int k = 0; k < 2; ++k)
        {
          if (ys[k] > ntype(0.0))
            {
              const ntype r = sqrt(ys[k]);
              roots[2 * k] = cmplx(r, ntype(0.0));
              roots[2 * k + 1] = cmplx(-r, ntype(0.0));
            }
          else if (ys[k] < ntype(0.0))
            {
              const ntype r = sqrt(-ys[k]);
              roots[2 * k] = cmplx(ntype(0.0), r);
              roots[2 * k + 1] = cmplx(ntype(0.0), -r);
            }
          else
            {
              roots[2 * k] = cmplx(ntype(0.0), ntype(0.0));
              roots[2 * k + 1] = cmplx(ntype(0.0), ntype(0.0));
            }
        }
    }
  else
    {
      /* Complex conjugate y = -bs/2 +- i*sqrt(-diskr)/2 with |y| = sqrt(ds). */
      const ntype mod_y = sqrt(ds);
      const ntype sqrtd = sqrt(-diskr);
      ntype u, v;
      if (bs >= ntype(0.0))
        {
          v = sqrt((mod_y + bs / ntype(2.0)) / ntype(2.0));
          u = sqrtd / (ntype(4.0) * v);
        }
      else
        {
          u = sqrt((mod_y - bs / ntype(2.0)) / ntype(2.0));
          v = sqrtd / (ntype(4.0) * u);
        }
      u *= s;
      v *= s;
      roots[0] = cmplx(u, v);
      roots[1] = cmplx(u, -v);
      roots[2] = cmplx(-u, v);
      roots[3] = cmplx(-u, -v);
    }
}

template <class ntype, class cmplx, bool dynamic>
OQS_COLD void quartic<ntype, cmplx, dynamic>::oqs_solve_special(ntype a, ntype b, ntype c, ntype d, cmplx roots[4]) const
{
  if (d == ntype(0.0))
    oqs_solve_d0(a, b, c, roots);
  else
    oqs_solve_biquadratic(b, d, roots);
}

template <class ntype, class cmplx, bool dynamic>
OQS_NOINLINE int quartic<ntype, cmplx, dynamic>::oqs_solve_biquadratic_real(ntype b, ntype d, ntype roots[4]) const
{
  const ntype ab = abs(b);
  const ntype ad = abs(d);
  ntype sy = ntype(1.0);
  ntype bs = b;
  ntype ds = d;
  if (ab > maxf2 || ad > maxf2 ||
      (ab < minf2 && ad < minf2 && (ab != ntype(0.0) || ad != ntype(0.0))))
    {
      const ntype sd = sqrt(ad);
      sy = (ab > sd) ? ab : sd;
      bs = b / sy;
      ds = (d / sy) / sy;
    }

  const ntype diskr = oqs_detail::fma_sub(bs, bs, ntype(4.0) * ds);
  if (diskr < ntype(0.0))
    return 0;

  const ntype div = (bs >= ntype(0.0)) ? (-bs - sqrt(diskr)) : (-bs + sqrt(diskr));
  const ntype y1 = (div / ntype(2.0)) * sy;
  const ntype y2 = (y1 == ntype(0.0)) ? ntype(0.0) : (d / y1);

  const ntype ys[2] = {y1, y2};
  int nreal = 0;
  for (int k = 0; k < 2; ++k)
    {
      if (ys[k] > ntype(0.0))
        {
          const ntype r = sqrt(ys[k]);
          roots[nreal++] = r;
          roots[nreal++] = -r;
        }
      else if (ys[k] == ntype(0.0))
        {
          roots[nreal++] = ntype(0.0);
          roots[nreal++] = ntype(0.0);
        }
    }
  return nreal;
}

template <class ntype, class cmplx, bool dynamic>
OQS_COLD int quartic<ntype, cmplx, dynamic>::oqs_solve_special_real(ntype a, ntype b, ntype c, ntype d, ntype roots[4]) const
{
  if (d == ntype(0.0))
    return oqs_solve_d0_real(a, b, c, roots);
  return oqs_solve_biquadratic_real(b, d, roots);
}

template <class ntype, class cmplx, bool dynamic>
OQS_NOINLINE void quartic<ntype, cmplx, dynamic>::oqs_solve_d0_cmplx(cmplx a, cmplx b, cmplx c, cmplx roots[4])
{
  roots[0] = cmplx(ntype(0.0), ntype(0.0));
  if (c == cmplx(ntype(0.0)))
    {
      roots[1] = cmplx(ntype(0.0), ntype(0.0));
      oqs_solve_quadratic_cmplx_safe(a, b, &roots[2]);
      return;
    }

  ntype rfact = ntype(1.0);
  cmplx as = a, bs = b, cs = c;
  const ntype aa = oqs_detail::cmplx_abs(a), ab = oqs_detail::cmplx_abs(b), ac = oqs_detail::cmplx_abs(c);
  if (aa > maxf3 || ab > maxf2 || ac > maxf2 ||
      (aa < minf3 && ab < minf2 && ac < minf2))
    {
      const ntype sb = sqrt(ab);
      const ntype sc = cbrt(ac);
      rfact = (aa > sb) ? ((aa > sc) ? aa : sc) : ((sb > sc) ? sb : sc);
      as = oqs_detail::cmplx_div_real(a, rfact);
      bs = oqs_detail::cmplx_div_real(oqs_detail::cmplx_div_real(b, rfact), rfact);
      cs = oqs_detail::cmplx_div_real(oqs_detail::cmplx_div_real(oqs_detail::cmplx_div_real(c, rfact), rfact), rfact);
    }

  const cmplx a3 = oqs_detail::cmplx_div_real(as, ntype(3.0));
  const cmplx p = bs - oqs_detail::cmplx_mul(as, a3);
  const cmplx q = cs + oqs_detail::cmplx_mul(a3, oqs_detail::cmplx_scale(oqs_detail::cmplx_sqr(a3), ntype(2.0)) - bs);
  cmplx y = cmplx(ntype(0.0));
  oqs_solve_cubic_analytic_depressed_cmplx(p, q, y);
  cmplx u = y - a3;

  cmplx pu = oqs_detail::cmplx_mul(oqs_detail::cmplx_mul(u + as, u) + bs, u) + cs;
  const cmplx u2 = oqs_detail::cmplx_sqr(u);
  const ntype pscale = oqs_detail::cmplx_abs(oqs_detail::cmplx_mul(u, u2)) +
                       oqs_detail::cmplx_abs(oqs_detail::cmplx_mul(as, u2)) +
                       oqs_detail::cmplx_abs(oqs_detail::cmplx_mul(bs, u)) +
                       oqs_detail::cmplx_abs(cs);
  if (oqs_detail::cmplx_abs(pu) > meps * pscale)
    {
      for (int iter = 0; iter < 8; ++iter)
        {
          const cmplx dpu = oqs_detail::cmplx_mul(oqs_detail::cmplx_scale(u, ntype(3.0)) + oqs_detail::cmplx_scale(as, ntype(2.0)), u) + bs;
          if (dpu == cmplx(ntype(0.0)))
            break;
          const cmplx uold = u;
          const cmplx pold = pu;
          u -= oqs_detail::cmplx_div(pu, dpu);
          if (isnan(u.real()) || isinf(u.real()) || isnan(u.imag()) || isinf(u.imag()))
            {
              u = uold;
              break;
            }
          pu = oqs_detail::cmplx_mul(oqs_detail::cmplx_mul(u + as, u) + bs, u) + cs;
          if (pu == cmplx(ntype(0.0)))
            break;
          if (!oqs_detail::cmplx_abs_gt(pold, pu))
            {
              u = uold;
              break;
            }
        }
    }

  cmplx x1 = oqs_detail::cmplx_scale(u, rfact);
  if (x1 == cmplx(ntype(0.0)) && b != cmplx(ntype(0.0)))
    {
      x1 = oqs_detail::cmplx_div(-c, b);
    }

  const ntype inv_a = oqs_inv_abs_cmplx(a);
  const ntype inv_b = oqs_inv_abs_cmplx(b);
  const ntype inv_c = oqs_inv_abs_cmplx(c);
  auto eval_defl_err = [&](cmplx pc, cmplx qc) -> ntype {
    const ntype tot = oqs_detail::cmplx_abs((pc - x1) - a) * inv_a +
                      oqs_detail::cmplx_abs((qc - oqs_detail::cmplx_mul(pc, x1)) - b) * inv_b +
                      oqs_detail::cmplx_abs((-oqs_detail::cmplx_mul(qc, x1)) - c) * inv_c;
    return (isnan(tot) || isinf(tot)) ? maxf : tot;
  };

  cmplx p1 = a + x1;
  cmplx q1 = b + oqs_detail::cmplx_mul(p1, x1);
  ntype best_err = eval_defl_err(p1, q1);

  if (x1 != cmplx(ntype(0.0)) && best_err > ntype(16.0) * meps)
    {
      const cmplx q_bwd = oqs_detail::cmplx_div(-c, x1);
      if (!isnan(q_bwd.real()) && !isinf(q_bwd.real()) &&
          !isnan(q_bwd.imag()) && !isinf(q_bwd.imag()))
        {
          const cmplx p_comp = a + x1;
          const ntype err_comp = eval_defl_err(p_comp, q_bwd);
          if (err_comp < best_err)
            {
              best_err = err_comp;
              p1 = p_comp;
              q1 = q_bwd;
            }
          const cmplx p_bwd = oqs_detail::cmplx_div(q_bwd - b, x1);
          if (!isnan(p_bwd.real()) && !isinf(p_bwd.real()) &&
              !isnan(p_bwd.imag()) && !isinf(p_bwd.imag()))
            {
              const ntype err_bwd = eval_defl_err(p_bwd, q_bwd);
              if (err_bwd < best_err)
                {
                  p1 = p_bwd;
                  q1 = q_bwd;
                }
            }
        }
    }

  roots[1] = x1;
  oqs_solve_quadratic_cmplx_safe(p1, q1, &roots[2]);
}

template <class ntype, class cmplx, bool dynamic>
OQS_NOINLINE void quartic<ntype, cmplx, dynamic>::oqs_solve_biquadratic_cmplx(cmplx b, cmplx d, cmplx roots[4]) const
{
  cmplx y[2];
  oqs_solve_quadratic_cmplx_safe(b, d, y);
  const cmplx s0 = oqs_detail::cmplx_sqrt(y[0]);
  const cmplx s1 = oqs_detail::cmplx_sqrt(y[1]);
  roots[0] = s0;
  roots[1] = -s0;
  roots[2] = s1;
  roots[3] = -s1;
}

template <class ntype, class cmplx, bool dynamic>
OQS_COLD void quartic<ntype, cmplx, dynamic>::oqs_solve_special_cmplx(cmplx a, cmplx b, cmplx c, cmplx d, cmplx roots[4])
{
  if (d == cmplx(ntype(0.0)))
    oqs_solve_d0_cmplx(a, b, c, roots);
  else
    oqs_solve_biquadratic_cmplx(b, d, roots);
}

template <class ntype, class cmplx, bool dynamic>
template <bool RealOnly, class RootOut>
typename std::conditional<RealOnly, int, void>::type
quartic<ntype, cmplx, dynamic>::oqs_solve_monic_impl(ntype a, ntype b, ntype c, ntype d, RootOut* roots) const
{
  ntype l2m[3], d2m[3], res[3], resmin, bl311, dml3l3;
  ntype phi0, aq, bq, cq, dq, d2, l1, l2, l3, errv[3], aqv[3], cqv[3], gamma, del2;
  ntype errmin = ntype(0.0);
  ntype acx_im = ntype(0.0), bcx_im = ntype(0.0);
  int realcase[2], whichcase, k1, k, kmin, nsol;
  ntype rfactsq, rfact = ntype(1.0);

  oqs_calc_phi0(a,b,c,d,phi0,0);
  //cout << "phi0=" << phi0 << "\n";
  // simple polynomial rescaling
  if (isnan(phi0)||isinf(phi0))
    {
      rfact = scalfact;
      a /= rfact;
      rfactsq = rfact*rfact;
      b /= rfactsq;
      c /= rfactsq*rfact;
      d /= rfactsq*rfactsq;
      oqs_calc_phi0(a,b,c,d,phi0,1);
    }
  //cout << setprecision(50) << "phi0=" << phi0 << "\n";
  const ntype inv_a = oqs_inv_abs(a);
  const ntype inv_b = oqs_inv_abs(b);
  const ntype inv_c = oqs_inv_abs(c);
  const ntype inv_d = oqs_inv_abs(d);
  l1=a/ntype(2.0);          /* eq. (4) */                                        
  l3=b/ntype(6.0)+phi0/ntype(2.0);   /* eq. (6) */                                
  del2=oqs_detail::fma_nsub(a, l3, c);     /* defined just after eq. (20) */                             
  nsol=0;
  const ntype b23 = ntype(2.)*b/ntype(3.);
  const ntype l1sq = l1*l1;
  bl311 = oqs_detail::fma_nsub(l1, l1, b23 - phi0);   /* This is d2 as defined in eq. (18)*/
  const ntype d2_scale = abs(b23) + abs(phi0) + l1sq;
  dml3l3 = oqs_detail::fma_nsub(l3, l3, d);            /* dml3l3 is d3 as defined in eq. (9) with d2=0 */ 

  /* Three possible solutions for d2 and l2 (see eqs. (18)-(20) and discussion which follows).
   * Short-circuit on Candidate 1 when its residual is within 64*meps and bl311 did not suffer
   * severe cancellation (|bl311| >= (1/16)*d2_scale). */
  bool ldlt_accepted = false;
  if (bl311 != ntype(0.0))
    {
      d2 = bl311;
      l2 = del2 / (ntype(2.0) * d2);
      res[0] = oqs_calc_err_ldlt(b, c, d, inv_b, inv_c, inv_d, d2, l1, l2, l3);
      if (res[0] <= ntype(64.0) * meps && abs(bl311) >= ntype(0.0625) * d2_scale)
        {
          ldlt_accepted = true;
        }
      else
        {
          d2m[0] = d2;
          l2m[0] = l2;
          nsol = 1;
        }
    }
  if (!ldlt_accepted)
    {
      if (del2 != ntype(0.0))
        {
          const ntype l2_alt = ntype(2.0) * dml3l3 / del2;
          if (l2_alt != ntype(0.0))
            {
              l2m[nsol] = l2_alt;
              d2m[nsol] = del2 / (ntype(2.0) * l2_alt);
              res[nsol] = oqs_calc_err_ldlt(b, c, d, inv_b, inv_c, inv_d, d2m[nsol], l1, l2m[nsol], l3);
              nsol++;
            }

          d2m[nsol] = bl311;
          l2m[nsol] = l2_alt;
          res[nsol] = oqs_calc_err_ldlt(b, c, d, inv_b, inv_c, inv_d, d2m[nsol], l1, l2m[nsol], l3);
          nsol++;
        }

      if (nsol == 0)
        {
          l2 = d2 = ntype(0.0);
        }
      else
        {
          /* we select the (d2,l2) pair which minimizes errors */
          resmin = res[0];
          kmin = 0;
          for (k1 = 1; k1 < nsol; k1++)
            {
              if (res[k1] < resmin)
                {
                  resmin = res[k1];
                  kmin = k1;
                }
            }
          d2 = d2m[kmin];
          l2 = l2m[kmin];
        }
    }
  whichcase = 0; 
  if (d2 < 0.0) 
    {
      /* Case I eqs. (27)-(30) */
      gamma=sqrt(-d2);                               
      aq=l1+gamma;                                  
      bq=oqs_detail::fma_add(gamma, l2, l3);                              

      cq=l1-gamma;                                
      dq=oqs_detail::fma_nsub(gamma, l2, l3);                            
      if(abs(dq) < abs(bq))
	dq=d/bq;                                
      else if(abs(dq) > abs(bq))
	bq=d/dq;         

      if (abs(aq) < abs(cq))
	{
	  ntype aq_cand = a - cq;                /* eq. (39) */
	  errmin = oqs_calc_err_abc(a, b, c, inv_a, inv_b, inv_c, aq_cand, bq, cq, dq);
	  if (errmin <= ntype(64.0) * meps)
	    {
	      aq = aq_cand;
	    }
	  else
	    {
	      aqv[0] = aq_cand;
	      errv[0] = errmin;
	      nsol = 1;
	      if (dq != ntype(0.0))
		{
		  aqv[nsol] = oqs_detail::fma_nsub(bq, cq, c)/dq;    /* eq. (37) */
		  errv[nsol] = oqs_calc_err_abc(a, b, c, inv_a, inv_b, inv_c, aqv[nsol], bq, cq, dq);
		  nsol++;
		}
	      if (cq != ntype(0.0)) 
		{
		  aqv[nsol] = (b - dq - bq)/cq;  /* eq. (38) */
		  errv[nsol] = oqs_calc_err_abc(a, b, c, inv_a, inv_b, inv_c, aqv[nsol], bq, cq, dq);
		  nsol++;
		}
	      /* we select the value of aq (i.e. alpha1 in the manuscript) which minimizes errors */
	      kmin = 0;
	      for (k = 1; k < nsol; k++)
		{
		  if (errv[k] < errmin)
		    {
		      kmin = k;
		      errmin = errv[k];
		    }
		}
	      aq = aqv[kmin];
	    }
	}
      else 
	{
	  ntype cq_cand = a - aq;                /* eq. (46) */
	  errmin = oqs_calc_err_abc(a, b, c, inv_a, inv_b, inv_c, aq, bq, cq_cand, dq);
	  if (errmin <= ntype(64.0) * meps)
	    {
	      cq = cq_cand;
	    }
	  else
	    {
	      cqv[0] = cq_cand;
	      errv[0] = errmin;
	      nsol = 1;
	      if (bq != ntype(0.0))
		{ 
		  cqv[nsol] = oqs_detail::fma_nsub(aq, dq, c)/bq;              /* eq. (44) */
		  errv[nsol] = oqs_calc_err_abc(a, b, c, inv_a, inv_b, inv_c, aq, bq, cqv[nsol], dq);
		  nsol++;
		}
	      if (aq != ntype(0.0))
		{
		  cqv[nsol] = (b - bq - dq)/aq;            /* eq. (45) */
		  errv[nsol] = oqs_calc_err_abc(a, b, c, inv_a, inv_b, inv_c, aq, bq, cqv[nsol], dq);
		  nsol++;
		}
	      /* we select the value of cq (i.e. alpha2 in the manuscript) which minimizes errors */
	      kmin = 0;
	      for (k = 1; k < nsol; k++)
		{
		  if (errv[k] < errmin)
		    {
		      kmin = k;
		      errmin = errv[k];
		    }
		}
	      cq = cqv[kmin];
	    }
	}
      realcase[0]=1;
    }
   else if (d2 > 0)   
    {
      /* Case II eqs. (47)-(50) */
      if constexpr (!RealOnly)
        {
          gamma=sqrt(d2); 
          acx_im = gamma;
          bcx_im = gamma*l2;
        }
      realcase[0] = 0; 
    }
  else 
    realcase[0] = -1; // d2=0
  /* Case III: d2 is 0 or approximately 0 (in this case check which solution is better) */
  if (check_always_d20 || realcase[0]==-1 || abs(d2) <= fact_d0*d2_scale)
    {
      const ntype d3 = dml3l3;
      ntype err0 = 0;
      if (realcase[0]==1)
	err0 = oqs_calc_err_d(errmin, d, inv_d, bq, dq);
      else if (realcase[0]==0)
	{
	  if constexpr (RealOnly)
	    {
	      const ntype g2 = sqrt(d2);
	      const cmplx acx(l1, g2);
	      const cmplx bcx(l3, g2 * l2);
	      err0 = oqs_calc_err_abcd_cmplx(a, b, c, d, inv_a, inv_b, inv_c, inv_d, acx, bcx, conj(acx), conj(bcx));
	    }
	  else
	    {
	      const cmplx acx(l1, acx_im);
	      const cmplx bcx(l3, bcx_im);
	      err0 = oqs_calc_err_abcd_cmplx(a, b, c, d, inv_a, inv_b, inv_c, inv_d, acx, bcx, conj(acx), conj(bcx));
	    }
	}
      if (d3 <= 0)
	{
	  realcase[1] = 1;
	  const ntype smd3 = sqrt(-d3);
	  const ntype aq1 = l1;
	  ntype bq1 = l3 + smd3;
	  const ntype cq1 = l1;
	  ntype dq1 = l3 - smd3;
	  if(abs(dq1) < abs(bq1))  
	    dq1=d/bq1;                                        
	  else if(abs(dq1) > abs(bq1))
	    bq1=d/dq1;                                       
	  const ntype err1 = oqs_calc_err_abcd(a, b, c, d, inv_a, inv_b, inv_c, inv_d, aq1, bq1, cq1, dq1); /* eq. (53) */
	  if (realcase[0]==-1 || err1 < err0)
	    {
	      whichcase=1; // d2 = 0
	      aq = aq1;
	      bq = bq1;
	      cq = cq1;
	      dq = dq1;
	    }
	}
      else /* complex */
	{
	  realcase[1] = 0;
	  const ntype sd3 = sqrt(d3);
	  const cmplx acx1(l1);
	  const cmplx bcx1(l3, sd3);
	  const cmplx ccx1(l1);
	  const cmplx dcx1 = conj(bcx1);
	  const ntype err1 = oqs_calc_err_abcd_cmplx(a, b, c, d, inv_a, inv_b, inv_c, inv_d, acx1, bcx1, ccx1, dcx1);
	  if (realcase[0]==-1 || err1 < err0)
	    {
	      whichcase=1; // d2 = 0
	      if constexpr (!RealOnly)
		{
		  acx_im = ntype(0.0);
		  bcx_im = sd3;
		}
	    }
	}
    }
  if constexpr (RealOnly)
    {
      (void)acx_im;
      (void)bcx_im;
      if (realcase[whichcase]==1)
	{
	  oqs_NRabcd(a,b,c,d,inv_a,inv_b,inv_c,inv_d,aq,bq,cq,dq);
	  int nreal = oqs_solve_quadratic_real(aq, bq, &roots[0]);
	  nreal += oqs_solve_quadratic_real(cq, dq, &roots[nreal]);
	  if (rfact!=1.0)
	    {
	      for (k=0; k < nreal; k++)
		roots[k] *= rfact;
	    }
	  return nreal;
	}
      if (whichcase==0)
	{
	  return oqs_check_case2_double_real_root(l1, l2, l3, rfact, roots);
	}
      return 0;
    }
  else
    {
      if (realcase[whichcase]==1)
	{
	  /* if alpha1, beta1, alpha2 and beta2 are real first refine 
	   * the coefficient through a Newton-Raphson */
	  oqs_NRabcd(a,b,c,d,inv_a,inv_b,inv_c,inv_d,aq,bq,cq,dq);      
	  /* finally calculate the roots as roots of p1(x) and p2(x) (see end of sec. 2.1) */
	  oqs_solve_quadratic(aq,bq,&roots[0]);
	  oqs_solve_quadratic(cq,dq,&roots[2]);
	}
      else
	{
	  /* complex coefficients of p1 and p2 */
	  if (whichcase==0) // d2!=0
	    {
	      const cmplx acx(l1, acx_im);
	      const cmplx bcx(l3, bcx_im);
	      const cmplx cdiskr=acx*acx/((cmplx)4.0)-bcx;
	      /* calculate the roots as roots of p1(x) and p2(x) (see end of sec. 2.1) */
	      const cmplx scdiskr = sqrt(cdiskr);
	      const cmplx half_acx = -acx/((cmplx)2.0);
	      const cmplx zx1=half_acx+scdiskr;
	      const cmplx zx2=half_acx-scdiskr;
	      const cmplx zxmax = (abs(zx1) > abs(zx2)) ? zx1 : zx2;
	      const cmplx zxmin = (zxmax == cmplx(0.0)) ? cmplx(0.0) : bcx/zxmax;
	      roots[0]=zxmin;
	      roots[1]=conj(zxmin);
	      roots[2]=zxmax;
	      roots[3]=conj(zxmax);
	    }
	  else // d2 ~ 0
	    {
	      const cmplx acx(l1);
	      const cmplx bcx(l3, bcx_im);
	      const cmplx ccx(l1);
	      const cmplx dcx = conj(bcx);
	      cmplx cdiskr=sqrt(acx*acx-cmplx(4.0)*bcx);
	      cmplx zx1 = -cmplx(0.5)*(acx+cdiskr);
	      cmplx zx2 = -cmplx(0.5)*(acx-cdiskr);
	      cmplx zxmax = (abs(zx1) > abs(zx2)) ? zx1 : zx2;
	      cmplx zxmin = (zxmax == cmplx(0.0)) ? cmplx(0.0) : bcx/zxmax;
	      roots[0] = zxmax;
	      roots[1] = zxmin;
	      cdiskr=sqrt(ccx*ccx-cmplx(4.0)*dcx);
	      zx1 = -cmplx(0.5)*(ccx+cdiskr);
	      zx2 = -cmplx(0.5)*(ccx-cdiskr);
	      zxmax = (abs(zx1) > abs(zx2)) ? zx1 : zx2;
	      zxmin = (zxmax == cmplx(0.0)) ? cmplx(0.0) : dcx/zxmax;
	      roots[2]= zxmax;
	      roots[3]= zxmin;
	    }
	}
      if (rfact!=1.0)
	{
	  for (k=0; k < 4; k++)
	    {
	      roots[k] *= rfact;
	    }
	}
    }
}

template <class ntype, class cmplx, bool dynamic>
void quartic<ntype, cmplx, dynamic>::solve_monic(ntype a, ntype b, ntype c, ntype d, cmplx roots[4]) const
{
  /* USAGE:
   *
   * Stateless monic solver for the quartic equation
   *
   * x^4 + a*x^3 + b*x^2 + c*x + d = 0
   *
   * the four roots will be stored in the complex array roots[0..3]
   *
   * */
#if OQS_ENABLE_O6A && OQS_ENABLE_O6B
  if (OQS_UNLIKELY(d == ntype(0.0) || (a == ntype(0.0) && c == ntype(0.0))))
    {
      oqs_solve_special(a, b, c, d, roots);
      return;
    }
#elif OQS_ENABLE_O6A
  if (OQS_UNLIKELY(d == ntype(0.0)))
    {
      oqs_solve_d0(a, b, c, roots);
      return;
    }
#elif OQS_ENABLE_O6B
  if (OQS_UNLIKELY(a == ntype(0.0) && c == ntype(0.0)))
    {
      oqs_solve_biquadratic(b, d, roots);
      return;
    }
#endif
  oqs_solve_monic_impl<false>(a, b, c, d, roots);
}

template <class ntype, class cmplx, bool dynamic>
int quartic<ntype, cmplx, dynamic>::solve_monic_real(ntype a, ntype b, ntype c, ntype d, ntype roots[4]) const
{
  /* Stateless monic real-roots-only solver for x^4 + a*x^3 + b*x^2 + c*x + d = 0.
   * Writes real roots (including multiplicity) into roots[0..count-1] and returns count in 0..4. */
#if OQS_ENABLE_O6A && OQS_ENABLE_O6B
  if (OQS_UNLIKELY(d == ntype(0.0) || (a == ntype(0.0) && c == ntype(0.0))))
    {
      return oqs_solve_special_real(a, b, c, d, roots);
    }
#elif OQS_ENABLE_O6A
  if (OQS_UNLIKELY(d == ntype(0.0)))
    {
      return oqs_solve_d0_real(a, b, c, roots);
    }
#elif OQS_ENABLE_O6B
  if (OQS_UNLIKELY(a == ntype(0.0) && c == ntype(0.0)))
    {
      return oqs_solve_biquadratic_real(b, d, roots);
    }
#endif
  return oqs_solve_monic_impl<true>(a, b, c, d, roots);
}
template <class ntype, class cmplx, bool dynamic> void quartic<ntype,cmplx, dynamic>::oqs_quartic_solver(roots_vtype& roots)
{
  /* USAGE:
   *
   * This method calculates the roots of the quartic equation
   *
   * coeff[4]*x^4 + coeff[3]*x^3 + coeff[2]*x^2 + coeff[1]*x + coeff[0] = 0
   * 
   * if coeff[4] != 0 
   *
   * the four roots will be stored in the complex array roots roots[] 
   *
   * */
  if (coeff[4]==0.0)
    {
      cout << "That's not a quartic!\n";
      return;
    }

  solve_monic(cmon[3], cmon[2], cmon[1], cmon[0], &roots[0]);
}
template <class ntype, class cmplx, bool dynamic> void quartic<ntype,cmplx, dynamic>::oqs_quartic_solver_cmplx(roots_vtype& roots)      
{
  /* USAGE:
   *
   * This routine calculates the roots of the quartic equation (coeff[] may be complex here)
   *
   * coeff[4]*x^4 + coeff[3]*x^3 + coeff[2]*x^2 + coeff[1]*x + coeff[0] = 0
   * 
   * if coeff[4] != 0 
   *
   * the four roots will be stored in the complex array roots[] 
   *
   * */
  cmplx acx, bcx, ccx, dcx;
  cmplx l2m[3], d2m[3], bl311, dml3l3; 
  cmplx a,b,c,d,phi0,d2,l1,l2,l3,acxv[3],ccxv[3],gamma,del2;
  ntype res[3], resmin;
  ntype errmin, errv[3];
  int k1, k, kmin, nsol;
  ntype rfactsq, rfact=1.0;
  if (coeffc[4]==cmplx(0.0,0.0))
    {
      printf("That's not a quartic!\n");
      return;
    }
  a=cmonc[3];
  b=cmonc[2];
  c=cmonc[1];
  d=cmonc[0];
#if OQS_ENABLE_O6A && OQS_ENABLE_O6B
  if (OQS_UNLIKELY(d == cmplx(ntype(0.0)) || (a == cmplx(ntype(0.0)) && c == cmplx(ntype(0.0)))))
    {
      oqs_solve_special_cmplx(a, b, c, d, &roots[0]);
      return;
    }
#elif OQS_ENABLE_O6A
  if (OQS_UNLIKELY(d == cmplx(ntype(0.0))))
    {
      oqs_solve_d0_cmplx(a, b, c, &roots[0]);
      return;
    }
#elif OQS_ENABLE_O6B
  if (OQS_UNLIKELY(a == cmplx(ntype(0.0)) && c == cmplx(ntype(0.0))))
    {
      oqs_solve_biquadratic_cmplx(b, d, &roots[0]);
      return;
    }
#endif
  oqs_calc_phi0_cmplx(a,b,c,d,phi0,0);
  // simple polynomial rescaling
  if (OQS_UNLIKELY(isnan(phi0.real())||isinf(phi0.real())||
                   isnan(phi0.imag())||isinf(phi0.imag())))
    {
      rfact = scalfact;
      a = oqs_detail::cmplx_div_real(a, rfact);
      rfactsq = rfact*rfact;
      b = oqs_detail::cmplx_div_real(b, rfactsq);
      c = oqs_detail::cmplx_div_real(c, rfactsq*rfact);
      d = oqs_detail::cmplx_div_real(d, rfactsq*rfactsq);
      oqs_calc_phi0_cmplx(a,b,c,d,phi0, 1);
    }

  const ntype abs_a = oqs_detail::cmplx_abs(a);
  const ntype abs_b = oqs_detail::cmplx_abs(b);
  const ntype inv_a = (abs_a == ntype(0)) ? ntype(1) : (isinf(ntype(1) / abs_a) ? maxf : (ntype(1) / abs_a));
  const ntype inv_b = (abs_b == ntype(0)) ? ntype(1) : (isinf(ntype(1) / abs_b) ? maxf : (ntype(1) / abs_b));
  const ntype inv_c = oqs_inv_abs_cmplx(c);
  const ntype inv_d = oqs_inv_abs_cmplx(d);
  l1=oqs_detail::cmplx_scale(a, ntype(0.5));        /* eq. (16) */                                        
  if constexpr (oqs_detail::is_fast_ieee_cmplx_v<cmplx>)
    l3=oqs_detail::cmplx_scale(b, ntype(1.0) / ntype(6.0))+oqs_detail::cmplx_scale(phi0, ntype(0.5)); /* eq. (18) */
  else
    l3=oqs_detail::cmplx_div_real(b, ntype(6.0))+oqs_detail::cmplx_scale(phi0, ntype(0.5)); /* eq. (18) */                                
  del2=c-oqs_detail::cmplx_mul(a, l3);   /* defined just after eq. (27) */                               
  nsol=0;
  cmplx b23;
  if constexpr (oqs_detail::is_fast_ieee_cmplx_v<cmplx>)
    b23 = oqs_detail::cmplx_scale(b, ntype(2.0) / ntype(3.0));
  else
    b23 = oqs_detail::cmplx_div_real(oqs_detail::cmplx_scale(b, ntype(2.0)), ntype(3.0));
  const cmplx l1sq = oqs_detail::cmplx_sqr(l1);
  bl311 = b23 - phi0 - l1sq; /* This is d2 as defined in eq. (20)*/
  const ntype d2_scale = (ntype(2.0) / ntype(3.0)) * abs_b + oqs_detail::cmplx_abs(phi0) + ntype(0.25) * abs_a * abs_a;
  dml3l3 = d-oqs_detail::cmplx_sqr(l3);          /* This is d3 as defined in eq. (15) with d2=0 */
  /* Three possible solutions for d2 and l2 (see eqs. (28)) and discussion which follows).
   * Short-circuit on Candidate 1 when its residual is within 64*meps and bl311 did not suffer
   * severe cancellation (|bl311| >= (1/16)*d2_scale). */
  bool ldlt_accepted = false;
  ntype abs_d2 = ntype(0.0);
  if (bl311 != cmplx(0.0))
    {
      d2 = bl311;
      l2 = oqs_detail::cmplx_div(del2, oqs_detail::cmplx_scale(d2, ntype(2.0)));
      res[0] = oqs_calc_err_ldlt_cmplx(b, c, d, inv_b, inv_c, inv_d, d2, l1, l2, l3);
      abs_d2 = oqs_detail::cmplx_abs(bl311);
      if (res[0] <= ntype(64.0) * meps && abs_d2 >= ntype(0.0625) * d2_scale)
        {
          ldlt_accepted = true;
        }
      else
        {
          d2m[0] = d2;
          l2m[0] = l2;
          nsol = 1;
        }
    }
  if (OQS_UNLIKELY(!ldlt_accepted))
    {
      if (del2 != cmplx(0))
        {
          const cmplx l2_alt = oqs_detail::cmplx_div(oqs_detail::cmplx_scale(dml3l3, ntype(2.0)), del2);
          if (l2_alt != cmplx(0))
            {
              l2m[nsol] = l2_alt;
              d2m[nsol] = oqs_detail::cmplx_div(del2, oqs_detail::cmplx_scale(l2_alt, ntype(2.0)));
              res[nsol] = oqs_calc_err_ldlt_cmplx(b, c, d, inv_b, inv_c, inv_d, d2m[nsol], l1, l2m[nsol], l3);
              nsol++;
            }

          d2m[nsol] = bl311;
          l2m[nsol] = l2_alt;
          res[nsol] = oqs_calc_err_ldlt_cmplx(b, c, d, inv_b, inv_c, inv_d, d2m[nsol], l1, l2m[nsol], l3);
          nsol++;
        }
      if (nsol == 0)
        {
          l2 = d2 = cmplx(0.0);
          abs_d2 = ntype(0.0);
        }
      else
        {
          /* we select the (d2,l2) pair which minimizes errors */
          resmin = res[0];
          kmin = 0;
          for (k1 = 1; k1 < nsol; k1++)
            {
              if (res[k1] < resmin)
                {
                  resmin = res[k1];
                  kmin = k1;
                }
            }
          d2 = d2m[kmin];
          l2 = l2m[kmin];
          abs_d2 = oqs_detail::cmplx_abs(d2);
        }
    }
  /* Case I eqs. (37)-(40) */
  gamma=oqs_detail::cmplx_sqrt(-d2);                               
  acx=l1+gamma;                                  
  const cmplx gl2 = oqs_detail::cmplx_mul(gamma, l2);
  bcx=l3+gl2;                              
  ccx=l1-gamma;                                
  dcx=l3-gl2;                            
  if(oqs_detail::cmplx_abs_gt(bcx, dcx))
    dcx=oqs_detail::cmplx_div(d, bcx);     
  else if(oqs_detail::cmplx_abs_gt(dcx, bcx))
    bcx=oqs_detail::cmplx_div(d, dcx);    
  if (oqs_detail::cmplx_abs_gt(ccx, acx))
    {
      cmplx acx_cand = a - ccx;                  /* see eqs. (47) */
      errmin = oqs_calc_err_abc_cmplx(a, b, c, inv_a, inv_b, inv_c, acx_cand, bcx, ccx, dcx);
      if (errmin <= ntype(64.0) * meps)
        {
          acx = acx_cand;
        }
      else
        {
          acxv[0] = acx_cand;
          errv[0] = errmin;
          nsol = 1;
          if (dcx != cmplx(0))
            {
              acxv[nsol] = oqs_detail::cmplx_div(c - oqs_detail::cmplx_mul(bcx, ccx), dcx);   /* see eqs. (47) */
              errv[nsol] = oqs_calc_err_abc_cmplx(a, b, c, inv_a, inv_b, inv_c, acxv[nsol], bcx, ccx, dcx);
              nsol++;
            }
          if (ccx != cmplx(0)) 
            {
              acxv[nsol] = oqs_detail::cmplx_div(b - dcx - bcx, ccx);  /* see eqs. (47) */
              errv[nsol] = oqs_calc_err_abc_cmplx(a, b, c, inv_a, inv_b, inv_c, acxv[nsol], bcx, ccx, dcx);
              nsol++;
            }
          /* we select the value of acx (i.e. alpha1 in the manuscript) which minimizes errors */
          kmin = 0;
          for (k = 1; k < nsol; k++)
            {
              if (errv[k] < errmin)
                {
                  kmin = k;
                  errmin = errv[k];
                }
            }
          acx = acxv[kmin];
        }
    }
  else 
    {
      cmplx ccx_cand = a - acx;                    /* see eqs. (53) */
      errmin = oqs_calc_err_abc_cmplx(a, b, c, inv_a, inv_b, inv_c, acx, bcx, ccx_cand, dcx);
      if (errmin <= ntype(64.0) * meps)
        {
          ccx = ccx_cand;
        }
      else
        {
          ccxv[0] = ccx_cand;
          errv[0] = errmin;
          nsol = 1;
          if (bcx != cmplx(0))
            { 
              ccxv[nsol] = oqs_detail::cmplx_div(c - oqs_detail::cmplx_mul(acx, dcx), bcx);      /* see eqs. (53) */
              errv[nsol] = oqs_calc_err_abc_cmplx(a, b, c, inv_a, inv_b, inv_c, acx, bcx, ccxv[nsol], dcx);
              nsol++;
            }
          if (acx != cmplx(0))
            {
              ccxv[nsol] = oqs_detail::cmplx_div(b - bcx - dcx, acx);    /* see eqs. (53) */
              errv[nsol] = oqs_calc_err_abc_cmplx(a, b, c, inv_a, inv_b, inv_c, acx, bcx, ccxv[nsol], dcx);
              nsol++;
            }
          /* we select the value of ccx (i.e. alpha2 in the manuscript) which minimizes errors */
          kmin = 0;
          for (k = 1; k < nsol; k++)
            {
              if (errv[k] < errmin)
                {
                  kmin = k;
                  errmin = errv[k];
                }
            }
          ccx = ccxv[kmin];
        }
    }
  /* Case III: d2 is 0 or approximately 0 (in this case check which solution is better) */

  if (OQS_UNLIKELY(check_always_d20 || abs_d2 <= fact_d0*d2_scale)) 
    {
      const cmplx d3 = dml3l3;
      const ntype err0 = oqs_calc_err_d_ccmplx(errmin, d, inv_d, bcx, dcx);
      const cmplx smd3 = oqs_detail::cmplx_sqrt(-d3);
      const cmplx acx1 = l1;  
      cmplx bcx1 = l3 + smd3;
      const cmplx ccx1 = l1;
      cmplx dcx1 = l3 - smd3;

      if(oqs_detail::cmplx_abs_gt(bcx1, dcx1)) 
        dcx1=oqs_detail::cmplx_div(d, bcx1);                                        
      else if(oqs_detail::cmplx_abs_gt(dcx1, bcx1))
        bcx1=oqs_detail::cmplx_div(d, dcx1);                                       
      const ntype err1 = oqs_calc_err_abcd_ccmplx(a, b, c, d, inv_a, inv_b, inv_c, inv_d, acx1, bcx1, ccx1, dcx1);
      if (d2==cmplx(0) || err1 < err0)
        {
          acx = acx1;
          bcx = bcx1;
          ccx = ccx1;
          dcx = dcx1;
        }
    }
  if (OQS_UNLIKELY(acx.imag()==ntype(0) && bcx.imag()==ntype(0) && ccx.imag()==ntype(0) && dcx.imag()==ntype(0)))
    {
      /* if acx, bcx, ccx and dxc are all real do calculations with real numbers... */
      ntype aq=acx.real();
      ntype bq=bcx.real();
      ntype cq=ccx.real();
      ntype dq=dcx.real();
      oqs_NRabcd(a.real(),b.real(),c.real(),d.real(),aq,bq,cq,dq);      
      oqs_solve_quadratic(aq,bq,&roots[0]);
      oqs_solve_quadratic(cq,dq,&roots[2]);
    }
  else
    {
      /* first refine the coefficient through a Newton-Raphson */
      NRabcdCCmplx(a,b,c,d,inv_a,inv_b,inv_c,inv_d,acx,bcx,ccx,dcx);
      /* finally calculate the roots as roots of p1(x) and p2(x) (see end of sec. 2.1) */
      cmplx cdiskr=oqs_detail::cmplx_sqrt(oqs_detail::cmplx_sqr(acx)-oqs_detail::cmplx_scale(bcx, ntype(4.0)));
      cmplx zx1 = oqs_detail::cmplx_scale(acx+cdiskr, ntype(-0.5));
      cmplx zx2 = oqs_detail::cmplx_scale(acx-cdiskr, ntype(-0.5));
      cmplx zxmax = oqs_detail::cmplx_abs_gt(zx1, zx2) ? zx1 : zx2;
      cmplx zxmin = (zxmax==cmplx(0)) ? cmplx(0) : oqs_detail::cmplx_div(bcx, zxmax);
      roots[0] = zxmax;
      roots[1] = zxmin;
      cdiskr=oqs_detail::cmplx_sqrt(oqs_detail::cmplx_sqr(ccx)-oqs_detail::cmplx_scale(dcx, ntype(4.0)));
      zx1 = oqs_detail::cmplx_scale(ccx+cdiskr, ntype(-0.5));
      zx2 = oqs_detail::cmplx_scale(ccx-cdiskr, ntype(-0.5));
      zxmax = oqs_detail::cmplx_abs_gt(zx1, zx2) ? zx1 : zx2;
      zxmin = (zxmax==cmplx(0)) ? cmplx(0) : oqs_detail::cmplx_div(dcx, zxmax);
      roots[2]= zxmax;
      roots[3]= zxmin;
    }
  if (rfact!=ntype(1.0))
    {
      for (k=0; k < 4; k++)
        roots[k] = oqs_detail::cmplx_scale(roots[k], rfact);
    }
}

template <class ntype, class cmplx = std::complex<ntype>>
inline void solve_monic(ntype a, ntype b, ntype c, ntype d, cmplx roots[4])
{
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
}

template <class ntype, class cmplx = std::complex<ntype>, int N = 4>
inline void solve_monic(ntype a, ntype b, ntype c, ntype d, pvector<cmplx, N>& roots)
{
  solve_monic<ntype, cmplx>(a, b, c, d, &roots[0]);
}

template <class ntype, class cmplx = std::complex<ntype>>
inline int solve_monic_real(ntype a, ntype b, ntype c, ntype d, ntype roots[4])
{
  if constexpr (std::is_floating_point_v<ntype>)
    {
      static const quartic<ntype, cmplx, false> solver;
      return solver.solve_monic_real(a, b, c, d, roots);
    }
  else
    {
      const quartic<ntype, cmplx, false> solver;
      return solver.solve_monic_real(a, b, c, d, roots);
    }
}

template <class ntype, class cmplx = std::complex<ntype>, int N = 4>
inline int solve_monic_real(ntype a, ntype b, ntype c, ntype d, pvector<ntype, N>& roots)
{
  return solve_monic_real<ntype, cmplx>(a, b, c, d, &roots[0]);
}
#endif
