// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-quarticpp-Commercial
// Copyright (c) 2026 Cristiano De Michele
// See LICENSE (GPL-3.0) and LICENSE-COMMERCIAL.md for commercial licensing.

#ifndef QUARTIC_BATCH_OMP_HPP
#define QUARTIC_BATCH_OMP_HPP

#include "./quartic_batch.hpp"
#include "./quartic_batch_cmplx.hpp"
#include "./quartic_batch_warm.hpp"

#include <cstddef>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace oqs_batch_omp_detail {

template <class Fn>
inline void dispatch_chunks(std::size_t N, std::size_t min_chunk, Fn&& fn) noexcept
{
  if (N == 0)
    return;

#ifdef _OPENMP
  const std::size_t eff_min =
      (min_chunk < std::size_t(8)) ? std::size_t(8) : ((min_chunk + std::size_t(7)) & ~std::size_t(7));

  if (N / std::size_t(2) >= eff_min)
    {
      const int max_threads = omp_get_max_threads();
      if (max_threads > 1)
        {
          const std::size_t max_by_chunk = N / eff_min;
          const std::size_t workers =
              (static_cast<std::size_t>(max_threads) < max_by_chunk)
                  ? static_cast<std::size_t>(max_threads)
                  : max_by_chunk;
          const std::size_t raw_chunk = (N + workers - std::size_t(1)) / workers;
          const std::size_t chunk = (raw_chunk + std::size_t(7)) & ~std::size_t(7);
          const int num_chunks = static_cast<int>((N + chunk - std::size_t(1)) / chunk);

          if (num_chunks > 1)
            {
#pragma omp parallel for schedule(static, 1) num_threads(num_chunks)
              for (int t = 0; t < num_chunks; ++t)
                {
                  const std::size_t start = static_cast<std::size_t>(t) * chunk;
                  const std::size_t rem = N - start;
                  const std::size_t count = (rem < chunk) ? rem : chunk;
                  fn(start, count);
                }
              return;
            }
        }
    }
#else
  (void)min_chunk;
#endif

  fn(std::size_t(0), N);
}

template <class Fn>
inline std::size_t dispatch_chunks_4_sum(std::size_t N, std::size_t min_chunk, Fn&& fn) noexcept
{
  if (N == 0)
    return 0;

#ifdef _OPENMP
  const std::size_t eff_min =
      (min_chunk < std::size_t(4)) ? std::size_t(4) : ((min_chunk + std::size_t(3)) & ~std::size_t(3));

  if (N / std::size_t(2) >= eff_min)
    {
      const int max_threads = omp_get_max_threads();
      if (max_threads > 1)
        {
          const std::size_t max_by_chunk = N / eff_min;
          const std::size_t workers =
              (static_cast<std::size_t>(max_threads) < max_by_chunk)
                  ? static_cast<std::size_t>(max_threads)
                  : max_by_chunk;
          const std::size_t raw_chunk = (N + workers - std::size_t(1)) / workers;
          const std::size_t chunk = (raw_chunk + std::size_t(3)) & ~std::size_t(3);
          const int num_chunks = static_cast<int>((N + chunk - std::size_t(1)) / chunk);

          if (num_chunks > 1)
            {
              std::size_t total_hits = 0;
#pragma omp parallel for schedule(static) num_threads(num_chunks) reduction(+ : total_hits)
              for (int t = 0; t < num_chunks; ++t)
                {
                  const std::size_t start = static_cast<std::size_t>(t) * chunk;
                  const std::size_t rem = N - start;
                  const std::size_t count = (rem < chunk) ? rem : chunk;
                  total_hits += fn(start, count);
                }
              return total_hits;
            }
        }
    }
#else
  (void)min_chunk;
#endif

  return fn(std::size_t(0), N);
}

} // namespace oqs_batch_omp_detail

// ============================================================================
// Opt-in OpenMP Parallel Batch Solvers (O8d)
// ============================================================================

inline void solve_batch_double_omp(std::size_t N,
                                   const double* a, const double* b,
                                   const double* c, const double* d,
                                   double* re0, double* re1, double* re2, double* re3,
                                   double* im0, double* im1, double* im2, double* im3,
                                   std::size_t min_chunk = 4096) noexcept
{
  oqs_batch_omp_detail::dispatch_chunks(N, min_chunk, [=](std::size_t start, std::size_t count) noexcept {
    solve_batch_double(count,
                       a + start, b + start, c + start, d + start,
                       re0 + start, re1 + start, re2 + start, re3 + start,
                       im0 + start, im1 + start, im2 + start, im3 + start);
  });
}

inline void solve_batch_double_omp(std::size_t N,
                                   const double* a, const double* b,
                                   const double* c, const double* d,
                                   double* const re[4], double* const im[4],
                                   std::size_t min_chunk = 4096) noexcept
{
  solve_batch_double_omp(N, a, b, c, d,
                         re[0], re[1], re[2], re[3],
                         im[0], im[1], im[2], im[3],
                         min_chunk);
}

inline void solve_batch_real_double_omp(std::size_t N,
                                        const double* a, const double* b,
                                        const double* c, const double* d,
                                        double* r0, double* r1, double* r2, double* r3,
                                        int* nreal,
                                        std::size_t min_chunk = 4096) noexcept
{
  oqs_batch_omp_detail::dispatch_chunks(N, min_chunk, [=](std::size_t start, std::size_t count) noexcept {
    solve_batch_real_double(count,
                            a + start, b + start, c + start, d + start,
                            r0 + start, r1 + start, r2 + start, r3 + start,
                            nreal + start);
  });
}

inline void solve_batch_real_double_omp(std::size_t N,
                                        const double* a, const double* b,
                                        const double* c, const double* d,
                                        double* const r[4], int* nreal,
                                        std::size_t min_chunk = 4096) noexcept
{
  solve_batch_real_double_omp(N, a, b, c, d,
                              r[0], r[1], r[2], r[3],
                              nreal, min_chunk);
}

inline void solve_batch_float_omp(std::size_t N,
                                  const float* a, const float* b,
                                  const float* c, const float* d,
                                  float* re0, float* re1, float* re2, float* re3,
                                  float* im0, float* im1, float* im2, float* im3,
                                  std::size_t min_chunk = 8192) noexcept
{
  oqs_batch_omp_detail::dispatch_chunks(N, min_chunk, [=](std::size_t start, std::size_t count) noexcept {
    solve_batch_float(count,
                      a + start, b + start, c + start, d + start,
                      re0 + start, re1 + start, re2 + start, re3 + start,
                      im0 + start, im1 + start, im2 + start, im3 + start);
  });
}

inline void solve_batch_float_omp(std::size_t N,
                                  const float* a, const float* b,
                                  const float* c, const float* d,
                                  float* const re[4], float* const im[4],
                                  std::size_t min_chunk = 8192) noexcept
{
  solve_batch_float_omp(N, a, b, c, d,
                        re[0], re[1], re[2], re[3],
                        im[0], im[1], im[2], im[3],
                        min_chunk);
}

inline void solve_batch_cmplx_double_omp(std::size_t N,
                                         const double* ar, const double* ai,
                                         const double* br, const double* bi,
                                         const double* cr, const double* ci,
                                         const double* dr, const double* di,
                                         double* re0, double* re1, double* re2, double* re3,
                                         double* im0, double* im1, double* im2, double* im3,
                                         std::size_t min_chunk = 2048) noexcept
{
  oqs_batch_omp_detail::dispatch_chunks(N, min_chunk, [=](std::size_t start, std::size_t count) noexcept {
    solve_batch_cmplx_double(count,
                             ar + start, ai + start, br + start, bi + start,
                             cr + start, ci + start, dr + start, di + start,
                             re0 + start, re1 + start, re2 + start, re3 + start,
                             im0 + start, im1 + start, im2 + start, im3 + start);
  });
}

inline void solve_batch_cmplx_double_omp(std::size_t N,
                                         const double* ar, const double* ai,
                                         const double* br, const double* bi,
                                         const double* cr, const double* ci,
                                         const double* dr, const double* di,
                                         double* const re[4], double* const im[4],
                                         std::size_t min_chunk = 2048) noexcept
{
  solve_batch_cmplx_double_omp(N,
                               ar, ai, br, bi, cr, ci, dr, di,
                               re[0], re[1], re[2], re[3],
                               im[0], im[1], im[2], im[3],
                               min_chunk);
}

inline std::size_t try_solve_batch_warm_double_omp(
    std::size_t N,
    const double* a, const double* b, const double* c, const double* d,
    double* re0, double* re1, double* re2, double* re3,
    double* im0, double* im1, double* im2, double* im3,
    const QuarticBatchWarmHintsDouble& hints,
    std::uint8_t* hit_mask,
    double err_gate = 0.25,
    int max_iters = 5,
    std::size_t min_chunk = 4096) noexcept
{
  if (N == 0)
    return 0;

  if (!oqs_batch_warm_detail::hints_have_storage(hints))
    {
      if (hit_mask != nullptr)
        std::memset(hit_mask, 0, N);
      return 0;
    }

  double* const h_aq = hints.aq;
  double* const h_bq = hints.bq;
  double* const h_cq = hints.cq;
  double* const h_dq = hints.dq;
  std::uint8_t* const h_valid = hints.valid;

  return oqs_batch_omp_detail::dispatch_chunks_4_sum(
      N, min_chunk, [=](std::size_t start, std::size_t count) noexcept -> std::size_t {
        QuarticBatchWarmHintsDouble sub{h_aq + start, h_bq + start,
                                        h_cq + start, h_dq + start,
                                        h_valid + start};
        std::uint8_t* sub_mask = (hit_mask != nullptr) ? (hit_mask + start) : nullptr;
        return try_solve_batch_warm_double(
            count,
            a + start, b + start, c + start, d + start,
            re0 + start, re1 + start, re2 + start, re3 + start,
            im0 + start, im1 + start, im2 + start, im3 + start,
            sub, sub_mask, err_gate, max_iters);
      });
}

inline std::size_t try_solve_batch_warm_double_omp(
    std::size_t N,
    const double* a, const double* b, const double* c, const double* d,
    double* const re[4], double* const im[4],
    const QuarticBatchWarmHintsDouble& hints,
    std::uint8_t* hit_mask,
    double err_gate = 0.25,
    int max_iters = 5,
    std::size_t min_chunk = 4096) noexcept
{
  return try_solve_batch_warm_double_omp(
      N, a, b, c, d,
      re[0], re[1], re[2], re[3],
      im[0], im[1], im[2], im[3],
      hints, hit_mask, err_gate, max_iters, min_chunk);
}

inline std::size_t solve_batch_warm_double_omp(
    std::size_t N,
    const double* a, const double* b, const double* c, const double* d,
    double* re0, double* re1, double* re2, double* re3,
    double* im0, double* im1, double* im2, double* im3,
    const QuarticBatchWarmHintsDouble& hints,
    double err_gate = 0.25,
    int max_iters = 5,
    std::size_t min_chunk = 4096) noexcept
{
  if (N == 0)
    return 0;

  if (!oqs_batch_warm_detail::hints_have_storage(hints))
    {
      solve_batch_double_omp(N, a, b, c, d, re0, re1, re2, re3, im0, im1, im2, im3, min_chunk);
      return 0;
    }

  double* const h_aq = hints.aq;
  double* const h_bq = hints.bq;
  double* const h_cq = hints.cq;
  double* const h_dq = hints.dq;
  std::uint8_t* const h_valid = hints.valid;

  return oqs_batch_omp_detail::dispatch_chunks_4_sum(
      N, min_chunk, [=](std::size_t start, std::size_t count) noexcept -> std::size_t {
        QuarticBatchWarmHintsDouble sub{h_aq + start, h_bq + start,
                                        h_cq + start, h_dq + start,
                                        h_valid + start};
        return solve_batch_warm_double(
            count,
            a + start, b + start, c + start, d + start,
            re0 + start, re1 + start, re2 + start, re3 + start,
            im0 + start, im1 + start, im2 + start, im3 + start,
            sub, err_gate, max_iters);
      });
}

inline std::size_t solve_batch_warm_double_omp(
    std::size_t N,
    const double* a, const double* b, const double* c, const double* d,
    double* const re[4], double* const im[4],
    const QuarticBatchWarmHintsDouble& hints,
    double err_gate = 0.25,
    int max_iters = 5,
    std::size_t min_chunk = 4096) noexcept
{
  return solve_batch_warm_double_omp(
      N, a, b, c, d,
      re[0], re[1], re[2], re[3],
      im[0], im[1], im[2], im[3],
      hints, err_gate, max_iters, min_chunk);
}

#endif // QUARTIC_BATCH_OMP_HPP
