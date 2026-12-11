// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-quarticpp-Commercial
// Copyright (c) 2026 Cristiano De Michele
// See LICENSE (GPL-3.0) and LICENSE-COMMERCIAL.md for commercial licensing.

#ifndef QUARTICPP_BUILDING_DLL
#define QUARTICPP_BUILDING_DLL
#endif
#include "quarticpp_capi.h"

#include "../quartic_batch.hpp"
#include "../quartic_batch_omp.hpp"

#if defined(QUARTICPP_HAS_CMPLX_BATCH)
#include "../quartic_batch_cmplx.hpp"
#endif

#if defined(QUARTICPP_HAS_WARM_BATCH)
#include "../quartic_batch_warm.hpp"
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

extern "C" {

QUARTICPP_API void quarticpp_get_capabilities(int* has_avx2,
                                              int* has_fma,
                                              int* has_openmp,
                                              int* max_threads,
                                              int* has_cmplx_batch,
                                              int* has_warm_batch)
{
  if (has_avx2 != nullptr)
    {
#if defined(__AVX2__)
      *has_avx2 = 1;
#else
      *has_avx2 = 0;
#endif
    }
  if (has_fma != nullptr)
    {
#if defined(__FMA__)
      *has_fma = 1;
#else
      *has_fma = 0;
#endif
    }
  if (has_openmp != nullptr)
    {
#if defined(_OPENMP)
      *has_openmp = 1;
#else
      *has_openmp = 0;
#endif
    }
  if (max_threads != nullptr)
    {
#if defined(_OPENMP)
      *max_threads = omp_get_max_threads();
#else
      *max_threads = 1;
#endif
    }
  if (has_cmplx_batch != nullptr)
    {
#if defined(QUARTICPP_HAS_CMPLX_BATCH)
      *has_cmplx_batch = 1;
#else
      *has_cmplx_batch = 0;
#endif
    }
  if (has_warm_batch != nullptr)
    {
#if defined(QUARTICPP_HAS_WARM_BATCH)
      *has_warm_batch = 1;
#else
      *has_warm_batch = 0;
#endif
    }
}

QUARTICPP_API void quarticpp_solve_batch_double(size_t N,
                                                const double* a,
                                                const double* b,
                                                const double* c,
                                                const double* d,
                                                double* re0,
                                                double* re1,
                                                double* re2,
                                                double* re3,
                                                double* im0,
                                                double* im1,
                                                double* im2,
                                                double* im3)
{
  if (N == 0)
    return;
  solve_batch_double(N, a, b, c, d, re0, re1, re2, re3, im0, im1, im2, im3);
}

QUARTICPP_API void quarticpp_solve_batch_double_omp(size_t N,
                                                    const double* a,
                                                    const double* b,
                                                    const double* c,
                                                    const double* d,
                                                    double* re0,
                                                    double* re1,
                                                    double* re2,
                                                    double* re3,
                                                    double* im0,
                                                    double* im1,
                                                    double* im2,
                                                    double* im3,
                                                    size_t min_chunk)
{
  if (N == 0)
    return;
  solve_batch_double_omp(N, a, b, c, d, re0, re1, re2, re3, im0, im1, im2, im3, min_chunk);
}

QUARTICPP_API void quarticpp_solve_batch_real_double(size_t N,
                                                     const double* a,
                                                     const double* b,
                                                     const double* c,
                                                     const double* d,
                                                     double* r0,
                                                     double* r1,
                                                     double* r2,
                                                     double* r3,
                                                     int* nreal)
{
  if (N == 0)
    return;
  solve_batch_real_double(N, a, b, c, d, r0, r1, r2, r3, nreal);
}

QUARTICPP_API void quarticpp_solve_batch_real_double_omp(size_t N,
                                                         const double* a,
                                                         const double* b,
                                                         const double* c,
                                                         const double* d,
                                                         double* r0,
                                                         double* r1,
                                                         double* r2,
                                                         double* r3,
                                                         int* nreal,
                                                         size_t min_chunk)
{
  if (N == 0)
    return;
  solve_batch_real_double_omp(N, a, b, c, d, r0, r1, r2, r3, nreal, min_chunk);
}

QUARTICPP_API void quarticpp_solve_batch_float(size_t N,
                                               const float* a,
                                               const float* b,
                                               const float* c,
                                               const float* d,
                                               float* re0,
                                               float* re1,
                                               float* re2,
                                               float* re3,
                                               float* im0,
                                               float* im1,
                                               float* im2,
                                               float* im3)
{
  if (N == 0)
    return;
  solve_batch_float(N, a, b, c, d, re0, re1, re2, re3, im0, im1, im2, im3);
}

QUARTICPP_API void quarticpp_solve_batch_float_omp(size_t N,
                                                   const float* a,
                                                   const float* b,
                                                   const float* c,
                                                   const float* d,
                                                   float* re0,
                                                   float* re1,
                                                   float* re2,
                                                   float* re3,
                                                   float* im0,
                                                   float* im1,
                                                   float* im2,
                                                   float* im3,
                                                   size_t min_chunk)
{
  if (N == 0)
    return;
  solve_batch_float_omp(N, a, b, c, d, re0, re1, re2, re3, im0, im1, im2, im3, min_chunk);
}

#if defined(QUARTICPP_HAS_CMPLX_BATCH)
QUARTICPP_API void quarticpp_solve_batch_cmplx_double(size_t N,
                                                      const double* ar,
                                                      const double* ai,
                                                      const double* br,
                                                      const double* bi,
                                                      const double* cr,
                                                      const double* ci,
                                                      const double* dr,
                                                      const double* di,
                                                      double* re0,
                                                      double* re1,
                                                      double* re2,
                                                      double* re3,
                                                      double* im0,
                                                      double* im1,
                                                      double* im2,
                                                      double* im3)
{
  if (N == 0)
    return;
  solve_batch_cmplx_double(N, ar, ai, br, bi, cr, ci, dr, di,
                           re0, re1, re2, re3, im0, im1, im2, im3);
}

QUARTICPP_API void quarticpp_solve_batch_cmplx_double_omp(size_t N,
                                                          const double* ar,
                                                          const double* ai,
                                                          const double* br,
                                                          const double* bi,
                                                          const double* cr,
                                                          const double* ci,
                                                          const double* dr,
                                                          const double* di,
                                                          double* re0,
                                                          double* re1,
                                                          double* re2,
                                                          double* re3,
                                                          double* im0,
                                                          double* im1,
                                                          double* im2,
                                                          double* im3,
                                                          size_t min_chunk)
{
  if (N == 0)
    return;
  solve_batch_cmplx_double_omp(N,
                               ar, ai, br, bi, cr, ci, dr, di,
                               re0, re1, re2, re3,
                               im0, im1, im2, im3,
                               min_chunk);
}
#endif /* QUARTICPP_HAS_CMPLX_BATCH */

#if defined(QUARTICPP_HAS_WARM_BATCH)
QUARTICPP_API size_t quarticpp_try_solve_batch_warm_double(size_t N,
                                                           const double* a,
                                                           const double* b,
                                                           const double* c,
                                                           const double* d,
                                                           double* re0,
                                                           double* re1,
                                                           double* re2,
                                                           double* re3,
                                                           double* im0,
                                                           double* im1,
                                                           double* im2,
                                                           double* im3,
                                                           double* hint_aq,
                                                           double* hint_bq,
                                                           double* hint_cq,
                                                           double* hint_dq,
                                                           uint8_t* hint_valid,
                                                           uint8_t* hit_mask,
                                                           double err_gate,
                                                           int max_iters)
{
  if (N == 0)
    return 0;
  QuarticBatchWarmHintsDouble hints{hint_aq, hint_bq, hint_cq, hint_dq, hint_valid};
  return try_solve_batch_warm_double(N, a, b, c, d,
                                     re0, re1, re2, re3,
                                     im0, im1, im2, im3,
                                     hints, hit_mask, err_gate, max_iters);
}

QUARTICPP_API size_t quarticpp_try_solve_batch_warm_double_omp(size_t N,
                                                               const double* a,
                                                               const double* b,
                                                               const double* c,
                                                               const double* d,
                                                               double* re0,
                                                               double* re1,
                                                               double* re2,
                                                               double* re3,
                                                               double* im0,
                                                               double* im1,
                                                               double* im2,
                                                               double* im3,
                                                               double* hint_aq,
                                                               double* hint_bq,
                                                               double* hint_cq,
                                                               double* hint_dq,
                                                               uint8_t* hint_valid,
                                                               uint8_t* hit_mask,
                                                               double err_gate,
                                                               int max_iters,
                                                               size_t min_chunk)
{
  if (N == 0)
    return 0;
  QuarticBatchWarmHintsDouble hints{hint_aq, hint_bq, hint_cq, hint_dq, hint_valid};
  return try_solve_batch_warm_double_omp(N, a, b, c, d,
                                         re0, re1, re2, re3,
                                         im0, im1, im2, im3,
                                         hints, hit_mask, err_gate, max_iters, min_chunk);
}

QUARTICPP_API size_t quarticpp_solve_batch_warm_double(size_t N,
                                                       const double* a,
                                                       const double* b,
                                                       const double* c,
                                                       const double* d,
                                                       double* re0,
                                                       double* re1,
                                                       double* re2,
                                                       double* re3,
                                                       double* im0,
                                                       double* im1,
                                                       double* im2,
                                                       double* im3,
                                                       double* hint_aq,
                                                       double* hint_bq,
                                                       double* hint_cq,
                                                       double* hint_dq,
                                                       uint8_t* hint_valid,
                                                       double err_gate,
                                                       int max_iters)
{
  if (N == 0)
    return 0;
  QuarticBatchWarmHintsDouble hints{hint_aq, hint_bq, hint_cq, hint_dq, hint_valid};
  return solve_batch_warm_double(N, a, b, c, d,
                                 re0, re1, re2, re3,
                                 im0, im1, im2, im3,
                                 hints, err_gate, max_iters);
}

QUARTICPP_API size_t quarticpp_solve_batch_warm_double_omp(size_t N,
                                                           const double* a,
                                                           const double* b,
                                                           const double* c,
                                                           const double* d,
                                                           double* re0,
                                                           double* re1,
                                                           double* re2,
                                                           double* re3,
                                                           double* im0,
                                                           double* im1,
                                                           double* im2,
                                                           double* im3,
                                                           double* hint_aq,
                                                           double* hint_bq,
                                                           double* hint_cq,
                                                           double* hint_dq,
                                                           uint8_t* hint_valid,
                                                           double err_gate,
                                                           int max_iters,
                                                           size_t min_chunk)
{
  if (N == 0)
    return 0;
  QuarticBatchWarmHintsDouble hints{hint_aq, hint_bq, hint_cq, hint_dq, hint_valid};
  return solve_batch_warm_double_omp(N, a, b, c, d,
                                     re0, re1, re2, re3,
                                     im0, im1, im2, im3,
                                     hints, err_gate, max_iters, min_chunk);
}
#endif /* QUARTICPP_HAS_WARM_BATCH */

} /* extern "C" */
