/* SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-quarticpp-Commercial */
/* Copyright (c) 2026 Cristiano De Michele */
/* See LICENSE (GPL-3.0) and LICENSE-COMMERCIAL.md for commercial licensing. */

#ifndef QUARTICPP_CAPI_H
#define QUARTICPP_CAPI_H

#include <stddef.h>
#include <stdint.h>

#if defined(_WIN32)
  #if defined(QUARTICPP_BUILDING_DLL)
    #define QUARTICPP_API __declspec(dllexport)
  #else
    #define QUARTICPP_API __declspec(dllimport)
  #endif
#elif defined(__GNUC__) || defined(__clang__)
  #define QUARTICPP_API __attribute__((visibility("default")))
#else
  #define QUARTICPP_API
#endif

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Query compile-time & runtime capabilities of the shared library.
 * Any output pointer may be NULL.
 */
QUARTICPP_API void quarticpp_get_capabilities(int* has_avx2,
                                              int* has_fma,
                                              int* has_openmp,
                                              int* max_threads,
                                              int* has_cmplx_batch,
                                              int* has_warm_batch);

/*
 * Solve N monic real-coefficient quartics:
 *   x^4 + a[i]*x^3 + b[i]*x^2 + c[i]*x + d[i] = 0
 * in double precision, storing the 4 complex roots in SoA layout
 * (re0..re3, im0..im3), each of length N.
 */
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
                                                double* im3);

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
                                                    size_t min_chunk);

/*
 * Solve N monic real-coefficient quartics in double precision, extracting
 * only the real roots into r0..r3 and the real-root count (0, 2, or 4)
 * into nreal[i].
 */
QUARTICPP_API void quarticpp_solve_batch_real_double(size_t N,
                                                     const double* a,
                                                     const double* b,
                                                     const double* c,
                                                     const double* d,
                                                     double* r0,
                                                     double* r1,
                                                     double* r2,
                                                     double* r3,
                                                     int* nreal);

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
                                                         size_t min_chunk);

/*
 * Solve N monic real-coefficient quartics in single precision (float),
 * storing the 4 complex roots in SoA layout (re0..re3, im0..im3).
 */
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
                                               float* im3);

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
                                                   size_t min_chunk);

#if defined(QUARTICPP_HAS_CMPLX_BATCH)
/*
 * Extension hook (#3): Solve N monic complex-coefficient quartics in SoA layout.
 */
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
                                                      double* im3);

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
                                                          size_t min_chunk);
#endif /* QUARTICPP_HAS_CMPLX_BATCH */

#if defined(QUARTICPP_HAS_WARM_BATCH)
/*
 * Extension hook (#4): Vectorized warm-start batch solvers with caller-owned
 * SoA quadratic-factor hints (aq, bq, cq, dq, valid).
 */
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
                                                           int max_iters);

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
                                                               size_t min_chunk);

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
                                                       int max_iters);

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
                                                           size_t min_chunk);
#endif /* QUARTICPP_HAS_WARM_BATCH */

#ifdef __cplusplus
}
#endif

#endif /* QUARTICPP_CAPI_H */
