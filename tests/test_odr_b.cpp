// Multi-TU ODR verification (Translation Unit B).
// Includes every public header in reverse order to also check include-order independence.

#include "../quartic_warm.hpp"
#include "../quartic_batch_omp.hpp"
#include "../quartic_batch_warm.hpp"
#include "../quartic_batch_cmplx.hpp"
#include "../quartic_batch.hpp"
#include "../quartic.hpp"
#include "../pvector.hpp"

#include <cmath>
#include <complex>
#include <iostream>

int odr_check_tu_b() {
  float fa = -10.0f, fb = 35.0f, fc = -50.0f, fd = 24.0f;
  float re0, re1, re2, re3, im0, im1, im2, im3;
  solve_batch_float_omp(1, &fa, &fb, &fc, &fd,
                        &re0, &re1, &re2, &re3,
                        &im0, &im1, &im2, &im3);
  float sum = re0 + re1 + re2 + re3;
  if (std::abs(sum - 10.0f) > 1e-3f) {
    std::cerr << "[FAIL] test_odr_b: unexpected float root sum " << sum << "\n";
    return 1;
  }

  QuarticFactorHint<double> hint;
  double rr[4] = {0.0, 0.0, 0.0, 0.0};
  int nr = solve_monic_real_warm(-10.0, 35.0, -50.0, 24.0, rr, hint);
  if (nr != 4 || !hint.valid) {
    std::cerr << "[FAIL] test_odr_b: real warm-start failed\n";
    return 1;
  }

  double da = -10.0, db = 35.0, dc = -50.0, dd = 24.0, dz = 0.0;
  double dre0, dre1, dre2, dre3, dim0, dim1, dim2, dim3;
  solve_batch_cmplx_double(1, &da, &dz, &db, &dz, &dc, &dz, &dd, &dz,
                           &dre0, &dre1, &dre2, &dre3,
                           &dim0, &dim1, &dim2, &dim3);
  if (std::abs((dre0 + dre1 + dre2 + dre3) - 10.0) > 1e-10) {
    std::cerr << "[FAIL] test_odr_b: complex batch root sum mismatch\n";
    return 1;
  }

  pvector<double, 4> pv;
  pv << 1.0, 2.0, 3.0, 4.0;
  if (std::abs(pv.dot(pv) - 30.0) > 1e-12) {
    std::cerr << "[FAIL] test_odr_b: pvector dot mismatch\n";
    return 1;
  }
  return 0;
}
