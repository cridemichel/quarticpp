#include "quartic.hpp"
#include "quartic_batch.hpp"
#include "quartic_batch_omp.hpp"
#include "quartic_warm.hpp"

#include <cmath>
#include <complex>
#include <iostream>

int main() {
  // 1. Scalar solve_monic & solve_monic_real
  std::complex<double> r[4];
  solve_monic(-10.0, 35.0, -50.0, 24.0, r);

  double rr[4] = {0.0, 0.0, 0.0, 0.0};
  int nr = solve_monic_real(-10.0, 35.0, -50.0, 24.0, rr);
  if (nr != 4) {
    std::cerr << "consumer_smoke: expected 4 real roots, got " << nr << "\n";
    return 1;
  }

  // 2. Warm-start continuation
  QuarticFactorHint<double> hint;
  (void)solve_monic_warm(-10.0, 35.0, -50.0, 24.0, r, hint);
  if (!hint.valid || !try_solve_monic_warm(-10.0 + 1e-6, 35.0, -50.0, 24.0, r, hint)) {
    std::cerr << "consumer_smoke: warm-start failed\n";
    return 1;
  }

  // 3. Batch API
  double a = -10.0, b = 35.0, c = -50.0, d = 24.0;
  double re0, re1, re2, re3, im0, im1, im2, im3;
  solve_batch_double_omp(1, &a, &b, &c, &d,
                         &re0, &re1, &re2, &re3,
                         &im0, &im1, &im2, &im3);
  const double sum = re0 + re1 + re2 + re3;
  if (std::abs(sum - 10.0) > 1e-12) {
    std::cerr << "consumer_smoke: unexpected root sum " << sum << "\n";
    return 1;
  }

  std::cout << "[PASS] cmake_consumer_smoke\n";
  return 0;
}
