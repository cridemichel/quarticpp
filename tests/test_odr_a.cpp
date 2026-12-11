// Multi-TU ODR verification (Translation Unit A).
// Includes every public header in quarticpp and invokes representative
// free functions and templates; linked together with test_odr_b.cpp.

#include "../pvector.hpp"
#include "../quartic.hpp"
#include "../quartic_batch.hpp"
#include "../quartic_batch_cmplx.hpp"
#include "../quartic_batch_warm.hpp"
#include "../quartic_batch_omp.hpp"
#include "../quartic_warm.hpp"

#include <cmath>
#include <complex>
#include <iostream>

int odr_check_tu_b();

int main() {
  std::complex<double> r[4];
  solve_monic(-10.0, 35.0, -50.0, 24.0, r);

  double rr[4] = {0.0, 0.0, 0.0, 0.0};
  int nr = solve_monic_real(-10.0, 35.0, -50.0, 24.0, rr);
  if (nr != 4) {
    std::cerr << "[FAIL] test_odr_a: expected 4 real roots, got " << nr << "\n";
    return 1;
  }

  QuarticFactorHint<double> hint;
  std::complex<double> wr[4];
  (void)solve_monic_warm(-10.0, 35.0, -50.0, 24.0, wr, hint);
  if (!hint.valid || !try_solve_monic_warm(-10.0, 35.0, -50.0, 24.0, wr, hint)) {
    std::cerr << "[FAIL] test_odr_a: warm-start failed\n";
    return 1;
  }

  double a = -10.0, b = 35.0, c = -50.0, d = 24.0;
  double re0, re1, re2, re3, im0, im1, im2, im3;
  solve_batch_double_omp(1, &a, &b, &c, &d,
                         &re0, &re1, &re2, &re3,
                         &im0, &im1, &im2, &im3);
  double r0, r1, r2, r3;
  int bnr = 0;
  solve_batch_real_double_omp(1, &a, &b, &c, &d, &r0, &r1, &r2, &r3, &bnr);
  if (bnr != 4) {
    std::cerr << "[FAIL] test_odr_a: batch real expected 4, got " << bnr << "\n";
    return 1;
  }

  double z = 0.0;
  solve_batch_cmplx_double_omp(1, &a, &z, &b, &z, &c, &z, &d, &z,
                               &re0, &re1, &re2, &re3,
                               &im0, &im1, &im2, &im3);

  double haq = 0.0, hbq = 0.0, hcq = 0.0, hdq = 0.0;
  std::uint8_t hvalid = 0;
  QuarticBatchWarmHintsDouble bh{&haq, &hbq, &hcq, &hdq, &hvalid};
  (void)solve_batch_warm_double_omp(1, &a, &b, &c, &d,
                                    &re0, &re1, &re2, &re3,
                                    &im0, &im1, &im2, &im3, bh);
  if (!hvalid) {
    std::cerr << "[FAIL] test_odr_a: warm batch hint not populated\n";
    return 1;
  }

  if (odr_check_tu_b() != 0) {
    return 1;
  }
  std::cout << "[PASS] headers_multi_tu_odr\n";
  return 0;
}
