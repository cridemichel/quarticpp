// Repeatable error-stability and CPU-timing regression benchmark following
// Sections 3.2 (Samples A-F) and 3.3 (Tables 5-6) of:
// A. G. Orellana & C. De Michele, ACM Trans. Math. Softw. 46, 2, Art. 20 (2020).
//
// Usage:
//   bench_regression [--mode=all|stab|time] [--stab-n=250000] [--time-n=1000000] [--runs=10]

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <vector>

#include "../quartic.hpp"

using cd = std::complex<double>;
using cld = std::complex<long double>;

static constexpr int kPerm[24][4] = {
    {0, 1, 2, 3}, {0, 1, 3, 2}, {0, 2, 1, 3}, {0, 2, 3, 1}, {0, 3, 1, 2}, {0, 3, 2, 1},
    {1, 0, 2, 3}, {1, 0, 3, 2}, {1, 2, 0, 3}, {1, 2, 3, 0}, {1, 3, 0, 2}, {1, 3, 2, 0},
    {2, 0, 1, 3}, {2, 0, 3, 1}, {2, 1, 0, 3}, {2, 1, 3, 0}, {2, 3, 0, 1}, {2, 3, 1, 0},
    {3, 0, 1, 2}, {3, 0, 2, 1}, {3, 1, 0, 2}, {3, 1, 2, 0}, {3, 2, 0, 1}, {3, 2, 1, 0}};

static inline void coeffs_from_roots(const cld r[4], double out[5]) {
  cld s1 = -(r[0] + r[1] + r[2] + r[3]);
  cld s2 = r[0] * r[1] + (r[0] + r[1]) * (r[2] + r[3]) + r[2] * r[3];
  cld s3 = -r[0] * r[1] * (r[2] + r[3]) - r[2] * r[3] * (r[0] + r[1]);
  cld s4 = r[0] * r[1] * r[2] * r[3];
  out[0] = static_cast<double>(s4.real());
  out[1] = static_cast<double>(s3.real());
  out[2] = static_cast<double>(s2.real());
  out[3] = static_cast<double>(s1.real());
  out[4] = 1.0;
}

static inline void match_errors(const pvector<cd, 4>& sol, const cd ex[4], double errs[4]) {
  int best = 0;
  double vmin = std::numeric_limits<double>::infinity();
  for (int p = 0; p < 24; ++p) {
    double v = 0.0;
    for (int k = 0; k < 4; ++k) {
      double ae = std::abs(ex[k]);
      double d = std::abs(sol.v[kPerm[p][k]] - ex[k]);
      v += (ae == 0.0) ? d : (d / ae);
    }
    if (v < vmin) {
      vmin = v;
      best = p;
    }
  }
  for (int k = 0; k < 4; ++k) {
    double ae = std::abs(ex[k]);
    double d = std::abs(sol.v[kPerm[best][k]] - ex[k]);
    errs[k] = (ae == 0.0) ? d : (d / ae);
  }
}

static int run_stability(int N) {
  std::cout << "=== Statistical Error Stability (Sec. 3.2, N=" << N
            << " quartics/sample, " << (4LL * N) << " roots/sample) ===\n";
  const char* names[6] = {"A", "B", "C", "D", "E", "F"};
  const double thresh[6] = {1e-14, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4};

  quartic<double> Q;
  pvector<double, 5> cpv;
  pvector<cd, 4> r;
  int failures = 0;

  for (int s = 0; s < 6; ++s) {
    std::mt19937_64 rng(4242ULL + static_cast<uint64_t>(s));
    std::uniform_real_distribution<double> u(-0.5, 0.5);

    long long nonfinite = 0;
    long long exact = 0;
    long long gt[6] = {0, 0, 0, 0, 0, 0};
    double max_err = 0.0;

    for (int i = 0; i < N; ++i) {
      cld xr[4];
      cd ex[4];
      double c[5];
      if (s == 0) {
        for (int k = 0; k < 4; ++k) xr[k] = cld(u(rng), 0.0L);
        coeffs_from_roots(xr, c);
      } else if (s == 1) {
        double x = u(rng), y = u(rng);
        xr[0] = cld(u(rng), 0.0L);
        xr[1] = cld(u(rng), 0.0L);
        xr[2] = cld(x, y);
        xr[3] = cld(x, -y);
        coeffs_from_roots(xr, c);
      } else if (s == 2) {
        double x1 = u(rng), y1 = u(rng), x2 = u(rng), y2 = u(rng);
        xr[0] = cld(x1, y1);
        xr[1] = cld(x1, -y1);
        xr[2] = cld(x2, y2);
        xr[3] = cld(x2, -y2);
        coeffs_from_roots(xr, c);
      } else if (s == 3) {
        double x = u(rng) * 1e6, y = u(rng) * 1e6;
        xr[0] = cld(u(rng), 0.0L);
        xr[1] = cld(u(rng), 0.0L);
        xr[2] = cld(x, y);
        xr[3] = cld(x, -y);
        coeffs_from_roots(xr, c);
      } else if (s == 4) {
        double x1 = u(rng) * 1e6, y1 = u(rng) * 1e6, x2 = u(rng) * 1e6, y2 = u(rng) * 1e6;
        xr[0] = cld(x1, y1);
        xr[1] = cld(x1, -y1);
        xr[2] = cld(x2, y2);
        xr[3] = cld(x2, -y2);
        coeffs_from_roots(xr, c);
      } else {
        c[0] = u(rng);
        c[1] = u(rng);
        c[2] = u(rng);
        c[3] = u(rng);
        c[4] = 1.0;
      }
      cpv[0] = c[0]; cpv[1] = c[1]; cpv[2] = c[2]; cpv[3] = c[3]; cpv[4] = c[4];
      Q.set_coeff(cpv);
      Q.find_roots(r);

      bool ok = true;
      for (int k = 0; k < 4; ++k) {
        if (!std::isfinite(r[k].real()) || !std::isfinite(r[k].imag())) {
          nonfinite++;
          ok = false;
        }
      }
      if (!ok) continue;

      if (s < 5) {
        for (int k = 0; k < 4; ++k) {
          ex[k] = cd(static_cast<double>(xr[k].real()), static_cast<double>(xr[k].imag()));
        }
        double errs[4];
        match_errors(r, ex, errs);
        for (int k = 0; k < 4; ++k) {
          if (errs[k] == 0.0) exact++;
          if (errs[k] > max_err) max_err = errs[k];
          for (int t = 0; t < 6; ++t) {
            if (errs[k] > thresh[t]) gt[t]++;
          }
        }
      } else {
        cd ra = -(r[0] + r[1] + r[2] + r[3]);
        cd rb = r[0] * r[1] + (r[0] + r[1]) * (r[2] + r[3]) + r[2] * r[3];
        cd rc = -r[0] * r[1] * (r[2] + r[3]) - r[2] * r[3] * (r[0] + r[1]);
        cd rd = r[0] * r[1] * r[2] * r[3];
        double es[4] = {
            std::abs(ra - c[3]) / std::max(std::abs(c[3]), 1e-300),
            std::abs(rb - c[2]) / std::max(std::abs(c[2]), 1e-300),
            std::abs(rc - c[1]) / std::max(std::abs(c[1]), 1e-300),
            std::abs(rd - c[0]) / std::max(std::abs(c[0]), 1e-300),
        };
        for (int k = 0; k < 4; ++k) {
          if (es[k] == 0.0) exact++;
          if (es[k] > max_err) max_err = es[k];
          for (int t = 0; t < 6; ++t) {
            if (es[k] > thresh[t]) gt[t]++;
          }
        }
      }
    }

    double denom = 4.0 * N;
    std::cout << "Sample " << names[s]
              << " | nonfin=" << nonfinite
              << " | exact=" << std::fixed << std::setprecision(4) << (exact / denom)
              << " | max=" << std::scientific << std::setprecision(2) << max_err
              << " | F(>1e-14)=" << (gt[0] / denom)
              << " F(>1e-12)=" << (gt[1] / denom)
              << " F(>1e-10)=" << (gt[2] / denom)
              << " F(>1e-8)=" << (gt[3] / denom)
              << " F(>1e-6)=" << (gt[4] / denom)
              << " F(>1e-4)=" << (gt[5] / denom) << "\n";

    // Regression assertions: zero non-finite roots and no large-error tail shoulder
    if (nonfinite != 0) {
      std::cerr << "[FAIL] Sample " << names[s] << " produced " << nonfinite
                << " non-finite roots!\n";
      failures++;
    }
    if (gt[5] != 0) {
      std::cerr << "[FAIL] Sample " << names[s] << " had " << gt[5]
                << " roots with error > 1e-4!\n";
      failures++;
    }
    if (s == 5 && max_err > 1e-8) {
      std::cerr << "[FAIL] Sample F max Vieta backward error " << max_err
                << " exceeded 1e-8!\n";
      failures++;
    }
  }
  return failures;
}

static volatile double g_sink = 0.0;

static void run_timing(int sample, int runs, int N) {
  using clk = std::chrono::steady_clock;
  quartic<double> Q;
  pvector<double, 5> cpv;
  pvector<cd, 4> r;

  std::vector<double> ns_per_q;
  ns_per_q.reserve(static_cast<size_t>(runs));

  for (int run = 0; run < runs; ++run) {
    uint64_t seed = 10000ULL + static_cast<uint64_t>(run) * 7919ULL +
                    static_cast<uint64_t>(sample) * 101ULL;

    double acc0 = 0.0;
    auto t0_start = clk::now();
    {
      std::mt19937_64 rng(seed);
      std::uniform_real_distribution<double> u(-0.5, 0.5);
      for (int i = 0; i < N; ++i) {
        if (sample == 1) {
          double r1 = u(rng), r2 = u(rng), x = u(rng), y = u(rng);
          double s_r = r1 + r2, p_r = r1 * r2;
          double s_c = 2.0 * x, p_c = x * x + y * y;
          cpv[4] = 1.0;
          cpv[3] = -(s_r + s_c);
          cpv[2] = p_r + s_r * s_c + p_c;
          cpv[1] = -(p_r * s_c + p_c * s_r);
          cpv[0] = p_r * p_c;
        } else {
          cpv[4] = 1.0;
          cpv[3] = u(rng);
          cpv[2] = u(rng);
          cpv[1] = u(rng);
          cpv[0] = u(rng);
        }
        acc0 += cpv[0];
      }
    }
    auto t0_end = clk::now();
    g_sink = acc0;

    double acc1 = 0.0;
    auto t1_start = clk::now();
    {
      std::mt19937_64 rng(seed);
      std::uniform_real_distribution<double> u(-0.5, 0.5);
      for (int i = 0; i < N; ++i) {
        if (sample == 1) {
          double r1 = u(rng), r2 = u(rng), x = u(rng), y = u(rng);
          double s_r = r1 + r2, p_r = r1 * r2;
          double s_c = 2.0 * x, p_c = x * x + y * y;
          cpv[4] = 1.0;
          cpv[3] = -(s_r + s_c);
          cpv[2] = p_r + s_r * s_c + p_c;
          cpv[1] = -(p_r * s_c + p_c * s_r);
          cpv[0] = p_r * p_c;
        } else {
          cpv[4] = 1.0;
          cpv[3] = u(rng);
          cpv[2] = u(rng);
          cpv[1] = u(rng);
          cpv[0] = u(rng);
        }
        Q.set_coeff(cpv);
        Q.find_roots(r);
        acc1 += r[0].real();
      }
    }
    auto t1_end = clk::now();
    g_sink = acc1;

    double dt0 = std::chrono::duration<double, std::nano>(t0_end - t0_start).count();
    double dt1 = std::chrono::duration<double, std::nano>(t1_end - t1_start).count();
    ns_per_q.push_back((dt1 - dt0) / static_cast<double>(N));
  }

  double mean = 0.0;
  for (double v : ns_per_q) mean += v;
  mean /= runs;
  double se = 0.0;
  if (runs > 1) {
    double var = 0.0;
    for (double v : ns_per_q) var += (v - mean) * (v - mean);
    se = std::sqrt(var / (runs * (runs - 1)));
  }
  std::cout << "Timing Sample " << (sample == 1 ? "B" : "F")
            << " (" << runs << "x" << N << "): "
            << std::fixed << std::setprecision(2) << mean << " +- " << se
            << " ns/quartic\n";
}

int main(int argc, char** argv) {
  std::string mode = "all";
  int stab_n = 250000;
  int time_n = 1000000;
  int runs = 10;

  for (int i = 1; i < argc; ++i) {
    std::string arg = argv[i];
    if (arg.rfind("--mode=", 0) == 0) {
      mode = arg.substr(7);
    } else if (arg.rfind("--stab-n=", 0) == 0) {
      stab_n = std::atoi(arg.substr(9).c_str());
    } else if (arg.rfind("--time-n=", 0) == 0) {
      time_n = std::atoi(arg.substr(9).c_str());
    } else if (arg.rfind("--runs=", 0) == 0) {
      runs = std::atoi(arg.substr(7).c_str());
    }
  }

  int failures = 0;
  if (mode == "all" || mode == "stab") {
    failures += run_stability(stab_n);
  }
  if (mode == "all" || mode == "time") {
    std::cout << "=== CPU Timing (Sec. 3.3, tau_exe = tau_tot - tau_0) ===\n";
    run_timing(1, runs, time_n);
    run_timing(5, runs, time_n);
  }
  return (failures == 0) ? 0 : 1;
}
