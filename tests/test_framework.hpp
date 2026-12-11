#ifndef QUARTICPP_TEST_FRAMEWORK_HPP
#define QUARTICPP_TEST_FRAMEWORK_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "../quartic.hpp"

namespace qtest {

struct TestCase {
  std::string name;
  std::function<void()> fn;
};

inline std::vector<TestCase>& registry() {
  static std::vector<TestCase> tests;
  return tests;
}

struct TestState {
  int total_checks = 0;
  int failed_checks = 0;
  std::string current_test;
  std::vector<std::string> failures;
};

inline TestState& state() {
  static TestState s;
  return s;
}

inline void record_check(bool ok, const char* file, int line, const std::string& msg) {
  auto& st = state();
  st.total_checks++;
  if (!ok) {
    st.failed_checks++;
    std::ostringstream oss;
    oss << "  [FAIL] " << st.current_test << " (" << file << ":" << line << "): " << msg;
    st.failures.push_back(oss.str());
    std::cerr << oss.str() << "\n";
  }
}

struct Registrar {
  Registrar(const char* name, std::function<void()> fn) {
    registry().push_back({name, std::move(fn)});
  }
};

inline int run_all(int argc, char** argv) {
  std::string filter = (argc >= 2) ? argv[1] : "";
  if (filter == "--list") {
    for (const auto& tc : registry()) {
      std::cout << tc.name << "\n";
    }
    return 0;
  }
  int ran = 0;
  int failed_tests = 0;
  for (const auto& tc : registry()) {
    if (!filter.empty() && tc.name.find(filter) == std::string::npos) {
      continue;
    }
    ran++;
    auto& st = state();
    st.current_test = tc.name;
    int before_fails = st.failed_checks;
    try {
      tc.fn();
    } catch (const std::exception& e) {
      record_check(false, __FILE__, __LINE__, std::string("Unhandled exception: ") + e.what());
    } catch (...) {
      record_check(false, __FILE__, __LINE__, "Unhandled unknown exception");
    }
    if (st.failed_checks == before_fails) {
      std::cout << "[PASS] " << tc.name << "\n";
    } else {
      failed_tests++;
      std::cerr << "[FAIL] " << tc.name << " (" << (st.failed_checks - before_fails) << " failed checks)\n";
    }
  }
  auto& st = state();
  std::cout << "========================================\n";
  std::cout << "Tests run: " << ran << ", Passed: " << (ran - failed_tests)
            << ", Failed: " << failed_tests << "\n";
  std::cout << "Checks: " << st.total_checks << ", Failed checks: " << st.failed_checks << "\n";
  return (failed_tests == 0 && st.failed_checks == 0) ? 0 : 1;
}

// Compute best permutation match between computed roots and exact reference roots,
// returning max relative error (or absolute error when exact root is 0).
template <typename ntype, typename cmplx, int N>
ntype max_root_rel_error(const pvector<cmplx, N>& computed,
                         const std::array<cmplx, 4>& expected) {
  std::array<int, 4> perm = {0, 1, 2, 3};
  ntype best_sum = std::numeric_limits<ntype>::infinity();
  ntype best_max = std::numeric_limits<ntype>::infinity();
  do {
    ntype sum = 0;
    ntype mx = 0;
    bool ok = true;
    for (int i = 0; i < 4; ++i) {
      const cmplx& c = computed.v[perm[i]];
      const cmplx& e = expected[i];
      if (!std::isfinite(static_cast<double>(c.real())) ||
          !std::isfinite(static_cast<double>(c.imag()))) {
        ok = false;
        break;
      }
      ntype err = (std::abs(e) == ntype(0)) ? std::abs(c - e) : std::abs(c - e) / std::abs(e);
      sum += err;
      if (err > mx) mx = err;
    }
    if (ok && sum < best_sum) {
      best_sum = sum;
      best_max = mx;
    }
  } while (std::next_permutation(perm.begin(), perm.end()));
  return best_max;
}

// Compute Vieta coefficients (c0, c1, c2, c3, c4=1) in long double from 4 exact roots
template <typename ntype>
std::array<ntype, 5> coeffs_from_real_roots_ld(const std::array<std::complex<long double>, 4>& r) {
  using cld = std::complex<long double>;
  cld s1 = -(r[0] + r[1] + r[2] + r[3]);
  cld s2 = r[0] * r[1] + (r[0] + r[1]) * (r[2] + r[3]) + r[2] * r[3];
  cld s3 = -r[0] * r[1] * (r[2] + r[3]) - r[2] * r[3] * (r[0] + r[1]);
  cld s4 = r[0] * r[1] * r[2] * r[3];
  return {
      static_cast<ntype>(s4.real()),
      static_cast<ntype>(s3.real()),
      static_cast<ntype>(s2.real()),
      static_cast<ntype>(s1.real()),
      ntype(1.0)
  };
}

template <typename ntype, typename cmplx>
std::array<cmplx, 5> coeffs_from_cmplx_roots(const std::array<cmplx, 4>& r) {
  cmplx s1 = -(r[0] + r[1] + r[2] + r[3]);
  cmplx s2 = r[0] * r[1] + (r[0] + r[1]) * (r[2] + r[3]) + r[2] * r[3];
  cmplx s3 = -r[0] * r[1] * (r[2] + r[3]) - r[2] * r[3] * (r[0] + r[1]);
  cmplx s4 = r[0] * r[1] * r[2] * r[3];
  return {s4, s3, s2, s1, cmplx(ntype(1.0), ntype(0.0))};
}

// Relative Vieta reconstruction error for monic polynomial x^4 + a x^3 + b x^2 + c x + d
template <typename ntype, typename cmplx, int N>
ntype vieta_backward_error(const std::array<cmplx, 5>& coeff, const pvector<cmplx, N>& r) {
  cmplx a = coeff[3] / coeff[4];
  cmplx b = coeff[2] / coeff[4];
  cmplx c = coeff[1] / coeff[4];
  cmplx d = coeff[0] / coeff[4];
  cmplx ra = -(r.v[0] + r.v[1] + r.v[2] + r.v[3]);
  cmplx rb = r.v[0] * r.v[1] + (r.v[0] + r.v[1]) * (r.v[2] + r.v[3]) + r.v[2] * r.v[3];
  cmplx rc = -r.v[0] * r.v[1] * (r.v[2] + r.v[3]) - r.v[2] * r.v[3] * (r.v[0] + r.v[1]);
  cmplx rd = r.v[0] * r.v[1] * r.v[2] * r.v[3];

  auto rel = [](cmplx got, cmplx ref) -> ntype {
    ntype denom = std::abs(ref);
    return (denom == ntype(0)) ? std::abs(got - ref) : std::abs(got - ref) / denom;
  };
  return std::max({rel(ra, a), rel(rb, b), rel(rc, c), rel(rd, d)});
}

template <typename ntype, typename cmplx, int N>
bool all_roots_finite(const pvector<cmplx, N>& r) {
  for (int i = 0; i < 4; ++i) {
    if (!std::isfinite(static_cast<double>(r.v[i].real())) ||
        !std::isfinite(static_cast<double>(r.v[i].imag()))) {
      return false;
    }
  }
  return true;
}

}  // namespace qtest

// Friend access to internal quartic<...> methods for white-box unit testing
struct QuarticTestAccess {
  template <class Q, class T>
  static void calc_phi0(Q& q, T a, T b, T c, T d, T& phi0, int scaled) {
    q.oqs_calc_phi0(a, b, c, d, phi0, scaled);
  }
  template <class Q, class C>
  static void calc_phi0_cmplx(Q& q, C a, C b, C c, C d, C& phi0, int scaled) {
    q.oqs_calc_phi0_cmplx(a, b, c, d, phi0, scaled);
  }
  template <class Q, class T>
  static void solve_cubic_depressed(Q& q, T b, T c, T& sol) {
    q.oqs_solve_cubic_analytic_depressed(b, c, sol);
  }
  template <class Q, class T>
  static void solve_cubic_handle_inf(Q& q, T b, T c, T& sol) {
    q.oqs_solve_cubic_analytic_depressed_handle_inf(b, c, sol);
  }
  template <class Q, class C>
  static void solve_cubic_depressed_cmplx(Q& q, C b, C c, C& sol) {
    q.oqs_solve_cubic_analytic_depressed_cmplx(b, c, sol);
  }
  template <class Q, class C>
  static void solve_cubic_handle_inf_cmplx(Q& q, C b, C c, C& sol) {
    q.oqs_solve_cubic_analytic_depressed_handle_inf_cmplx(b, c, sol);
  }
  template <class Q, class T>
  static void nr_abcd(Q& q, T a, T b, T c, T d, T& aq, T& bq, T& cq, T& dq) {
    q.oqs_NRabcd(a, b, c, d, aq, bq, cq, dq);
  }
  template <class Q, class C>
  static void nr_abcd_cmplx(Q& q, C a, C b, C c, C d, C& aq, C& bq, C& cq, C& dq) {
    q.NRabcdCCmplx(a, b, c, d, aq, bq, cq, dq);
  }
  template <class Q, class T, class C>
  static void solve_quadratic(Q& q, T a, T b, C roots[2]) {
    q.oqs_solve_quadratic(a, b, roots);
  }
  template <class Q, class T, class C>
  static void solve_quadratic_safe(Q& q, T a, T b, C roots[2]) {
    q.oqs_solve_quadratic_safe(a, b, roots);
  }
  template <class Q, class T>
  static int solve_quadratic_real_safe(Q& q, T a, T b, T roots[2]) {
    return q.oqs_solve_quadratic_real_safe(a, b, roots);
  }
  template <class Q, class T>
  static int check_case2_double_real_root(Q& q, T l1, T l2, T l3, T rfact, T roots[4]) {
    return q.oqs_check_case2_double_real_root(l1, l2, l3, rfact, roots);
  }
  template <class Q, class T>
  static T get_meps(const Q& q) {
    return q.meps;
  }
  template <class Q, class T>
  static T get_maxf2(const Q& q) {
    return q.maxf2;
  }
  template <class Q, class T>
  static T get_maxf3(const Q& q) {
    return q.maxf3;
  }
  template <class Q>
  static int get_is_cmplx(const Q& q) {
    return q.is_cmplx;
  }
  template <class Q>
  static auto get_coeff(const Q& q, int idx) {
    return q.coeff.v[idx];
  }
  template <class Q>
  static auto get_cmon(const Q& q, int idx) {
    return q.cmon.v[idx];
  }
  template <class Q>
  static auto get_cmonc(const Q& q, int idx) {
    return q.cmonc.v[idx];
  }
};

#define QTEST_CONCAT_IMPL(x, y) x##y
#define QTEST_CONCAT(x, y) QTEST_CONCAT_IMPL(x, y)

#define TEST_CASE(name)                                                              \
  static void QTEST_CONCAT(qtest_fn_, __LINE__)();                                   \
  static qtest::Registrar QTEST_CONCAT(qtest_reg_, __LINE__)(name,                   \
                                                             QTEST_CONCAT(qtest_fn_, __LINE__)); \
  static void QTEST_CONCAT(qtest_fn_, __LINE__)()

#define CHECK(cond)                                                                  \
  do {                                                                               \
    bool _ok = static_cast<bool>(cond);                                              \
    qtest::record_check(_ok, __FILE__, __LINE__, #cond);                             \
  } while (0)

#define CHECK_LE(a, b)                                                               \
  do {                                                                               \
    auto _a = (a);                                                                   \
    auto _b = (b);                                                                   \
    std::ostringstream _oss;                                                         \
    _oss << std::setprecision(17) << #a << " (" << _a << ") <= " << #b << " (" << _b << ")"; \
    qtest::record_check(_a <= _b, __FILE__, __LINE__, _oss.str());                   \
  } while (0)

#define CHECK_LT(a, b)                                                               \
  do {                                                                               \
    auto _a = (a);                                                                   \
    auto _b = (b);                                                                   \
    std::ostringstream _oss;                                                         \
    _oss << std::setprecision(17) << #a << " (" << _a << ") < " << #b << " (" << _b << ")"; \
    qtest::record_check(_a < _b, __FILE__, __LINE__, _oss.str());                    \
  } while (0)

#define CHECK_EQ(a, b)                                                               \
  do {                                                                               \
    auto _a = (a);                                                                   \
    auto _b = (b);                                                                   \
    std::ostringstream _oss;                                                         \
    _oss << std::setprecision(17) << #a << " (" << _a << ") == " << #b << " (" << _b << ")"; \
    qtest::record_check(_a == _b, __FILE__, __LINE__, _oss.str());                   \
  } while (0)

#define CHECK_NEAR(a, b, tol)                                                        \
  do {                                                                               \
    auto _a = (a);                                                                   \
    auto _b = (b);                                                                   \
    auto _d = std::abs(_a - _b);                                                     \
    auto _t = (tol);                                                                 \
    std::ostringstream _oss;                                                         \
    _oss << std::setprecision(17) << "|" << #a << " (" << _a << ") - " << #b         \
         << " (" << _b << ")| = " << _d << " <= " << _t;                             \
    qtest::record_check(_d <= _t, __FILE__, __LINE__, _oss.str());                   \
  } while (0)

#endif  // QUARTICPP_TEST_FRAMEWORK_HPP
