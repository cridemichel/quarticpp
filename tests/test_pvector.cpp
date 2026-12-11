#include "test_framework.hpp"

#include <sstream>
#include <utility>

TEST_CASE("pvector_static_operations") {
  pvector<double, 3> a(1.0, 2.0, 3.0);
  pvector<double, 3> b;
  b << 4.0, 5.0, 6.0;

  CHECK_EQ(a.size(), 3);
  CHECK_EQ(a[0], 1.0);
  CHECK_EQ(a[1], 2.0);
  CHECK_EQ(a[2], 3.0);

  // Eager arithmetic (NT <= NLAZY)
  pvector<double, 3> sum = a + b;
  CHECK_EQ(sum[0], 5.0);
  CHECK_EQ(sum[1], 7.0);
  CHECK_EQ(sum[2], 9.0);

  pvector<double, 3> diff = b - a;
  CHECK_EQ(diff[0], 3.0);
  CHECK_EQ(diff[1], 3.0);
  CHECK_EQ(diff[2], 3.0);

  pvector<double, 3> scaled1 = 2.0 * a;
  pvector<double, 3> scaled2 = a * 2.0;
  pvector<double, 3> divided = scaled1 / 2.0;
  CHECK(scaled1 == scaled2);
  CHECK(divided == a);

  // Component-wise mul/div
  auto mcw = a.mulcw(b);
  CHECK_EQ(mcw[0], 4.0);
  CHECK_EQ(mcw[1], 10.0);
  CHECK_EQ(mcw[2], 18.0);
  auto dcw = mcw.divcw(b);
  CHECK_NEAR(dcw[0], 1.0, 1e-15);
  CHECK_NEAR(dcw[1], 2.0, 1e-15);
  CHECK_NEAR(dcw[2], 3.0, 1e-15);

  // Compound assignments
  pvector<double, 3> c = a;
  c += b;
  CHECK(c == sum);
  c -= b;
  CHECK(c == a);
  c *= 3.0;
  CHECK_EQ(c[1], 6.0);
  c /= 3.0;
  CHECK(c == a);

  // Dot, scalprod, norm, abs, normalize, cross
  CHECK_NEAR(a.dot(b), 32.0, 1e-15);
  CHECK_NEAR(a * b, 32.0, 1e-15);
  CHECK_NEAR(scalprod(a, b), 32.0, 1e-15);
  CHECK_NEAR(a.norm(), std::sqrt(14.0), 1e-15);
  CHECK_NEAR(abs(a), std::sqrt(14.0), 1e-15);

  pvector<double, 3> u(3.0, 4.0, 0.0);
  u.normalize();
  CHECK_NEAR(u.norm(), 1.0, 1e-15);
  CHECK_NEAR(u[0], 0.6, 1e-15);
  CHECK_NEAR(u[1], 0.8, 1e-15);

  pvector<double, 3> ex(1.0, 0.0, 0.0), ey(0.0, 1.0, 0.0);
  auto ez = ex ^ ey;
  CHECK_NEAR(ez[0], 0.0, 1e-15);
  CHECK_NEAR(ez[1], 0.0, 1e-15);
  CHECK_NEAR(ez[2], 1.0, 1e-15);

  // 2D orto
  pvector<double, 2> v2(1.0, 0.0);
  auto o1 = v2.orto();
  CHECK_NEAR(o1.dot(v2), 0.0, 1e-15);
  CHECK_NEAR(o1.norm(), 1.0, 1e-15);

  pvector<double, 2> v2y(0.0, 1.0);
  auto o2 = v2y.orto();
  CHECK_NEAR(o2.dot(v2y), 0.0, 1e-15);
  CHECK_NEAR(o2.norm(), 1.0, 1e-15);

  // Iterators & show
  double acc = 0.0;
  for (auto val : a) acc += val;
  CHECK_EQ(acc, 6.0);

  a.set_show_digits(4);
  std::streambuf* old = std::cout.rdbuf();
  std::ostringstream sink;
  std::cout.rdbuf(sink.rdbuf());
  a.show();
  a.show("a=");
  std::cout.rdbuf(old);
  CHECK(sink.str().find("a={1,2,3}") != std::string::npos);
}

TEST_CASE("pvector_lazy_expression_templates") {
  // NT = 25 > NLAZY (20) activates AnOpV expression templates
  pvector<double, 25> a, b, c;
  for (int i = 0; i < 25; ++i) {
    a[i] = static_cast<double>(i);
    b[i] = static_cast<double>(2 * i + 1);
    c[i] = 1.0;
  }

  pvector<double, 25> r1 = (a + b) - (2.0 * a) + (b * 0.5) / 0.5;
  for (int i = 0; i < 25; ++i) {
    double expected = (a[i] + b[i]) - 2.0 * a[i] + b[i];
    CHECK_NEAR(r1[i], expected, 1e-13);
  }

  // Dot products involving AnOpV
  double d1 = (a + b) * (b - a);
  double d2 = (a + b) * c;
  double d3 = c * (a + b);
  double exp_d1 = 0.0, exp_d2 = 0.0;
  for (int i = 0; i < 25; ++i) {
    exp_d1 += (a[i] + b[i]) * (b[i] - a[i]);
    exp_d2 += (a[i] + b[i]) * c[i];
  }
  CHECK_NEAR(d1, exp_d1, 1e-10);
  CHECK_NEAR(d2, exp_d2, 1e-10);
  CHECK_NEAR(d3, exp_d2, 1e-10);

  // Regression checks in pvector.hpp:
  // 1) operator+= and operator-= with AnOpV (pvector.hpp:339, 349 had op.get_v[i] instead of op.get_v(i))
  // 2) get_vptr() (pvector.hpp:366 had return type ntype instead of ntype*)
  pvector<double, 25> acc;
  for (int i = 0; i < 25; ++i) acc[i] = 10.0;
  acc += (a + b);
  CHECK_NEAR(acc[3], 10.0 + 3.0 + 7.0, 1e-14);
  acc -= (b - a);
  CHECK_NEAR(acc[3], 10.0 + 6.0, 1e-14);

  double* ptr = a.get_vptr();
  CHECK_EQ(ptr[5], 5.0);
}

TEST_CASE("pvector_dynamic_memory_and_lifecycle") {
  // Runtime-dynamic pvector<double, -1>
  {
    pvector<double, -1> v(4);
    v << 1.0, 2.0, 3.0, 4.0;
    CHECK_EQ(v.size(), 4);
    CHECK_EQ(v[3], 4.0);

    // Resize up (zero-fills new entries) and down
    v.resize(6);
    CHECK_EQ(v.size(), 6);
    CHECK_EQ(v[3], 4.0);
    CHECK_EQ(v[4], 0.0);
    CHECK_EQ(v[5], 0.0);

    v.resize(2);
    CHECK_EQ(v.size(), 2);
    CHECK_EQ(v[1], 2.0);

    // Copy constructor & copy assignment
    pvector<double, -1> vc(v);
    CHECK_EQ(vc.size(), 2);
    CHECK_EQ(vc[0], 1.0);
    CHECK_EQ(vc[1], 2.0);

    // Move constructor & move assignment
    pvector<double, -1> vm(std::move(vc));
    CHECK_EQ(vm.size(), 2);
    CHECK_EQ(vm[1], 2.0);

    pvector<double, -1> vm2(2);
    vm2 = std::move(vm);
    CHECK_EQ(vm2[0], 1.0);

    // External buffer via use_vec (must not double-free stack array!)
    double buf[3] = {7.0, 8.0, 9.0};
    pvector<double, -1> vext;
    vext.use_vec(3, buf);
    CHECK_EQ(vext[2], 9.0);

    // Explicit deallocate followed by destructor must NOT double-free!
    // (Bug in pvector.hpp:216-220 did not set v = nullptr after delete[])
    pvector<double, -1> vd;
    vd.allocate(5);
    vd[0] = 42.0;
    vd.deallocate();
    CHECK(vd.v == nullptr);
  }

  // Fixed-size dynamic pvector (NT > NMAX = 1000)
  {
    pvector<double, 1005> big;
    big[0] = 1.5;
    big[1004] = 2.5;
    pvector<double, 1005> big_copy(big);
    CHECK_EQ(big_copy[0], 1.5);
    CHECK_EQ(big_copy[1004], 2.5);
    pvector<double, 1005> big_moved(std::move(big_copy));
    CHECK_EQ(big_moved[1004], 2.5);
  }

  // Random helpers: random_box and random_orient (1D, 2D, 3D)
  {
    pvector<double, 3> rb;
    rb.random_box();
    for (int i = 0; i < 3; ++i) {
      CHECK_LE(std::abs(rb[i]), 0.5);
    }

    pvector<double, 1> o1;
    o1.random_orient();
    CHECK_EQ(o1[0], 1.0);

    pvector<double, 2> o2;
    o2.random_orient();
    CHECK_NEAR(o2.norm(), 1.0, 1e-14);

    pvector<double, 3> o3;
    o3.random_orient();
    CHECK_NEAR(o3.norm(), 1.0, 1e-14);
  }
}

TEST_CASE("pvector_dynamic_arithmetic_and_complex_show") {
  // Complex pvector has numeric_limits<complex<double>>::digits10 == 0 -> maxdigits <= 0 fallback (32)
  {
    pvector<std::complex<double>, 2> z(std::complex<double>(1.0, 2.0),
                                       std::complex<double>(3.0, -4.0));
    std::streambuf* old = std::cout.rdbuf();
    std::ostringstream sink;
    std::cout.rdbuf(sink.rdbuf());
    z.show("z=");
    std::cout.rdbuf(old);
    CHECK(sink.str().find("z={") != std::string::npos);
    CHECK_EQ(z.maxdigits, 32);
  }

  // Runtime-dynamic pvector<double, -1> arithmetic & lazy expression templates (NT < 0 branches)
  {
    pvector<double, -1> a(3), b(3), c(3);
    a << 1.0, 2.0, 3.0;
    b << 4.0, 5.0, 6.0;
    c << 1.0, 1.0, 1.0;

    pvector<double, -1> add_e = a.addition(b);
    pvector<double, -1> sub_e = b.subtraction(a);
    pvector<double, -1> sc_e = a.vecscal(3.0);
    pvector<double, -1> mcw = a.mulcw(b);
    pvector<double, -1> dcw = mcw.divcw(b);
    pvector<double, -1> crs = a.cross(b);

    CHECK_EQ(add_e[0], 5.0);
    CHECK_EQ(add_e[2], 9.0);
    CHECK_EQ(sub_e[0], 3.0);
    CHECK_EQ(sub_e[2], 3.0);
    CHECK_EQ(sc_e[1], 6.0);
    CHECK_EQ(mcw[1], 10.0);
    CHECK_NEAR(dcw[1], 2.0, 1e-15);
    CHECK_NEAR(crs[0], -3.0, 1e-15);
    CHECK_NEAR(crs[1], 6.0, 1e-15);
    CHECK_NEAR(crs[2], -3.0, 1e-15);

    // Lazy expression templates with NT < 0 (allocates via AnOpV constructor & dot products)
    pvector<double, -1> lazy_sum = a + b;
    pvector<double, -1> lazy_scaled = 2.0 * a;
    pvector<double, -1> lazy_div = (b * 2.0) / 2.0;
    CHECK_EQ(lazy_sum.size(), 3);
    CHECK_NEAR(lazy_sum[1], 7.0, 1e-15);
    CHECK_EQ(lazy_scaled.size(), 3);
    CHECK_NEAR(lazy_scaled[2], 6.0, 1e-15);
    CHECK_NEAR(lazy_div[0], 4.0, 1e-15);

    double d1 = (a + b) * (b - a);
    double d2 = (a + b) * c;
    double d3 = c * (a + b);
    CHECK_NEAR(d1, 63.0, 1e-14);
    CHECK_NEAR(d2, 21.0, 1e-14);
    CHECK_NEAR(d3, 21.0, 1e-14);

    // Dynamic 2D orto
    pvector<double, -1> v2(2);
    v2 << 0.0, 1.0;
    pvector<double, -1> o2 = v2.orto();
    CHECK_NEAR(o2.dot(v2), 0.0, 1e-15);
    CHECK_NEAR(o2.norm(), 1.0, 1e-15);
  }
}

int main(int argc, char** argv) {
  return qtest::run_all(argc, argv);
}
