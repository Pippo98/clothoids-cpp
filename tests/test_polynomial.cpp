// Tests of the private polynomial solver (src/polynomial.hpp), built into its own executable with the source.

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <random>
#include <vector>

#include "polynomial.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using clothoids::detail::polynomial_roots;
using clothoids::detail::polynomial_value;
using clothoids::detail::quadratic_roots;

namespace {

  // Coefficients of s (z - r_1) ... (z - r_n).
  std::vector<double> from_roots(const std::vector<double> &r, double s) {
    std::vector<double> c{ s };
    for (const double x : r) {
      c.push_back(0);
      for (std::size_t i = c.size() - 1; i > 0; --i) {
        c[i] -= x * c[i - 1];
      }
    }
    return c;
  }

}  // namespace

TEST_CASE("quadratic", "[polynomial]") {
  double r[2];
  REQUIRE(quadratic_roots(1, -3, 2, r) == 2);
  CHECK(r[0] == 1);
  CHECK(r[1] == 2);
  CHECK(quadratic_roots(1, 0, 1, r) == 0);
  REQUIRE(quadratic_roots(0, 2, -1, r) == 1);
  CHECK(r[0] == 0.5);
  // no cancellation: the small root from the product of the roots
  REQUIRE(quadratic_roots(1, -1e8, 1, r) == 2);
  CHECK_THAT(r[0], WithinRel(1e-8, 1e-15));
}

TEST_CASE("simple real roots of random polynomials", "[polynomial]") {
  std::mt19937 gen(3);
  std::uniform_real_distribution<double> U(-1, 1);
  for (int k = 0; k < 20000; ++k) {
    const int n = 1 + k % 4;
    std::vector<double> roots;
    for (int i = 0; i < n; ++i) {
      roots.push_back(std::ldexp(U(gen), static_cast<int>(6 * U(gen))));  // from 1/64 to 64
    }
    std::sort(roots.begin(), roots.end());
    if (std::adjacent_find(roots.begin(), roots.end(), [](double a, double b) {
          return b - a < 1e-3 * std::abs(b);
        }) != roots.end()) {
      continue;  // well separated roots only
    }
    const std::vector<double> c = from_roots(roots, 0.5 + std::abs(U(gen)));
    double r[4];
    REQUIRE(polynomial_roots(c.data(), n, r) == n);
    for (int i = 0; i < n; ++i) {
      CHECK_THAT(r[i], WithinRel(roots[static_cast<std::size_t>(i)], 1e-9));
    }
  }
}

TEST_CASE("polynomials with complex, double and missing roots", "[polynomial]") {
  double r[4];
  // (z^2 + 1)(z - 2)(z + 3): two real roots
  std::vector<double> c = { 1, 1, -5, 1, -6 };
  REQUIRE(polynomial_roots(c.data(), 4, r) == 2);
  CHECK_THAT(r[0], WithinAbs(-3, 1e-14));
  CHECK_THAT(r[1], WithinAbs(2, 1e-14));
  // (z^2 + 1)(z^2 + 4): none
  c = { 1, 0, 5, 0, 4 };
  CHECK(polynomial_roots(c.data(), 4, r) == 0);
  // (z - 1)^2 (z + 2)^2: two double roots, each once
  c = from_roots({ 1, 1, -2, -2 }, 1);
  REQUIRE(polynomial_roots(c.data(), 4, r) == 2);
  CHECK_THAT(r[0], WithinAbs(-2, 1e-7));
  CHECK_THAT(r[1], WithinAbs(1, 1e-7));
  // a zero leading coefficient lowers the degree; all zeros: no roots
  c = { 0, 0, 1, -3, 2 };
  REQUIRE(polynomial_roots(c.data(), 4, r) == 2);
  CHECK_THAT(r[1], WithinAbs(2, 1e-15));
  c = { 0, 0, 0, 0, 0 };
  CHECK(polynomial_roots(c.data(), 4, r) == 0);
  // a tiny leading coefficient: a huge root as well
  c = { 1e-12, 1, -3, 2, 0 };
  REQUIRE(polynomial_roots(c.data(), 4, r) == 4);
  CHECK_THAT(r[0], WithinRel(-1e12, 1e-9));
  CHECK_THAT(polynomial_value(c.data(), 4, r[2]), WithinAbs(0, 1e-14));
}
