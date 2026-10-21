#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>

#include "clothoids/fresnel.hpp"
#include "data/reference_data.hpp"
#include "test_helpers.hpp"

using Catch::Matchers::WithinAbs;
using clothoids::fresnel_cs;
using clothoids::fresnel_moments;
using clothoids::generalized_fresnel_cs;
using clothoids::generalized_fresnel_moments;

TEST_CASE("fresnel_cs matches the original library", "[fresnel]") {
  for (const auto &row : reference::fresnel) {
    INFO("x = " << row.x);
    const clothoids::FresnelCS f = fresnel_cs(row.x);
    CHECK_THAT(f.C, WithinAbs(row.C, 1e-15));
    CHECK_THAT(f.S, WithinAbs(row.S, 1e-15));
    const auto m = fresnel_moments<5>(row.x);
    for (std::size_t k = 0; k < 5; ++k) {
      const double tol = 1e-15 * std::max(1.0, std::pow(std::abs(row.x), k));
      CHECK_THAT(m.C[k], WithinAbs(row.C_moments[k], tol));
      CHECK_THAT(m.S[k], WithinAbs(row.S_moments[k], tol));
    }
  }
}

TEST_CASE("fresnel_cs against quadrature", "[fresnel]") {
  const auto &q = test::quadrature();
  for (double x :
       { -7.5, -2.0, -0.3, 0.0, 0.2, 0.99, 1.0, 3.7, 5.99, 6.01, 9.0 }) {
    INFO("x = " << x);
    const double C = q.integrate(
        [](double t) {
          return std::cos(std::numbers::pi / 2 * t * t);
        },
        0,
        x,
        256);
    const double S = q.integrate(
        [](double t) {
          return std::sin(std::numbers::pi / 2 * t * t);
        },
        0,
        x,
        256);
    const clothoids::FresnelCS f = fresnel_cs(x);
    CHECK_THAT(f.C, WithinAbs(C, 5e-15));
    CHECK_THAT(f.S, WithinAbs(S, 5e-15));
  }
}

TEST_CASE("fresnel_cs limits and symmetry", "[fresnel]") {
  const clothoids::FresnelCS z = fresnel_cs(0);
  CHECK(z.C == 0);
  CHECK(z.S == 0);
  const clothoids::FresnelCS big = fresnel_cs(1e6);
  CHECK_THAT(big.C, WithinAbs(0.5, 1e-6));
  CHECK_THAT(big.S, WithinAbs(0.5, 1e-6));
  for (double x : { 0.4, 1.7, 8.3 }) {
    const clothoids::FresnelCS p = fresnel_cs(x);
    const clothoids::FresnelCS m = fresnel_cs(-x);
    CHECK(p.C == -m.C);
    CHECK(p.S == -m.S);
  }
}

namespace {

  // X_k(a, b, c), Y_k(a, b, c) by quadrature.
  clothoids::FresnelMoments<5> quadrature_moments(double a,
                                                  double b,
                                                  double c) {
    clothoids::FresnelMoments<5> m;
    const auto &q = test::quadrature();
    for (std::size_t k = 0; k < 5; ++k) {
      m.C[k] = q.integrate(
          [&](double t) {
            return std::pow(t, k) * std::cos(a / 2 * t * t + b * t + c);
          },
          0,
          1,
          128);
      m.S[k] = q.integrate(
          [&](double t) {
            return std::pow(t, k) * std::sin(a / 2 * t * t + b * t + c);
          },
          0,
          1,
          128);
    }
    return m;
  }

}  // namespace

TEST_CASE("generalized Fresnel moments against quadrature", "[fresnel]") {
  // For |a| >= 0.01 the moments come from a transformation to C(x), S(x)
  // that is ill conditioned for small |a| (inherited from the original, see
  // docs/TOFIX.md): the bounds are the worst errors on this grid, moments
  // k >= 3 are not checked there. The series used for |a| < 0.01 is
  // accurate for every k.
  constexpr double large_a_tolerance[5] = { 2e-12, 1e-11, 5e-8, 0, 0 };
  for (const auto &row : reference::generalized_fresnel) {
    INFO("a = " << row.a << " b = " << row.b << " c = " << row.c);
    const bool small_a = std::abs(row.a) < 0.01;
    const auto exact   = quadrature_moments(row.a, row.b, row.c);
    const auto m       = generalized_fresnel_moments<5>(row.a, row.b, row.c);
    for (std::size_t k = 0; k < 5; ++k) {
      INFO("k = " << k);
      const double tol = small_a ? 2e-13 : large_a_tolerance[k];
      if (tol > 0) {
        CHECK_THAT(m.C[k], WithinAbs(exact.C[k], tol));
        CHECK_THAT(m.S[k], WithinAbs(exact.S[k], tol));
      }
    }
    // the same value through another code path: equal up to the rounding
    // (compilers may fuse multiply-adds differently in the two paths)
    const clothoids::FresnelCS f = generalized_fresnel_cs(row.a, row.b, row.c);
    CHECK_THAT(f.C, WithinAbs(m.C[0], 1e-14));
    CHECK_THAT(f.S, WithinAbs(m.S[0], 1e-14));
  }
}

TEST_CASE(
    "generalized Fresnel moments are never less accurate than the original",
    "[fresnel]") {
  // The original loses accuracy for small |a| and large negative b (the
  // switch between recurrence and Lommel series used b instead of |b|).
  // Only the series for |a| < 0.01 differs from the original: for larger |a|
  // the two compute the same formulas and their errors differ only by the
  // rounding of the math library of the platform of the reference data.
  int improved = 0;
  for (const auto &row : reference::generalized_fresnel) {
    if (std::abs(row.a) >= 0.01) {
      continue;
    }
    INFO("a = " << row.a << " b = " << row.b << " c = " << row.c);
    const auto exact = quadrature_moments(row.a, row.b, row.c);
    const auto m     = generalized_fresnel_moments<5>(row.a, row.b, row.c);
    for (std::size_t k = 0; k < 5; ++k) {
      INFO("k = " << k);
      const double ref_err = std::max(std::abs(row.C[k] - exact.C[k]),
                                      std::abs(row.S[k] - exact.S[k]));
      const double err     = std::max(std::abs(m.C[k] - exact.C[k]),
                                      std::abs(m.S[k] - exact.S[k]));
      CHECK(err <= 1.01 * ref_err + 2e-13);
      if (ref_err > 1e-10 && err < 1e-13) {
        ++improved;
      }
    }
  }
  CHECK(improved > 0);
}
