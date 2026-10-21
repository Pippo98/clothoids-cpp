#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>

#include "clothoids/clothoid_curve.hpp"
#include "data/reference_data.hpp"
#include "test_helpers.hpp"

using Catch::Matchers::WithinAbs;
using clothoids::ClothoidCurve;
using clothoids::Vec2;

namespace {

  const ClothoidCurve curves[] = {
    { 0, 0, 0, 0, 0, 2 },
    { 1, -2, 0.3, 0.5, 0, 3 },
    { -1, 3, 2.5, -0.7, 0.35, 4 },
    { 0.5, 0.25, -1.2, 1.5, -2.0, 1.3 },
    { 3, -4, -3.0, -2.0, 6.0, 0.9 },
  };

  void check_vec(Vec2 a, Vec2 b, double tol) {
    CHECK_THAT(a.x, WithinAbs(b.x, tol));
    CHECK_THAT(a.y, WithinAbs(b.y, tol));
  }

  Vec2 central_difference(auto f, double s, double h) {
    const Vec2 p = f(s + h);
    const Vec2 m = f(s - h);
    return { (p.x - m.x) / (2 * h), (p.y - m.y) / (2 * h) };
  }

}  // namespace

TEST_CASE("evaluation matches the original library", "[curve]") {
  for (const auto &row : reference::curve_eval) {
    const ClothoidCurve c = test::make_curve(row.curve);
    INFO("curve kappa0 = " << row.curve.kappa0 << " dkappa = "
                           << row.curve.dkappa << " s = " << row.s);
    const double tol = 1e-13 * std::max(1.0, row.curve.length);
    check_vec(c.eval(row.s), { row.x, row.y }, tol);
    CHECK_THAT(c.theta(row.s), WithinAbs(row.theta, 1e-14));
    CHECK_THAT(c.kappa(row.s), WithinAbs(row.kappa, 1e-14));
    check_vec(c.eval_D(row.s), { row.x_D, row.y_D }, 1e-14);
    check_vec(c.eval_DD(row.s), { row.x_DD, row.y_DD }, 1e-14);
    check_vec(c.eval_DDD(row.s), { row.x_DDD, row.y_DDD }, 1e-13);
    check_vec(c.eval_ISO(row.s, 0.37), { row.x_offset, row.y_offset }, tol);
    CHECK_THAT(c.integral_curvature2(),
               WithinAbs(row.integral_curvature2,
                         1e-14 * std::max(1.0, row.integral_curvature2)));
    const clothoids::CurveState st = c.state(row.s);
    CHECK(st.x == c.eval(row.s).x);
    CHECK(st.theta == c.theta(row.s));
    CHECK(st.kappa == c.kappa(row.s));
  }
}

TEST_CASE("derivatives agree with finite differences", "[curve]") {
  constexpr double h = 1e-5;
  for (const ClothoidCurve &c : curves) {
    for (double s : { 0.1, 0.45, 0.8 }) {
      s *= c.length();
      INFO("kappa0 = " << c.kappa_begin() << " s = " << s);
      check_vec(c.eval_D(s),
                central_difference(
                    [&](double t) {
                      return c.eval(t);
                    },
                    s,
                    h),
                1e-8);
      check_vec(c.eval_DD(s),
                central_difference(
                    [&](double t) {
                      return c.eval_D(t);
                    },
                    s,
                    h),
                1e-8);
      check_vec(c.eval_DDD(s),
                central_difference(
                    [&](double t) {
                      return c.eval_DD(t);
                    },
                    s,
                    h),
                1e-7);
      for (double offs : { -0.6, 0.25 }) {
        check_vec(c.eval_ISO_D(s, offs),
                  central_difference(
                      [&](double t) {
                        return c.eval_ISO(t, offs);
                      },
                      s,
                      h),
                  1e-8);
        check_vec(c.eval_ISO_DD(s, offs),
                  central_difference(
                      [&](double t) {
                        return c.eval_ISO_D(t, offs);
                      },
                      s,
                      h),
                  1e-8);
        check_vec(c.eval_ISO_DDD(s, offs),
                  central_difference(
                      [&](double t) {
                        return c.eval_ISO_DD(t, offs);
                      },
                      s,
                      h),
                  1e-7);
      }
      const Vec2 t = c.tangent(s);
      const Vec2 n = c.normal(s);
      CHECK_THAT(t.x * n.x + t.y * n.y, WithinAbs(0, 1e-15));
      CHECK_THAT(t.x * n.y - t.y * n.x, WithinAbs(1, 1e-15));  // n on the left
    }
  }
}

TEST_CASE("integral quantities agree with quadrature", "[curve]") {
  const auto &q = test::quadrature();
  for (const ClothoidCurve &c : curves) {
    INFO("kappa0 = " << c.kappa_begin() << " dkappa = " << c.dkappa());
    const double dk = c.dkappa();
    auto k          = [&](double s) {
      return c.kappa(s);
    };
    const double L  = c.length();
    const double k2 = q.integrate(
        [&](double s) {
          return k(s) * k(s);
        },
        0,
        L);
    const double jerk2 = q.integrate(
        [&](double s) {
          return dk * dk + std::pow(k(s), 4);
        },
        0,
        L);
    const double snap2 = q.integrate(
        [&](double s) {
          return std::pow(k(s), 6) + 9 * k(s) * k(s) * dk * dk;
        },
        0,
        L);
    // |kappa| has a kink at the inflection point: split the integral there
    double s_flex = dk != 0 ? -c.kappa_begin() / dk : -1;
    if (!(s_flex > 0 && s_flex < L)) {
      s_flex = L;
    }
    auto abs_k = [&](double s) {
      return std::abs(k(s));
    };
    const double tv = q.integrate(abs_k, 0, s_flex) +
                      q.integrate(abs_k, s_flex, L);
    CHECK_THAT(c.integral_curvature2(),
               WithinAbs(k2, 1e-12 * std::max(1.0, k2)));
    CHECK_THAT(c.integral_jerk2(),
               WithinAbs(jerk2, 1e-12 * std::max(1.0, jerk2)));
    CHECK_THAT(c.integral_snap2(),
               WithinAbs(snap2, 1e-12 * std::max(1.0, snap2)));
    CHECK_THAT(c.theta_total_variation(), WithinAbs(tv, 1e-13));
    CHECK_THAT(c.kappa_total_variation(), WithinAbs(std::abs(dk) * L, 1e-15));
  }
}

TEST_CASE("angle and curvature ranges", "[curve]") {
  for (const ClothoidCurve &c : curves) {
    double th_min = c.theta(0);
    double th_max = th_min;
    double k_min  = c.kappa(0);
    double k_max  = k_min;
    for (int i = 0; i <= 10000; ++i) {
      const double s = c.length() * i / 10000.0;
      th_min         = std::min(th_min, c.theta(s));
      th_max         = std::max(th_max, c.theta(s));
      k_min          = std::min(k_min, c.kappa(s));
      k_max          = std::max(k_max, c.kappa(s));
    }
    const clothoids::Interval th = c.theta_range();
    const clothoids::Interval k  = c.kappa_range();
    CHECK_THAT(th.min, WithinAbs(th_min, 1e-7));
    CHECK_THAT(th.max, WithinAbs(th_max, 1e-7));
    CHECK_THAT(k.min, WithinAbs(k_min, 1e-12));
    CHECK_THAT(k.max, WithinAbs(k_max, 1e-12));
    CHECK(th.width() >= 0);
  }
}

TEST_CASE("transformations", "[curve]") {
  for (const ClothoidCurve &c : curves) {
    const double L = c.length();
    SECTION("reverse") {
      ClothoidCurve r = c;
      r.reverse();
      CHECK(r.length() == L);
      check_vec(r.begin_point(), c.end_point(), 1e-14);
      check_vec(r.end_point(), c.begin_point(), 1e-12);
      CHECK(test::angle_distance(r.theta_begin(),
                                 c.theta_end() + clothoids::pi) < 1e-14);
      CHECK_THAT(r.kappa_begin(), WithinAbs(-c.kappa_end(), 1e-14));
      for (double s : { 0.2, 0.7 }) {
        check_vec(r.eval(s * L), c.eval((1 - s) * L), 1e-12);
      }
      CHECK(std::abs(r.theta_begin()) <= clothoids::pi);
    }
    SECTION("trim and change of origin") {
      ClothoidCurve t = c;
      t.trim(0.25 * L, 0.75 * L);
      CHECK_THAT(t.length(), WithinAbs(0.5 * L, 1e-15));
      for (double s : { 0.0, 0.1, 0.5 }) {
        check_vec(t.eval(s * L), c.eval((0.25 + s) * L), 1e-12);
        CHECK_THAT(t.kappa(s * L), WithinAbs(c.kappa((0.25 + s) * L), 1e-13));
      }
      ClothoidCurve e = c;
      e.change_curvilinear_origin(-L, L);
      check_vec(e.end_point(), c.begin_point(), 1e-12);
    }
    SECTION("translate, rotate and scale") {
      ClothoidCurve m = c;
      m.translate(1.5, -2);
      check_vec(m.eval(0.3 * L),
                { c.eval(0.3 * L).x + 1.5, c.eval(0.3 * L).y - 2 },
                1e-13);

      ClothoidCurve r = c;
      r.rotate(0.7, 1, 2);
      const Vec2 p   = c.eval(0.6 * L);
      const double C = std::cos(0.7);
      const double S = std::sin(0.7);
      check_vec(r.eval(0.6 * L),
                { 1 + C * (p.x - 1) - S * (p.y - 2),
                  2 + S * (p.x - 1) + C * (p.y - 2) },
                1e-12);

      ClothoidCurve z = c;
      z.scale(2.5);
      const Vec2 q = c.eval(0.4 * L);
      check_vec(z.eval(0.4 * 2.5 * L),
                { c.x_begin() + 2.5 * (q.x - c.x_begin()),
                  c.y_begin() + 2.5 * (q.y - c.y_begin()) },
                1e-12);
    }
  }
}

TEST_CASE("special cases", "[curve]") {
  SECTION("segment") {
    const ClothoidCurve c(1, 2, 0.5, 0, 0, 3);
    check_vec(c.end_point(),
              { 1 + 3 * std::cos(0.5), 2 + 3 * std::sin(0.5) },
              1e-15);
    CHECK(c.kappa_end() == 0);
  }
  SECTION("circle") {
    const double R = 2;
    const ClothoidCurve c(R,
                          0,
                          clothoids::half_pi,
                          1 / R,
                          0,
                          clothoids::pi * R);
    check_vec(c.end_point(), { -R, 0 }, 1e-14);
    check_vec(c.eval(clothoids::half_pi * R), { 0, R }, 1e-14);
    CHECK_THAT(c.theta_end(), WithinAbs(3 * clothoids::half_pi, 1e-15));
  }
  SECTION("is a trivially copyable value type") {
    STATIC_REQUIRE(std::is_trivially_copyable_v<ClothoidCurve>);
    STATIC_REQUIRE(sizeof(ClothoidCurve) == 6 * sizeof(double));
  }
}
