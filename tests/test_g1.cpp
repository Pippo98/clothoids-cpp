#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>

#include "clothoids/g1.hpp"
#include "data/reference_data.hpp"
#include "test_helpers.hpp"

using Catch::Matchers::WithinAbs;
using clothoids::build_G1;
using clothoids::build_G1_D;
using clothoids::Status;

TEST_CASE("G1 interpolation matches the original library", "[g1]") {
  int solved = 0;
  for (const auto &row : reference::g1) {
    INFO("theta0 = " << row.theta0 << " theta1 = " << row.theta1 << " from (" << row.x0 << "," << row.y0 << ") to ("
                     << row.x1 << "," << row.y1 << ")");
    const auto r = build_G1({ row.x0, row.y0, row.theta0 }, { row.x1, row.y1, row.theta1 });
    REQUIRE(r.ok() == (row.ok == 1));
    if (!r.ok()) {
      continue;
    }
    ++solved;
    const clothoids::ClothoidCurve &c = r.curve;
    CHECK(test::scaled_error(c.length(), row.length) < 1e-10);
    CHECK(test::scaled_error(c.kappa_begin(), row.kappa0) < 1e-10);
    CHECK(test::scaled_error(c.dkappa(), row.dkappa) < 1e-10);
    // the curve interpolates the data
    const clothoids::Vec2 e = c.end_point();
    CHECK_THAT(e.x, WithinAbs(row.x1, 1e-10));
    CHECK_THAT(e.y, WithinAbs(row.y1, 1e-10));
    CHECK(test::angle_distance(c.theta_end(), row.theta1) < 1e-10);
    CHECK(c.theta_begin() == row.theta0);

    const auto d = build_G1_D({ row.x0, row.y0, row.theta0 }, { row.x1, row.y1, row.theta1 });
    REQUIRE(d.ok());
    CHECK(test::scaled_error(d.curve.length(), row.length) < 1e-10);
    const clothoids::G1Derivatives &D = d.derivatives;
    CHECK(test::scaled_error(D.length.d_theta0, row.L_L) < 1e-8);
    CHECK(test::scaled_error(D.length.d_theta1, row.L_R) < 1e-8);
    CHECK(test::scaled_error(D.kappa0.d_theta0, row.k_L) < 1e-8);
    CHECK(test::scaled_error(D.kappa0.d_theta1, row.k_R) < 1e-8);
    CHECK(test::scaled_error(D.dkappa.d_theta0, row.dk_L) < 1e-8);
    CHECK(test::scaled_error(D.dkappa.d_theta1, row.dk_R) < 1e-8);
  }
  CHECK(solved > 100);
}

TEST_CASE("G1 derivatives agree with finite differences", "[g1]") {
  constexpr double h = 1e-6;
  for (double th0 : { -2.0, -0.3, 0.0, 1.1 }) {
    for (double th1 : { -1.4, 0.2, 2.5 }) {
      INFO("theta0 = " << th0 << " theta1 = " << th1);
      const auto d = build_G1_D({ -1, 0.5, th0 }, { 2, 1, th1 });
      REQUIRE(d.ok());
      auto at = [&](double a, double b) {
        const auto r = build_G1({ -1, 0.5, a }, { 2, 1, b });
        REQUIRE(r.ok());
        return r.curve;
      };
      const auto p0                     = at(th0 + h, th1);
      const auto m0                     = at(th0 - h, th1);
      const auto p1                     = at(th0, th1 + h);
      const auto m1                     = at(th0, th1 - h);
      const clothoids::G1Derivatives &D = d.derivatives;
      CHECK_THAT(D.length.d_theta0, WithinAbs((p0.length() - m0.length()) / (2 * h), 1e-6));
      CHECK_THAT(D.length.d_theta1, WithinAbs((p1.length() - m1.length()) / (2 * h), 1e-6));
      CHECK_THAT(D.kappa0.d_theta0, WithinAbs((p0.kappa_begin() - m0.kappa_begin()) / (2 * h), 1e-6));
      CHECK_THAT(D.kappa0.d_theta1, WithinAbs((p1.kappa_begin() - m1.kappa_begin()) / (2 * h), 1e-6));
      CHECK_THAT(D.dkappa.d_theta0, WithinAbs((p0.dkappa() - m0.dkappa()) / (2 * h), 1e-6));
      CHECK_THAT(D.dkappa.d_theta1, WithinAbs((p1.dkappa() - m1.dkappa()) / (2 * h), 1e-6));
      CHECK_THAT(D.kappa1.d_theta0, WithinAbs((p0.kappa_end() - m0.kappa_end()) / (2 * h), 1e-6));
      CHECK_THAT(D.kappa1.d_theta1, WithinAbs((p1.kappa_end() - m1.kappa_end()) / (2 * h), 1e-6));
    }
  }
}

TEST_CASE("G1 point derivatives agree with finite differences", "[g1]") {
  // chords of length 1e-3 .. 50 in several directions
  struct Chord {
    double x0, y0, x1, y1;
  };
  for (const Chord &ch :
       { Chord{ -1, 0.5, 2, 1 }, Chord{ 0, 0, 1e-3, -6e-4 }, Chord{ 3, 1, -40, 30 }, Chord{ 1, 2, 1, -1 } }) {
    const double r   = std::hypot(ch.x1 - ch.x0, ch.y1 - ch.y0);
    const double h   = 1e-6 * r;
    const double phi = std::atan2(ch.y1 - ch.y0, ch.x1 - ch.x0);
    for (double th0 : { -2.0, -0.3, 0.0, 1.1 }) {
      for (double th1 : { -1.4, 0.2, 2.5 }) {
        INFO("chord (" << ch.x0 << "," << ch.y0 << ") -> (" << ch.x1 << "," << ch.y1 << ") theta0 = " << th0
                       << " theta1 = " << th1);
        const double a = phi + th0;  // angles relative to the chord as in the angle test
        const double b = phi + th1;
        const auto d   = build_G1_D({ ch.x0, ch.y0, a }, { ch.x1, ch.y1, b });
        REQUIRE(d.ok());
        const auto dd = clothoids::build_G1_DD({ ch.x0, ch.y0, a }, { ch.x1, ch.y1, b });
        REQUIRE(dd.ok());
        const clothoids::G1PointDerivatives &P = d.point_derivatives;
        // derivative of every quantity with respect to coordinate k (x0, y0, x1, y1) by central differences
        for (int k = 0; k < 4; ++k) {
          double p[4] = { ch.x0, ch.y0, ch.x1, ch.y1 };
          double m[4] = { ch.x0, ch.y0, ch.x1, ch.y1 };
          p[k] += h;
          m[k] -= h;
          const auto cp = build_G1({ p[0], p[1], a }, { p[2], p[3], b });
          const auto cm = build_G1({ m[0], m[1], a }, { m[2], m[3], b });
          REQUIRE(cp.ok());
          REQUIRE(cm.ok());
          auto pick = [k](const clothoids::PointSensitivity &s) {
            return k == 0 ? s.d_x0 : k == 1 ? s.d_y0 : k == 2 ? s.d_x1 : s.d_y1;
          };
          auto fd = [&](auto get) {
            return (get(cp.curve) - get(cm.curve)) / (2 * h);
          };
          const double dL  = fd([](const auto &c) {
            return c.length();
          });
          const double dk0 = fd([](const auto &c) {
            return c.kappa_begin();
          });
          const double ddk = fd([](const auto &c) {
            return c.dkappa();
          });
          const double dk1 = fd([](const auto &c) {
            return c.kappa_end();
          });
          INFO("coordinate " << k);
          CHECK(test::scaled_error(pick(P.length), dL) < 1e-6);
          CHECK(test::scaled_error(pick(P.kappa0), dk0) < 1e-6);
          CHECK(test::scaled_error(pick(P.dkappa), ddk) < 1e-6);
          CHECK(test::scaled_error(pick(P.kappa1), dk1) < 1e-6);
          CHECK(pick(dd.point_derivatives.length) == pick(P.length));
          CHECK(pick(dd.point_derivatives.dkappa) == pick(P.dkappa));
        }
      }
    }
  }
}

TEST_CASE("G1 second derivatives match the original library", "[g1]") {
  int solved = 0;
  for (const auto &row : reference::g1_dd) {
    INFO("theta0 = " << row.theta0 << " theta1 = " << row.theta1 << " from (" << row.x0 << "," << row.y0 << ") to ("
                     << row.x1 << "," << row.y1 << ")");
    const auto r = clothoids::build_G1_DD({ row.x0, row.y0, row.theta0 }, { row.x1, row.y1, row.theta1 });
    REQUIRE(r.ok() == (row.ok == 1));
    if (!r.ok()) {
      continue;
    }
    ++solved;
    const clothoids::G1SecondDerivatives &S = r.second_derivatives;
    CHECK(test::scaled_error(S.length.d_theta0_theta0, row.L_LL) < 1e-7);
    CHECK(test::scaled_error(S.length.d_theta0_theta1, row.L_LR) < 1e-7);
    CHECK(test::scaled_error(S.length.d_theta1_theta1, row.L_RR) < 1e-7);
    CHECK(test::scaled_error(S.kappa0.d_theta0_theta0, row.k_LL) < 1e-7);
    CHECK(test::scaled_error(S.kappa0.d_theta0_theta1, row.k_LR) < 1e-7);
    CHECK(test::scaled_error(S.kappa0.d_theta1_theta1, row.k_RR) < 1e-7);
    CHECK(test::scaled_error(S.dkappa.d_theta0_theta0, row.dk_LL) < 1e-7);
    CHECK(test::scaled_error(S.dkappa.d_theta0_theta1, row.dk_LR) < 1e-7);
    CHECK(test::scaled_error(S.dkappa.d_theta1_theta1, row.dk_RR) < 1e-7);
  }
  CHECK(solved > 100);
}

TEST_CASE("G1 second derivatives agree with finite differences of the first ones", "[g1]") {
  constexpr double h = 1e-5;
  for (double th0 : { -2.0, -0.3, 0.0, 1.1, 2.9 }) {
    for (double th1 : { -2.8, -1.4, 0.2, 2.5 }) {
      INFO("theta0 = " << th0 << " theta1 = " << th1);
      const auto dd = clothoids::build_G1_DD({ -1, 0.5, th0 }, { 2, 1, th1 });
      REQUIRE(dd.ok());
      const auto d = build_G1_D({ -1, 0.5, th0 }, { 2, 1, th1 });
      REQUIRE(d.ok());
      // same solution and first derivatives as build_G1_D
      CHECK(dd.curve.length() == d.curve.length());
      CHECK(dd.derivatives.length.d_theta0 == d.derivatives.length.d_theta0);
      CHECK(dd.derivatives.kappa1.d_theta1 == d.derivatives.kappa1.d_theta1);

      auto at = [&](double a, double b) {
        const auto r = build_G1_D({ -1, 0.5, a }, { 2, 1, b });
        REQUIRE(r.ok());
        return r.derivatives;
      };
      const clothoids::G1Derivatives p0 = at(th0 + h, th1);
      const clothoids::G1Derivatives m0 = at(th0 - h, th1);
      const clothoids::G1Derivatives p1 = at(th0, th1 + h);
      const clothoids::G1Derivatives m1 = at(th0, th1 - h);
      // scale of the tolerance: the second derivatives grow with the curvature
      auto check = [&](const clothoids::AngleSensitivity2 &s,
                       clothoids::AngleSensitivity clothoids::G1Derivatives::*q) {
        const double d00 = ((p0.*q).d_theta0 - (m0.*q).d_theta0) / (2 * h);
        const double d01 = ((p1.*q).d_theta0 - (m1.*q).d_theta0) / (2 * h);
        const double d10 = ((p0.*q).d_theta1 - (m0.*q).d_theta1) / (2 * h);
        const double d11 = ((p1.*q).d_theta1 - (m1.*q).d_theta1) / (2 * h);
        const double tol = 1e-5 * (1 + std::abs(d00) + std::abs(d01) + std::abs(d11));
        CHECK_THAT(s.d_theta0_theta0, WithinAbs(d00, tol));
        CHECK_THAT(s.d_theta0_theta1, WithinAbs(d01, tol));
        CHECK_THAT(s.d_theta0_theta1, WithinAbs(d10, tol));  // symmetry of the finite differences
        CHECK_THAT(s.d_theta1_theta1, WithinAbs(d11, tol));
      };
      const clothoids::G1SecondDerivatives &S = dd.second_derivatives;
      check(S.length, &clothoids::G1Derivatives::length);
      check(S.kappa0, &clothoids::G1Derivatives::kappa0);
      check(S.dkappa, &clothoids::G1Derivatives::dkappa);
      check(S.kappa1, &clothoids::G1Derivatives::kappa1);
    }
  }
}

TEST_CASE("G1 special and invalid configurations", "[g1]") {
  SECTION("straight line") {
    const auto r = build_G1({ 0, 0, 0.4 }, { 3 * std::cos(0.4), 3 * std::sin(0.4), 0.4 });
    REQUIRE(r.ok());
    CHECK_THAT(r.curve.length(), WithinAbs(3, 1e-12));
    CHECK_THAT(r.curve.kappa_begin(), WithinAbs(0, 1e-12));
    CHECK_THAT(r.curve.dkappa(), WithinAbs(0, 1e-12));
  }
  SECTION("circle arc") {
    const auto r = build_G1({ 1, 0, clothoids::half_pi }, { -1, 0, -clothoids::half_pi });
    REQUIRE(r.ok());
    CHECK_THAT(r.curve.kappa_begin(), WithinAbs(1, 1e-12));
    CHECK_THAT(r.curve.dkappa(), WithinAbs(0, 1e-12));
    CHECK_THAT(r.curve.length(), WithinAbs(clothoids::pi, 1e-12));
  }
  SECTION("angles are taken modulo 2 pi") {
    const auto a = build_G1({ 0, 0, 0.3 }, { 1, 1, -0.2 });
    const auto b = build_G1({ 0, 0, 0.3 + clothoids::two_pi }, { 1, 1, -0.2 - 2 * clothoids::two_pi });
    REQUIRE(a.ok());
    REQUIRE(b.ok());
    CHECK_THAT(a.curve.length(), WithinAbs(b.curve.length(), 1e-12));
  }
  SECTION("coincident points") {
    CHECK(build_G1({ 1, 1, 0 }, { 1, 1, 0 }).status == Status::invalid_input);
    CHECK(build_G1_D({ 1, 1, 0 }, { 1, 1, 0 }).status == Status::invalid_input);
  }
  SECTION("not a number") {
    CHECK_FALSE(build_G1({ 0, 0, std::nan("") }, { 1, 0, 0 }).ok());
    CHECK_FALSE(build_G1({ 0, 0, 0 }, { std::nan(""), 0, 0 }).ok());
  }
}
