#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <limits>
#include <random>
#include <span>
#include <string>

#include "clothoids/angles.hpp"
#include "clothoids/clothoid_list.hpp"
#include "clothoids/dubins.hpp"
#include "data/reference_data.hpp"
#include "test_helpers.hpp"

using Catch::Matchers::WithinAbs;
using clothoids::DubinsResult;
using clothoids::DubinsType;
using clothoids::Status;

namespace {

  constexpr double pi     = clothoids::pi;
  constexpr double two_pi = 2 * pi;

  double mod2pi(double a) {
    a = std::fmod(a, two_pi);
    return a < 0 ? a + two_pi : a;
  }

  // Shortest length over the six kinds by the closed forms of Shkel and Lumelsky (as in A. Walker's dubins.c), in units
  // of the turning radius: an implementation independent of the one of the library.
  double walker_length(double alpha, double beta, double d) {
    const double sa = std::sin(alpha), sb = std::sin(beta), ca = std::cos(alpha), cb = std::cos(beta);
    const double c_ab = std::cos(alpha - beta);
    double best       = std::numeric_limits<double>::infinity();
    // LSL
    double p2 = 2 + d * d - 2 * c_ab + 2 * d * (sa - sb);
    if (p2 >= 0) {
      const double tmp = std::atan2(cb - ca, d + sa - sb);
      best             = std::min(best, mod2pi(tmp - alpha) + std::sqrt(p2) + mod2pi(beta - tmp));
    }
    // RSR
    p2 = 2 + d * d - 2 * c_ab + 2 * d * (sb - sa);
    if (p2 >= 0) {
      const double tmp = std::atan2(ca - cb, d - sa + sb);
      best             = std::min(best, mod2pi(alpha - tmp) + std::sqrt(p2) + mod2pi(tmp - beta));
    }
    // LSR
    p2 = -2 + d * d + 2 * c_ab + 2 * d * (sa + sb);
    if (p2 >= 0) {
      const double p   = std::sqrt(p2);
      const double tmp = std::atan2(-ca - cb, d + sa + sb) - std::atan2(-2.0, p);
      best             = std::min(best, mod2pi(tmp - alpha) + p + mod2pi(tmp - beta));
    }
    // RSL
    p2 = -2 + d * d + 2 * c_ab - 2 * d * (sa + sb);
    if (p2 >= 0) {
      const double p   = std::sqrt(p2);
      const double tmp = std::atan2(ca + cb, d - sa - sb) - std::atan2(2.0, p);
      best             = std::min(best, mod2pi(alpha - tmp) + p + mod2pi(beta - tmp));
    }
    // RLR
    double tmp = (6 - d * d + 2 * c_ab + 2 * d * (sa - sb)) / 8;
    if (std::abs(tmp) <= 1) {
      const double p = mod2pi(two_pi - std::acos(tmp));
      const double t = mod2pi(alpha - std::atan2(ca - cb, d - sa + sb) + p / 2);
      best           = std::min(best, t + p + mod2pi(alpha - beta - t + p));
    }
    // LRL
    tmp = (6 - d * d + 2 * c_ab + 2 * d * (sb - sa)) / 8;
    if (std::abs(tmp) <= 1) {
      const double p = mod2pi(two_pi - std::acos(tmp));
      const double t = mod2pi(-alpha - std::atan2(ca - cb, d + sa - sb) + p / 2);
      best           = std::min(best, t + p + mod2pi(beta - alpha - t + p));
    }
    return best;
  }

  // The path goes from state 0 to state 1, turning with curvature +-k_max or going straight as its kind says.
  void check_path(const DubinsResult &r,
                  double x0,
                  double y0,
                  double theta0,
                  double x1,
                  double y1,
                  double theta1,
                  double k_max) {
    REQUIRE(r.ok());
    CHECK(r.segments[0].x_begin() == x0);
    CHECK(r.segments[0].y_begin() == y0);
    CHECK(r.segments[0].theta_begin() == theta0);
    for (std::size_t k = 0; k < 3; ++k) {
      CHECK(r.segments[k].dkappa() == 0);
      CHECK(r.segments[k].length() >= 0);
      if (k > 0) {
        CHECK_THAT(r.segments[k].x_begin(), WithinAbs(r.segments[k - 1].x_end(), 1e-14));
        CHECK_THAT(r.segments[k].y_begin(), WithinAbs(r.segments[k - 1].y_end(), 1e-14));
        CHECK(r.segments[k].theta_begin() == r.segments[k - 1].theta_end());
      }
    }
    CHECK_THAT(r.segments[2].x_end(), WithinAbs(x1, 1e-11));
    CHECK_THAT(r.segments[2].y_end(), WithinAbs(y1, 1e-11));
    CHECK(test::angle_distance(r.segments[2].theta_end(), theta1) < 1e-11);
    const std::string_view name = clothoids::to_string(r.type);
    for (std::size_t k = 0; k < 3; ++k) {
      const double expected = name[k] == 'L' ? k_max : name[k] == 'R' ? -k_max : 0;
      CHECK(r.segments[k].kappa_begin() == expected);
    }
  }

}  // namespace

TEST_CASE("Dubins paths match the original library", "[dubins]") {
  for (const auto &row : reference::dubins_paths) {
    const DubinsResult r = clothoids::build_dubins({ row.x0, row.y0, row.theta0 },
                                                   { row.x1, row.y1, row.theta1 },
                                                   row.k_max);
    REQUIRE(row.ok == 1);
    check_path(r, row.x0, row.y0, row.theta0, row.x1, row.y1, row.theta1, row.k_max);
    CHECK(static_cast<int>(r.type) == row.type);
    for (std::size_t k = 0; k < 3; ++k) {
      CHECK(test::curve_distance(r.segments[k], row.arcs[k]) < 1e-12);
    }
    CHECK_THAT(r.derivatives.length.d_theta0, WithinAbs(row.grad[0], 1e-12));
    CHECK_THAT(r.derivatives.length.d_theta1, WithinAbs(row.grad[1], 1e-12));
  }
}

TEST_CASE("Dubins paths are the shortest ones", "[dubins]") {
  std::mt19937 gen(7);
  std::uniform_real_distribution<double> U(-1, 1);
  for (int k = 0; k < 2000; ++k) {
    const double x0 = U(gen), y0 = U(gen), theta0 = 4 * U(gen), theta1 = 4 * U(gen);
    const double r = 3 * (U(gen) + 1), w = 4 * U(gen), k_max = 0.5 + (U(gen) + 1);
    const double x1 = x0 + r * std::cos(w), y1 = y0 + r * std::sin(w);
    const DubinsResult p = clothoids::build_dubins({ x0, y0, theta0 }, { x1, y1, theta1 }, k_max);
    INFO("case " << k << ": " << clothoids::to_string(p.type));
    check_path(p, x0, y0, theta0, x1, y1, theta1, k_max);
    const double th = std::atan2(y1 - y0, x1 - x0);
    const double L  = walker_length(mod2pi(theta0 - th), mod2pi(theta1 - th), k_max * std::hypot(x1 - x0, y1 - y0));
    CHECK_THAT(p.length() * k_max, WithinAbs(L, 1e-9));
  }
}

TEST_CASE("the gradient of the length of a Dubins path", "[dubins]") {
  std::mt19937 gen(11);
  std::uniform_real_distribution<double> U(-1, 1);
  int checked = 0;
  for (int k = 0; k < 400; ++k) {
    const double x0 = U(gen), y0 = U(gen), theta0 = 3 * U(gen), theta1 = 3 * U(gen);
    const double r = 0.2 + 3 * (U(gen) + 1), w = 3 * U(gen), k_max = 0.5 + (U(gen) + 1);
    const double x1 = x0 + r * std::cos(w), y1 = y0 + r * std::sin(w);
    const DubinsResult p = clothoids::build_dubins({ x0, y0, theta0 }, { x1, y1, theta1 }, k_max);
    REQUIRE(p.ok());
    const double h         = 1e-6;
    const DubinsResult a0p = clothoids::build_dubins({ x0, y0, theta0 + h }, { x1, y1, theta1 }, k_max);
    const DubinsResult a0m = clothoids::build_dubins({ x0, y0, theta0 - h }, { x1, y1, theta1 }, k_max);
    const DubinsResult a1p = clothoids::build_dubins({ x0, y0, theta0 }, { x1, y1, theta1 + h }, k_max);
    const DubinsResult a1m = clothoids::build_dubins({ x0, y0, theta0 }, { x1, y1, theta1 - h }, k_max);
    // only where the kind does not change, and away from the arcs of length 0 (a corner of the length)
    const bool same = a0p.type == p.type && a0m.type == p.type && a1p.type == p.type && a1m.type == p.type;
    bool smooth     = true;
    for (const auto &c : p.segments) {
      smooth = smooth && (c.length() > 1e-4 || c.kappa_begin() == 0);
    }
    if (!same || !smooth) {
      continue;
    }
    ++checked;
    INFO("case " << k << ": " << clothoids::to_string(p.type));
    CHECK_THAT(p.derivatives.length.d_theta0, WithinAbs((a0p.length() - a0m.length()) / (2 * h), 1e-6));
    CHECK_THAT(p.derivatives.length.d_theta1, WithinAbs((a1p.length() - a1m.length()) / (2 * h), 1e-6));
  }
  CHECK(checked > 300);
}

TEST_CASE("Dubins paths", "[dubins]") {
  // straight ahead: a segment between two arcs of length 0
  DubinsResult p = clothoids::build_dubins({ 0, 0, 0 }, { 5, 0, 0 }, 1);
  check_path(p, 0, 0, 0, 5, 0, 0, 1);
  CHECK_THAT(p.length(), WithinAbs(5, 1e-14));
  CHECK_THAT(p.segments[1].length(), WithinAbs(5, 1e-14));
  // a half circle to the left, radius 1
  p = clothoids::build_dubins({ 0, 0, 0 }, { 0, 2, pi }, 1);
  check_path(p, 0, 0, 0, 0, 2, pi, 1);
  CHECK_THAT(p.length(), WithinAbs(pi, 1e-14));
  // the same point with the opposite heading: a loop
  p = clothoids::build_dubins({ 1, 1, 0 }, { 1, 1, pi }, 2);
  check_path(p, 1, 1, 0, 1, 1, pi, 2);
  CHECK(p.length() > 0);
  CHECK(std::string(clothoids::to_string(DubinsType::RLR)) == "RLR");
  // the list of the three segments
  clothoids::ClothoidList L;
  REQUIRE(L.push_back(p) == Status::ok);
  CHECK(L.num_segments() == 3);
  CHECK_THAT(L.length(), WithinAbs(p.length(), 1e-15));
  // bad input
  CHECK(clothoids::build_dubins({ 0, 0, 0 }, { 1, 1, 0 }, 0).status == Status::invalid_input);
  CHECK(clothoids::build_dubins({ 0, 0, 0 }, { 1, 1, 0 }, -1).status == Status::invalid_input);
  CHECK(clothoids::build_dubins({ 0, 0, NAN }, { 1, 1, 0 }, 1).status == Status::invalid_input);
}

// -- Through three points ---------------------------------------------------------------------------------------------

namespace {

  using clothoids::Dubins3pMethod;
  using clothoids::Dubins3pResult;

  constexpr Dubins3pMethod methods[6] = { Dubins3pMethod::sample,
                                          Dubins3pMethod::pattern_search,
                                          Dubins3pMethod::pattern_trichotomy,
                                          Dubins3pMethod::pattern_search_bracket,
                                          Dubins3pMethod::pattern_trichotomy_bracket,
                                          Dubins3pMethod::ellipse };

  Dubins3pResult solve_3p(const reference::Dubins3pRow &row, Dubins3pMethod m) {
    clothoids::Dubins3pOptions opt;
    opt.method    = m;
    opt.tolerance = clothoids::pi / 180;  // as the original
    return clothoids::build_dubins_3p({ row.xi, row.yi, row.thetai },
                                      { row.xm, row.ym },
                                      { row.xf, row.yf, row.thetaf },
                                      row.k_max,
                                      opt);
  }

}  // namespace

TEST_CASE("Dubins paths through three points match the original library", "[dubins]") {
  for (const auto &row : reference::dubins_3p) {
    for (std::size_t m = 0; m < 6; ++m) {
      INFO("method " << m);
      REQUIRE(row.ok[m] == 1);
      const Dubins3pResult r = solve_3p(row, methods[m]);
      REQUIRE(r.ok());
      check_path(r.paths[0], row.xi, row.yi, row.thetai, row.xm, row.ym, r.theta_middle(), row.k_max);
      check_path(r.paths[1], row.xm, row.ym, r.theta_middle(), row.xf, row.yf, row.thetaf, row.k_max);
      CHECK_THAT(r.length(), WithinAbs(row.length[m], 1e-10));
      CHECK(test::angle_distance(r.theta_middle(), row.theta_middle[m]) < 1e-7);
      CHECK(r.evaluations == row.evaluations[m]);
      CHECK(static_cast<int>(r.paths[0].type) == row.type0[m]);
      CHECK(static_cast<int>(r.paths[1].type) == row.type1[m]);
    }
  }
}

TEST_CASE("Dubins paths through three points", "[dubins]") {
  std::mt19937 gen(5);
  std::uniform_real_distribution<double> U(-1, 1);
  for (int k = 0; k < 200; ++k) {
    reference::Dubins3pRow row{};
    row.xi                      = 2 * U(gen);
    row.yi                      = 2 * U(gen);
    row.thetai                  = 4 * U(gen);
    row.xm                      = 2 * U(gen);
    row.ym                      = 2 * U(gen);
    row.xf                      = 2 * U(gen);
    row.yf                      = 2 * U(gen);
    row.thetaf                  = 4 * U(gen);
    row.k_max                   = 0.5 + (U(gen) + 1);
    const Dubins3pResult best   = clothoids::build_dubins_3p({ row.xi, row.yi, row.thetai },
                                                             { row.xm, row.ym },
                                                             { row.xf, row.yf, row.thetaf },
                                                             row.k_max);  // the defaults
    const Dubins3pResult sample = solve_3p(row, Dubins3pMethod::sample);
    REQUIRE(best.ok());
    REQUIRE(sample.ok());
    INFO("case " << k);
    // the search is at least as good as the samples one degree apart
    CHECK(best.length() <= sample.length() + 1e-12);
    // a local minimum of the length as a function of the middle angle (at a stationary point, a corner or a jump)
    for (const double h : { -1e-6, 1e-6 }) {
      const double t = best.theta_middle() + h;
      const double
          Lh = clothoids::build_dubins({ row.xi, row.yi, row.thetai }, { row.xm, row.ym, t }, row.k_max).length() +
               clothoids::build_dubins({ row.xm, row.ym, t }, { row.xf, row.yf, row.thetaf }, row.k_max).length();
      CHECK(Lh >= best.length() - 1e-9);
    }
  }

  // the list of the six segments
  const Dubins3pResult r = clothoids::build_dubins_3p({ 0, 0, 0 }, { 2, 1 }, { 4, 0, -1 }, 1);
  REQUIRE(r.ok());
  clothoids::ClothoidList L;
  REQUIRE(L.push_back(r) == Status::ok);
  CHECK(L.num_segments() == 6);
  CHECK_THAT(L.length(), WithinAbs(r.length(), 1e-14));

  // the budget is checked before each step of the refinement: with 1 evaluation the best sample, marked as not
  // converged
  clothoids::Dubins3pOptions opt;
  opt.max_evaluations     = 1;
  const Dubins3pResult r5 = clothoids::build_dubins_3p({ 0, 0, 0 }, { 2, 1 }, { 4, 0, -1 }, 1, opt);
  CHECK(r5.status == Status::not_converged);
  CHECK(r5.length() >= r.length());

  // bad input
  CHECK(clothoids::build_dubins_3p({ 0, 0, 0 }, { 2, 1 }, { 4, 0, -1 }, 0).status == Status::invalid_input);
  opt              = {};
  opt.sample_angle = 0.001;
  CHECK(clothoids::build_dubins_3p({ 0, 0, 0 }, { 2, 1 }, { 4, 0, -1 }, 1, opt).status == Status::invalid_input);
  opt           = {};
  opt.tolerance = 0;
  CHECK(clothoids::build_dubins_3p({ 0, 0, 0 }, { 2, 1 }, { 4, 0, -1 }, 1, opt).status == Status::invalid_input);
}

TEST_CASE("a route of Dubins paths through points", "[dubins]") {
  const double k_max = 0.8;
  const double x[]   = { 0, 3, 6, 6, 2, -1 };
  const double y[]   = { 0, 2, 0, 4, 5, 3 };
  clothoids::ClothoidList route;
  REQUIRE(ok(route.build_dubins_route(x, y, 0.3, -2, k_max)));
  REQUIRE(route.num_segments() == 3 * (std::size(x) - 1));
  // through every point, G1, ending with the given angle
  const clothoids::JointGap g = route.max_joint_gap();
  CHECK_THAT(g.x, WithinAbs(0, 1e-9));
  CHECK_THAT(g.y, WithinAbs(0, 1e-9));
  CHECK_THAT(g.theta, WithinAbs(0, 1e-9));
  for (std::size_t k = 0; k < std::size(x); ++k) {
    const clothoids::Vec2 p = k + 1 < std::size(x)
                                  ? clothoids::Vec2{ route.segment(3 * k).x_begin(), route.segment(3 * k).y_begin() }
                                  : clothoids::Vec2{ route.x_end(), route.y_end() };
    CHECK_THAT(p.x, WithinAbs(x[k], 1e-9));
    CHECK_THAT(p.y, WithinAbs(y[k], 1e-9));
  }
  CHECK_THAT(route.theta_begin(), WithinAbs(0.3, 1e-12));
  CHECK_THAT(std::remainder(route.theta_end() + 2, 2 * clothoids::pi), WithinAbs(0, 1e-9));
  for (const clothoids::ClothoidCurve &c : route.segments()) {
    CHECK(std::abs(c.kappa_begin()) <= k_max * (1 + 1e-12));
  }
  // the same as the searches by hand
  clothoids::ClothoidList by_hand;
  double theta = 0.3;
  for (std::size_t k = 0; k + 2 < std::size(x); ++k) {
    const bool last = k + 3 == std::size(x);
    double far      = -2;
    if (!last) {
      const double oL = std::atan2(y[k + 2] - y[k + 1], x[k + 2] - x[k + 1]);
      const double lL = std::hypot(y[k + 2] - y[k + 1], x[k + 2] - x[k + 1]);
      const double oR = clothoids::unwrap_angle(std::atan2(y[k + 3] - y[k + 2], x[k + 3] - x[k + 2]), oL);
      const double lR = std::hypot(y[k + 3] - y[k + 2], x[k + 3] - x[k + 2]);
      far             = (oL / lL + oR / lR) / (1 / lL + 1 / lR);
    }
    const clothoids::Dubins3pResult r = clothoids::build_dubins_3p({ x[k], y[k], theta },
                                                                   { x[k + 1], y[k + 1] },
                                                                   { x[k + 2], y[k + 2], far },
                                                                   k_max);
    REQUIRE(r.ok());
    REQUIRE(ok(by_hand.push_back(r.paths[0])));
    if (last) {
      REQUIRE(ok(by_hand.push_back(r.paths[1])));
    }
    theta = r.theta_middle();
  }
  REQUIRE(by_hand.num_segments() == route.num_segments());
  for (std::size_t i = 0; i < route.num_segments(); ++i) {
    CHECK(route.segment(i) == by_hand.segment(i));
  }
  // two points: one Dubins path
  clothoids::ClothoidList two;
  REQUIRE(ok(two.build_dubins_route(std::span(x).first(2), std::span(y).first(2), 0.3, 1, k_max)));
  const DubinsResult d = clothoids::build_dubins({ x[0], y[0], 0.3 }, { x[1], y[1], 1 }, k_max);
  REQUIRE(two.num_segments() == 3);
  CHECK(two.segment(1) == d.segments[1]);
  // errors: the list is left empty
  CHECK(two.build_dubins_route(std::span(x).first(1), std::span(y).first(1), 0, 0, k_max) == Status::invalid_input);
  CHECK(two.build_dubins_route(x, std::span(y).first(3), 0, 0, k_max) == Status::invalid_input);
  CHECK(two.build_dubins_route(x, y, 0, 0, -1) == Status::invalid_input);
  CHECK(two.empty());
  clothoids::StaticClothoidList<6> small;
  CHECK(small.build_dubins_route(x, y, 0, 0, k_max) == Status::capacity_exceeded);
}
