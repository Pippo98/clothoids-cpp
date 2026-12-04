#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <random>
#include <vector>

#include "clothoids/angles.hpp"
#include "clothoids/clothoid_list.hpp"
#include "clothoids/reeds_shepp.hpp"

using Catch::Matchers::WithinAbs;
using clothoids::ReedsSheppMethod;
using clothoids::ReedsSheppResult;
using clothoids::Status;

namespace {

  constexpr double pi = clothoids::pi;

  // The path goes from state 0 to state 1: consecutive segments meet, the heading of the vehicle (the angle of the
  // segment, plus pi backward) is continuous, the curvature is +-k_max or 0 as the word says.
  void check_path(const ReedsSheppResult &r,
                  double x0,
                  double y0,
                  double th0,
                  double x1,
                  double y1,
                  double th1,
                  double k_max) {
    REQUIRE(r.ok());
    REQUIRE(r.count >= 2);  // 2 or 3 with a free final heading
    REQUIRE(r.count <= 5);
    const double scale = 1 / k_max + std::hypot(x1 - x0, y1 - y0);
    double heading     = th0;
    double px = x0, py = y0;
    for (std::size_t i = 0; i < r.count; ++i) {
      const clothoids::ClothoidCurve &c = r.segments[i];
      CHECK(c.dkappa() == 0);
      CHECK(c.length() >= 0);
      CHECK_THAT(c.x_begin(), WithinAbs(px, 1e-12 * scale));
      CHECK_THAT(c.y_begin(), WithinAbs(py, 1e-12 * scale));
      const double vehicle = c.theta_begin() + (r.reverse[i] ? pi : 0);
      CHECK(std::abs(clothoids::remove_2pi(vehicle - heading)) < 1e-12);
      // steering left turns the direction of travel left forward and right backward
      const double steer = r.word[i] == 'L' ? 1 : r.word[i] == 'R' ? -1 : 0;
      CHECK(c.kappa_begin() == (r.reverse[i] ? -steer : steer) * k_max);
      heading                 = c.theta_end() + (r.reverse[i] ? pi : 0);
      const clothoids::Vec2 e = c.end_point();
      px                      = e.x;
      py                      = e.y;
    }
    CHECK(r.word[r.count] == '\0');
    CHECK_THAT(px, WithinAbs(x1, 1e-11 * scale));
    CHECK_THAT(py, WithinAbs(y1, 1e-11 * scale));
    CHECK(std::abs(clothoids::remove_2pi(heading - th1)) < 1e-11);
  }

}  // namespace

TEST_CASE("Reeds-Shepp paths with known lengths", "[reeds_shepp]") {
  // straight ahead and straight back
  ReedsSheppResult r = clothoids::build_reeds_shepp({ 0, 0, 0 }, { 5, 0, 0 }, 1);
  check_path(r, 0, 0, 0, 5, 0, 0, 1);
  CHECK_THAT(r.length(), WithinAbs(5, 1e-14));
  r = clothoids::build_reeds_shepp({ 0, 0, 0 }, { -5, 0, 0 }, 1);
  check_path(r, 0, 0, 0, -5, 0, 0, 1);
  CHECK_THAT(r.length(), WithinAbs(5, 1e-14));
  bool backward = false;
  for (std::size_t i = 0; i < r.count; ++i) {
    backward = backward || (r.reverse[i] && r.segments[i].length() > 0);
  }
  CHECK(backward);
  // a quarter of a circle of radius 2, forward steering left, and backward steering left
  r = clothoids::build_reeds_shepp({ 1, 1, 0 }, { 3, 3, pi / 2 }, 0.5);
  check_path(r, 1, 1, 0, 3, 3, pi / 2, 0.5);
  CHECK_THAT(r.length(), WithinAbs(pi, 1e-14));
  r = clothoids::build_reeds_shepp({ 1, 1, 0 }, { -1, 3, -pi / 2 }, 0.5);
  check_path(r, 1, 1, 0, -1, 3, -pi / 2, 0.5);
  CHECK_THAT(r.length(), WithinAbs(pi, 1e-14));
  // a list of its segments
  clothoids::ClothoidList L;
  REQUIRE(L.push_back(r) == Status::ok);
  CHECK(L.num_segments() == r.count);
  CHECK_THAT(L.length(), WithinAbs(r.length(), 1e-14));
  // the same state: nothing to do
  CHECK_THAT(clothoids::reeds_shepp_length({ 1, 2, 3 }, { 1, 2, 3 }, 1), WithinAbs(0, 1e-14));
  // bad input
  CHECK(clothoids::build_reeds_shepp({ 0, 0, 0 }, { 1, 1, 0 }, 0).status == Status::invalid_input);
  CHECK(clothoids::build_reeds_shepp({ 0, 0, NAN }, { 1, 1, 0 }, 1).status == Status::invalid_input);
  CHECK(std::isnan(clothoids::reeds_shepp_length({ 0, 0, 0 }, { 1, 1, 0 }, -1)));
}

TEST_CASE("Reeds-Shepp paths: the accelerated method against the exhaustive search", "[reeds_shepp]") {
  std::mt19937 gen(3);
  std::uniform_real_distribution<double> U(-1, 1);
  for (int k = 0; k < 200000; ++k) {
    // from goals near the start, where the paths have cusps, to far ones
    const double reach = k % 4 == 0 ? 0.5 : k % 4 == 1 ? 2 : k % 4 == 2 ? 6 : 30;
    const double k_max = std::exp(U(gen));
    const double x0 = 5 * U(gen), y0 = 5 * U(gen), th0 = 4 * U(gen), th1 = 4 * U(gen);
    const double x1 = x0 + reach * U(gen) / k_max, y1 = y0 + reach * U(gen) / k_max;
    const double La = clothoids::reeds_shepp_length({ x0, y0, th0 }, { x1, y1, th1 }, k_max);
    const double Le = clothoids::reeds_shepp_length({ x0, y0, th0 },
                                                    { x1, y1, th1 },
                                                    k_max,
                                                    ReedsSheppMethod::exhaustive);
    INFO("case " << k);
    REQUIRE_THAT(La * k_max, WithinAbs(Le * k_max, 1e-12));
    if (k % 50 == 0) {
      const ReedsSheppResult r = clothoids::build_reeds_shepp({ x0, y0, th0 }, { x1, y1, th1 }, k_max);
      check_path(r, x0, y0, th0, x1, y1, th1, k_max);
      CHECK_THAT(r.length(), WithinAbs(La, 1e-12 / k_max));
      const ReedsSheppResult e = clothoids::build_reeds_shepp({ x0, y0, th0 },
                                                              { x1, y1, th1 },
                                                              k_max,
                                                              ReedsSheppMethod::exhaustive);
      check_path(e, x0, y0, th0, x1, y1, th1, k_max);
    }
  }
}

TEST_CASE("Reeds-Shepp distances are symmetric and invariant under rigid motions", "[reeds_shepp]") {
  std::mt19937 gen(5);
  std::uniform_real_distribution<double> U(-1, 1);
  for (int k = 0; k < 20000; ++k) {
    const double x0 = 3 * U(gen), y0 = 3 * U(gen), th0 = 4 * U(gen);
    const double x1 = 3 * U(gen), y1 = 3 * U(gen), th1 = 4 * U(gen);
    const double L = clothoids::reeds_shepp_length({ x0, y0, th0 }, { x1, y1, th1 }, 1);
    // the reverse path, driven the other way
    CHECK_THAT(clothoids::reeds_shepp_length({ x1, y1, th1 }, { x0, y0, th0 }, 1), WithinAbs(L, 1e-12));
    // a rotation by a and a translation by (2, -1)
    const double a = 3 * U(gen), c = std::cos(a), s = std::sin(a);
    const double L2 = clothoids::reeds_shepp_length({ c * x0 - s * y0 + 2, s * x0 + c * y0 - 1, th0 + a },
                                                    { c * x1 - s * y1 + 2, s * x1 + c * y1 - 1, th1 + a },
                                                    1);
    CHECK_THAT(L2, WithinAbs(L, 1e-12));
    // a scale: radius 2, everything twice as long
    CHECK_THAT(clothoids::reeds_shepp_length({ 2 * x0, 2 * y0, th0 }, { 2 * x1, 2 * y1, th1 }, 0.5),
               WithinAbs(2 * L, 1e-12));
  }
}

TEST_CASE("Reeds-Shepp paths on the boundaries of the partition", "[reeds_shepp]") {
  // goals on the axes, on the turning circles of the start and next to them, headings on multiples of pi / 4: where
  // the predicates of the partition and the formulas meet their limits. Within about 1e-9 of some boundaries the
  // partition can select a kind of path slightly longer than the shortest (by up to that distance, as the reference
  // implementation of the authors: e.g. 5e-10 for the goal (1e-9, 2, pi)), never a shorter one.
  const double coords[] = { -4, -2, -std::sqrt(2.0), -1, -0.5, -1e-9, 0, 1e-9, 0.5, 1, std::sqrt(2.0), 2, 4 };
  int n                 = 0;
  for (const double x : coords) {
    for (const double y : coords) {
      for (int a = -4; a <= 4; ++a) {
        for (const double eps : { 0.0, 1e-12, -1e-12 }) {
          const double th = a * pi / 4 + eps;
          INFO("x " << x << " y " << y << " theta " << th);
          const double La = clothoids::reeds_shepp_length({ 0, 0, 0 }, { x, y, th }, 1);
          const double Le = clothoids::reeds_shepp_length({ 0, 0, 0 }, { x, y, th }, 1, ReedsSheppMethod::exhaustive);
          CHECK(La >= Le - 1e-12);
          CHECK(La <= Le + 1e-9);
          check_path(clothoids::build_reeds_shepp({ 0, 0, 0 }, { x, y, th }, 1), 0, 0, 0, x, y, th, 1);
          ++n;
        }
      }
    }
  }
  CHECK(n == 13 * 13 * 9 * 3);
}

// -- Free final heading -----------------------------------------------------------------------------------------------

namespace {

  // The shortest length over the final heading, by the exhaustive method: samples, then golden sections around the
  // local minima of the samples.
  double brute_force_to_point(double x0, double y0, double th0, double x1, double y1, double k_max, int samples) {
    auto L = [&](double th) {
      return clothoids::reeds_shepp_length({ x0, y0, th0 }, { x1, y1, th }, k_max, ReedsSheppMethod::exhaustive);
    };
    std::vector<double> v(static_cast<std::size_t>(samples));
    for (int i = 0; i < samples; ++i) {
      v[static_cast<std::size_t>(i)] = L(-pi + 2 * pi * i / samples);
    }
    double best = 1e300;
    for (int i = 0; i < samples; ++i) {
      const double vi = v[static_cast<std::size_t>(i)];
      if (vi > v[static_cast<std::size_t>((i + samples - 1) % samples)] ||
          vi > v[static_cast<std::size_t>((i + 1) % samples)]) {
        continue;
      }
      double a = -pi + 2 * pi * (i - 1) / samples;
      double b = -pi + 2 * pi * (i + 1) / samples;
      for (int k = 0; k < 60; ++k) {
        const double m1 = a + (b - a) * 0.381966011250105;
        const double m2 = b - (b - a) * 0.381966011250105;
        if (L(m1) < L(m2)) {
          b = m2;
        } else {
          a = m1;
        }
      }
      best = std::min(best, L((a + b) / 2));
    }
    return best;
  }

  void check_to_point(double x0, double y0, double th0, double x1, double y1, double k_max) {
    const double L           = clothoids::reeds_shepp_length_to_point({ x0, y0, th0 }, { x1, y1 }, k_max);
    const ReedsSheppResult r = clothoids::build_reeds_shepp_to_point({ x0, y0, th0 }, { x1, y1 }, k_max);
    REQUIRE(r.ok());
    REQUIRE(r.count >= 2);
    REQUIRE(r.count <= 3);
    const clothoids::ClothoidCurve &last = r.segments[r.count - 1];
    const double th1                     = last.theta_end() + (r.reverse[r.count - 1] ? pi : 0);
    check_path(r, x0, y0, th0, x1, y1, th1, k_max);
    CHECK_THAT(r.length(), WithinAbs(L, 1e-12 / k_max));
    // no shorter path to the same final state
    CHECK_THAT(clothoids::reeds_shepp_length({ x0, y0, th0 }, { x1, y1, th1 }, k_max, ReedsSheppMethod::exhaustive),
               WithinAbs(L, 1e-12 / k_max));
  }

}  // namespace

TEST_CASE("Reeds-Shepp paths to a point: the shortest over the final heading", "[reeds_shepp]") {
  std::mt19937 gen(21);
  std::uniform_real_distribution<double> U(-1, 1);
  for (int k = 0; k < 150; ++k) {
    const double reach = k % 3 == 0 ? 1.5 : k % 3 == 1 ? 4 : 12;  // the three regions are within 3 r of the start
    const double k_max = std::exp(U(gen));
    const double x0 = 3 * U(gen), y0 = 3 * U(gen), th0 = 4 * U(gen);
    const double x1 = x0 + reach * U(gen) / k_max, y1 = y0 + reach * U(gen) / k_max;
    INFO("case " << k);
    check_to_point(x0, y0, th0, x1, y1, k_max);
    const double L = clothoids::reeds_shepp_length_to_point({ x0, y0, th0 }, { x1, y1 }, k_max);
    CHECK_THAT(L * k_max, WithinAbs(brute_force_to_point(x0, y0, th0, x1, y1, k_max, 1800) * k_max, 1e-9));
  }
}

TEST_CASE("Reeds-Shepp paths to a point on the boundaries of the regions", "[reeds_shepp]") {
  // on the axes, on the turning circles of the start and on the circle of radius sqrt(5) around them
  const double coords[] = { -3, -std::sqrt(5.0), -2, -1, -0.5, -1e-9, 0, 1e-9, 0.5, 1, 2, std::sqrt(5.0), 3 };
  for (const double x : coords) {
    for (const double y : coords) {
      INFO("goal " << x << " " << y);
      check_to_point(0, 0, 0, x, y, 1);
      // not longer than the shortest path with any of 720 final headings
      const double L = clothoids::reeds_shepp_length_to_point({ 0, 0, 0 }, { x, y }, 1);
      double best    = 1e300;
      for (int i = 0; i < 720; ++i) {
        best = std::min(best, clothoids::reeds_shepp_length({ 0, 0, 0 }, { x, y, -pi + 2 * pi * i / 720 }, 1));
      }
      CHECK(L <= best + 1e-12);
    }
  }
  CHECK(clothoids::build_reeds_shepp_to_point({ 0, 0, 0 }, { 1, 1 }, 0).status == Status::invalid_input);
  CHECK(std::isnan(clothoids::reeds_shepp_length_to_point({ 0, 0, NAN }, { 1, 1 }, 1)));
}

TEST_CASE("the pose of the vehicle along a Reeds-Shepp path", "[reeds_shepp]") {
  auto same_angle = [](double a, double b) {
    return std::abs(std::remainder(a - b, 2 * pi)) < 1e-9;
  };
  std::mt19937 rng(7);
  std::uniform_real_distribution<double> u(-5, 5);
  std::uniform_real_distribution<double> a(-pi, pi);
  for (int k = 0; k < 500; ++k) {
    const clothoids::Pose start{ u(rng), u(rng), a(rng) };
    const clothoids::Pose goal{ u(rng), u(rng), a(rng) };
    const ReedsSheppResult r = clothoids::build_reeds_shepp(start, goal, 0.7);
    REQUIRE(r.ok());
    // the ends: the start and the goal, with their headings
    const clothoids::Pose p0 = r.pose(0);
    const clothoids::Pose p1 = r.pose(r.length());
    CHECK_THAT(p0.x, WithinAbs(start.x, 1e-9));
    CHECK_THAT(p0.y, WithinAbs(start.y, 1e-9));
    CHECK(same_angle(p0.theta, start.theta));
    CHECK_THAT(p1.x, WithinAbs(goal.x, 1e-9));
    CHECK_THAT(p1.y, WithinAbs(goal.y, 1e-9));
    CHECK(same_angle(p1.theta, goal.theta));
    // clipped outside the path
    CHECK(r.pose(-1) == p0);
    const clothoids::Pose past = r.pose(r.length() + 1);
    CHECK_THAT(past.x, WithinAbs(p1.x, 1e-12));
    CHECK_THAT(past.y, WithinAbs(p1.y, 1e-12));
    CHECK_THAT(past.theta, WithinAbs(p1.theta, 1e-12));
    // the heading is the angle of the list, plus pi backward; it is continuous where the gear changes
    clothoids::ClothoidList L;
    REQUIRE(ok(L.push_back(r)));
    std::size_t flips = 0;
    bool previous     = r.backward(0);
    for (int i = 0; i <= 200; ++i) {
      const double s           = r.length() * i / 200;
      const clothoids::Pose q  = r.pose(s);
      const clothoids::Vec2 pl = L.eval(s);
      CHECK_THAT(q.x, WithinAbs(pl.x, 1e-9));
      CHECK_THAT(q.y, WithinAbs(pl.y, 1e-9));
      CHECK(same_angle(q.theta, L.theta(s) + (r.backward(s) ? pi : 0)));
      flips += r.backward(s) != previous ? 1 : 0;
      previous = r.backward(s);
    }
    CHECK(flips <= r.gear_changes());  // a short stretch between two cusps can fall between the samples
  }
  // parallel parking: a short move forward, backward into the slot, a short move forward (LRLR)
  const double k_max          = 1 / 4.5;
  const ReedsSheppResult park = clothoids::build_reeds_shepp({ 0, 0, 0 }, { -6, -2.5, 0 }, k_max);
  REQUIRE(park.ok());
  CHECK(park.gear_changes() == 2);
  CHECK(!park.backward(0));
  CHECK(park.backward(park.length() / 2));
  CHECK(!park.backward(park.length()));
  // straight ahead: no change of direction
  const ReedsSheppResult ahead = clothoids::build_reeds_shepp({ 0, 0, 0 }, { 10, 0, 0 }, k_max);
  REQUIRE(ahead.ok());
  CHECK(ahead.gear_changes() == 0);
  CHECK(!ahead.backward(5));
  CHECK_THAT(ahead.pose(5).x, WithinAbs(5, 1e-12));
}
