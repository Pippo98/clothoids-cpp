#include <array>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <span>

#include "clothoids/arcs.hpp"
#include "clothoids/clothoid_list.hpp"
#include "data/reference_data.hpp"
#include "test_helpers.hpp"

using Catch::Matchers::WithinAbs;
using clothoids::ArcResult;
using clothoids::BiarcResult;
using clothoids::ClothoidCurve;
using clothoids::ClothoidList;
using clothoids::Status;

namespace {

  constexpr double pi = clothoids::pi;

  void check_ends(const ClothoidCurve &c, double x0, double y0, double x1, double y1, double tol) {
    CHECK(c.dkappa() == 0);
    CHECK(c.x_begin() == x0);
    CHECK(c.y_begin() == y0);
    CHECK_THAT(c.x_end(), WithinAbs(x1, tol));
    CHECK_THAT(c.y_end(), WithinAbs(y1, tol));
  }

  // The arcs are joined with the same angle, and the biarc goes from state 0 to state 1.
  void check_biarc(const BiarcResult &b, double x0, double y0, double th0, double x1, double y1, double th1) {
    REQUIRE(b.ok());
    const clothoids::CurveState e = b.segments[0].state_end();
    const clothoids::CurveState m = b.state_middle();
    CHECK_THAT(e.x, WithinAbs(m.x, 1e-13));
    CHECK_THAT(e.y, WithinAbs(m.y, 1e-13));
    CHECK_THAT(e.theta, WithinAbs(m.theta, 1e-13));
    CHECK(b.segments[0].dkappa() == 0);
    CHECK(b.segments[1].dkappa() == 0);
    CHECK(b.segments[0].x_begin() == x0);
    CHECK(b.segments[0].y_begin() == y0);
    CHECK(b.segments[0].theta_begin() == th0);
    CHECK_THAT(b.segments[1].x_end(), WithinAbs(x1, 1e-12));
    CHECK_THAT(b.segments[1].y_end(), WithinAbs(y1, 1e-12));
    CHECK(test::angle_distance(b.segments[1].theta_end(), th1) < 1e-12);
    CHECK(b.length() == b.segments[0].length() + b.segments[1].length());
  }

}  // namespace

TEST_CASE("segments", "[arcs]") {
  const ArcResult r = clothoids::build_segment({ 1, 2 }, { 4, 6 });
  REQUIRE(r.ok());
  CHECK(r.curve.length() == 5);
  CHECK(r.curve.kappa_begin() == 0);
  CHECK(r.curve.theta_begin() == std::atan2(4.0, 3.0));
  check_ends(r.curve, 1, 2, 4, 6, 1e-14);
  CHECK(clothoids::build_segment({ 1, 2 }, { 1, 2 }).status == Status::invalid_input);
  CHECK(clothoids::build_segment({ 1, 2 }, { NAN, 2 }).status == Status::invalid_input);
}

TEST_CASE("circle arcs from a point with an angle to a point match the original library", "[arcs]") {
  for (const auto &row : reference::arcs_G1) {
    const ArcResult r = clothoids::build_arc_G1({ row.x0, row.y0, row.theta0 }, { row.x1, row.y1 });
    REQUIRE(r.ok());
    CHECK(test::curve_distance(r.curve, row.arc) < 1e-13);
    check_ends(r.curve, row.x0, row.y0, row.x1, row.y1, 1e-12);
    CHECK(r.curve.theta_begin() == row.theta0);
  }
}

TEST_CASE("circle arcs from a point with an angle to a point", "[arcs]") {
  // a quarter of the unit circle, counterclockwise and clockwise
  ArcResult r = clothoids::build_arc_G1({ 1, 0, pi / 2 }, { 0, 1 });
  REQUIRE(r.ok());
  CHECK_THAT(r.curve.kappa_begin(), WithinAbs(1, 1e-15));
  CHECK_THAT(r.curve.length(), WithinAbs(pi / 2, 1e-15));
  r = clothoids::build_arc_G1({ 0, 1, 0 }, { 1, 0 });
  REQUIRE(r.ok());
  CHECK_THAT(r.curve.kappa_begin(), WithinAbs(-1, 1e-15));
  // the tangent along the chord: a segment
  r = clothoids::build_arc_G1({ 0, 0, pi / 4 }, { 2, 2 });
  REQUIRE(r.ok());
  CHECK_THAT(r.curve.kappa_begin(), WithinAbs(0, 1e-15));
  CHECK_THAT(r.curve.length(), WithinAbs(std::sqrt(8.0), 1e-15));
  // the angle between the tangent and the chord is taken in [-pi, pi]: also with a tangent given as theta + 2 pi k,
  // and when the chord is behind the tangent, where the original builds an arc of negative length
  // (docs/original_library.md, Fixed)
  for (double theta0 : { 3.0, 3.0 + 4 * pi, 3.0 - 2 * pi }) {
    r = clothoids::build_arc_G1({ 0, 0, theta0 }, { std::cos(-3.0), std::sin(-3.0) });
    REQUIRE(r.ok());
    CHECK(r.curve.length() > 0);
    CHECK(r.curve.theta_begin() == theta0);
    check_ends(r.curve, 0, 0, std::cos(-3.0), std::sin(-3.0), 1e-14);
    // the arc turns by 2 (-3 - 3 + 2 pi)
    CHECK(test::angle_distance(r.curve.theta_end() - theta0, 2 * (2 * pi - 6)) < 1e-13);
  }
  // no circle reaches a point behind the tangent on its line
  CHECK(clothoids::build_arc_G1({ 0, 0, 0 }, { -1, 0 }).status == Status::invalid_input);
  CHECK(clothoids::build_arc_G1({ 0, 0, 0 }, { 0, 0 }).status == Status::invalid_input);
}

TEST_CASE("circle arcs through three points match the original library", "[arcs]") {
  for (const auto &row : reference::arcs_3P) {
    const ArcResult r = clothoids::build_arc_3P({ row.x0, row.y0 }, { row.x1, row.y1 }, { row.x2, row.y2 });
    REQUIRE(r.ok());
    CHECK(test::curve_distance(r.curve, row.arc) < 1e-12);
    check_ends(r.curve, row.x0, row.y0, row.x2, row.y2, 1e-12);
    // the arc passes through the middle point
    CHECK(r.curve.closest_point(row.x1, row.y1).distance < 1e-12);
  }
}

TEST_CASE("circle arcs through three points", "[arcs]") {
  const double c = std::sqrt(0.5);
  ArcResult r    = clothoids::build_arc_3P({ 1, 0 }, { c, c }, { -1, 0 });  // half of the unit circle
  REQUIRE(r.ok());
  CHECK_THAT(r.curve.kappa_begin(), WithinAbs(1, 1e-14));
  CHECK_THAT(r.curve.length(), WithinAbs(pi, 1e-14));
  r = clothoids::build_arc_3P({ -1, 0 }, { c, c }, { 1, 0 });  // the other half, clockwise through the top
  REQUIRE(r.ok());
  CHECK_THAT(r.curve.kappa_begin(), WithinAbs(-1, 1e-14));
  CHECK_THAT(r.curve.length(), WithinAbs(pi, 1e-14));
  r = clothoids::build_arc_3P({ -1, 0 }, { -c, -c }, { 1, 0 });  // counterclockwise through the bottom
  REQUIRE(r.ok());
  CHECK_THAT(r.curve.kappa_begin(), WithinAbs(1, 1e-14));
  CHECK_THAT(r.curve.length(), WithinAbs(pi, 1e-14));
  r = clothoids::build_arc_3P({ 0, 0 }, { 1, 1 }, { -1, 1 });  // three quarters of the circle of center (0, 1)
  REQUIRE(r.ok());
  CHECK_THAT(r.curve.kappa_begin(), WithinAbs(1, 1e-14));
  CHECK_THAT(r.curve.length(), WithinAbs(1.5 * pi, 1e-14));
  // aligned points: a segment in this order, nothing in the others
  r = clothoids::build_arc_3P({ 0, 0 }, { 1, 1 }, { 3, 3 });
  REQUIRE(r.ok());
  CHECK(r.curve.kappa_begin() == 0);
  CHECK(clothoids::build_arc_3P({ 0, 0 }, { 3, 3 }, { 1, 1 }).status == Status::invalid_input);
  CHECK(clothoids::build_arc_3P({ 1, 1 }, { 0, 0 }, { 3, 3 }).status == Status::invalid_input);
  CHECK(clothoids::build_arc_3P({ 0, 0 }, { 0, 0 }, { 3, 3 }).status == Status::invalid_input);
}

TEST_CASE("biarcs match the original library", "[arcs]") {
  for (const auto &row : reference::biarcs) {
    const BiarcResult b = clothoids::build_biarc({ row.x0, row.y0, row.theta0 }, { row.x1, row.y1, row.theta1 });
    REQUIRE(b.ok() == (row.ok != 0));
    check_biarc(b, row.x0, row.y0, row.theta0, row.x1, row.y1, row.theta1);
    CHECK(test::curve_distance(b.segments[0], row.arcs[0]) < 1e-12);
    CHECK(test::curve_distance(b.segments[1], row.arcs[1]) < 1e-12);
  }
}

TEST_CASE("biarcs", "[arcs]") {
  // symmetric ends: two arcs of the same length and opposite curvature, meeting on the axis of the chord
  BiarcResult b = clothoids::build_biarc({ 0, 0, 0.5 }, { 2, 0, 0.5 });
  check_biarc(b, 0, 0, 0.5, 2, 0, 0.5);
  CHECK_THAT(b.segments[0].length(), WithinAbs(b.segments[1].length(), 1e-14));
  CHECK_THAT(b.segments[0].kappa_begin(), WithinAbs(-b.segments[1].kappa_begin(), 1e-14));
  CHECK_THAT(b.state_middle().x, WithinAbs(1, 1e-14));
  // a straight line: two segments
  b = clothoids::build_biarc({ 0, 0, pi / 4 }, { 1, 1, pi / 4 });
  check_biarc(b, 0, 0, pi / 4, 1, 1, pi / 4);
  CHECK(b.segments[0].kappa_begin() == 0);
  CHECK_THAT(b.length(), WithinAbs(std::sqrt(2.0), 1e-15));
  // a half circle: both arcs on the same circle
  b = clothoids::build_biarc({ 1, 0, pi / 2 }, { -1, 0, -pi / 2 });
  check_biarc(b, 1, 0, pi / 2, -1, 0, -pi / 2);
  CHECK_THAT(b.segments[0].kappa_begin(), WithinAbs(1, 1e-14));
  CHECK_THAT(b.segments[1].kappa_begin(), WithinAbs(1, 1e-14));
  // the angles are taken modulo 2 pi
  const BiarcResult b2 = clothoids::build_biarc({ 1, 0, pi / 2 + 2 * pi }, { -1, 0, -pi / 2 - 4 * pi });
  REQUIRE(b2.ok());
  CHECK_THAT(b2.length(), WithinAbs(b.length(), 1e-14));
  CHECK(b2.segments[0].theta_begin() == pi / 2 + 2 * pi);
  // coincident points, and both tangents pointing back along the chord: the arcs would be infinite
  CHECK(clothoids::build_biarc({ 1, 1, 0 }, { 1, 1, 0 }).status == Status::invalid_input);
  CHECK(clothoids::build_biarc({ 0, 0, pi }, { 1, 0, pi }).status == Status::invalid_input);
}

TEST_CASE("biarcs through three points match the original library", "[arcs]") {
  for (const auto &row : reference::biarcs_3P) {
    const BiarcResult b = clothoids::build_biarc_3P({ row.x0, row.y0 }, { row.x1, row.y1 }, { row.x2, row.y2 });
    // the original fails where its Halley iterations wander off (see docs/original_library.md, Fixed); this library
    // falls back to a safeguarded solver, and both arcs turn the same way
    REQUIRE(b.ok());
    if (row.ok != 0) {
      CHECK(test::curve_distance(b.segments[0], row.arcs[0]) < 1e-12);
      CHECK(test::curve_distance(b.segments[1], row.arcs[1]) < 1e-12);
    } else {
      CHECK(b.segments[0].kappa_begin() * b.segments[1].kappa_begin() > 0);
    }
    CHECK_THAT(b.state_middle().x, WithinAbs(row.x1, 1e-12));
    CHECK_THAT(b.state_middle().y, WithinAbs(row.y1, 1e-12));
    check_biarc(b, row.x0, row.y0, b.segments[0].theta_begin(), row.x2, row.y2, b.segments[1].theta_end());
  }
  CHECK(clothoids::build_biarc_3P({ 0, 0 }, { 0, 0 }, { 1, 1 }).status == Status::invalid_input);
  // three aligned points: a straight line
  const BiarcResult b = clothoids::build_biarc_3P({ 0, 0 }, { 1, 1 }, { 3, 3 });
  REQUIRE(b.ok());
  CHECK_THAT(b.length(), WithinAbs(std::sqrt(18.0), 1e-14));
}

TEST_CASE("lists of biarcs match the original library", "[arcs][list]") {
  for (const auto &row : reference::biarc_lists) {
    const std::size_t n = static_cast<std::size_t>(row.npts);
    INFO(n << " points, angles " << (row.theta != nullptr ? "given" : "guessed"));
    ClothoidList L;
    const Status st = row.theta != nullptr
                          ? L.build_biarc_G1(std::span(row.x, n), std::span(row.y, n), std::span(row.theta, n))
                          : L.build_biarc_G1(std::span(row.x, n), std::span(row.y, n));
    REQUIRE(st == Status::ok);
    REQUIRE(L.num_segments() == static_cast<std::size_t>(row.nseg));
    for (std::size_t i = 0; i < L.num_segments(); ++i) {
      INFO("segment " << i);
      CHECK(test::curve_distance(L.segment(i), row.segments[i]) < 1e-12);
      CHECK(L.segment(i).dkappa() == 0);
    }
    for (std::size_t k = 0; k < n; ++k) {
      const clothoids::Vec2 p = L.eval(L.abscissae()[2 * k]);
      CHECK_THAT(p.x, WithinAbs(row.x[k], 1e-12));
      CHECK_THAT(p.y, WithinAbs(row.y[k], 1e-12));
    }
    // G1: continuous angles
    for (std::size_t i = 0; i + 1 < L.num_segments(); ++i) {
      CHECK_THAT(L.segment(i).theta_end(), WithinAbs(L.segment(i + 1).theta_begin(), 1e-12));
    }
  }
}

TEST_CASE("lists of biarcs", "[arcs][list]") {
  // a closed polygon: the angle at the closing point is the same at both ends
  const double x[] = { 0, 2, 2, 0, 0 };
  const double y[] = { 0, 0, 1, 1, 0 };
  ClothoidList L;
  REQUIRE(L.build_biarc_G1(x, y) == Status::ok);
  REQUIRE(L.num_segments() == 8);
  CHECK(test::angle_distance(L.theta_begin(), L.theta_end()) < 1e-14);
  CHECK_THAT(L.x_end(), WithinAbs(0, 1e-14));
  CHECK_THAT(L.y_end(), WithinAbs(0, 1e-14));
  // the angle at a corner is the mean of the chords weighted by the inverse of their lengths
  CHECK_THAT(L.segment(2).theta_begin(), WithinAbs((0.0 / 2 + (pi / 2) / 1) / (1.0 / 2 + 1.0 / 1), 1e-14));

  // appending biarcs
  ClothoidList M;
  REQUIRE(M.push_back_biarc({ 0, 0, 0 }, { 1, 1, pi / 2 }) == Status::ok);
  REQUIRE(M.push_back_biarc({ 0, 2, pi }) == Status::ok);
  REQUIRE(M.num_segments() == 4);
  CHECK_THAT(M.x_end(), WithinAbs(0, 1e-14));
  CHECK_THAT(M.y_end(), WithinAbs(2, 1e-14));
  CHECK(test::angle_distance(M.theta_end(), pi) < 1e-14);
  CHECK(M.push_back_biarc({ M.x_end(), M.y_end(), 0 }) == Status::invalid_input);  // from the end point to itself
  CHECK(M.num_segments() == 4);
  REQUIRE(M.push_back(clothoids::build_biarc({ 0, 2, pi }, { -1, 1, -pi / 2 })) == Status::ok);
  CHECK(M.num_segments() == 6);

  // bad input leaves the list empty
  const double theta[] = { 0, 0, 0, 0, 0 };
  CHECK(L.build_biarc_G1(std::span(x, 4), std::span(y, 4), std::span(theta, 3)) == Status::invalid_input);
  CHECK(L.build_biarc_G1(std::span(x, 1), std::span(y, 1)) == Status::invalid_input);
  const double xx[] = { 0, 1, 1 };
  const double yy[] = { 0, 0, 0 };
  CHECK(L.build_biarc_G1(xx, yy) == Status::invalid_input);
  CHECK(L.empty());

  // fixed storage: 2 (n - 1) arcs
  clothoids::ClothoidListBuffer<7> buffer;
  clothoids::FixedClothoidList F(buffer.segments, buffer.abscissae);
  CHECK(F.build_biarc_G1(x, y) == Status::capacity_exceeded);
  CHECK(F.build_biarc_G1(std::span(x, 4), std::span(y, 4)) == Status::ok);
  CHECK(F.num_segments() == 6);
}

// -- Polylines --------------------------------------------------------------------------------------------------------

TEST_CASE("polylines approximating lists match the original library", "[arcs][polyline]") {
  for (const auto &row : reference::polylines) {
    ClothoidList L;
    for (int i = 0; i < row.nseg; ++i) {
      const auto &c = row.list[i];
      REQUIRE(L.push_back(ClothoidCurve({ c.x0, c.y0, c.theta0, c.kappa0 }, c.dkappa, c.length)) == Status::ok);
    }
    INFO("tolerance " << row.tolerance);
    ClothoidList P;
    REQUIRE(P.build_polyline(L, row.tolerance) == Status::ok);
    REQUIRE(P.num_segments() == static_cast<std::size_t>(row.nvert - 1));
    for (std::size_t i = 0; i < P.num_segments(); ++i) {
      CHECK(P.segment(i).kappa_begin() == 0);
      CHECK(P.segment(i).dkappa() == 0);
      CHECK_THAT(P.segment(i).x_begin(), WithinAbs(row.x[i], 1e-12));
      CHECK_THAT(P.segment(i).y_begin(), WithinAbs(row.y[i], 1e-12));
    }
    CHECK_THAT(P.x_end(), WithinAbs(row.x[row.nvert - 1], 1e-12));
    CHECK_THAT(P.y_end(), WithinAbs(row.y[row.nvert - 1], 1e-12));
    // the list is within the tolerance of the polyline, and the polyline is shorter
    for (int k = 0; k <= 2000; ++k) {
      const clothoids::Vec2 q = L.eval(L.length() * k / 2000);
      CHECK(P.closest_point(q.x, q.y).distance <= row.tolerance * (1 + 1e-9));
    }
    CHECK(P.length() <= L.length());
  }
}

TEST_CASE("intersections of polylines match the original library", "[arcs][polyline]") {
  for (const auto &row : reference::polyline_intersections) {
    ClothoidList P1;
    ClothoidList P2;
    REQUIRE(P1.build_polyline(std::span(row.x1, 6), std::span(row.y1, 6)) == Status::ok);
    REQUIRE(P2.build_polyline(std::span(row.x2, 6), std::span(row.y2, 6)) == Status::ok);
    std::array<clothoids::Intersection, 16> out;
    const clothoids::IntersectionResult r = P1.intersect(P2, out);
    REQUIRE(r.ok());
    REQUIRE(r.count == static_cast<std::size_t>(row.count));
    for (std::size_t i = 0; i < r.count; ++i) {
      CHECK_THAT(out[i].s1, WithinAbs(row.s1[i], 1e-12));
      CHECK_THAT(out[i].s2, WithinAbs(row.s2[i], 1e-12));
    }
  }
}

TEST_CASE("polylines", "[arcs][polyline]") {
  const double x[] = { 0, 1, 2, 3 };
  const double y[] = { 0, 0, 1, 1 };
  ClothoidList P;
  REQUIRE(P.build_polyline(x, y) == Status::ok);
  REQUIRE(P.num_segments() == 3);
  CHECK_THAT(P.length(), WithinAbs(2 + std::sqrt(2.0), 1e-15));
  CHECK_THAT(P.theta(1.5), WithinAbs(pi / 4, 1e-15));
  // offsets: the offsets of the segments, with a gap at the corners
  CHECK_THAT(P.length(0.3), WithinAbs(P.length(), 1e-14));
  // a part of a polyline (the in-place trim of the original gives segments of negative length, see
  // docs/original_library.md, Fixed)
  ClothoidList Q = P;
  REQUIRE(Q.trim(0.5, 1.5) == Status::ok);
  CHECK(Q.num_segments() == 2);
  CHECK_THAT(Q.length(), WithinAbs(1, 1e-15));
  // one vertex more
  REQUIRE(P.push_back_segment({ 3, 4 }) == Status::ok);
  CHECK(P.num_segments() == 4);
  CHECK_THAT(P.length(), WithinAbs(5 + std::sqrt(2.0), 1e-14));
  CHECK(P.push_back_segment({ 3, 4 }) == Status::invalid_input);
  // bad input leaves the list empty
  const double xs[] = { 0, 1, 1, 2 };
  const double ys[] = { 0, 0, 0, 1 };
  CHECK(P.build_polyline(xs, ys) == Status::invalid_input);
  CHECK(P.build_polyline(std::span(x, 1), std::span(y, 1)) == Status::invalid_input);

  // a circle of radius 2 within 0.01: 2 pi / (2 acos(1 - 0.01 / 2)) = 31.4, so 32 chords, closed with the list
  ClothoidList C;
  REQUIRE(C.push_back(ClothoidCurve({ 2, 0, pi / 2, 0.5 }, 0, 4 * pi)) == Status::ok);
  C.make_closed();
  REQUIRE(P.build_polyline(C, 0.01) == Status::ok);
  CHECK(P.num_segments() == 32);
  CHECK(P.is_closed());
  for (std::size_t i = 0; i < P.num_segments(); ++i) {
    const clothoids::Vec2 m = P.segment(i).eval(P.segment(i).length() / 2);
    CHECK(2 - std::hypot(m.x, m.y) <= 0.01);
  }
  // the same from the curve
  ClothoidList P1;
  REQUIRE(P1.build_polyline(C.segment(0), 0.01) == Status::ok);
  CHECK(P1.num_segments() == 32);
  CHECK(!P1.is_closed());
  // a tolerance beyond the diameter: one chord per segment
  REQUIRE(P1.build_polyline(ClothoidCurve({ 2, 0, pi / 2, 0.5 }, 0, 3), 5) == Status::ok);
  CHECK(P1.num_segments() == 1);
  CHECK(P1.build_polyline(P1, 0.1) == Status::invalid_input);
  CHECK(P1.build_polyline(C, 0) == Status::invalid_input);
  // a segment is one chord
  REQUIRE(P1.build_polyline(ClothoidCurve({ 0, 0, 1, 0 }, 0, 3), 1e-6) == Status::ok);
  CHECK(P1.num_segments() == 1);
}
