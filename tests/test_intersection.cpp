#include <algorithm>
#include <array>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <numbers>
#include <vector>

#include "clothoids/clothoid_curve.hpp"
#include "clothoids/clothoid_list.hpp"
#include "data/reference_data.hpp"

using Catch::Matchers::WithinAbs;
using clothoids::ClothoidCurve;
using clothoids::ClothoidList;
using clothoids::Intersection;
using clothoids::IntersectionResult;
using clothoids::Status;
using clothoids::Vec2;

namespace {

  constexpr double pi = std::numbers::pi;

  using Buffer = std::array<Intersection, 256>;

  ClothoidCurve curve(const reference::CurveParams &p) {
    return { p.x0, p.y0, p.theta0, p.kappa0, p.dkappa, p.length };
  }

  // Gap between the two offset curves at an intersection.
  template <class A, class B>
  double gap(const A &a, double oa, const B &b, double ob, const Intersection &x) {
    const Vec2 p = a.eval_ISO(x.s1, oa);
    const Vec2 q = b.eval_ISO(x.s2, ob);
    return std::hypot(p.x - q.x, p.y - q.y);
  }

  // Crossings of the polylines through n + 1 points of each offset curve, refined by the Newton method.
  template <class A, class B>
  std::vector<std::pair<double, double>> brute_force(const A &a, double oa, const B &b, double ob, int n) {
    std::vector<Vec2> pa(static_cast<std::size_t>(n) + 1);
    std::vector<Vec2> pb(static_cast<std::size_t>(n) + 1);
    for (int i = 0; i <= n; ++i) {
      pa[static_cast<std::size_t>(i)] = a.eval_ISO(a.length() * i / n, oa);
      pb[static_cast<std::size_t>(i)] = b.eval_ISO(b.length() * i / n, ob);
    }
    // boxes of chunks of 64 segments of the second polyline, to skip the segments far apart
    constexpr std::size_t chunk = 64;
    struct Box {
      double x0, y0, x1, y1;
    };
    std::vector<Box> boxes;
    for (std::size_t c = 0; c + 1 < pb.size(); c += chunk) {
      Box box{ pb[c].x, pb[c].y, pb[c].x, pb[c].y };
      for (std::size_t j = c; j <= std::min(c + chunk, pb.size() - 1); ++j) {
        box = { std::min(box.x0, pb[j].x),
                std::min(box.y0, pb[j].y),
                std::max(box.x1, pb[j].x),
                std::max(box.y1, pb[j].y) };
      }
      boxes.push_back(box);
    }
    std::vector<std::pair<double, double>> r;
    for (std::size_t i = 0; i < pa.size() - 1; ++i) {
      const Box a_box{ std::min(pa[i].x, pa[i + 1].x),
                       std::min(pa[i].y, pa[i + 1].y),
                       std::max(pa[i].x, pa[i + 1].x),
                       std::max(pa[i].y, pa[i + 1].y) };
      for (std::size_t j = 0; j < pb.size() - 1; ++j) {
        if (const Box &c = boxes[j / chunk];
            j % chunk == 0 && (c.x0 > a_box.x1 || a_box.x0 > c.x1 || c.y0 > a_box.y1 || a_box.y0 > c.y1)) {
          j += chunk - 1;
          continue;
        }
        const Vec2 p = pa[i], p1 = pa[i + 1], q = pb[j], q1 = pb[j + 1];
        const double dx = p1.x - p.x, dy = p1.y - p.y, ex = q1.x - q.x, ey = q1.y - q.y;
        const double det = dx * ey - dy * ex;
        if (det == 0) {
          continue;
        }
        const double u = ((q.x - p.x) * ey - (q.y - p.y) * ex) / det;
        const double v = ((q.x - p.x) * dy - (q.y - p.y) * dx) / det;
        if (u < 0 || u >= 1 || v < 0 || v >= 1) {
          continue;
        }
        double s = a.length() * (static_cast<double>(i) + u) / n;
        double t = b.length() * (static_cast<double>(j) + v) / n;
        for (int it = 0; it < 50; ++it) {
          const Vec2 X = a.eval_ISO(s, oa), Y = b.eval_ISO(t, ob);
          const Vec2 dX = a.eval_ISO_D(s, oa), dY = b.eval_ISO_D(t, ob);
          const double Fx = X.x - Y.x, Fy = X.y - Y.y, d = dY.x * dX.y - dY.y * dX.x;
          if (d == 0) {
            break;
          }
          s = std::clamp(s + (Fx * dY.y - Fy * dY.x) / d, 0.0, a.length());
          t = std::clamp(t + (Fx * dX.y - Fy * dX.x) / d, 0.0, b.length());
        }
        // a crossing at a vertex of the polylines is found twice
        const bool seen = std::any_of(r.begin(), r.end(), [&](const auto &x) {
          return std::abs(x.first - s) < 1e-7 && std::abs(x.second - t) < 1e-7;
        });
        if (!seen) {
          r.emplace_back(s, t);
        }
      }
    }
    return r;
  }

  bool contains(std::span<const Intersection> x, double s1, double s2, double tol = 1e-7) {
    return std::any_of(x.begin(), x.end(), [&](const Intersection &e) {
      return std::abs(e.s1 - s1) < tol && std::abs(e.s2 - s2) < tol;
    });
  }

  // Pseudo-random numbers in [-1, 1), the same everywhere.
  struct Uniform {
    unsigned long long state{ 88172645463325252ULL };
    double operator()() {
      state ^= state << 13;
      state ^= state >> 7;
      state ^= state << 17;
      return static_cast<double>(state >> 11) / 9007199254740992.0 * 2 - 1;
    }
  };

}  // namespace

TEST_CASE("intersections of lines and circles", "[intersection]") {
  Buffer out;
  const ClothoidCurve lx(-2, 0, 0, 0, 0, 4);
  const ClothoidCurve circle(1, 0, pi / 2, 1, 0, 2 * pi);  // unit circle around the origin, from (1, 0)

  SECTION("two lines") {
    const IntersectionResult r = lx.intersect_ISO(ClothoidCurve(0, -2, pi / 2, 0, 0, 4), out);
    REQUIRE(r.ok());
    REQUIRE(r.count == 1);
    CHECK_THAT(out[0].s1, WithinAbs(2, 1e-14));
    CHECK_THAT(out[0].s2, WithinAbs(2, 1e-14));
    CHECK_FALSE(out[0].overlap);
    CHECK(out[0].s1_end == out[0].s1);
  }
  SECTION("a line through a circle, on its ends") {
    // the circle passes (1, 0) at both ends
    const IntersectionResult r = lx.intersect_ISO(circle, out);
    REQUIRE(r.count == 3);
    CHECK_THAT(out[0].s1, WithinAbs(1, 1e-14));
    CHECK_THAT(out[0].s2, WithinAbs(pi, 1e-14));
    CHECK_THAT(out[1].s1, WithinAbs(3, 1e-14));
    CHECK_THAT(out[1].s2, WithinAbs(0, 1e-14));
    CHECK_THAT(out[2].s2, WithinAbs(2 * pi, 1e-14));
  }
  SECTION("two circles") {
    // radii 1 and 1.5, centers 2 apart: the points at x = (4 + 1 - 2.25) / 4
    const ClothoidCurve other(2 - 1.5, 0, pi / 2, -1 / 1.5, 0, 2 * pi * 1.5);
    const IntersectionResult r = circle.intersect_ISO(other, out);
    REQUIRE(r.count == 2);
    const double x = (4 + 1 - 2.25) / 4;
    CHECK_THAT(out[0].point.x, WithinAbs(x, 1e-14));
    CHECK_THAT(out[0].point.y, WithinAbs(std::sqrt(1 - x * x), 1e-14));
    CHECK_THAT(out[1].point.y, WithinAbs(-std::sqrt(1 - x * x), 1e-14));
  }
  SECTION("offsets, also past the cusp") {
    // ISO offset o of the counterclockwise unit circle: the circle of radius |1 - o|
    for (double o : { 0.5, -0.5, 1.5 }) {
      INFO("offset " << o);
      const IntersectionResult r = lx.intersect_ISO(circle, out, 0, o);
      REQUIRE(r.count == 3);
      CHECK_THAT(out[0].s1, WithinAbs(2 - std::abs(1 - o), 1e-13));
      CHECK_THAT(out[2].s1, WithinAbs(2 + std::abs(1 - o), 1e-13));
    }
    // the offset of a line
    const IntersectionResult r = lx.intersect_ISO(circle, out, 0.5, 0);
    REQUIRE(r.count == 2);
    CHECK_THAT(out[0].point.y, WithinAbs(0.5, 1e-14));
    CHECK_THAT(out[0].point.x, WithinAbs(-std::sqrt(0.75), 1e-14));
  }
  SECTION("tangent contacts") {
    // a line tangent to the circle at (0, 1)
    IntersectionResult r = ClothoidCurve(-1, 1, 0, 0, 0, 2).intersect_ISO(circle, out);
    REQUIRE(r.count == 1);
    CHECK_THAT(out[0].point.x, WithinAbs(0, 1e-7));  // a tangent point is ill conditioned
    CHECK_THAT(out[0].s2, WithinAbs(pi / 2, 1e-7));
    // a circle tangent from inside at (-1, 0): radius 2, center (1, 0)
    r = circle.intersect_ISO(ClothoidCurve(3, 0, pi / 2, 0.5, 0, 4 * pi), out);
    REQUIRE(r.count == 1);
    CHECK_THAT(out[0].s1, WithinAbs(pi, 1e-7));
    CHECK_THAT(out[0].s2, WithinAbs(2 * pi, 1e-7));
    // the same contact at the end of pieces of the two arcs: found once
    for (double w : { 0.5, 0.1, 1e-3 }) {
      ClothoidCurve a = circle;
      ClothoidCurve b(3, 0, pi / 2, 0.5, 0, 4 * pi);
      a.trim(pi - w, pi + w);
      b.trim(2 * pi - 2 * w, 2 * pi + 2 * w);
      INFO("half width " << w);
      CHECK(a.intersect_ISO(b, out).count == 1);
    }
  }
  SECTION("two crossings close together") {
    // an arc of radius 100 just above the line y = 0: the original finds one of the two (README.md, Fixed)
    const ClothoidCurve arc(-100 * std::sin(0.05), -99.9 + 100 * std::cos(0.05), 0.05, -0.01, 0, 10);
    const IntersectionResult r = arc.intersect_ISO(ClothoidCurve(-20, 0, 0, 0, 0, 40), out);
    REQUIRE(r.count == 2);
    CHECK_THAT(out[0].point.x, WithinAbs(-std::sqrt(100 * 100 - 99.9 * 99.9), 1e-12));
    CHECK_THAT(out[1].point.x, WithinAbs(std::sqrt(100 * 100 - 99.9 * 99.9), 1e-12));
  }
  SECTION("touching ends and no intersection") {
    IntersectionResult r = lx.intersect_ISO(ClothoidCurve(2, 0, 1, 0, 0, 1), out);
    REQUIRE(r.count == 1);
    CHECK(out[0].s1 == 4);
    CHECK(out[0].s2 == 0);
    r = lx.intersect_ISO(ClothoidCurve(-2, 1, 0, 0, 0, 4), out);
    CHECK(r.ok());
    CHECK(r.count == 0);
    CHECK_FALSE(lx.collision_ISO(ClothoidCurve(-2, 1, 0, 0, 0, 4)));
    CHECK(lx.collision_ISO(circle));
  }
}

TEST_CASE("curves sharing a stretch", "[intersection]") {
  Buffer out;
  const ClothoidCurve half(1, 0, pi / 2, 1, 0, pi);  // upper half of the unit circle
  SECTION("same direction") {
    const IntersectionResult r = half.intersect_ISO(ClothoidCurve(0, 1, pi, 1, 0, pi), out);
    REQUIRE(r.count == 1);
    CHECK(out[0].overlap);
    CHECK_THAT(out[0].s1, WithinAbs(pi / 2, 1e-12));
    CHECK_THAT(out[0].s1_end, WithinAbs(pi, 1e-12));
    CHECK_THAT(out[0].s2, WithinAbs(0, 1e-12));
    CHECK_THAT(out[0].s2_end, WithinAbs(pi / 2, 1e-12));
  }
  SECTION("opposite directions") {
    const IntersectionResult r = half.intersect_ISO(ClothoidCurve(-1, 0, pi / 2, -1, 0, pi), out);
    REQUIRE(r.count == 1);
    CHECK(out[0].overlap);
    CHECK_THAT(out[0].s1, WithinAbs(0, 1e-12));
    CHECK_THAT(out[0].s1_end, WithinAbs(pi, 1e-12));
    CHECK_THAT(out[0].s2, WithinAbs(pi, 1e-12));
    CHECK_THAT(out[0].s2_end, WithinAbs(0, 1e-12));
  }
  SECTION("closer than the tolerance") {
    const ClothoidCurve line(-2, 0, 0, 0, 0, 4);
    REQUIRE(line.intersect_ISO(ClothoidCurve(-1, 1e-12, 0, 0, 0, 4), out).count == 1);
    CHECK(out[0].overlap);
    CHECK_THAT(out[0].s1, WithinAbs(1, 1e-12));
    CHECK_THAT(out[0].s1_end, WithinAbs(4, 1e-12));
    // the offset curves of an arc and of its offset
    const ClothoidCurve spiral(0, 0, 0, 0.1, 0.3, 4);
    REQUIRE(spiral.intersect_ISO(spiral, out, 0.2, 0.2).count == 1);
    CHECK(out[0].overlap);
    CHECK(spiral.intersect_ISO(spiral, out, 0.2, -0.2).count == 0);
  }
}

TEST_CASE("intersections agree with brute force", "[intersection]") {
  Uniform U;
  Buffer out;
  std::size_t crossings = 0;
  for (int k = 0; k < 150; ++k) {
    const ClothoidCurve a(U(), U(), 3 * U(), 2 * U(), 2 * U(), 3 + 2 * U());
    const ClothoidCurve b(U(), U(), 3 * U(), 2 * U(), 2 * U(), 3 + 2 * U());
    const double oa = k % 3 == 0 ? 0 : 0.3 * U();
    const double ob = k % 4 == 0 ? 0 : 0.3 * U();
    INFO("case " << k);
    const auto ref             = brute_force(a, oa, b, ob, 2000);
    const IntersectionResult r = a.intersect_ISO(b, out, oa, ob);
    REQUIRE(r.ok());
    CHECK(r.count == ref.size());
    for (const auto &[s, t] : ref) {
      CHECK(contains(std::span(out).first(r.count), s, t));
    }
    for (std::size_t i = 0; i < r.count; ++i) {
      CHECK(gap(a, oa, b, ob, out[i]) < 1e-12);
    }
    CHECK(std::is_sorted(out.begin(), out.begin() + static_cast<std::ptrdiff_t>(r.count), [](auto &x, auto &y) {
      return x.s1 < y.s1;
    }));
    CHECK(a.collision_ISO(b, oa, ob) == (r.count > 0));
    crossings += ref.size();
  }
  CHECK(crossings > 40);
}

TEST_CASE("intersections of spirals of many turns", "[intersection]") {
  Buffer out;
  // offsets of a spiral of 14 turns (kappa from 0.1 to 7.3), and a line through its center
  const ClothoidCurve spiral(0, 0, 0, 0.1, 0.3, 24);
  const ClothoidCurve line(-1, 1, 0.2, 0, 0, 3);
  for (double o : { 0.0, 0.05, -0.1 }) {
    INFO("offset " << o);
    const auto ref             = brute_force(spiral, o, line, 0, 20000);
    const IntersectionResult r = spiral.intersect_ISO(line, out, o, 0);
    REQUIRE(r.ok());
    CHECK(r.count == ref.size());
    for (const auto &[s, t] : ref) {
      CHECK(contains(std::span(out).first(r.count), s, t));
    }
  }
  // the offsets of the spiral on the two sides cross each other many times
  const auto ref             = brute_force(spiral, 0.2, spiral, -0.2, 20000);
  const IntersectionResult r = spiral.intersect_ISO(spiral, out, 0.2, -0.2);
  REQUIRE(r.ok());
  CHECK(r.count == ref.size());
  CHECK(r.count > 10);
}

TEST_CASE("the output buffer, the count and the SAE convention", "[intersection]") {
  const ClothoidCurve spiral(0, 0, 0, 0.1, 0.3, 24);
  const ClothoidCurve line(-1, 1, 0.2, 0, 0, 3);
  Buffer all;
  const IntersectionResult full = spiral.intersect_ISO(line, all);
  REQUIRE(full.count > 4);
  std::array<Intersection, 3> small;
  const IntersectionResult r = spiral.intersect_ISO(line, small);
  CHECK(r.status == Status::capacity_exceeded);
  CHECK(r.count >= full.count);
  CHECK(spiral.intersect_ISO(line, std::span<Intersection>{}).count >= full.count);
  // a buffer of count places is enough
  std::vector<Intersection> exact(r.count);
  const IntersectionResult again = spiral.intersect_ISO(line, exact);
  CHECK(again.ok());
  CHECK(again.count == full.count);
  // a stretch shared by two lists is found in pieces, joined at the end: count places are enough for them
  ClothoidList S;
  REQUIRE(S.build_G2(std::vector<double>{ 0, 1, 2, 3, 4, 5, 6 }, std::vector<double>{ 0, 1, 0.5, 2, 1, 0, 1 }, 0, 0) ==
          Status::ok);
  std::array<Intersection, 1> one;
  const IntersectionResult pieces = S.intersect_ISO(S, one, 0.1, 0.1);
  if (pieces.status == Status::capacity_exceeded) {
    std::vector<Intersection> room(pieces.count);
    const IntersectionResult joined = S.intersect_ISO(S, room, 0.1, 0.1);
    CHECK(joined.ok());
    CHECK(joined.count == 1);
  } else {
    CHECK(pieces.count == 1);
  }

  Buffer iso;
  Buffer sae;
  const IntersectionResult a = spiral.intersect_ISO(line, iso, 0.1, -0.05);
  const IntersectionResult b = spiral.intersect_SAE(line, sae, -0.1, 0.05);
  REQUIRE(a.count == b.count);
  for (std::size_t i = 0; i < a.count; ++i) {
    CHECK(iso[i].s1 == sae[i].s1);
    CHECK(iso[i].s2 == sae[i].s2);
  }
  CHECK(spiral.collision_SAE(line, -0.1, 0.05));
}

TEST_CASE("intersections match the original library", "[intersection]") {
  // the original finds a subset of the intersections, some of them more than once (see README.md, Fixed)
  Buffer out;
  std::size_t found = 0;
  for (const reference::IntersectRow &row : reference::curve_intersections) {
    const ClothoidCurve a      = curve(row.a);
    const ClothoidCurve b      = curve(row.b);
    const IntersectionResult r = a.intersect_ISO(b, out, row.oa, row.ob);
    REQUIRE(r.ok());
    for (int i = 0; i < row.n; ++i) {
      CHECK(contains(std::span(out).first(r.count), row.s1[i], row.s2[i]));
      ++found;
    }
    for (std::size_t i = 0; i < r.count; ++i) {
      CHECK(gap(a, row.oa, b, row.ob, out[i]) < 1e-12);
    }
  }
  CHECK(found > 20);
  found = 0;
  for (const reference::ListIntersectRow &row : reference::list_intersections) {
    ClothoidList a;
    ClothoidList b;
    for (int i = 0; i < row.na; ++i) {
      REQUIRE(a.push_back(curve(row.a[i])) == Status::ok);
    }
    for (int i = 0; i < row.nb; ++i) {
      REQUIRE(b.push_back(curve(row.b[i])) == Status::ok);
    }
    const IntersectionResult r = a.intersect_ISO(b, out, row.oa, row.ob);
    REQUIRE(r.ok());
    for (int i = 0; i < row.n; ++i) {
      CHECK(contains(std::span(out).first(r.count), row.s1[i], row.s2[i]));
      ++found;
    }
    for (std::size_t i = 0; i < r.count; ++i) {
      CHECK(gap(a, row.oa, b, row.ob, out[i]) < 1e-12);
      CHECK(out[i].segment1 == a.find_segment(out[i].s1));
      CHECK(out[i].segment2 == b.find_segment(out[i].s2));
    }
  }
  CHECK(found > 10);
}

TEST_CASE("intersections of lists", "[intersection]") {
  Buffer out;
  ClothoidList S;
  REQUIRE(S.build_G2(std::vector<double>{ 0, 1, 2, 3, 4 }, std::vector<double>{ 0, 1, 0.5, 2, 1 }, 0.3, -0.2) ==
          Status::ok);

  SECTION("a crossing at the joints of both lists is found once") {
    const double d = std::sqrt(2.0);
    ClothoidList A;
    ClothoidList B;
    A.push_back(ClothoidCurve(-1, -1, pi / 4, 0, 0, d));
    A.push_back(ClothoidCurve(0, 0, pi / 4, 0, 0, d));
    B.push_back(ClothoidCurve(-1, 1, -pi / 4, 0, 0, d));
    B.push_back(ClothoidCurve(0, 0, -pi / 4, 0, 0, d));
    const IntersectionResult r = A.intersect_ISO(B, out);
    REQUIRE(r.count == 1);
    CHECK_THAT(out[0].s1, WithinAbs(d, 1e-14));
    CHECK_THAT(out[0].s2, WithinAbs(d, 1e-14));
  }
  SECTION("a list and itself share one stretch across the joints") {
    IntersectionResult r = S.intersect_ISO(S, out);
    REQUIRE(r.count == 1);
    CHECK(out[0].overlap);
    CHECK_THAT(out[0].s1, WithinAbs(0, 1e-12));
    CHECK_THAT(out[0].s1_end, WithinAbs(S.length(), 1e-12));
    ClothoidList R = S;
    R.reverse();
    r = S.intersect_ISO(R, out);
    REQUIRE(r.count == 1);
    CHECK_THAT(out[0].s2, WithinAbs(S.length(), 1e-12));
    CHECK_THAT(out[0].s2_end, WithinAbs(0, 1e-12));
    // offset curves on the two sides do not meet
    CHECK(S.intersect_ISO(S, out, 0.1, -0.1).count == 0);
  }
  SECTION("a closed list") {
    ClothoidList C;
    REQUIRE(C.build_G2_cyclic(std::vector<double>{ 0, 2, 4, 4, 2, 0, 0 },
                              std::vector<double>{ 0, -1, 0, 3, 4, 3, 0 }) == Status::ok);
    // a line through the closing point: it is found once, at s = 0
    const IntersectionResult r = C.intersect_ISO(ClothoidCurve(-1, 0, 0, 0, 0, 6), out);
    REQUIRE(r.count == 2);
    CHECK(out[0].s1 == 0);
    CHECK_THAT(out[1].point.x, WithinAbs(4, 1e-12));
    CHECK_FALSE(C.collision_ISO(C, 0, 0.3));
  }
  SECTION("with and without the spatial index, against an arc") {
    Uniform U;
    for (int k = 0; k < 30; ++k) {
      std::vector<double> x1, y1, x2, y2;
      for (int i = 0; i < 6 + k % 5; ++i) {
        x1.push_back(i + 0.4 * U());
        y1.push_back(2 * U());
      }
      for (int i = 0; i < 4 + k % 4; ++i) {
        y2.push_back(1.3 * i - 3 + 0.4 * U());
        x2.push_back(3 + 2 * U());
      }
      ClothoidList A;
      ClothoidList B;
      if (A.build_G2(x1, y1, U(), U()) != Status::ok || B.build_G2(x2, y2, U(), U()) != Status::ok) {
        continue;
      }
      const double oa = 0.2 * U();
      const double ob = k % 2 == 0 ? 0 : 0.2 * U();
      INFO("case " << k);
      const IntersectionResult r = A.intersect_ISO(B, out, oa, ob);
      REQUIRE(r.ok());
      const auto ref = brute_force(A, oa, B, ob, 4000);
      CHECK(r.count == ref.size());
      for (const auto &[s, t] : ref) {
        CHECK(contains(std::span(out).first(r.count), s, t));
      }
      // the scan of a list without index finds the same
      std::vector<ClothoidCurve> segments(B.num_segments());
      std::vector<double> abscissae(B.num_segments() + 1);
      clothoids::FixedClothoidList F(segments, abscissae);
      REQUIRE(F.assign(B) == Status::ok);
      Buffer scan;
      const IntersectionResult rs = A.intersect_ISO(F, scan, oa, ob);
      REQUIRE(rs.count == r.count);
      for (std::size_t i = 0; i < r.count; ++i) {
        CHECK(scan[i].s1 == out[i].s1);
        CHECK(scan[i].s2 == out[i].s2);
      }
      // an arc is a list of one segment
      ClothoidList one;
      one.push_back(B.segment(1));
      Buffer arc;
      const IntersectionResult ra = A.intersect_ISO(B.segment(1), arc, oa, ob);
      const IntersectionResult rl = A.intersect_ISO(one, scan, oa, ob);
      REQUIRE(ra.count == rl.count);
      for (std::size_t i = 0; i < ra.count; ++i) {
        CHECK(arc[i].s1 == scan[i].s1);
        CHECK(arc[i].s2 == scan[i].s2);
        CHECK(arc[i].segment2 == 0);
      }
      CHECK(A.collision_ISO(B, oa, ob) == (r.count > 0));
      CHECK(A.collision_SAE(B.segment(1), -oa, -ob) == (ra.count > 0));
    }
  }
  SECTION("a collision hint changes where the search starts, not the result") {
    // a path rotated a little at a time about a point that moves along it: the crossing moves from one pair of
    // segments to the next
    std::vector<double> x, y;
    for (int i = 0; i < 31; ++i) {
      x.push_back(0.4 * i);
      y.push_back(std::sin(0.4 * i));
    }
    ClothoidList L;
    REQUIRE(L.build_G2(x, y, 0.0, 0.0) == Status::ok);
    clothoids::CollisionHint hint;
    clothoids::CollisionHint arc_hint;
    std::size_t moves = 0;
    for (int k = 0; k < 40; ++k) {
      ClothoidList M = L;
      M.rotate(0.2 + 0.01 * k, 4 + 0.1 * k, 0);
      INFO("step " << k);
      const double o                        = k % 3 == 0 ? 0 : 0.1;
      const clothoids::CollisionHint before = hint;
      const bool hit                        = L.collision_ISO(M, hint, o, o);
      CHECK(hit == L.collision_ISO(M, o, o));
      CHECK(hit == L.collision_SAE(M, hint, -o, -o));
      REQUIRE(hit);
      // the hint names a pair of segments that meet
      REQUIRE(hint.segment1 < L.num_segments());
      REQUIRE(hint.segment2 < M.num_segments());
      CHECK(L.segment(hint.segment1).collision_ISO(M.segment(hint.segment2), o, o));
      moves += before.segment1 != hint.segment1 || before.segment2 != hint.segment2 ? 1 : 0;
      // with an arc: segment2 is 0
      const ClothoidCurve &arc = M.segment(hint.segment2);
      CHECK(L.collision_ISO(arc, arc_hint, o, o));
      CHECK(arc_hint.segment2 == 0);
    }
    CHECK(moves > 2);   // the crossing moved
    CHECK(moves < 20);  // and the hint was mostly right
    // no collision: the hint stays as it was
    ClothoidList far = L;
    far.translate(0, 10);
    const clothoids::CollisionHint before = hint;
    CHECK_FALSE(L.collision_ISO(far, hint));
    CHECK(hint.segment1 == before.segment1);
    CHECK(hint.segment2 == before.segment2);
    // a hint past the end of the lists is ignored
    clothoids::CollisionHint stale{ 1000, 1000 };
    ClothoidList M = L;
    M.rotate(0.3, 6, 0);
    CHECK(L.collision_ISO(M, stale));
    CHECK(stale.segment1 < L.num_segments());
  }
}
