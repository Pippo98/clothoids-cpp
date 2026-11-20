#include <algorithm>
#include <array>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <cstddef>
#include <random>
#include <vector>

#include "clothoids/clothoid_curve.hpp"
#include "clothoids/clothoid_list.hpp"
#include "data/reference_data.hpp"
#include "test_helpers.hpp"

using Catch::Matchers::WithinAbs;
using clothoids::BoundingBox;
using clothoids::ClosestPoint;
using clothoids::ClothoidCurve;
using clothoids::ClothoidList;
using clothoids::FixedClothoidList;
using clothoids::Status;
using clothoids::Vec2;

namespace {

  double distance(Vec2 a, Vec2 b) {
    return std::hypot(a.x - b.x, a.y - b.y);
  }

  // Distance of q from the offset curve by sampling, refined by a ternary search around the best sample.
  double brute_force(const ClothoidCurve &c, double qx, double qy, double offset) {
    const double turns  = c.theta_total_variation() / (2 * clothoids::pi);
    const auto nsamples = static_cast<int>(std::max(2000.0, 200 * turns));
    const double h      = c.length() / nsamples;
    auto dist           = [&](double s) {
      return distance(c.eval_ISO(s, offset), { qx, qy });
    };
    int best = 0;
    for (int i = 1; i <= nsamples; ++i) {
      if (dist(i * h) < dist(best * h)) {
        best = i;
      }
    }
    double a = std::max(0.0, (best - 1) * h);
    double b = std::min(c.length(), (best + 1) * h);
    for (int it = 0; it < 100; ++it) {
      const double m1 = a + (b - a) / 3;
      const double m2 = b - (b - a) / 3;
      if (dist(m1) < dist(m2)) {
        b = m2;
      } else {
        a = m1;
      }
    }
    return std::min(dist(best * h), dist((a + b) / 2));
  }

  // The fields of a closest point are consistent with each other and with the curve.
  template <class Curve>
  void check_consistency(const Curve &c, const ClosestPoint &r, double qx, double qy, double offset) {
    CHECK(r.ok());
    // at a breakpoint eval_ISO() takes the next segment: the joints of the lists are continuous up to 1e-10
    const Vec2 p = c.eval_ISO(r.s, offset);
    CHECK(distance(p, r.point) < 1e-10 * (1 + std::abs(r.s)));
    CHECK_THAT(r.distance, WithinAbs(distance(r.point, { qx, qy }), 1e-14));
    if (r.orthogonal) {
      // q is on the normal: the offset curve through q passes there
      CHECK(distance(c.eval_ISO(r.s, offset + r.t), { qx, qy }) < 1e-8 * (1 + r.distance));
      CHECK_THAT(std::abs(r.t), WithinAbs(r.distance, 1e-8 * (1 + r.distance)));
    }
  }

  std::vector<ClothoidCurve> random_curves(std::size_t n, unsigned seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> u(-1, 1);
    std::vector<ClothoidCurve> curves;
    for (std::size_t i = 0; i < n; ++i) {
      const double dk = i % 5 == 0 ? 0 : 0.5 * u(rng);
      curves.emplace_back(u(rng), u(rng), 3 * u(rng), 2 * u(rng), dk, 0.1 + 10 * std::abs(u(rng)));
    }
    return curves;
  }

  // Random G1 list through a random walk.
  ClothoidList random_list(std::mt19937 &rng, std::size_t npts) {
    std::uniform_real_distribution<double> u(-1, 1);
    std::vector<double> x{ 0 };
    std::vector<double> y{ 0 };
    double angle = 0;
    for (std::size_t i = 1; i < npts; ++i) {
      angle += 1.2 * u(rng);
      const double step = 0.5 + std::abs(u(rng));
      x.push_back(x.back() + step * std::cos(angle));
      y.push_back(y.back() + step * std::sin(angle));
    }
    ClothoidList L;
    REQUIRE(L.build_G1(x, y) == Status::ok);
    return L;
  }

  ClothoidList make_list(const reference::ListClosestRow &row) {
    ClothoidList L;
    for (int i = 0; i < row.nseg; ++i) {
      REQUIRE(L.push_back(test::make_curve(row.segments[i])) == Status::ok);
    }
    if (row.closed != 0) {
      L.make_closed();
    }
    return L;
  }

}  // namespace

TEST_CASE("curve closest point matches the original library", "[closest]") {
  for (const auto &row : reference::curve_closest) {
    const ClothoidCurve c  = test::make_curve(row.curve);
    const ClosestPoint r   = c.closest_point_ISO(row.qx, row.qy);
    const double tolerance = 1e-10 * (1 + row.distance);
    INFO("curve k0 " << row.curve.kappa0 << " dk " << row.curve.dkappa << " q " << row.qx << ", " << row.qy);
    check_consistency(c, r, row.qx, row.qy, 0);
    CHECK_THAT(r.distance, WithinAbs(row.distance, tolerance));
    CHECK_THAT(r.s, WithinAbs(row.s, 1e-8 * (1 + row.s)));
    CHECK_THAT(r.point.x, WithinAbs(row.x, 1e-8));
    CHECK_THAT(r.point.y, WithinAbs(row.y, 1e-8));
    CHECK_THAT(r.t, WithinAbs(row.t, 1e-8));
  }
}

TEST_CASE("list closest point matches the original library", "[closest]") {
  for (const auto &row : reference::list_closest) {
    const ClothoidList L = make_list(row);
    INFO("segments " << row.nseg << " range " << row.first << ".." << row.last << " q " << row.qx << ", " << row.qy);
    const ClosestPoint r = row.first < 0 ? L.closest_point_ISO(row.qx, row.qy)
                                         : L.closest_point_in_range_ISO(row.qx,
                                                                        row.qy,
                                                                        static_cast<std::size_t>(row.first),
                                                                        static_cast<std::size_t>(row.last));
    check_consistency(L, r, row.qx, row.qy, 0);
    // the original refines the whole list with a less accurate iteration
    CHECK_THAT(r.distance, WithinAbs(row.distance, 1e-9 * (1 + row.distance)));
    CHECK(r.distance <= row.distance + 1e-12);
    const auto segment = static_cast<std::size_t>(row.segment);
    if (r.segment == segment) {
      CHECK(distance(r.point, { row.x, row.y }) < 1e-6);
    } else {
      // a tie: the original found an equally close point on another segment
      CHECK_THAT(L.segment(segment).closest_point_ISO(row.qx, row.qy).distance, WithinAbs(r.distance, 1e-9));
    }
  }
}

TEST_CASE("curve closest point against brute force", "[closest]") {
  std::mt19937 rng(11);
  std::uniform_real_distribution<double> u(-1, 1);
  for (const ClothoidCurve &c : random_curves(150, 3)) {
    for (const double offset : { 0.0, 0.4 * u(rng) }) {
      const double qx      = 6 * u(rng);
      const double qy      = 6 * u(rng);
      const ClosestPoint r = c.closest_point_ISO(qx, qy, offset);
      INFO("k0 " << c.kappa_begin() << " dk " << c.dkappa() << " L " << c.length() << " offset " << offset);
      check_consistency(c, r, qx, qy, offset);
      CHECK(r.distance <= brute_force(c, qx, qy, offset) + 1e-12);
    }
  }
}

TEST_CASE("closest point on spirals with many turns", "[closest]") {
  // large curvature on long arcs: the quasi circular and the standard clothoid branches of the algorithm, and offset
  // curves with cusps
  const ClothoidCurve spirals[] = {
    { 0, 0, 0.3, 0.1, 3, 30 },
    { 1, -1, -2, -4, 2.5, 20 },
    { 0, 0, 0, 0, -1.5, 25 },
    { 0.5, 0.5, 1, 3, -0.4, 15 },  // inflection point inside
  };
  std::mt19937 rng(5);
  std::uniform_real_distribution<double> u(-1, 1);
  for (const ClothoidCurve &c : spirals) {
    const Vec2 end = c.end_point();
    for (int k = 0; k < 6; ++k) {
      const double offset  = k % 2 == 0 ? 0 : 0.6 * u(rng);
      const Vec2 near      = c.eval(c.length() * std::abs(u(rng)));
      const double qx      = (k < 2 ? end.x : near.x) + 0.2 * u(rng);
      const double qy      = (k < 2 ? end.y : near.y) + 0.2 * u(rng);
      const ClosestPoint r = c.closest_point_ISO(qx, qy, offset);
      INFO("turns " << c.theta_total_variation() / (2 * clothoids::pi) << " offset " << offset);
      check_consistency(c, r, qx, qy, offset);
      CHECK(r.distance <= brute_force(c, qx, qy, offset) + 1e-12);
    }
  }
}

TEST_CASE("offset closest point on arcs with thousands of turns", "[closest]") {
  std::mt19937 rng(17);
  std::uniform_real_distribution<double> u(-1, 1);
  SECTION("spiral, the inner offsets with a cusp") {
    const ClothoidCurve c(0, 0, 0.5, 0, 2, 80);  // 1019 turns
    for (const double offset : { 0.3, -0.3, 0.02 }) {
      for (int k = 0; k < 4; ++k) {
        const Vec2 near      = c.eval(c.length() * std::abs(u(rng)) / (k + 1));
        const double qx      = near.x + 0.05 * u(rng);
        const double qy      = near.y + 0.05 * u(rng);
        const ClosestPoint r = c.closest_point_ISO(qx, qy, offset);
        INFO("offset " << offset << " q " << qx << " " << qy);
        check_consistency(c, r, qx, qy, offset);
        CHECK(r.distance <= brute_force(c, qx, qy, offset) + 1e-12);
      }
    }
  }
  SECTION("circle: the point is on the first turn") {
    const ClothoidCurve c(0, 0, 0, 2, 0, 1e4);  // center (0, 0.5), 3183 turns
    for (const double offset : { 0.2, -0.3, 0.8 }) {
      for (int k = 0; k < 4; ++k) {
        const double qx      = 2 * u(rng);
        const double qy      = 2 * u(rng);
        const ClosestPoint r = c.closest_point_ISO(qx, qy, offset);
        INFO("offset " << offset << " q " << qx << " " << qy);
        CHECK(r.ok());
        CHECK(r.s <= clothoids::pi);
        CHECK_THAT(r.distance, WithinAbs(std::abs(std::hypot(qx, qy - 0.5) - std::abs(0.5 - offset)), 1e-12));
      }
    }
  }
}

TEST_CASE("closest point conventions", "[closest]") {
  const ClothoidCurve c(0, 0, 0, 0.1, 0.02, 10);

  SECTION("t is the signed distance from the offset curve") {
    // the original library returned t = 0.409... here (see README.md, Fixed)
    const ClosestPoint r0 = c.closest_point_ISO(4, 3);
    const ClosestPoint r  = c.closest_point_ISO(4, 3, 0.5);
    CHECK(r.orthogonal);
    CHECK_THAT(r.s, WithinAbs(r0.s, 1e-12));  // an offset curve has the normals of the arc
    CHECK_THAT(r.t, WithinAbs(r0.t - 0.5, 1e-12));
    CHECK_THAT(r.t, WithinAbs(0.909164801834, 1e-11));
    CHECK_THAT(r.distance, WithinAbs(r.t, 1e-14));
  }
  SECTION("SAE is ISO with the offset and t negated") {
    for (const double offset : { 0.0, 0.3, -0.7 }) {
      const ClosestPoint iso = c.closest_point_ISO(2, -1, -offset);
      const ClosestPoint sae = c.closest_point_SAE(2, -1, offset);
      CHECK(sae.s == iso.s);
      CHECK(sae.t == -iso.t);
      CHECK(sae.distance == iso.distance);
      CHECK(sae.point == iso.point);
      CHECK(distance(c.eval_SAE(sae.s, offset + sae.t), { 2, -1 }) < 1e-10);
      CHECK(c.eval_SAE(1.3, offset) == c.eval_ISO(1.3, -offset));
      CHECK(c.eval_SAE_D(1.3, offset) == c.eval_ISO_D(1.3, -offset));
      CHECK(c.eval_SAE_DD(1.3, offset) == c.eval_ISO_DD(1.3, -offset));
      CHECK(c.eval_SAE_DDD(1.3, offset) == c.eval_ISO_DDD(1.3, -offset));
    }
  }
  SECTION("closest point at an end") {
    const ClosestPoint before = c.closest_point_ISO(-2, 1);    // behind the start
    CHECK(before.s == 0);
    CHECK_FALSE(before.orthogonal);
    const ClosestPoint on_normal = c.closest_point_ISO(0, 1);  // on the normal at the start
    CHECK(on_normal.s == 0);
    CHECK(on_normal.orthogonal);
    CHECK_THAT(on_normal.t, WithinAbs(1, 1e-15));
    const ClosestPoint on_curve = c.closest_point_ISO(c.X(3), c.Y(3));
    CHECK_THAT(on_curve.s, WithinAbs(3, 1e-10));
    CHECK(on_curve.distance < 1e-12);
    CHECK(on_curve.orthogonal);
  }
  SECTION("closest point at a cusp of the offset curve") {
    // the offset curve at 0.5 stops where kappa = 2 (s = 1.5) and turns back: beyond its tip the tip is the closest
    // point, with q off its normal
    const ClothoidCurve arc(0, 0, 0.3, 0.5, 1, 2);
    const Vec2 tip       = arc.eval_ISO(1.5, 0.5);
    const Vec2 T         = arc.tangent(1.5);
    const Vec2 N         = arc.normal(1.5);
    const ClosestPoint r = arc.closest_point_ISO(tip.x + 0.3 * T.x + 0.1 * N.x, tip.y + 0.3 * T.y + 0.1 * N.y, 0.5);
    CHECK(r.ok());
    CHECK_THAT(r.s, WithinAbs(1.5, 1e-14));
    CHECK_THAT(r.distance, WithinAbs(std::hypot(0.3, 0.1), 1e-14));
    CHECK_FALSE(r.orthogonal);
    CHECK_THAT(r.t, WithinAbs(0.1, 1e-14));  // only the normal part of q - point

    // an offset much larger than the radius of curvature at the start: the curvature at the cusp has a large rounding
    // error, which a fixed threshold on 1 - offset kappa did not cover
    const ClothoidCurve wide(0, 0, 0, 1, -1, 1);
    const double offset = 1e7;
    const double s_cusp = (1 / offset - 1) / -1.0;  // where kappa = 1 / offset
    const Vec2 wide_tip = wide.eval_ISO(s_cusp, offset);
    const Vec2 wide_T   = wide.tangent(s_cusp);
    const Vec2 wide_N   = wide.normal(s_cusp);
    int at_cusp         = 0;
    for (int i = 0; i < 32; ++i) {
      const double a       = 2 * clothoids::pi * i / 32;
      const double qx      = wide_tip.x + 1e5 * (std::cos(a) * wide_T.x + std::sin(a) * wide_N.x);
      const double qy      = wide_tip.y + 1e5 * (std::cos(a) * wide_T.y + std::sin(a) * wide_N.y);
      const ClosestPoint p = wide.closest_point_ISO(qx, qy, offset);
      INFO("angle " << a);
      check_consistency(wide, p, qx, qy, offset);
      at_cusp += p.s == s_cusp ? 1 : 0;
    }
    CHECK(at_cusp > 8);
  }
  SECTION("degenerate arcs") {
    const ClosestPoint point = ClothoidCurve(1, 2, 0.5, 0, 0, 0).closest_point_ISO(4, 6);
    CHECK(point.s == 0);
    CHECK(point.distance == 5);
    const ClothoidCurve segment(0, 0, 0, 0, 0, 4);
    const ClosestPoint r = segment.closest_point_ISO(1.5, -2, 0.5);
    CHECK_THAT(r.s, WithinAbs(1.5, 1e-14));
    CHECK_THAT(r.t, WithinAbs(-2.5, 1e-14));
    // offset curve of a circle shrunk to its center
    const ClothoidCurve circle(0, 0, 0, 0.5, 0, 6);
    const ClosestPoint center = circle.closest_point_ISO(1, 1, 2);
    CHECK_THAT(center.distance, WithinAbs(std::hypot(1, 1), 1e-12));
  }
}

TEST_CASE("bounding boxes", "[closest]") {
  CHECK(BoundingBox{}.empty());
  CHECK(BoundingBox{}.distance(0, 0) == std::numeric_limits<double>::infinity());
  const BoundingBox unit{ 0, 0, 1, 1 };
  CHECK_FALSE(unit.empty());
  CHECK(unit.distance(0.5, 0.5) == 0);
  CHECK(unit.distance(4, 5) == 5);
  CHECK(unit.distance(0.5, -2) == 2);

  for (const ClothoidCurve &c : random_curves(60, 9)) {
    const BoundingBox b = c.bounding_box();
    BoundingBox sampled;
    for (int i = 0; i <= 4000; ++i) {
      const Vec2 p  = c.eval(c.length() * i / 4000.0);
      sampled.x_min = std::min(sampled.x_min, p.x);
      sampled.y_min = std::min(sampled.y_min, p.y);
      sampled.x_max = std::max(sampled.x_max, p.x);
      sampled.y_max = std::max(sampled.y_max, p.y);
    }
    // the box holds every point, and is tight: sampling misses at most h^2 kappa / 8 of an extremum
    CHECK(b.x_min <= sampled.x_min + 1e-14);
    CHECK(b.y_min <= sampled.y_min + 1e-14);
    CHECK(b.x_max >= sampled.x_max - 1e-14);
    CHECK(b.y_max >= sampled.y_max - 1e-14);
    CHECK(sampled.x_min - b.x_min < 1e-5);
    CHECK(sampled.y_min - b.y_min < 1e-5);
    CHECK(b.x_max - sampled.x_max < 1e-5);
    CHECK(b.y_max - sampled.y_max < 1e-5);
  }
}

TEST_CASE("list closest point: spatial index and scan agree", "[closest]") {
  std::mt19937 rng(21);
  std::uniform_real_distribution<double> u(-1, 1);
  for (const std::size_t npts : { 2U, 3U, 9U, 33U, 70U }) {
    const ClothoidList L = random_list(rng, npts);
    REQUIRE(L.has_index());
    std::vector<ClothoidCurve> segments(L.num_segments());
    std::vector<double> abscissae(L.num_segments() + 1);
    FixedClothoidList scan(segments, abscissae);
    REQUIRE(scan.assign(L) == Status::ok);
    REQUIRE_FALSE(scan.has_index());
    CHECK(L.bounding_box() == scan.bounding_box());
    const BoundingBox box = L.bounding_box();
    for (int k = 0; k < 40; ++k) {
      const double qx      = box.x_min - 2 + (box.x_max - box.x_min + 4) * (u(rng) + 1) / 2;
      const double qy      = box.y_min - 2 + (box.y_max - box.y_min + 4) * (u(rng) + 1) / 2;
      const double offset  = k % 3 == 0 ? 0.3 * u(rng) : 0;
      const ClosestPoint a = L.closest_point_ISO(qx, qy, offset);
      const ClosestPoint b = scan.closest_point_ISO(qx, qy, offset);
      check_consistency(L, a, qx, qy, offset);
      CHECK(a.distance == b.distance);
      double brute = std::numeric_limits<double>::infinity();
      for (const ClothoidCurve &c : L.segments()) {
        brute = std::min(brute, brute_force(c, qx, qy, offset));
      }
      CHECK(a.distance <= brute + 1e-12);
      CHECK(L.abscissae()[a.segment] <= a.s);
      CHECK(a.s <= L.abscissae()[a.segment + 1] + 1e-12);
    }
  }
}

TEST_CASE("the spatial index follows the changes of the list", "[closest]") {
  std::mt19937 rng(8);
  ClothoidList L = random_list(rng, 20);

  // The tree must give the result of a scan of the segments after every change of the list.
  auto check = [&](const clothoids::ClothoidListBase &list) {
    REQUIRE(list.has_index());
    std::vector<ClothoidCurve> segments(list.num_segments());
    std::vector<double> abscissae(list.num_segments() + 1);
    FixedClothoidList scan(segments, abscissae);
    REQUIRE(scan.assign(list) == Status::ok);
    BoundingBox box        = scan.bounding_box();
    const BoundingBox root = list.bounding_box();
    CHECK_THAT(root.x_min, WithinAbs(box.x_min, 1e-12));
    CHECK_THAT(root.y_min, WithinAbs(box.y_min, 1e-12));
    CHECK_THAT(root.x_max, WithinAbs(box.x_max, 1e-12));
    CHECK_THAT(root.y_max, WithinAbs(box.y_max, 1e-12));
    for (int i = 0; i <= 6; ++i) {
      for (int j = 0; j <= 6; ++j) {
        const double qx = box.x_min - 1 + (box.x_max - box.x_min + 2) * i / 6;
        const double qy = box.y_min - 1 + (box.y_max - box.y_min + 2) * j / 6;
        CHECK_THAT(list.closest_point_ISO(qx, qy).distance, WithinAbs(scan.closest_point_ISO(qx, qy).distance, 1e-12));
      }
    }
  };

  check(L);
  L.translate(3, -2);
  check(L);
  L.rotate(0.7, 1, 1);
  check(L);
  L.scale(1.8);
  check(L);
  L.reverse();
  check(L);
  REQUIRE(L.push_back(0.3, -0.1, 2) == Status::ok);  // grows the storage
  check(L);
  const ClothoidList copy = L;
  check(copy);
  ClothoidList moved = std::move(L);
  check(moved);
  ClothoidList assigned;
  REQUIRE(assigned.assign(moved) == Status::ok);
  check(assigned);
  REQUIRE(assigned.build_G1(reference::hexa_x, reference::hexa_y) == Status::ok);  // smaller, same storage
  check(assigned);
  assigned.clear();
  CHECK(assigned.bounding_box().empty());
  REQUIRE(assigned.push_back(ClothoidCurve(0, 0, 0, 1, 0, 1)) == Status::ok);
  check(assigned);

  // fixed storage with an index
  clothoids::ClothoidListBuffer<24> buffer;
  FixedClothoidList fixed(buffer.segments, buffer.abscissae, buffer.index);
  std::array<double, clothoids::list_workspace_size_v<6>> workspace{};
  REQUIRE(fixed.build_G2_cyclic(reference::hexa_x, reference::hexa_y, workspace) == Status::ok);
  check(fixed);
  fixed.translate(-1, 4);
  check(fixed);
}

TEST_CASE("closest point in a range of segments", "[closest]") {
  ClothoidList L;
  REQUIRE(L.build_G2_cyclic(reference::shape27_x, reference::shape27_y) == Status::ok);
  const std::size_t n = L.num_segments();
  std::mt19937 rng(4);
  std::uniform_real_distribution<double> u(-3, 3);
  for (int k = 0; k < 40; ++k) {
    const double qx         = u(rng);
    const double qy         = u(rng);
    const std::size_t first = static_cast<std::size_t>(k) % n;
    const std::size_t last  = (first + 5 + static_cast<std::size_t>(k) % 7) % n;  // wraps around for some k
    const ClosestPoint r    = L.closest_point_in_range_ISO(qx, qy, first, last);
    const bool wraps        = first > last;
    const bool in_range = wraps ? (r.segment >= first || r.segment <= last) : (r.segment >= first && r.segment <= last);
    double best         = std::numeric_limits<double>::infinity();
    for (std::size_t i = first;; i = (i + 1) % n) {
      best = std::min(best, L.segment(i).closest_point_ISO(qx, qy).distance);
      if (i == last) {
        break;
      }
    }
    CHECK(in_range);
    CHECK(r.distance == best);
    CHECK(r.distance >= L.closest_point_ISO(qx, qy).distance);
    const ClosestPoint sae = L.closest_point_in_range_SAE(qx, qy, first, last, 0.2);
    const ClosestPoint iso = L.closest_point_in_range_ISO(qx, qy, first, last, -0.2);
    CHECK(sae.distance == iso.distance);
    CHECK(sae.t == -iso.t);
  }
}

TEST_CASE("closest point in a range of abscissae", "[closest]") {
  SECTION("the range is respected (the original returned s = 5.8 here)") {
    ClothoidList L;
    REQUIRE(L.push_back(ClothoidCurve(0, 0, 0, 0, 0, 2)) == Status::ok);
    for (int i = 0; i < 4; ++i) {
      REQUIRE(L.push_back(0, 0, 2) == Status::ok);
    }
    const ClosestPoint r = L.closest_point_in_s_range_ISO(5.8, 1, 1, 5);
    CHECK(r.s == 5);
    CHECK(r.segment == 2);
    CHECK_FALSE(r.orthogonal);
    // inside one segment; the original left the segment unset
    const ClosestPoint one = L.closest_point_in_s_range_ISO(2.7, 1, 2.2, 3.1);
    CHECK_THAT(one.s, WithinAbs(2.7, 1e-14));
    CHECK(one.segment == 1);
    CHECK(one.orthogonal);
    // clipped to [0, length]
    CHECK(L.closest_point_in_s_range_ISO(-3, 1, -10, 20).s == 0);
    CHECK(L.closest_point_in_s_range_ISO(13, 1, -10, 20).s == 10);
  }
  SECTION("random ranges against a dense search") {
    std::mt19937 rng(17);
    std::uniform_real_distribution<double> u(0, 1);
    ClothoidList open;
    REQUIRE(open.build_G2(reference::spiral_x, reference::spiral_y, 1.0, 4.0) == Status::ok);
    ClothoidList closed;
    REQUIRE(closed.build_G2_cyclic(reference::shape27_x, reference::shape27_y) == Status::ok);
    for (const ClothoidList *L : { &open, &closed }) {
      const double len      = L->length();
      const BoundingBox box = L->bounding_box();
      for (int k = 0; k < 30; ++k) {
        const double s_begin = len * u(rng);
        const double s_end   = L->is_closed() ? s_begin + len * u(rng) : s_begin + (len - s_begin) * u(rng);
        const double qx      = box.x_min + (box.x_max - box.x_min) * u(rng);
        const double qy      = box.y_min + (box.y_max - box.y_min) * u(rng);
        const double offset  = k % 2 == 0 ? 0 : 0.2;
        const ClosestPoint r = L->closest_point_in_s_range_ISO(qx, qy, s_begin, s_end, offset);
        check_consistency(*L, r, qx, qy, offset);
        // the abscissa is in the range, forward from s_begin modulo the length on a closed list
        double ahead = L->is_closed() ? std::fmod(r.s - s_begin + 2 * len, len) : r.s - s_begin;
        if (ahead > len - 1e-9) {
          ahead -= len;  // at s_begin, up to rounding
        }
        CHECK(ahead >= -1e-12);
        CHECK(ahead <= s_end - s_begin + 1e-12);
        // dense search on the range
        double best = std::numeric_limits<double>::infinity();
        for (int i = 0; i <= 20000; ++i) {
          const double s = s_begin + (s_end - s_begin) * i / 20000.0;
          best           = std::min(best, distance(L->eval_ISO(s, offset), { qx, qy }));
        }
        CHECK(r.distance <= best + 1e-12);
        CHECK(r.distance >= best - 1e-4);
      }
    }
  }
  SECTION("a closed list wraps the range") {
    ClothoidList L;
    REQUIRE(L.build_G2_cyclic(reference::circle9_x, reference::circle9_y) == Status::ok);
    const double len = L.length();
    // (2.5, 0.1) is closest to s = 0 of the circle; the range [0.9 len, 1.1 len] holds it
    const ClosestPoint r = L.closest_point_in_s_range_ISO(2.5, 0.1, 0.9 * len, 1.1 * len);
    CHECK(r.ok());
    CHECK(r.s < 0.1 * len);
    CHECK_THAT(r.distance, WithinAbs(L.closest_point_ISO(2.5, 0.1).distance, 1e-12));
    // the range [0.1 len, 0.9 len] does not
    CHECK(L.closest_point_in_s_range_ISO(2.5, 0.1, 0.1 * len, 0.9 * len).distance > r.distance + 0.1);
    // the whole list
    CHECK(L.closest_point_in_s_range_ISO(2.5, 0.1, 3, 3 + len).distance == L.closest_point_ISO(2.5, 0.1).distance);
    const ClosestPoint sae = L.closest_point_in_s_range_SAE(2.5, 0.1, 0.9 * len, 1.1 * len, 0.4);
    const ClosestPoint iso = L.closest_point_in_s_range_ISO(2.5, 0.1, 0.9 * len, 1.1 * len, -0.4);
    CHECK(sae.s == iso.s);
    CHECK(sae.t == -iso.t);
  }
}

TEST_CASE("list closest point with SAE", "[closest]") {
  ClothoidList L;
  REQUIRE(L.build_G2_cyclic(reference::hexa_x, reference::hexa_y) == Status::ok);
  for (const double offset : { 0.0, 0.25, -0.5 }) {
    const ClosestPoint iso = L.closest_point_ISO(1, 1, -offset);
    const ClosestPoint sae = L.closest_point_SAE(1, 1, offset);
    CHECK(sae.s == iso.s);
    CHECK(sae.segment == iso.segment);
    CHECK(sae.t == -iso.t);
    CHECK(distance(L.eval_SAE(sae.s, offset + sae.t), { 1, 1 }) < 1e-9);
    CHECK(L.eval_SAE(2.1, offset) == L.eval_ISO(2.1, -offset));
    CHECK(L.eval_SAE_D(2.1, offset) == L.eval_ISO_D(2.1, -offset));
    CHECK(L.eval_SAE_DD(2.1, offset) == L.eval_ISO_DD(2.1, -offset));
    CHECK(L.eval_SAE_DDD(2.1, offset) == L.eval_ISO_DDD(2.1, -offset));
  }
}

TEST_CASE("spatial index sizes", "[closest]") {
  CHECK(clothoids::list_index_size(0) == 0);
  CHECK(clothoids::list_index_size(1) == 2);
  CHECK(clothoids::list_index_size(5) == 16);
  CHECK(clothoids::list_index_size(8) == 16);
  CHECK(clothoids::list_index_size(9) == clothoids::list_index_size_v<9>);
  static_assert(clothoids::list_index_size_v<0> == 0);
  static_assert(clothoids::list_index_size_v<1000> == 2048);

  std::array<ClothoidCurve, 5> segments;
  std::array<double, 6> abscissae;
  std::array<BoundingBox, 16> index;
  CHECK(FixedClothoidList(segments, abscissae, index).has_index());
  CHECK_FALSE(FixedClothoidList(segments, abscissae).has_index());
  CHECK_FALSE(ClothoidList().has_index());  // no storage yet
}
