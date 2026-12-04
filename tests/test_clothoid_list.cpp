#include <algorithm>
#include <array>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <span>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#include "clothoids/clothoid_list.hpp"
#include "data/reference_data.hpp"
#include "test_helpers.hpp"

using Catch::Matchers::WithinAbs;
using clothoids::ClothoidCurve;
using clothoids::ClothoidList;
using clothoids::Status;
using clothoids::Vec2;

namespace {

  void check_continuity(const ClothoidList &L, bool g2, double tol) {
    for (std::size_t i = 0; i + 1 < L.num_segments(); ++i) {
      const clothoids::CurveState e = L.segment(i).state_end();
      const clothoids::CurveState b = L.segment(i + 1).state_begin();
      CHECK_THAT(e.x, WithinAbs(b.x, tol));
      CHECK_THAT(e.y, WithinAbs(b.y, tol));
      // adjust_angles makes the angles continuous, not only modulo 2 pi
      CHECK_THAT(e.theta, WithinAbs(b.theta, tol));
      if (g2) {
        CHECK_THAT(e.kappa, WithinAbs(b.kappa, tol));
      }
    }
  }

  const double px[] = { 0, 1, 2, 3, 4 };
  const double py[] = { 0, 1, 0.5, 2, 1 };

}  // namespace

TEST_CASE("list builders match the original library", "[list]") {
  for (const auto &row : reference::lists) {
    const std::size_t n = static_cast<std::size_t>(row.npts);
    const std::span<const double> x(row.x, n);
    const std::span<const double> y(row.y, n);
    const std::string_view kind(row.kind);
    INFO("dataset " << row.dataset << " kind " << kind);
    REQUIRE(row.ok == 1);
    ClothoidList L;
    Status st = Status::invalid_input;
    if (kind == "G1") {
      st = L.build_G1(x, y);
    } else if (kind == "G2K") {
      st = L.build_G2(x, y, { row.theta0, row.kappa0 }, { row.theta1, row.kappa1 });
    } else if (kind == "G2C") {
      st = L.build_G2_cyclic(x, y);
    }
    REQUIRE(st == Status::ok);
    REQUIRE(L.num_segments() == static_cast<std::size_t>(row.nseg));
    for (std::size_t i = 0; i < L.num_segments(); ++i) {
      INFO("segment " << i);
      CHECK(test::curve_distance(L.segment(i), row.segments[i]) < 1e-8);
    }
    check_continuity(L, kind != "G1", 1e-8);
    CHECK(L.is_closed() == (kind == "G2C"));
    CHECK_THAT(L.x_begin(), WithinAbs(x[0], 1e-15));
    CHECK_THAT(L.x_end(), WithinAbs(x[n - 1], 1e-9));
    CHECK_THAT(L.y_end(), WithinAbs(y[n - 1], 1e-9));
    if (kind == "G2K") {
      CHECK(test::angle_distance(L.theta_begin(), row.theta0) < 1e-12);
      CHECK_THAT(L.kappa_begin(), WithinAbs(row.kappa0, 1e-12));
      CHECK(test::angle_distance(L.theta_end(), row.theta1) < 1e-8);
      CHECK_THAT(L.kappa_end(), WithinAbs(row.kappa1, 1e-8));
    }
  }
}

TEST_CASE("list G2 builders", "[list]") {
  SECTION("assigned end angles") {
    ClothoidList L;
    REQUIRE(L.build_G2(px, py, 0.3, -0.2) == Status::ok);
    REQUIRE(L.num_segments() == 4);
    check_continuity(L, true, 1e-9);
    CHECK(L.theta_begin() == 0.3);
    CHECK(test::angle_distance(L.theta_end(), -0.2) < 1e-10);
  }
  SECTION("assigned end curvatures with two points") {
    const double x[] = { 0, 3 };
    const double y[] = { 0, 1 };
    ClothoidList L;
    REQUIRE(L.build_G2(x, y, { 0.2, 0.1 }, { -0.3, -0.4 }) == Status::ok);
    REQUIRE(L.num_segments() == 3);
    check_continuity(L, true, 1e-9);
    CHECK_THAT(L.kappa_begin(), WithinAbs(0.1, 1e-12));
    CHECK_THAT(L.kappa_end(), WithinAbs(-0.4, 1e-9));
  }
  SECTION("optimal targets") {
    for (auto t : { clothoids::SplineTarget::min_length,
                    clothoids::SplineTarget::min_kappa2,
                    clothoids::SplineTarget::min_jerk2 }) {
      ClothoidList L;
      REQUIRE(L.build_G2_optimal(px, py, t) == Status::ok);
      check_continuity(L, true, 1e-9);
    }
  }
  SECTION("cyclic needs a closed polygon") {
    ClothoidList L;
    CHECK(L.build_G2_cyclic(px, py) == Status::invalid_input);
    CHECK(L.empty());
  }
}

TEST_CASE("segment search", "[list]") {
  ClothoidList L;
  REQUIRE(L.build_G2(px, py, 0.3, -0.2) == Status::ok);
  const std::span<const double> s = L.abscissae();
  REQUIRE(s.size() == L.num_segments() + 1);
  CHECK(s.front() == 0);
  CHECK_THAT(s.back(), WithinAbs(L.length(), 1e-15));

  std::size_t hint = 0;
  for (int k = -10; k <= 1010; ++k) {
    const double ss                    = L.length() * k / 1000.0;
    const clothoids::SegmentLocation l = L.locate(ss);
    const clothoids::SegmentLocation h = L.locate(ss, hint);
    CHECK(l.index == h.index);
    CHECK(l.s == h.s);
    hint = h.index;
    if (ss < 0) {
      CHECK(l.index == 0);
    } else if (ss >= L.length()) {
      CHECK(l.index == L.num_segments() - 1);
    } else {
      CHECK(s[l.index] <= ss);
      CHECK(ss < s[l.index + 1]);
    }
    CHECK_THAT(l.s, WithinAbs(ss - s[l.index], 1e-15));
  }
  // a wrong hint is harmless
  CHECK(L.locate(0.9 * L.length(), 0).index == L.find_segment(0.9 * L.length()));
}

TEST_CASE("evaluation of a list", "[list]") {
  ClothoidList L;
  REQUIRE(L.build_G2(px, py, 0.3, -0.2) == Status::ok);
  for (std::size_t i = 0; i < L.num_segments(); ++i) {
    // breakpoints are continuous up to the curvature
    const double sb = L.abscissae()[i];
    const Vec2 p    = L.eval(sb);
    const Vec2 q    = L.segment(i).begin_point();
    CHECK_THAT(p.x, WithinAbs(q.x, 1e-12));
    CHECK_THAT(p.y, WithinAbs(q.y, 1e-12));
    const double eps = 1e-9;
    CHECK_THAT(L.kappa(sb - eps), WithinAbs(L.kappa(sb + eps), 1e-7));
    CHECK_THAT(L.theta(sb - eps), WithinAbs(L.theta(sb + eps), 1e-7));
  }
  const clothoids::CurveState st = L.state(1.7);
  CHECK(st.x == L.X(1.7));
  CHECK(st.y == L.Y(1.7));
  CHECK(st.theta == L.theta(1.7));
  CHECK(st.kappa == L.kappa(1.7));
  // the points are interpolated
  for (std::size_t i = 0; i < 5; ++i) {
    const Vec2 p = L.eval(L.abscissae()[i]);
    CHECK_THAT(p.x, WithinAbs(px[i], 1e-9));
    CHECK_THAT(p.y, WithinAbs(py[i], 1e-9));
  }
  const Vec2 o = L.eval(2.0, 0.5);
  const Vec2 c = L.eval(2.0);
  const Vec2 n = L.normal(2.0);
  CHECK_THAT(o.x, WithinAbs(c.x + 0.5 * n.x, 1e-14));
  CHECK_THAT(o.y, WithinAbs(c.y + 0.5 * n.y, 1e-14));
}

TEST_CASE("closed lists wrap the abscissa", "[list]") {
  ClothoidList L;
  REQUIRE(L.build_G2_cyclic(reference::hexa_x, reference::hexa_y) == Status::ok);
  REQUIRE(L.is_closed());
  const double len = L.length();
  for (double s : { 0.3, 2.0, 7.5 }) {
    const Vec2 a = L.eval(s);
    const Vec2 b = L.eval(s + len);
    const Vec2 c = L.eval(s - 2 * len);
    CHECK_THAT(a.x, WithinAbs(b.x, 1e-12));
    CHECK_THAT(a.y, WithinAbs(b.y, 1e-12));
    CHECK_THAT(a.x, WithinAbs(c.x, 1e-12));
    CHECK_THAT(L.kappa(s), WithinAbs(L.kappa(s + len), 1e-12));
  }
  // periodic up to the curvature
  CHECK_THAT(L.kappa_begin(), WithinAbs(L.kappa_end(), 1e-9));
  CHECK(test::angle_distance(L.theta_begin(), L.theta_end()) < 1e-9);
  L.make_open();
  CHECK_FALSE(L.is_closed());
}

TEST_CASE("building a list by hand", "[list]") {
  ClothoidList L;
  CHECK(L.empty());
  CHECK(L.length() == 0);
  REQUIRE(L.push_back(ClothoidCurve({ 0, 0, 0, 0 }, 0, 1)) == Status::ok);
  REQUIRE(L.push_back(0.5, 0.2, 2.0) == Status::ok);  // continues from the end
  REQUIRE(L.push_back_G1({ 5, 3, 0.4 }) == Status::ok);
  REQUIRE(L.num_segments() == 3);
  check_continuity(L, false, 1e-12);
  CHECK_THAT(L.segment(1).kappa_begin(), WithinAbs(0.5, 0));
  CHECK_THAT(L.x_end(), WithinAbs(5, 1e-10));
  CHECK_THAT(L.y_end(), WithinAbs(3, 1e-10));
  CHECK(L.push_back_G1({ L.x_end(), L.y_end(), 0 }) == Status::invalid_input);

  const auto g2 = clothoids::build_G2_3clothoids({ 5, 3, 0.4, 0 }, { 8, 3, 0, 0 });
  REQUIRE(g2.ok());
  REQUIRE(L.push_back(g2) == Status::ok);
  CHECK(L.num_segments() == 6);
  CHECK_THAT(L.length(), WithinAbs(3.0 + L.segment(2).length() + g2.length(), 1e-12));
  L.clear();
  CHECK(L.empty());
}

TEST_CASE("list transformations", "[list]") {
  ClothoidList L;
  REQUIRE(L.build_G2(px, py, 0.3, -0.2) == Status::ok);
  const double len = L.length();
  SECTION("reverse") {
    ClothoidList R = L;
    R.reverse();
    CHECK_THAT(R.length(), WithinAbs(len, 1e-12));
    for (double s : { 0.0, 1.3, 3.7, len }) {
      const Vec2 a = R.eval(s);
      const Vec2 b = L.eval(len - s);
      CHECK_THAT(a.x, WithinAbs(b.x, 1e-10));
      CHECK_THAT(a.y, WithinAbs(b.y, 1e-10));
    }
    CHECK_THAT(R.kappa_begin(), WithinAbs(-L.kappa_end(), 1e-12));
    check_continuity(R, true, 1e-9);
  }
  SECTION("scale") {
    ClothoidList S = L;
    S.scale(2);
    CHECK_THAT(S.length(), WithinAbs(2 * len, 1e-12));
    const Vec2 a = S.eval(2 * 1.5);
    const Vec2 b = L.eval(1.5);
    CHECK_THAT(a.x, WithinAbs(2 * b.x, 1e-10));  // the first point is the origin
    CHECK_THAT(a.y, WithinAbs(2 * b.y, 1e-10));
  }
  SECTION("translate and rotate") {
    ClothoidList T = L;
    T.translate(1, -1);
    T.rotate(clothoids::half_pi, 0, 0);
    const Vec2 a = T.eval(2.2);
    const Vec2 b = L.eval(2.2);
    CHECK_THAT(a.x, WithinAbs(-(b.y - 1), 1e-12));
    CHECK_THAT(a.y, WithinAbs(b.x + 1, 1e-12));
  }
}

TEST_CASE("fixed capacity list", "[list]") {
  clothoids::ClothoidListBuffer<3> buffer;
  clothoids::FixedClothoidList L(buffer.segments, buffer.abscissae);
  std::vector<double> ws(clothoids::list_workspace_size(5));
  CHECK(L.capacity() == 3);
  CHECK(L.build_G1(px, py) == Status::capacity_exceeded);
  CHECK(L.build_G2(px, py, 0, 0, ws) == Status::capacity_exceeded);
  CHECK(L.build_G2(std::span(px, 4), std::span(py, 4), 0, 0, ws) == Status::ok);
  CHECK(L.num_segments() == 3);
  CHECK(L.segments().data() == buffer.segments.data());  // no copy
  CHECK(L.push_back(ClothoidCurve({ 0, 0, 0, 0 }, 0, 1)) == Status::capacity_exceeded);
  CHECK(L.num_segments() == 3);
  const auto g2 = clothoids::build_G2_3clothoids({ 5, 3, 0.4, 0 }, { 8, 3, 0, 0 });
  REQUIRE(g2.ok());
  L.clear();
  REQUIRE(L.push_back(ClothoidCurve({ 0, 0, 0, 0 }, 0, 1)) == Status::ok);
  CHECK(L.push_back(g2) == Status::capacity_exceeded);  // all or nothing
  CHECK(L.num_segments() == 1);
  std::vector<double> small(clothoids::list_workspace_size(4) - 1);
  CHECK(L.build_G2(std::span(px, 4), std::span(py, 4), 0, 0, small) == Status::capacity_exceeded);

  // the capacity is limited by the shorter of the two arrays
  std::array<ClothoidCurve, 10> segs;
  std::array<double, 4> abscissae;
  CHECK(clothoids::FixedClothoidList(segs, abscissae).capacity() == 3);
  CHECK(clothoids::FixedClothoidList(segs, std::span<double>()).capacity() == 0);
}

TEST_CASE("copies between lists", "[list]") {
  ClothoidList L;
  REQUIRE(L.build_G2(px, py, 0.3, -0.2) == Status::ok);

  clothoids::ClothoidListBuffer<8> buffer;
  clothoids::FixedClothoidList F(buffer.segments, buffer.abscissae);
  REQUIRE(F.assign(L) == Status::ok);
  CHECK(F.num_segments() == L.num_segments());
  CHECK(F.length() == L.length());
  CHECK(F.eval(1.2) == L.eval(1.2));
  clothoids::ClothoidListBuffer<2> tiny;
  clothoids::FixedClothoidList T(tiny.segments, tiny.abscissae);
  CHECK(T.assign(L) == Status::capacity_exceeded);

  ClothoidList C(L);  // copy
  CHECK(C.segments().data() != L.segments().data());
  CHECK(C.eval(2.0) == L.eval(2.0));
  L.make_closed();
  ClothoidList D;
  D = L;                               // copy assignment keeps the closure flag
  CHECK(D.is_closed());
  ClothoidList E;
  REQUIRE(E.assign(L) == Status::ok);  // the same copy, with a Status
  CHECK(E.is_closed());
  CHECK(E.eval(2.0) == L.eval(2.0));
  ClothoidList M(std::move(D));        // move
  CHECK(M.is_closed());
  CHECK(M.num_segments() == L.num_segments());
  CHECK(D.empty());
  ClothoidList N;
  N = std::move(M);
  CHECK(N.eval(3.0) == L.eval(3.0));
  CHECK(M.empty());
  REQUIRE(M.assign(F) == Status::ok);  // a moved-from list is reusable
  CHECK(M.num_segments() == F.num_segments());
}

TEST_CASE("lists report errors without exceptions", "[list]") {
  static_assert(ok(Status::ok) && !ok(Status::invalid_input) && !ok(Status::out_of_memory));
  // a copy cannot return a Status: it is the only operation that throws (std::bad_alloc), assign() does not
  STATIC_CHECK(std::is_copy_constructible_v<ClothoidList>);
  STATIC_CHECK(std::is_copy_assignable_v<ClothoidList>);
  STATIC_CHECK_FALSE(std::is_nothrow_copy_constructible_v<ClothoidList>);
  STATIC_CHECK_FALSE(std::is_nothrow_copy_assignable_v<ClothoidList>);
  STATIC_CHECK(std::is_nothrow_move_constructible_v<ClothoidList>);
  STATIC_CHECK(std::is_nothrow_move_assignable_v<ClothoidList>);
  STATIC_CHECK(std::is_nothrow_destructible_v<ClothoidList>);

  ClothoidList L;
  const std::span<const double> x(px);
  const std::span<const double> y(py);
  std::vector<double> storage(clothoids::list_workspace_size(x.size()));
  const std::span<double> ws(storage);  // the conversion from a vector is not noexcept
  STATIC_CHECK(noexcept(L.assign(L)));
  STATIC_CHECK(noexcept(L.reserve(1)));
  STATIC_CHECK(noexcept(L.push_back(ClothoidCurve())));
  STATIC_CHECK(noexcept(L.push_back_G1({ 0, 0, 0 })));
  STATIC_CHECK(noexcept(L.build_G1(x, y)));
  STATIC_CHECK(noexcept(L.build_G2(x, y, 0, 0)));
  STATIC_CHECK(noexcept(L.build_G2(x, y, 0, 0, ws)));
  STATIC_CHECK(noexcept(L.build_G2(x, y, { 0, 0 }, { 0, 0 })));
  STATIC_CHECK(noexcept(L.build_G2_cyclic(x, y)));
  STATIC_CHECK(noexcept(L.build_G2_optimal(x, y, clothoids::SplineTarget::min_jerk2)));
}

TEST_CASE("workspace sizes at compile and run time agree", "[list]") {
  CHECK(clothoids::spline_workspace_size_v<0> == clothoids::spline_workspace_size(0));
  CHECK(clothoids::spline_workspace_size_v<2> == clothoids::spline_workspace_size(2));
  CHECK(clothoids::spline_workspace_size_v<7> == clothoids::spline_workspace_size(7));
  CHECK(clothoids::spline_workspace_size_v<1000> == clothoids::spline_workspace_size(1000));
  CHECK(clothoids::list_workspace_size_v<1> == clothoids::list_workspace_size(1));
  CHECK(clothoids::list_workspace_size_v<33> == clothoids::list_workspace_size(33));
}

namespace {

  // The point of a list, or of a part of it, at an abscissa.
  void check_same_point(const clothoids::ClothoidListBase &a, double sa, const ClothoidList &b, double sb, double tol) {
    const Vec2 p = a.eval(sa);
    const Vec2 q = b.eval(sb);
    CHECK_THAT(p.x, WithinAbs(q.x, tol));
    CHECK_THAT(p.y, WithinAbs(q.y, tol));
  }

  // The part [s_begin, s_begin + len] of L, in the abscissae of L, follows the part P from its start.
  void check_part(const clothoids::ClothoidListBase &P, const ClothoidList &L, double s_begin, double len) {
    REQUIRE(!P.empty());
    CHECK_FALSE(P.is_closed());
    CHECK_THAT(P.length(), WithinAbs(len, 1e-12 * std::max(1.0, len)));
    for (int k = 0; k <= 40; ++k) {
      const double s = len * k / 40.0;
      check_same_point(P, s, L, s_begin + s, 1e-10);
      CHECK(test::angle_distance(P.theta(s), L.theta(s_begin + s)) < 1e-10);
    }
    // the spatial index follows the segments
    clothoids::BoundingBox box;
    for (const ClothoidCurve &c : P.segments()) {
      const clothoids::BoundingBox b = c.bounding_box();
      box                            = { std::min(box.x_min, b.x_min),
                                         std::min(box.y_min, b.y_min),
                                         std::max(box.x_max, b.x_max),
                                         std::max(box.y_max, b.y_max) };
    }
    CHECK(P.bounding_box() == box);
  }

}  // namespace

TEST_CASE("trims match the original library", "[list][trim]") {
  for (const auto &row : reference::list_trims) {
    ClothoidList L;
    for (int i = 0; i < row.nseg; ++i) {
      REQUIRE(L.push_back(test::make_curve(row.list[i])) == Status::ok);
    }
    INFO("trim of " << row.nseg << " segments from " << row.s_begin << " to " << row.s_end);
    ClothoidList P;
    REQUIRE(L.trim(row.s_begin, row.s_end, P) == Status::ok);
    REQUIRE(P.num_segments() == static_cast<std::size_t>(row.count));
    for (std::size_t i = 0; i < P.num_segments(); ++i) {
      INFO("segment " << i);
      CHECK(test::curve_distance(P.segment(i), row.segments[i]) < 1e-12);
    }
    REQUIRE(L.trim(row.s_begin, row.s_end) == Status::ok);  // in place, the same segments
    REQUIRE(L.num_segments() == P.num_segments());
    for (std::size_t i = 0; i < P.num_segments(); ++i) {
      CHECK(L.segment(i) == P.segment(i));
    }
  }
}

TEST_CASE("trim of an open list", "[list][trim]") {
  ClothoidList L;
  REQUIRE(L.build_G2(px, py, 0.3, -0.2) == Status::ok);
  const double len                = L.length();
  const std::span<const double> s = L.abscissae();
  SECTION("inside the list") {
    ClothoidList P;
    REQUIRE(L.trim(1.3, 3.7, P) == Status::ok);
    check_part(P, L, 1.3, 2.4);
    check_continuity(P, true, 1e-9);
    // the closest points of the part are those of the range of the list
    for (const auto &[qx, qy] : { std::pair{ 1.0, 2.0 }, std::pair{ 3.0, -1.0 }, std::pair{ 0.0, 0.0 } }) {
      const clothoids::ClosestPoint a = P.closest_point(qx, qy, 0.2);
      const clothoids::ClosestPoint b = L.closest_point_in_s_range(qx, qy, 1.3, 3.7, 0.2);
      CHECK_THAT(a.distance, WithinAbs(b.distance, 1e-10));
      CHECK_THAT(a.s + 1.3, WithinAbs(b.s, 1e-8));
    }
  }
  SECTION("at the breakpoints the segments are kept as they are") {
    ClothoidList P;
    REQUIRE(L.trim(s[1], s[3], P) == Status::ok);
    REQUIRE(P.num_segments() == 2);
    CHECK(P.segment(0) == L.segment(1));
    CHECK(P.segment(1) == L.segment(2));
  }
  SECTION("the range is clipped") {
    ClothoidList P;
    REQUIRE(L.trim(-1, 100, P) == Status::ok);
    REQUIRE(P.num_segments() == L.num_segments());
    for (std::size_t i = 0; i < P.num_segments(); ++i) {
      CHECK(P.segment(i) == L.segment(i));
    }
  }
  SECTION("an empty range is one segment of length 0") {
    for (const double a : { 0.0, s[2], 2.2, len }) {
      ClothoidList P;
      REQUIRE(L.trim(a, a, P) == Status::ok);
      REQUIRE(P.num_segments() == 1);
      CHECK(P.length() == 0);
      check_same_point(P, 0, L, a, 1e-12);
    }
  }
  SECTION("invalid ranges") {
    ClothoidList P;
    REQUIRE(P.push_back(ClothoidCurve({ 0, 0, 0, 0 }, 0, 1)) == Status::ok);
    CHECK(L.trim(3, 2, P) == Status::invalid_input);
    CHECK(L.trim(std::nan(""), 2, P) == Status::invalid_input);
    CHECK(P.num_segments() == 1);  // unchanged
    CHECK(ClothoidList().trim(0, 1) == Status::invalid_input);
  }
  SECTION("into a fixed capacity list") {
    clothoids::ClothoidListBuffer<2> buffer;
    clothoids::FixedClothoidList F(buffer.segments, buffer.abscissae, buffer.index);
    CHECK(L.trim(0.5, len - 0.5, F) == Status::capacity_exceeded);
    CHECK(F.empty());
    REQUIRE(L.trim(s[1] + 0.1, s[2] + 0.1, F) == Status::ok);
    CHECK(F.num_segments() == 2);
    ClothoidList P;
    REQUIRE(L.trim(s[1] + 0.1, s[2] + 0.1, P) == Status::ok);
    CHECK(F.segment(1) == P.segment(1));
    CHECK(F.bounding_box() == P.bounding_box());
  }
  SECTION("in place") {
    ClothoidList P = L;
    REQUIRE(P.trim(1.3, 3.7) == Status::ok);
    check_part(P, L, 1.3, 2.4);
    ClothoidList Q;
    REQUIRE(L.trim(1.3, 3.7, Q) == Status::ok);
    REQUIRE(P.num_segments() == Q.num_segments());
    for (std::size_t i = 0; i < P.num_segments(); ++i) {
      CHECK(P.segment(i) == Q.segment(i));
    }
    ClothoidList R = L;
    REQUIRE(R.trim(1.3, 3.7, R) == Status::ok);  // the output can be the list
    CHECK(R.num_segments() == P.num_segments());
  }
}

TEST_CASE("trim of a closed list", "[list][trim]") {
  ClothoidList L;
  REQUIRE(L.build_G2_cyclic(reference::hexa_x, reference::hexa_y) == Status::ok);
  const double len    = L.length();
  const std::size_t n = L.num_segments();
  auto both           = [&](double a, double b, double expected_length) {
    INFO("trim from " << a << " to " << b);
    ClothoidList P;
    REQUIRE(L.trim(a, b, P) == Status::ok);
    check_part(P, L, a, expected_length);
    check_continuity(P, true, 1e-9);  // also across the closing point
    ClothoidList Q = L;
    REQUIRE(Q.trim(a, b) == Status::ok);
    REQUIRE(Q.num_segments() == P.num_segments());
    for (std::size_t i = 0; i < P.num_segments(); ++i) {
      CHECK(Q.segment(i) == P.segment(i));
    }
    return P.num_segments();
  };
  both(1.0, 2.5, 1.5);
  both(len - 1, len + 2, 3);                  // across the closing point
  both(len - 1, 2, 3);                        // s_begin > s_end goes forward
  both(-1, 2, 3);
  CHECK(both(2.5, 2.5 + len, len) == n + 1);  // the whole loop, cut in the middle of a segment
  CHECK(both(0, len, len) == n);
  CHECK(both(L.abscissae()[2], L.abscissae()[2] + 5 * len, len) == n);

  SECTION("a fixed list cannot hold one more segment in place") {
    clothoids::ClothoidListBuffer<16> buffer;
    clothoids::FixedClothoidList F(std::span(buffer.segments).first(n), buffer.abscissae);
    REQUIRE(F.assign(L) == Status::ok);
    CHECK(F.trim(2.5, 2.5 + len) == Status::capacity_exceeded);
    CHECK(F.is_closed());  // unchanged
    CHECK(F.num_segments() == n);
    CHECK(F.trim(len - 1, len + 2) == Status::ok);
  }
}

TEST_CASE("appending lists and G1 segments", "[list]") {
  ClothoidList A;
  REQUIRE(A.build_G2(px, py, 0.3, -0.2) == Status::ok);
  ClothoidList B;
  REQUIRE(B.push_back_G1({ A.x_end(), A.y_end(), A.theta_end() }, { 7, 0, 0 }) == Status::ok);  // on an empty list
  REQUIRE(B.push_back_G1({ 9, 2, 1 }) == Status::ok);
  CHECK(B.push_back_G1({ 0, 0, 0 }, { 0, 0, 0 }) == Status::invalid_input);

  ClothoidList C = A;
  REQUIRE(C.push_back(B) == Status::ok);
  REQUIRE(C.num_segments() == A.num_segments() + B.num_segments());
  CHECK(C.segment(A.num_segments()) == B.segment(0));
  CHECK_THAT(C.length(), WithinAbs(A.length() + B.length(), 1e-12));
  check_continuity(C, false, 1e-9);
  REQUIRE(C.push_back(C) == Status::ok);  // itself
  CHECK(C.num_segments() == 2 * (A.num_segments() + B.num_segments()));
  CHECK(C.segment(A.num_segments() + B.num_segments()) == A.segment(0));

  clothoids::ClothoidListBuffer<5> buffer;
  clothoids::FixedClothoidList F(buffer.segments, buffer.abscissae, buffer.index);
  REQUIRE(F.push_back(A) == Status::ok);
  CHECK(F.push_back(B) == Status::capacity_exceeded);  // all or nothing
  CHECK(F.num_segments() == A.num_segments());

  ClothoidList T = A;
  T.change_origin(-3, 5);
  CHECK(T.x_begin() == -3);
  CHECK(T.y_begin() == 5);
  const Vec2 p = T.eval(2.0);
  const Vec2 q = A.eval(2.0);
  CHECK_THAT(p.x, WithinAbs(q.x - A.x_begin() - 3, 1e-12));
  CHECK_THAT(p.y, WithinAbs(q.y - A.y_begin() + 5, 1e-12));
}

TEST_CASE("lists of piecewise linear curvature match the original library", "[list]") {
  for (const auto &row : reference::curvature_lists) {
    const std::size_t n = static_cast<std::size_t>(row.npts);
    INFO(n << " breakpoints");
    ClothoidList L;
    REQUIRE(L.build_from_curvature({ row.x0, row.y0, row.theta0 }, std::span(row.s, n), std::span(row.kappa, n)) ==
            Status::ok);
    REQUIRE(L.num_segments() == static_cast<std::size_t>(row.nseg));
    for (std::size_t i = 0; i < L.num_segments(); ++i) {
      INFO("segment " << i);
      CHECK(test::curve_distance(L.segment(i), row.segments[i]) < 1e-12);
    }
    check_continuity(L, true, 1e-12);
    for (std::size_t k = 0; k < n; ++k) {
      CHECK_THAT(L.kappa(row.s[k] - row.s[0]), WithinAbs(row.kappa[k], 1e-12));
    }
  }
}

TEST_CASE("building a list from the data at its breakpoints", "[list]") {
  const double s[]     = { 1, 2.5, 3, 5 };
  const double kappa[] = { 0.2, -0.4, 0.1, 0.3 };
  ClothoidList L;
  REQUIRE(L.build_from_curvature({ 1, 2, 0.5 }, s, kappa) == Status::ok);
  REQUIRE(L.num_segments() == 3);
  CHECK(L.length() == 4);
  CHECK(L.x_begin() == 1);
  CHECK(L.theta_begin() == 0.5);
  // the angle is the integral of the curvature: trapezoids
  CHECK_THAT(L.theta_end(),
             WithinAbs(0.5 + (0.2 - 0.4) * 1.5 / 2 + (-0.4 + 0.1) * 0.5 / 2 + (0.1 + 0.3) * 2 / 2, 1e-14));
  const double bad_s[] = { 1, 2.5, 2.5, 5 };
  CHECK(L.build_from_curvature({ 0, 0, 0 }, bad_s, kappa) == Status::invalid_input);
  CHECK(L.build_from_curvature({ 0, 0, 0 }, std::span(s, 1), std::span(kappa, 1)) == Status::invalid_input);
  CHECK(L.build_from_curvature({ 0, 0, 0 }, s, std::span(kappa, 3)) == Status::invalid_input);
  CHECK(L.num_segments() == 3);  // unchanged

  // the states at the breakpoints of a list give the list back
  ClothoidList G;
  REQUIRE(G.build_G2(px, py, 0.3, -0.2) == Status::ok);
  const std::size_t n = G.num_segments() + 1;
  std::vector<double> x(n), y(n), th(n), k(n);
  for (std::size_t i = 0; i < n; ++i) {
    const clothoids::CurveState st = i + 1 < n ? G.segment(i).state_begin() : G.state_end();
    x[i]                           = st.x;
    y[i]                           = st.y;
    th[i]                          = st.theta;
    k[i]                           = st.kappa;
  }
  ClothoidList R;
  REQUIRE(R.build_from_nodes(x, y, G.abscissae(), th, k) == Status::ok);
  REQUIRE(R.num_segments() == G.num_segments());
  for (std::size_t i = 0; i < R.num_segments(); ++i) {
    const ClothoidCurve &a = R.segment(i);
    const ClothoidCurve &b = G.segment(i);
    CHECK(a.begin_point() == b.begin_point());
    CHECK(a.theta_begin() == b.theta_begin());
    CHECK(a.kappa_begin() == b.kappa_begin());
    CHECK_THAT(a.dkappa(), WithinAbs(b.dkappa(), 1e-12));
    CHECK_THAT(a.length(), WithinAbs(b.length(), 1e-14));
  }
  CHECK_THAT(R.x_end(), WithinAbs(G.x_end(), 1e-10));
  x.pop_back();
  CHECK(R.build_from_nodes(x, y, G.abscissae(), th, k) == Status::invalid_input);
}

TEST_CASE("jumps at the joints of a list", "[list]") {
  ClothoidList G;
  REQUIRE(G.build_G2(px, py, 0.3, -0.2) == Status::ok);
  for (std::size_t i = 0; i + 1 < G.num_segments(); ++i) {
    const clothoids::JointGap g = G.joint_gap(i);
    CHECK_THAT(g.x, WithinAbs(0, 1e-12));
    CHECK_THAT(g.y, WithinAbs(0, 1e-12));
    CHECK_THAT(g.theta, WithinAbs(0, 1e-12));
    CHECK_THAT(g.kappa, WithinAbs(0, 1e-10));
  }
  // after the last segment: from the end of the list to its start
  const clothoids::JointGap closure = G.joint_gap(G.num_segments() - 1);
  CHECK_THAT(closure.x, WithinAbs(px[0] - px[4], 1e-12));
  CHECK_THAT(closure.y, WithinAbs(py[0] - py[4], 1e-12));
  CHECK_THAT(closure.theta, WithinAbs(0.5, 1e-12));
  ClothoidList C;
  REQUIRE(C.build_G2_cyclic(reference::hexa_x, reference::hexa_y) == Status::ok);
  const clothoids::JointGap c = C.joint_gap(C.num_segments() - 1);
  CHECK_THAT(c.x, WithinAbs(0, 1e-12));
  CHECK_THAT(c.theta, WithinAbs(0, 1e-9));  // modulo 2 pi
  CHECK_THAT(c.kappa, WithinAbs(0, 1e-9));
  // a kink
  ClothoidList K;
  REQUIRE(K.push_back(ClothoidCurve({ 0, 0, 0, 0 }, 0, 1)) == Status::ok);
  REQUIRE(K.push_back(ClothoidCurve({ 1, 0.5, 3.5, 2 }, 0, 1)) == Status::ok);
  const clothoids::JointGap k = K.joint_gap(0);
  CHECK(k.x == 0);
  CHECK(k.y == 0.5);
  CHECK_THAT(k.theta, WithinAbs(3.5 - 2 * clothoids::pi, 1e-15));
  CHECK(k.kappa == 2);
  // the closing gap, and the largest jumps
  const clothoids::JointGap gc = G.closing_gap();
  CHECK(gc.x == closure.x);
  CHECK(gc.theta == closure.theta);
  const clothoids::JointGap gm = G.max_joint_gap();  // open: the closing joint does not count
  CHECK_THAT(gm.x, WithinAbs(0, 1e-12));
  CHECK_THAT(gm.theta, WithinAbs(0, 1e-12));
  CHECK_THAT(gm.kappa, WithinAbs(0, 1e-10));
  CHECK_THAT(C.max_joint_gap().kappa, WithinAbs(0, 1e-9));
  const clothoids::JointGap km = K.max_joint_gap();
  CHECK(km.x == 0);
  CHECK(km.y == 0.5);
  CHECK_THAT(km.theta, WithinAbs(2 * clothoids::pi - 3.5, 1e-15));
  CHECK(km.kappa == 2);
  K.make_closed();  // now the jump from the end of the second segment back to the origin counts too
  CHECK(K.max_joint_gap().x == std::abs(K.closing_gap().x));
  CHECK(ClothoidList().max_joint_gap().kappa == 0);
  // the abscissa wrapped as by the evaluation
  CHECK(G.wrap(-1) == -1);
  CHECK_THAT(C.wrap(-1), WithinAbs(C.length() - 1, 1e-12));
}

TEST_CASE("offset curves of a list", "[list][offset]") {
  ClothoidList L;
  REQUIRE(L.build_G2(px, py, 0.3, -0.2) == Status::ok);
  for (const double offs : { -0.4, 0.15, 0.5 }) {
    INFO("offset " << offs);
    double len = 0;
    for (const ClothoidCurve &c : L.segments()) {
      len += c.length(offs);
    }
    CHECK(L.length(offs) == len);
    CHECK(L.length_SAE(-offs) == len);
    const clothoids::CurveState st     = L.state(2.7, offs);
    const clothoids::SegmentLocation l = L.locate(2.7);
    CHECK(st == L.segment(l.index).state(l.s, offs));
    CHECK(L.state_SAE(2.7, -offs) == st);
    // the box holds the offset curve
    const clothoids::BoundingBox box = L.bounding_box(offs);
    for (int i = 0; i <= 2000; ++i) {
      const Vec2 p = L.eval(L.length() * i / 2000.0, offs);
      // up to the rounding of the local abscissa, s - abscissae()[i]
      CHECK((p.x >= box.x_min - 1e-14 && p.x <= box.x_max + 1e-14 && p.y >= box.y_min - 1e-14 &&
             p.y <= box.y_max + 1e-14));
    }
    CHECK(L.bounding_box_SAE(-offs) == box);
    // the samples hold the breakpoints and keep the bounds
    const clothoids::SampleResult r0 = L.sample(0.05, 0.1, {}, offs);
    REQUIRE(r0.status == Status::capacity_exceeded);
    std::vector<double> s(r0.count);
    REQUIRE(L.sample(0.05, 0.1, s, offs).ok());
    CHECK(s.front() == 0);
    CHECK(s.back() == L.length());
    for (const double b : L.abscissae()) {
      CHECK(std::find(s.begin(), s.end(), b) != s.end());
    }
    for (std::size_t i = 0; i + 1 < s.size(); ++i) {
      REQUIRE(s[i] < s[i + 1]);
      CHECK(std::abs(L.theta(s[i + 1] - 1e-12) - L.theta(s[i])) <= 0.05 + 1e-9);
    }
    std::vector<double> sae(s.size());
    REQUIRE(L.sample_SAE(0.05, 0.1, sae, -offs).ok());
    CHECK(sae == s);
    std::array<double, 3> few{};
    CHECK(L.sample(0.05, 0.1, few, offs).status == Status::capacity_exceeded);
    CHECK(std::equal(few.begin(), few.end(), s.begin()));
  }
  CHECK(L.length(0) == L.length());
  CHECK(L.bounding_box(0) == L.bounding_box());
  CHECK(L.sample(-1, 1, std::span<double>{}).status == Status::invalid_input);
  CHECK(L.sample(-1, 1).empty());
}

TEST_CASE("results of variable size in vectors", "[list]") {
  ClothoidList L;
  REQUIRE(L.build_G2(px, py, { 0.3, 0.1 }, { -0.2, 0 }) == Status::ok);
  const ClothoidCurve line({ px[0], 0.2, 0, 0 }, 0, 20);
  for (const double offs : { 0.0, 0.3 }) {
    std::array<clothoids::Intersection, 64> buf;
    const clothoids::IntersectionResult r = L.intersect(line, buf, offs, -offs);
    REQUIRE(r.ok());
    const std::vector<clothoids::Intersection> v = L.intersect(line, offs, -offs);
    REQUIRE(v.size() == r.count);
    for (std::size_t i = 0; i < v.size(); ++i) {
      CHECK(v[i].s1 == buf[i].s1);
      CHECK(v[i].s2 == buf[i].s2);
    }
    CHECK(L.intersect_SAE(line, -offs, offs).size() == r.count);
  }
  // more than the first guess of the vector: a list crossing itself many times
  ClothoidList W;
  std::vector<double> wx, wy;
  for (int i = 0; i <= 80; ++i) {
    wx.push_back(0.25 * i);
    wy.push_back(i % 2 == 0 ? 0 : 1);
  }
  REQUIRE(W.build_G2(wx, wy, 0.5, -0.5) == Status::ok);
  ClothoidList H;
  REQUIRE(H.push_back(ClothoidCurve({ -1, 0.5, 0, 0 }, 0, 30)) == Status::ok);
  const std::vector<clothoids::Intersection> many = W.intersect(H);
  CHECK(many.size() == 80);
  CHECK(W.intersect_SAE(H).size() == 80);

  std::array<double, 512> s;
  const clothoids::SampleResult sr = L.sample(0.05, 0.1, s, 0.2);
  REQUIRE(sr.ok());
  const std::vector<double> sv = L.sample(0.05, 0.1, 0.2);
  REQUIRE(sv.size() == sr.count);
  CHECK(std::equal(sv.begin(), sv.end(), s.begin()));
  CHECK(L.sample_SAE(0.05, 0.1, -0.2) == sv);
  CHECK(L.sample(0, 0.1).empty());
  CHECK(ClothoidList().sample(0.1, 0.1).empty());
}

TEST_CASE("a static list holds its storage and workspace", "[list][static]") {
  clothoids::StaticClothoidList<8> S;  // 8 segments, 9 points
  CHECK(S.capacity() == 8);
  REQUIRE(S.build_G2(px, py, 0.3, -0.2) == Status::ok);
  ClothoidList L;
  REQUIRE(L.build_G2(px, py, 0.3, -0.2) == Status::ok);
  REQUIRE(S.num_segments() == L.num_segments());
  for (std::size_t i = 0; i < L.num_segments(); ++i) {
    CHECK(S.segment(i) == L.segment(i));
  }
  CHECK(S.closest_point(1, 1).s == L.closest_point(1, 1).s);  // with the spatial index
  // end curvatures: n + 3 segments
  REQUIRE(S.build_G2(px, py, { 0.3, 0.1 }, { -0.2, 0 }) == Status::ok);
  CHECK(S.num_segments() == std::size(px) + 3);
  REQUIRE(S.build_G2_optimal(px, py, clothoids::SplineTarget::min_kappa2) == Status::ok);
  REQUIRE(S.build_G2_cyclic(reference::hexa_x, reference::hexa_y) == Status::ok);
  CHECK(S.is_closed());
  // too many points for the workspace, too many segments for the capacity
  clothoids::StaticClothoidList<16, 3> few_points;
  CHECK(few_points.build_G2(px, py, 0.3, -0.2) == Status::capacity_exceeded);
  clothoids::StaticClothoidList<2> few_segments;
  CHECK(few_segments.build_G2(px, py, 0.3, -0.2) == Status::capacity_exceeded);
  // a static list is a FixedClothoidList
  const clothoids::FixedClothoidList &f = S;
  CHECK(f.length() == S.length());
}
