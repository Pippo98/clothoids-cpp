#include <array>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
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
      st = L.build_G2(x, y, row.theta0, row.kappa0, row.theta1, row.kappa1);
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
    REQUIRE(L.build_G2(x, y, 0.2, 0.1, -0.3, -0.4) == Status::ok);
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
  const Vec2 o = L.eval_ISO(2.0, 0.5);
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
  REQUIRE(L.push_back(ClothoidCurve(0, 0, 0, 0, 0, 1)) == Status::ok);
  REQUIRE(L.push_back(0.5, 0.2, 2.0) == Status::ok);  // continues from the end
  REQUIRE(L.push_back_G1(5, 3, 0.4) == Status::ok);
  REQUIRE(L.num_segments() == 3);
  check_continuity(L, false, 1e-12);
  CHECK_THAT(L.segment(1).kappa_begin(), WithinAbs(0.5, 0));
  CHECK_THAT(L.x_end(), WithinAbs(5, 1e-10));
  CHECK_THAT(L.y_end(), WithinAbs(3, 1e-10));
  CHECK(L.push_back_G1(L.x_end(), L.y_end(), 0) == Status::invalid_input);

  const auto g2 = clothoids::solve_G2_3arc({ 5, 3, 0.4, 0 }, { 8, 3, 0, 0 });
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
  CHECK(L.push_back(ClothoidCurve(0, 0, 0, 0, 0, 1)) == Status::capacity_exceeded);
  CHECK(L.num_segments() == 3);
  const auto g2 = clothoids::solve_G2_3arc({ 5, 3, 0.4, 0 }, { 8, 3, 0, 0 });
  REQUIRE(g2.ok());
  L.clear();
  REQUIRE(L.push_back(ClothoidCurve(0, 0, 0, 0, 0, 1)) == Status::ok);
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
  STATIC_CHECK(noexcept(L.push_back_G1(0, 0, 0)));
  STATIC_CHECK(noexcept(L.build_G1(x, y)));
  STATIC_CHECK(noexcept(L.build_G2(x, y, 0, 0)));
  STATIC_CHECK(noexcept(L.build_G2(x, y, 0, 0, ws)));
  STATIC_CHECK(noexcept(L.build_G2(x, y, 0, 0, 0, 0)));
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
