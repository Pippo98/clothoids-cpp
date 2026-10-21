#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <span>

#include "clothoids/g2_hermite.hpp"
#include "data/reference_data.hpp"
#include "test_helpers.hpp"

using Catch::Matchers::WithinAbs;
using clothoids::CurveState;
using clothoids::Status;

namespace {

  // Position, angle (mod 2 pi) and curvature continuity of the solution and
  // interpolation of the end data.
  template <std::size_t N>
  void check_g2(const clothoids::G2Solution<N> &sol,
                const CurveState &p0,
                const CurveState &p1,
                double tol) {
    const CurveState b = sol.segments.front().state_begin();
    CHECK_THAT(b.x, WithinAbs(p0.x, tol));
    CHECK_THAT(b.y, WithinAbs(p0.y, tol));
    CHECK(test::angle_distance(b.theta, p0.theta) < tol);
    CHECK_THAT(b.kappa, WithinAbs(p0.kappa, tol));
    for (std::size_t i = 0; i + 1 < N; ++i) {
      const CurveState e = sol.segments[i].state_end();
      const CurveState s = sol.segments[i + 1].state_begin();
      CHECK_THAT(e.x, WithinAbs(s.x, tol));
      CHECK_THAT(e.y, WithinAbs(s.y, tol));
      CHECK(test::angle_distance(e.theta, s.theta) < tol);
      CHECK_THAT(e.kappa, WithinAbs(s.kappa, tol));
    }
    const CurveState e = sol.segments.back().state_end();
    CHECK_THAT(e.x, WithinAbs(p1.x, tol));
    CHECK_THAT(e.y, WithinAbs(p1.y, tol));
    CHECK(test::angle_distance(e.theta, p1.theta) < tol);
    CHECK_THAT(e.kappa, WithinAbs(p1.kappa, tol));
    for (const auto &c : sol.segments) {
      CHECK(c.length() > 0);
    }
  }

  template <std::size_t N, class Solver>
  void compare_with_reference(std::span<const reference::G2HermiteRow> rows,
                              Solver solver,
                              int expected_solved) {
    int solved = 0;
    for (const auto &row : rows) {
      const CurveState p0{ row.x0, row.y0, row.theta0, row.kappa0 };
      const CurveState p1{ row.x1, row.y1, row.theta1, row.kappa1 };
      INFO("p0 = (" << p0.x << ", " << p0.y << ", " << p0.theta << ", "
                    << p0.kappa << ") p1 = (" << p1.x << ", " << p1.y << ", "
                    << p1.theta << ", " << p1.kappa << ")");
      const clothoids::G2Solution<N> sol = solver(p0, p1);
      REQUIRE(sol.ok() == (row.iterations >= 0));
      if (!sol.ok()) {
        continue;
      }
      ++solved;
      for (std::size_t i = 0; i < N; ++i) {
        INFO("segment " << i);
        CHECK(test::curve_distance(sol.segments[i], row.segments[i]) < 1e-8);
      }
      check_g2(sol, p0, p1, 1e-8);
    }
    CHECK(solved == expected_solved);
  }

}  // namespace

TEST_CASE("G2 three arcs matches the original library", "[g2]") {
  compare_with_reference<3>(
      reference::g2_3arc,
      [](const CurveState &a, const CurveState &b) {
        return clothoids::solve_G2_3arc(a, b);
      },
      512);
}

TEST_CASE("G2 two arcs matches the original library", "[g2]") {
  compare_with_reference<2>(
      reference::g2_2arc,
      [](const CurveState &a, const CurveState &b) {
        return clothoids::solve_G2_2arc(a, b);
      },
      66);
}

TEST_CASE("G2 clothoid-line-clothoid matches the original library", "[g2]") {
  compare_with_reference<3>(
      reference::g2_clc,
      [](const CurveState &a, const CurveState &b) {
        return clothoids::solve_G2_CLC(a, b);
      },
      11);
}

TEST_CASE("G2 three arcs on a grid of problems", "[g2]") {
  // the statistical test of the paper, on a coarse grid
  const double kur[] = { 0, 0.1, -0.1, 1, -1, 10, -10 };
  int failures       = 0;
  for (double k0 : kur) {
    for (double k1 : kur) {
      for (int i = 0; i < 9; ++i) {
        for (int j = 0; j < 9; ++j) {
          const double th0 = -0.999 * clothoids::pi +
                             1.998 * clothoids::pi * i / 8;
          const double th1 = -0.999 * clothoids::pi +
                             1.998 * clothoids::pi * j / 8;
          const CurveState p0{ 0, 0, th0, k0 };
          const CurveState p1{ 1, 0, th1, k1 };
          const auto sol = clothoids::solve_G2_3arc(p0, p1);
          if (!sol.ok()) {
            ++failures;
            continue;
          }
          check_g2(sol, p0, p1, 1e-7);
        }
      }
    }
  }
  CHECK(failures == 0);
}

TEST_CASE("G2 solvers special configurations", "[g2]") {
  SECTION("straight line") {
    const CurveState p0{ 0, 0, 0, 0 };
    const CurveState p1{ 2, 0, 0, 0 };
    const auto s3 = clothoids::solve_G2_3arc(p0, p1);
    REQUIRE(s3.ok());
    CHECK_THAT(s3.length(), WithinAbs(2, 1e-10));
    const auto s2 = clothoids::solve_G2_2arc(p0, p1);
    REQUIRE(s2.ok());
    CHECK_THAT(s2.length(), WithinAbs(2, 1e-10));
  }
  SECTION("symmetric example of the paper") {
    const CurveState p0{ -1, 0, -2, 0.909297426825682 };
    const CurveState p1{ 1, 0, 2, 0.909297426825682 };
    const auto s = clothoids::solve_G2_3arc(p0, p1);
    REQUIRE(s.ok());
    check_g2(s, p0, p1, 1e-12);
  }
  SECTION("fixed lengths") {
    const CurveState p0{ 0, 0, 0.3, 0.2 };
    const CurveState p1{ 4, 1, -0.4, -0.1 };
    const auto s = clothoids::solve_G2_3arc_fixed_length(0.8, p0, 1.1, p1);
    REQUIRE(s.ok());
    CHECK_THAT(s.segments[0].length(), WithinAbs(0.8, 1e-12));
    CHECK_THAT(s.segments[2].length(), WithinAbs(1.1, 1e-12));
    check_g2(s, p0, p1, 1e-9);
  }
  SECTION("options are honored") {
    const CurveState p0{ 0, 0, 1.0, 0.5 };
    const CurveState p1{ 3, 0, -1.2, 0.2 };
    clothoids::G2ThreeArcOptions opt;
    opt.max_iterations = 1;
    CHECK(clothoids::solve_G2_3arc(p0, p1, opt).status ==
          Status::not_converged);
    opt.max_iterations       = 100;
    opt.max_angle_variation  = 1.0;
    opt.max_angle_divergence = 0.2;
    const auto s             = clothoids::solve_G2_3arc(p0, p1, opt);
    REQUIRE(s.ok());
    check_g2(s, p0, p1, 1e-9);
  }
  SECTION("invalid input") {
    const CurveState p{ 1, 1, 0, 0 };
    CHECK(clothoids::solve_G2_3arc(p, p).status == Status::invalid_input);
    CHECK(clothoids::solve_G2_2arc(p, p).status == Status::invalid_input);
    CHECK(clothoids::solve_G2_CLC({ 0, 0, 0, 0 }, { 1, 0, 0, 1 }).status ==
          Status::invalid_input);  // zero curvature
  }
}
