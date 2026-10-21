#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <span>
#include <vector>

#include "clothoids/g1.hpp"
#include "clothoids/spline_g2.hpp"
#include "data/reference_data.hpp"
#include "test_helpers.hpp"

using Catch::Matchers::WithinAbs;
using clothoids::SplineTarget;
using clothoids::Status;

namespace {

  constexpr SplineTarget targets[] = {
    SplineTarget::min_end_dkappa, SplineTarget::min_end_lengths,
    SplineTarget::min_length,     SplineTarget::min_kappa2,
    SplineTarget::min_dkappa2,    SplineTarget::min_jerk2,
  };

  struct Spline {
    std::vector<clothoids::ClothoidCurve> segments;
    bool ok{ true };
  };

  Spline g1_spline(std::span<const double> x,
                   std::span<const double> y,
                   std::span<const double> theta) {
    Spline s;
    for (std::size_t j = 0; j + 1 < x.size(); ++j) {
      const auto r = clothoids::build_G1(x[j],
                                         y[j],
                                         theta[j],
                                         x[j + 1],
                                         y[j + 1],
                                         theta[j + 1]);
      s.ok         = s.ok && r.ok();
      s.segments.push_back(r.curve);
    }
    return s;
  }

  double max_curvature_jump(const Spline &s, bool cyclic) {
    double e = 0;
    for (std::size_t j = 0; j + 1 < s.segments.size(); ++j) {
      e = std::max(e,
                   std::abs(s.segments[j].kappa_end() -
                            s.segments[j + 1].kappa_begin()));
    }
    if (cyclic) {
      e = std::max(e,
                   std::abs(s.segments.back().kappa_end() -
                            s.segments.front().kappa_begin()));
    }
    return e;
  }

  // The functional minimized by each target.
  double functional(SplineTarget t, const Spline &s) {
    double f = 0;
    switch (t) {
      case SplineTarget::min_end_dkappa:
        return std::pow(s.segments.front().dkappa(), 2) +
               std::pow(s.segments.back().dkappa(), 2);
      case SplineTarget::min_end_lengths:
        return s.segments.front().length() + s.segments.back().length();
      case SplineTarget::min_length:
        for (const auto &c : s.segments) {
          f += c.length();
        }
        return f;
      case SplineTarget::min_kappa2:
        for (const auto &c : s.segments) {
          f += c.integral_curvature2();
        }
        return f;
      case SplineTarget::min_dkappa2:
        for (const auto &c : s.segments) {
          f += c.length() * c.dkappa() * c.dkappa();
        }
        return f;
      case SplineTarget::min_jerk2:
        for (const auto &c : s.segments) {
          f += c.integral_jerk2();
        }
        return f;
    }
    return f;
  }

}  // namespace

TEST_CASE("G2 splines match the original library", "[spline]") {
  for (const auto &row : reference::splines) {
    const std::size_t n = static_cast<std::size_t>(row.npts);
    const std::span<const double> x(row.x, n);
    const std::span<const double> y(row.y, n);
    const std::span<const double> theta_ref(row.theta, n);
    INFO("dataset " << row.dataset << " target P" << row.target);
    REQUIRE(row.ok == 1);

    std::vector<double> theta(n);
    std::vector<double> ws(clothoids::spline_workspace_size(n));
    clothoids::SplineResult r;
    if (row.target == 1) {
      r = clothoids::spline_angles_G2(x,
                                      y,
                                      row.theta_init,
                                      row.theta_end,
                                      theta,
                                      ws);
    } else if (row.target == 2) {
      r = clothoids::spline_angles_G2_cyclic(x, y, theta, ws);
    } else {
      r = clothoids::spline_angles_G2_optimal(x,
                                              y,
                                              targets[row.target - 4],
                                              theta,
                                              ws);
    }
    INFO("status " << clothoids::to_string(r.status) << " iterations "
                   << r.iterations);
    REQUIRE(r.ok());

    const Spline s = g1_spline(x, y, theta);
    REQUIRE(s.ok);
    CHECK(max_curvature_jump(s, row.target == 2) < 1e-9);

    // Some results of the original are not G2 (its optimizer stopped at an
    // angle where the G1 clothoid is discontinuous and still reported
    // success, see docs/TOFIX.md): they are not a reference.
    const Spline ref = g1_spline(x, y, theta_ref);
    if (!ref.ok || max_curvature_jump(ref, row.target == 2) > 1e-6) {
      WARN("dataset " << row.dataset << " target P" << row.target
                      << ": the original result is not G2, skipped");
      continue;
    }

    // P1 and P2 solve a square system: same solution. P4..P9 are found by a
    // different optimizer (reduced BFGS instead of PIPAL): same minimizer up
    // to the tolerances of the two methods. A point symmetric set of points
    // has two mirror minimizers of equal value (the spline traversed
    // backwards): the rounding of the platform decides which one is found.
    const double tol = row.target <= 2 ? 1e-9 : 1e-6;
    bool same        = true;
    bool mirrored    = row.target >= 4;
    for (std::size_t i = 0; i < n; ++i) {
      same     = same && test::angle_distance(theta[i], theta_ref[i]) < tol;
      mirrored = mirrored &&
                 test::angle_distance(theta[i], theta_ref[n - 1 - i]) < tol;
    }
    if (!same && !mirrored) {
      for (std::size_t i = 0; i < n; ++i) {
        INFO("theta[" << i << "] = " << theta[i] << " reference "
                      << theta_ref[i]);
        CHECK(test::angle_distance(theta[i], theta_ref[i]) < tol);
      }
    }
    if (row.target == 1) {
      CHECK(theta.front() == row.theta_init);
      CHECK(theta.back() == row.theta_end);
    }
    if (row.target >= 4) {
      const SplineTarget t = targets[row.target - 4];
      const double f       = functional(t, s);
      const double f_ref   = functional(t, ref);
      INFO("functional " << f << " reference " << f_ref);
      CHECK(f <= f_ref + 1e-9 * (1 + std::abs(f_ref)));
    }
  }
}

TEST_CASE("cyclic spline is periodic", "[spline]") {
  const std::span<const double> x(reference::shape27_x);
  const std::span<const double> y(reference::shape27_y);
  std::vector<double> theta(x.size());
  std::vector<double> ws(clothoids::spline_workspace_size(x.size()));
  const auto r = clothoids::spline_angles_G2_cyclic(x, y, theta, ws);
  REQUIRE(r.ok());
  // a simple closed curve turns by +-2 pi
  CHECK_THAT(std::abs(theta.back() - theta.front()),
             WithinAbs(clothoids::two_pi, 1e-12));
}

TEST_CASE("optimal splines are stationary", "[spline]") {
  // The reduced gradient vanishes: perturbing the two free angles and solving
  // P1 again never decreases the functional (to second order).
  const std::span<const double> x(reference::spiral_x);
  const std::span<const double> y(reference::spiral_y);
  const std::size_t n = x.size();
  std::vector<double> ws(clothoids::spline_workspace_size(n));
  for (SplineTarget t : targets) {
    INFO("target " << clothoids::to_string(t));
    std::vector<double> theta(n);
    REQUIRE(clothoids::spline_angles_G2_optimal(x, y, t, theta, ws).ok());
    const double f = functional(t, g1_spline(x, y, theta));
    for (double da : { -1e-3, 1e-3 }) {
      for (int which = 0; which < 2; ++which) {
        const double a = theta.front() + (which == 0 ? da : 0);
        const double b = theta.back() + (which == 1 ? da : 0);
        std::vector<double> th(n);
        REQUIRE(clothoids::spline_angles_G2(x, y, a, b, th, ws).ok());
        CHECK(functional(t, g1_spline(x, y, th)) >= f - 1e-10 * (1 + f));
      }
    }
  }
}

TEST_CASE("spline input validation", "[spline]") {
  const double x[] = { 0, 1, 2, 3 };
  const double y[] = { 0, 1, 0, 1 };
  std::vector<double> theta(4);
  std::vector<double> ws(clothoids::spline_workspace_size(4));
  SECTION("too small workspace") {
    std::vector<double> small(ws.size() - 1);
    CHECK(clothoids::spline_angles_G2(x, y, 0, 0, theta, small).status ==
          Status::capacity_exceeded);
    CHECK(clothoids::spline_angles_G2_optimal(x,
                                              y,
                                              SplineTarget::min_length,
                                              theta,
                                              small)
              .status == Status::capacity_exceeded);
  }
  SECTION("size mismatch") {
    std::vector<double> t3(3);
    CHECK(clothoids::spline_angles_G2(x, y, 0, 0, t3, ws).status ==
          Status::invalid_input);
    const double one[] = { 0 };
    std::vector<double> t1(1);
    CHECK(clothoids::spline_angles_G2(one, one, 0, 0, t1, ws).status ==
          Status::invalid_input);
  }
  SECTION("cyclic needs three points") {
    const double cx[] = { 0, 1 };
    std::vector<double> t2(2);
    CHECK(clothoids::spline_angles_G2_cyclic(cx, cx, t2, ws).status ==
          Status::invalid_input);
  }
  SECTION("coincident consecutive points") {
    const double dx[] = { 0, 1, 1, 2 };
    const double dy[] = { 0, 0, 0, 1 };
    CHECK_FALSE(clothoids::spline_angles_G2(dx, dy, 0, 0, theta, ws).ok());
  }
  SECTION("two points") {
    const double px[] = { 0, 3 };
    const double py[] = { 0, 1 };
    std::vector<double> t2(2);
    REQUIRE(clothoids::spline_angles_G2(px, py, 0.2, 0.4, t2, ws).ok());
    CHECK(t2[0] == 0.2);
    CHECK(t2[1] == 0.4);
    REQUIRE(clothoids::spline_angles_G2_optimal(px,
                                                py,
                                                SplineTarget::min_length,
                                                t2,
                                                ws)
                .ok());
    // the shortest curve is the segment
    CHECK_THAT(t2[0], WithinAbs(std::atan2(1, 3), 1e-6));
    CHECK_THAT(t2[1], WithinAbs(std::atan2(1, 3), 1e-6));
  }
}
