#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <span>
#include <vector>

#include "clothoids/clothoid_list.hpp"
#include "clothoids/g1.hpp"
#include "clothoids/spline_g2.hpp"
#include "data/reference_data.hpp"
#include "test_helpers.hpp"

using Catch::Matchers::WithinAbs;
using clothoids::SplineTarget;
using clothoids::Status;

namespace {

  constexpr SplineTarget targets[] = {
    SplineTarget::min_end_dkappa, SplineTarget::min_end_lengths, SplineTarget::min_length,
    SplineTarget::min_kappa2,     SplineTarget::min_dkappa2,     SplineTarget::min_jerk2,
  };

  struct Spline {
    std::vector<clothoids::ClothoidCurve> segments;
    bool ok{ true };
  };

  Spline g1_spline(std::span<const double> x, std::span<const double> y, std::span<const double> theta) {
    Spline s;
    for (std::size_t j = 0; j + 1 < x.size(); ++j) {
      const auto r = clothoids::build_G1({ x[j], y[j], theta[j] }, { x[j + 1], y[j + 1], theta[j + 1] });
      s.ok         = s.ok && r.ok();
      s.segments.push_back(r.curve);
    }
    return s;
  }

  double max_curvature_jump(const Spline &s, bool cyclic) {
    double e = 0;
    for (std::size_t j = 0; j + 1 < s.segments.size(); ++j) {
      e = std::max(e, std::abs(s.segments[j].kappa_end() - s.segments[j + 1].kappa_begin()));
    }
    if (cyclic) {
      e = std::max(e, std::abs(s.segments.back().kappa_end() - s.segments.front().kappa_begin()));
    }
    return e;
  }

  // The functional minimized by each target.
  double functional(SplineTarget t, const Spline &s) {
    double f = 0;
    switch (t) {
      case SplineTarget::min_end_dkappa:
        return std::pow(s.segments.front().dkappa(), 2) + std::pow(s.segments.back().dkappa(), 2);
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
      r = clothoids::spline_angles_G2(x, y, row.theta_init, row.theta_end, theta, ws);
    } else if (row.target == 2) {
      r = clothoids::spline_angles_G2_cyclic(x, y, theta, ws);
    } else {
      r = clothoids::spline_angles_G2_optimal(x, y, targets[row.target - 4], theta, ws);
    }
    INFO("status " << clothoids::to_string(r.status) << " iterations " << r.iterations);
    REQUIRE(r.ok());

    const Spline s = g1_spline(x, y, theta);
    REQUIRE(s.ok);
    CHECK(max_curvature_jump(s, row.target == 2) < 1e-9);

    // Some results of the original are not G2 (its optimizer stopped at an angle where the G1 clothoid is discontinuous
    // and still reported success, see docs/ORIGINAL_LIBRARY.md, Fixed): they are not a reference.
    const Spline ref = g1_spline(x, y, theta_ref);
    if (!ref.ok || max_curvature_jump(ref, row.target == 2) > 1e-6) {
      WARN("dataset " << row.dataset << " target P" << row.target << ": the original result is not G2, skipped");
      continue;
    }

    // P1 and P2 solve a square system: same solution. P4..P9 are found by a different optimizer (reduced BFGS instead
    // of PIPAL): same minimizer up to the tolerances of the two methods. A point symmetric set of points has two mirror
    // minimizers of equal value (the spline traversed backwards): the rounding of the platform decides which one is
    // found.
    const double tol = row.target <= 2 ? 1e-9 : 1e-6;
    bool same        = true;
    bool mirrored    = row.target >= 4;
    for (std::size_t i = 0; i < n; ++i) {
      same     = same && test::angle_distance(theta[i], theta_ref[i]) < tol;
      mirrored = mirrored && test::angle_distance(theta[i], theta_ref[n - 1 - i]) < tol;
    }
    if (!same && !mirrored) {
      for (std::size_t i = 0; i < n; ++i) {
        INFO("theta[" << i << "] = " << theta[i] << " reference " << theta_ref[i]);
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
  CHECK_THAT(std::abs(theta.back() - theta.front()), WithinAbs(clothoids::two_pi, 1e-12));
}

TEST_CASE("optimal splines are stationary", "[spline]") {
  // The reduced gradient vanishes: perturbing the two free angles and solving P1 again never decreases the functional
  // (to second order).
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
    CHECK(clothoids::spline_angles_G2(x, y, 0, 0, theta, small).status == Status::capacity_exceeded);
    CHECK(clothoids::spline_angles_G2_optimal(x, y, SplineTarget::min_length, theta, small).status ==
          Status::capacity_exceeded);
  }
  SECTION("size mismatch") {
    std::vector<double> t3(3);
    CHECK(clothoids::spline_angles_G2(x, y, 0, 0, t3, ws).status == Status::invalid_input);
    const double one[] = { 0 };
    std::vector<double> t1(1);
    CHECK(clothoids::spline_angles_G2(one, one, 0, 0, t1, ws).status == Status::invalid_input);
  }
  SECTION("cyclic needs three points") {
    const double cx[] = { 0, 1 };
    std::vector<double> t2(2);
    CHECK(clothoids::spline_angles_G2_cyclic(cx, cx, t2, ws).status == Status::invalid_input);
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
    REQUIRE(clothoids::spline_angles_G2_optimal(px, py, SplineTarget::min_length, t2, ws).ok());
    // the shortest curve is the segment
    CHECK_THAT(t2[0], WithinAbs(std::atan2(1, 3), 1e-6));
    CHECK_THAT(t2[1], WithinAbs(std::atan2(1, 3), 1e-6));
  }
}

namespace {

  // Toy functional of the segments (L, kappa0, dkappa, kappa1) for the adjoint tests:
  //   J = sum_j L_j (1 + K_j^2) + 0.1 sum_j dkappa_j^2 L_j + 0.3 sum_knots K_knot^3,   K_j = (kappa0_j + kappa1_j) / 2,
  // the curvature of an interior knot taken from the following segment.
  struct Toy {
    double J{ 0 };
    std::vector<clothoids::SegmentGradient> gradient;
  };

  Toy toy_functional(const std::vector<clothoids::ClothoidCurve> &seg) {
    Toy t;
    const std::size_t ns = seg.size();
    t.gradient.assign(ns, {});
    for (std::size_t j = 0; j < ns; ++j) {
      const double L  = seg[j].length();
      const double dk = seg[j].dkappa();
      const double K  = 0.5 * (seg[j].kappa_begin() + seg[j].kappa_end());
      t.J += L * (1 + K * K) + 0.1 * dk * dk * L;
      t.gradient[j].d_length += 1 + K * K + 0.1 * dk * dk;
      t.gradient[j].d_kappa0 += L * K;
      t.gradient[j].d_kappa1 += L * K;
      t.gradient[j].d_dkappa += 0.2 * dk * L;
    }
    for (std::size_t i = 0; i <= ns; ++i) {
      const double K = i < ns ? seg[i].kappa_begin() : seg[ns - 1].kappa_end();
      t.J += 0.3 * K * K * K;
      (i < ns ? t.gradient[i].d_kappa0 : t.gradient[ns - 1].d_kappa1) += 0.9 * K * K;
    }
    return t;
  }

  // The functional on the P1 spline through the points.
  struct OpenToy {
    Status status{ Status::ok };
    std::vector<double> theta;
    Toy toy;
  };

  OpenToy open_toy(const std::vector<double> &x, const std::vector<double> &y, double theta_init, double theta_end) {
    OpenToy o;
    const std::size_t n = x.size();
    o.theta.assign(n, 0);
    std::vector<double> ws(clothoids::spline_workspace_size(n));
    clothoids::SplineOptions opt;
    opt.tolerance = 1e-14;
    o.status      = clothoids::spline_angles_G2(x, y, theta_init, theta_end, o.theta, ws, opt).status;
    if (o.status != Status::ok) {
      return o;
    }
    std::vector<clothoids::ClothoidCurve> seg;
    for (std::size_t j = 0; j + 1 < n; ++j) {
      const auto r = clothoids::build_G1({ x[j], y[j], o.theta[j] }, { x[j + 1], y[j + 1], o.theta[j + 1] });
      if (!r.ok()) {
        o.status = r.status;
        return o;
      }
      seg.push_back(r.curve);
    }
    o.toy = toy_functional(seg);
    return o;
  }

  void wiggly_line(std::size_t n, std::vector<double> &x, std::vector<double> &y) {
    x.clear();
    y.clear();
    for (std::size_t k = 0; k < n; ++k) {
      const double i = static_cast<double>(k);
      x.push_back(2 * i + 0.3 * std::sin(1.7 * i));
      y.push_back(1.5 * std::sin(0.6 * i) + 0.2 * std::cos(2.3 * i));
    }
  }

}  // namespace

TEST_CASE("open spline adjoint agrees with finite differences", "[spline][adjoint]") {
  const double theta_init = 0.4;
  const double theta_end  = -0.2;
  for (std::size_t n : { 2u, 3u, 4u, 12u }) {
    INFO("n = " << n);
    std::vector<double> x, y;
    wiggly_line(n, x, y);
    const OpenToy base = open_toy(x, y, theta_init, theta_end);
    REQUIRE(base.status == Status::ok);
    std::vector<double> d_x(n), d_y(n), ws(clothoids::spline_workspace_size(n));
    const auto r = clothoids::spline_adjoint_G2(x, y, base.theta, base.toy.gradient, d_x, d_y, ws);
    REQUIRE(r.ok());

    constexpr double h = 1e-6;
    auto J             = [](const OpenToy &o) {
      REQUIRE(o.status == Status::ok);
      return o.toy.J;
    };
    for (std::size_t i = 0; i < n; ++i) {
      INFO("point " << i);
      std::vector<double> xp = x, xm = x, yp = y, ym = y;
      xp[i] += h;
      xm[i] -= h;
      yp[i] += h;
      ym[i] -= h;
      const double fx = (J(open_toy(xp, y, theta_init, theta_end)) - J(open_toy(xm, y, theta_init, theta_end))) /
                        (2 * h);
      const double fy = (J(open_toy(x, yp, theta_init, theta_end)) - J(open_toy(x, ym, theta_init, theta_end))) /
                        (2 * h);
      CHECK_THAT(d_x[i], WithinAbs(fx, 1e-7));
      CHECK_THAT(d_y[i], WithinAbs(fy, 1e-7));
    }
    const double fa = (J(open_toy(x, y, theta_init + h, theta_end)) - J(open_toy(x, y, theta_init - h, theta_end))) /
                      (2 * h);
    const double fb = (J(open_toy(x, y, theta_init, theta_end + h)) - J(open_toy(x, y, theta_init, theta_end - h))) /
                      (2 * h);
    CHECK_THAT(r.d_theta_init, WithinAbs(fa, 1e-7));
    CHECK_THAT(r.d_theta_end, WithinAbs(fb, 1e-7));
  }
}

TEST_CASE("open spline adjoint input validation", "[spline][adjoint]") {
  std::vector<double> x, y;
  wiggly_line(6, x, y);
  const OpenToy base = open_toy(x, y, 0.4, -0.2);
  REQUIRE(base.status == Status::ok);
  std::vector<double> d_x(6), d_y(6), ws(clothoids::spline_workspace_size(6));
  const auto &g = base.toy.gradient;

  // angles that are not a G2 solution
  std::vector<double> guess(6);
  clothoids::guess_spline_angles(x, y, guess);
  CHECK(clothoids::spline_adjoint_G2(x, y, guess, g, d_x, d_y, ws).status == Status::not_converged);
  // sizes
  CHECK(clothoids::spline_adjoint_G2(x, y, base.theta, std::span(g).first(4), d_x, d_y, ws).status ==
        Status::invalid_input);
  CHECK(clothoids::spline_adjoint_G2(x, y, base.theta, g, std::span(d_x).first(5), d_y, ws).status ==
        Status::invalid_input);
  CHECK(clothoids::spline_adjoint_G2(std::span(x).first(1),
                                     std::span(y).first(1),
                                     std::span(base.theta).first(1),
                                     {},
                                     std::span(d_x).first(1),
                                     std::span(d_y).first(1),
                                     ws)
            .status == Status::invalid_input);
  CHECK(clothoids::spline_adjoint_G2(x, y, base.theta, g, d_x, d_y, std::span(ws).first(ws.size() - 1)).status ==
        Status::capacity_exceeded);
  // coincident points
  std::vector<double> xc = x, yc = y;
  xc[3] = xc[2];
  yc[3] = yc[2];
  CHECK(clothoids::spline_adjoint_G2(xc, yc, base.theta, g, d_x, d_y, ws).status == Status::invalid_input);
}

namespace {

  // The toy functional on the closed P2 spline through the points.
  OpenToy cyclic_toy(const std::vector<double> &x, const std::vector<double> &y) {
    OpenToy o;
    const std::size_t n = x.size();
    o.theta.assign(n, 0);
    std::vector<double> ws(clothoids::spline_workspace_size(n));
    clothoids::SplineOptions opt;
    opt.tolerance = 1e-14;
    o.status      = clothoids::spline_angles_G2_cyclic(x, y, o.theta, ws, opt).status;
    if (o.status != Status::ok) {
      return o;
    }
    std::vector<clothoids::ClothoidCurve> seg;
    for (std::size_t j = 0; j + 1 < n; ++j) {
      const auto r = clothoids::build_G1({ x[j], y[j], o.theta[j] }, { x[j + 1], y[j + 1], o.theta[j + 1] });
      if (!r.ok()) {
        o.status = r.status;
        return o;
      }
      seg.push_back(r.curve);
    }
    o.toy = toy_functional(seg);
    return o;
  }

  // A wiggly closed loop of n points, the last one equal to the first one.
  void wiggly_loop(std::size_t n, std::vector<double> &x, std::vector<double> &y) {
    x.clear();
    y.clear();
    const std::size_t m = n - 1;
    for (std::size_t k = 0; k < m; ++k) {
      const double t = 2 * M_PI * static_cast<double>(k) / static_cast<double>(m) + 0.1;
      const double r = 3 + 0.4 * std::sin(3 * t + 0.5);
      x.push_back(r * std::cos(t) + 0.2 * static_cast<double>(k % 2));
      y.push_back(0.7 * r * std::sin(t));
    }
    x.push_back(x[0]);
    y.push_back(y[0]);
  }

}  // namespace

TEST_CASE("cyclic spline adjoint agrees with finite differences", "[spline][adjoint]") {
  for (std::size_t n : { 3u, 4u, 5u, 13u }) {
    INFO("n = " << n);
    std::vector<double> x, y;
    wiggly_loop(n, x, y);
    const OpenToy base = cyclic_toy(x, y);
    REQUIRE(base.status == Status::ok);
    std::vector<double> d_x(n), d_y(n), ws(clothoids::spline_workspace_size(n));
    const auto r = clothoids::spline_adjoint_G2_cyclic(x, y, base.theta, base.toy.gradient, d_x, d_y, ws);
    REQUIRE(r.ok());
    CHECK(r.d_theta_init == 0);
    CHECK(r.d_theta_end == 0);
    CHECK(d_x[0] == d_x[n - 1]);
    CHECK(d_y[0] == d_y[n - 1]);

    constexpr double h = 1e-6;
    auto J             = [](const OpenToy &o) {
      REQUIRE(o.status == Status::ok);
      return o.toy.J;
    };
    // move point i; the closing point with both its copies
    auto moved = [&](std::vector<double> v, std::size_t i, double dv) {
      v[i] += dv;
      if (i == 0) {
        v[n - 1] += dv;
      }
      return v;
    };
    for (std::size_t i = 0; i + 1 < n; ++i) {
      INFO("point " << i);
      const double fx = (J(cyclic_toy(moved(x, i, h), y)) - J(cyclic_toy(moved(x, i, -h), y))) / (2 * h);
      const double fy = (J(cyclic_toy(x, moved(y, i, h))) - J(cyclic_toy(x, moved(y, i, -h)))) / (2 * h);
      CHECK_THAT(d_x[i], WithinAbs(fx, 1e-7));
      CHECK_THAT(d_y[i], WithinAbs(fy, 1e-7));
    }
  }
}

TEST_CASE("cyclic spline adjoint input validation", "[spline][adjoint]") {
  std::vector<double> x, y;
  wiggly_loop(7, x, y);
  const OpenToy base = cyclic_toy(x, y);
  REQUIRE(base.status == Status::ok);
  std::vector<double> d_x(7), d_y(7), ws(clothoids::spline_workspace_size(7));
  const auto &g = base.toy.gradient;

  std::vector<double> guess(7);
  clothoids::guess_spline_angles(x, y, guess);
  CHECK(clothoids::spline_adjoint_G2_cyclic(x, y, guess, g, d_x, d_y, ws).status == Status::not_converged);
  // the polygon is not closed
  std::vector<double> xo = x;
  xo[6] += 0.5;
  CHECK(clothoids::spline_adjoint_G2_cyclic(xo, y, base.theta, g, d_x, d_y, ws).status == Status::invalid_input);
  CHECK(clothoids::spline_adjoint_G2_cyclic(x, y, base.theta, std::span(g).first(5), d_x, d_y, ws).status ==
        Status::invalid_input);
  CHECK(clothoids::spline_adjoint_G2_cyclic(std::span(x).first(2),
                                            std::span(y).first(2),
                                            std::span(base.theta).first(2),
                                            std::span(g).first(1),
                                            std::span(d_x).first(2),
                                            std::span(d_y).first(2),
                                            ws)
            .status == Status::invalid_input);
  CHECK(clothoids::spline_adjoint_G2_cyclic(x, y, base.theta, g, d_x, d_y, std::span(ws).first(ws.size() - 1)).status ==
        Status::capacity_exceeded);
}

TEST_CASE("warm start", "[spline][warm]") {
  std::vector<double> x, y;
  wiggly_line(30, x, y);
  const std::size_t n = x.size();
  std::vector<double> ws(clothoids::spline_workspace_size(n));
  clothoids::SplineOptions cold;
  clothoids::SplineOptions warm;
  warm.warm_start = true;

  SECTION("P1: from the previous solution after moving the points") {
    std::vector<double> theta(n);
    REQUIRE(clothoids::spline_angles_G2(x, y, 0.4, -0.2, theta, ws, cold).ok());
    // the solution itself: one Newton step
    std::vector<double> same = theta;
    const auto r0            = clothoids::spline_angles_G2(x, y, 0.4, -0.2, same, ws, warm);
    REQUIRE(r0.ok());
    CHECK(r0.iterations == 1);
    for (std::size_t i = 0; i < n; ++i) {
      CHECK_THAT(same[i], WithinAbs(theta[i], 1e-12));
    }
    // offsets of a typical optimizer step
    std::vector<double> yp = y;
    for (std::size_t i = 0; i < n; ++i) {
      yp[i] += 0.05 * std::sin(0.9 * static_cast<double>(i));
    }
    std::vector<double> t_cold(n), t_warm = theta;
    const auto rc = clothoids::spline_angles_G2(x, yp, 0.4, -0.2, t_cold, ws, cold);
    const auto rw = clothoids::spline_angles_G2(x, yp, 0.4, -0.2, t_warm, ws, warm);
    REQUIRE(rc.ok());
    REQUIRE(rw.ok());
    CHECK(rw.iterations < rc.iterations);
    CHECK(t_warm[0] == 0.4);
    CHECK(t_warm[n - 1] == -0.2);
    for (std::size_t i = 0; i < n; ++i) {
      CHECK_THAT(t_warm[i], WithinAbs(t_cold[i], 1e-9));
    }
  }

  SECTION("P2: from the previous solution after moving the points") {
    std::vector<double> cx, cy;
    wiggly_loop(25, cx, cy);
    const std::size_t nc = cx.size();
    std::vector<double> theta(nc);
    REQUIRE(clothoids::spline_angles_G2_cyclic(cx, cy, theta, ws, cold).ok());
    std::vector<double> cxp = cx;
    for (std::size_t i = 0; i + 1 < nc; ++i) {
      cxp[i] += 1e-3 * std::cos(1.3 * static_cast<double>(i));
    }
    cxp[nc - 1] = cxp[0];
    std::vector<double> t_cold(nc), t_warm = theta;
    const auto rc = clothoids::spline_angles_G2_cyclic(cxp, cy, t_cold, ws, cold);
    const auto rw = clothoids::spline_angles_G2_cyclic(cxp, cy, t_warm, ws, warm);
    REQUIRE(rc.ok());
    REQUIRE(rw.ok());
    CHECK(rw.iterations < rc.iterations);
    for (std::size_t i = 0; i < nc; ++i) {
      CHECK_THAT(t_warm[i], WithinAbs(t_cold[i], 1e-9));
    }
  }

  SECTION("P4 .. P9: from the solution itself") {
    for (SplineTarget target : targets) {
      INFO(clothoids::to_string(target));
      std::vector<double> theta(n);
      const auto rc = clothoids::spline_angles_G2_optimal(x, y, target, theta, ws, cold);
      REQUIRE(rc.ok());
      std::vector<double> t_warm = theta;
      const auto rw              = clothoids::spline_angles_G2_optimal(x, y, target, t_warm, ws, warm);
      REQUIRE(rw.ok());
      CHECK(rw.iterations <= rc.iterations);
      for (std::size_t i = 0; i < n; ++i) {
        CHECK_THAT(t_warm[i], WithinAbs(theta[i], 1e-6));
      }
    }
  }

  SECTION("a guess that is not finite") {
    std::vector<double> theta(n, 0.0);
    theta[3] = NAN;
    CHECK(clothoids::spline_angles_G2(x, y, 0.4, -0.2, theta, ws, warm).status == Status::invalid_input);
  }

  SECTION("the list builders ignore it") {
    clothoids::ClothoidList a, b;
    REQUIRE(a.build_G2(x, y, 0.4, -0.2, cold) == Status::ok);
    REQUIRE(b.build_G2(x, y, 0.4, -0.2, warm) == Status::ok);
    REQUIRE(a.num_segments() == b.num_segments());
    for (std::size_t j = 0; j < a.num_segments(); ++j) {
      CHECK(a.segment(j).theta_begin() == b.segment(j).theta_begin());
    }
  }
}
