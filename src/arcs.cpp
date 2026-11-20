#include "clothoids/arcs.hpp"

#include <cmath>
#include <limits>

#include "clothoids/angles.hpp"
#include "clothoids/clothoid_list.hpp"

namespace clothoids {

  namespace {

    // sin(x) / x, accurate also near 0.
    real_type sinc(real_type x) noexcept {
      return std::abs(x) < 1e-4 ? 1 - x * x / 6 : std::sin(x) / x;
    }

    bool finite(real_type a, real_type b, real_type c, real_type d) noexcept {
      return std::isfinite(a) && std::isfinite(b) && std::isfinite(c) && std::isfinite(d);
    }

    // Lengths outside [100 eps d, d / (100 eps)] come from a degenerate configuration: an arc of zero length, or one
    // of a circle whose radius overflows the chord d.
    bool admissible_length(real_type L, real_type d) noexcept {
      constexpr real_type tol = 100 * std::numeric_limits<real_type>::epsilon();
      return L > tol * d && L * tol < d;
    }

  }  // namespace

  // -- Segments and circle arcs ---------------------------------------------------------------------------------------

  ArcResult build_segment(real_type x0, real_type y0, real_type x1, real_type y1) noexcept {
    ArcResult r;
    const real_type L = std::hypot(x1 - x0, y1 - y0);
    if (!finite(x0, y0, x1, y1) || !(L > 0)) {
      return r;
    }
    r.curve  = ClothoidCurve(x0, y0, std::atan2(y1 - y0, x1 - x0), 0, 0, L);
    r.status = Status::ok;
    return r;
  }

  ArcResult build_arc_G1(real_type x0, real_type y0, real_type theta0, real_type x1, real_type y1) noexcept {
    ArcResult r;
    const real_type dx = x1 - x0;
    const real_type dy = y1 - y0;
    const real_type d  = std::hypot(dx, dy);
    if (!finite(x0, y0, x1, y1) || !std::isfinite(theta0) || !(d > 0)) {
      return r;
    }
    // half the turn of the arc: the angle from the tangent to the chord
    const real_type th = normalize_angle(std::atan2(dy, dx) - theta0);
    const real_type L  = d / sinc(th);
    if (!admissible_length(L, d)) {
      return r;
    }
    r.curve  = ClothoidCurve(x0, y0, theta0, 2 * std::sin(th) / d, 0, L);
    r.status = Status::ok;
    return r;
  }

  ArcResult build_arc_3P(real_type x0, real_type y0, real_type x1, real_type y1, real_type x2, real_type y2) noexcept {
    // The chords a = p1 - p0 and b = p2 - p1 turn by omega; on the circle the arcs p0 p1 and p1 p2 turn by 2 alpha_a
    // and 2 alpha_b, with alpha_a + alpha_b = omega and |a| / |b| = sin(alpha_a) / sin(alpha_b).
    const real_type ax = x1 - x0;
    const real_type ay = y1 - y0;
    const real_type bx = x2 - x1;
    const real_type by = y2 - y1;
    const real_type La = std::hypot(ax, ay);
    const real_type Lb = std::hypot(bx, by);
    if (!(La > 0 && Lb > 0)) {
      return {};
    }
    const real_type omega   = std::atan2(ax * by - ay * bx, ax * bx + ay * by);
    const real_type alpha_a = std::atan2(La * std::sin(omega), Lb + La * std::cos(omega));
    return build_arc_G1(x0, y0, std::atan2(ay, ax) - alpha_a, x2, y2);
  }

  // -- Biarcs ---------------------------------------------------------------------------------------------------------

  BiarcResult build_biarc(real_type x0,
                          real_type y0,
                          real_type theta0,
                          real_type x1,
                          real_type y1,
                          real_type theta1) noexcept {
    BiarcResult r;
    const real_type dx = x1 - x0;
    const real_type dy = y1 - y0;
    const real_type d  = std::hypot(dx, dy);
    if (!finite(x0, y0, x1, y1) || !std::isfinite(theta0) || !std::isfinite(theta1) || !(d > 0)) {
      return r;
    }
    // end angles with respect to the chord; the arcs meet with the angle omega + thstar
    const real_type omega  = std::atan2(dy, dx);
    const real_type th0    = normalize_angle(theta0 - omega);
    const real_type th1    = normalize_angle(theta1 - omega);
    const real_type thstar = -(th0 + th1) / 2;
    const real_type dth    = (th1 - th0) / 4;
    const real_type dth0   = (thstar - th0) / 2;
    const real_type dth1   = (thstar - th1) / 2;
    const real_type t      = 2 * std::cos(dth) / d;
    const real_type l0     = 1 / (t * sinc(dth0));
    const real_type l1     = 1 / (t * sinc(dth1));
    if (!admissible_length(l0, d) || !admissible_length(l1, d)) {
      return r;
    }
    // the middle point, at distance 1 / t from the initial one
    const real_type an = omega + (thstar + th0) / 2;
    const real_type xm = x0 + std::cos(an) / t;
    const real_type ym = y0 + std::sin(an) / t;
    r.segments[0]      = ClothoidCurve(x0, y0, theta0, 2 * t * std::sin(dth0), 0, l0);
    r.segments[1]      = ClothoidCurve(xm, ym, theta0 + 2 * dth0, -2 * t * std::sin(dth1), 0, l1);
    r.status           = Status::ok;
    return r;
  }

  BiarcResult build_biarc_3P(real_type x0,
                             real_type y0,
                             real_type x1,
                             real_type y1,
                             real_type x2,
                             real_type y2) noexcept {
    BiarcResult r;
    if (!finite(x0, y0, x1, y1) || !std::isfinite(x2) || !std::isfinite(y2) ||
        !(std::hypot(x1 - x0, y1 - y0) > 0 && std::hypot(x2 - x1, y2 - y1) > 0)) {
      return r;
    }
    const ThreePointAngles a = three_point_angles({ x0, y0 }, { x1, y1 }, { x2, y2 });
    if (!a.ok) {
      r.status = Status::not_converged;
      return r;
    }
    const ArcResult c0 = build_arc_G1(x0, y0, a.theta_begin, x1, y1);
    const ArcResult c1 = build_arc_G1(x1, y1, c0.curve.theta_end(), x2, y2);
    if (!c0.ok() || !c1.ok()) {
      return r;
    }
    r.segments = { c0.curve, c1.curve };
    r.status   = Status::ok;
    return r;
  }

}  // namespace clothoids
