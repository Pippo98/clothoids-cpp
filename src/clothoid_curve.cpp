#include "clothoids/clothoid_curve.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "clothoids/angles.hpp"
#include "clothoids/fresnel.hpp"
#include "intersection.hpp"
#include "projection.hpp"

namespace clothoids {

  // -- Initial and final state ----------------------------------------------------------------------------------------

  Vec2 ClothoidCurve::end_point() const noexcept {
    return eval(m_length);
  }

  CurveState ClothoidCurve::state_end() const noexcept {
    return state(m_length);
  }

  real_type ClothoidCurve::x_end() const noexcept {
    return end_point().x;
  }

  real_type ClothoidCurve::y_end() const noexcept {
    return end_point().y;
  }

  // -- Position and derivatives ---------------------------------------------------------------------------------------

  Vec2 ClothoidCurve::eval(real_type s) const noexcept {
    if (s == 0) {  // the same point, without the Fresnel integrals
      return { m_x0, m_y0 };
    }
    const FresnelCS f = generalized_fresnel_cs(m_dkappa * s * s, m_kappa0 * s, m_theta0);
    return { m_x0 + s * f.C, m_y0 + s * f.S };
  }

  real_type ClothoidCurve::X(real_type s) const noexcept {
    return eval(s).x;
  }

  real_type ClothoidCurve::Y(real_type s) const noexcept {
    return eval(s).y;
  }

  CurveState ClothoidCurve::state(real_type s) const noexcept {
    const Vec2 p = eval(s);
    return { p.x, p.y, theta(s), kappa(s) };
  }

  // -- Offset curve (ISO) ---------------------------------------------------------------------------------------------

  Vec2 ClothoidCurve::eval_ISO(real_type s, real_type offset) const noexcept {
    const Vec2 p = eval(s);
    const Vec2 n = normal(s);
    return { p.x + offset * n.x, p.y + offset * n.y };
  }

  CurveState ClothoidCurve::state_ISO(real_type s, real_type offset) const noexcept {
    const Vec2 p      = eval_ISO(s, offset);
    const real_type k = kappa(s);
    return { p.x, p.y, theta(s), k / (1 - offset * k) };
  }

  real_type ClothoidCurve::length_ISO(real_type offset) const noexcept {
    // The speed of the offset curve is |f(s)|, f(s) = 1 - offset kappa(s), linear in s: the integral of each part
    // where f has one sign is the area of a trapezoid, of a triangle beside a root.
    const real_type f0 = 1 - offset * m_kappa0;
    const real_type f1 = 1 - offset * kappa(m_length);
    if (f0 * f1 >= 0) {
      return m_length * std::abs(f0 + f1) / 2;
    }
    const real_type s_cusp = m_length * f0 / (f0 - f1);
    return (s_cusp * std::abs(f0) + (m_length - s_cusp) * std::abs(f1)) / 2;
  }

  // -- Offset curve (SAE) ---------------------------------------------------------------------------------------------

  Vec2 ClothoidCurve::eval_SAE(real_type s, real_type offset) const noexcept {
    return eval_ISO(s, -offset);
  }

  CurveState ClothoidCurve::state_SAE(real_type s, real_type offset) const noexcept {
    return state_ISO(s, -offset);
  }

  real_type ClothoidCurve::length_SAE(real_type offset) const noexcept {
    return length_ISO(-offset);
  }

  // -- Closest point --------------------------------------------------------------------------------------------------

  ClosestPoint ClothoidCurve::closest_point_ISO(real_type qx, real_type qy, real_type offset) const noexcept {
    const detail::ArcProjection p = offset == 0 ? detail::project_on_arc(*this, qx, qy)
                                                : detail::project_on_offset_arc(*this, qx, qy, offset);
    ClosestPoint r;
    r.status = p.converged ? Status::ok : Status::not_converged;
    // an end of the arc can come back a few roundings inside it, through the mappings between the pieces of the arc
    const real_type end_tolerance = 64 * machine_epsilon * m_length;
    r.s                           = p.s < end_tolerance ? 0 : (p.s > m_length - end_tolerance ? m_length : p.s);
    r.point                       = eval_ISO(r.s, offset);
    const Vec2 n                  = normal(r.s);
    const real_type dx            = qx - r.point.x;
    const real_type dy            = qy - r.point.y;
    r.t                           = dx * n.x + dy * n.y;
    r.distance                    = std::hypot(dx, dy);
    // Inside the arc the projection is orthogonal by construction, but not at a cusp of the offset curve (where it
    // stops and turns back, 1 = offset kappa); there and at an end only if q - point is along the normal.
    const bool inside          = r.s > 0 && r.s < m_length && !p.cusp;
    const real_type tangential = std::abs(dx * n.y - dy * n.x);
    r.orthogonal               = inside || tangential <= 1e-8 * r.distance;
    return r;
  }

  ClosestPoint ClothoidCurve::closest_point_SAE(real_type qx, real_type qy, real_type offset) const noexcept {
    ClosestPoint r = closest_point_ISO(qx, qy, -offset);
    r.t            = -r.t;
    return r;
  }

  // -- Intersections --------------------------------------------------------------------------------------------------

  namespace {

    // The intersections of two arcs, with the point on the first offset curve.
    class CurveSink final : public detail::IntersectionSink {
     public:
      CurveSink(detail::IntersectionCollector &out, const ClothoidCurve &c, real_type offset) noexcept
          : m_out(out),
            m_c(c),
            m_offset(offset) {}

      bool add(const detail::ArcIntersection &x) noexcept override {
        return m_out.add({ x.s1, x.s2, m_c.eval_ISO(x.s1, m_offset), 0, 0, x.overlap, x.s1_end, x.s2_end });
      }

     private:
      detail::IntersectionCollector &m_out;
      const ClothoidCurve &m_c;
      real_type m_offset;
    };

    detail::IntersectionTolerance tolerance(const ClothoidCurve &a,
                                            real_type oa,
                                            const ClothoidCurve &b,
                                            real_type ob) {
      return detail::intersection_tolerance(
          std::max(detail::intersection_scale(a, oa), detail::intersection_scale(b, ob)));
    }

  }  // namespace

  IntersectionResult ClothoidCurve::intersect_ISO(const ClothoidCurve &other,
                                                  std::span<Intersection> out,
                                                  real_type offset,
                                                  real_type other_offset) const noexcept {
    const detail::IntersectionTolerance tol = tolerance(*this, offset, other, other_offset);
    detail::IntersectionCollector collector(out, false);
    CurveSink sink(collector, *this, offset);
    detail::intersect_arcs(*this, offset, other, other_offset, tol, sink);
    return collector.finish(tol.abscissa);
  }

  IntersectionResult ClothoidCurve::intersect_SAE(const ClothoidCurve &other,
                                                  std::span<Intersection> out,
                                                  real_type offset,
                                                  real_type other_offset) const noexcept {
    return intersect_ISO(other, out, -offset, -other_offset);
  }

  bool ClothoidCurve::collision_ISO(const ClothoidCurve &other,
                                    real_type offset,
                                    real_type other_offset) const noexcept {
    const detail::IntersectionTolerance tol = tolerance(*this, offset, other, other_offset);
    detail::IntersectionCollector collector({}, true);
    CurveSink sink(collector, *this, offset);
    detail::intersect_arcs(*this, offset, other, other_offset, tol, sink);
    return collector.count() > 0;
  }

  bool ClothoidCurve::collision_SAE(const ClothoidCurve &other,
                                    real_type offset,
                                    real_type other_offset) const noexcept {
    return collision_ISO(other, -offset, -other_offset);
  }

  // -- Bounding box ---------------------------------------------------------------------------------------------------

  namespace {

    // Smallest box containing the points point(s) of an arc, or of an offset curve, for s in [0, L]: inside the arc x
    // and y have their extrema where the angle is a multiple of pi/2, or at a cusp of the offset curve (s_cusp, NaN
    // when there is none); the angle is monotone between the ends and the inflection point.
    template <class Point>
    BoundingBox arc_box(const ClothoidCurve &c, real_type s_cusp, Point &&point) noexcept {
      BoundingBox box;
      auto add = [&box](Vec2 p) noexcept {
        box.x_min = std::min(box.x_min, p.x);
        box.y_min = std::min(box.y_min, p.y);
        box.x_max = std::max(box.x_max, p.x);
        box.y_max = std::max(box.y_max, p.y);
      };
      const real_type L = c.length();
      add(point(0));
      add(point(L));
      if (s_cusp > 0 && s_cusp < L) {
        add(point(s_cusp));
      }
      real_type parts[3]{ 0, L, L };
      if (c.dkappa() != 0) {
        const real_type s_flex = -c.kappa_begin() / c.dkappa();
        if (s_flex > 0 && s_flex < L) {
          parts[1] = s_flex;
        }
      }
      for (int i = 0; i < 2; ++i) {
        const real_type u    = parts[i];
        const real_type v    = parts[i + 1];
        const real_type th_u = c.theta(u);
        const real_type th_v = c.theta(v);
        const real_type hi   = std::max(th_u, th_v);
        for (real_type j = std::floor(std::min(th_u, th_v) / half_pi) + 1; j * half_pi < hi; ++j) {
          const real_type h = detail::length_to_angle(c.kappa(u), c.dkappa(), j * half_pi - th_u);
          add(point(std::min(v, u + h)));
        }
      }
      return box;
    }

  }  // namespace

  BoundingBox ClothoidCurve::bounding_box() const noexcept {
    return arc_box(*this, std::numeric_limits<real_type>::quiet_NaN(), [this](real_type s) noexcept {
      return eval(s);
    });
  }

  BoundingBox ClothoidCurve::bounding_box_ISO(real_type offset) const noexcept {
    if (offset == 0) {
      return bounding_box();
    }
    // the cusp, where offset kappa(s) = 1
    const real_type s_cusp = m_dkappa != 0 ? (1 - offset * m_kappa0) / (offset * m_dkappa)
                                           : std::numeric_limits<real_type>::quiet_NaN();
    return arc_box(*this, s_cusp, [this, offset](real_type s) noexcept {
      return eval_ISO(s, offset);
    });
  }

  BoundingBox ClothoidCurve::bounding_box_SAE(real_type offset) const noexcept {
    return bounding_box_ISO(-offset);
  }

  // -- Sampling -------------------------------------------------------------------------------------------------------

  namespace {

    // Smallest h > 0 where sigma (a h + b h^2 / 2) = bound, for a function a + b t of sign sigma on the steps of
    // interest (a can have the other sign by a rounding); infinite when the integral stays below the bound. The root of
    // q h^2 + p h = bound is 2 bound / (p + sqrt(p^2 + 4 q bound)), here divided by sqrt(bound) above and below, so
    // that a huge or infinite bound neither overflows nor gives inf / inf.
    real_type step_to(real_type a, real_type b, real_type sigma, real_type bound) noexcept {
      const real_type r    = std::sqrt(bound);
      const real_type p    = std::max(sigma * a, real_type{ 0 }) / r;
      const real_type q    = sigma * b / 2;
      const real_type disc = p * p + 4 * q;
      const real_type den  = p + std::sqrt(std::max(disc, real_type{ 0 }));
      if (disc < 0 || !(den > 0)) {
        return std::numeric_limits<real_type>::infinity();
      }
      return 2 * r / den;
    }

    real_type sign(real_type v) noexcept {
      return v < 0 ? -1 : 1;
    }

  }  // namespace

  SampleResult ClothoidCurve::sample_ISO(real_type max_angle,
                                         real_type max_length,
                                         std::span<real_type> out,
                                         real_type offset) const noexcept {
    if (!(max_angle > 0) || !(max_length > 0)) {
      return { Status::invalid_input, 0 };
    }
    std::size_t count = 0;
    auto emit         = [&](real_type s) noexcept {
      if (count < out.size()) {
        out[count] = s;
      }
      ++count;
    };
    // Pieces between the ends, the inflection point and the cusp of the offset curve: on each one the angle is
    // monotone and the speed 1 - offset kappa(s) has one sign, so that the turn and the length from s grow with the
    // step.
    real_type cuts[4]{ 0, m_length, m_length, m_length };
    std::size_t ncuts = 1;
    if (m_dkappa != 0) {
      const real_type s_flex = -m_kappa0 / m_dkappa;
      const real_type s_cusp = offset != 0 ? (1 - offset * m_kappa0) / (offset * m_dkappa) : -1;
      for (const real_type s : { std::min(s_flex, s_cusp), std::max(s_flex, s_cusp) }) {
        if (s > cuts[ncuts - 1] && s < m_length) {
          cuts[ncuts++] = s;
        }
      }
    }
    cuts[ncuts] = m_length;
    emit(0);
    for (std::size_t i = 0; i < ncuts; ++i) {
      const real_type u = cuts[i];
      const real_type v = cuts[i + 1];
      // signs of the curvature and of the speed on the piece, from its middle: at an end they can be 0
      const real_type k_mid       = kappa((u + v) / 2);
      const real_type sign_turn   = sign(k_mid);
      const real_type sign_length = sign(1 - offset * k_mid);
      for (real_type s = u; s < v;) {
        const real_type k    = kappa(s);
        const real_type h    = std::min(step_to(k, m_dkappa, sign_turn, max_angle),
                                        step_to(1 - offset * k, -offset * m_dkappa, sign_length, max_length));
        const real_type next = s + h;
        s                    = next < v && next > s ? next : v;  // a step below the resolution of s ends the piece
        emit(s);
      }
    }
    return { count > out.size() ? Status::capacity_exceeded : Status::ok, count };
  }

  SampleResult ClothoidCurve::sample_SAE(real_type max_angle,
                                         real_type max_length,
                                         std::span<real_type> out,
                                         real_type offset) const noexcept {
    return sample_ISO(max_angle, max_length, out, -offset);
  }

  // -- Integral quantities --------------------------------------------------------------------------------------------

  real_type ClothoidCurve::integral_curvature2() const noexcept {
    const real_type L = m_length;
    return L * (m_kappa0 * (m_kappa0 + L * m_dkappa) + (L * L) * m_dkappa * m_dkappa / 3);
  }

  real_type ClothoidCurve::integral_jerk2() const noexcept {
    const real_type L  = m_length;
    const real_type k  = m_kappa0;
    const real_type dk = m_dkappa;
    const real_type k2 = k * k;
    // int kappa^4 = L (k^4 + 2 k^3 dk L + 2 k^2 dk^2 L^2 + k dk^3 L^3
    //                  + dk^4 L^4 / 5)
    const real_type dkL    = dk * L;
    const real_type int_k4 = L * (k2 * k2 + dkL * (2 * k2 * k + dkL * (2 * k2 + dkL * (k + dkL / 5))));
    return int_k4 + dk * dk * L;
  }

  real_type ClothoidCurve::integral_snap2() const noexcept {
    const real_type L   = m_length;
    const real_type k   = m_kappa0;
    const real_type dk  = m_dkappa;
    const real_type k2  = k * k;
    const real_type dkL = dk * L;
    // int kappa^6 = L sum_{j=0}^{6} binom(7, j+1)/7 k^(6-j) (dk L)^j
    const real_type int_k6 = L *
                             (k2 * k2 * k2 +
                              dkL * (3 * k2 * k2 * k +
                                     dkL * (5 * k2 * k2 + dkL * (5 * k2 * k + dkL * (3 * k2 + dkL * (k + dkL / 7))))));
    return int_k6 + 9 * dk * dk * integral_curvature2();
  }

  Interval ClothoidCurve::theta_range() const noexcept {
    const real_type th1 = theta_end();
    Interval r          = m_theta0 < th1 ? Interval{ m_theta0, th1 } : Interval{ th1, m_theta0 };
    // theta(s) has a stationary point where kappa(s) = 0.
    if (m_dkappa != 0) {
      const real_type s_flex = -m_kappa0 / m_dkappa;
      if (s_flex > 0 && s_flex < m_length) {
        const real_type th = theta(s_flex);
        r.min              = std::min(r.min, th);
        r.max              = std::max(r.max, th);
      }
    }
    return r;
  }

  Interval ClothoidCurve::kappa_range() const noexcept {
    const real_type k1 = kappa_end();
    return m_kappa0 < k1 ? Interval{ m_kappa0, k1 } : Interval{ k1, m_kappa0 };
  }

  real_type ClothoidCurve::theta_total_variation() const noexcept {
    const real_type dth = delta_theta(m_length);
    if (m_dkappa != 0) {
      const real_type s_flex = -m_kappa0 / m_dkappa;
      if (s_flex > 0 && s_flex < m_length) {
        const real_type dth_flex = delta_theta(s_flex);
        return std::abs(dth - dth_flex) + std::abs(dth_flex);
      }
    }
    return std::abs(dth);
  }

  real_type ClothoidCurve::kappa_total_variation() const noexcept {
    return std::abs(m_dkappa) * m_length;
  }

  // -- Transformations ------------------------------------------------------------------------------------------------

  void ClothoidCurve::translate(real_type dx, real_type dy) noexcept {
    m_x0 += dx;
    m_y0 += dy;
  }

  void ClothoidCurve::rotate(real_type angle, real_type cx, real_type cy) noexcept {
    const real_type dx = m_x0 - cx;
    const real_type dy = m_y0 - cy;
    const real_type C  = std::cos(angle);
    const real_type S  = std::sin(angle);
    m_x0               = cx + C * dx - S * dy;
    m_y0               = cy + C * dy + S * dx;
    m_theta0 += angle;
  }

  void ClothoidCurve::scale(real_type factor) noexcept {
    CLOTHOIDS_ASSERT(factor > 0);
    m_kappa0 /= factor;
    m_dkappa /= factor * factor;
    m_length *= factor;
  }

  void ClothoidCurve::change_origin(real_type x0, real_type y0) noexcept {
    m_x0 = x0;
    m_y0 = y0;
  }

  void ClothoidCurve::reverse() noexcept {
    const CurveState e = state_end();
    m_x0               = e.x;
    m_y0               = e.y;
    m_theta0           = normalize_angle(e.theta + pi);
    m_kappa0           = -e.kappa;
  }

  void ClothoidCurve::trim(real_type s_begin, real_type s_end) noexcept {
    change_curvilinear_origin(s_begin, s_end - s_begin);
  }

  void ClothoidCurve::change_curvilinear_origin(real_type s0, real_type length) noexcept {
    const CurveState p = state(s0);
    m_x0               = p.x;
    m_y0               = p.y;
    m_theta0           = p.theta;
    m_kappa0           = p.kappa;
    m_length           = length;
    CLOTHOIDS_ASSERT(length >= 0);
  }

}  // namespace clothoids
