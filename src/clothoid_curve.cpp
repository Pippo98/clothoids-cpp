#include "clothoids/clothoid_curve.hpp"

#include <algorithm>
#include <cmath>

#include "clothoids/angles.hpp"
#include "clothoids/fresnel.hpp"
#include "projection.hpp"

namespace clothoids {

  // -- Construction ---------------------------------------------------------------------------------------------------

  ClothoidCurve::ClothoidCurve(real_type x0,
                               real_type y0,
                               real_type theta0,
                               real_type kappa0,
                               real_type dkappa,
                               real_type length) noexcept
      : m_x0(x0),
        m_y0(y0),
        m_theta0(theta0),
        m_kappa0(kappa0),
        m_dkappa(dkappa),
        m_length(length) {
    CLOTHOIDS_ASSERT(length >= 0);
  }

  // -- Parameters -----------------------------------------------------------------------------------------------------

  real_type ClothoidCurve::x_begin() const noexcept {
    return m_x0;
  }

  real_type ClothoidCurve::y_begin() const noexcept {
    return m_y0;
  }

  real_type ClothoidCurve::theta_begin() const noexcept {
    return m_theta0;
  }

  real_type ClothoidCurve::kappa_begin() const noexcept {
    return m_kappa0;
  }

  real_type ClothoidCurve::dkappa() const noexcept {
    return m_dkappa;
  }

  real_type ClothoidCurve::length() const noexcept {
    return m_length;
  }

  // -- Initial and final state ----------------------------------------------------------------------------------------

  Vec2 ClothoidCurve::begin_point() const noexcept {
    return { m_x0, m_y0 };
  }

  Vec2 ClothoidCurve::end_point() const noexcept {
    return eval(m_length);
  }

  CurveState ClothoidCurve::state_begin() const noexcept {
    return { m_x0, m_y0, m_theta0, m_kappa0 };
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

  real_type ClothoidCurve::theta_end() const noexcept {
    return theta(m_length);
  }

  real_type ClothoidCurve::kappa_end() const noexcept {
    return kappa(m_length);
  }

  // -- Angle and curvature --------------------------------------------------------------------------------------------

  real_type ClothoidCurve::theta(real_type s) const noexcept {
    return m_theta0 + delta_theta(s);
  }

  real_type ClothoidCurve::delta_theta(real_type s) const noexcept {
    return s * (m_kappa0 + 0.5 * s * m_dkappa);
  }

  real_type ClothoidCurve::theta_D(real_type s) const noexcept {
    return kappa(s);
  }

  real_type ClothoidCurve::theta_DD(real_type) const noexcept {
    return m_dkappa;
  }

  real_type ClothoidCurve::kappa(real_type s) const noexcept {
    return m_kappa0 + s * m_dkappa;
  }

  real_type ClothoidCurve::kappa_D(real_type) const noexcept {
    return m_dkappa;
  }

  // -- Position and derivatives ---------------------------------------------------------------------------------------

  Vec2 ClothoidCurve::eval(real_type s) const noexcept {
    const FresnelCS f = generalized_fresnel_cs(m_dkappa * s * s, m_kappa0 * s, m_theta0);
    return { m_x0 + s * f.C, m_y0 + s * f.S };
  }

  real_type ClothoidCurve::X(real_type s) const noexcept {
    return eval(s).x;
  }

  real_type ClothoidCurve::Y(real_type s) const noexcept {
    return eval(s).y;
  }

  Vec2 ClothoidCurve::eval_D(real_type s) const noexcept {
    const real_type th = theta(s);
    return { std::cos(th), std::sin(th) };
  }

  Vec2 ClothoidCurve::eval_DD(real_type s) const noexcept {
    const real_type th = theta(s);
    const real_type k  = kappa(s);
    return { -std::sin(th) * k, std::cos(th) * k };
  }

  Vec2 ClothoidCurve::eval_DDD(real_type s) const noexcept {
    const real_type th = theta(s);
    const real_type k  = kappa(s);
    const real_type c  = std::cos(th);
    const real_type sn = std::sin(th);
    const real_type k2 = k * k;
    return { -c * k2 - sn * m_dkappa, -sn * k2 + c * m_dkappa };
  }

  Vec2 ClothoidCurve::tangent(real_type s) const noexcept {
    return eval_D(s);
  }

  Vec2 ClothoidCurve::normal(real_type s) const noexcept {
    const real_type th = theta(s);
    return { -std::sin(th), std::cos(th) };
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

  Vec2 ClothoidCurve::eval_ISO_D(real_type s, real_type offset) const noexcept {
    const real_type th    = theta(s);
    const real_type scale = 1 - offset * kappa(s);
    return { std::cos(th) * scale, std::sin(th) * scale };
  }

  Vec2 ClothoidCurve::eval_ISO_DD(real_type s, real_type offset) const noexcept {
    const real_type th = theta(s);
    const real_type k  = kappa(s);
    const real_type c  = std::cos(th);
    const real_type sn = std::sin(th);
    const real_type tn = k * (1 - k * offset);  // normal component
    const real_type tt = -offset * m_dkappa;    // tangent component
    return { -tn * sn + c * tt, tn * c + sn * tt };
  }

  Vec2 ClothoidCurve::eval_ISO_DDD(real_type s, real_type offset) const noexcept {
    const real_type th = theta(s);
    const real_type k  = kappa(s);
    const real_type c  = std::cos(th);
    const real_type sn = std::sin(th);
    const real_type tt = -k * k * (1 - k * offset);        // tangent component
    const real_type tn = m_dkappa * (1 - 3 * k * offset);  // normal component
    return { tt * c - tn * sn, tt * sn + tn * c };
  }

  // -- Offset curve (SAE) ---------------------------------------------------------------------------------------------

  Vec2 ClothoidCurve::eval_SAE(real_type s, real_type offset) const noexcept {
    return eval_ISO(s, -offset);
  }

  Vec2 ClothoidCurve::eval_SAE_D(real_type s, real_type offset) const noexcept {
    return eval_ISO_D(s, -offset);
  }

  Vec2 ClothoidCurve::eval_SAE_DD(real_type s, real_type offset) const noexcept {
    return eval_ISO_DD(s, -offset);
  }

  Vec2 ClothoidCurve::eval_SAE_DDD(real_type s, real_type offset) const noexcept {
    return eval_ISO_DDD(s, -offset);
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
    // stops, 1 = offset kappa); at an end only if q - point is along the normal.
    const bool inside          = r.s > 0 && r.s < m_length && std::abs(1 - offset * kappa(r.s)) > 1e-10;
    const real_type tangential = std::abs(dx * n.y - dy * n.x);
    r.orthogonal               = inside || tangential <= 1e-8 * r.distance;
    return r;
  }

  ClosestPoint ClothoidCurve::closest_point_SAE(real_type qx, real_type qy, real_type offset) const noexcept {
    ClosestPoint r = closest_point_ISO(qx, qy, -offset);
    r.t            = -r.t;
    return r;
  }

  // -- Bounding box ---------------------------------------------------------------------------------------------------

  BoundingBox ClothoidCurve::bounding_box() const noexcept {
    BoundingBox box;
    auto add = [&box](Vec2 p) noexcept {
      box.x_min = std::min(box.x_min, p.x);
      box.y_min = std::min(box.y_min, p.y);
      box.x_max = std::max(box.x_max, p.x);
      box.y_max = std::max(box.y_max, p.y);
    };
    add(begin_point());
    add(end_point());
    // Inside the arc x and y have their extrema where the angle is a multiple of pi/2; the angle is monotone between
    // the ends and the inflection point.
    real_type parts[3]{ 0, m_length, m_length };
    if (m_dkappa != 0) {
      const real_type s_flex = -m_kappa0 / m_dkappa;
      if (s_flex > 0 && s_flex < m_length) {
        parts[1] = s_flex;
      }
    }
    for (int i = 0; i < 2; ++i) {
      const real_type u    = parts[i];
      const real_type v    = parts[i + 1];
      const real_type th_u = theta(u);
      const real_type th_v = theta(v);
      const real_type hi   = std::max(th_u, th_v);
      for (real_type j = std::floor(std::min(th_u, th_v) / half_pi) + 1; j * half_pi < hi; ++j) {
        const real_type h = detail::length_to_angle(kappa(u), m_dkappa, j * half_pi - th_u);
        add(eval(std::min(v, u + h)));
      }
    }
    return box;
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
