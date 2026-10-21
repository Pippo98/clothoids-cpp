#include "clothoids/clothoid_curve.hpp"

#include <algorithm>
#include <cmath>

#include "clothoids/angles.hpp"
#include "clothoids/fresnel.hpp"

namespace clothoids {

  Vec2 ClothoidCurve::eval(real_type s) const noexcept {
    const FresnelCS f = generalized_fresnel_cs(m_dkappa * s * s,
                                               m_kappa0 * s,
                                               m_theta0);
    return { m_x0 + s * f.C, m_y0 + s * f.S };
  }

  CurveState ClothoidCurve::state(real_type s) const noexcept {
    const Vec2 p = eval(s);
    return { p.x, p.y, theta(s), kappa(s) };
  }

  Vec2 ClothoidCurve::eval_ISO(real_type s, real_type offset) const noexcept {
    const Vec2 p = eval(s);
    const Vec2 n = normal(s);
    return { p.x + offset * n.x, p.y + offset * n.y };
  }

  real_type ClothoidCurve::integral_jerk2() const noexcept {
    const real_type L  = m_length;
    const real_type k  = m_kappa0;
    const real_type dk = m_dkappa;
    const real_type k2 = k * k;
    // int kappa^4 = L (k^4 + 2 k^3 dk L + 2 k^2 dk^2 L^2 + k dk^3 L^3
    //                  + dk^4 L^4 / 5)
    const real_type dkL    = dk * L;
    const real_type int_k4 = L * (k2 * k2 +
                                  dkL * (2 * k2 * k +
                                         dkL * (2 * k2 + dkL * (k + dkL / 5))));
    return int_k4 + dk * dk * L;
  }

  real_type ClothoidCurve::integral_snap2() const noexcept {
    const real_type L   = m_length;
    const real_type k   = m_kappa0;
    const real_type dk  = m_dkappa;
    const real_type k2  = k * k;
    const real_type dkL = dk * L;
    // int kappa^6 = L sum_{j=0}^{6} binom(7, j+1)/7 k^(6-j) (dk L)^j
    const real_type
        int_k6 = L *
                 (k2 * k2 * k2 +
                  dkL * (3 * k2 * k2 * k +
                         dkL * (5 * k2 * k2 +
                                dkL * (5 * k2 * k +
                                       dkL * (3 * k2 + dkL * (k + dkL / 7))))));
    return int_k6 + 9 * dk * dk * integral_curvature2();
  }

  Interval ClothoidCurve::theta_range() const noexcept {
    const real_type th1 = theta_end();
    Interval r          = m_theta0 < th1 ? Interval{ m_theta0, th1 }
                                         : Interval{ th1, m_theta0 };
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

  void ClothoidCurve::rotate(real_type angle,
                             real_type cx,
                             real_type cy) noexcept {
    const real_type dx = m_x0 - cx;
    const real_type dy = m_y0 - cy;
    const real_type C  = std::cos(angle);
    const real_type S  = std::sin(angle);
    m_x0               = cx + C * dx - S * dy;
    m_y0               = cy + C * dy + S * dx;
    m_theta0 += angle;
  }

  void ClothoidCurve::reverse() noexcept {
    const CurveState e = state_end();
    m_x0               = e.x;
    m_y0               = e.y;
    m_theta0           = normalize_angle(e.theta + pi);
    m_kappa0           = -e.kappa;
  }

  void ClothoidCurve::change_curvilinear_origin(real_type s0,
                                                real_type length) noexcept {
    const CurveState p = state(s0);
    m_x0               = p.x;
    m_y0               = p.y;
    m_theta0           = p.theta;
    m_kappa0           = p.kappa;
    m_length           = length;
    CLOTHOIDS_ASSERT(length >= 0);
  }

}  // namespace clothoids
