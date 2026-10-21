// A single clothoid arc.
//
//   theta(s) = theta0 + kappa0 s + dkappa s^2 / 2
//   kappa(s) = kappa0 + dkappa s
//   x(s)     = x0 + int_0^s cos(theta(t)) dt
//   y(s)     = y0 + int_0^s sin(theta(t)) dt
//
// with 0 <= s <= length. dkappa = 0 gives a circle arc, kappa0 = dkappa = 0 a
// segment. ClothoidCurve is a trivially copyable value type of six numbers.
//
// Offset curves follow the ISO convention: a positive offset is on the left of
// the curve, along the normal (-sin(theta), cos(theta)). The SAE convention is
// the same with the sign of the offset flipped.
#pragma once

#include <cmath>

#include "clothoids/config.hpp"
#include "clothoids/types.hpp"

namespace clothoids {

  class ClothoidCurve {
   public:
    constexpr ClothoidCurve() noexcept = default;

    constexpr ClothoidCurve(real_type x0,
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

    // -- parameters -----------------------------------------------------------

    [[nodiscard]] constexpr real_type x_begin() const noexcept {
      return m_x0;
    }
    [[nodiscard]] constexpr real_type y_begin() const noexcept {
      return m_y0;
    }
    [[nodiscard]] constexpr real_type theta_begin() const noexcept {
      return m_theta0;
    }
    [[nodiscard]] constexpr real_type kappa_begin() const noexcept {
      return m_kappa0;
    }
    [[nodiscard]] constexpr real_type dkappa() const noexcept {
      return m_dkappa;
    }
    [[nodiscard]] constexpr real_type length() const noexcept {
      return m_length;
    }

    [[nodiscard]] Vec2 begin_point() const noexcept {
      return { m_x0, m_y0 };
    }
    [[nodiscard]] Vec2 end_point() const noexcept {
      return eval(m_length);
    }
    [[nodiscard]] real_type x_end() const noexcept {
      return end_point().x;
    }
    [[nodiscard]] real_type y_end() const noexcept {
      return end_point().y;
    }
    [[nodiscard]] constexpr real_type theta_end() const noexcept {
      return theta(m_length);
    }
    [[nodiscard]] constexpr real_type kappa_end() const noexcept {
      return kappa(m_length);
    }
    [[nodiscard]] CurveState state_begin() const noexcept {
      return { m_x0, m_y0, m_theta0, m_kappa0 };
    }
    [[nodiscard]] CurveState state_end() const noexcept {
      return state(m_length);
    }

    // -- angle and curvature
    // ----------------------------------------------------

    // theta(s) - theta0
    [[nodiscard]] constexpr real_type delta_theta(real_type s) const noexcept {
      return s * (m_kappa0 + 0.5 * s * m_dkappa);
    }
    [[nodiscard]] constexpr real_type theta(real_type s) const noexcept {
      return m_theta0 + delta_theta(s);
    }
    [[nodiscard]] constexpr real_type theta_D(real_type s) const noexcept {
      return kappa(s);
    }
    [[nodiscard]] constexpr real_type theta_DD(real_type) const noexcept {
      return m_dkappa;
    }
    [[nodiscard]] constexpr real_type kappa(real_type s) const noexcept {
      return m_kappa0 + s * m_dkappa;
    }
    [[nodiscard]] constexpr real_type kappa_D(real_type) const noexcept {
      return m_dkappa;
    }

    // -- position and derivatives
    // -----------------------------------------------

    [[nodiscard]] Vec2 eval(real_type s) const noexcept;
    [[nodiscard]] real_type X(real_type s) const noexcept {
      return eval(s).x;
    }
    [[nodiscard]] real_type Y(real_type s) const noexcept {
      return eval(s).y;
    }

    // Unit tangent, equal to the first derivative of the position.
    [[nodiscard]] Vec2 eval_D(real_type s) const noexcept {
      const real_type th = theta(s);
      return { std::cos(th), std::sin(th) };
    }
    [[nodiscard]] Vec2 eval_DD(real_type s) const noexcept {
      const real_type th = theta(s);
      const real_type k  = kappa(s);
      return { -std::sin(th) * k, std::cos(th) * k };
    }
    [[nodiscard]] Vec2 eval_DDD(real_type s) const noexcept {
      const real_type th = theta(s);
      const real_type k  = kappa(s);
      const real_type c  = std::cos(th);
      const real_type sn = std::sin(th);
      const real_type k2 = k * k;
      return { -c * k2 - sn * m_dkappa, -sn * k2 + c * m_dkappa };
    }

    [[nodiscard]] Vec2 tangent(real_type s) const noexcept {
      return eval_D(s);
    }
    // Left (ISO) unit normal.
    [[nodiscard]] Vec2 normal(real_type s) const noexcept {
      const real_type th = theta(s);
      return { -std::sin(th), std::cos(th) };
    }

    // Position, angle and curvature at once (one Fresnel evaluation).
    [[nodiscard]] CurveState state(real_type s) const noexcept;

    // -- offset curve (ISO) ---------------------------------------------------

    [[nodiscard]] Vec2 eval_ISO(real_type s, real_type offset) const noexcept;
    [[nodiscard]] Vec2 eval_ISO_D(real_type s,
                                  real_type offset) const noexcept {
      const real_type th    = theta(s);
      const real_type scale = 1 - offset * kappa(s);
      return { std::cos(th) * scale, std::sin(th) * scale };
    }
    [[nodiscard]] Vec2 eval_ISO_DD(real_type s,
                                   real_type offset) const noexcept {
      const real_type th = theta(s);
      const real_type k  = kappa(s);
      const real_type c  = std::cos(th);
      const real_type sn = std::sin(th);
      const real_type tn = k * (1 - k * offset);  // normal component
      const real_type tt = -offset * m_dkappa;    // tangent component
      return { -tn * sn + c * tt, tn * c + sn * tt };
    }
    [[nodiscard]] Vec2 eval_ISO_DDD(real_type s,
                                    real_type offset) const noexcept {
      const real_type th = theta(s);
      const real_type k  = kappa(s);
      const real_type c  = std::cos(th);
      const real_type sn = std::sin(th);
      const real_type tt = -k * k * (1 - k * offset);  // tangent component
      const real_type tn = m_dkappa * (1 - 3 * k * offset);  // normal component
      return { tt * c - tn * sn, tt * sn + tn * c };
    }

    // -- integral quantities
    // ------------------------------------------------------

    // int_0^L kappa(s)^2 ds
    [[nodiscard]] constexpr real_type integral_curvature2() const noexcept {
      const real_type L = m_length;
      return L * (m_kappa0 * (m_kappa0 + L * m_dkappa) +
                  (L * L) * m_dkappa * m_dkappa / 3);
    }
    // int_0^L |jerk|^2 ds = int_0^L kappa'(s)^2 + kappa(s)^4 ds
    [[nodiscard]] real_type integral_jerk2() const noexcept;
    // int_0^L |snap|^2 ds = int_0^L kappa(s)^6 + 9 kappa(s)^2 kappa'(s)^2 ds
    [[nodiscard]] real_type integral_snap2() const noexcept;

    // Range of theta(s) on [0, L] (absolute angles).
    [[nodiscard]] Interval theta_range() const noexcept;
    // Range of kappa(s) on [0, L].
    [[nodiscard]] constexpr Interval kappa_range() const noexcept {
      const real_type k1 = kappa_end();
      return m_kappa0 < k1 ? Interval{ m_kappa0, k1 }
                           : Interval{ k1, m_kappa0 };
    }
    // int_0^L |kappa(s)| ds
    [[nodiscard]] real_type theta_total_variation() const noexcept;
    // int_0^L |kappa'(s)| ds
    [[nodiscard]] real_type kappa_total_variation() const noexcept {
      return std::abs(m_dkappa) * m_length;
    }

    // -- transformations ------------------------------------------------------

    void translate(real_type dx, real_type dy) noexcept {
      m_x0 += dx;
      m_y0 += dy;
    }
    // Rotate by `angle` around (cx, cy).
    void rotate(real_type angle, real_type cx, real_type cy) noexcept;
    // Scale by `factor` > 0 around the initial point.
    void scale(real_type factor) noexcept {
      CLOTHOIDS_ASSERT(factor > 0);
      m_kappa0 /= factor;
      m_dkappa /= factor * factor;
      m_length *= factor;
    }
    // Move the initial point to (x0, y0) keeping the shape.
    void change_origin(real_type x0, real_type y0) noexcept {
      m_x0 = x0;
      m_y0 = y0;
    }
    // Traverse the curve in the opposite direction; theta0 of the reversed
    // curve is in [-pi, pi].
    void reverse() noexcept;
    // Keep the part between the abscissas s_begin < s_end.
    void trim(real_type s_begin, real_type s_end) noexcept {
      change_curvilinear_origin(s_begin, s_end - s_begin);
    }
    // Move the abscissa origin to s0 (any real value, the curve is
    // extended analytically) and set the length to `length`.
    void change_curvilinear_origin(real_type s0, real_type length) noexcept;

    friend constexpr bool operator==(const ClothoidCurve &,
                                     const ClothoidCurve &) = default;

   private:
    real_type m_x0{ 0 };
    real_type m_y0{ 0 };
    real_type m_theta0{ 0 };
    real_type m_kappa0{ 0 };
    real_type m_dkappa{ 0 };
    real_type m_length{ 0 };
  };

}  // namespace clothoids
