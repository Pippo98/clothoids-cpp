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

#include "clothoids/config.hpp"
#include "clothoids/types.hpp"

namespace clothoids {

  class ClothoidCurve {
   public:
    ClothoidCurve() noexcept = default;
    ClothoidCurve(real_type x0,
                  real_type y0,
                  real_type theta0,
                  real_type kappa0,
                  real_type dkappa,
                  real_type length) noexcept;

    // -- parameters -----------------------------------------------------------

    [[nodiscard]] real_type x_begin() const noexcept;
    [[nodiscard]] real_type y_begin() const noexcept;
    [[nodiscard]] real_type theta_begin() const noexcept;
    [[nodiscard]] real_type kappa_begin() const noexcept;
    [[nodiscard]] real_type dkappa() const noexcept;
    [[nodiscard]] real_type length() const noexcept;

    [[nodiscard]] Vec2 begin_point() const noexcept;
    [[nodiscard]] Vec2 end_point() const noexcept;
    [[nodiscard]] real_type x_end() const noexcept;
    [[nodiscard]] real_type y_end() const noexcept;
    [[nodiscard]] real_type theta_end() const noexcept;
    [[nodiscard]] real_type kappa_end() const noexcept;
    [[nodiscard]] CurveState state_begin() const noexcept;
    [[nodiscard]] CurveState state_end() const noexcept;

    // -- angle and curvature
    // ----------------------------------------------------

    // theta(s) - theta0
    [[nodiscard]] real_type delta_theta(real_type s) const noexcept;
    [[nodiscard]] real_type theta(real_type s) const noexcept;
    [[nodiscard]] real_type theta_D(real_type s) const noexcept;   // kappa(s)
    [[nodiscard]] real_type theta_DD(real_type s) const noexcept;  // dkappa
    [[nodiscard]] real_type kappa(real_type s) const noexcept;
    [[nodiscard]] real_type kappa_D(real_type s) const noexcept;   // dkappa

    // -- position and derivatives
    // -----------------------------------------------

    [[nodiscard]] Vec2 eval(real_type s) const noexcept;
    [[nodiscard]] real_type X(real_type s) const noexcept;
    [[nodiscard]] real_type Y(real_type s) const noexcept;
    // First derivative of the position: the unit tangent.
    [[nodiscard]] Vec2 eval_D(real_type s) const noexcept;
    [[nodiscard]] Vec2 eval_DD(real_type s) const noexcept;
    [[nodiscard]] Vec2 eval_DDD(real_type s) const noexcept;

    [[nodiscard]] Vec2 tangent(real_type s) const noexcept;
    // Left (ISO) unit normal.
    [[nodiscard]] Vec2 normal(real_type s) const noexcept;

    // Position, angle and curvature at once (one Fresnel evaluation).
    [[nodiscard]] CurveState state(real_type s) const noexcept;

    // -- offset curve (ISO) ---------------------------------------------------

    [[nodiscard]] Vec2 eval_ISO(real_type s, real_type offset) const noexcept;
    [[nodiscard]] Vec2 eval_ISO_D(real_type s, real_type offset) const noexcept;
    [[nodiscard]] Vec2 eval_ISO_DD(real_type s,
                                   real_type offset) const noexcept;
    [[nodiscard]] Vec2 eval_ISO_DDD(real_type s,
                                    real_type offset) const noexcept;

    // -- integral quantities
    // ------------------------------------------------------

    // int_0^L kappa(s)^2 ds
    [[nodiscard]] real_type integral_curvature2() const noexcept;
    // int_0^L |jerk|^2 ds = int_0^L kappa'(s)^2 + kappa(s)^4 ds
    [[nodiscard]] real_type integral_jerk2() const noexcept;
    // int_0^L |snap|^2 ds = int_0^L kappa(s)^6 + 9 kappa(s)^2 kappa'(s)^2 ds
    [[nodiscard]] real_type integral_snap2() const noexcept;

    // Range of theta(s) on [0, L] (absolute angles).
    [[nodiscard]] Interval theta_range() const noexcept;
    // Range of kappa(s) on [0, L].
    [[nodiscard]] Interval kappa_range() const noexcept;
    // int_0^L |kappa(s)| ds
    [[nodiscard]] real_type theta_total_variation() const noexcept;
    // int_0^L |kappa'(s)| ds
    [[nodiscard]] real_type kappa_total_variation() const noexcept;

    // -- transformations ------------------------------------------------------

    void translate(real_type dx, real_type dy) noexcept;
    // Rotate by `angle` around (cx, cy).
    void rotate(real_type angle, real_type cx, real_type cy) noexcept;
    // Scale by `factor` > 0 around the initial point.
    void scale(real_type factor) noexcept;
    // Move the initial point to (x0, y0) keeping the shape.
    void change_origin(real_type x0, real_type y0) noexcept;
    // Traverse the curve in the opposite direction; theta0 of the reversed
    // curve is in [-pi, pi].
    void reverse() noexcept;
    // Keep the part between the abscissas s_begin < s_end.
    void trim(real_type s_begin, real_type s_end) noexcept;
    // Move the abscissa origin to s0 (any real value, the curve is extended
    // analytically) and set the length to `length`.
    void change_curvilinear_origin(real_type s0, real_type length) noexcept;

    friend bool operator==(const ClothoidCurve &,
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
