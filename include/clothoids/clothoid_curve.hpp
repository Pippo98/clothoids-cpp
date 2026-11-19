/// @file
/// @brief A single clothoid arc.
#pragma once

#include <cmath>
#include <span>

#include "clothoids/config.hpp"
#include "clothoids/types.hpp"

namespace clothoids {

  /// @defgroup curve Clothoid curve
  /// @brief A single clothoid arc, parametrized by arc length.
  ///
  /// @verbatim
  ///   theta(s) = theta0 + kappa0 s + dkappa s^2 / 2
  ///   kappa(s) = kappa0 + dkappa s
  ///   x(s)     = x0 + int_0^s cos(theta(t)) dt
  ///   y(s)     = y0 + int_0^s sin(theta(t)) dt
  /// @endverbatim
  ///
  /// with 0 <= s <= length. dkappa = 0 gives a circle arc, kappa0 = dkappa = 0 a segment.
  ///
  /// Offset curves come in two conventions: with ISO a positive offset is on the left of the curve, along the normal
  /// (-sin(theta), cos(theta)); with SAE it is on the right. The `_SAE` functions are the `_ISO` ones with the sign of
  /// the offset flipped.
  /// @{

  /// @brief A clothoid arc: a trivially copyable value type of six numbers.
  ///
  /// The functions of an abscissa s accept any real s: outside [0, length()] the arc is extended analytically.
  class ClothoidCurve {
   public:
    /// @name Construction and comparison
    /// @{

    /// @brief Degenerate arc of zero length at the origin, with zero angle and curvature.
    ClothoidCurve() noexcept = default;

    /// @brief Arc with the given parameters.
    /// @param x0 x coordinate of the initial point.
    /// @param y0 y coordinate of the initial point.
    /// @param theta0 Initial tangent angle, in radians.
    /// @param kappa0 Initial curvature.
    /// @param dkappa Derivative of the curvature with respect to the arc length (constant).
    /// @param length Length of the arc.
    /// @pre length >= 0.
    ClothoidCurve(real_type x0,
                  real_type y0,
                  real_type theta0,
                  real_type kappa0,
                  real_type dkappa,
                  real_type length) noexcept;

    /// @brief Exact comparison of the six parameters.
    friend bool operator==(const ClothoidCurve &, const ClothoidCurve &) noexcept = default;

    /// @}

    /// @name Parameters
    /// @{

    /// @brief x coordinate of the initial point.
    [[nodiscard]] real_type x_begin() const noexcept;

    /// @brief y coordinate of the initial point.
    [[nodiscard]] real_type y_begin() const noexcept;

    /// @brief Initial tangent angle theta(0).
    [[nodiscard]] real_type theta_begin() const noexcept;

    /// @brief Initial curvature kappa(0).
    [[nodiscard]] real_type kappa_begin() const noexcept;

    /// @brief Derivative of the curvature with respect to the arc length, constant along the arc.
    [[nodiscard]] real_type dkappa() const noexcept;

    /// @brief Length of the arc.
    [[nodiscard]] real_type length() const noexcept;

    /// @}

    /// @name Initial and final state
    /// @{

    /// @brief Initial point.
    [[nodiscard]] Vec2 begin_point() const noexcept;

    /// @brief Final point, eval(length()).
    [[nodiscard]] Vec2 end_point() const noexcept;

    /// @brief Position, angle and curvature at the initial point.
    [[nodiscard]] CurveState state_begin() const noexcept;

    /// @brief Position, angle and curvature at the final point, state(length()).
    [[nodiscard]] CurveState state_end() const noexcept;

    /// @brief x coordinate of the final point.
    [[nodiscard]] real_type x_end() const noexcept;

    /// @brief y coordinate of the final point.
    [[nodiscard]] real_type y_end() const noexcept;

    /// @brief Final tangent angle theta(length()).
    [[nodiscard]] real_type theta_end() const noexcept;

    /// @brief Final curvature kappa(length()).
    [[nodiscard]] real_type kappa_end() const noexcept;

    /// @}

    /// @name Angle and curvature
    /// @{

    /// @brief Tangent angle theta(s) = theta0 + kappa0 s + dkappa s^2 / 2.
    /// @param s Arc length abscissa.
    [[nodiscard]] real_type theta(real_type s) const noexcept;

    /// @brief Angle variation from the initial point, theta(s) - theta0.
    /// @param s Arc length abscissa.
    [[nodiscard]] real_type delta_theta(real_type s) const noexcept;

    /// @brief First derivative of the angle, equal to the curvature kappa(s).
    /// @param s Arc length abscissa.
    [[nodiscard]] real_type theta_D(real_type s) const noexcept;

    /// @brief Second derivative of the angle, equal to dkappa.
    /// @param s Arc length abscissa (not used: the value is constant).
    [[nodiscard]] real_type theta_DD(real_type s) const noexcept;

    /// @brief Curvature kappa(s) = kappa0 + dkappa s.
    /// @param s Arc length abscissa.
    [[nodiscard]] real_type kappa(real_type s) const noexcept;

    /// @brief Derivative of the curvature, equal to dkappa.
    /// @param s Arc length abscissa (not used: the value is constant).
    [[nodiscard]] real_type kappa_D(real_type s) const noexcept;

    /// @}

    /// @name Position and derivatives
    /// @{

    /// @brief Point at an abscissa.
    /// @param s Arc length abscissa.
    [[nodiscard]] Vec2 eval(real_type s) const noexcept;

    /// @brief x coordinate of the point at an abscissa.
    /// @param s Arc length abscissa.
    [[nodiscard]] real_type X(real_type s) const noexcept;

    /// @brief y coordinate of the point at an abscissa.
    /// @param s Arc length abscissa.
    [[nodiscard]] real_type Y(real_type s) const noexcept;

    /// @brief First derivative of the position: the unit tangent (cos(theta(s)), sin(theta(s))).
    /// @param s Arc length abscissa.
    [[nodiscard]] Vec2 eval_D(real_type s) const noexcept;

    /// @brief Second derivative of the position: kappa(s) times the left normal.
    /// @param s Arc length abscissa.
    [[nodiscard]] Vec2 eval_DD(real_type s) const noexcept;

    /// @brief Third derivative of the position.
    /// @param s Arc length abscissa.
    [[nodiscard]] Vec2 eval_DDD(real_type s) const noexcept;

    /// @brief Unit tangent, the same as eval_D().
    /// @param s Arc length abscissa.
    [[nodiscard]] Vec2 tangent(real_type s) const noexcept;

    /// @brief Left (ISO) unit normal (-sin(theta(s)), cos(theta(s))).
    /// @param s Arc length abscissa.
    [[nodiscard]] Vec2 normal(real_type s) const noexcept;

    /// @brief Position, angle and curvature at once, with one Fresnel evaluation.
    /// @param s Arc length abscissa.
    [[nodiscard]] CurveState state(real_type s) const noexcept;

    /// @}

    /// @name Offset curve (ISO)
    /// @{

    /// @brief Point of the offset curve, eval(s) + offset normal(s).
    /// @param s Arc length abscissa of the curve.
    /// @param offset Signed distance from the curve, positive on the left.
    [[nodiscard]] Vec2 eval_ISO(real_type s, real_type offset) const noexcept;

    /// @brief First derivative of the offset curve with respect to s.
    /// @param s Arc length abscissa of the curve.
    /// @param offset Signed distance from the curve, positive on the left.
    [[nodiscard]] Vec2 eval_ISO_D(real_type s, real_type offset) const noexcept;

    /// @brief Second derivative of the offset curve with respect to s.
    /// @param s Arc length abscissa of the curve.
    /// @param offset Signed distance from the curve, positive on the left.
    [[nodiscard]] Vec2 eval_ISO_DD(real_type s, real_type offset) const noexcept;

    /// @brief Third derivative of the offset curve with respect to s.
    /// @param s Arc length abscissa of the curve.
    /// @param offset Signed distance from the curve, positive on the left.
    [[nodiscard]] Vec2 eval_ISO_DDD(real_type s, real_type offset) const noexcept;

    /// @brief Point, angle and curvature of the offset curve.
    ///
    /// The offset curve is parallel to the arc: its angle is theta(s) and its curvature kappa(s) / (1 - offset
    /// kappa(s)), both taken along the direction of the arc. Past a cusp (offset kappa(s) > 1) the offset curve runs
    /// backwards and the curvature changes sign; at the cusp it is infinite.
    /// @param s Arc length abscissa of the curve.
    /// @param offset Signed distance from the curve, positive on the left.
    [[nodiscard]] CurveState state_ISO(real_type s, real_type offset) const noexcept;

    /// @brief Length of the offset curve, int_0^L |1 - offset kappa(s)| ds; the two sides of a cusp are added.
    /// @param offset Signed distance from the curve, positive on the left.
    [[nodiscard]] real_type length_ISO(real_type offset) const noexcept;

    /// @}

    /// @name Offset curve (SAE)
    /// @{

    /// @brief Point of the offset curve, eval(s) - offset normal(s).
    /// @param s Arc length abscissa of the curve.
    /// @param offset Signed distance from the curve, positive on the right.
    [[nodiscard]] Vec2 eval_SAE(real_type s, real_type offset) const noexcept;

    /// @brief First derivative of the offset curve with respect to s.
    /// @param s Arc length abscissa of the curve.
    /// @param offset Signed distance from the curve, positive on the right.
    [[nodiscard]] Vec2 eval_SAE_D(real_type s, real_type offset) const noexcept;

    /// @brief Second derivative of the offset curve with respect to s.
    /// @param s Arc length abscissa of the curve.
    /// @param offset Signed distance from the curve, positive on the right.
    [[nodiscard]] Vec2 eval_SAE_DD(real_type s, real_type offset) const noexcept;

    /// @brief Third derivative of the offset curve with respect to s.
    /// @param s Arc length abscissa of the curve.
    /// @param offset Signed distance from the curve, positive on the right.
    [[nodiscard]] Vec2 eval_SAE_DDD(real_type s, real_type offset) const noexcept;

    /// @brief Point, angle and curvature of the offset curve, see state_ISO().
    /// @param s Arc length abscissa of the curve.
    /// @param offset Signed distance from the curve, positive on the right.
    [[nodiscard]] CurveState state_SAE(real_type s, real_type offset) const noexcept;

    /// @brief Length of the offset curve, see length_ISO().
    /// @param offset Signed distance from the curve, positive on the right.
    [[nodiscard]] real_type length_SAE(real_type offset) const noexcept;

    /// @}

    /// @name Closest point
    /// The point of the arc, or of an offset curve, at minimum distance from a query point q. With offset 0 the
    /// algorithm is that of E. Bertolazzi, M. Frego, "Point-clothoid distance and projection computation", SIAM J.
    /// Sci. Comput. 41(5), 2019; with an offset, an osculating circle iteration on pieces of the arc that turn by a
    /// small angle, found by halving the arc. Neither cost grows with the number of turns. The offset curve has a cusp
    /// where offset kappa(s) = 1 (ISO): it stops there and turns back, and the cusp can be the closest point with q off
    /// its normal (orthogonal false).
    /// @{

    /// @brief Closest point of the offset curve eval_ISO(s, offset), s in [0, length()].
    /// @param qx x coordinate of the query point.
    /// @param qy y coordinate of the query point.
    /// @param offset Signed distance of the offset curve from the arc, positive on the left.
    /// @return The closest point; t is the distance from the offset curve along the left normal.
    [[nodiscard]] ClosestPoint closest_point_ISO(real_type qx, real_type qy, real_type offset = 0) const noexcept;

    /// @brief Closest point of the offset curve eval_SAE(s, offset), s in [0, length()].
    /// @param qx x coordinate of the query point.
    /// @param qy y coordinate of the query point.
    /// @param offset Signed distance of the offset curve from the arc, positive on the right.
    /// @return The closest point; t is the distance from the offset curve along the right normal.
    [[nodiscard]] ClosestPoint closest_point_SAE(real_type qx, real_type qy, real_type offset = 0) const noexcept;

    /// @}

    /// @name Intersections
    /// The points common to this arc and another one, or to their offset curves: crossings, tangent contacts, and the
    /// stretches where the two curves coincide (Intersection::overlap). Each arc is cut where its offset curve has a
    /// cusp or an inflection point, the pieces are halved down to those that turn by at most 15 degrees, which lie in
    /// a box around their chord, and the pairs of pieces whose boxes overlap are solved: by the Newton method when
    /// their directions cannot be parallel (then they cross at most once), else by halving them further. Points
    /// closer than 1e-10 times the size of the curves (their largest coordinate or length, at least 1) are common.
    /// Nothing is allocated; the search uses about 10 KB of stack.
    /// @{

    /// @brief Intersections of the offset curves eval_ISO(s, offset) and other.eval_ISO(t, other_offset).
    /// @param other The other arc.
    /// @param out Where the intersections are written, sorted by s1 and then s2; s1 is on this arc, s2 on @p other.
    /// @param offset Offset of this arc, positive on the left.
    /// @param other_offset Offset of the other arc, positive on the left.
    /// @return The number of intersections; Status::capacity_exceeded when they do not fit in @p out.
    [[nodiscard]] IntersectionResult intersect_ISO(const ClothoidCurve &other,
                                                   std::span<Intersection> out,
                                                   real_type offset       = 0,
                                                   real_type other_offset = 0) const noexcept;

    /// @brief As intersect_ISO(), with the offsets positive on the right.
    /// @param other The other arc.
    /// @param out Where the intersections are written.
    /// @param offset Offset of this arc, positive on the right.
    /// @param other_offset Offset of the other arc, positive on the right.
    /// @return As intersect_ISO().
    [[nodiscard]] IntersectionResult intersect_SAE(const ClothoidCurve &other,
                                                   std::span<Intersection> out,
                                                   real_type offset       = 0,
                                                   real_type other_offset = 0) const noexcept;

    /// @brief True when the offset curves of intersect_ISO() have a point in common; it stops at the first one.
    /// @param other The other arc.
    /// @param offset Offset of this arc, positive on the left.
    /// @param other_offset Offset of the other arc, positive on the left.
    [[nodiscard]] bool collision_ISO(const ClothoidCurve &other,
                                     real_type offset       = 0,
                                     real_type other_offset = 0) const noexcept;

    /// @brief As collision_ISO(), with the offsets positive on the right.
    /// @param other The other arc.
    /// @param offset Offset of this arc, positive on the right.
    /// @param other_offset Offset of the other arc, positive on the right.
    [[nodiscard]] bool collision_SAE(const ClothoidCurve &other,
                                     real_type offset       = 0,
                                     real_type other_offset = 0) const noexcept;

    /// @}

    /// @name Bounding box
    /// @{

    /// @brief Smallest axis-aligned box containing the arc: its end points and the points where the tangent is
    /// horizontal or vertical.
    [[nodiscard]] BoundingBox bounding_box() const noexcept;

    /// @brief Smallest axis-aligned box containing the offset curve: its end points, its cusps and the points where
    /// the tangent is horizontal or vertical.
    /// @param offset Signed distance of the offset curve from the arc, positive on the left.
    [[nodiscard]] BoundingBox bounding_box_ISO(real_type offset) const noexcept;

    /// @brief As bounding_box_ISO(), with the offset positive on the right.
    /// @param offset Signed distance of the offset curve from the arc, positive on the right.
    [[nodiscard]] BoundingBox bounding_box_SAE(real_type offset) const noexcept;

    /// @}

    /// @name Sampling
    /// Abscissae for drawing the arc, or an offset curve, as a polyline: from 0 to length(), with the inflection point
    /// and the cusps of the offset curve among them. Between two consecutive abscissae the tangent turns by at most
    /// max_angle and the (offset) curve is at most max_length long; either bound can be infinite. The abscissae are
    /// written to @p out; when it is too small only the first ones are written, and the result tells how many there
    /// are, so that a second call with that room writes them all.
    /// @{

    /// @brief Abscissae of the offset curve eval_ISO(s, offset).
    /// @param max_angle Largest turn of the tangent between two consecutive abscissae, > 0.
    /// @param max_length Largest length of the (offset) curve between two consecutive abscissae, > 0.
    /// @param out Where the abscissae are written, increasing.
    /// @param offset Signed distance of the offset curve from the arc, positive on the left.
    /// @return The number of abscissae; Status::capacity_exceeded when they do not fit in @p out, Status::invalid_input
    ///         when a bound is not positive.
    [[nodiscard]] SampleResult sample_ISO(real_type max_angle,
                                          real_type max_length,
                                          std::span<real_type> out,
                                          real_type offset = 0) const noexcept;

    /// @brief As sample_ISO(), with the offset positive on the right.
    /// @param max_angle Largest turn of the tangent between two consecutive abscissae, > 0.
    /// @param max_length Largest length of the (offset) curve between two consecutive abscissae, > 0.
    /// @param out Where the abscissae are written, increasing.
    /// @param offset Signed distance of the offset curve from the arc, positive on the right.
    /// @return As sample_ISO().
    [[nodiscard]] SampleResult sample_SAE(real_type max_angle,
                                          real_type max_length,
                                          std::span<real_type> out,
                                          real_type offset = 0) const noexcept;

    /// @}

    /// @name Integral quantities
    /// @{

    /// @brief Integral of the squared curvature, int_0^L kappa(s)^2 ds.
    [[nodiscard]] real_type integral_curvature2() const noexcept;

    /// @brief Integral of the squared jerk, int_0^L kappa'(s)^2 + kappa(s)^4 ds.
    ///
    /// The jerk is the third derivative of the position, see eval_DDD().
    [[nodiscard]] real_type integral_jerk2() const noexcept;

    /// @brief Integral of the squared snap, int_0^L kappa(s)^6 + 9 kappa(s)^2 kappa'(s)^2 ds.
    ///
    /// The snap is the fourth derivative of the position.
    [[nodiscard]] real_type integral_snap2() const noexcept;

    /// @brief Range of the absolute angle theta(s) on [0, L].
    [[nodiscard]] Interval theta_range() const noexcept;

    /// @brief Range of the curvature kappa(s) on [0, L].
    [[nodiscard]] Interval kappa_range() const noexcept;

    /// @brief Total variation of the angle, int_0^L |kappa(s)| ds.
    [[nodiscard]] real_type theta_total_variation() const noexcept;

    /// @brief Total variation of the curvature, int_0^L |kappa'(s)| ds.
    [[nodiscard]] real_type kappa_total_variation() const noexcept;

    /// @}

    /// @name Transformations
    /// @{

    /// @brief Translates the arc by (dx, dy).
    /// @param dx Translation along x.
    /// @param dy Translation along y.
    void translate(real_type dx, real_type dy) noexcept;

    /// @brief Rotates the arc around a point.
    /// @param angle Rotation angle, in radians, counterclockwise.
    /// @param cx x coordinate of the center of rotation.
    /// @param cy y coordinate of the center of rotation.
    void rotate(real_type angle, real_type cx, real_type cy) noexcept;

    /// @brief Scales the arc around its initial point.
    /// @param factor Scale factor.
    /// @pre factor > 0.
    void scale(real_type factor) noexcept;

    /// @brief Moves the initial point keeping the shape of the arc.
    /// @param x0 New x coordinate of the initial point.
    /// @param y0 New y coordinate of the initial point.
    void change_origin(real_type x0, real_type y0) noexcept;

    /// @brief Traverses the arc in the opposite direction.
    ///
    /// The reversed arc starts at the old final point, with angle theta_end() + pi mapped to [-pi, pi] and curvature
    /// -kappa_end().
    void reverse() noexcept;

    /// @brief Keeps the part of the arc between two abscissae.
    /// @param s_begin Abscissa of the new initial point.
    /// @param s_end Abscissa of the new final point.
    /// @pre s_begin <= s_end.
    void trim(real_type s_begin, real_type s_end) noexcept;

    /// @brief Moves the origin of the abscissa and sets a new length.
    /// @param s0 Abscissa of the new initial point; any real value, the arc is extended analytically.
    /// @param length New length.
    /// @pre length >= 0.
    void change_curvilinear_origin(real_type s0, real_type length) noexcept;

    /// @}

   private:
    real_type m_x0{ 0 };
    real_type m_y0{ 0 };
    real_type m_theta0{ 0 };
    real_type m_kappa0{ 0 };
    real_type m_dkappa{ 0 };
    real_type m_length{ 0 };
  };

  /// @}

  // -- Inline definitions ---------------------------------------------------------------------------------------------

  inline ClothoidCurve::ClothoidCurve(real_type x0,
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

  inline real_type ClothoidCurve::x_begin() const noexcept {
    return m_x0;
  }

  inline real_type ClothoidCurve::y_begin() const noexcept {
    return m_y0;
  }

  inline real_type ClothoidCurve::theta_begin() const noexcept {
    return m_theta0;
  }

  inline real_type ClothoidCurve::kappa_begin() const noexcept {
    return m_kappa0;
  }

  inline real_type ClothoidCurve::dkappa() const noexcept {
    return m_dkappa;
  }

  inline real_type ClothoidCurve::length() const noexcept {
    return m_length;
  }

  inline Vec2 ClothoidCurve::begin_point() const noexcept {
    return { m_x0, m_y0 };
  }

  inline CurveState ClothoidCurve::state_begin() const noexcept {
    return { m_x0, m_y0, m_theta0, m_kappa0 };
  }

  inline real_type ClothoidCurve::theta_end() const noexcept {
    return theta(m_length);
  }

  inline real_type ClothoidCurve::kappa_end() const noexcept {
    return kappa(m_length);
  }

  inline real_type ClothoidCurve::theta(real_type s) const noexcept {
    return m_theta0 + delta_theta(s);
  }

  inline real_type ClothoidCurve::delta_theta(real_type s) const noexcept {
    return s * (m_kappa0 + 0.5 * s * m_dkappa);
  }

  inline real_type ClothoidCurve::theta_D(real_type s) const noexcept {
    return kappa(s);
  }

  inline real_type ClothoidCurve::theta_DD(real_type) const noexcept {
    return m_dkappa;
  }

  inline real_type ClothoidCurve::kappa(real_type s) const noexcept {
    return m_kappa0 + s * m_dkappa;
  }

  inline real_type ClothoidCurve::kappa_D(real_type) const noexcept {
    return m_dkappa;
  }

  inline Vec2 ClothoidCurve::eval_D(real_type s) const noexcept {
    const real_type th = theta(s);
    return { std::cos(th), std::sin(th) };
  }

  inline Vec2 ClothoidCurve::eval_DD(real_type s) const noexcept {
    const real_type th = theta(s);
    const real_type k  = kappa(s);
    return { -std::sin(th) * k, std::cos(th) * k };
  }

  inline Vec2 ClothoidCurve::eval_DDD(real_type s) const noexcept {
    const real_type th = theta(s);
    const real_type k  = kappa(s);
    const real_type c  = std::cos(th);
    const real_type sn = std::sin(th);
    const real_type k2 = k * k;
    return { -c * k2 - sn * m_dkappa, -sn * k2 + c * m_dkappa };
  }

  inline Vec2 ClothoidCurve::tangent(real_type s) const noexcept {
    return eval_D(s);
  }

  inline Vec2 ClothoidCurve::normal(real_type s) const noexcept {
    const real_type th = theta(s);
    return { -std::sin(th), std::cos(th) };
  }

  inline Vec2 ClothoidCurve::eval_ISO_D(real_type s, real_type offset) const noexcept {
    const real_type th    = theta(s);
    const real_type scale = 1 - offset * kappa(s);
    return { std::cos(th) * scale, std::sin(th) * scale };
  }

  inline Vec2 ClothoidCurve::eval_ISO_DD(real_type s, real_type offset) const noexcept {
    const real_type th = theta(s);
    const real_type k  = kappa(s);
    const real_type c  = std::cos(th);
    const real_type sn = std::sin(th);
    const real_type tn = k * (1 - k * offset);  // normal component
    const real_type tt = -offset * m_dkappa;    // tangent component
    return { -tn * sn + c * tt, tn * c + sn * tt };
  }

  inline Vec2 ClothoidCurve::eval_ISO_DDD(real_type s, real_type offset) const noexcept {
    const real_type th = theta(s);
    const real_type k  = kappa(s);
    const real_type c  = std::cos(th);
    const real_type sn = std::sin(th);
    const real_type tt = -k * k * (1 - k * offset);        // tangent component
    const real_type tn = m_dkappa * (1 - 3 * k * offset);  // normal component
    return { tt * c - tn * sn, tt * sn + tn * c };
  }

  inline Vec2 ClothoidCurve::eval_SAE_D(real_type s, real_type offset) const noexcept {
    return eval_ISO_D(s, -offset);
  }

  inline Vec2 ClothoidCurve::eval_SAE_DD(real_type s, real_type offset) const noexcept {
    return eval_ISO_DD(s, -offset);
  }

  inline Vec2 ClothoidCurve::eval_SAE_DDD(real_type s, real_type offset) const noexcept {
    return eval_ISO_DDD(s, -offset);
  }

}  // namespace clothoids
