/// @file
/// @brief Segments, circle arcs and biarcs: the clothoids with constant curvature.
#pragma once

#include <array>

#include "clothoids/clothoid_curve.hpp"
#include "clothoids/config.hpp"
#include "clothoids/types.hpp"

namespace clothoids {

  /// @defgroup arcs Segments, circle arcs and biarcs
  /// @brief Builders of the clothoids with constant curvature (dkappa = 0): segments, circle arcs, and pairs of circle
  /// arcs joining two points with assigned tangents (biarcs).
  ///
  /// They replace the LineSegment, CircleArc and Biarc classes of the original library: the results are ordinary
  /// ClothoidCurve objects, so every operation of the curves (offsets, closest point, intersections, lists) applies to
  /// them. A list of biarcs is a ClothoidList, see ClothoidListBase::build_biarc_G1().
  ///
  /// E. Bertolazzi, M. Frego, "A note on robust biarc computation", Computer-Aided Design and Applications, 16(5),
  /// 2019. https://doi.org/10.14733/cadaps.2019.822-835
  /// @{

  /// @brief Result of a builder of a segment or of a circle arc.
  struct ArcResult {
    Status status{ Status::invalid_input };  ///< Outcome of the builder.
    ClothoidCurve curve{};                   ///< The segment or the circle arc, valid when ok().

    /// @brief True when status is Status::ok.
    [[nodiscard]] bool ok() const noexcept;
  };

  /// @brief Two circle arcs with a common tangent at the point where they meet.
  struct BiarcResult {
    Status status{ Status::invalid_input };   ///< Outcome of the builder.
    std::array<ClothoidCurve, 2> segments{};  ///< The arcs from the first to the last point, valid when ok().

    /// @brief True when status is Status::ok.
    [[nodiscard]] bool ok() const noexcept;

    /// @brief Sum of the lengths of the two arcs.
    [[nodiscard]] real_type length() const noexcept;

    /// @brief The point where the arcs meet, with the common angle and the curvature of the second arc.
    [[nodiscard]] CurveState state_middle() const noexcept;
  };

  /// @name Segments and circle arcs
  /// @{

  /// @brief The segment from (x0, y0) to (x1, y1).
  /// @param x0 x coordinate of the initial point.
  /// @param y0 y coordinate of the initial point.
  /// @param x1 x coordinate of the final point.
  /// @param y1 y coordinate of the final point.
  /// @return The segment; the status is Status::invalid_input when the points coincide or are not finite.
  [[nodiscard]] ArcResult build_segment(real_type x0, real_type y0, real_type x1, real_type y1) noexcept;

  /// @brief The circle arc from (x0, y0) with angle theta0 to (x1, y1): G1 Hermite interpolation with one end angle.
  ///
  /// The arc turns by twice the angle between theta0 and the chord, taken in [-pi, pi]: it is a segment when the
  /// chord has the direction theta0.
  /// @param x0 x coordinate of the initial point.
  /// @param y0 y coordinate of the initial point.
  /// @param theta0 Initial tangent angle, in radians.
  /// @param x1 x coordinate of the final point.
  /// @param y1 y coordinate of the final point.
  /// @return The arc; the status is Status::invalid_input when the points coincide or the final point is behind the
  ///         initial one, on the line of theta0 (no circle passes there with that tangent).
  [[nodiscard]] ArcResult build_arc_G1(real_type x0,
                                       real_type y0,
                                       real_type theta0,
                                       real_type x1,
                                       real_type y1) noexcept;

  /// @brief The circle arc from (x0, y0) through (x1, y1) to (x2, y2).
  /// @param x0 x coordinate of the initial point.
  /// @param y0 y coordinate of the initial point.
  /// @param x1 x coordinate of the intermediate point.
  /// @param y1 y coordinate of the intermediate point.
  /// @param x2 x coordinate of the final point.
  /// @param y2 y coordinate of the final point.
  /// @return The arc, a segment when the points are aligned in this order; the status is Status::invalid_input when
  ///         two points coincide or the points are aligned in another order.
  [[nodiscard]] ArcResult build_arc_3P(real_type x0,
                                       real_type y0,
                                       real_type x1,
                                       real_type y1,
                                       real_type x2,
                                       real_type y2) noexcept;

  /// @}

  /// @name Biarcs
  /// @{

  /// @brief The biarc from (x0, y0) with angle theta0 to (x1, y1) with angle theta1: G1 Hermite interpolation with two
  /// circle arcs.
  ///
  /// Among the biarcs joining the two states, the one whose arcs meet on the bisector of the end tangents is taken;
  /// the end angles are reduced to [-pi, pi] with respect to the chord, so each arc turns by at most 2 pi.
  /// @param x0 x coordinate of the initial point.
  /// @param y0 y coordinate of the initial point.
  /// @param theta0 Initial tangent angle, in radians.
  /// @param x1 x coordinate of the final point.
  /// @param y1 y coordinate of the final point.
  /// @param theta1 Final tangent angle, in radians.
  /// @return The two arcs; the status is Status::invalid_input when the points coincide or an arc would have zero
  ///         length.
  [[nodiscard]] BiarcResult build_biarc(real_type x0,
                                        real_type y0,
                                        real_type theta0,
                                        real_type x1,
                                        real_type y1,
                                        real_type theta1) noexcept;

  /// @brief The biarc from (x0, y0) through (x1, y1) to (x2, y2) that meets at the middle point and minimizes a
  /// measure of its bending (see three_point_angles()).
  ///
  /// X. Yang, G. Wang, "Planar point set fairing and fitting by arc splines", Computer-Aided Design, 33, 2001.
  /// @param x0 x coordinate of the initial point.
  /// @param y0 y coordinate of the initial point.
  /// @param x1 x coordinate of the middle point, where the arcs meet.
  /// @param y1 y coordinate of the middle point.
  /// @param x2 x coordinate of the final point.
  /// @param y2 y coordinate of the final point.
  /// @return The two arcs; the status is Status::invalid_input when two consecutive points coincide,
  ///         Status::not_converged when the Halley iterations of three_point_angles() do not converge.
  [[nodiscard]] BiarcResult build_biarc_3P(real_type x0,
                                           real_type y0,
                                           real_type x1,
                                           real_type y1,
                                           real_type x2,
                                           real_type y2) noexcept;

  /// @}

  /// @}

  // -- Inline definitions ---------------------------------------------------------------------------------------------

  inline bool ArcResult::ok() const noexcept {
    return status == Status::ok;
  }

  inline bool BiarcResult::ok() const noexcept {
    return status == Status::ok;
  }

  inline real_type BiarcResult::length() const noexcept {
    return segments[0].length() + segments[1].length();
  }

  inline CurveState BiarcResult::state_middle() const noexcept {
    return segments[1].state_begin();
  }

}  // namespace clothoids
