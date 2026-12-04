/// @file
/// @brief Small value types shared by the whole library.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string_view>

#include "clothoids/config.hpp"
#include "clothoids/fwd.hpp"

namespace clothoids {

  /// @defgroup types Basic types
  /// @brief Points, curve states, intervals, boxes, closest points, intersections and the status of the operations that
  /// can fail.
  ///
  /// Results are returned by value in named structs instead of being written into output reference arguments, so every
  /// quantity has one name across the API.
  /// @{

  /// @brief A point or a vector of the plane.
  struct Vec2 {
    real_type x{ 0 };  ///< x component.
    real_type y{ 0 };  ///< y component.

    /// @brief Exact comparison of the components.
    friend bool operator==(const Vec2 &, const Vec2 &) noexcept = default;
  };

  /// @brief A point with a tangent angle: an end of a G1 Hermite problem, or the state of a vehicle.
  struct Pose {
    real_type x{ 0 };      ///< x coordinate of the point.
    real_type y{ 0 };      ///< y coordinate of the point.
    real_type theta{ 0 };  ///< Tangent angle, in radians.

    /// @brief Exact comparison of the components.
    friend bool operator==(const Pose &, const Pose &) noexcept = default;
  };

  /// @brief Tangent angle and curvature prescribed at an end of a curve through given points.
  struct EndCondition {
    real_type theta{ 0 };  ///< Tangent angle, in radians.
    real_type kappa{ 0 };  ///< Curvature, positive when the curve turns left.

    /// @brief Exact comparison of the components.
    friend bool operator==(const EndCondition &, const EndCondition &) noexcept = default;
  };

  /// @brief Position, tangent angle and curvature of a curve at one abscissa.
  ///
  /// It is also the datum of each end of a G2 Hermite problem (see @ref g2_hermite).
  struct CurveState {
    real_type x{ 0 };      ///< x coordinate of the point.
    real_type y{ 0 };      ///< y coordinate of the point.
    real_type theta{ 0 };  ///< Tangent angle, in radians.
    real_type kappa{ 0 };  ///< Curvature, positive when the curve turns left.

    /// @brief Exact comparison of the components.
    friend bool operator==(const CurveState &, const CurveState &) noexcept = default;
  };

  /// @brief Closed interval [min, max].
  struct Interval {
    real_type min{ 0 };  ///< Lower bound.
    real_type max{ 0 };  ///< Upper bound.

    /// @brief Width of the interval, max - min.
    [[nodiscard]] real_type width() const noexcept;
  };

  /// @brief Axis-aligned box [x_min, x_max] x [y_min, y_max]; the default box is empty (+inf minima, -inf maxima).
  struct BoundingBox {
    real_type x_min{ std::numeric_limits<real_type>::infinity() };   ///< Smallest x.
    real_type y_min{ std::numeric_limits<real_type>::infinity() };   ///< Smallest y.
    real_type x_max{ -std::numeric_limits<real_type>::infinity() };  ///< Largest x.
    real_type y_max{ -std::numeric_limits<real_type>::infinity() };  ///< Largest y.

    /// @brief True when the box contains no point.
    [[nodiscard]] bool empty() const noexcept;

    /// @brief Distance of a point from the box: 0 inside, +inf for an empty box.
    /// @param x x coordinate of the point.
    /// @param y y coordinate of the point.
    [[nodiscard]] real_type distance(real_type x, real_type y) const noexcept;

    /// @brief Exact comparison of the bounds.
    friend bool operator==(const BoundingBox &, const BoundingBox &) noexcept = default;
  };

  /// @brief Outcome of every operation that can fail: the library reports errors through it instead of throwing.
  enum class [[nodiscard]] Status : std::uint8_t {
    ok = 0,             ///< Success.
    invalid_input,      ///< Invalid data, e.g. coincident points, too few points, zero curvature.
    not_converged,      ///< The iterative solver hit the iteration limit.
    singular,           ///< Singular linear system.
    out_of_range,       ///< The solution exists but is not admissible.
    capacity_exceeded,  ///< A fixed capacity list or a workspace is too small.
    out_of_memory,      ///< A heap allocation of ClothoidList failed.
    io_error,           ///< Reading or writing a stream failed (see @ref io).
  };

  /// @brief Name of a status.
  /// @param s The status.
  /// @return The name of the enumerator, e.g. "not_converged".
  [[nodiscard]] std::string_view to_string(Status s) noexcept;

  /// @brief True when a status is Status::ok: `if (!ok(path.build_G2(x, y, 0.0, 0.0))) { ... }`.
  ///
  /// Found by argument-dependent lookup, so it needs no namespace prefix; the result structs have the same test as
  /// their member ok().
  /// @param s The status.
  [[nodiscard]] constexpr bool ok(Status s) noexcept;

  /// @brief Point of a curve, or of one of its offset curves, closest to a query point q.
  ///
  /// When the projection is orthogonal q = point + t n(s), where n(s) is the unit normal of the curve at s: the left
  /// one with the ISO convention, the right one with the SAE convention. Then t is the signed distance of q from the
  /// (offset) curve, and the curve with offset `offset + t` passes through q.
  struct ClosestPoint {
    Status status{ Status::ok };  ///< Status::not_converged: an iteration hit its limit, s is the best estimate.
    Vec2 point{};                 ///< Closest point of the (offset) curve.
    real_type s{ 0 };             ///< Arc length abscissa of the closest point.
    real_type t{ 0 };             ///< Signed distance of q from the (offset) curve, along the normal at s.
    real_type distance{ 0 };      ///< Distance |q - point|.
    std::size_t segment{ 0 };     ///< Index of the segment of a list containing the point; 0 for a single curve.
    bool orthogonal{ false };  ///< False when the closest point is an end of the curve or of the range of the search,
                               ///< or a cusp of the offset curve, and q is not on the normal there.

    /// @brief True when status is Status::ok.
    [[nodiscard]] bool ok() const noexcept;
  };

  /// @brief A point common to two curves, or to their offset curves, or a stretch they share.
  ///
  /// For a crossing or a tangent contact (overlap false) s1_end == s1 and s2_end == s2. Where the two curves coincide
  /// along a stretch (overlap true), e.g. two lists with a segment in common, the stretch goes from (s1, s2) to
  /// (s1_end, s2_end), with s1 < s1_end; s2_end < s2 when the curves run in opposite directions.
  struct Intersection {
    real_type s1{ 0 };          ///< Abscissa on the first curve: of the list for a list.
    real_type s2{ 0 };          ///< Abscissa on the second curve.
    Vec2 point{};               ///< The point, on the first (offset) curve at s1.
    std::size_t segment1{ 0 };  ///< Segment of the first list containing s1; 0 for a single curve.
    std::size_t segment2{ 0 };  ///< Segment of the second list containing s2; 0 for a single curve.
    bool overlap{ false };      ///< True for a stretch shared by the two curves.
    real_type s1_end{ 0 };      ///< End of the shared stretch on the first curve; s1 for a point.
    real_type s2_end{ 0 };      ///< End of the shared stretch on the second curve; s2 for a point.
  };

  /// @brief Outcome of the intersection of two curves, see ClothoidCurve::intersect().
  struct IntersectionResult {
    /// Status::capacity_exceeded when the output is too small: the first intersections found are written.
    Status status{ Status::ok };
    /// Number of intersections written to the output. With Status::capacity_exceeded, the number of places that
    /// hold them all: those found before the pieces of a shared stretch are joined and the points found twice are
    /// removed, so a second call with count places returns them all (and possibly fewer than count).
    std::size_t count{ 0 };

    /// @brief True when status is Status::ok.
    [[nodiscard]] bool ok() const noexcept;
  };

  /// @brief Outcome of the sampling of a curve, see ClothoidCurve::sample().
  struct SampleResult {
    /// Status::capacity_exceeded when the output is too small: the first abscissae are written;
    /// Status::invalid_input when a bound of the steps is not positive, and nothing is written.
    Status status{ Status::ok };
    /// Number of abscissae of the sampling, also when they do not fit in the output.
    std::size_t count{ 0 };

    /// @brief True when status is Status::ok.
    [[nodiscard]] bool ok() const noexcept;
  };

  /// @}

  // -- Inline definitions ---------------------------------------------------------------------------------------------

  constexpr bool ok(Status s) noexcept {
    return s == Status::ok;
  }

  inline real_type Interval::width() const noexcept {
    return max - min;
  }

  inline bool BoundingBox::empty() const noexcept {
    return !(x_min <= x_max && y_min <= y_max);
  }

  inline real_type BoundingBox::distance(real_type x, real_type y) const noexcept {
    const real_type dx = std::max({ x_min - x, real_type{ 0 }, x - x_max });
    const real_type dy = std::max({ y_min - y, real_type{ 0 }, y - y_max });
    return std::hypot(dx, dy);
  }

  inline bool ClosestPoint::ok() const noexcept {
    return status == Status::ok;
  }

  inline bool IntersectionResult::ok() const noexcept {
    return status == Status::ok;
  }

  inline bool SampleResult::ok() const noexcept {
    return status == Status::ok;
  }

}  // namespace clothoids
