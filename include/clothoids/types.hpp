/// @file
/// @brief Small value types shared by the whole library.
#pragma once

#include <cstdint>
#include <string_view>

#include "clothoids/config.hpp"
#include "clothoids/fwd.hpp"

namespace clothoids {

  /// @defgroup types Basic types
  /// @brief Points, curve states, intervals and the status of the operations that can fail.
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

  /// @brief Outcome of every operation that can fail: the library reports errors through it instead of throwing.
  enum class Status : std::uint8_t {
    ok = 0,             ///< Success.
    invalid_input,      ///< Invalid data, e.g. coincident points, too few points, zero curvature.
    not_converged,      ///< The iterative solver hit the iteration limit.
    singular,           ///< Singular linear system.
    out_of_range,       ///< The solution exists but is not admissible.
    capacity_exceeded,  ///< A fixed capacity list or a workspace is too small.
    out_of_memory,      ///< A heap allocation of ClothoidList failed.
  };

  /// @brief Name of a status.
  /// @param s The status.
  /// @return The name of the enumerator, e.g. "not_converged".
  [[nodiscard]] std::string_view to_string(Status s) noexcept;

  /// @}

}  // namespace clothoids
