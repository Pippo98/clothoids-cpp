/// @file
/// @brief Dubins paths: the shortest paths between two states with bounded curvature.
#pragma once

#include <array>
#include <cstdint>
#include <string_view>

#include "clothoids/clothoid_curve.hpp"
#include "clothoids/config.hpp"
#include "clothoids/g1.hpp"
#include "clothoids/types.hpp"

namespace clothoids {

  /// @defgroup dubins Dubins paths
  /// @brief The shortest path from a point with a heading to another one, with curvature at most k_max in absolute
  /// value: three circle arcs of curvature +-k_max or segments.
  ///
  /// L. E. Dubins, "On curves of minimal length with a constraint on average curvature, and with prescribed initial and
  /// terminal positions and tangents", American Journal of Mathematics, 79(3), 1957.
  /// https://doi.org/10.2307/2372560
  /// @{

  /// @brief The six kinds of Dubins paths: L a left turn (curvature k_max), R a right turn (-k_max), S a segment.
  enum class DubinsType : std::uint8_t {
    LSL = 0,  ///< Left, segment, left.
    RSR,      ///< Right, segment, right.
    LSR,      ///< Left, segment, right.
    RSL,      ///< Right, segment, left.
    LRL,      ///< Left, right, left.
    RLR,      ///< Right, left, right.
  };

  /// @brief Name of a kind of Dubins path.
  /// @param t The kind.
  /// @return "LSL", "RSR", "LSR", "RSL", "LRL" or "RLR".
  [[nodiscard]] std::string_view to_string(DubinsType t) noexcept;

  /// @brief A Dubins path, see build_dubins().
  struct DubinsResult {
    Status status{ Status::invalid_input };   ///< Outcome of the builder.
    DubinsType type{ DubinsType::LSL };       ///< Kind of the path, valid when ok().
    std::array<ClothoidCurve, 3> segments{};  ///< The arcs or segments, valid when ok(); some can have length 0.
    /// Derivatives of the length of the path with respect to the initial and the final angle, at fixed points and
    /// with the same kind of path.
    AngleSensitivity length_gradient{};

    /// @brief True when status is Status::ok.
    [[nodiscard]] bool ok() const noexcept;

    /// @brief Sum of the lengths of the three segments.
    [[nodiscard]] real_type length() const noexcept;
  };

  /// @brief The shortest path from (x0, y0) with angle theta0 to (x1, y1) with angle theta1 whose curvature is at most
  /// k_max in absolute value.
  ///
  /// The paths of the six kinds are computed and the shortest one is taken.
  /// The two points may coincide: the path is then a loop.
  /// @param x0 x coordinate of the initial point.
  /// @param y0 y coordinate of the initial point.
  /// @param theta0 Initial tangent angle, in radians.
  /// @param x1 x coordinate of the final point.
  /// @param y1 y coordinate of the final point.
  /// @param theta1 Final tangent angle, in radians.
  /// @param k_max Largest curvature, > 0: the turns are circle arcs of radius 1 / k_max.
  /// @return The path; the status is Status::invalid_input when k_max is not positive or an argument is not finite.
  [[nodiscard]] DubinsResult build_dubins(real_type x0,
                                          real_type y0,
                                          real_type theta0,
                                          real_type x1,
                                          real_type y1,
                                          real_type theta1,
                                          real_type k_max) noexcept;

  /// @}

  // -- Inline definitions ---------------------------------------------------------------------------------------------

  inline bool DubinsResult::ok() const noexcept {
    return status == Status::ok;
  }

  inline real_type DubinsResult::length() const noexcept {
    return segments[0].length() + segments[1].length() + segments[2].length();
  }

}  // namespace clothoids
