/// @file
/// @brief Reeds-Shepp paths: the shortest paths between two states with bounded curvature, driving forward and
/// backward.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

#include "clothoids/clothoid_curve.hpp"
#include "clothoids/config.hpp"
#include "clothoids/types.hpp"

namespace clothoids {

  /// @defgroup reeds_shepp Reeds-Shepp paths
  /// @brief The shortest path from a point with a heading to another one for a vehicle that turns with curvature at
  /// most k_max and drives forward or backward: up to five circle arcs of curvature +-k_max and segments, with changes
  /// of direction (cusps) between them.
  ///
  /// J. A. Reeds, L. A. Shepp, "Optimal paths for a car that goes both forwards and backwards", Pacific Journal of
  /// Mathematics, 145(2), 1990. https://doi.org/10.2140/pjm.1990.145.367
  ///
  /// The default method selects the kind of the shortest path from a partition of the configuration space and
  /// evaluates only that one: I. Ibrahim, W. Decré, J. Swevers, "Accelerated Reeds-Shepp and Under-Specified
  /// Reeds-Shepp Algorithms for Mobile Robot Path Planning", IEEE Transactions on Robotics, 41, 2025.
  /// https://doi.org/10.1109/TRO.2025.3554406
  /// @{

  /// @brief How build_reeds_shepp() finds the shortest path.
  enum class ReedsSheppMethod : std::uint8_t {
    /// The partition of Ibrahim, Decré and Swevers selects one of 20 kinds of paths, which is the only one evaluated;
    /// where its formulas do not apply (at the boundary of a region, to rounding) the exhaustive search is used. Within
    /// about 1e-9 / k_max of a few boundaries between the regions the selected path can be longer than the shortest one
    /// by up to that distance, as in the reference implementation of the authors.
    accelerated = 0,
    /// Every kind of path of Reeds and Shepp (44 candidates, as OMPL) is evaluated and the shortest one is taken: about
    /// ten times slower.
    exhaustive,
  };

  /// @brief A Reeds-Shepp path, see build_reeds_shepp().
  ///
  /// Each segment is a clothoid with dkappa = 0 parametrized in the direction of travel: when the vehicle drives
  /// backward along it (reverse[i] true) its heading is the angle of the segment plus pi. The angle jumps by pi where
  /// the direction of travel changes.
  struct ReedsSheppResult {
    Status status{ Status::invalid_input };  ///< Outcome of the builder.
    std::array<ClothoidCurve, 5>
        segments{};                 ///< The arcs and segments, the first count of them; some can have length 0.
    std::array<bool, 5> reverse{};  ///< True for a segment driven backward.
    /// The kind of each segment: 'L' a left turn, 'R' a right turn, 'S' a segment (as the vehicle steers, also when it
    /// drives backward), then '\0'.
    std::array<char, 6> word{};
    std::size_t count{ 0 };  ///< Number of segments: 3, 4 or 5 (2 or 3 with a free final heading).

    /// @brief True when status is Status::ok.
    [[nodiscard]] bool ok() const noexcept;

    /// @brief Sum of the lengths of the segments.
    [[nodiscard]] real_type length() const noexcept;
  };

  /// @brief The shortest path from (x0, y0) with heading theta0 to (x1, y1) with heading theta1 for a vehicle that
  /// turns with curvature at most k_max and drives forward or backward.
  ///
  /// The shortest path is not always unique: paths of the same length can differ between the methods.
  /// @param x0 x coordinate of the initial point.
  /// @param y0 y coordinate of the initial point.
  /// @param theta0 Initial heading, in radians.
  /// @param x1 x coordinate of the final point.
  /// @param y1 y coordinate of the final point.
  /// @param theta1 Final heading, in radians.
  /// @param k_max Largest curvature, > 0: the turns are circle arcs of radius 1 / k_max.
  /// @param method How the shortest path is found.
  /// @return The path; the status is Status::invalid_input when k_max is not positive or an argument is not finite.
  [[nodiscard]] ReedsSheppResult build_reeds_shepp(real_type x0,
                                                   real_type y0,
                                                   real_type theta0,
                                                   real_type x1,
                                                   real_type y1,
                                                   real_type theta1,
                                                   real_type k_max,
                                                   ReedsSheppMethod method = ReedsSheppMethod::accelerated) noexcept;

  /// @brief The length of the path of build_reeds_shepp(), without building its segments: the distance of a planner.
  /// @param x0 x coordinate of the initial point.
  /// @param y0 y coordinate of the initial point.
  /// @param theta0 Initial heading, in radians.
  /// @param x1 x coordinate of the final point.
  /// @param y1 y coordinate of the final point.
  /// @param theta1 Final heading, in radians.
  /// @param k_max Largest curvature, > 0.
  /// @param method How the shortest path is found.
  /// @return The length, or NaN when k_max is not positive or an argument is not finite.
  [[nodiscard]] real_type reeds_shepp_length(real_type x0,
                                             real_type y0,
                                             real_type theta0,
                                             real_type x1,
                                             real_type y1,
                                             real_type theta1,
                                             real_type k_max,
                                             ReedsSheppMethod method = ReedsSheppMethod::accelerated) noexcept;

  /// @brief The shortest path from (x0, y0) with heading theta0 to the point (x1, y1), the final heading free: the
  /// under-specified problem of Ibrahim, Decré and Swevers.
  ///
  /// The plane around the start splits into three regions with a shortest path of a fixed kind each, a turn and a
  /// segment (r+ s+), a turn back, a quarter turn and a segment (l- r+ s+), two turns with a cusp (l- r+), or their
  /// mirrors: the path follows in closed form, without a search. The final heading is the one of the last segment
  /// (plus pi when it is driven backward).
  /// @param x0 x coordinate of the initial point.
  /// @param y0 y coordinate of the initial point.
  /// @param theta0 Initial heading, in radians.
  /// @param x1 x coordinate of the final point.
  /// @param y1 y coordinate of the final point.
  /// @param k_max Largest curvature, > 0.
  /// @return The path, 2 or 3 segments; the status is Status::invalid_input when k_max is not positive or an argument
  ///         is not finite.
  [[nodiscard]] ReedsSheppResult build_reeds_shepp_to_point(real_type x0,
                                                            real_type y0,
                                                            real_type theta0,
                                                            real_type x1,
                                                            real_type y1,
                                                            real_type k_max) noexcept;

  /// @brief The length of the path of build_reeds_shepp_to_point(): the Reeds-Shepp distance from a state to a point,
  /// e.g. for a distance transform on a grid.
  /// @param x0 x coordinate of the initial point.
  /// @param y0 y coordinate of the initial point.
  /// @param theta0 Initial heading, in radians.
  /// @param x1 x coordinate of the final point.
  /// @param y1 y coordinate of the final point.
  /// @param k_max Largest curvature, > 0.
  /// @return The length, or NaN when k_max is not positive or an argument is not finite.
  [[nodiscard]] real_type reeds_shepp_length_to_point(real_type x0,
                                                      real_type y0,
                                                      real_type theta0,
                                                      real_type x1,
                                                      real_type y1,
                                                      real_type k_max) noexcept;

  /// @}

  // -- Inline definitions ---------------------------------------------------------------------------------------------

  inline bool ReedsSheppResult::ok() const noexcept {
    return status == Status::ok;
  }

  inline real_type ReedsSheppResult::length() const noexcept {
    real_type L = 0;
    for (std::size_t i = 0; i < count; ++i) {
      L += segments[i].length();
    }
    return L;
  }

}  // namespace clothoids
