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

  /// @brief Derivatives of a Dubins path with respect to its end angles, see DubinsResult.
  struct DubinsDerivatives {
    AngleSensitivity length;  ///< Length of the path.
  };

  /// @brief A Dubins path, see build_dubins().
  struct DubinsResult {
    Status status{ Status::invalid_input };   ///< Outcome of the builder.
    DubinsType type{ DubinsType::LSL };       ///< Kind of the path, valid when ok().
    std::array<ClothoidCurve, 3> segments{};  ///< The arcs or segments, valid when ok(); some can have length 0.
    /// Derivatives with respect to the initial and the final angle, at fixed points and with the same kind of path:
    /// `derivatives.length.d_theta0`, as for build_G1_D().
    DubinsDerivatives derivatives{};

    /// @brief True when status is Status::ok.
    [[nodiscard]] bool ok() const noexcept;

    /// @brief Sum of the lengths of the three segments.
    [[nodiscard]] real_type length() const noexcept;
  };

  /// @name Between two states
  /// @{

  /// @brief The shortest path from p0 to p1 whose curvature is at most k_max in absolute value.
  ///
  /// The paths of the six kinds are computed and the shortest one is taken.
  /// The two points may coincide: the path is then a loop.
  /// @param p0 The initial point and its tangent angle.
  /// @param p1 The final point and its tangent angle.
  /// @param k_max Largest curvature, > 0: the turns are circle arcs of radius 1 / k_max.
  /// @return The path; the status is Status::invalid_input when k_max is not positive or an argument is not finite.
  [[nodiscard]] DubinsResult build_dubins(const Pose &p0, const Pose &p1, real_type k_max) noexcept;

  /// @}

  /// @name Through three points
  /// @{

  /// @brief Methods of build_dubins_3p(): how the angle at the middle point is searched.
  enum class Dubins3pMethod : std::uint8_t {
    /// The best of Dubins3pOptions::sample_points angles evenly spaced in [0, 2 pi).
    sample = 0,
    /// Sampling between the angles where the kind of a path can change, then each local minimum is refined by halving
    /// its bracket down to Dubins3pOptions::tolerance.
    pattern_search,
    /// As pattern_search, the brackets reduced by thirds (trichotomy).
    pattern_trichotomy,
    /// As pattern_search; where the derivative of the length changes sign between two angles with the same kinds of
    /// paths its root is found (Chandrupatla's method) instead.
    pattern_search_bracket,
    /// As pattern_trichotomy, with the roots of the derivative as pattern_search_bracket: the most accurate.
    pattern_trichotomy_bracket,
    /// The candidate angles of a geometric construction (an ellipse through the middle point): the roots of four
    /// quartic equations. Few evaluations, but approximate: on 28 of the 60 reference problems its path is more than
    /// 1% longer than the shortest one, in the original as here.
    ellipse,
  };

  /// @brief Options of build_dubins_3p().
  struct Dubins3pOptions {
    Dubins3pMethod method{ Dubins3pMethod::pattern_trichotomy_bracket };  ///< Search method.
    /// Pattern search: width of the bracket of the middle angle below which it stops refining, and the distance
    /// within which two sampled angles are merged; in (0, 1). The original uses one degree, pi / 180: where the
    /// minimum is at a jump or a corner of the length, the angle is then found only to that width.
    real_type tolerance{ 1e-8 };
    /// Pattern search: largest step of the initial sampling of the middle angle; in (pi / 180, 2 pi / 3].
    real_type sample_angle{ pi / 18 };
    int sample_points{ 360 };     ///< Sample: number of middle angles, in [4, 36000000].
    int max_evaluations{ 1000 };  ///< Pattern search: largest number of evaluations (pairs of paths), in [1, 999999].
  };

  /// @brief The shortest path through three points with bounded curvature, see build_dubins_3p().
  struct Dubins3pResult {
    /// Outcome of the search; with Status::not_converged the evaluations ran out, and the paths are the best found.
    Status status{ Status::invalid_input };
    std::array<DubinsResult, 2> paths{};  ///< The Dubins paths to the middle point and from it.
    int evaluations{ 0 };                 ///< Number of pairs of Dubins paths computed.

    /// @brief True when status is Status::ok.
    [[nodiscard]] bool ok() const noexcept;

    /// @brief Sum of the lengths of the two paths.
    [[nodiscard]] real_type length() const noexcept;

    /// @brief Angle at the middle point.
    [[nodiscard]] real_type theta_middle() const noexcept;
  };

  /// @brief The shortest path from start through middle to goal whose curvature is at most k_max in absolute value: two
  /// Dubins paths, with the angle at the middle point free.
  ///
  /// The search follows Dubins3p of the original library; its method POLYNOMIAL_SYSTEM, which is not implemented there,
  /// is missing. The length is not a continuous function of the middle angle (the kind of a shortest Dubins path
  /// changes with it), so the shortest path can be at a jump; the pattern search finds it to
  /// Dubins3pOptions::tolerance. It uses about 5 kB of stack and no heap.
  /// @param start The initial point and its tangent angle.
  /// @param middle The middle point.
  /// @param goal The final point and its tangent angle.
  /// @param k_max Largest curvature, > 0.
  /// @param options Method and its parameters.
  /// @return The two paths; the status is Status::invalid_input when k_max is not positive, an option is out of its
  ///         range or an argument is not finite, Status::not_converged when the pattern search runs out of evaluations
  ///         (the best paths found are returned) or the ellipse method finds no candidate.
  [[nodiscard]] Dubins3pResult build_dubins_3p(const Pose &start,
                                               const Vec2 &middle,
                                               const Pose &goal,
                                               real_type k_max,
                                               const Dubins3pOptions &options = {}) noexcept;

  /// @}

  /// @}

  // -- Inline definitions ---------------------------------------------------------------------------------------------

  inline bool DubinsResult::ok() const noexcept {
    return status == Status::ok;
  }

  inline real_type DubinsResult::length() const noexcept {
    return segments[0].length() + segments[1].length() + segments[2].length();
  }

  inline bool Dubins3pResult::ok() const noexcept {
    return status == Status::ok;
  }

  inline real_type Dubins3pResult::length() const noexcept {
    return paths[0].length() + paths[1].length();
  }

  inline real_type Dubins3pResult::theta_middle() const noexcept {
    return paths[1].segments[0].theta_begin();
  }

}  // namespace clothoids
