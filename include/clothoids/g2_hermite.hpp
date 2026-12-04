/// @file
/// @brief G2 Hermite interpolation: two curve states joined by clothoids continuous up to the curvature.
#pragma once

#include <array>
#include <cstddef>

#include "clothoids/clothoid_curve.hpp"
#include "clothoids/config.hpp"
#include "clothoids/types.hpp"

namespace clothoids {

  /// @defgroup g2_hermite G2 Hermite interpolation
  /// @brief Two curve states (position, angle and curvature) joined by clothoids continuous up to the curvature.
  ///
  /// E. Bertolazzi, M. Frego, "On the G2 Hermite interpolation problem with clothoids", Journal of Computational and
  /// Applied Mathematics, 341, 2018. https://doi.org/10.1016/j.cam.2018.03.029
  ///
  /// Three solvers are available:
  /// - build_G2_3clothoids(): clothoid + clothoid + clothoid, the robust general solver (and
  /// build_G2_3clothoids_fixed_length(),
  ///   the same with the lengths of the first and last clothoid assigned);
  /// - build_G2_2clothoids(): clothoid + clothoid, a solution exists only for some configurations;
  /// - build_G2_CLC(): clothoid + segment + clothoid, needs nonzero end curvatures.
  /// @{

  /// @brief Options of build_G2_2clothoids() and build_G2_CLC().
  struct G2Options {
    /// Tolerance of the Newton method: on the residual for build_G2_2clothoids(), on the step for build_G2_CLC().
    real_type tolerance{ 1e-10 };
    int max_iterations{ 20 };  ///< Largest number of Newton steps.
  };

  /// @brief Options of build_G2_3clothoids() and build_G2_3clothoids_fixed_length().
  struct G2ThreeClothoidOptions {
    real_type tolerance{ 1e-10 };  ///< Tolerance on the residual of the Newton method.
    int max_iterations{ 100 };     ///< Largest number of Newton steps.
    /// Rough maximum angle variation of each clothoid in the initial guess of build_G2_3clothoids(): 0 (or a negative
    /// value) selects pi, values above 2 pi are reduced to 2 pi.
    real_type max_angle_variation{ 0 };
    /// Rough maximum divergence of the angle from the G1 solution in the initial guess of build_G2_3clothoids(): 0 (or
    /// a negative value) selects pi/8, values above pi/4 are reduced to pi/4.
    real_type max_angle_divergence{ 0 };
  };

  /// @brief Solution of a G2 Hermite problem made of N clothoids.
  /// @tparam N Number of clothoids: 2 or 3.
  template <std::size_t N>
  struct G2Solution {
    Status status{ Status::not_converged };   ///< Outcome of the solver.
    int iterations{ 0 };                      ///< Newton steps taken.
    std::array<ClothoidCurve, N> segments{};  ///< The clothoids from the first to the last state, valid when ok().

    /// @brief True when status is Status::ok.
    [[nodiscard]] bool ok() const noexcept;

    /// @brief Sum of the lengths of the segments.
    [[nodiscard]] real_type length() const noexcept;
  };

  /// @cond INTERNAL
  // Instantiated in g2_hermite.cpp.
  extern template struct G2Solution<2>;
  extern template struct G2Solution<3>;
  /// @endcond

  /// @name Three clothoids
  /// @{

  /// @brief Joins two curve states with three clothoids {S0, SM, S1}: the robust general solver.
  /// @param p0 Initial state.
  /// @param p1 Final state.
  /// @param options Options of the Newton method and of the initial guess.
  /// @return The three clothoids; the status is Status::invalid_input when the two points coincide,
  ///         Status::not_converged when the Newton method does not converge and Status::out_of_range when the length
  ///         of the middle clothoid is not positive.
  [[nodiscard]] G2Solution<3> build_G2_3clothoids(const CurveState &p0,
                                                  const CurveState &p1,
                                                  const G2ThreeClothoidOptions &options = {}) noexcept;

  /// @brief As build_G2_3clothoids(), with the lengths of the first and of the last clothoid assigned.
  /// @param length0 Length of the first clothoid S0.
  /// @param p0 Initial state.
  /// @param length1 Length of the last clothoid S1.
  /// @param p1 Final state.
  /// @param options Options of the Newton method; the options of the initial guess are not used.
  /// @return The three clothoids; the status is that of build_G2_3clothoids(), or Status::invalid_input when a length
  /// is
  ///         not positive.
  [[nodiscard]] G2Solution<3> build_G2_3clothoids_fixed_length(real_type length0,
                                                               const CurveState &p0,
                                                               real_type length1,
                                                               const CurveState &p1,
                                                               const G2ThreeClothoidOptions &options = {}) noexcept;

  /// @}

  /// @name Two clothoids and clothoid-line-clothoid
  /// @{

  /// @brief Joins two curve states with two clothoids {S0, S1}; a solution exists only for some configurations.
  /// @param p0 Initial state.
  /// @param p1 Final state.
  /// @param options Options of the Newton method.
  /// @return The two clothoids; the status is Status::invalid_input when the two points coincide,
  ///         Status::not_converged when the Newton method does not converge and Status::out_of_range when the
  ///         solution has a non positive length.
  [[nodiscard]] G2Solution<2> build_G2_2clothoids(const CurveState &p0,
                                                  const CurveState &p1,
                                                  const G2Options &options = {}) noexcept;

  /// @brief Joins two curve states with a clothoid, a segment and a clothoid {S0, SM, S1}.
  /// @param p0 Initial state, with nonzero curvature.
  /// @param p1 Final state, with nonzero curvature.
  /// @param options Options of the Newton method.
  /// @return The three clothoids, SM with zero curvature; the status is Status::invalid_input when the two points
  ///         coincide or an end curvature is zero, Status::not_converged when the Newton method does not converge and
  ///         Status::out_of_range when a length is not positive.
  [[nodiscard]] G2Solution<3> build_G2_CLC(const CurveState &p0,
                                           const CurveState &p1,
                                           const G2Options &options = {}) noexcept;

  /// @}

  /// @}

}  // namespace clothoids
