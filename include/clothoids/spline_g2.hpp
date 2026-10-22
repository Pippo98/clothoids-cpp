/// @file
/// @brief Nodal angles of a G2 clothoid spline through a sequence of points.
#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <string_view>

#include "clothoids/config.hpp"
#include "clothoids/types.hpp"

namespace clothoids {

  /// @defgroup spline_g2 G2 clothoid splines
  /// @brief Nodal angles of a G2 clothoid spline through a sequence of points.
  ///
  /// E. Bertolazzi, M. Frego, "Interpolating clothoid splines with curvature continuity", Mathematical Methods in the
  /// Applied Sciences, 41(4), 2018. https://doi.org/10.1002/mma.4700
  ///
  /// Given n points and the angles theta[i] at the points, consecutive points are joined by the G1 clothoid of
  /// build_G1(). The functions below compute angles that make the curvature continuous at the n-2 interior points; the
  /// two missing conditions are chosen by the caller:
  /// - spline_angles_G2(): assigned initial and final angle (target P1);
  /// - spline_angles_G2_cyclic(): periodic angle and curvature (target P2);
  /// - spline_angles_G2_optimal(): angles that minimize a functional (targets P4 .. P9, see SplineTarget).
  ///
  /// Every function works on caller-provided memory: `workspace` must hold at least spline_workspace_size(n) reals.
  /// Nothing is allocated. The builders of the clothoid lists (ClothoidListBase::build_G2() and the like) turn the
  /// angles into clothoids.
  /// @{

  /// @brief Functional minimized by spline_angles_G2_optimal(); Pn is the name of the target in the paper.
  enum class SplineTarget : std::uint8_t {
    min_end_dkappa,   ///< P4: kappa'(0)^2 + kappa'(L)^2.
    min_end_lengths,  ///< P5: length of the first and of the last segment.
    min_length,       ///< P6: total length.
    min_kappa2,       ///< P7: int kappa(s)^2 ds.
    min_dkappa2,      ///< P8: int kappa'(s)^2 ds.
    min_jerk2,        ///< P9: int kappa'(s)^2 + kappa(s)^4 ds.
  };

  /// @brief Name of a spline target.
  /// @param t The target.
  /// @return The name of the enumerator, e.g. "min_jerk2".
  [[nodiscard]] std::string_view to_string(SplineTarget t) noexcept;

  /// @brief Options of the spline solvers.
  struct SplineOptions {
    /// Newton method on the curvature continuity equations: it stops when the mean absolute curvature jump is below
    /// this tolerance.
    real_type tolerance{ 1e-10 };
    int max_iterations{ 50 };      ///< Largest number of Newton steps.
    real_type min_damping{ 0.1 };  ///< Smallest step of the damped Newton method.
    /// Optimal targets: the minimization stops when the gradient with respect to the two free angles is below
    /// gradient_tolerance (1 + |functional|).
    real_type gradient_tolerance{ 1e-9 };
    int max_optimizer_iterations{ 200 };  ///< Optimal targets: largest number of iterations of the minimization.
  };

  /// @brief Result of the spline solvers; the angles are written in the span passed by the caller.
  struct SplineResult {
    Status status{ Status::not_converged };  ///< Outcome of the solver.
    int iterations{ 0 };                     ///< Iterations of the Newton method or of the minimization.

    /// @brief True when status is Status::ok.
    [[nodiscard]] bool ok() const noexcept;
  };

  /// @name Spline workspace
  /// @{

  /// @brief Number of reals of the workspace of the spline solvers.
  /// @param npts Number of points.
  [[nodiscard]] std::size_t spline_workspace_size(std::size_t npts) noexcept;

  /// @brief spline_workspace_size(NPTS) as a constant expression, to size static storage.
  ///
  /// For example `std::array<double, spline_workspace_size_v<32>> workspace;`.
  /// @tparam NPTS Number of points.
  template <std::size_t NPTS>
  inline constexpr std::size_t spline_workspace_size_v = NPTS < 2 ? 0 : 12 * (NPTS - 1) + 15 * NPTS;

  /// @}

  /// @name Spline angles
  /// @{

  /// @brief Target P1: angles of the G2 spline with assigned initial and final angle.
  /// @param x x coordinates of the n >= 2 points.
  /// @param y y coordinates of the points, same size as x.
  /// @param theta_init Angle at the first point.
  /// @param theta_end Angle at the last point.
  /// @param[out] theta Angles at the points, same size as x: theta[0] = theta_init and theta[n-1] = theta_end.
  /// @param workspace At least spline_workspace_size(n) reals of scratch memory.
  /// @param options Options of the Newton method.
  /// @return Status::invalid_input when there are less than 2 points or the sizes differ, Status::capacity_exceeded
  ///         when the workspace is too small, Status::not_converged or Status::singular when the Newton method fails.
  [[nodiscard]] SplineResult spline_angles_G2(std::span<const real_type> x,
                                              std::span<const real_type> y,
                                              real_type theta_init,
                                              real_type theta_end,
                                              std::span<real_type> theta,
                                              std::span<real_type> workspace,
                                              const SplineOptions &options = {}) noexcept;

  /// @brief Target P2: angles of the periodic G2 spline (angle and curvature continuous at the closing point).
  /// @param x x coordinates of the n >= 3 points; the last point must coincide with the first one.
  /// @param y y coordinates of the points, same size as x.
  /// @param[out] theta Angles at the points, same size as x; on exit theta[n-1] = theta[0] + 2 pi k.
  /// @param workspace At least spline_workspace_size(n) reals of scratch memory.
  /// @param options Options of the Newton method.
  /// @return As spline_angles_G2(), with at least 3 points.
  [[nodiscard]] SplineResult spline_angles_G2_cyclic(std::span<const real_type> x,
                                                     std::span<const real_type> y,
                                                     std::span<real_type> theta,
                                                     std::span<real_type> workspace,
                                                     const SplineOptions &options = {}) noexcept;

  /// @brief Targets P4 .. P9: angles of the G2 spline whose two free end angles minimize a functional.
  /// @param x x coordinates of the n >= 2 points.
  /// @param y y coordinates of the points, same size as x.
  /// @param target Functional to minimize.
  /// @param[out] theta Angles at the points, same size as x.
  /// @param workspace At least spline_workspace_size(n) reals of scratch memory.
  /// @param options Options of the Newton method and of the minimization.
  /// @return Status::invalid_input when there are less than 2 points or the sizes differ, Status::capacity_exceeded
  ///         when the workspace is too small, Status::not_converged when the minimization fails.
  [[nodiscard]] SplineResult spline_angles_G2_optimal(std::span<const real_type> x,
                                                      std::span<const real_type> y,
                                                      SplineTarget target,
                                                      std::span<real_type> theta,
                                                      std::span<real_type> workspace,
                                                      const SplineOptions &options = {}) noexcept;

  /// @brief Initial guess of the angles used by the spline solvers.
  ///
  /// The angle at each interior point is the average of the directions of the two adjacent chords weighted with the
  /// inverse of their lengths; the end angles are the directions of the first and of the last chord.
  /// @param x x coordinates of the n >= 2 points.
  /// @param y y coordinates of the points, same size as x.
  /// @param[out] theta Angles at the points, same size as x.
  void guess_spline_angles(std::span<const real_type> x,
                           std::span<const real_type> y,
                           std::span<real_type> theta) noexcept;

  /// @}

  /// @}

}  // namespace clothoids
