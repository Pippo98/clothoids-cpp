// Nodal angles of a G2 clothoid spline through a sequence of points.
//
// E. Bertolazzi, M. Frego, "Interpolating clothoid splines with curvature
// continuity", Mathematical Methods in the Applied Sciences, 41(4), 2018.
// https://doi.org/10.1002/mma.4700
//
// Given n points and the angles theta[i] at the points, consecutive points are
// joined by the G1 clothoid of g1.hpp. The functions below compute angles that
// make the curvature continuous at the n-2 interior points; the two missing
// conditions are chosen by the caller:
//
//   spline_angles_G2          assigned initial and final angle  (target P1)
//   spline_angles_G2_cyclic   periodic angle and curvature      (target P2)
//   spline_angles_G2_optimal  angles that minimize a functional (P4 .. P9)
//
// Every function works on caller-provided memory: `workspace` must hold at
// least spline_workspace_size(npts) reals. Nothing is allocated.
#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <string_view>

#include "clothoids/config.hpp"
#include "clothoids/types.hpp"

namespace clothoids {

  // Functional minimized by spline_angles_G2_optimal. Pn is the name of the
  // target in the paper.
  enum class SplineTarget : std::uint8_t {
    min_end_dkappa,   // P4: kappa'(0)^2 + kappa'(L)^2
    min_end_lengths,  // P5: length of the first and of the last segment
    min_length,       // P6: total length
    min_kappa2,       // P7: int kappa(s)^2 ds
    min_dkappa2,      // P8: int kappa'(s)^2 ds
    min_jerk2,        // P9: int kappa'(s)^2 + kappa(s)^4 ds
  };

  [[nodiscard]] constexpr std::string_view to_string(SplineTarget t) noexcept {
    switch (t) {
      case SplineTarget::min_end_dkappa:
        return "min_end_dkappa";
      case SplineTarget::min_end_lengths:
        return "min_end_lengths";
      case SplineTarget::min_length:
        return "min_length";
      case SplineTarget::min_kappa2:
        return "min_kappa2";
      case SplineTarget::min_dkappa2:
        return "min_dkappa2";
      case SplineTarget::min_jerk2:
        return "min_jerk2";
    }
    return "unknown";
  }

  struct SplineOptions {
    // Newton method on the curvature continuity equations: stop when the mean
    // absolute curvature jump is below `tolerance`.
    real_type tolerance{ 1e-10 };
    int max_iterations{ 50 };
    real_type min_damping{ 0.1 };  // smallest step of the damped Newton method
    // Optimal targets: stop when the gradient with respect to the two free
    // angles is below gradient_tolerance * (1 + |functional|).
    real_type gradient_tolerance{ 1e-9 };
    int max_optimizer_iterations{ 200 };
  };

  struct SplineResult {
    Status status{ Status::not_converged };
    int iterations{ 0 };

    [[nodiscard]] constexpr bool ok() const noexcept {
      return status == Status::ok;
    }
  };

  // Number of reals of the workspace for npts points.
  [[nodiscard]] constexpr std::size_t spline_workspace_size(
      std::size_t npts) noexcept {
    return npts < 2 ? 0 : 12 * (npts - 1) + 15 * npts;
  }

  // Initial guess of the angles: the direction at each interior point is the
  // average of the directions of the two adjacent chords weighted with the
  // inverse of their lengths. x, y and theta have the same size (>= 2).
  void guess_spline_angles(std::span<const real_type> x,
                           std::span<const real_type> y,
                           std::span<real_type> theta) noexcept;

  // P1: theta[0] = theta_init and theta[n-1] = theta_end.
  [[nodiscard]] SplineResult spline_angles_G2(
      std::span<const real_type> x,
      std::span<const real_type> y,
      real_type theta_init,
      real_type theta_end,
      std::span<real_type> theta,
      std::span<real_type> workspace,
      const SplineOptions &options = {}) noexcept;

  // P2: periodic spline; the last point must coincide with the first one
  // (n >= 3). On exit theta[n-1] = theta[0] + 2 pi k.
  [[nodiscard]] SplineResult spline_angles_G2_cyclic(
      std::span<const real_type> x,
      std::span<const real_type> y,
      std::span<real_type> theta,
      std::span<real_type> workspace,
      const SplineOptions &options = {}) noexcept;

  // P4 .. P9: the two free angles minimize `target`.
  [[nodiscard]] SplineResult spline_angles_G2_optimal(
      std::span<const real_type> x,
      std::span<const real_type> y,
      SplineTarget target,
      std::span<real_type> theta,
      std::span<real_type> workspace,
      const SplineOptions &options = {}) noexcept;

}  // namespace clothoids
