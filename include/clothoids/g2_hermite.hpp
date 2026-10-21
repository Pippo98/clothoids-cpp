// G2 Hermite interpolation: join two curve states (position, angle and
// curvature) with a sequence of clothoids continuous up to the curvature.
//
// E. Bertolazzi, M. Frego, "On the G2 Hermite interpolation problem with
// clothoids", Journal of Computational and Applied Mathematics, 341, 2018.
// https://doi.org/10.1016/j.cam.2018.03.029
//
// Three solvers are available:
//   solve_G2_3arc  clothoid + clothoid + clothoid; the robust general solver.
//   solve_G2_2arc  clothoid + clothoid; exists only for some configurations.
//   solve_G2_CLC   clothoid + segment + clothoid; needs nonzero end curvatures.
#pragma once

#include <array>
#include <cstddef>

#include "clothoids/clothoid_curve.hpp"
#include "clothoids/config.hpp"
#include "clothoids/types.hpp"

namespace clothoids {

  // Solution of a G2 Hermite problem made of N clothoids.
  template <std::size_t N>
  struct G2Solution {
    Status status{ Status::not_converged };
    int iterations{ 0 };
    std::array<ClothoidCurve, N> segments{};

    [[nodiscard]] constexpr bool ok() const noexcept {
      return status == Status::ok;
    }
    [[nodiscard]] constexpr real_type length() const noexcept {
      real_type L = 0;
      for (const ClothoidCurve &c : segments) {
        L += c.length();
      }
      return L;
    }
  };

  struct G2Options {
    real_type tolerance{ 1e-10 };
    int max_iterations{ 20 };
  };

  struct G2ThreeArcOptions {
    real_type tolerance{ 1e-10 };
    int max_iterations{ 100 };
    // Rough maximum angle variation of each arc; 0 selects pi.
    real_type max_angle_variation{ 0 };
    // Rough maximum angle divergence from the G1 guess; 0 selects pi/8.
    real_type max_angle_divergence{ 0 };
  };

  // segments = {S0, S1}
  [[nodiscard]] G2Solution<2> solve_G2_2arc(
      const CurveState &p0,
      const CurveState &p1,
      const G2Options &options = {}) noexcept;

  // segments = {S0, SM, S1}, SM is a segment (zero curvature).
  [[nodiscard]] G2Solution<3> solve_G2_CLC(
      const CurveState &p0,
      const CurveState &p1,
      const G2Options &options = {}) noexcept;

  // segments = {S0, SM, S1}
  [[nodiscard]] G2Solution<3> solve_G2_3arc(
      const CurveState &p0,
      const CurveState &p1,
      const G2ThreeArcOptions &options = {}) noexcept;

  // As solve_G2_3arc with the lengths of S0 and S1 assigned.
  [[nodiscard]] G2Solution<3> solve_G2_3arc_fixed_length(
      real_type length0,
      const CurveState &p0,
      real_type length1,
      const CurveState &p1,
      const G2ThreeArcOptions &options = {}) noexcept;

}  // namespace clothoids
