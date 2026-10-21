// G1 Hermite interpolation: the clothoid joining two points with given
// tangent angles.
//
// E. Bertolazzi, M. Frego, "G1 fitting with clothoids",
// Mathematical Methods in the Applied Sciences, 38(5), 2015.
// https://doi.org/10.1002/mma.3114
#pragma once

#include "clothoids/clothoid_curve.hpp"
#include "clothoids/config.hpp"
#include "clothoids/types.hpp"

namespace clothoids {

  struct G1Options {
    real_type tolerance{ 1e-12 };  // on the residual of the angle equation
    int max_iterations{ 10 };      // Newton steps
  };

  struct G1Result {
    Status status{ Status::not_converged };
    int iterations{ 0 };
    ClothoidCurve curve{};

    [[nodiscard]] constexpr bool ok() const noexcept {
      return status == Status::ok;
    }
  };

  // Partial derivatives of one quantity with respect to the two angles.
  struct AngleSensitivity {
    real_type d_theta0{ 0 };
    real_type d_theta1{ 0 };
  };

  // Derivatives of the G1 solution with respect to theta0 and theta1.
  struct G1Derivatives {
    AngleSensitivity length;
    AngleSensitivity kappa0;  // initial curvature
    AngleSensitivity dkappa;  // curvature derivative
    AngleSensitivity kappa1;  // final curvature, kappa0 + length * dkappa
  };

  struct G1ResultD {
    Status status{ Status::not_converged };
    int iterations{ 0 };
    ClothoidCurve curve{};
    G1Derivatives derivatives{};

    [[nodiscard]] constexpr bool ok() const noexcept {
      return status == Status::ok;
    }
  };

  // Clothoid from (x0, y0) with angle theta0 to (x1, y1) with angle theta1.
  // Fails with Status::invalid_input when the two points coincide.
  [[nodiscard]] G1Result build_G1(real_type x0,
                                  real_type y0,
                                  real_type theta0,
                                  real_type x1,
                                  real_type y1,
                                  real_type theta1,
                                  const G1Options &options = {}) noexcept;

  // As build_G1, plus the derivatives of the solution with respect to theta0
  // and theta1 (used by the G2 spline solvers).
  [[nodiscard]] G1ResultD build_G1_D(real_type x0,
                                     real_type y0,
                                     real_type theta0,
                                     real_type x1,
                                     real_type y1,
                                     real_type theta1,
                                     const G1Options &options = {}) noexcept;

}  // namespace clothoids
