/// @file
/// @brief G1 Hermite interpolation: the clothoid joining two points with given tangent angles.
#pragma once

#include "clothoids/clothoid_curve.hpp"
#include "clothoids/config.hpp"
#include "clothoids/types.hpp"

namespace clothoids {

  /// @defgroup g1 G1 Hermite interpolation
  /// @brief The clothoid joining two points with given tangent angles.
  ///
  /// E. Bertolazzi, M. Frego, "G1 fitting with clothoids", Mathematical Methods in the Applied Sciences, 38(5), 2015.
  /// https://doi.org/10.1002/mma.3114
  /// @{

  /// @brief Options of the Newton method of build_G1() and build_G1_D().
  struct G1Options {
    real_type tolerance{ 1e-12 };  ///< Tolerance on the residual of the angle equation.
    int max_iterations{ 10 };      ///< Largest number of Newton steps.
  };

  /// @brief Result of build_G1().
  struct G1Result {
    Status status{ Status::not_converged };  ///< Outcome of the solver.
    int iterations{ 0 };                     ///< Newton steps taken.
    ClothoidCurve curve{};                   ///< The clothoid, valid when ok().

    /// @brief True when status is Status::ok.
    [[nodiscard]] bool ok() const noexcept;
  };

  /// @brief Partial derivatives of one quantity with respect to the two end angles.
  struct AngleSensitivity {
    real_type d_theta0{ 0 };  ///< Derivative with respect to the initial angle theta0.
    real_type d_theta1{ 0 };  ///< Derivative with respect to the final angle theta1.
  };

  /// @brief Derivatives of the G1 solution with respect to the end angles theta0 and theta1.
  struct G1Derivatives {
    AngleSensitivity length;  ///< Length.
    AngleSensitivity kappa0;  ///< Initial curvature.
    AngleSensitivity dkappa;  ///< Curvature derivative.
    AngleSensitivity kappa1;  ///< Final curvature, kappa0 + length dkappa.
  };

  /// @brief Partial derivatives of one quantity with respect to the coordinates of the two end points.
  struct PointSensitivity {
    real_type d_x0{ 0 };  ///< Derivative with respect to x0.
    real_type d_y0{ 0 };  ///< Derivative with respect to y0.
    real_type d_x1{ 0 };  ///< Derivative with respect to x1.
    real_type d_y1{ 0 };  ///< Derivative with respect to y1.
  };

  /// @brief Derivatives of the G1 solution with respect to the end points (x0, y0) and (x1, y1), at fixed end angles.
  ///
  /// The solution depends on the points only through the chord, so the derivatives with respect to the initial point
  /// are the opposite of those with respect to the final point.
  struct G1PointDerivatives {
    PointSensitivity length;  ///< Length.
    PointSensitivity kappa0;  ///< Initial curvature.
    PointSensitivity dkappa;  ///< Curvature derivative.
    PointSensitivity kappa1;  ///< Final curvature, kappa0 + length dkappa.
  };

  /// @brief Result of build_G1_D(): the solution and its derivatives.
  struct G1ResultD {
    Status status{ Status::not_converged };  ///< Outcome of the solver.
    int iterations{ 0 };                     ///< Newton steps taken.
    ClothoidCurve curve{};                   ///< The clothoid, valid when ok().
    G1Derivatives derivatives{};             ///< Derivatives with respect to the end angles, valid when ok().
    G1PointDerivatives point_derivatives{};  ///< Derivatives with respect to the end points, valid when ok().

    /// @brief True when status is Status::ok.
    [[nodiscard]] bool ok() const noexcept;
  };

  /// @brief Second partial derivatives of one quantity with respect to the two end angles.
  struct AngleSensitivity2 {
    real_type d_theta0_theta0{ 0 };  ///< Second derivative with respect to theta0.
    real_type d_theta0_theta1{ 0 };  ///< Mixed derivative with respect to theta0 and theta1.
    real_type d_theta1_theta1{ 0 };  ///< Second derivative with respect to theta1.
  };

  /// @brief Second derivatives of the G1 solution with respect to the end angles theta0 and theta1.
  struct G1SecondDerivatives {
    AngleSensitivity2 length;  ///< Length.
    AngleSensitivity2 kappa0;  ///< Initial curvature.
    AngleSensitivity2 dkappa;  ///< Curvature derivative.
    AngleSensitivity2 kappa1;  ///< Final curvature, kappa0 + length dkappa.
  };

  /// @brief Result of build_G1_DD(): the solution and its first and second derivatives.
  struct G1ResultDD {
    Status status{ Status::not_converged };    ///< Outcome of the solver.
    int iterations{ 0 };                       ///< Newton steps taken.
    ClothoidCurve curve{};                     ///< The clothoid, valid when ok().
    G1Derivatives derivatives{};               ///< First derivatives of the clothoid, valid when ok().
    G1PointDerivatives point_derivatives{};    ///< Derivatives with respect to the end points, valid when ok().
    G1SecondDerivatives second_derivatives{};  ///< Second derivatives of the clothoid, valid when ok().

    /// @brief True when status is Status::ok.
    [[nodiscard]] bool ok() const noexcept;
  };

  /// @brief Clothoid from (x0, y0) with angle theta0 to (x1, y1) with angle theta1.
  /// @param x0 x coordinate of the initial point.
  /// @param y0 y coordinate of the initial point.
  /// @param theta0 Initial tangent angle, in radians.
  /// @param x1 x coordinate of the final point.
  /// @param y1 y coordinate of the final point.
  /// @param theta1 Final tangent angle, in radians.
  /// @param options Options of the Newton method.
  /// @return The clothoid; the status is Status::invalid_input when the two points coincide, Status::not_converged
  ///         when the Newton method does not converge and Status::out_of_range when the length is not positive.
  [[nodiscard]] G1Result build_G1(real_type x0,
                                  real_type y0,
                                  real_type theta0,
                                  real_type x1,
                                  real_type y1,
                                  real_type theta1,
                                  const G1Options &options = {}) noexcept;

  /// @brief As build_G1(), plus the derivatives of the solution with respect to the end angles and the end points.
  ///
  /// Used by the G2 spline solvers. The derivatives with respect to the points follow from those with respect to the
  /// angles: the solution depends on the angles relative to the chord direction phi, and its length scales with the
  /// chord length r (the curvatures with 1/r, dkappa with 1/r^2).
  /// @param x0 x coordinate of the initial point.
  /// @param y0 y coordinate of the initial point.
  /// @param theta0 Initial tangent angle, in radians.
  /// @param x1 x coordinate of the final point.
  /// @param y1 y coordinate of the final point.
  /// @param theta1 Final tangent angle, in radians.
  /// @param options Options of the Newton method.
  /// @return The clothoid and its derivatives; the status is that of build_G1(), or Status::singular when the
  ///         derivatives are not defined.
  [[nodiscard]] G1ResultD build_G1_D(real_type x0,
                                     real_type y0,
                                     real_type theta0,
                                     real_type x1,
                                     real_type y1,
                                     real_type theta1,
                                     const G1Options &options = {}) noexcept;

  /// @brief As build_G1_D(), plus the second derivatives of the solution with respect to theta0 and theta1.
  /// @param x0 x coordinate of the initial point.
  /// @param y0 y coordinate of the initial point.
  /// @param theta0 Initial tangent angle, in radians.
  /// @param x1 x coordinate of the final point.
  /// @param y1 y coordinate of the final point.
  /// @param theta1 Final tangent angle, in radians.
  /// @param options Options of the Newton method.
  /// @return The clothoid and its derivatives; the status is that of build_G1_D().
  [[nodiscard]] G1ResultDD build_G1_DD(real_type x0,
                                       real_type y0,
                                       real_type theta0,
                                       real_type x1,
                                       real_type y1,
                                       real_type theta1,
                                       const G1Options &options = {}) noexcept;

  /// @}

}  // namespace clothoids
