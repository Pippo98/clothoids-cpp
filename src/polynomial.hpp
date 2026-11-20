// Real roots of polynomials of degree up to 4 (private header).
#pragma once

#include "clothoids/config.hpp"

namespace clothoids::detail {

  // Real roots of a z^2 + b z + c, increasing; the overflow-safe formula of the original library
  // (PolynomialRoots::Quadratic, by E. Bertolazzi): the larger root from the formula, the other one from the product
  // c / a. Returns their number: 0 for complex roots, 1 when a = 0 (and b != 0), a double root twice.
  int quadratic_roots(real_type a, real_type b, real_type c, real_type r[2]) noexcept;

  // Real roots of c[0] z^n + c[1] z^(n-1) + ... + c[n], n <= 4, increasing, each one once. Leading zero coefficients
  // lower the degree. The roots are isolated between the critical points (the roots of the derivative, by recursion)
  // and refined by Newton steps safeguarded by bisection to full precision; a critical point where the polynomial
  // vanishes to rounding is a root of even multiplicity. Returns their number; nothing when every coefficient is 0.
  int polynomial_roots(const real_type *c, int n, real_type *roots) noexcept;

  // Value of c[0] z^n + ... + c[n] by Horner's rule.
  real_type polynomial_value(const real_type *c, int n, real_type z) noexcept;

}  // namespace clothoids::detail
