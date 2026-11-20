#include "polynomial.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace clothoids::detail {

  int quadratic_roots(real_type a, real_type b, real_type c, real_type r[2]) noexcept {
    if (a == 0) {
      if (b == 0) {
        return 0;
      }
      r[0] = -c / b;
      return 1;
    }
    if (c == 0) {
      r[0] = 0;
      r[1] = -b / a;
      if (r[1] < 0) {
        std::swap(r[0], r[1]);
      }
      return 2;
    }
    const real_type hb    = b / 2;
    const real_type abs_b = std::abs(hb);
    const real_type abs_c = std::abs(c);
    real_type e           = 0;
    real_type d           = 0;
    if (abs_b < abs_c) {
      e = hb * hb - (c < 0 ? -a : a) * abs_c;
      d = std::sqrt(std::abs(e));
    } else {
      e = 1 - (a / hb) * (c / hb);
      d = std::sqrt(std::abs(e)) * abs_b;
    }
    if (e < 0) {
      return 0;
    }
    if (d == 0) {
      r[0] = r[1] = -hb / a;
      return 2;
    }
    if (hb >= 0) {
      d = -d;
    }
    r[0] = (d - hb) / a;
    r[1] = r[0] != 0 ? (c / r[0]) / a : 0;
    if (r[0] > r[1]) {
      std::swap(r[0], r[1]);
    }
    return 2;
  }

  real_type polynomial_value(const real_type *c, int n, real_type z) noexcept {
    real_type p = c[0];
    for (int i = 1; i <= n; ++i) {
      p = p * z + c[i];
    }
    return p;
  }

  namespace {

    // Value and derivative, and a bound of the rounding error of the value (Higham, Accuracy and Stability of
    // Numerical Algorithms, 5.1).
    void evaluate(const real_type *c, int n, real_type z, real_type &p, real_type &dp, real_type &err) noexcept {
      p                  = c[0];
      dp                 = 0;
      real_type bound    = std::abs(c[0]);
      const real_type az = std::abs(z);
      for (int i = 1; i <= n; ++i) {
        dp    = dp * z + p;
        p     = p * z + c[i];
        bound = bound * az + std::abs(c[i]);
      }
      err = 4 * n * std::numeric_limits<real_type>::epsilon() * bound;
    }

    // The root of a polynomial monotone on [a, b], where it changes sign: Newton steps from the midpoint, bisection
    // when a step leaves the bracket or does not halve it.
    real_type refine(const real_type *c, int n, real_type a, real_type b, real_type pa) noexcept {
      real_type z = (a + b) / 2;
      for (int iter = 0; iter < 200; ++iter) {
        real_type p = 0, dp = 0, err = 0;
        evaluate(c, n, z, p, dp, err);
        if (p == 0) {
          return z;
        }
        if ((p < 0) == (pa < 0)) {
          a = z;
        } else {
          b = z;
        }
        real_type next = dp != 0 ? z - p / dp : (a + b) / 2;
        if (!(next > a && next < b)) {
          next = (a + b) / 2;
        }
        if (next == z || b - a <= 2 * std::numeric_limits<real_type>::epsilon() * std::max(std::abs(a), std::abs(b))) {
          return next;
        }
        z = next;
      }
      return z;
    }

  }  // namespace

  int polynomial_roots(const real_type *c, int n, real_type *roots) noexcept {
    while (n > 0 && c[0] == 0) {  // the true degree
      ++c;
      --n;
    }
    if (n <= 0) {
      return 0;
    }
    if (n == 1) {
      roots[0] = -c[1] / c[0];
      return 1;
    }
    // critical points: the roots of the derivative
    real_type dc[4];
    for (int i = 0; i < n; ++i) {
      dc[i] = (n - i) * c[i];
    }
    real_type cp[3];
    const int ncp = polynomial_roots(dc, n - 1, cp);
    // every root is within the Cauchy bound 1 + max |c[i] / c[0]|; a root can be that bound to rounding, so the
    // ends of the outer intervals are twice it
    real_type bound = 0;
    for (int i = 1; i <= n; ++i) {
      bound = std::max(bound, std::abs(c[i] / c[0]));
    }
    bound = 2 * (bound + 1);
    // the ends of the intervals of monotonicity
    real_type ends[5];
    int nends     = 0;
    ends[nends++] = -bound;
    for (int i = 0; i < ncp; ++i) {
      if (cp[i] > -bound && cp[i] < bound) {
        ends[nends++] = cp[i];
      }
    }
    ends[nends++] = bound;
    int nr        = 0;
    // sign of the polynomial at each end, 0 when it vanishes to rounding there
    int sign[5];
    real_type value[5];
    for (int i = 0; i < nends; ++i) {
      real_type p = 0, dp = 0, err = 0;
      evaluate(c, n, ends[i], p, dp, err);
      value[i] = p;
      sign[i]  = std::abs(p) <= err ? 0 : (p > 0 ? 1 : -1);
    }
    for (int i = 0; i < nends; ++i) {
      if (sign[i] == 0 && i > 0 && i + 1 < nends) {
        roots[nr++] = ends[i];  // a root at a critical point
      }
      if (i + 1 < nends && sign[i] != 0 && sign[i + 1] != 0 && sign[i] != sign[i + 1]) {
        roots[nr++] = refine(c, n, ends[i], ends[i + 1], value[i]);
      }
    }
    std::sort(roots, roots + nr);
    return nr;
  }

}  // namespace clothoids::detail
