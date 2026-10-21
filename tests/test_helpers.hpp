// Utilities shared by the unit tests.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <numbers>

#include "clothoids/angles.hpp"
#include "clothoids/clothoid_curve.hpp"
#include "data/reference_types.hpp"

namespace test {

  // Composite Gauss-Legendre quadrature of f on [a, b].
  class Quadrature {
   public:
    Quadrature() {
      // nodes of the 20 point rule on [-1, 1] by Newton on P_20
      constexpr int n = static_cast<int>(N);
      for (int i = 0; i < n; ++i) {
        double x  = std::cos(std::numbers::pi * (i + 0.75) / (n + 0.5));
        double dp = 0;
        for (int it = 0; it < 100; ++it) {
          double p0 = 1;
          double p1 = x;
          for (int k = 2; k <= n; ++k) {
            const double p2 = ((2 * k - 1) * x * p1 - (k - 1) * p0) / k;
            p0              = p1;
            p1              = p2;
          }
          dp              = n * (x * p1 - p0) / (x * x - 1);
          const double dx = p1 / dp;
          x -= dx;
          if (std::abs(dx) < 1e-16) {
            break;
          }
        }
        m_x[static_cast<std::size_t>(i)] = x;
        m_w[static_cast<std::size_t>(i)] = 2 / ((1 - x * x) * dp * dp);
      }
    }

    double integrate(const std::function<double(double)> &f,
                     double a,
                     double b,
                     int intervals = 64) const {
      double sum     = 0;
      const double h = (b - a) / intervals;
      for (int j = 0; j < intervals; ++j) {
        const double c = a + (j + 0.5) * h;
        for (std::size_t i = 0; i < N; ++i) {
          sum += m_w[i] * f(c + 0.5 * h * m_x[i]);
        }
      }
      return 0.5 * h * sum;
    }

   private:
    static constexpr std::size_t N = 20;
    std::array<double, N> m_x{};
    std::array<double, N> m_w{};
  };

  inline const Quadrature &quadrature() {
    static const Quadrature q;
    return q;
  }

  inline clothoids::ClothoidCurve make_curve(const reference::CurveParams &p) {
    return { p.x0, p.y0, p.theta0, p.kappa0, p.dkappa, p.length };
  }

  // Distance between two angles modulo 2 pi.
  inline double angle_distance(double a, double b) {
    return std::abs(clothoids::remove_2pi(a - b));
  }

  // |a - b| scaled by max(1, |b|).
  inline double scaled_error(double a, double b) {
    return std::abs(a - b) / std::max(1.0, std::abs(b));
  }

  // Largest difference between the parameters of two curves; the initial
  // angles are compared modulo 2 pi.
  inline double curve_distance(const clothoids::ClothoidCurve &c,
                               const reference::CurveParams &p) {
    double e = 0;
    e        = std::max(e, scaled_error(c.x_begin(), p.x0));
    e        = std::max(e, scaled_error(c.y_begin(), p.y0));
    e        = std::max(e, angle_distance(c.theta_begin(), p.theta0));
    e        = std::max(e, scaled_error(c.kappa_begin(), p.kappa0));
    e        = std::max(e, scaled_error(c.dkappa(), p.dkappa));
    e        = std::max(e, scaled_error(c.length(), p.length));
    return e;
  }

}  // namespace test
