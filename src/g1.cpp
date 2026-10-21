#include "clothoids/g1.hpp"

#include <cmath>

#include "clothoids/angles.hpp"
#include "clothoids/fresnel.hpp"

namespace clothoids {

  namespace {

    // Coefficients of the initial guess of the Newton iteration.
    constexpr real_type CF[] = { 2.989696028701907,  0.716228953608281,
                                 -0.458969738821509, -0.502821153340377,
                                 0.261062141752652,  -0.045854475238709 };

    // Solution in the frame where the chord lies on the x axis.
    struct G1Core {
      Status status{ Status::not_converged };
      int iterations{ 0 };
      real_type r{ 0 };       // chord length
      real_type phi0{ 0 };    // angles relative to the chord
      real_type cos_phi0{ 1 };
      real_type sin_phi0{ 0 };
      real_type delta{ 0 };   // phi1 - phi0
      real_type A{ 0 };       // dkappa L^2 / 2
      real_type length{ 0 };  // L
    };

    G1Core solve_core(real_type x0,
                      real_type y0,
                      real_type theta0,
                      real_type x1,
                      real_type y1,
                      real_type theta1,
                      const G1Options &opt) noexcept {
      G1Core c;
      const real_type dx = x1 - x0;
      const real_type dy = y1 - y0;
      c.r                = std::hypot(dx, dy);
      if (!(c.r > 0)) {  // also rejects NaN
        c.status = Status::invalid_input;
        return c;
      }
      const real_type phi  = std::atan2(dy, dx);
      const real_type phi0 = remove_2pi(theta0 - phi);
      const real_type phi1 = remove_2pi(theta1 - phi);
      c.phi0               = phi0;
      c.cos_phi0           = std::cos(phi0);
      c.sin_phi0           = std::sin(phi0);
      c.delta              = phi1 - phi0;

      // Initial guess.
      real_type X        = phi0 / pi;
      real_type Y        = phi1 / pi;
      const real_type xy = X * Y;
      Y *= Y;
      X *= X;
      real_type A = (phi0 + phi1) *
                    (CF[0] + xy * (CF[1] + xy * CF[2]) +
                     (CF[3] + xy * CF[4]) * (X + Y) + CF[5] * (X * X + Y * Y));

      // Newton iteration on g(A) = Y_0(2A, delta - A, phi0) = 0; the step is
      // applied also when |g| is below the tolerance. From the guess above it
      // converges in at most 4 iterations.
      real_type g = 0;
      do {
        const FresnelMoments<3> m = generalized_fresnel_moments<3>(2 * A,
                                                                   c.delta - A,
                                                                   c.cos_phi0,
                                                                   c.sin_phi0);
        g                         = m.S[0];
        const real_type dg        = m.C[2] - m.C[1];
        A -= g / dg;
      } while (++c.iterations < opt.max_iterations &&
               std::abs(g) > opt.tolerance);
      c.A = A;

      if (!(std::abs(g) <= opt.tolerance)) {
        c.status = Status::not_converged;
        return c;
      }
      c.status = Status::ok;
      return c;
    }

  }  // namespace

  bool G1Result::ok() const noexcept {
    return status == Status::ok;
  }

  bool G1ResultD::ok() const noexcept {
    return status == Status::ok;
  }

  G1Result build_G1(real_type x0,
                    real_type y0,
                    real_type theta0,
                    real_type x1,
                    real_type y1,
                    real_type theta1,
                    const G1Options &options) noexcept {
    const G1Core c = solve_core(x0, y0, theta0, x1, y1, theta1, options);
    G1Result res;
    res.status     = c.status;
    res.iterations = c.iterations;
    if (c.status != Status::ok) {
      return res;
    }
    const FresnelMoments<1> f = generalized_fresnel_moments<1>(2 * c.A,
                                                               c.delta - c.A,
                                                               c.cos_phi0,
                                                               c.sin_phi0);
    const real_type L         = c.r / f.C[0];
    if (!(L > 0)) {
      res.status = Status::out_of_range;
      return res;
    }
    const real_type kappa0 = (c.delta - c.A) / L;
    const real_type dkappa = 2 * c.A / L / L;
    res.curve              = ClothoidCurve(x0, y0, theta0, kappa0, dkappa, L);
    return res;
  }

  G1ResultD build_G1_D(real_type x0,
                       real_type y0,
                       real_type theta0,
                       real_type x1,
                       real_type y1,
                       real_type theta1,
                       const G1Options &options) noexcept {
    const G1Core c = solve_core(x0, y0, theta0, x1, y1, theta1, options);
    G1ResultD res;
    res.status     = c.status;
    res.iterations = c.iterations;
    if (c.status != Status::ok) {
      return res;
    }
    // The moments in the chord frame give both the length and the
    // derivatives (the linear system below is invariant under rotations).
    const FresnelMoments<3> m = generalized_fresnel_moments<3>(2 * c.A,
                                                               c.delta - c.A,
                                                               c.cos_phi0,
                                                               c.sin_phi0);
    const real_type L         = c.r / m.C[0];
    if (!(L > 0)) {
      res.status = Status::out_of_range;
      return res;
    }
    const real_type kappa0 = (c.delta - c.A) / L;
    const real_type dkappa = 2 * c.A / L / L;
    res.curve              = ClothoidCurve(x0, y0, theta0, kappa0, dkappa, L);

    // Differentiate, with A = dkappa L^2 and B = kappa0 L,
    //   x1 - x0 = L X_0(A, B, theta0)
    //   y1 - y0 = L Y_0(A, B, theta0)
    //   theta1  = theta0 + B + A / 2
    // and eliminate B' = c - A'/2 (c = -1 for theta0, +1 for theta1).
    const real_type X0  = m.C[0];
    const real_type X1  = m.C[1];
    const real_type X2  = m.C[2];
    const real_type Y0  = m.S[0];
    const real_type Y1  = m.S[1];
    const real_type Y2  = m.S[2];
    const real_type a11 = X0;
    const real_type a12 = 0.5 * L * (Y1 - Y2);
    const real_type a21 = Y0;
    const real_type a22 = 0.5 * L * (X2 - X1);
    const real_type det = a11 * a22 - a12 * a21;
    if (!(std::abs(det) > 0) || !std::isfinite(det)) {
      res.status = Status::singular;
      return res;
    }

    G1Derivatives &d = res.derivatives;
    auto fill        = [&](real_type cc,
                           real_type r1,
                           real_type r2,
                           real_type &dL,
                           real_type &dk0,
                           real_type &ddk,
                           real_type &dk1) {
      const real_type L_ = (r1 * a22 - a12 * r2) / det;
      const real_type A_ = (a11 * r2 - a21 * r1) / det;
      const real_type B_ = cc - 0.5 * A_;
      dL                 = L_;
      dk0                = (B_ - kappa0 * L_) / L;
      ddk                = (A_ / L - 2 * dkappa * L_) / L;
      dk1                = dk0 + L_ * dkappa + L * ddk;
    };
    fill(-1,
         L * (Y0 - Y1),
         L * (X1 - X0),
         d.length.d_theta0,
         d.kappa0.d_theta0,
         d.dkappa.d_theta0,
         d.kappa1.d_theta0);
    fill(1,
         L * Y1,
         -L * X1,
         d.length.d_theta1,
         d.kappa0.d_theta1,
         d.dkappa.d_theta1,
         d.kappa1.d_theta1);
    return res;
  }

}  // namespace clothoids
