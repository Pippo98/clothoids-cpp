#include "clothoids/g1.hpp"

#include <cmath>
#include <cstddef>
#include <utility>

#include "clothoids/angles.hpp"
#include "clothoids/fresnel.hpp"

namespace clothoids {

  namespace {

    // Coefficients of the initial guess of the Newton iteration.
    constexpr real_type CF[] = { 2.989696028701907,  0.716228953608281, -0.458969738821509,
                                 -0.502821153340377, 0.261062141752652, -0.045854475238709 };

    // Solution in the frame where the chord lies on the x axis.
    struct G1Core {
      Status status{ Status::not_converged };
      int iterations{ 0 };
      real_type r{ 0 };       // chord length
      real_type tx{ 1 };      // chord direction
      real_type ty{ 0 };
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
      c.tx                 = dx / c.r;
      c.ty                 = dy / c.r;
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
                    (CF[0] + xy * (CF[1] + xy * CF[2]) + (CF[3] + xy * CF[4]) * (X + Y) + CF[5] * (X * X + Y * Y));

      // Newton iteration on g(A) = Y_0(2A, delta - A, phi0) = 0; the step is applied also when |g| is below the
      // tolerance. From the guess above it converges in at most 4 iterations.
      real_type g = 0;
      do {
        const FresnelMoments<3> m = generalized_fresnel_moments<3>(2 * A, c.delta - A, c.cos_phi0, c.sin_phi0);
        g                         = m.S[0];
        const real_type dg        = m.C[2] - m.C[1];
        A -= g / dg;
      } while (++c.iterations < opt.max_iterations && std::abs(g) > opt.tolerance);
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

  bool G1ResultDD::ok() const noexcept {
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
    const FresnelMoments<1> f = generalized_fresnel_moments<1>(2 * c.A, c.delta - c.A, c.cos_phi0, c.sin_phi0);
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

  namespace {

    // The G1 solution in the chord frame and its first derivatives with respect to the end angles.
    //
    // With A = dkappa L^2, B = kappa0 L and Z_k = X_k + i Y_k the moments of exp(i psi(t)) on [0, 1], where
    //   psi(t) = phi0 + B t + A t^2 / 2,   B = phi1 - phi0 - A / 2,
    // the solution satisfies L Z_0 = r. Differentiating with respect to p_j (phi0 for j = 0, phi1 for j = 1)
    //   Z_0 L_j + i L Z[psi_A] A_j = -i L Z[psi_j],   psi_A = (t^2 - t) / 2,   psi_0 = 1 - t,   psi_1 = t,
    // a linear system in (L_j, A_j) whose matrix does not depend on j; Z[w] is the combination of the moments with
    // the coefficients of the polynomial w. The system is invariant under rotations, so the chord frame is used.
    struct G1Linearization {
      Status status{ Status::ok };
      real_type L{ 0 }, kappa0{ 0 }, dkappa{ 0 };
      real_type a11{ 0 }, a12{ 0 }, a21{ 0 }, a22{ 0 }, det{ 0 };
      real_type dL[2]{}, dA[2]{};  // derivatives of L and A with respect to phi0 and phi1
      G1Derivatives derivatives{};
      G1PointDerivatives point_derivatives{};

      // Solution of the matrix of the system for the right-hand side (r1, r2): the derivatives of (L, A).
      [[nodiscard]] std::pair<real_type, real_type> solve(real_type r1, real_type r2) const noexcept {
        return { (r1 * a22 - a12 * r2) / det, (a11 * r2 - a21 * r1) / det };
      }
    };

    template <std::size_t N>
    G1Linearization linearize(const G1Core &c, const FresnelMoments<N> &m) noexcept {
      static_assert(N >= 3);
      G1Linearization g;
      g.L = c.r / m.C[0];
      if (!(g.L > 0)) {
        g.status = Status::out_of_range;
        return g;
      }
      const real_type L = g.L;
      g.kappa0          = (c.delta - c.A) / L;
      g.dkappa          = 2 * c.A / L / L;

      const real_type X0 = m.C[0];
      const real_type X1 = m.C[1];
      const real_type X2 = m.C[2];
      const real_type Y0 = m.S[0];
      const real_type Y1 = m.S[1];
      const real_type Y2 = m.S[2];
      g.a11              = X0;
      g.a12              = 0.5 * L * (Y1 - Y2);
      g.a21              = Y0;
      g.a22              = 0.5 * L * (X2 - X1);
      g.det              = g.a11 * g.a22 - g.a12 * g.a21;
      if (!(std::abs(g.det) > 0) || !std::isfinite(g.det)) {
        g.status = Status::singular;
        return g;
      }

      // Right-hand sides -i L Z[psi_j]; B' = c - A'/2 (c = -1 for theta0, +1 for theta1).
      auto fill = [&](int j,
                      real_type cc,
                      real_type r1,
                      real_type r2,
                      real_type &dL,
                      real_type &dk0,
                      real_type &ddk,
                      real_type &dk1) noexcept {
        const auto [L_, A_] = g.solve(r1, r2);
        const real_type B_  = cc - 0.5 * A_;
        g.dL[j]             = L_;
        g.dA[j]             = A_;
        dL                  = L_;
        dk0                 = (B_ - g.kappa0 * L_) / L;
        ddk                 = (A_ / L - 2 * g.dkappa * L_) / L;
        dk1                 = dk0 + L_ * g.dkappa + L * ddk;
      };
      G1Derivatives &d = g.derivatives;
      fill(0,
           -1,
           L * (Y0 - Y1),
           L * (X1 - X0),
           d.length.d_theta0,
           d.kappa0.d_theta0,
           d.dkappa.d_theta0,
           d.kappa1.d_theta0);
      fill(1, 1, L * Y1, -L * X1, d.length.d_theta1, d.kappa0.d_theta1, d.dkappa.d_theta1, d.kappa1.d_theta1);

      // Points: q depends on them through the chord direction phi (theta_j - phi enters, so dq/dphi is minus the sum
      // of the angle derivatives) and the chord length r (q scales with r^p). With t the unit chord and n = t rotated
      // by +90 degrees, dr/dP1 = t and dphi/dP1 = n / r; the derivatives with respect to P0 are the opposite.
      auto points = [&](const AngleSensitivity &a, real_type q, real_type p, PointSensitivity &ps) noexcept {
        const real_type dq_dr   = p * q / c.r;
        const real_type dq_dphi = -(a.d_theta0 + a.d_theta1) / c.r;
        ps.d_x1                 = dq_dr * c.tx - dq_dphi * c.ty;
        ps.d_y1                 = dq_dr * c.ty + dq_dphi * c.tx;
        ps.d_x0                 = -ps.d_x1;
        ps.d_y0                 = -ps.d_y1;
      };
      G1PointDerivatives &pd = g.point_derivatives;
      points(d.length, L, 1, pd.length);
      points(d.kappa0, g.kappa0, -1, pd.kappa0);
      points(d.dkappa, g.dkappa, -2, pd.dkappa);
      points(d.kappa1, g.kappa0 + L * g.dkappa, -1, pd.kappa1);
      return g;
    }

  }  // namespace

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
    const G1Linearization g = linearize(c,
                                        generalized_fresnel_moments<3>(2 * c.A, c.delta - c.A, c.cos_phi0, c.sin_phi0));
    if (g.status == Status::out_of_range) {
      res.status = g.status;
      return res;
    }
    res.curve = ClothoidCurve(x0, y0, theta0, g.kappa0, g.dkappa, g.L);
    if (g.status != Status::ok) {
      res.status = g.status;
      return res;
    }
    res.derivatives       = g.derivatives;
    res.point_derivatives = g.point_derivatives;
    return res;
  }

  G1ResultDD build_G1_DD(real_type x0,
                         real_type y0,
                         real_type theta0,
                         real_type x1,
                         real_type y1,
                         real_type theta1,
                         const G1Options &options) noexcept {
    const G1Core c = solve_core(x0, y0, theta0, x1, y1, theta1, options);
    G1ResultDD res;
    res.status     = c.status;
    res.iterations = c.iterations;
    if (c.status != Status::ok) {
      return res;
    }
    const FresnelMoments<5> m = generalized_fresnel_moments<5>(2 * c.A, c.delta - c.A, c.cos_phi0, c.sin_phi0);
    const G1Linearization g   = linearize(c, m);
    if (g.status == Status::out_of_range) {
      res.status = g.status;
      return res;
    }
    res.curve = ClothoidCurve(x0, y0, theta0, g.kappa0, g.dkappa, g.L);
    if (g.status != Status::ok) {
      res.status = g.status;
      return res;
    }
    res.derivatives       = g.derivatives;
    res.point_derivatives = g.point_derivatives;

    // psi is linear in (phi0, phi1, A), so the second partial derivatives of Z_0 are -Z[psi_a psi_b]. Differentiating
    // the first order system with respect to p_k, and using i L Z[psi'_j] = -Z_0 L_j from it, gives
    //   Z_0 L_jk + i L Z[psi_A] A_jk = 2 L_j L_k Z_0 / L + L Z[psi'_j psi'_k],
    // where psi'_j = psi_A A_j + psi_j is the total derivative of psi: the same matrix as the first order system.
    const real_type L           = g.L;
    const G1Derivatives &d      = g.derivatives;
    const real_type d_kappa0[2] = { d.kappa0.d_theta0, d.kappa0.d_theta1 };
    const real_type d_dkappa[2] = { d.dkappa.d_theta0, d.dkappa.d_theta1 };
    struct Poly {
      real_type c0, c1, c2;  // c0 + c1 t + c2 t^2
    };
    auto psi_dot = [&](int j) noexcept {
      const real_type h = 0.5 * g.dA[j];
      return j == 0 ? Poly{ 1, -1 - h, h } : Poly{ 0, 1 - h, h };
    };
    auto second = [&](int j, int k, real_type &dL, real_type &dk0, real_type &ddk, real_type &dk1) noexcept {
      const Poly p = psi_dot(j);
      const Poly q = psi_dot(k);
      // coefficients of p q, degree 4
      const real_type w[5] = { p.c0 * q.c0,
                               p.c0 * q.c1 + p.c1 * q.c0,
                               p.c0 * q.c2 + p.c1 * q.c1 + p.c2 * q.c0,
                               p.c1 * q.c2 + p.c2 * q.c1,
                               p.c2 * q.c2 };
      real_type zx         = 0;
      real_type zy         = 0;
      for (std::size_t i = 0; i < 5; ++i) {
        zx += w[i] * m.C[i];
        zy += w[i] * m.S[i];
      }
      const real_type Lj  = g.dL[j];
      const real_type Lk  = g.dL[k];
      const real_type f   = 2 * Lj * Lk / L;
      const auto [L2, A2] = g.solve(f * m.C[0] + L * zx, f * m.S[0] + L * zy);
      const real_type B2  = -0.5 * A2;
      const real_type k0j = d_kappa0[j];
      const real_type k0k = d_kappa0[k];
      const real_type dkj = d_dkappa[j];
      const real_type dkk = d_dkappa[k];
      // kappa0 L = B, dkappa L^2 = A, kappa1 = kappa0 + L dkappa, differentiated twice
      dL  = L2;
      dk0 = (B2 - k0j * Lk - k0k * Lj - g.kappa0 * L2) / L;
      ddk = (A2 - 2 * L * (dkj * Lk + dkk * Lj) - 2 * g.dkappa * (Lj * Lk + L * L2)) / (L * L);
      dk1 = dk0 + L2 * g.dkappa + Lj * dkk + Lk * dkj + L * ddk;
    };
    G1SecondDerivatives &s = res.second_derivatives;
    second(0,
           0,
           s.length.d_theta0_theta0,
           s.kappa0.d_theta0_theta0,
           s.dkappa.d_theta0_theta0,
           s.kappa1.d_theta0_theta0);
    second(0,
           1,
           s.length.d_theta0_theta1,
           s.kappa0.d_theta0_theta1,
           s.dkappa.d_theta0_theta1,
           s.kappa1.d_theta0_theta1);
    second(1,
           1,
           s.length.d_theta1_theta1,
           s.kappa0.d_theta1_theta1,
           s.dkappa.d_theta1_theta1,
           s.kappa1.d_theta1_theta1);
    return res;
  }

}  // namespace clothoids
