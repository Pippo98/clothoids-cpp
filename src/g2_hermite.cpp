// G2 Hermite solvers. Each problem is first mapped to a reference frame where
// the two points are (-1, 0) and (1, 0), solved there with a Newton method and
// then mapped back.

#include "clothoids/g2_hermite.hpp"

#include <cmath>

#include "clothoids/angles.hpp"
#include "clothoids/fresnel.hpp"
#include "clothoids/g1.hpp"
#include "linear_algebra.hpp"

namespace clothoids {

  namespace {

    constexpr real_type power2(real_type a) noexcept {
      return a * a;
    }
    constexpr real_type power3(real_type a) noexcept {
      return a * a * a;
    }
    constexpr real_type power4(real_type a) noexcept {
      return power2(a * a);
    }

    // Segment that ends at (x, y) with angle theta and curvature kappa.
    ClothoidCurve curve_ending_at(const CurveState &p,
                                  real_type dkappa,
                                  real_type length) noexcept {
      ClothoidCurve c(p.x, p.y, p.theta, p.kappa, dkappa, length);
      c.change_curvilinear_origin(-length, length);
      return c;
    }

    // ---------------------------------------------------------------------
    // Clothoid + clothoid.
    // ---------------------------------------------------------------------
    class TwoArc {
     public:
      TwoArc(const CurveState &p0, const CurveState &p1) noexcept
          : m_p0(p0),
            m_p1(p1) {}

      G2Solution<2> solve(const G2Options &opt) noexcept {
        G2Solution<2> sol;
        const real_type dx = m_p1.x - m_p0.x;
        const real_type dy = m_p1.y - m_p0.y;
        m_lambda           = 0.5 * std::hypot(dx, dy);
        if (!(m_lambda > 0)) {
          sol.status = Status::invalid_input;
          return sol;
        }
        const real_type phi = std::atan2(dy, dx);
        m_th0               = m_p0.theta - phi;
        m_th1               = m_p1.theta - phi;
        m_k0                = m_p0.kappa * m_lambda;
        m_k1                = m_p1.kappa * m_lambda;
        m_DeltaK            = m_k1 - m_k0;
        m_DeltaTheta        = m_th1 - m_th0;
        m_cos0              = std::cos(m_th0);
        m_sin0              = std::sin(m_th0);
        m_cos1              = std::cos(m_th1);
        m_sin1              = std::sin(m_th1);

        detail::Solve2x2 solver;
        real_type X[2]{ 0.5, 2 };
        int iter       = 0;
        bool converged = false;
        do {
          real_type F[2], J[2][2], d[2];
          eval_FJ(X, F, J);
          if (!solver.factorize(J)) {
            break;
          }
          // TOFIX: as in the original, the result of solve() (false when the
          // system is singular and inconsistent) is not checked.
          static_cast<void>(solver.solve(F, d));
          const real_type lenF = std::hypot(F[0], F[1]);
          // Affine invariant damped Newton step.
          real_type XX[2];
          const real_type nd = std::hypot(d[0], d[1]);
          bool step_found    = false;
          real_type tau      = 2;
          do {
            real_type dd[2], FF[2];
            tau /= 2;
            XX[0] = X[0] - tau * d[0];
            XX[1] = X[1] - tau * d[1];
            eval_F(XX, FF);
            static_cast<void>(solver.solve(FF, dd));
            step_found = std::hypot(dd[0], dd[1]) <=
                             (1 - tau / 2) * nd + 1e-6 &&
                         XX[0] > 0 && XX[0] < 1 && XX[1] > 0;
          } while (tau > 1e-6 && !step_found);
          if (!step_found) {
            break;
          }
          X[0]      = XX[0];
          X[1]      = XX[1];
          converged = lenF < opt.tolerance;
        } while (++iter < opt.max_iterations && !converged);

        sol.iterations = iter;
        if (!converged) {
          sol.status = Status::not_converged;
          return sol;
        }
        if (!(X[1] > 0 && X[0] > 0 && X[0] < 1)) {
          sol.status = Status::out_of_range;
          return sol;
        }
        build_solution(X[0], X[1], sol);
        sol.status = Status::ok;
        return sol;
      }

     private:
      void eval_A(real_type alpha, real_type L, real_type &A) const noexcept {
        const real_type K  = m_k0 + m_k1;
        const real_type aK = alpha * m_DeltaK;
        A                  = alpha * (L * (aK - K) + 2 * m_DeltaTheta);
      }

      void eval_A(real_type alpha,
                  real_type L,
                  real_type &A,
                  real_type &A_1,
                  real_type &A_2) const noexcept {
        const real_type K  = m_k0 + m_k1;
        const real_type aK = alpha * m_DeltaK;
        A                  = alpha * (L * (aK - K) + 2 * m_DeltaTheta);
        A_1                = (2 * aK - K) * L + 2 * m_DeltaTheta;
        A_2                = alpha * (aK - K);
      }

      // The angle th enters through cos_th and sin_th (fixed in the solve).
      void eval_G(real_type alpha,
                  real_type L,
                  real_type cos_th,
                  real_type sin_th,
                  real_type k,
                  real_type G[2]) const noexcept {
        real_type A;
        eval_A(alpha, L, A);
        const FresnelMoments<1> f = generalized_fresnel_moments<1>(
            A,
            alpha * k * L,
            cos_th,
            sin_th);
        G[0] = alpha * f.C[0];
        G[1] = alpha * f.S[0];
      }

      void eval_G(real_type alpha,
                  real_type L,
                  real_type cos_th,
                  real_type sin_th,
                  real_type k,
                  real_type G[2],
                  real_type G_1[2],
                  real_type G_2[2]) const noexcept {
        real_type A, A_1, A_2;
        eval_A(alpha, L, A, A_1, A_2);
        const real_type ak        = alpha * k;
        const real_type Lk        = L * k;
        const FresnelMoments<3> m = generalized_fresnel_moments<3>(A,
                                                                   ak * L,
                                                                   cos_th,
                                                                   sin_th);
        const auto &X             = m.C;
        const auto &Y             = m.S;

        G[0]   = alpha * X[0];
        G_1[0] = X[0] - alpha * (Y[2] * A_1 / 2 + Y[1] * Lk);
        G_2[0] = -alpha * (Y[2] * A_2 / 2 + Y[1] * ak);

        G[1]   = alpha * Y[0];
        G_1[1] = Y[0] + alpha * (X[2] * A_1 / 2 + X[1] * Lk);
        G_2[1] = alpha * (X[2] * A_2 / 2 + X[1] * ak);
      }

      void eval_F(const real_type vars[2], real_type F[2]) const noexcept {
        const real_type alpha = vars[0];
        const real_type L     = vars[1];
        real_type G[2];
        eval_G(alpha, L, m_cos0, m_sin0, m_k0, G);
        F[0] = G[0] - 2 / L;
        F[1] = G[1];
        eval_G(alpha - 1, L, m_cos1, m_sin1, m_k1, G);
        F[0] -= G[0];
        F[1] -= G[1];
      }

      void eval_FJ(const real_type vars[2],
                   real_type F[2],
                   real_type J[2][2]) const noexcept {
        const real_type alpha = vars[0];
        const real_type L     = vars[1];
        real_type G[2], G_1[2], G_2[2];

        eval_G(alpha, L, m_cos0, m_sin0, m_k0, G, G_1, G_2);
        F[0]    = G[0] - 2 / L;
        F[1]    = G[1];
        J[0][0] = G_1[0];
        J[1][0] = G_1[1];
        J[0][1] = G_2[0] + 2 / (L * L);
        J[1][1] = G_2[1];

        eval_G(alpha - 1, L, m_cos1, m_sin1, m_k1, G, G_1, G_2);
        F[0] -= G[0];
        F[1] -= G[1];
        J[0][0] -= G_1[0];
        J[1][0] -= G_1[1];
        J[0][1] -= G_2[0];
        J[1][1] -= G_2[1];
      }

      void build_solution(real_type alpha,
                          real_type L,
                          G2Solution<2> &sol) const noexcept {
        const real_type beta = 1 - alpha;
        real_type s0         = L * alpha;
        real_type s1         = L * beta;
        const real_type tmp  = 2 * m_DeltaTheta - L * (m_k0 + m_k1);
        const real_type A0   = alpha * (s0 * m_DeltaK + tmp);
        const real_type A1   = beta * (s1 * m_DeltaK - tmp);
        real_type dk0        = A0 / (s0 * s0);
        real_type dk1        = A1 / (s1 * s1);
        // back from the reference frame
        s0 *= m_lambda;
        s1 *= m_lambda;
        dk0 /= m_lambda * m_lambda;
        dk1 /= m_lambda * m_lambda;
        sol.segments[0] = ClothoidCurve(m_p0.x,
                                        m_p0.y,
                                        m_p0.theta,
                                        m_p0.kappa,
                                        dk0,
                                        s0);
        sol.segments[1] = curve_ending_at(m_p1, dk1, s1);
      }

      CurveState m_p0;
      CurveState m_p1;
      real_type m_lambda{ 0 };
      real_type m_th0{ 0 };
      real_type m_th1{ 0 };
      real_type m_k0{ 0 };
      real_type m_k1{ 0 };
      real_type m_DeltaK{ 0 };
      real_type m_DeltaTheta{ 0 };
      real_type m_cos0{ 1 }, m_sin0{ 0 }, m_cos1{ 1 }, m_sin1{ 0 };
    };

    // ---------------------------------------------------------------------
    // Clothoid + segment + clothoid.
    // ---------------------------------------------------------------------
    class ClothoidLineClothoid {
     public:
      ClothoidLineClothoid(const CurveState &p0, const CurveState &p1) noexcept
          : m_p0(p0),
            m_p1(p1) {}

      G2Solution<3> solve(const G2Options &opt) noexcept {
        G2Solution<3> sol;
        const real_type dx = m_p1.x - m_p0.x;
        const real_type dy = m_p1.y - m_p0.y;
        m_lambda           = 0.5 * std::hypot(dx, dy);
        // The construction divides by both curvatures.
        if (!(m_lambda > 0) || m_p0.kappa == 0 || m_p1.kappa == 0) {
          sol.status = Status::invalid_input;
          return sol;
        }
        const real_type phi = std::atan2(dy, dx);
        m_th0               = m_p0.theta - phi;
        m_th1               = m_p1.theta - phi;
        m_k0                = m_p0.kappa * m_lambda;
        m_k1                = m_p1.kappa * m_lambda;

        real_type thM  = 0;
        int iter       = 0;
        bool converged = false;
        do {
          real_type D0              = thM - m_th0;
          real_type D1              = thM - m_th1;
          const FresnelMoments<3> A = generalized_fresnel_moments<3>(2 * D0,
                                                                     -2 * D0,
                                                                     D0);
          const FresnelMoments<3> B = generalized_fresnel_moments<3>(2 * D1,
                                                                     -2 * D1,
                                                                     D1);
          const real_type F         = D0 * m_k1 * A.S[0] - D1 * m_k0 * B.S[0] -
                                      m_k0 * m_k1 * std::sin(thM);
          const real_type dF = D0 * m_k1 * (A.C[2] - 2 * A.C[1] + A.C[0]) -
                               D1 * m_k0 * (B.C[2] - 2 * B.C[1] + B.C[0]) -
                               m_k0 * m_k1 * std::cos(thM) + m_k1 * A.S[0] -
                               m_k0 * B.S[0];
          if (std::abs(dF) < 1e-10) {
            break;
          }
          const real_type d = F / dF;
          // Affine invariant damped Newton step.
          real_type thM1  = thM;
          bool step_found = false;
          real_type tau   = 2;
          do {
            tau /= 2;
            thM1               = thM - tau * d;
            D0                 = thM1 - m_th0;
            D1                 = thM1 - m_th1;
            const FresnelCS a  = generalized_fresnel_cs(2 * D0, -2 * D0, D0);
            const FresnelCS b  = generalized_fresnel_cs(2 * D1, -2 * D1, D1);
            const real_type FF = D0 * m_k1 * a.S - D1 * m_k0 * b.S -
                                 m_k0 * m_k1 * std::sin(thM1);
            const real_type dd = FF / dF;
            step_found = std::abs(dd) <= (1 - tau / 2) * std::abs(d) + 1e-6;
          } while (tau > 1e-6 && !step_found);
          if (!step_found) {
            break;
          }
          thM       = thM1;
          converged = std::abs(d) < opt.tolerance;
        } while (++iter < opt.max_iterations && !converged);

        sol.iterations = iter;
        if (!converged) {
          sol.status = Status::not_converged;
          return sol;
        }
        const real_type D0 = thM - m_th0;
        const real_type D1 = thM - m_th1;
        const FresnelCS a  = generalized_fresnel_cs(2 * D0, -2 * D0, D0);
        const FresnelCS b  = generalized_fresnel_cs(2 * D1, -2 * D1, D1);
        const real_type sM = std::cos(thM) + D1 * b.C / m_k1 - D0 * a.C / m_k0;
        if (!(sM > 0 && sM < 1e100) || !build_solution(sM, thM, sol)) {
          sol.status = Status::out_of_range;
          return sol;
        }
        sol.status = Status::ok;
        return sol;
      }

     private:
      bool build_solution(real_type sM,
                          real_type thM,
                          G2Solution<3> &sol) const noexcept {
        const real_type dk0 = 0.5 * power2(m_k0 / m_lambda) / (m_th0 - thM);
        const real_type dk1 = 0.5 * power2(m_k1 / m_lambda) / (m_th1 - thM);
        const real_type L0  = 2 * m_lambda * (thM - m_th0) / m_k0;
        const real_type L1  = 2 * m_lambda * (m_th1 - thM) / m_k1;
        if (!(L0 > 0 && L1 > 0)) {
          return false;
        }
        const ClothoidCurve S0(m_p0.x, m_p0.y, m_p0.theta, m_p0.kappa, dk0, L0);
        const Vec2 e    = S0.end_point();
        sol.segments[0] = S0;
        sol.segments[1] = ClothoidCurve(e.x,
                                        e.y,
                                        S0.theta_end(),
                                        0,
                                        0,
                                        2 * sM * m_lambda);
        sol.segments[2] = curve_ending_at(m_p1, dk1, L1);
        return true;
      }

      CurveState m_p0;
      CurveState m_p1;
      real_type m_lambda{ 0 };
      real_type m_th0{ 0 };
      real_type m_th1{ 0 };
      real_type m_k0{ 0 };
      real_type m_k1{ 0 };
    };

    // ---------------------------------------------------------------------
    // Clothoid + clothoid + clothoid.
    // ---------------------------------------------------------------------
    class ThreeArc {
     public:
      ThreeArc(const CurveState &p0, const CurveState &p1) noexcept
          : m_p0(p0),
            m_p1(p1) {}

      // Free lengths: s0 and s1 from the G1 guess.
      G2Solution<3> solve(const G2ThreeArcOptions &opt) noexcept {
        G2Solution<3> sol;
        if (!setup_frame(sol)) {
          return sol;
        }
        real_type Dmax = opt.max_angle_variation;
        real_type dmax = opt.max_angle_divergence;
        if (Dmax <= 0) {
          Dmax = pi;
        }
        if (dmax <= 0) {
          dmax = pi / 8;
        }
        if (Dmax > two_pi) {
          Dmax = two_pi;
        }
        if (dmax > pi / 4) {
          dmax = pi / 4;
        }

        const G1Result guess = build_G1(-1, 0, m_th0, 1, 0, m_th1);
        if (!guess.ok()) {
          sol.status = guess.status;
          return sol;
        }
        const ClothoidCurve &SG = guess.curve;
        const real_type kA      = SG.kappa_begin();
        const real_type kB      = SG.kappa_end();
        const real_type dk      = std::abs(SG.dkappa());
        const real_type L3      = SG.length() / 3;

        real_type tmp = 0.5 * std::abs(m_K0 - kA) / dmax;
        m_s0          = L3;
        if (tmp * m_s0 > 1) {
          m_s0 = 1 / tmp;
        }
        tmp = (std::abs(m_K0 + kA) + m_s0 * dk) / (2 * Dmax);
        if (tmp * m_s0 > 1) {
          m_s0 = 1 / tmp;
        }

        tmp  = 0.5 * std::abs(m_K1 - kB) / dmax;
        m_s1 = L3;
        if (tmp * m_s1 > 1) {
          m_s1 = 1 / tmp;
        }
        tmp = (std::abs(m_K1 + kB) + m_s1 * dk) / (2 * Dmax);
        if (tmp * m_s1 > 1) {
          m_s1 = 1 / tmp;
        }

        const real_type dth   = std::abs(m_th0 - m_th1) / two_pi;
        const real_type scale = power3(std::cos(power4(dth) * half_pi));
        m_s0 *= scale;
        m_s1 *= scale;

        const real_type L   = (3 * L3 - m_s0 - m_s1) / 2;
        const real_type thM = SG.theta(m_s0 + L);
        m_th0               = SG.theta_begin();
        m_th1               = SG.theta_end();
        setup_coefficients();
        return newton(L, thM, opt, sol);
      }

      // Assigned lengths of the first and last arc.
      G2Solution<3> solve_fixed_length(real_type s0,
                                       real_type s1,
                                       const G2ThreeArcOptions &opt) noexcept {
        G2Solution<3> sol;
        if (!setup_frame(sol)) {
          return sol;
        }
        if (!(s0 > 0 && s1 > 0)) {
          sol.status = Status::invalid_input;
          return sol;
        }
        const G1Result guess = build_G1(-1, 0, m_th0, 1, 0, m_th1);
        if (!guess.ok()) {
          sol.status = guess.status;
          return sol;
        }
        const ClothoidCurve &SG = guess.curve;
        m_s0                    = s0 * m_Lscale;
        m_s1                    = s1 * m_Lscale;
        const real_type L       = (SG.length() - m_s0 - m_s1) / 2;
        const real_type thM     = SG.theta(m_s0 + L);
        m_th0                   = SG.theta_begin();
        m_th1                   = SG.theta_end();
        setup_coefficients();
        return newton(L, thM, opt, sol);
      }

     private:
      bool setup_frame(G2Solution<3> &sol) noexcept {
        const real_type dx = m_p1.x - m_p0.x;
        const real_type dy = m_p1.y - m_p0.y;
        const real_type d  = std::hypot(dx, dy);
        if (!(d > 0) || !std::isfinite(d)) {
          sol.status = Status::invalid_input;
          return false;
        }
        m_phi    = std::atan2(dy, dx);
        m_Lscale = 2 / d;
        m_th0    = normalize_angle(m_p0.theta - m_phi);
        m_th1    = normalize_angle(m_p1.theta - m_phi);
        m_K0     = m_p0.kappa / m_Lscale;
        m_K1     = m_p1.kappa / m_Lscale;
        return true;
      }

      void setup_coefficients() noexcept {
        m_cos0 = std::cos(m_th0);
        m_sin0 = std::sin(m_th0);
        m_cos1 = std::cos(m_th1);
        m_sin1 = std::sin(m_th1);
        m_K0 *= m_s0;
        m_K1 *= m_s1;
        const real_type t0 = 2 * m_th0 + m_K0;
        const real_type t1 = 2 * m_th1 - m_K1;
        m_c0               = m_s0 * m_s1;
        m_c1               = 2 * m_s0;
        m_c2  = 0.25 * ((m_K1 - 6 * (m_K0 + m_th0) - 2 * m_th1) * m_s0 -
                        3 * m_K0 * m_s1);
        m_c3  = -m_c0 * (m_K0 + m_th0);
        m_c4  = 2 * m_s1;
        m_c5  = 0.25 * ((6 * (m_K1 - m_th1) - m_K0 - 2 * m_th0) * m_s1 +
                        3 * m_K1 * m_s0);
        m_c6  = m_c0 * (m_K1 - m_th1);
        m_c7  = -0.5 * (m_s0 + m_s1);
        m_c8  = m_th0 + m_th1 + 0.5 * (m_K0 - m_K1);
        m_c9  = 0.25 * (t1 * m_s0 + t0 * m_s1);
        m_c10 = 0.5 * (m_s1 - m_s0);
        m_c11 = 0.5 * (m_th1 - m_th0) - 0.25 * (m_K0 + m_K1);
        m_c12 = 0.25 * (t1 * m_s0 - t0 * m_s1);
        m_c13 = 0.5 * m_s0 * m_s1;
        m_c14 = 0.75 * (m_s0 + m_s1);
      }

      void eval_FJ(const real_type vars[2],
                   real_type F[2],
                   real_type J[2][2]) const noexcept {
        const real_type sM  = vars[0];
        const real_type thM = vars[1];

        const real_type dsM   = 1.0 / (m_c13 + (m_c14 + sM) * sM);
        const real_type dsMsM = dsM * sM;
        const real_type dK0   = dsM *
                                (m_c0 * thM +
                                 sM * (m_c1 * thM + m_c2 - sM * m_K0) + m_c3);
        const real_type dK1   = dsM *
                                (m_c0 * thM +
                                 sM * (m_c4 * thM + m_c5 + sM * m_K1) + m_c6);
        const real_type dKM   = dsMsM *
                                (thM * (m_c7 - 2 * sM) + m_c8 * sM + m_c9);
        const real_type KM    = dsMsM * (m_c10 * thM + m_c11 * sM + m_c12);

        const real_type cos_thM    = std::cos(thM);
        const real_type sin_thM    = std::sin(thM);
        const FresnelMoments<3> A  = generalized_fresnel_moments<3>(dK0,
                                                                    m_K0,
                                                                    m_cos0,
                                                                    m_sin0);
        const FresnelMoments<3> B  = generalized_fresnel_moments<3>(dK1,
                                                                    -m_K1,
                                                                    m_cos1,
                                                                    m_sin1);
        const FresnelMoments<3> Mp = generalized_fresnel_moments<3>(dKM,
                                                                    KM,
                                                                    cos_thM,
                                                                    sin_thM);
        const FresnelMoments<3> Mm = generalized_fresnel_moments<3>(dKM,
                                                                    -KM,
                                                                    cos_thM,
                                                                    sin_thM);

        // in the reference problem dx = 2, dy = 0
        const real_type t0 = Mp.C[0] + Mm.C[0];
        const real_type t1 = Mp.S[0] + Mm.S[0];
        F[0]               = m_s0 * A.C[0] + m_s1 * B.C[0] + sM * t0 - 2;
        F[1]               = m_s0 * A.S[0] + m_s1 * B.S[0] + sM * t1;

        const real_type dsM2 = dsM * dsM;
        const real_type g0   = -(2 * sM + m_c14) * dsM2;
        const real_type g1   = (m_c13 - sM * sM) * dsM2;
        const real_type g2   = sM * (sM * m_c14 + 2 * m_c13) * dsM2;

        const real_type dK0_sM = (m_c0 * thM + m_c3) * g0 +
                                 (m_c1 * thM + m_c2) * g1 - m_K0 * g2;
        const real_type dK1_sM = (m_c0 * thM + m_c6) * g0 +
                                 (m_c4 * thM + m_c5) * g1 + m_K1 * g2;
        const real_type dKM_sM = (m_c7 * thM + m_c9) * g1 +
                                 (m_c8 - 2 * thM) * g2;
        const real_type KM_sM  = (m_c10 * thM + m_c12) * g1 + m_c11 * g2;

        const real_type dK0_thM = (m_c0 + m_c1 * sM) * dsM;
        const real_type dK1_thM = (m_c0 + m_c4 * sM) * dsM;
        const real_type dKM_thM = (m_c7 - 2 * sM) * dsMsM;
        const real_type KM_thM  = m_c10 * dsMsM;

        const real_type f0 = -0.5 * m_s0 * A.S[2];
        const real_type f1 = -0.5 * m_s1 * B.S[2];
        const real_type f2 = -0.5 * sM * (Mm.S[2] + Mp.S[2]);
        const real_type f3 = sM * (Mm.S[1] - Mp.S[1]);
        const real_type f4 = 0.5 * m_s0 * A.C[2];
        const real_type f5 = 0.5 * m_s1 * B.C[2];
        const real_type f6 = 0.5 * sM * (Mm.C[2] + Mp.C[2]);
        const real_type f7 = sM * (Mp.C[1] - Mm.C[1]);

        J[0][0] = f0 * dK0_sM + f1 * dK1_sM + f2 * dKM_sM + f3 * KM_sM + t0;
        J[0][1] = f0 * dK0_thM + f1 * dK1_thM + f2 * dKM_thM + f3 * KM_thM -
                  sM * t1;
        J[1][0] = f4 * dK0_sM + f5 * dK1_sM + f6 * dKM_sM + f7 * KM_sM + t1;
        J[1][1] = f4 * dK0_thM + f5 * dK1_thM + f6 * dKM_thM + f7 * KM_thM +
                  sM * t0;
      }

      G2Solution<3> &newton(real_type sM_guess,
                            real_type thM_guess,
                            const G2ThreeArcOptions &opt,
                            G2Solution<3> &sol) const noexcept {
        real_type X[2]{ sM_guess, thM_guess };
        int iter       = 0;
        bool converged = false;
        detail::Solve2x2 solver;
        do {
          real_type J[2][2], d[2], F[2];
          eval_FJ(X, F, J);
          converged = std::hypot(F[0], F[1]) < opt.tolerance;
          if (converged || !solver.factorize(J)) {
            break;
          }
          // TOFIX: as in the original, the result of solve() (false when the
          // system is singular and inconsistent) is not checked and the
          // Newton step is not damped.
          static_cast<void>(solver.solve(F, d));
          X[0] -= d[0];
          X[1] -= d[1];
        } while (++iter < opt.max_iterations);

        sol.iterations = iter;
        if (!converged || !std::isfinite(X[0]) || !std::isfinite(X[1])) {
          sol.status = Status::not_converged;
          return sol;
        }
        if (!(X[0] > 0)) {
          sol.status = Status::out_of_range;
          return sol;
        }
        build_solution(X[0], X[1], sol);
        sol.status = Status::ok;
        return sol;
      }

      void build_solution(real_type sM,
                          real_type thM,
                          G2Solution<3> &sol) const noexcept {
        const real_type dsM = 1.0 / (m_c13 + (m_c14 + sM) * sM);
        real_type dK0 = dsM * (m_c0 * thM +
                               sM * (m_c1 * thM - m_K0 * sM + m_c2) + m_c3);
        real_type dK1 = dsM * (m_c0 * thM +
                               sM * (m_c4 * thM + m_K1 * sM + m_c5) + m_c6);
        real_type dKM = dsM * sM * (m_c7 * thM + sM * (m_c8 - 2 * thM) + m_c9);
        real_type KM  = dsM * sM * (m_c10 * thM + m_c11 * sM + m_c12);

        const FresnelCS a  = generalized_fresnel_cs(dK0, m_K0, m_th0);
        const FresnelCS m  = generalized_fresnel_cs(dKM, -KM, thM);
        const real_type xM = m_s0 * a.C + sM * m.C - 1;
        const real_type yM = m_s0 * a.S + sM * m.S;

        // back from the reference frame
        const real_type L0 = m_s0 / m_Lscale;
        const real_type L1 = m_s1 / m_Lscale;
        const real_type LM = sM / m_Lscale;
        dK0 *= power2(m_Lscale / m_s0);
        dK1 *= power2(m_Lscale / m_s1);
        dKM *= power2(m_Lscale / sM);
        KM *= m_Lscale / sM;

        sol.segments[0] = ClothoidCurve(m_p0.x,
                                        m_p0.y,
                                        m_phi + m_th0,
                                        m_p0.kappa,
                                        dK0,
                                        L0);
        sol.segments[2] = curve_ending_at(
            { m_p1.x, m_p1.y, m_phi + m_th1, m_p1.kappa },
            dK1,
            L1);

        const real_type C  = std::cos(m_phi);
        const real_type S  = std::sin(m_phi);
        const real_type dx = (xM + 1) / m_Lscale;
        const real_type dy = yM / m_Lscale;
        ClothoidCurve SM(m_p0.x + C * dx - S * dy,
                         m_p0.y + C * dy + S * dx,
                         thM + m_phi,
                         KM,
                         dKM,
                         2 * LM);
        SM.change_curvilinear_origin(-LM, 2 * LM);
        sol.segments[1] = SM;
      }

      CurveState m_p0;
      CurveState m_p1;
      real_type m_phi{ 0 };
      real_type m_Lscale{ 0 };
      real_type m_th0{ 0 };
      real_type m_th1{ 0 };
      real_type m_s0{ 0 };
      real_type m_s1{ 0 };
      real_type m_K0{ 0 };
      real_type m_K1{ 0 };
      real_type m_c0{ 0 }, m_c1{ 0 }, m_c2{ 0 }, m_c3{ 0 }, m_c4{ 0 };
      real_type m_c5{ 0 }, m_c6{ 0 }, m_c7{ 0 }, m_c8{ 0 }, m_c9{ 0 };
      real_type m_c10{ 0 }, m_c11{ 0 }, m_c12{ 0 }, m_c13{ 0 }, m_c14{ 0 };
      real_type m_cos0{ 1 }, m_sin0{ 0 }, m_cos1{ 1 }, m_sin1{ 0 };
    };

  }  // namespace

  template <std::size_t N>
  bool G2Solution<N>::ok() const noexcept {
    return status == Status::ok;
  }

  template <std::size_t N>
  real_type G2Solution<N>::length() const noexcept {
    real_type L = 0;
    for (const ClothoidCurve &c : segments) {
      L += c.length();
    }
    return L;
  }

  template struct G2Solution<2>;
  template struct G2Solution<3>;

  G2Solution<2> solve_G2_2arc(const CurveState &p0,
                              const CurveState &p1,
                              const G2Options &options) noexcept {
    return TwoArc(p0, p1).solve(options);
  }

  G2Solution<3> solve_G2_CLC(const CurveState &p0,
                             const CurveState &p1,
                             const G2Options &options) noexcept {
    return ClothoidLineClothoid(p0, p1).solve(options);
  }

  G2Solution<3> solve_G2_3arc(const CurveState &p0,
                              const CurveState &p1,
                              const G2ThreeArcOptions &options) noexcept {
    return ThreeArc(p0, p1).solve(options);
  }

  G2Solution<3> solve_G2_3arc_fixed_length(
      real_type length0,
      const CurveState &p0,
      real_type length1,
      const CurveState &p1,
      const G2ThreeArcOptions &options) noexcept {
    return ThreeArc(p0, p1).solve_fixed_length(length0, length1, options);
  }

}  // namespace clothoids
