// G2 clothoid splines.
//
// The unknowns are the angles at the points. The curvature continuity
// equations F_j = kappa_end(segment j) - kappa_begin(segment j+1) couple only
// three consecutive angles, so their Jacobian is tridiagonal (cyclic for P2)
// and each Newton step costs O(n).
//
// The optimal targets P4..P9 are solved in the reduced space: for given end
// angles (a, b) the interior angles are the solution of P1, and the
// functional f(a, b) is minimized with a projected BFGS method on the box
// where the G1 clothoids are continuous. The gradient of f comes from one
// transposed tridiagonal solve (adjoint method). The original library solves
// the same problem in the full space with an interior point method (PIPAL).

#include "clothoids/spline_g2.hpp"

#include <algorithm>
#include <cmath>

#include "clothoids/angles.hpp"
#include "clothoids/g1.hpp"
#include "linear_algebra.hpp"

namespace clothoids {

  namespace {

    // G1 segments of the spline as structure of arrays. The suffix _0 (_1)
    // marks the derivative with respect to the initial (final) angle.
    struct Segments {
      std::span<real_type> L, k0, dk, k1;
      std::span<real_type> L_0, L_1, k0_0, k0_1, dk_0, dk_1, k1_0, k1_1;
    };

    struct Workspace {
      Segments seg;
      std::span<real_type> u, u1, F0, d0, F1, d1, z, u_saved, grad, lambda;
      std::span<real_type> tri;
    };

    Workspace make_workspace(std::span<real_type> buffer,
                             std::size_t n) noexcept {
      std::size_t used = 0;
      auto take        = [&](std::size_t k) {
        std::span<real_type> s = buffer.subspan(used, k);
        used += k;
        return s;
      };
      Workspace w;
      const std::size_t ns = n - 1;
      Segments &s          = w.seg;
      for (std::span<real_type> *p : { &s.L,
                                       &s.k0,
                                       &s.dk,
                                       &s.k1,
                                       &s.L_0,
                                       &s.L_1,
                                       &s.k0_0,
                                       &s.k0_1,
                                       &s.dk_0,
                                       &s.dk_1,
                                       &s.k1_0,
                                       &s.k1_1 }) {
        *p = take(ns);
      }
      for (std::span<real_type> *p : { &w.u,
                                       &w.u1,
                                       &w.F0,
                                       &w.d0,
                                       &w.F1,
                                       &w.d1,
                                       &w.z,
                                       &w.u_saved,
                                       &w.grad,
                                       &w.lambda }) {
        *p = take(n);
      }
      w.tri = take(5 * n);
      CLOTHOIDS_ASSERT(used == spline_workspace_size(n));
      return w;
    }

    // Build the G1 clothoids joining consecutive points.
    bool eval_segments(std::span<const real_type> x,
                       std::span<const real_type> y,
                       std::span<const real_type> theta,
                       const Segments &s,
                       bool derivatives) noexcept {
      const std::size_t ns = x.size() - 1;
      for (std::size_t j = 0; j < ns; ++j) {
        if (derivatives) {
          const G1ResultD r = build_G1_D(x[j],
                                         y[j],
                                         theta[j],
                                         x[j + 1],
                                         y[j + 1],
                                         theta[j + 1]);
          if (!r.ok()) {
            return false;
          }
          const G1Derivatives &d = r.derivatives;
          s.L[j]                 = r.curve.length();
          s.k0[j]                = r.curve.kappa_begin();
          s.dk[j]                = r.curve.dkappa();
          s.k1[j]                = r.curve.kappa_end();
          s.L_0[j]               = d.length.d_theta0;
          s.L_1[j]               = d.length.d_theta1;
          s.k0_0[j]              = d.kappa0.d_theta0;
          s.k0_1[j]              = d.kappa0.d_theta1;
          s.dk_0[j]              = d.dkappa.d_theta0;
          s.dk_1[j]              = d.dkappa.d_theta1;
          s.k1_0[j]              = d.kappa1.d_theta0;
          s.k1_1[j]              = d.kappa1.d_theta1;
        } else {
          const G1Result r = build_G1(x[j],
                                      y[j],
                                      theta[j],
                                      x[j + 1],
                                      y[j + 1],
                                      theta[j + 1]);
          if (!r.ok()) {
            return false;
          }
          s.L[j]  = r.curve.length();
          s.k0[j] = r.curve.kappa_begin();
          s.dk[j] = r.curve.dkappa();
          s.k1[j] = r.curve.kappa_end();
        }
      }
      return true;
    }

    bool all_finite(std::span<const real_type> v) noexcept {
      return std::all_of(v.begin(), v.end(), [](real_type a) {
        return std::isfinite(a);
      });
    }

    real_type norm1(std::span<const real_type> v) noexcept {
      real_type s = 0;
      for (real_type a : v) {
        s += std::abs(a);
      }
      return s;
    }

    real_type norm2(std::span<const real_type> v) noexcept {
      real_type s = 0;
      for (real_type a : v) {
        s += a * a;
      }
      return std::sqrt(s);
    }

    // P1: unknowns u_i = theta[i+1], i = 0..n-3.
    class OpenSystem {
     public:
      OpenSystem(std::span<const real_type> x,
                 std::span<const real_type> y,
                 std::span<real_type> theta,
                 const Workspace &w) noexcept
          : m_x(x),
            m_y(y),
            m_theta(theta),
            m_seg(w.seg),
            m_tri(detail::make_tridiagonal(w.tri, x.size() - 2)) {}

      [[nodiscard]] std::size_t size() const noexcept {
        return m_x.size() - 2;
      }

      void scatter(std::span<const real_type> u) const noexcept {
        std::copy(u.begin(), u.end(), m_theta.begin() + 1);
      }

      bool residual(std::span<const real_type> u,
                    std::span<real_type> F,
                    bool derivatives) const noexcept {
        scatter(u);
        if (!eval_segments(m_x, m_y, m_theta, m_seg, derivatives)) {
          return false;
        }
        for (std::size_t j = 0; j < F.size(); ++j) {
          F[j] = m_seg.k1[j] - m_seg.k0[j + 1];
        }
        return all_finite(F);
      }

      bool factorize() noexcept {
        const std::size_t m = size();
        for (std::size_t j = 0; j < m; ++j) {
          m_tri.d[j] = m_seg.k1_1[j] - m_seg.k0_0[j + 1];
          if (j > 0) {
            m_tri.dl[j - 1] = m_seg.k1_0[j];
          }
          if (j + 1 < m) {
            m_tri.du[j] = -m_seg.k0_1[j + 1];
          }
        }
        return m_tri.factorize();
      }

      void solve(std::span<real_type> b) const noexcept {
        m_tri.solve(b);
      }

      void solve_transposed(std::span<real_type> b) const noexcept {
        m_tri.solve_transposed(b);
      }

     private:
      std::span<const real_type> m_x;
      std::span<const real_type> m_y;
      std::span<real_type> m_theta;
      Segments m_seg;
      detail::TridiagonalLU m_tri;
    };

    // P2: unknowns u_i = theta[i], i = 0..n-2, and
    // theta[n-1] = theta[0] + 2 pi winding.
    // Equation j is the curvature jump at point j (point 0 = point n-1).
    class CyclicSystem {
     public:
      CyclicSystem(std::span<const real_type> x,
                   std::span<const real_type> y,
                   std::span<real_type> theta,
                   real_type winding,
                   const Workspace &w) noexcept
          : m_x(x),
            m_y(y),
            m_theta(theta),
            m_winding(winding),
            m_seg(w.seg),
            m_z(w.z),
            m_tri(detail::make_tridiagonal(w.tri, x.size() - 2)) {}

      [[nodiscard]] std::size_t size() const noexcept {
        return m_x.size() - 1;
      }

      void scatter(std::span<const real_type> u) const noexcept {
        std::copy(u.begin(), u.end(), m_theta.begin());
        m_theta[size()] = u[0] + two_pi * m_winding;
      }

      bool residual(std::span<const real_type> u,
                    std::span<real_type> F,
                    bool derivatives) const noexcept {
        scatter(u);
        if (!eval_segments(m_x, m_y, m_theta, m_seg, derivatives)) {
          return false;
        }
        const std::size_t m = size();
        F[0]                = m_seg.k1[m - 1] - m_seg.k0[0];
        for (std::size_t j = 1; j < m; ++j) {
          F[j] = m_seg.k1[j - 1] - m_seg.k0[j];
        }
        return all_finite(F);
      }

      bool factorize() noexcept {
        const std::size_t m = size();
        // Row j: sub (column j-1), diag (column j), super (column j+1), the
        // columns taken modulo m.
        auto sub = [&](std::size_t j) {
          return m_seg.k1_0[(j + m - 1) % m];
        };
        auto diag = [&](std::size_t j) {
          return m_seg.k1_1[(j + m - 1) % m] - m_seg.k0_0[j];
        };
        auto super = [&](std::size_t j) {
          return -m_seg.k0_1[j];
        };
        if (m == 2) {
          const real_type A[2][2] = { { diag(0), sub(0) + super(0) },
                                      { sub(1) + super(1), diag(1) } };
          return m_dense.factorize(A);
        }
        // Bordered system [T b; c^T d] with T tridiagonal of size m-1.
        const std::size_t mt = m - 1;
        for (std::size_t j = 0; j < mt; ++j) {
          m_tri.d[j] = diag(j);
          if (j > 0) {
            m_tri.dl[j - 1] = sub(j);
          }
          if (j + 1 < mt) {
            m_tri.du[j] = super(j);
          }
        }
        if (!m_tri.factorize()) {
          return false;
        }
        std::span<real_type> z = m_z.first(mt);
        std::fill(z.begin(), z.end(), real_type{ 0 });
        z[0] = sub(0);
        z[mt - 1] += super(mt - 1);
        m_tri.solve(z);
        m_c_first = super(m - 1);
        m_c_last  = sub(m - 1);
        m_schur   = diag(m - 1) - m_c_first * z[0] - m_c_last * z[mt - 1];
        return std::abs(m_schur) > 0 && std::isfinite(m_schur);
      }

      void solve(std::span<real_type> b) const noexcept {
        const std::size_t m = size();
        if (m == 2) {
          const real_type rhs[2] = { b[0], b[1] };
          real_type sol[2];
          static_cast<void>(m_dense.solve(rhs, sol));
          b[0] = sol[0];
          b[1] = sol[1];
          return;
        }
        const std::size_t mt = m - 1;
        m_tri.solve(b.first(mt));
        const real_type xl = (b[mt] - m_c_first * b[0] - m_c_last * b[mt - 1]) /
                             m_schur;
        for (std::size_t i = 0; i < mt; ++i) {
          b[i] -= xl * m_z[i];
        }
        b[mt] = xl;
      }

     private:
      std::span<const real_type> m_x;
      std::span<const real_type> m_y;
      std::span<real_type> m_theta;
      real_type m_winding;
      Segments m_seg;
      std::span<real_type> m_z;
      detail::TridiagonalLU m_tri;
      detail::Solve2x2 m_dense;
      real_type m_c_first{ 0 };
      real_type m_c_last{ 0 };
      real_type m_schur{ 0 };
    };

    // Damped Newton method of the original library. u holds the guess on
    // entry and the solution on exit.
    template <class System>
    SplineResult damped_newton(System &sys,
                               std::span<real_type> u,
                               const Workspace &w,
                               const SplineOptions &opt,
                               real_type nnorm) noexcept {
      const std::size_t m = u.size();
      auto F0             = w.F0.first(m);
      auto d0             = w.d0.first(m);
      auto u1             = w.u1.first(m);
      auto F1             = w.F1.first(m);
      auto d1             = w.d1.first(m);

      SplineResult res;
      bool converged = false;
      int iter       = 0;
      while (iter < opt.max_iterations && !converged) {
        ++iter;
        if (!sys.residual(u, F0, true)) {
          res.status = Status::not_converged;
          break;
        }
        if (!sys.factorize()) {
          res.status = Status::singular;
          break;
        }
        std::copy(F0.begin(), F0.end(), d0.begin());
        sys.solve(d0);
        const real_type norm_d0 = norm2(d0) / nnorm;
        const real_type norm_f0 = norm1(F0) / nnorm;

        real_type alpha = 1 / 0.75;
        bool trial_ok   = false;
        do {
          alpha *= 0.75;
          for (std::size_t i = 0; i < m; ++i) {
            u1[i] = u[i] - alpha * d0[i];
          }
          trial_ok = sys.residual(u1, F1, false);
          if (trial_ok) {
            std::copy(F1.begin(), F1.end(), d1.begin());
            sys.solve(d1);
            if (norm2(d1) / nnorm <= norm_d0 * (1 - alpha / 2) ||
                norm1(F1) / nnorm < 0.99 * norm_f0) {
              break;
            }
          }
        } while (alpha > opt.min_damping);
        // TOFIX: as in the original, once alpha reaches min_damping the last
        // trial step is taken even if it reduces neither the residual nor
        // the Newton correction.

        converged = norm_f0 < opt.tolerance;
        if (!trial_ok) {
          // no admissible step: keep u (a solution if converged)
          if (!converged) {
            res.status = Status::not_converged;
          }
          break;
        }
        std::copy(u1.begin(), u1.end(), u.begin());
      }
      res.iterations = iter;
      if (converged) {
        res.status = Status::ok;
      }
      return res;
    }

    Status check_input(std::span<const real_type> x,
                       std::span<const real_type> y,
                       std::span<const real_type> theta,
                       std::span<const real_type> workspace,
                       std::size_t min_points) noexcept {
      const std::size_t n = x.size();
      if (n < min_points || y.size() != n || theta.size() != n) {
        return Status::invalid_input;
      }
      if (workspace.size() < spline_workspace_size(n)) {
        return Status::capacity_exceeded;
      }
      return Status::ok;
    }

    // -- functionals of the optimal targets
    // --------------------------------------

    // Value and partial derivatives with respect to L, kappa0 and dkappa of
    // the contribution of one segment.
    struct SegmentFunctional {
      real_type f{ 0 };
      real_type f_L{ 0 };
      real_type f_k{ 0 };
      real_type f_dk{ 0 };
    };

    SegmentFunctional segment_functional(SplineTarget target,
                                         real_type L,
                                         real_type k,
                                         real_type dk) noexcept {
      SegmentFunctional r;
      switch (target) {
        case SplineTarget::min_end_dkappa:
          r.f    = dk * dk;
          r.f_dk = 2 * dk;
          break;
        case SplineTarget::min_end_lengths:
        case SplineTarget::min_length:
          r.f   = L;
          r.f_L = 1;
          break;
        case SplineTarget::min_kappa2: {
          const real_type k1 = k + dk * L;
          r.f                = L * (k * k + L * (k * dk + L * dk * dk / 3));
          r.f_L              = k1 * k1;
          r.f_k              = L * (2 * k + L * dk);
          r.f_dk             = L * L * (k + 2 * L * dk / 3);
          break;
        }
        case SplineTarget::min_dkappa2:
          r.f    = L * dk * dk;
          r.f_L  = dk * dk;
          r.f_dk = 2 * L * dk;
          break;
        case SplineTarget::min_jerk2: {
          const real_type k1  = k + dk * L;
          const real_type k2  = k * k;
          const real_type dkL = dk * L;
          r.f   = L * (k2 * k2 + dkL * (2 * k2 * k +
                                        dkL * (2 * k2 + dkL * (k + dkL / 5)))) +
                  L * dk * dk;
          r.f_L = k1 * k1 * k1 * k1 + dk * dk;
          r.f_k = L * (4 * k2 * k + dkL * (6 * k2 + dkL * (4 * k + dkL)));
          r.f_dk = 2 * L * dk +
                   L * L *
                       (2 * k2 * k +
                        dkL * (4 * k2 + dkL * (3 * k + 0.8 * dkL)));
          break;
        }
      }
      return r;
    }

    // Functional of the whole spline and its gradient with respect to all
    // the angles (grad has n entries). Needs the segment derivatives.
    real_type functional(SplineTarget target,
                         const Segments &s,
                         std::span<real_type> grad) noexcept {
      const std::size_t ns = s.L.size();
      std::fill(grad.begin(), grad.end(), real_type{ 0 });
      real_type f = 0;
      auto add    = [&](std::size_t j) {
        const SegmentFunctional c = segment_functional(target,
                                                       s.L[j],
                                                       s.k0[j],
                                                       s.dk[j]);
        f += c.f;
        grad[j] += c.f_L * s.L_0[j] + c.f_k * s.k0_0[j] + c.f_dk * s.dk_0[j];
        grad[j + 1] += c.f_L * s.L_1[j] + c.f_k * s.k0_1[j] +
                       c.f_dk * s.dk_1[j];
      };
      if (target == SplineTarget::min_end_dkappa ||
          target == SplineTarget::min_end_lengths) {
        add(0);
        add(ns - 1);
      } else {
        for (std::size_t j = 0; j < ns; ++j) {
          add(j);
        }
      }
      return f;
    }

    // Functional f(a, b) of the end angles a = theta[0], b = theta[n-1].
    class ReducedProblem {
     public:
      ReducedProblem(std::span<const real_type> x,
                     std::span<const real_type> y,
                     SplineTarget target,
                     std::span<real_type> theta,
                     const Workspace &w,
                     const SplineOptions &opt) noexcept
          : m_x(x),
            m_y(y),
            m_target(target),
            m_theta(theta),
            m_w(w),
            m_opt(opt),
            m_sys(x, y, theta, w) {}

      struct Value {
        bool ok{ false };
        real_type f{ 0 };
        real_type ga{ 0 };
        real_type gb{ 0 };
      };

      std::span<real_type> interior() const noexcept {
        return m_w.u.first(m_sys.size());
      }

      Value eval(real_type a, real_type b) noexcept {
        Value v;
        const std::size_t n = m_x.size();
        const std::size_t m = m_sys.size();
        m_theta[0]          = a;
        m_theta[n - 1]      = b;
        auto u              = interior();
        if (m > 0) {
          if (!damped_newton(m_sys, u, m_w, m_opt, static_cast<real_type>(n))
                   .ok()) {
            return v;
          }
          // Jacobian at the solution, for the adjoint.
          if (!m_sys.residual(u, m_w.F0.first(m), true) || !m_sys.factorize()) {
            return v;
          }
        } else if (!eval_segments(m_x, m_y, m_theta, m_w.seg, true)) {
          return v;
        }
        auto grad = m_w.grad.first(n);
        v.f       = functional(m_target, m_w.seg, grad);
        v.ga      = grad[0];
        v.gb      = grad[n - 1];
        if (m > 0) {
          // J^T lambda = df/du;  df/da = f_a - lambda^T dF/da, likewise b.
          auto lambda = m_w.lambda.first(m);
          std::copy(grad.begin() + 1,
                    grad.begin() + 1 + static_cast<std::ptrdiff_t>(m),
                    lambda.begin());
          m_sys.solve_transposed(lambda);
          v.ga -= lambda[0] * m_w.seg.k1_0[0];
          v.gb += lambda[m - 1] * m_w.seg.k0_1[n - 2];
        }
        v.ok = std::isfinite(v.f) && std::isfinite(v.ga) && std::isfinite(v.gb);
        return v;
      }

      void save() noexcept {
        auto u = interior();
        std::copy(u.begin(), u.end(), m_w.u_saved.begin());
      }

      void restore() noexcept {
        auto u = interior();
        std::copy(m_w.u_saved.begin(),
                  m_w.u_saved.begin() + static_cast<std::ptrdiff_t>(u.size()),
                  u.begin());
      }

      // Write the current solution in theta.
      void finalize() const noexcept {
        m_sys.scatter(interior());
      }

     private:
      std::span<const real_type> m_x;
      std::span<const real_type> m_y;
      SplineTarget m_target;
      std::span<real_type> m_theta;
      Workspace m_w;
      SplineOptions m_opt;
      OpenSystem m_sys;
    };

    // Minimizer of f(a, b) = ReducedProblem on the box lo <= (a, b) <= hi:
    // projected BFGS (a variable on a bound with the gradient pointing
    // outwards is fixed, the step of the free ones comes from the BFGS model
    // of the inverse Hessian H) with a backtracking line search, plus a
    // second order check that moves away from saddle points (they are
    // reached, for instance, by symmetric problems where the iterates never
    // leave the symmetry line).
    class EndAngleMinimizer {
     public:
      EndAngleMinimizer(ReducedProblem &P,
                        const real_type lo[2],
                        const real_type hi[2],
                        const SplineOptions &opt) noexcept
          : m_P(P),
            m_lo{ lo[0], lo[1] },
            m_hi{ hi[0], hi[1] },
            m_opt(opt) {}

      // z is the initial point on entry and the minimizer on exit; P holds
      // the state of z.
      SplineResult run(real_type z[2]) noexcept {
        SplineResult res;
        ReducedProblem::Value v = m_P.eval(z[0], z[1]);
        if (!v.ok) {
          return res;
        }
        reset_H(v);
        int escapes = 0;
        int iter    = 0;
        for (; iter < m_opt.max_optimizer_iterations; ++iter) {
          bool fixed[2];
          const real_type pg_max = projected_gradient(z, v, fixed);
          if (pg_max <= m_opt.gradient_tolerance * (1 + std::abs(v.f))) {
            if (escapes < max_escapes && escape_saddle(z, v, fixed)) {
              ++escapes;
              reset_H(v);
              continue;
            }
            res.status = Status::ok;
            break;
          }
          real_type p[2];
          direction(v, fixed, pg_max, p);
          real_type zt[2];
          ReducedProblem::Value vt;
          if (!line_search(z, v, p, zt, vt)) {
            // P holds the state of z. The gradient comes from the G1
            // derivatives, accurate to about 1e-10: when even the full step
            // predicts a decrease below the accuracy of f, z is a minimizer
            // to working accuracy.
            const real_type predicted = -(v.ga * p[0] + v.gb * p[1]);
            if (predicted <= 1e-10 * (1 + std::abs(v.f))) {
              res.status = Status::ok;
            }
            break;
          }
          update_H(zt[0] - z[0], zt[1] - z[1], vt.ga - v.ga, vt.gb - v.gb);
          z[0] = zt[0];
          z[1] = zt[1];
          v    = vt;
        }
        res.iterations = iter;
        return res;
      }

     private:
      static constexpr real_type max_step   = 0.3;  // radians
      static constexpr int max_escapes      = 3;
      static constexpr real_type probe_step = 1e-4;

      void reset_H(const ReducedProblem::Value &v) noexcept {
        const real_type gmax = std::max(std::abs(v.ga), std::abs(v.gb));
        set_H(gmax > 0 ? 0.1 / gmax : 1);
        m_first_update = true;
      }

      void set_H(real_type scale) noexcept {
        m_H[0][0] = m_H[1][1] = scale;
        m_H[0][1] = m_H[1][0] = 0;
      }

      real_type projected_gradient(const real_type z[2],
                                   const ReducedProblem::Value &v,
                                   bool fixed[2]) const noexcept {
        const real_type g[2]{ v.ga, v.gb };
        real_type pg_max = 0;
        for (int i = 0; i < 2; ++i) {
          fixed[i] = (z[i] <= m_lo[i] && g[i] > 0) ||
                     (z[i] >= m_hi[i] && g[i] < 0);
          if (!fixed[i]) {
            pg_max = std::max(pg_max, std::abs(g[i]));
          }
        }
        return pg_max;
      }

      void direction(const ReducedProblem::Value &v,
                     const bool fixed[2],
                     real_type pg_max,
                     real_type p[2]) noexcept {
        const real_type g[2]{ v.ga, v.gb };
        p[0] = p[1] = 0;
        if (!fixed[0] && !fixed[1]) {
          p[0] = -(m_H[0][0] * g[0] + m_H[0][1] * g[1]);
          p[1] = -(m_H[1][0] * g[0] + m_H[1][1] * g[1]);
          if (p[0] * g[0] + p[1] * g[1] >= 0) {  // not a descent direction
            set_H(0.1 / pg_max);
            m_first_update = true;
            p[0]           = -m_H[0][0] * g[0];
            p[1]           = -m_H[1][1] * g[1];
          }
        } else {
          // Newton step of the model on the free variable j.
          const int j          = fixed[0] ? 1 : 0;
          const int k          = 1 - j;
          const real_type det  = m_H[0][0] * m_H[1][1] - m_H[0][1] * m_H[1][0];
          const real_type B_jj = m_H[k][k] / det;  // (H^-1)_jj
          p[j]                 = B_jj > 0 ? -g[j] / B_jj : -m_H[j][j] * g[j];
        }
        const real_type pmax = std::max(std::abs(p[0]), std::abs(p[1]));
        if (pmax > max_step) {
          p[0] *= max_step / pmax;
          p[1] *= max_step / pmax;
        }
      }

      bool line_search(const real_type z[2],
                       const ReducedProblem::Value &v,
                       const real_type p[2],
                       real_type zt[2],
                       ReducedProblem::Value &vt) noexcept {
        m_P.save();
        real_type t = 1;
        for (int ls = 0; ls < 40; ++ls, t *= 0.5) {
          for (int i = 0; i < 2; ++i) {
            zt[i] = std::clamp(z[i] + t * p[i], m_lo[i], m_hi[i]);
          }
          const real_type slope = v.ga * (zt[0] - z[0]) + v.gb * (zt[1] - z[1]);
          if (!(slope < 0)) {
            break;  // no descent left along p
          }
          vt = m_P.eval(zt[0], zt[1]);
          if (vt.ok && vt.f <= v.f + 1e-4 * slope +
                                   8 * machine_epsilon * std::abs(v.f)) {
            return true;
          }
          m_P.restore();
        }
        return false;
      }

      // BFGS update of the inverse Hessian with step s and gradient change y.
      void update_H(real_type s0,
                    real_type s1,
                    real_type y0,
                    real_type y1) noexcept {
        const real_type sy = s0 * y0 + s1 * y1;
        if (!(sy > 1e-14 * std::hypot(s0, s1) * std::hypot(y0, y1))) {
          return;
        }
        if (m_first_update) {
          set_H(sy / (y0 * y0 + y1 * y1));
          m_first_update = false;
        }
        // H <- (I - rho s y^T) H (I - rho y s^T) + rho s s^T
        const real_type rho = 1 / sy;
        const real_type s[2]{ s0, s1 };
        const real_type Hy[2]{ m_H[0][0] * y0 + m_H[0][1] * y1,
                               m_H[1][0] * y0 + m_H[1][1] * y1 };
        const real_type yHy = y0 * Hy[0] + y1 * Hy[1];
        for (int i = 0; i < 2; ++i) {
          for (int j = 0; j < 2; ++j) {
            m_H[i][j] += rho * ((1 + rho * yHy) * s[i] * s[j] -
                                (Hy[i] * s[j] + s[i] * Hy[j]));
          }
        }
      }

      // At a stationary point: estimate the Hessian of the free variables by
      // finite differences of the gradient and, if it has a negative
      // eigenvalue, move along the corresponding eigenvector. Returns true if
      // z moved (then v and the state of P are those of the new point).
      bool escape_saddle(real_type z[2],
                         ReducedProblem::Value &v,
                         const bool fixed[2]) noexcept {
        if (fixed[0] && fixed[1]) {
          return false;
        }
        m_P.save();
        real_type Hs[2][2]{ { 0, 0 }, { 0, 0 } };
        for (int i = 0; i < 2; ++i) {
          if (fixed[i]) {
            continue;
          }
          // central difference, one sided at a bound
          const real_type zp = std::min(z[i] + probe_step, m_hi[i]);
          const real_type zm = std::max(z[i] - probe_step, m_lo[i]);
          real_type gp[2], gm[2];
          if (!probe(z, i, zp, gp) || !probe(z, i, zm, gm)) {
            m_P.restore();
            return false;
          }
          for (int k = 0; k < 2; ++k) {
            Hs[k][i] = (gp[k] - gm[k]) / (zp - zm);
          }
        }
        m_P.restore();

        // smallest eigenvalue and its eigenvector (free variables only)
        real_type lambda;
        real_type e[2];
        if (fixed[0] || fixed[1]) {
          const int j = fixed[0] ? 1 : 0;
          lambda      = Hs[j][j];
          e[j]        = 1;
          e[1 - j]    = 0;
        } else {
          const real_type off  = 0.5 * (Hs[0][1] + Hs[1][0]);
          const real_type mean = 0.5 * (Hs[0][0] + Hs[1][1]);
          const real_type rad  = std::hypot(0.5 * (Hs[0][0] - Hs[1][1]), off);
          lambda               = mean - rad;
          // (H - lambda I) e = 0
          if (std::abs(Hs[0][0] - lambda) > std::abs(Hs[1][1] - lambda)) {
            e[0] = -off;
            e[1] = Hs[0][0] - lambda;
          } else {
            e[0] = Hs[1][1] - lambda;
            e[1] = -off;
          }
          const real_type ne = std::hypot(e[0], e[1]);
          if (!(ne > 0)) {
            return false;
          }
          e[0] /= ne;
          e[1] /= ne;
        }
        if (!(lambda < -1e-8 * (1 + std::abs(v.f)))) {
          return false;  // a minimum
        }
        // the quadratic model decreases by |lambda| tau^2 / 2 along +-e
        for (real_type tau = 0.2; tau > 1e-3; tau *= 0.5) {
          real_type best_f = v.f;
          real_type best[2]{ 0, 0 };
          for (real_type sign : { 1.0, -1.0 }) {
            const real_type zt[2]{
              std::clamp(z[0] + sign * tau * e[0], m_lo[0], m_hi[0]),
              std::clamp(z[1] + sign * tau * e[1], m_lo[1], m_hi[1])
            };
            const ReducedProblem::Value vt = m_P.eval(zt[0], zt[1]);
            m_P.restore();
            if (vt.ok && vt.f < best_f) {
              best_f  = vt.f;
              best[0] = zt[0];
              best[1] = zt[1];
            }
          }
          if (best_f < v.f - 1e-12 * (1 + std::abs(v.f))) {
            const ReducedProblem::Value vt = m_P.eval(best[0], best[1]);
            if (vt.ok) {
              z[0] = best[0];
              z[1] = best[1];
              v    = vt;
              return true;
            }
            m_P.restore();
          }
        }
        return false;
      }

      // Gradient at z with component i replaced by zi.
      bool probe(const real_type z[2],
                 int i,
                 real_type zi,
                 real_type g[2]) noexcept {
        real_type zz[2]{ z[0], z[1] };
        zz[i]                         = zi;
        const ReducedProblem::Value p = m_P.eval(zz[0], zz[1]);
        m_P.restore();
        g[0] = p.ga;
        g[1] = p.gb;
        return p.ok;
      }

      ReducedProblem &m_P;
      real_type m_lo[2];
      real_type m_hi[2];
      SplineOptions m_opt;
      real_type m_H[2][2]{ { 0, 0 }, { 0, 0 } };
      bool m_first_update{ true };
    };

  }  // namespace

  std::string_view to_string(SplineTarget t) noexcept {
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

  bool SplineResult::ok() const noexcept {
    return status == Status::ok;
  }

  // Same formula as spline_workspace_size_v (the tests check they agree).
  std::size_t spline_workspace_size(std::size_t npts) noexcept {
    return npts < 2 ? 0 : 12 * (npts - 1) + 15 * npts;
  }

  void guess_spline_angles(std::span<const real_type> x,
                           std::span<const real_type> y,
                           std::span<real_type> theta) noexcept {
    const std::size_t n = x.size();
    CLOTHOIDS_ASSERT(n >= 2 && y.size() == n && theta.size() == n);
    real_type omega_L = std::atan2(y[1] - y[0], x[1] - x[0]);
    real_type len_L   = std::hypot(y[1] - y[0], x[1] - x[0]);
    theta[0]          = omega_L;
    for (std::size_t j = 1; j + 1 < n; ++j) {
      const real_type dx = x[j + 1] - x[j];
      const real_type dy = y[j + 1] - y[j];
      // unwrap the chord direction with respect to the previous one
      const real_type omega_R = unwrap_angle(std::atan2(dy, dx), omega_L);
      const real_type len_R   = std::hypot(dy, dx);
      theta[j] = (omega_L / len_L + omega_R / len_R) / (1 / len_L + 1 / len_R);
      omega_L  = omega_R;
      len_L    = len_R;
    }
    theta[n - 1] = omega_L;
  }

  SplineResult spline_angles_G2(std::span<const real_type> x,
                                std::span<const real_type> y,
                                real_type theta_init,
                                real_type theta_end,
                                std::span<real_type> theta,
                                std::span<real_type> workspace,
                                const SplineOptions &options) noexcept {
    SplineResult res;
    res.status = check_input(x, y, theta, workspace, 2);
    if (res.status != Status::ok) {
      return res;
    }
    const std::size_t n = x.size();
    const Workspace w   = make_workspace(workspace, n);
    guess_spline_angles(x, y, theta);
    theta[0]     = theta_init;
    theta[n - 1] = theta_end;
    if (n == 2) {
      res.status = eval_segments(x, y, theta, w.seg, false)
                       ? Status::ok
                       : Status::invalid_input;
      return res;
    }
    OpenSystem sys(x, y, theta, w);
    auto u = w.u.first(sys.size());
    std::copy(theta.begin() + 1, theta.end() - 1, u.begin());
    res = damped_newton(sys, u, w, options, static_cast<real_type>(n));
    sys.scatter(u);
    return res;
  }

  SplineResult spline_angles_G2_cyclic(std::span<const real_type> x,
                                       std::span<const real_type> y,
                                       std::span<real_type> theta,
                                       std::span<real_type> workspace,
                                       const SplineOptions &options) noexcept {
    SplineResult res;
    res.status = check_input(x, y, theta, workspace, 3);
    if (res.status != Status::ok) {
      return res;
    }
    const std::size_t n = x.size();
    const Workspace w   = make_workspace(workspace, n);
    guess_spline_angles(x, y, theta);
    // the end angle is the initial one plus the turning of the guess
    const real_type winding = std::round((theta[n - 1] - theta[0]) / two_pi);
    CyclicSystem sys(x, y, theta, winding, w);
    auto u = w.u.first(sys.size());
    std::copy(theta.begin(), theta.end() - 1, u.begin());
    res = damped_newton(sys, u, w, options, static_cast<real_type>(n));
    sys.scatter(u);
    return res;
  }

  SplineResult spline_angles_G2_optimal(std::span<const real_type> x,
                                        std::span<const real_type> y,
                                        SplineTarget target,
                                        std::span<real_type> theta,
                                        std::span<real_type> workspace,
                                        const SplineOptions &options) noexcept {
    SplineResult res;
    res.status = check_input(x, y, theta, workspace, 2);
    if (res.status != Status::ok) {
      return res;
    }
    const std::size_t n = x.size();
    const Workspace w   = make_workspace(workspace, n);
    guess_spline_angles(x, y, theta);

    ReducedProblem P(x, y, target, theta, w, options);
    {
      auto u = P.interior();
      std::copy(theta.begin() + 1, theta.end() - 1, u.begin());
    }

    // The G1 clothoid of a segment depends continuously on the end angles
    // only within pi of the chord direction: as in the original, the free
    // angles are kept within 0.99 pi of the initial guess (that is of the
    // first and last chord).
    constexpr real_type max_offset = 0.99 * pi;
    const real_type lo[2]{ theta[0] - max_offset, theta[n - 1] - max_offset };
    const real_type hi[2]{ theta[0] + max_offset, theta[n - 1] + max_offset };
    real_type z[2]{ theta[0], theta[n - 1] };
    EndAngleMinimizer minimizer(P, lo, hi, options);
    res = minimizer.run(z);
    P.finalize();
    theta[0]     = z[0];
    theta[n - 1] = z[1];
    return res;
  }

}  // namespace clothoids
