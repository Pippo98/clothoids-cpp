#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <span>
#include <utility>

#include "clothoids/dubins.hpp"
#include "polynomial.hpp"

// Port of Dubins3p of the original library (E. Bertolazzi, M. Frego): the middle angle is searched over the pairs of
// Dubins paths through the middle point.

namespace clothoids {

  namespace {

    constexpr real_type eps = std::numeric_limits<real_type>::epsilon();

    real_type into_pi_pi(real_type a) noexcept {
      a = std::fmod(a, two_pi);
      if (a < -pi) {
        a += two_pi;
      } else if (a > pi) {
        a -= two_pi;
      }
      return a;
    }

    // Angle 2 atan(t) + th of a root t of a polynomial in tan(angle / 2), or 2 atan(1 / z) + th of a root z of the
    // reciprocal polynomial.
    real_type root_angle(real_type root, bool reciprocal, real_type th) noexcept {
      return into_pi_pi(2 * (reciprocal ? std::atan2(real_type{ 1 }, root) : std::atan2(root, real_type{ 1 })) + th);
    }

    // Angles at the start of a Dubins path to (x1, y1) with angle theta1 (begin = true), or at the end of a path from
    // (x0, y0) with angle theta0 (begin = false), where the length of the shortest path can lose smoothness: the kind
    // changes, or an arc vanishes. Dubins::get_range_angles_begin and _end of the original. Writes at most 12 angles.
    int range_angles(real_type x0,
                     real_type y0,
                     real_type x1,
                     real_type y1,
                     real_type theta,
                     real_type k_max,
                     bool begin,
                     real_type *angles) noexcept {
      const real_type dx = x1 - x0;
      const real_type dy = y1 - y0;
      const real_type th = std::atan2(dy, dx);
      const real_type a  = into_pi_pi(theta - th);  // beta for begin, alpha for end
      const real_type d  = k_max * std::hypot(dx, dy);
      const real_type sa = std::sin(a);
      const real_type ca = std::cos(a);
      int npts           = 0;
      {  // CCC
        const real_type t3  = std::sin(2 * a);
        const real_type t2  = std::cos(2 * a);
        const real_type t5  = d * d;
        const real_type t6  = t5 * sa;
        const real_type t7  = ca * d;
        const real_type t11 = (10 - t5) * t5;
        const real_type t12 = 2 * t2 * (1 - t5);
        const real_type t15 = 16 * ca;
        const real_type t16 = (24 * t5 - 48) * sa;
        for (const real_type sd : { d, -d }) {
          const real_type t9  = sd * sa;
          const real_type t13 = sd * (t2 - t5);
          real_type c[5];
          if (begin) {
            c[0] = -24 * (t9 - ca) + 4 * ((t6 + t3) * sd - d * t7) + 26 + t11 - t12;
            c[1] = 8 * (t13 + t3) + t16 + sd * (40 - t15);
            c[2] = (8 * t5 - 16) * sa * sd - 2 * (d * d) * t5 + 12 * t2 + 4 * t5 * (t2 + 1) + 52;
            c[3] = 8 * (t13 - t3) + t16 + sd * (t15 + 40);
            c[4] = -24 * (t9 + ca) - 4 * ((t3 - t6) * sd - d * t7) + 26 + t11 - t12;
          } else {
            c[0] = 24 * (t9 + ca) + t11 - t12 - 4 * ((t6 + t3) * sd + d * t7) + 26;
            c[1] = -8 * (t13 - t3) + t16 + sd * (t15 - 40);
            c[2] = -2 * (d * d) * t5 + (-8 * t5 + 16) * sa * sd + 12 * t2 + 4 * t5 * (t2 + 1) + 52;
            c[3] = -8 * (t13 + t3) + t16 + sd * (-t15 - 40);
            c[4] = 24 * (t9 - ca) + t11 - t12 - 4 * ((t6 - t3) * sd - d * t7) + 26;
          }
          const bool reciprocal = std::abs(c[0]) >= std::abs(c[4]);
          if (reciprocal) {
            std::swap(c[0], c[4]);
            std::swap(c[1], c[3]);
          }
          real_type X[4];
          const int nr = detail::polynomial_roots(c, 4, X);
          for (int i = 0; i < nr; ++i) {
            angles[npts++] = root_angle(X[i], reciprocal, th);
          }
        }
      }
      {  // CSC
        const real_type t = d * d / 2 - 1;
        for (const real_type sd : { d, -d }) {
          const real_type tmp   = sd * sa + t;
          real_type A           = tmp - ca;
          const real_type B     = 2 * (sd + sa);
          real_type C           = tmp + ca;
          const bool reciprocal = std::abs(A) >= std::abs(C);
          if (reciprocal) {
            std::swap(A, C);
          }
          real_type X[2];
          const int nr = detail::quadratic_roots(A, B, C, X);
          for (int i = 0; i < nr; ++i) {
            angles[npts++] = root_angle(X[i], reciprocal, th);
          }
        }
      }
      return npts;
    }

    // Chandrupatla's bracketed root finder, as Utils::AlgoBracket of the original (tolerances 10 eps on x and f, at
    // most 200 iterations): a root of f in [a, b] where fa and fb have opposite signs.
    template <class F>
    real_type chandrupatla(real_type a, real_type b, real_type fa, real_type fb, F &&f, bool &converged) noexcept {
      converged = fa == 0;
      if (converged) {
        return a;
      }
      converged = fb == 0;
      if (converged) {
        return b;
      }
      constexpr real_type tol_x = 10 * eps;
      constexpr real_type tol_f = 10 * eps;
      real_type t               = 0.5;
      for (int iter = 1; iter < 200; ++iter) {
        const real_type dir   = b - a;
        const real_type width = std::abs(dir);
        const real_type scale = std::max(real_type{ 1 }, std::max(std::abs(a), std::abs(b)));
        const real_type x_tol = std::max(tol_x, 4 * eps * scale);
        converged             = width <= x_tol || std::nextafter(a, b) == b || std::nextafter(b, a) == a;
        if (converged) {
          break;
        }
        const real_type tol = std::min(real_type{ 0.5 }, x_tol / (2 * width));
        converged           = std::abs(fa) < tol_f || std::abs(fb) < tol_f;
        if (converged) {
          break;
        }
        t                  = std::clamp(t, tol, 1 - tol);
        const real_type c  = a + t * dir;
        const real_type fc = f(c);
        if (fc == 0) {
          converged = true;
          a = b = c;
          fa = fb = 0;
          break;
        }
        real_type d  = 0;
        real_type fd = 0;
        if ((0 < fc) == (0 < fa)) {
          d  = a;
          fd = fa;
        } else {
          d  = b;
          fd = fb;
          b  = a;
          fb = fa;
        }
        a  = c;
        fa = fc;
        // inverse quadratic interpolation where it is safe
        const real_type ba  = b - a;
        const real_type fba = fb - fa;
        const real_type bd  = b - d;
        const real_type fbd = fb - fd;
        const real_type xi  = ba / bd;
        const real_type ph  = fba / fbd;
        const real_type fl  = 1 - std::sqrt(1 - xi);
        const real_type fh  = std::sqrt(xi);
        if (fl < ph && ph < fh) {
          const real_type da  = d - a;
          const real_type fda = fd - fa;
          t                   = (fa / fba) * (fd / fbd) - (fa / fda) * (fb / fbd) * (da / ba);
        } else {
          t = 0.5;
        }
      }
      return std::abs(fa) < std::abs(fb) ? a : b;
    }

    // The problem, and the pair of Dubins paths through the middle point with a given angle there.
    struct Problem {
      real_type xi, yi, thetai, xm, ym, xf, yf, thetaf, k_max;
      int evaluations{ 0 };
    };

    struct Pair {
      std::array<DubinsResult, 2> paths{};
      real_type thetam{ 0 };
      real_type len{ 0 };
      real_type len_D{ 0 };  // derivative of the length with respect to the middle angle
    };

    Pair evaluate(Problem &P, real_type thetam) noexcept {
      Pair r;
      r.thetam   = thetam;
      r.paths[0] = build_dubins(P.xi, P.yi, P.thetai, P.xm, P.ym, thetam, P.k_max);
      r.paths[1] = build_dubins(P.xm, P.ym, thetam, P.xf, P.yf, P.thetaf, P.k_max);
      r.len      = r.paths[0].length() + r.paths[1].length();
      r.len_D    = r.paths[0].length_gradient.d_theta1 + r.paths[1].length_gradient.d_theta0;
      ++P.evaluations;
      return r;
    }

    // Dubins3p::build_sample.
    Pair search_sample(Problem &P, int sample_points) noexcept {
      Pair best = evaluate(P, 0);
      --P.evaluations;  // as the original, the first pair is not counted
      const real_type dangle = two_pi / sample_points;
      for (real_type thetam = dangle; thetam < two_pi; thetam += dangle) {
        Pair p = evaluate(P, thetam);
        if (p.len < best.len) {
          best = p;
        }
      }
      return best;
    }

    // Dubins3p::get_range_angles and get_sample_angles: the angles where the kinds of the paths can change, in [0, 2
    // pi] and sorted, and between consecutive ones at least three samples, at most sample_angle apart; angles closer
    // than tolerance merged. Returns their number (at most capacity).
    std::size_t sample_angles(const Problem &P,
                              real_type sample_angle,
                              real_type tolerance,
                              std::span<real_type> angles) noexcept {
      real_type ang[24];
      int npts = range_angles(P.xi, P.yi, P.xm, P.ym, P.thetai, P.k_max, false, ang);
      npts += range_angles(P.xm, P.ym, P.xf, P.yf, P.thetaf, P.k_max, true, ang + npts);
      for (int i = 0; i < npts; ++i) {
        while (ang[i] < 0) {
          ang[i] += two_pi;
        }
        while (ang[i] > two_pi) {
          ang[i] -= two_pi;
        }
      }
      std::sort(ang, ang + npts);
      std::size_t n = 0;
      auto push     = [&](real_type a) noexcept {
        if (n < angles.size()) {
          angles[n++] = a;
        }
      };
      auto wrap = [](real_type a) noexcept {
        return a < 0 ? a + two_pi : a >= two_pi ? a - two_pi : a;
      };
      if (npts > 0) {
        for (int i = 0; i < npts; ++i) {
          const real_type a    = i == 0 ? ang[npts - 1] - two_pi : ang[i - 1];
          const real_type b    = ang[i];
          const real_type diff = b - a;
          if (!(diff > 0)) {
            continue;
          }
          real_type delta = std::min(diff / 2.99999, sample_angle);
          if (delta <= 0) {
            delta = diff / 2.99999;
          }
          int iteration     = 0;
          real_type current = a;
          for (; current < b && iteration < 1000; ++iteration) {
            push(wrap(current));
            current += delta;
          }
          if (current >= b && iteration < 1000) {
            push(wrap(b));
          }
          if (iteration >= 1000) {
            push(a < 0 ? a + two_pi : a);
            push(b < 0 ? b + two_pi : b);
          }
        }
      } else {
        const int max_iterations = static_cast<int>(two_pi / sample_angle) + 1;
        real_type current        = 0;
        int iteration            = 0;
        for (; current < two_pi && iteration < max_iterations; ++iteration) {
          push(current);
          current += sample_angle;
        }
        if (current >= two_pi && iteration < max_iterations) {
          push(two_pi);
        }
      }
      std::sort(angles.begin(), angles.begin() + static_cast<std::ptrdiff_t>(n));
      const auto last = std::unique(angles.begin(),
                                    angles.begin() + static_cast<std::ptrdiff_t>(n),
                                    [&](real_type a, real_type b) {
                                      return std::abs(a - b) < tolerance;
                                    });
      return static_cast<std::size_t>(last - angles.begin());
    }

    // Dubins3p::build_pattern_search.
    Pair search_pattern(Problem &P,
                        const Dubins3pOptions &opt,
                        bool trichotomy,
                        bool bracket,
                        bool &exhausted) noexcept {
      const real_type tolerance   = opt.tolerance;
      auto same_kinds_sign_change = [](const Pair &A, const Pair &B) noexcept {
        return A.paths[0].type == B.paths[0].type && A.paths[1].type == B.paths[1].type && A.len_D * B.len_D <= 0;
      };
      auto derivative = [&](real_type theta) noexcept {
        const DubinsResult D0 = build_dubins(P.xi, P.yi, P.thetai, P.xm, P.ym, theta, P.k_max);
        const DubinsResult D1 = build_dubins(P.xm, P.ym, theta, P.xf, P.yf, P.thetaf, P.k_max);
        ++P.evaluations;
        return D0.length_gradient.d_theta1 + D1.length_gradient.d_theta0;
      };
      // The root of the derivative between two pairs of the bracket, then the bracket collapsed to it. The original
      // collapses it also when the root is longer than the middle pair: next to a jump of the length (the length of the
      // shortest Dubins path is not continuous) that loses the minimum. Here such a root is rejected, and the bracket
      // of this minimum is then reduced without roots (use_root false).
      bool use_root   = true;
      auto do_bracket = [&](Pair &L, Pair &C, Pair &R) noexcept {
        if (!use_root) {
          return false;
        }
        bool ok         = false;
        real_type theta = 0;
        if (same_kinds_sign_change(L, C)) {
          theta = chandrupatla(L.thetam, C.thetam, L.len_D, C.len_D, derivative, ok);
        } else if (same_kinds_sign_change(C, R)) {
          theta = chandrupatla(C.thetam, R.thetam, C.len_D, R.len_D, derivative, ok);
        }
        if (ok) {
          const Pair root = evaluate(P, theta);
          if (root.len <= C.len) {
            C = root;
            L = C;
            R = C;
          } else {
            ok       = false;
            use_root = false;
          }
        }
        return ok;
      };
      auto trichotomy_step = [&](Pair &A, Pair &P3, Pair &B) noexcept {
        if (bracket && do_bracket(A, P3, B)) {
          return;
        }
        const Pair P2 = evaluate(P, (A.thetam + 2 * P3.thetam) / 3);
        if (P2.len <= P3.len) {
          const Pair P1 = evaluate(P, (2 * A.thetam + P3.thetam) / 3);
          if (P1.len <= P2.len) {
            P3 = P1;
            B  = P2;
          } else {
            A  = P1;
            B  = P3;
            P3 = P2;
          }
        } else {
          const Pair P4 = evaluate(P, (B.thetam + 2 * P3.thetam) / 3);
          if (P4.len <= P3.len) {
            const Pair P5 = evaluate(P, (2 * B.thetam + P3.thetam) / 3);
            if (P5.len <= P4.len) {
              A  = P4;
              P3 = P5;
            } else {
              A  = P3;
              P3 = P4;
              B  = P5;
            }
          } else {
            A = P2;
            B = P4;
          }
        }
      };
      auto halving_step = [&](Pair &L, Pair &C, Pair &R) noexcept {
        if (bracket && do_bracket(L, C, R)) {
          return;
        }
        const Pair LL = evaluate(P, (C.thetam + L.thetam) / 2);
        const Pair RR = evaluate(P, (C.thetam + R.thetam) / 2);
        if (LL.len < RR.len) {
          if (LL.len < C.len) {
            R = C;
            C = LL;
          } else {
            L = LL;
            R = RR;
          }
        } else if (RR.len < C.len) {
          L = C;
          C = RR;
        } else {
          L = LL;
          R = RR;
        }
      };

      // at most 2 pi / sample_angle + 6 per range angle (24) samples: 504 with the smallest sample_angle
      std::array<real_type, 512> storage;
      const std::size_t n = sample_angles(P, opt.sample_angle, tolerance, storage);
      Pair best;
      best.len = std::numeric_limits<real_type>::infinity();
      if (n < 2) {  // not reached: the sampling has at least three angles
        return evaluate(P, n == 1 ? storage[0] : 0);
      }
      const std::span<const real_type> angles(storage.data(), n);
      Pair L;
      Pair C = evaluate(P, angles[n - 2]);
      Pair R = evaluate(P, angles[n - 1]);
      for (const real_type a : angles) {
        L = C;
        C = R;
        R = evaluate(P, a);
        if (C.len <= L.len && C.len <= R.len && C.len < 1.5 * best.len) {
          Pair LL  = L;
          Pair CC  = C;
          Pair RR  = R;
          use_root = true;
          // make the angles increase
          if (LL.thetam > CC.thetam) {
            LL.thetam -= two_pi;
          }
          if (RR.thetam < CC.thetam) {
            RR.thetam += two_pi;
          }
          while (RR.thetam - LL.thetam > tolerance) {
            if (P.evaluations >= opt.max_evaluations) {
              exhausted = true;
              break;
            }
            if (trichotomy) {
              trichotomy_step(LL, CC, RR);
            } else {
              halving_step(LL, CC, RR);
            }
          }
          if (CC.len < best.len) {
            best = CC;
          }
        }
      }
      return best;
    }

    // Dubins3p::build_ellipse: the middle angles where the middle point is on the ellipse of the construction, for the
    // four pairs of turning circles at the ends.
    // TOFIX: as in the original, the candidates often miss the shortest path (more than 1% longer on 28 of the 60
    // golden problems, see docs/TOFIX.md).
    bool search_ellipse(Problem &P, Pair &best) noexcept {
      best.len           = std::numeric_limits<real_type>::infinity();
      const real_type RR = 1 / P.k_max;
      const real_type ii[4]{ RR, RR, -RR, -RR };
      const real_type jj[4]{ RR, -RR, RR, -RR };
      // the tangents turned by -90 degrees
      const real_type ni[2]{ std::sin(P.thetai), -std::cos(P.thetai) };
      const real_type nf[2]{ std::sin(P.thetaf), -std::cos(P.thetaf) };
      for (int kk = 0; kk < 4; ++kk) {
        // centers of the circles, in the standard form (-1, 0), (1, 0)
        const real_type cxI = P.xi + ii[kk] * ni[0];
        const real_type cyI = P.yi + ii[kk] * ni[1];
        const real_type cxF = P.xf + jj[kk] * nf[0];
        const real_type cyF = P.yf + jj[kk] * nf[1];
        const real_type dx  = cxF - cxI;
        const real_type dy  = cyF - cyI;
        const real_type th  = std::atan2(dy, dx);
        const real_type l   = std::hypot(dx, dy);
        const real_type l2  = l * l;
        const real_type X   = P.xm - cxI;
        const real_type Y   = P.ym - cyI;
        const real_type x0  = (2 / l2) * (X * dx + Y * dy) - 1;
        const real_type y0  = (2 / l2) * (Y * dx - X * dy);
        const real_type R   = (2 / l) * RR;
        const real_type x02 = x0 * x0;
        const real_type y02 = y0 * y0;
        const real_type c[5]{ x0 * (R - y0),
                              -2 * R * y0 - 2 * x02 + 2 * y02 + 2,
                              6 * x0 * y0,
                              -2 * R * y0 + 2 * x02 - 2 * y02 - 2,
                              -x0 * (R + y0) };
        real_type r[4];
        const int nr = detail::polynomial_roots(c, 4, r);
        for (int i = 0; i < nr; ++i) {
          const real_type theta = 2 * std::atan(r[i]);
          const real_type cc    = std::cos(theta);
          const real_type ss    = std::sin(theta);
          const real_type a     = -(R * cc + y0) * ss / (ss * y0 + cc * x0);
          if (a < 0) {
            continue;
          }
          const Pair p = evaluate(P, theta + th);
          if (p.len < best.len) {
            best = p;
          }
        }
      }
      return std::isfinite(best.len);
    }

  }  // namespace

  Dubins3pResult build_dubins_3p(real_type xi,
                                 real_type yi,
                                 real_type thetai,
                                 real_type xm,
                                 real_type ym,
                                 real_type xf,
                                 real_type yf,
                                 real_type thetaf,
                                 real_type k_max,
                                 const Dubins3pOptions &options) noexcept {
    Dubins3pResult r;
    for (const real_type v : { xi, yi, thetai, xm, ym, xf, yf, thetaf, k_max }) {
      if (!std::isfinite(v)) {
        return r;
      }
    }
    // the ranges of the setters of the original
    if (!(k_max > 0) || !(options.tolerance > 0 && options.tolerance < 1) ||
        !(180 * options.sample_angle > pi && 3 * options.sample_angle <= two_pi) || options.sample_points < 4 ||
        options.sample_points > 36000000 || options.max_evaluations < 1 || options.max_evaluations >= 1000000) {
      return r;
    }
    Problem P{ xi, yi, thetai, xm, ym, xf, yf, thetaf, k_max };
    Pair best;
    Status st      = Status::ok;
    bool exhausted = false;
    switch (options.method) {
      case Dubins3pMethod::sample:
        best = search_sample(P, options.sample_points);
        break;
      case Dubins3pMethod::pattern_search:
        best = search_pattern(P, options, false, false, exhausted);
        break;
      case Dubins3pMethod::pattern_trichotomy:
        best = search_pattern(P, options, true, false, exhausted);
        break;
      case Dubins3pMethod::pattern_search_bracket:
        best = search_pattern(P, options, false, true, exhausted);
        break;
      case Dubins3pMethod::pattern_trichotomy_bracket:
        best = search_pattern(P, options, true, true, exhausted);
        break;
      case Dubins3pMethod::ellipse:
        if (!search_ellipse(P, best)) {
          st = Status::not_converged;
        }
        break;
      default:
        return r;
    }
    if (exhausted) {
      st = Status::not_converged;
    }
    r.paths       = best.paths;
    r.evaluations = P.evaluations;
    r.status      = st;
    return r;
  }

}  // namespace clothoids
