#include "clothoids/dubins.hpp"

#include <cmath>
#include <limits>
#include <utility>

namespace clothoids {

  namespace {

    // Angles to [0, 2 pi] and to [-pi, pi], as the original: the bounds are kept.
    real_type into_0_2pi(real_type a) noexcept {
      a = std::fmod(a, two_pi);
      return a < 0 ? a + two_pi : a;
    }

    real_type into_pi_pi(real_type a) noexcept {
      a = std::fmod(a, two_pi);
      if (a < -pi) {
        a += two_pi;
      } else if (a > pi) {
        a -= two_pi;
      }
      return a;
    }

    // Real roots of a z^2 + b z + c, increasing; the overflow-safe formula of the original (PolynomialRoots::Quadratic,
    // by E. Bertolazzi): the larger root from the formula, the other one from the product c / a. Returns their number:
    // 0 for complex roots, 1 when a = 0 (and b != 0), a double root twice.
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

    // The path in standard form: from the origin with angle alpha to (d, 0) with angle beta, curvature at most 1.
    struct Normalized {
      DubinsType type{ DubinsType::LSL };
      real_type L[3]{ 0, 0, 0 };
      real_type length{ std::numeric_limits<real_type>::infinity() };

      void candidate(DubinsType t, real_type l1, real_type l2, real_type l3) noexcept {
        const real_type ll = l1 + l2 + l3;
        if (ll < length) {
          length = ll;
          L[0]   = l1;
          L[1]   = l2;
          L[2]   = l3;
          type   = t;
        }
      }
    };

  }  // namespace

  std::string_view to_string(DubinsType t) noexcept {
    switch (t) {
      case DubinsType::LSL:
        return "LSL";
      case DubinsType::RSR:
        return "RSR";
      case DubinsType::LSR:
        return "LSR";
      case DubinsType::RSL:
        return "RSL";
      case DubinsType::LRL:
        return "LRL";
      case DubinsType::RLR:
        return "RLR";
    }
    return "unknown";
  }

  DubinsResult build_dubins(real_type x0,
                            real_type y0,
                            real_type theta0,
                            real_type x1,
                            real_type y1,
                            real_type theta1,
                            real_type k_max) noexcept {
    DubinsResult r;
    const real_type dx = x1 - x0;
    const real_type dy = y1 - y0;
    if (!(k_max > 0) || !std::isfinite(k_max) || !std::isfinite(dx) || !std::isfinite(dy) || !std::isfinite(theta0) ||
        !std::isfinite(theta1)) {
      return r;
    }
    // Standard form, as the original: the chord along the x axis, the lengths in units of 1 / k_max. The lengths of the
    // arcs are their turns; LSL and RSR from the direction of the segment, LSR and RSL from the tangent half angle of
    // it, LRL and RLR from that of the final turn.
    const real_type th    = std::atan2(dy, dx);
    const real_type alpha = into_pi_pi(theta0 - th);
    const real_type beta  = into_pi_pi(theta1 - th);
    const real_type d     = k_max * std::hypot(dx, dy);

    const real_type ca   = std::cos(alpha);
    const real_type sa   = std::sin(alpha);
    const real_type cb   = std::cos(beta);
    const real_type sb   = std::sin(beta);
    const real_type ab   = alpha - beta;
    const real_type cab  = std::cos(ab);
    const real_type sab  = std::sin(ab);
    const real_type sasb = sa + sb;
    const real_type cacb = ca + cb;
    const real_type dx2  = 2 * d;
    const real_type dd2  = d * d / 2;
    const real_type dca  = d * ca;
    const real_type dsa  = d * sa;
    const real_type dcb  = d * cb;
    const real_type dsb  = d * sb;
    const real_type a2   = 2 - cacb;
    const real_type b2   = 2 * sasb;
    const real_type c2   = 2 + cacb;

    Normalized best;
    {  // LSL
      const real_type A = d + sa - sb;
      const real_type B = cb - ca;
      real_type thM     = std::atan2(B, A);
      real_type l2      = A * std::cos(thM) + B * std::sin(thM);
      if (l2 < 0) {
        thM += pi;
        l2 = -l2;
      }
      best.candidate(DubinsType::LSL, into_0_2pi(thM - alpha), l2, into_0_2pi(beta - thM));
    }
    {  // RSR
      const real_type A = d - sa + sb;
      const real_type B = ca - cb;
      real_type thM     = std::atan2(B, A);
      real_type l2      = A * std::cos(thM) + B * std::sin(thM);
      if (l2 < 0) {
        thM += pi;
        l2 = -l2;
      }
      best.candidate(DubinsType::RSR, into_0_2pi(alpha - thM), l2, into_0_2pi(thM - beta));
    }
    // LSR and RSL: a quadratic in the tangent of half the direction of the segment, or in its inverse
    const bool good = std::abs(a2) > std::abs(c2);
    for (const bool lsr : { true, false }) {
      real_type X[2];
      const int nr = quadratic_roots(good ? a2 : c2, lsr ? b2 + dx2 : b2 - dx2, good ? c2 : a2, X);
      for (int i = 0; i < nr; ++i) {
        const real_type X2 = X[i] * X[i];
        const real_type t  = std::atan2(-2 * X[i], good ? X2 - 1 : 1 - X2);
        if (lsr) {
          const real_type l2 = (d + sasb) * std::cos(t) - cacb * std::sin(t);
          if (l2 >= 0) {
            best.candidate(DubinsType::LSR, into_0_2pi(t - alpha), l2, into_0_2pi(t - beta));
          }
        } else {
          const real_type l2 = (d - sasb) * std::cos(t) + cacb * std::sin(t);
          if (l2 >= 0) {
            best.candidate(DubinsType::RSL, into_0_2pi(alpha - t), l2, into_0_2pi(beta - t));
          }
        }
      }
    }
    {  // LRL: a quadratic in the tangent of half the final turn minus pi / 2
      real_type Z[2];
      const int nr = quadratic_roots(cab - 1 + dd2 + d * sasb, 4 * (dcb + sab), 3 + dd2 + dsa - 3 * (dsb + cab), Z);
      for (int i = 0; i < nr; ++i) {
        const real_type l3 = pi + 2 * std::atan(Z[i]);
        const real_type t  = l3 + ab;
        const real_type l1 = into_0_2pi(std::atan2(dca + sab - 2 * std::sin(t), dsa + 1 - cab + 2 * std::cos(t)));
        best.candidate(DubinsType::LRL, l1, into_0_2pi(l1 + t), l3);
      }
    }
    {  // RLR
      real_type Z[2];
      const int nr = quadratic_roots(cab - 1 + dd2 - d * sasb, 4 * (dcb - sab), 3 + dd2 - dsa + 3 * (dsb - cab), Z);
      for (int i = 0; i < nr; ++i) {
        const real_type l3 = pi + 2 * std::atan(Z[i]);
        const real_type t  = ab - l3;
        const real_type l1 = into_0_2pi(std::atan2(dca - sab + 2 * std::sin(t), 1 - dsa - cab + 2 * std::cos(t)));
        best.candidate(DubinsType::RLR, l1, into_0_2pi(l1 - t), l3);
      }
    }
    if (!std::isfinite(best.length)) {
      r.status = Status::not_converged;  // not reached: LSL and RSR always exist
      return r;
    }

    // derivatives of the length with respect to alpha and beta, that is theta0 and theta1
    const real_type *L = best.L;
    real_type g0       = 0;
    real_type g1       = 0;
    switch (best.type) {
      case DubinsType::LSL:
        g0 = std::cos(L[0]) - 1;
        g1 = 1 - std::cos(L[2]);
        break;
      case DubinsType::RSR:
        g0 = 1 - std::cos(L[0]);
        g1 = std::cos(L[2]) - 1;
        break;
      case DubinsType::LSR:
        g0 = std::cos(L[0]) - 1;
        g1 = std::cos(L[2]) - 1;
        break;
      case DubinsType::RSL:
        g0 = 1 - std::cos(L[0]);
        g1 = 1 - std::cos(L[2]);
        break;
      case DubinsType::LRL: {
        const real_type t2 = 2 * std::sin(ab + (L[0] + L[2]));
        g0                 = (dca + sab) / t2 - 1;
        g1                 = 1 - (dcb + sab) / t2;
        break;
      }
      case DubinsType::RLR: {
        const real_type t2 = 2 * std::sin(ab - (L[0] + L[2]));
        g0                 = (dca - sab) / t2 + 1;
        g1                 = (sab - dcb) / t2 - 1;
        break;
      }
    }

    // signs of the curvatures, and the path in the original scale
    real_type s[3] = { 1, 0, 1 };
    switch (best.type) {
      case DubinsType::LSL:
        break;
      case DubinsType::RSR:
        s[0] = s[2] = -1;
        break;
      case DubinsType::LSR:
        s[2] = -1;
        break;
      case DubinsType::RSL:
        s[0] = -1;
        break;
      case DubinsType::LRL:
        s[1] = -1;
        break;
      case DubinsType::RLR:
        s[0] = s[2] = -1;
        s[1]        = 1;
        break;
    }
    r.segments[0] = ClothoidCurve(x0, y0, theta0, s[0] * k_max, 0, L[0] / k_max);
    for (std::size_t k = 1; k < 3; ++k) {
      const ClothoidCurve &p = r.segments[k - 1];
      const Vec2 e           = p.end_point();
      r.segments[k]          = ClothoidCurve(e.x, e.y, p.theta_end(), s[k] * k_max, 0, L[k] / k_max);
    }
    r.type            = best.type;
    r.length_gradient = { g0 / k_max, g1 / k_max };
    r.status          = Status::ok;
    return r;
  }

}  // namespace clothoids
