#include "projection.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>

#include "clothoids/fresnel.hpp"
#include "clothoids/types.hpp"

namespace clothoids::detail {

  namespace {

    constexpr real_type infinity = std::numeric_limits<real_type>::infinity();

    // Tolerance on the abscissa of the Newton iterations.
    constexpr real_type tolerance = 1e-10;

    // atan(x) / x, with its series near 0.
    real_type atanc(real_type x) noexcept {
      if (std::abs(x) < 0.03) {
        const real_type x2 = x * x;
        return 1 - x2 * ((1. / 3.) - x2 * ((1. / 5.) - x2 * ((1. / 7.) - x2 * ((1. / 9.) - (x2 / 11)))));
      }
      return std::atan(x) / x;
    }

    // Signed arc length from p to the projection of q on the circle through p with the angle and the curvature of p.
    real_type project_on_circle(const CurveState &p, real_type qx, real_type qy) noexcept {
      const real_type dx = p.x - qx;
      const real_type dy = p.y - qy;
      const real_type c  = std::cos(p.theta);
      const real_type sn = std::sin(p.theta);
      const real_type a0 = c * dy - sn * dx;
      const real_type b0 = sn * dy + c * dx;
      const real_type k  = p.kappa;
      if (1 + 2 * a0 * k > 0) {
        const real_type h = b0 / (1 + a0 * k);
        return -h * atanc(h * k);
      }
      real_type om = std::atan2(b0, a0 + 1 / k);
      if (k < 0) {
        om += om < 0 ? pi : -pi;
      }
      return -om / k;
    }

    struct Root {
      bool ok{ false };
      real_type s{ 0 };
    };

    // Newton-like iteration on the abscissa of the projection of q on a curve, from the guess s in [a, b]: each step
    // projects q on the osculating circle. state(s) is the CurveState of the curve at s.
    template <class State>
    Root newton_on_circles(const State &state, real_type a, real_type b, real_type qx, real_type qy, real_type s) {
      int clipped = 0;  // consecutive steps clipped to [a, b]
      for (int iter = 0; iter < 20 && clipped < 2; ++iter) {
        const real_type ds = project_on_circle(state(s), qx, qy);
        s += ds;
        if (std::abs(ds) < tolerance) {
          return { s >= a - tolerance && s <= b + tolerance, s };
        }
        if (s < a) {
          s = a;
          ++clipped;
        } else if (s > b) {
          s = b;
          ++clipped;
        } else {
          clipped = 0;
        }
      }
      return { false, s };
    }

    // Abscissa and distance of a point of a curve closest to q.
    struct Candidate {
      real_type s{ 0 };
      real_type distance{ infinity };
      bool converged{ true };
    };

    ClothoidCurve with_length(const ClothoidCurve &c, real_type length) noexcept {
      return { { c.x_begin(), c.y_begin(), c.theta_begin(), c.kappa_begin() }, c.dkappa(), length };
    }

    ClothoidCurve reversed(const ClothoidCurve &c) noexcept {
      ClothoidCurve r = c;
      r.reverse();
      return r;
    }

    // Arc length over which the angle of the arc varies by turn >= 0, the curvature not changing sign.
    real_type turn_length(const ClothoidCurve &c, real_type turn) noexcept {
      return length_to_angle(c.kappa_begin(), c.dkappa(), std::copysign(turn, c.kappa_begin()));
    }

    // The part of the arc after the abscissa s.
    ClothoidCurve tail(const ClothoidCurve &c, real_type s) noexcept {
      ClothoidCurve r = c;
      r.trim(s, c.length());
      return r;
    }

    // -- Standard clothoid (C(t), S(t)): angle pi/2 t^2, curvature pi t ----------------------------------------------

    CurveState standard_state(real_type t) noexcept {
      const FresnelCS f = fresnel_cs(t);
      return { f.C, f.S, half_pi * t * t, pi * t };
    }

    real_type standard_distance(real_type t, real_type qx, real_type qy) noexcept {
      const FresnelCS f = fresnel_cs(t);
      return std::hypot(f.C - qx, f.S - qy);
    }

    // Projection on the standard clothoid for t in [a, b], 0 <= a < b, turning by at most 2 pi: Newton from the ends
    // where the distance decreases inwards, else from the middle.
    Candidate standard_on_range(real_type a, real_type b, real_type qx, real_type qy) noexcept {
      FresnelCS f = fresnel_cs(a);
      bool ok0    = std::cos(half_pi * a * a - std::atan2(f.S - qy, f.C - qx)) < 0;  // the distance decreases at a
      f           = fresnel_cs(b);
      bool ok1    = std::cos(half_pi * b * b - std::atan2(f.S - qy, f.C - qx)) > 0;  // the distance increases at b

      real_type s0 = a;
      if (ok0) {
        const Root r = newton_on_circles(standard_state, a, b, qx, qy, s0);
        ok0          = r.ok;
        s0           = r.ok ? r.s : s0;
      }
      const real_type d0 = standard_distance(s0, qx, qy);

      real_type s1 = b;
      if (ok1) {
        const Root r = newton_on_circles(standard_state, a, b, qx, qy, s1);
        ok1          = r.ok;
        s1           = r.ok ? r.s : s1;
      }
      const real_type d1 = standard_distance(s1, qx, qy);

      if (!ok0 && !ok1) {
        const Root r = newton_on_circles(standard_state, a, b, qx, qy, (s0 + s1) / 2);
        if (r.ok) {
          const real_type dm = standard_distance(r.s, qx, qy);
          if (dm < d0 && dm < d1) {
            return { r.s, dm };
          }
        }
      }
      return d0 < d1 ? Candidate{ s0, d0 } : Candidate{ s1, d1 };
    }

    // Projection on an arc with kappa0 dkappa >= 0 and dkappa != 0 (the inflection point is at or before the start),
    // mapped on the standard clothoid.
    Candidate standard(const ClothoidCurve &c, real_type qx, real_type qy) noexcept {
      const real_type dk      = c.dkappa();
      const real_type s_flex  = -c.kappa_begin() / dk;  // <= 0
      const real_type th_flex = c.theta_begin() + 0.5 * c.kappa_begin() * s_flex;
      const real_type sf      = std::sin(th_flex);
      const real_type cf      = std::cos(th_flex);
      const real_type gamma   = std::sqrt(std::abs(dk) / pi);
      const real_type a       = -s_flex * gamma;
      const real_type b       = (c.length() - s_flex) * gamma;
      const Vec2 p_flex       = c.eval(s_flex);
      const real_type dx      = qx - p_flex.x;
      const real_type dy      = qy - p_flex.y;
      // q in the frame of the standard clothoid
      const real_type qqx = gamma * (cf * dx + sf * dy);
      const real_type qqy = (dk < 0 ? -gamma : gamma) * (cf * dy - sf * dx);

      auto back = [&](const Candidate &r, bool converged) noexcept {
        return Candidate{ s_flex + r.s / gamma, r.distance / gamma, converged };
      };

      if (b * b - a * a <= 4) {  // at most one turn
        return back(standard_on_range(a, b, qqx, qqy), true);
      }
      // the standard clothoid spirals around (1/2, 1/2): look for the turn at the distance of q from that point
      const FresnelCS fa = fresnel_cs(a);
      const real_type di = std::hypot(qqx - 0.5, qqy - 0.5);
      const real_type da = std::hypot(fa.C - 0.5, fa.S - 0.5);
      if (di >= da) {
        const real_type La = 4 / (a + std::sqrt(a * a + 4));
        return back(standard_on_range(a, a + La, qqx, qqy), true);
      }
      const FresnelCS fb = fresnel_cs(b);
      const real_type db = std::hypot(fb.C - 0.5, fb.S - 0.5);
      if (di <= db) {
        const real_type Lb = 4 / (b + std::sqrt(b * b - 4));
        return back(standard_on_range(b - Lb, b, qqx, qqy), true);
      }
      real_type ss   = a;
      bool converged = false;
      for (int iter = 0; iter < 20 && !converged; ++iter) {
        const FresnelCS f    = fresnel_cs(ss);
        const real_type rhox = f.C - 0.5;
        const real_type rhoy = f.S - 0.5;
        const real_type rho  = std::hypot(rhox, rhoy);
        const real_type fun  = rho - di;
        const real_type phi  = half_pi * ss * ss - std::atan2(rhoy, rhox);
        const real_type df   = std::cos(phi);
        const real_type t    = std::sin(phi);
        const real_type ddf  = t * (pi * ss - t / rho);
        const real_type ds   = (fun * df) / (df * df - fun * ddf / 2);
        ss -= ds;
        converged = std::abs(ds) < tolerance;
      }
      const real_type Lp     = std::min(b - ss, 4 / (ss + std::sqrt(ss * ss + 4)));
      const real_type Lm     = std::min(ss - a, 4 / (ss + std::sqrt(ss * ss - 4)));
      const Candidate after  = standard_on_range(ss, ss + Lp, qqx, qqy);
      const Candidate before = standard_on_range(ss - Lm, ss, qqx, qqy);
      return back(after.distance < before.distance ? after : before, converged);
    }

    // -- Arcs of large curvature
    // ---------------------------------------------------------------------------------------

    // Projection on an arc that turns by at most 2 pi: Newton from the ends where the distance decreases inwards,
    // else from the middle.
    Candidate one_turn(const ClothoidCurve &c, real_type qx, real_type qy) noexcept {
      const real_type L = c.length();
      auto state        = [&c](real_type s) noexcept {
        return c.state(s);
      };
      const CurveState p0 = c.state_begin();
      const CurveState p1 = c.state(L);
      bool ok0            = std::cos(p0.theta - std::atan2(p0.y - qy, p0.x - qx)) < 0;  // the distance decreases at 0
      bool ok1            = std::cos(p1.theta - std::atan2(p1.y - qy, p1.x - qx)) > 0;  // the distance increases at L

      real_type s0 = 0;
      Vec2 x0{ p0.x, p0.y };
      if (ok0) {
        const Root r = newton_on_circles(state, 0, L, qx, qy, s0);
        ok0          = r.ok;
        if (r.ok) {
          s0 = r.s;
          x0 = c.eval(s0);
        }
      }
      const real_type d0 = std::hypot(x0.x - qx, x0.y - qy);

      real_type s1 = L;
      Vec2 x1{ p1.x, p1.y };
      if (ok1) {
        const Root r = newton_on_circles(state, 0, L, qx, qy, s1);
        ok1          = r.ok;
        if (r.ok) {
          s1 = r.s;
          x1 = c.eval(s1);
        }
      }
      const real_type d1 = std::hypot(x1.x - qx, x1.y - qy);

      if (!ok0 && !ok1) {
        const Root r = newton_on_circles(state, 0, L, qx, qy, (s0 + s1) / 2);
        if (r.ok) {
          const Vec2 xm      = c.eval(r.s);
          const real_type dm = std::hypot(xm.x - qx, xm.y - qy);
          if (dm < d0 && dm < d1) {
            return { r.s, dm };
          }
        }
      }
      return d0 < d1 ? Candidate{ s0, d0 } : Candidate{ s1, d1 };
    }

    // Projection on an arc with kappa0 dkappa >= 0 and large curvature: the turn that can hold the closest point is
    // found from the osculating circles at the ends, else the arc is split in two halves of the angle variation.
    Candidate quasi_circular(const ClothoidCurve &c, real_type qx, real_type qy) noexcept {
      const real_type L    = c.length();
      const real_type turn = std::abs(c.delta_theta(L));
      if (turn <= two_pi) {
        return one_turn(c, qx, qy);
      }
      // q out of the osculating circle at the start: the closest point is on the first turn
      const real_type k0 = c.kappa_begin();
      const real_type cx = c.x_begin() - std::sin(c.theta_begin()) / k0;
      const real_type cy = c.y_begin() + std::cos(c.theta_begin()) / k0;
      if (1 <= std::abs(k0) * std::hypot(qx - cx, qy - cy)) {
        return one_turn(with_length(c, turn_length(c, two_pi)), qx, qy);
      }
      // q in the osculating circle at the end: the closest point is on the last turn
      const ClothoidCurve r = reversed(c);
      const real_type k1    = r.kappa_begin();
      const real_type rx    = r.x_begin() - std::sin(r.theta_begin()) / k1;
      const real_type ry    = r.y_begin() + std::cos(r.theta_begin()) / k1;
      if (1 >= std::abs(k1) * std::hypot(qx - rx, qy - ry)) {
        Candidate p = one_turn(with_length(r, turn_length(r, two_pi)), qx, qy);
        p.s         = L - p.s;
        return p;
      }
      const real_type ell = turn_length(c, turn / 2);
      const Candidate p0  = quasi_circular(with_length(c, ell), qx, qy);
      Candidate p1        = quasi_circular(tail(c, ell), qx, qy);
      if (p1.distance < p0.distance) {
        p1.s += ell;
        return p1;
      }
      return p0;
    }

    // Projection on an arc with kappa0 dkappa >= 0: the part with small curvature on the standard clothoid, the rest
    // as quasi circular.
    Candidate monotone(const ClothoidCurve &c, real_type qx, real_type qy) noexcept {
      constexpr real_type turns = 4;  // turns after which the arc is considered quasi circular
      const real_type L         = c.length();
      const real_type k0        = std::abs(c.kappa_begin());
      const real_type dk        = std::abs(c.dkappa());
      const real_type DK        = std::sqrt(turns * two_pi * dk);
      if (k0 >= DK) {
        return quasi_circular(c, qx, qy);
      }
      if (k0 + dk * L <= DK) {
        return standard(c, qx, qy);
      }
      const real_type ell = (DK - k0) / dk;
      Candidate p0        = standard(with_length(c, ell), qx, qy);
      Candidate p1        = quasi_circular(tail(c, ell), qx, qy);
      const bool both     = p0.converged && p1.converged;
      if (p0.distance < p1.distance) {
        p0.converged = both;
        return p0;
      }
      p1.s += ell;
      p1.converged = both;
      return p1;
    }

    // -- Offset curve
    // --------------------------------------------------------------------------------------------------

    // Osculating circle iteration on the offset curve eval(s, offset), s in [a, b], from the middle of the piece.
    Root newton_on_offset(const ClothoidCurve &c,
                          real_type offset,
                          real_type a,
                          real_type b,
                          real_type qx,
                          real_type qy) noexcept {
      real_type s = (a + b) / 2;
      for (int iter = 0; iter < 20; ++iter) {
        const CurveState p    = c.state(s);
        const real_type scale = 1 - offset * p.kappa;  // derivative of the arc length of the offset curve
        if (scale == 0) {
          return { false, s };                         // cusp of the offset curve
        }
        const real_type sn = std::sin(p.theta);
        const real_type cs = std::cos(p.theta);
        // osculating circle of the offset curve, oriented as the arc
        const CurveState po{ p.x - offset * sn, p.y + offset * cs, p.theta, p.kappa / scale };
        const real_type next = std::clamp(s + project_on_circle(po, qx, qy) / scale, a, b);
        const bool done      = std::abs(next - s) <= tolerance * (1 + std::abs(s));
        s                    = next;
        if (done) {
          return { true, s };
        }
      }
      return { false, s };
    }

    // A point of the offset curve eval(s, offset) seen from q.
    struct OffsetPoint {
      real_type s{ 0 };
      real_type distance{ 0 };  // from q
      real_type circle{ 0 };    // signed distance of q from the osculating circle at s, positive outside
    };

    // sigma: sign of the curvature w = kappa / (1 - offset kappa) of the offset curve on the part of the arc that holds
    // s, which rounding can flip at a cusp (1 = offset kappa) or at the inflection point.
    OffsetPoint offset_point(const ClothoidCurve &c,
                             real_type offset,
                             real_type sigma,
                             real_type s,
                             real_type qx,
                             real_type qy) noexcept {
      const CurveState p = c.state(s);
      const real_type nx = -std::sin(p.theta);
      const real_type ny = std::cos(p.theta);
      const real_type dx = qx - (p.x + offset * nx);
      const real_type dy = qy - (p.y + offset * ny);
      const real_type d  = std::hypot(dx, dy);
      // |q - center| - radius, with the center at the offset point + n / w, without cancellation on large circles
      const real_type w      = sigma * std::abs(p.kappa / (1 - offset * p.kappa));
      const real_type circle = sigma * (w * d * d - 2 * (dx * nx + dy * ny)) /
                               (std::hypot(w * dx - nx, w * dy - ny) + 1);
      return { s, d, std::isfinite(circle) ? circle : d };  // at a cusp the circle shrinks to the point
    }

  }  // namespace

  real_type length_to_angle(real_type kappa0, real_type dkappa, real_type dtheta) noexcept {
    if (dtheta == 0) {
      return 0;
    }
    // k h + sigma dkappa h^2 / 2 = |dtheta|, with sigma the sign of dtheta and k = sigma kappa0 >= 0 up to rounding;
    // sigma dkappa |dtheta| = dkappa dtheta
    const real_type sigma = dtheta > 0 ? 1 : -1;
    const real_type k     = sigma * kappa0;
    const real_type disc  = k * k + 2 * dkappa * dtheta;
    const real_type den   = k + std::sqrt(std::max(disc, real_type{ 0 }));
    if (disc < 0 || !(den > 0)) {
      return infinity;
    }
    return 2 * std::abs(dtheta) / den;
  }

  ArcProjection project_on_arc(const ClothoidCurve &c, real_type qx, real_type qy) noexcept {
    const real_type L = c.length();
    if (L <= 0) {
      return {};
    }
    const real_type k0 = c.kappa_begin();
    const real_type dk = c.dkappa();
    Candidate p;
    if (k0 * dk >= 0) {                    // the inflection point is not after the start
      p = monotone(c, qx, qy);
    } else if (dk * c.kappa_end() <= 0) {  // the inflection point is not before the end: the arc reversed
      p   = monotone(reversed(c), qx, qy);
      p.s = L - p.s;
    } else {                               // split at the inflection point
      const real_type s_flex = -k0 / dk;
      const Vec2 pf          = c.eval(s_flex);
      const real_type th     = c.theta(s_flex);
      const Candidate p0     = monotone(ClothoidCurve({ pf.x, pf.y, th, 0 }, dk, L - s_flex), qx, qy);
      const Candidate p1     = monotone(ClothoidCurve({ pf.x, pf.y, th + pi, 0 }, dk, s_flex), qx, qy);
      p                      = p1.distance < p0.distance ? Candidate{ s_flex - p1.s, p1.distance, true }
                                                         : Candidate{ s_flex + p0.s, p0.distance, true };
      p.converged            = p0.converged && p1.converged;
    }
    return { std::clamp(p.s, real_type{ 0 }, L), p.converged };
  }

  ArcProjection project_on_offset_arc(const ClothoidCurve &c, real_type qx, real_type qy, real_type offset) noexcept {
    constexpr real_type max_turn = pi / 12;  // largest angle variation of a piece solved by the iteration
    real_type L                  = c.length();
    if (L <= 0) {
      return {};
    }
    const real_type dk = c.dkappa();
    if (dk == 0 && c.kappa_begin() != 0) {
      // a circle repeats itself after one turn: the further turns coincide with the first up to the rounding, which
      // grows with the angle, so that no bound can skip them
      L = std::min(L, two_pi / std::abs(c.kappa_begin()));
    }
    // The angle is monotone between the inflection point and the ends; the offset curve has a cusp where
    // 1 = offset kappa(s).
    std::array<real_type, 4> breaks{ 0, L, L, L };
    std::size_t nbreaks = 1;
    real_type s_cusp    = -1;
    if (dk != 0) {
      s_cusp = (1 / offset - c.kappa_begin()) / dk;
      for (const real_type s : { -c.kappa_begin() / dk, s_cusp }) {
        if (s > 0 && s < L) {
          breaks[nbreaks++] = s;
        }
      }
    }
    breaks[nbreaks++] = L;
    std::sort(breaks.begin(), breaks.begin() + static_cast<std::ptrdiff_t>(nbreaks));

    ArcProjection best;
    real_type best_distance = infinity;
    auto consider           = [&](real_type s, real_type d, bool converged) noexcept {
      if (d < best_distance) {
        best_distance = d;
        best          = { s, converged };
      }
    };

    // Each part is searched by halving its angle variation, the nearer half first, down to pieces that turn by at most
    // max_turn. On a part the curvature w of the offset curve has one sign and |w| is monotone, so its osculating
    // circles are nested (Tait-Kneser theorem): a piece lies inside the circle at its end of smaller |w| and outside
    // the circle at its end of larger |w|. It also lies in the ellipse with foci at its ends and major axis its length.
    struct Piece {
      OffsetPoint a, b;
      real_type bound;  // lower bound of the distance of the piece from q
    };
    // Each halving adds at most one piece to the stack; the pieces of a deeper halving would turn by less than the
    // rounding of the angle, and are solved as they are.
    std::array<Piece, std::numeric_limits<real_type>::digits + 1> stack;

    for (std::size_t i = 0; i + 1 < nbreaks; ++i) {
      const real_type u = breaks[i];
      const real_type v = breaks[i + 1];
      if (!(v > u)) {
        continue;
      }
      const real_type km    = c.kappa((u + v) / 2);
      const real_type wm    = km / (1 - offset * km);
      const real_type sigma = wm < 0 ? -1 : 1;
      const bool growing    = dk * wm > 0;  // |w| increases with s
      auto point            = [&](real_type s) noexcept {
        const OffsetPoint p = offset_point(c, offset, sigma, s, qx, qy);
        consider(p.s, p.distance, true);
        return p;
      };
      auto piece = [&](const OffsetPoint &a, const OffsetPoint &b) noexcept {
        const real_type length  = std::abs((b.s - a.s) - offset * (c.theta(b.s) - c.theta(a.s)));
        const real_type ellipse = (a.distance + b.distance - length) / 2;
        const real_type outside = growing ? a.circle : b.circle;
        const real_type inside  = growing ? -b.circle : -a.circle;
        return Piece{ a, b, std::max({ real_type{ 0 }, ellipse, outside, inside }) };
      };

      std::size_t top = 0;
      stack[top++]    = piece(point(u), point(v));
      while (top > 0) {
        const Piece p = stack[--top];
        if (p.bound >= best_distance) {
          continue;
        }
        const real_type turn = c.theta(p.b.s) - c.theta(p.a.s);
        real_type s          = p.b.s;  // where the piece is halved
        if (std::abs(turn) > max_turn && top + 2 <= stack.size()) {
          s = p.a.s + length_to_angle(c.kappa(p.a.s), dk, turn / 2);
        }
        if (!(s > p.a.s && s < p.b.s)) {
          const Root r = newton_on_offset(c, offset, p.a.s, p.b.s, qx, qy);
          if (r.s > p.a.s && r.s < p.b.s) {  // the ends are already candidates
            const Vec2 x = c.eval(r.s, offset);
            consider(r.s, std::hypot(x.x - qx, x.y - qy), r.ok);
          }
          continue;
        }
        const OffsetPoint m = point(s);
        Piece first         = piece(p.a, m);
        Piece second        = piece(m, p.b);
        if (second.bound < first.bound) {
          std::swap(first, second);
        }
        stack[top++] = second;
        stack[top++] = first;
      }
    }
    // The cusp is a candidate at its exact abscissa (a break). A circle offset by its radius, up to the rounding of
    // offset kappa, is its center: every point is a cusp.
    best.cusp = best.s == s_cusp || (dk == 0 && std::abs(1 - offset * c.kappa_begin()) <= 4 * machine_epsilon);
    return best;
  }

}  // namespace clothoids::detail
