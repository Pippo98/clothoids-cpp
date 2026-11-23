#include "intersection.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>

#include "projection.hpp"

namespace clothoids::detail {

  namespace {

    // Largest angle variation of the pieces of nearly parallel curves, solved as graphs over each other.
    constexpr real_type max_turn = pi / 12;
    // Largest angle variation of a piece bounded by the box of its chord.
    constexpr real_type max_box_turn = pi / 2;

    real_type dot(Vec2 a, Vec2 b) noexcept {
      return a.x * b.x + a.y * b.y;
    }
    real_type cross(Vec2 a, Vec2 b) noexcept {
      return a.x * b.y - a.y * b.x;
    }
    Vec2 sub(Vec2 a, Vec2 b) noexcept {
      return { a.x - b.x, a.y - b.y };
    }
    real_type norm(Vec2 a) noexcept {
      return std::hypot(a.x, a.y);
    }
    real_type distance(Vec2 a, Vec2 b) noexcept {
      return norm(sub(a, b));
    }

    // The offset curve c.eval_ISO(s, o) of an arc.
    struct Arc {
      const ClothoidCurve &c;
      real_type o;

      [[nodiscard]] Vec2 point(real_type s) const noexcept {
        return c.eval_ISO(s, o);
      }
      [[nodiscard]] Vec2 derivative(real_type s) const noexcept {
        return c.eval_ISO_D(s, o);
      }
      [[nodiscard]] Vec2 second_derivative(real_type s) const noexcept {
        return c.eval_ISO_DD(s, o);
      }
      // 1 - o kappa(s): the derivative of the offset curve is speed(s) times the tangent of the arc
      [[nodiscard]] real_type speed(real_type s) const noexcept {
        return 1 - o * c.kappa(s);
      }
      [[nodiscard]] real_type length() const noexcept {
        return c.length();
      }
    };

    // A piece [a, b] of the part `part`, with its end points on the offset curve; sigma is the sign of the speed on
    // the part, so that the offset curve moves along sigma times the tangent of the arc. Trivially constructible: the
    // stack of the search is not initialized.
    struct Point {
      real_type x;
      real_type y;

      Point() noexcept = default;
      Point(Vec2 v) noexcept
          : x(v.x),
            y(v.y) {}                   // NOLINT(google-explicit-constructor)
      operator Vec2() const noexcept {  // NOLINT(google-explicit-constructor)
        return { x, y };
      }
    };

    struct Piece {
      real_type a;
      real_type b;
      Point pa;
      Point pb;
      std::int8_t sigma;
      std::uint8_t part;
    };

    Piece make_piece(const Arc &A, real_type a, real_type b, std::int8_t sigma, std::uint8_t part) noexcept {
      return { a, b, A.point(a), A.point(b), sigma, part };
    }

    real_type turn(const Arc &A, const Piece &p) noexcept {
      return A.c.theta(p.b) - A.c.theta(p.a);
    }

    // Length of the piece of the offset curve: the speed has one sign on the part.
    real_type offset_length(const Arc &A, const Piece &p) noexcept {
      return std::abs((p.b - p.a) - A.o * turn(A, p));
    }

    // [a, b) and the end of the arc, widened by margin: the pairs around a cut between two pieces find a point on
    // it with different roundings, so that more than one reports it, and normalize_intersections() keeps one.
    bool owned(const Arc &A, const Piece &p, real_type s, real_type margin) noexcept {
      return s >= p.a - margin && (s < p.b + margin || p.b >= A.length());
    }

    // -- Bounds -------------------------------------------------------------------------------------------------------

    // Oriented box: center, unit axis u (the other axis is its left normal) and half extents.
    struct Box {
      Vec2 c{};
      Vec2 u{ 1, 0 };
      real_type hu{ 0 };
      real_type hv{ 0 };
    };

    // A piece that turns by at most a right angle is convex and lies in the triangle of its chord and of its end
    // tangents, whose height is at most |chord| tan(turn / 2) / 2, on the side where the initial tangent points; its
    // directions are within a right angle of the chord, so that its projection on the chord is the chord. A piece that
    // turns more lies in the disk around the middle of its ends with diameter its length (the ellipse with foci at its
    // ends).
    Box bound(const Arc &A, const Piece &p, real_type slack) noexcept {
      const Vec2 mid{ (p.pa.x + p.pb.x) / 2, (p.pa.y + p.pb.y) / 2 };
      const real_type phi = std::abs(turn(A, p));
      if (phi > max_box_turn) {
        const real_type r = offset_length(A, p) / 2 + slack;
        return { mid, { 1, 0 }, r, r };
      }
      const Vec2 d       = sub(p.pb, p.pa);
      const real_type ch = norm(d);
      if (!(ch > slack)) {
        const real_type r = offset_length(A, p) / 2 + slack;
        return { mid, { 1, 0 }, r, r };
      }
      const Vec2 u         = { d.x / ch, d.y / ch };
      const Vec2 v         = { -u.y, u.x };
      const real_type h    = ch / 2 * std::tan(phi / 2);
      const real_type th   = A.c.theta(p.a);
      const Vec2 t0        = { p.sigma * std::cos(th), p.sigma * std::sin(th) };
      const real_type side = cross(u, t0) >= 0 ? 1 : -1;
      return { { mid.x + v.x * side * h / 2, mid.y + v.y * side * h / 2 }, u, ch / 2 + slack, h / 2 + slack };
    }

    // Separating axis test.
    bool overlap(const Box &A, const Box &B) noexcept {
      const Vec2 av{ -A.u.y, A.u.x };
      const Vec2 bv{ -B.u.y, B.u.x };
      const Vec2 d = sub(B.c, A.c);
      for (const Vec2 axis : { A.u, av, B.u, bv }) {
        const real_type ra = A.hu * std::abs(dot(axis, A.u)) + A.hv * std::abs(dot(axis, av));
        const real_type rb = B.hu * std::abs(dot(axis, B.u)) + B.hv * std::abs(dot(axis, bv));
        if (std::abs(dot(axis, d)) > ra + rb) {
          return false;
        }
      }
      return true;
    }

    // Two pieces whose tangent directions are never parallel cross at most once: two crossings X, Y would give both
    // pieces a tangent parallel to the chord XY (the angle is monotone on a piece).
    bool transversal(const Arc &A, const Piece &p, const Arc &B, const Piece &q) noexcept {
      const real_type a0 = A.c.theta(p.a);
      const real_type a1 = A.c.theta(p.b);
      const real_type b0 = B.c.theta(q.a);
      const real_type b1 = B.c.theta(q.b);
      const real_type d  = std::remainder((a0 + a1) / 2 - (b0 + b1) / 2, pi);
      return std::abs(d) > (std::abs(a1 - a0) + std::abs(b1 - b0)) / 2 + 1e-6;
    }

    // -- Local solvers ------------------------------------------------------------------------------------------------

    struct Solution {
      real_type s{ 0 };
      real_type t{ 0 };
      bool ok{ false };
    };

    // Newton method on P(s) = Q(t) from the middle of the pieces, kept inside them.
    Solution newton(const Arc &A, const Piece &p, const Arc &B, const Piece &q, real_type tol) noexcept {
      real_type s   = (p.a + p.b) / 2;
      real_type t   = (q.a + q.b) / 2;
      int clamped   = 0;
      real_type res = std::numeric_limits<real_type>::infinity();
      for (int it = 0; it < 30; ++it) {
        const Vec2 F = sub(A.point(s), B.point(t));
        res          = norm(F);
        if (res <= tol * 1e-4) {
          break;
        }
        const Vec2 dP       = A.derivative(s);
        const Vec2 dQ       = B.derivative(t);
        const real_type det = cross(dQ, dP);  // of [dP, -dQ]
        if (!(std::abs(det) > 0) || !std::isfinite(det)) {
          break;
        }
        // [dP, -dQ] (ds, dt) = -F
        const real_type ds = (F.x * dQ.y - F.y * dQ.x) / det;
        const real_type dt = (F.x * dP.y - F.y * dP.x) / det;
        const real_type s1 = std::clamp(s + ds, p.a, p.b);
        const real_type t1 = std::clamp(t + dt, q.a, q.b);
        if (s1 != s + ds || t1 != t + dt) {
          if (++clamped > 3) {
            break;
          }
        }
        const bool still = s1 == s && t1 == t;
        s                = s1;
        t                = t1;
        if (still) {
          break;
        }
      }
      res = distance(A.point(s), B.point(t));
      return { s, t, res <= tol };
    }

    // Abscissa in [a, b] of the point of a flat piece closest to X: Newton method on (P(s) - X) . P'(s) = 0 from the
    // projection of X on the chord.
    real_type project(const Arc &A, const Piece &p, Vec2 X) noexcept {
      const Vec2 d        = sub(p.pb, p.pa);
      const real_type dd  = dot(d, d);
      const real_type lam = dd > 0 ? std::clamp(dot(sub(X, p.pa), d) / dd, real_type{ 0 }, real_type{ 1 }) : 0;
      real_type s         = p.a + (p.b - p.a) * lam;
      for (int it = 0; it < 20; ++it) {
        const Vec2 e       = sub(A.point(s), X);
        const Vec2 d1      = A.derivative(s);
        const Vec2 d2      = A.second_derivative(s);
        const real_type g  = dot(e, d1);
        const real_type dg = dot(d1, d1) + dot(e, d2);
        if (!(dg > 0)) {
          break;
        }
        const real_type s1 = std::clamp(s - g / dg, p.a, p.b);
        const bool still   = std::abs(s1 - s) <= 4 * machine_epsilon * std::max(real_type{ 1 }, std::abs(s));
        s                  = s1;
        if (still) {
          break;
        }
      }
      // the ends are candidates too
      real_type best = distance(A.point(s), X);
      for (const real_type e : { p.a, p.b }) {
        const real_type de = distance(e == p.a ? p.pa : p.pb, X);
        if (de < best) {
          best = de;
          s    = e;
        }
      }
      return s;
    }

    // Lower bound of the distance of X from a piece that turns by at most a right angle: it is within the height of
    // its triangle (see bound()) from its chord.
    real_type distance_bound(const Arc &A, const Piece &p, Vec2 X) noexcept {
      const Vec2 d       = sub(p.pb, p.pa);
      const real_type dd = dot(d, d);
      const real_type u  = dd > 0 ? std::clamp(dot(sub(X, p.pa), d) / dd, real_type{ 0 }, real_type{ 1 }) : 0;
      const Vec2 c       = { p.pa.x + u * d.x, p.pa.y + u * d.y };
      const real_type h  = std::sqrt(dd) / 2 * std::tan(std::abs(turn(A, p)) / 2);
      return distance(X, c) - h;
    }

    // Signed curvature of the offset curve, for the direction of increasing s: kappa / |1 - o kappa|.
    real_type offset_curvature(const Arc &A, real_type s) noexcept {
      return A.c.kappa(s) / std::abs(A.speed(s));
    }

    // -- The search ---------------------------------------------------------------------------------------------------

    class Search {
     public:
      Search(const Arc &A,
             const ArcParts &PA,
             const Arc &B,
             const ArcParts &PB,
             const IntersectionTolerance &tol,
             IntersectionSink &sink) noexcept
          : m_A(A),
            m_B(B),
            m_PA(PA),
            m_PB(PB),
            m_tol(tol),
            m_sink(sink) {}

      // false when the sink stopped the search
      bool run() noexcept {
        for (std::size_t i = 0; i + 1 < m_PA.n; ++i) {
          for (std::size_t j = 0; j + 1 < m_PB.n; ++j) {
            const real_type a0 = m_PA.s[i];
            const real_type a1 = m_PA.s[i + 1];
            const real_type b0 = m_PB.s[j];
            const real_type b1 = m_PB.s[j + 1];
            if (!(a1 > a0) || !(b1 > b0)) {
              continue;
            }
            const std::int8_t sa = m_A.speed((a0 + a1) / 2) < 0 ? -1 : 1;
            const std::int8_t sb = m_B.speed((b0 + b1) / 2) < 0 ? -1 : 1;
            if (!pairs(Piece{ a0, a1, m_PA.point(i), m_PA.point(i + 1), sa, static_cast<std::uint8_t>(i) },
                       Piece{ b0, b1, m_PB.point(j), m_PB.point(j + 1), sb, static_cast<std::uint8_t>(j) })) {
              return false;
            }
          }
        }
        return flush();
      }

     private:
      struct Pair {
        Piece p, q;
      };

      const Arc &m_A;
      const Arc &m_B;
      const ArcParts &m_PA;
      const ArcParts &m_PB;
      const IntersectionTolerance &m_tol;
      IntersectionSink &m_sink;
      // Each step pops a pair and pushes at most two, the halves of one of its pieces: the stack holds at most one
      // pair per halving on the way down. When it is full, the pairs are solved as they are.
      std::array<Pair, 96> m_stack;
      std::size_t m_top{ 0 };
      ArcIntersection m_pending{};  // a shared stretch not reported yet, when overlap

      [[nodiscard]] real_type margin() const noexcept {
        return m_tol.abscissa / 4;
      }

      bool emit(real_type s, real_type t) noexcept {
        return m_sink.add({ s, t, s, t, false });
      }

      // The pieces of a shared stretch come in the order of the search, mostly one after the other: they are joined
      // here, and by normalize_intersections() when they are not.
      bool shared(const ArcIntersection &x) noexcept {
        if (m_pending.overlap && std::abs(x.s1 - m_pending.s1_end) <= m_tol.abscissa &&
            std::abs(x.s2 - m_pending.s2_end) <= m_tol.abscissa) {
          m_pending.s1_end = x.s1_end;
          m_pending.s2_end = x.s2_end;
          return true;
        }
        const bool go = flush();
        m_pending     = x;
        return go;
      }

      bool flush() noexcept {
        const bool go     = !m_pending.overlap || m_sink.add(m_pending);
        m_pending.overlap = false;
        return go;
      }

      // The halves of p at s.
      std::pair<Piece, Piece> split(const Arc &A, const Piece &p, real_type s) noexcept {
        const Vec2 m = A.point(s);
        return { Piece{ p.a, s, p.pa, m, p.sigma, p.part }, Piece{ s, p.b, m, p.pb, p.sigma, p.part } };
      }

      // Where to halve a piece: at half its angle variation when it turns too much, else at half its abscissae.
      static real_type cut(const Arc &A, const Piece &p, bool by_angle) noexcept {
        real_type s = (p.a + p.b) / 2;
        if (by_angle) {
          const real_type h = length_to_angle(A.c.kappa(p.a), A.c.dkappa(), turn(A, p) / 2);
          if (p.a + h > p.a && p.a + h < p.b) {
            s = p.a + h;
          }
        }
        return s;
      }

      // Pushes the two pairs made by halving p (first) or q; false when the stack is full.
      bool push_halves(const Pair &pr, bool first, bool by_angle) noexcept {
        if (m_top + 2 > m_stack.size()) {
          return false;
        }
        const Arc &A      = first ? m_A : m_B;
        const Piece &x    = first ? pr.p : pr.q;
        const real_type s = cut(A, x, by_angle);
        if (!(s > x.a && s < x.b)) {
          return false;
        }
        const auto [l, r] = split(A, x, s);
        m_stack[m_top++]  = first ? Pair{ r, pr.q } : Pair{ pr.p, r };
        m_stack[m_top++]  = first ? Pair{ l, pr.q } : Pair{ pr.p, l };
        return true;
      }

      bool pairs(const Piece &p0, const Piece &q0) noexcept {
        m_top            = 0;
        m_stack[m_top++] = { p0, q0 };
        while (m_top > 0) {
          const Pair pr  = m_stack[--m_top];
          const Piece &p = pr.p;
          const Piece &q = pr.q;
          if (!overlap(bound(m_A, p, m_tol.distance), bound(m_B, q, m_tol.distance))) {
            continue;
          }
          const real_type tp = std::abs(turn(m_A, p));
          const real_type tq = std::abs(turn(m_B, q));
          const real_type lp = offset_length(m_A, p);
          const real_type lq = offset_length(m_B, q);
          if (transversal(m_A, p, m_B, q)) {
            // a crossing of transversal pieces is found to the rounding; a larger gap, within the tolerance, is the
            // near miss of a tangent point, found by short_pair()
            const Solution x = newton(m_A, p, m_B, q, m_tol.distance / 100);
            if (x.ok) {
              if (owned(m_A, p, x.s, margin()) && owned(m_B, q, x.t, margin()) && !emit(x.s, x.t)) {
                return false;
              }
              continue;  // the only crossing of the pair
            }
            if (std::max(lp, lq) > m_tol.length) {
              push_halves(pr, lp >= lq, false);
            }
            continue;
          }
          if ((tp > max_turn || tq > max_turn) && push_halves(pr, tp >= tq, true)) {
            continue;
          }
          // nearly parallel pieces
          if (ArcIntersection x; coincident(p, q, x)) {
            if (!shared(x)) {
              return false;
            }
            continue;
          }
          if (std::max(lp, lq) > m_tol.length && push_halves(pr, lp >= lq, false)) {
            continue;
          }
          if (!short_pair(p, q)) {
            return false;
          }
        }
        return true;
      }

      // Two nearly parallel flat pieces share a stretch when two of their ends are on the other piece, and so is the
      // point halfway, with the same curvature: two offset curves of clothoids that coincide on a stretch coincide
      // wherever both are defined, so that the pair has no other intersection.
      bool coincident(const Piece &p, const Piece &q, ArcIntersection &out) noexcept {
        struct Common {
          real_type s, t;
        };
        // the ends that can be on the other piece: at least two, else no projection is needed
        const bool near[4] = { distance_bound(m_B, q, p.pa) <= m_tol.distance,
                               distance_bound(m_B, q, p.pb) <= m_tol.distance,
                               distance_bound(m_A, p, q.pa) <= m_tol.distance,
                               distance_bound(m_A, p, q.pb) <= m_tol.distance };
        if (near[0] + near[1] + near[2] + near[3] < 2) {
          return false;
        }
        std::array<Common, 4> c{};
        std::size_t n = 0;
        for (int k = 0; k < 2; ++k) {
          const Vec2 X = k == 0 ? p.pa : p.pb;
          if (near[k]) {
            if (const real_type t = project(m_B, q, X); distance(m_B.point(t), X) <= m_tol.distance) {
              c[n++] = { k == 0 ? p.a : p.b, t };
            }
          }
        }
        for (int k = 0; k < 2; ++k) {
          const Vec2 Y = k == 0 ? q.pa : q.pb;
          if (near[2 + k]) {
            if (const real_type s = project(m_A, p, Y); distance(m_A.point(s), Y) <= m_tol.distance) {
              c[n++] = { s, k == 0 ? q.a : q.b };
            }
          }
        }
        if (n < 2) {
          return false;
        }
        const auto [lo, hi] = std::minmax_element(c.begin(),
                                                  c.begin() + static_cast<std::ptrdiff_t>(n),
                                                  [](const Common &x, const Common &y) {
                                                    return x.s < y.s;
                                                  });
        if (distance(m_A.point(lo->s), m_A.point(hi->s)) <= m_tol.distance * 16) {
          return false;  // a single point
        }
        const real_type sm = (lo->s + hi->s) / 2;
        const Vec2 X       = m_A.point(sm);
        const real_type tm = project(m_B, q, X);
        if (distance(m_B.point(tm), X) > m_tol.distance) {
          return false;
        }
        const real_type same = dot(m_A.derivative(sm), m_B.derivative(tm)) >= 0 ? 1 : -1;
        const real_type w1   = offset_curvature(m_A, sm);
        const real_type w2   = same * offset_curvature(m_B, tm);
        if (!(std::abs(w1 - w2) <= m_tol.curvature + 1e-8 * std::max(std::abs(w1), std::abs(w2)))) {
          return false;
        }
        out = { lo->s, lo->t, hi->s, hi->t, true };
        return true;
      }

      // The piece and its neighbors on each side, as long as itself, within its part.
      static Piece widen(const Arc &A, const ArcParts &P, const Piece &p) noexcept {
        const real_type w = p.b - p.a;
        return make_piece(A, std::max(P.s[p.part], p.a - w), std::min(P.s[p.part + 1u], p.b + w), p.sigma, p.part);
      }

      // Short nearly parallel pieces: q is a graph over p. With t(s) the foot of P(s) on q, the signed distance g(s)
      // of P(s) from q changes sign at a crossing, and the sine h(s) of the angle between the curves at a tangent
      // point. g has at most two roots, around the root of h. The roots are searched on the pieces widened by their
      // neighbors, so that the pairs around an intersection find the same one, and reported by the pair they belong
      // to: a tangent point at the end of a piece is found once.
      bool short_pair(const Piece &p0, const Piece &q0) noexcept {
        const Piece p = widen(m_A, m_PA, p0);
        const Piece q = widen(m_B, m_PB, q0);
        // the abscissae of p whose foot is inside q
        const real_type sc = project(m_A, p, q.pa);
        const real_type sd = project(m_A, p, q.pb);
        const real_type lo = std::min(sc, sd);
        const real_type hi = std::max(sc, sd);
        struct Value {
          real_type s, t, g, h;
        };
        auto value = [&](real_type s) noexcept {
          const Vec2 X      = m_A.point(s);
          const real_type t = project(m_B, q, X);
          const Vec2 Y      = m_B.point(t);
          // unit tangent of q at t, along increasing t (sigma times the tangent of the arc)
          const real_type th = m_B.c.theta(t);
          const Vec2 u       = { q.sigma * std::cos(th), q.sigma * std::sin(th) };
          const real_type tp = m_A.c.theta(s);
          const Vec2 v       = { p.sigma * std::cos(tp), p.sigma * std::sin(tp) };
          return Value{ s, t, cross(u, sub(X, Y)), cross(u, v) };
        };
        auto report = [&](const Value &v) noexcept {
          if (std::abs(v.g) <= m_tol.distance && owned(m_A, p0, v.s, margin()) && owned(m_B, q0, v.t, margin())) {
            return emit(v.s, v.t);
          }
          return true;
        };
        // root of the component k (0: g, 1: h) of value() between two values of opposite sign
        auto root = [&](Value a, Value b, int k) noexcept {
          auto f = [k](const Value &v) noexcept {
            return k == 0 ? v.g : v.h;
          };
          for (int it = 0; it < 100 && b.s - a.s > 0; ++it) {
            const real_type m = (a.s + b.s) / 2;
            if (!(m > a.s && m < b.s)) {
              break;
            }
            const Value vm = value(m);
            if (f(vm) == 0) {
              return vm;
            }
            ((f(vm) < 0) == (f(a) < 0) ? a : b) = vm;
          }
          return std::abs(f(a)) <= std::abs(f(b)) ? a : b;
        };
        const Value a = value(lo);
        if (!(hi > lo)) {
          return report(a);
        }
        const Value b = value(hi);
        auto crossing = [&](const Value &x, const Value &y) noexcept {
          return (x.g < 0) != (y.g < 0) || x.g == 0 || y.g == 0;
        };
        // The root of h first: at a tangent point g has a double root, and its sign is rounding noise.
        if ((a.h < 0) != (b.h < 0)) {
          const Value m = root(a, b, 1);
          if (std::abs(m.g) <= m_tol.distance) {
            return report(m);  // a tangent point
          }
          return (!crossing(a, m) || report(root(a, m, 0))) && (!crossing(m, b) || report(root(m, b, 0)));
        }
        if (crossing(a, b)) {
          return report(root(a, b, 0));
        }
        // the distance is monotone: an intersection only at an end of the curves
        for (const Value &v : { a, b }) {
          const bool end_a = v.s <= 0 || v.s >= m_A.length();
          const bool end_b = v.t <= 0 || v.t >= m_B.length();
          if ((end_a || end_b) && !report(v)) {
            return false;
          }
        }
        return true;
      }
    };

  }  // namespace

  IntersectionTolerance intersection_tolerance(real_type scale) noexcept {
    const real_type s = std::max(real_type{ 1 }, scale);
    return { 1e-10 * s, 1e-5 * s, 1e-8 / s, 1e-8 * s };
  }

  real_type intersection_scale(const ClothoidCurve &c, real_type offset) noexcept {
    // the arc is within its length of its start
    return std::max(std::abs(c.x_begin()), std::abs(c.y_begin())) + c.length() + std::abs(offset);
  }

  ArcParts arc_parts(const ClothoidCurve &c, real_type offset) noexcept {
    const real_type L  = c.length();
    const real_type dk = c.dkappa();
    ArcParts p;
    p.n        = 0;
    p.s[p.n++] = 0;
    if (dk != 0) {
      std::array<real_type, 2> cut{ -c.kappa_begin() / dk, -1 };
      if (offset != 0) {
        cut[1] = (1 / offset - c.kappa_begin()) / dk;
      }
      std::sort(cut.begin(), cut.end());
      for (const real_type s : cut) {
        if (s > p.s[p.n - 1] && s < L) {
          p.s[p.n++] = s;
        }
      }
    }
    p.s[p.n++] = L;
    for (std::size_t i = 0; i < p.n; ++i) {
      const Vec2 q = c.eval_ISO(p.s[i], offset);
      p.x[i]       = q.x;
      p.y[i]       = q.y;
    }
    return p;
  }

  bool intersect_arcs(const ClothoidCurve &c1,
                      real_type o1,
                      const ClothoidCurve &c2,
                      real_type o2,
                      const IntersectionTolerance &tol,
                      IntersectionSink &sink) noexcept {
    return intersect_arcs(c1, o1, arc_parts(c1, o1), c2, o2, arc_parts(c2, o2), tol, sink);
  }

  bool intersect_arcs(const ClothoidCurve &c1,
                      real_type o1,
                      const ArcParts &parts1,
                      const ClothoidCurve &c2,
                      real_type o2,
                      const ArcParts &parts2,
                      const IntersectionTolerance &tol,
                      IntersectionSink &sink) noexcept {
    const Arc A{ c1, o1 };
    const Arc B{ c2, o2 };
    // A point (an arc of length 0, or a circle offset by its radius) is on the other curve or not.
    auto is_point = [](const Arc &X) noexcept {
      return !(X.length() > 0) || (X.c.dkappa() == 0 && std::abs(1 - X.o * X.c.kappa_begin()) <= 4 * machine_epsilon);
    };
    const bool pa = is_point(A);
    const bool pb = is_point(B);
    if (pa || pb) {
      if (pa && pb) {
        return distance(A.point(0), B.point(0)) > tol.distance || sink.add({ 0, 0, 0, 0, false });
      }
      const Arc &P      = pa ? A : B;
      const Arc &C      = pa ? B : A;
      const Vec2 X      = P.point(0);
      const real_type s = C.o == 0 ? project_on_arc(C.c, X.x, X.y).s : project_on_offset_arc(C.c, X.x, X.y, C.o).s;
      if (distance(C.point(s), X) > tol.distance) {
        return true;
      }
      return pa ? sink.add({ 0, s, 0, s, false }) : sink.add({ s, 0, s, 0, false });
    }
    Search search(A, parts1, B, parts2, tol, sink);
    return search.run();
  }

  IntersectionResult IntersectionCollector::finish(real_type abscissa_tolerance) noexcept {
    m_written = normalize_intersections(m_out.first(m_stored), abscissa_tolerance);
    // When some did not fit, the number found before joining the pieces of the shared stretches and removing the
    // duplicates: enough places for a second call.
    if (m_count > m_stored) {
      return { Status::capacity_exceeded, m_count };
    }
    return { Status::ok, m_written };
  }

  std::size_t normalize_intersections(std::span<Intersection> x, real_type tol) noexcept {
    std::sort(x.begin(), x.end(), [](const Intersection &a, const Intersection &b) {
      return a.s1 < b.s1 || (a.s1 == b.s1 && a.s2 < b.s2);
    });
    // join the shared stretches: a stretch that starts where the last one kept ends continues it
    std::size_t n            = 0;
    std::size_t last_overlap = x.size();
    for (std::size_t i = 0; i < x.size(); ++i) {
      const Intersection &e = x[i];
      if (e.overlap && last_overlap < n) {
        Intersection &r = x[last_overlap];
        if (std::abs(e.s1 - r.s1_end) <= tol && std::abs(e.s2 - r.s2_end) <= tol) {
          r.s1_end = std::max(r.s1_end, e.s1_end);
          r.s2_end = e.s2_end;
          continue;
        }
      }
      if (e.overlap) {
        last_overlap = n;
      }
      x[n++] = e;
    }
    // drop the points found twice and those on a shared stretch; the stretches are all kept, so that each one is in
    // x[0, m) or in x[i, n) while x is compacted (x[m, i) holds stale copies, harmless here)
    auto on_stretch = [&](const Intersection &p, std::size_t count) noexcept {
      for (std::size_t k = 0; k < count; ++k) {
        const Intersection &r = x[k];
        if (r.overlap && p.s1 >= r.s1 - tol && p.s1 <= r.s1_end + tol && p.s2 >= std::min(r.s2, r.s2_end) - tol &&
            p.s2 <= std::max(r.s2, r.s2_end) + tol) {
          return true;
        }
      }
      return false;
    };
    std::size_t m = 0;
    for (std::size_t i = 0; i < n; ++i) {
      const Intersection e = x[i];
      if (!e.overlap) {
        bool twice = false;
        for (std::size_t k = m; k-- > 0 && e.s1 - x[k].s1 <= tol;) {
          if (!x[k].overlap && std::abs(e.s2 - x[k].s2) <= tol) {
            twice = true;
            break;
          }
        }
        if (twice || on_stretch(e, n)) {
          continue;
        }
      }
      x[m++] = e;
    }
    return m;
  }

}  // namespace clothoids::detail
