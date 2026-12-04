#include "clothoids/reeds_shepp.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <initializer_list>
#include <iterator>
#include <limits>
#include <numbers>
#include <utility>

// Reeds-Shepp paths. The candidates are the formulas of section 8 of Reeds and Shepp (as written in OMPL's
// ReedsSheppStateSpace): eight base words for a path from the origin with heading 0 to (x, y, phi), in units of the
// turning radius, and the symmetries that map the other kinds of paths onto them. The accelerated method selects one
// candidate with the partition of Ibrahim, Decré and Swevers (IEEE Transactions on Robotics, 2025).

namespace clothoids {

  namespace {

    // Segment signs within this tolerance count as zero, as in OMPL (the closed forms round to small negatives).
    constexpr real_type ZERO = 1e-10;

    // Angle in [-pi, pi], as mod2pi of OMPL.
    real_type mod2pi(real_type a) noexcept {
      a = std::fmod(a, two_pi);
      if (a < -pi) {
        a += two_pi;
      } else if (a > pi) {
        a -= two_pi;
      }
      return a;
    }

    // Angle in [-pi, pi) and in [0, 2 pi), as wrapToPi and wrapTo2Pi of Ibrahim et al.
    real_type wrap_to_pi(real_type a) noexcept {
      a = std::fmod(a + pi, two_pi);
      if (a < 0) {
        a += two_pi;
      }
      return a - pi;
    }

    real_type wrap_to_2pi(real_type a) noexcept {
      a = std::fmod(a + two_pi, two_pi);
      if (a < 0) {
        a += two_pi;
      }
      return a;
    }

    // -- Base words ---------------------------------------------------------------------------------------------------

    // The eight base words, positive or negative segments as their names say (p forward, m backward, u of length u).
    enum Base : std::uint8_t {
      LpSpLp,
      LpSpRp,
      LpRmL,
      LpRupLumRm,
      LpRumLumRp,
      LpRmSmLm,
      LpRmSmRm,
      LpRmSLmRp,
    };

    void tau_omega(real_type u,
                   real_type v,
                   real_type xi,
                   real_type eta,
                   real_type phi,
                   real_type &tau,
                   real_type &omega) noexcept {
      const real_type delta = mod2pi(u - v);
      const real_type A     = std::sin(u) - std::sin(delta);
      const real_type B     = std::cos(u) - std::cos(delta) - 1;
      const real_type t1    = std::atan2(eta * A - xi * B, xi * A + eta * B);
      const real_type t2    = 2 * (std::cos(delta) - std::cos(v) - std::cos(u)) + 3;
      tau                   = t2 < 0 ? mod2pi(t1 + pi) : mod2pi(t1);
      omega                 = mod2pi(tau - u + v - phi);
    }

    // A query in units of the turning radius, with the sine and cosine of phi.
    struct Query {
      real_type x, y, phi, s, c;
    };

    real_type norm(real_type a, real_type b) noexcept {
      return std::sqrt(a * a + b * b);  // well scaled: no need of the care of hypot
    }

    // The lengths t, u, v of a base word to q, when it exists with the signs of its name: formulas 8.1 .. 8.11 of Reeds
    // and Shepp. With free_t the first length can have either sign (P14 of the accelerated method, see path_types).
    bool base_word(Base b, const Query &q, real_type &t, real_type &u, real_type &v, bool free_t) noexcept {
      const real_type x = q.x, y = q.y, phi = q.phi, s = q.s, c = q.c;
      switch (b) {
        case LpSpLp: {  // 8.1
          const real_type xi  = x - s;
          const real_type eta = y - 1 + c;
          u                   = norm(xi, eta);
          t                   = std::atan2(eta, xi);
          v                   = mod2pi(phi - t);
          return t >= -ZERO && v >= -ZERO;
        }
        case LpSpRp: {  // 8.2
          const real_type xi  = x + s;
          const real_type eta = y - 1 - c;
          const real_type u1  = xi * xi + eta * eta;
          if (u1 < 4) {
            return false;
          }
          u = std::sqrt(u1 - 4);
          t = mod2pi(std::atan2(eta, xi) + std::atan2(real_type{ 2 }, u));
          v = mod2pi(t - phi);
          return t >= -ZERO && v >= -ZERO;
        }
        case LpRmL: {  // 8.3, 8.4
          const real_type xi  = x - s;
          const real_type eta = y - 1 + c;
          const real_type u1  = norm(xi, eta);
          if (u1 > 4) {
            return false;
          }
          u = -2 * std::asin(u1 / 4);
          t = mod2pi(std::atan2(eta, xi) + u / 2 + pi);
          v = mod2pi(phi - t + u);
          // with free_t the first arc can go either way, unless the middle one vanishes: then the direction of (xi,
          // eta) is rounding and t can be off by pi
          return u <= ZERO && (t >= -ZERO || (free_t && u < -1e-9));
        }
        case LpRupLumRm: {  // 8.7
          const real_type xi  = x + s;
          const real_type eta = y - 1 - c;
          const real_type rho = (2 + norm(xi, eta)) / 4;
          if (rho > 1) {
            return false;
          }
          u = std::acos(rho);
          tau_omega(u, -u, xi, eta, phi, t, v);
          return t >= -ZERO && v <= ZERO;
        }
        case LpRumLumRp: {  // 8.8
          const real_type xi  = x + s;
          const real_type eta = y - 1 - c;
          const real_type rho = (20 - xi * xi - eta * eta) / 16;
          if (!(rho >= 0 && rho <= 1)) {
            return false;
          }
          u = -std::acos(rho);
          if (u < -half_pi) {
            return false;
          }
          tau_omega(u, u, xi, eta, phi, t, v);
          return t >= -ZERO && v >= -ZERO;
        }
        case LpRmSmLm: {  // 8.9
          const real_type xi  = x - s;
          const real_type eta = y - 1 + c;
          const real_type rho = norm(xi, eta);
          if (rho < 2) {
            return false;
          }
          const real_type r = std::sqrt(rho * rho - 4);
          u                 = 2 - r;
          t                 = mod2pi(std::atan2(eta, xi) + std::atan2(r, real_type{ -2 }));
          v                 = mod2pi(phi - half_pi - t);
          return t >= -ZERO && u <= ZERO && v <= ZERO;
        }
        case LpRmSmRm: {  // 8.10
          const real_type xi  = x + s;
          const real_type eta = y - 1 - c;
          const real_type rho = norm(eta, xi);
          if (rho < 2) {
            return false;
          }
          t = std::atan2(xi, -eta);
          u = 2 - rho;
          v = mod2pi(t + half_pi - phi);
          return t >= -ZERO && u <= ZERO && v <= ZERO;
        }
        case LpRmSLmRp: {  // 8.11
          const real_type xi  = x + s;
          const real_type eta = y - 1 - c;
          const real_type rho = norm(xi, eta);
          if (rho < 2) {
            return false;
          }
          u = 4 - std::sqrt(rho * rho - 4);
          if (u > ZERO) {
            return false;
          }
          t = mod2pi(std::atan2((4 - u) * xi - 2 * eta, -2 * xi + (u - 4) * eta));
          v = mod2pi(t - phi);
          return t >= -ZERO && v >= -ZERO;
        }
      }
      return false;
    }

    // -- Candidates: a base word and a symmetry -----------------------------------------------------------------------

    // Symmetries of the problem (Reeds and Shepp, section 8), as bits: timeflip (x, y, phi) -> (-x, y, -phi) reverses
    // the direction of every segment; reflect (x, y, phi) -> (x, -y, -phi) swaps left and right; backwards maps the
    // problem onto its reverse, the segments in the opposite order. They commute.
    constexpr std::uint8_t TIMEFLIP  = 1;
    constexpr std::uint8_t REFLECT   = 2;
    constexpr std::uint8_t BACKWARDS = 4;

    struct Candidate {
      Base base;
      std::uint8_t symmetry;
    };

    // The 44 candidates, in the order of OMPL: CSC, CCC, CCCC, CCSC, CCSCC.
    constexpr Candidate candidates[] = {
      { LpSpLp, 0 },
      { LpSpLp, TIMEFLIP },
      { LpSpLp, REFLECT },
      { LpSpLp, TIMEFLIP | REFLECT },
      { LpSpRp, 0 },
      { LpSpRp, TIMEFLIP },
      { LpSpRp, REFLECT },
      { LpSpRp, TIMEFLIP | REFLECT },
      { LpRmL, 0 },
      { LpRmL, TIMEFLIP },
      { LpRmL, REFLECT },
      { LpRmL, TIMEFLIP | REFLECT },
      { LpRmL, BACKWARDS },
      { LpRmL, BACKWARDS | TIMEFLIP },
      { LpRmL, BACKWARDS | REFLECT },
      { LpRmL, BACKWARDS | TIMEFLIP | REFLECT },
      { LpRupLumRm, 0 },
      { LpRupLumRm, TIMEFLIP },
      { LpRupLumRm, REFLECT },
      { LpRupLumRm, TIMEFLIP | REFLECT },
      { LpRumLumRp, 0 },
      { LpRumLumRp, TIMEFLIP },
      { LpRumLumRp, REFLECT },
      { LpRumLumRp, TIMEFLIP | REFLECT },
      { LpRmSmLm, 0 },
      { LpRmSmLm, TIMEFLIP },
      { LpRmSmLm, REFLECT },
      { LpRmSmLm, TIMEFLIP | REFLECT },
      { LpRmSmRm, 0 },
      { LpRmSmRm, TIMEFLIP },
      { LpRmSmRm, REFLECT },
      { LpRmSmRm, TIMEFLIP | REFLECT },
      { LpRmSmLm, BACKWARDS },
      { LpRmSmLm, BACKWARDS | TIMEFLIP },
      { LpRmSmLm, BACKWARDS | REFLECT },
      { LpRmSmLm, BACKWARDS | TIMEFLIP | REFLECT },
      { LpRmSmRm, BACKWARDS },
      { LpRmSmRm, BACKWARDS | TIMEFLIP },
      { LpRmSmRm, BACKWARDS | REFLECT },
      { LpRmSmRm, BACKWARDS | TIMEFLIP | REFLECT },
      { LpRmSLmRp, 0 },
      { LpRmSLmRp, TIMEFLIP },
      { LpRmSLmRp, REFLECT },
      { LpRmSLmRp, TIMEFLIP | REFLECT },
    };

    // A path in units of the turning radius: the kind and the signed length of each segment (negative backward).
    struct Word {
      char kind[5]{};
      real_type len[5]{};
      int n{ 0 };
      real_type length{ std::numeric_limits<real_type>::infinity() };
    };

    // The base word of a candidate on its transformed query; false when it does not exist.
    bool evaluate(Candidate c, Query q, real_type &t, real_type &u, real_type &v, bool free_t = false) noexcept {
      if (c.symmetry & BACKWARDS) {
        const real_type xb = q.x * q.c + q.y * q.s;
        q.y                = q.x * q.s - q.y * q.c;
        q.x                = xb;
      }
      if (c.symmetry & TIMEFLIP) {
        q.x   = -q.x;
        q.phi = -q.phi;
        q.s   = -q.s;
      }
      if (c.symmetry & REFLECT) {
        q.y   = -q.y;
        q.phi = -q.phi;
        q.s   = -q.s;
      }
      return base_word(c.base, q, t, u, v, free_t);
    }

    // Total length of a base word: the free lengths and the arcs of pi / 2 of its pattern.
    real_type total_length(Base b, real_type t, real_type u, real_type v) noexcept {
      real_type L = std::abs(t) + std::abs(u) + std::abs(v);
      if (b == LpRupLumRm || b == LpRumLumRp) {
        L += std::abs(u);  // the two middle arcs have the same length
      } else if (b == LpRmSmLm || b == LpRmSmRm) {
        L += half_pi;
      } else if (b == LpRmSLmRp) {
        L += pi;
      }
      return L;
    }

    // The word of a candidate from the lengths of its base word.
    Word make_word(Candidate c, real_type t, real_type u, real_type v) noexcept {
      Word w;
      auto set = [&](std::initializer_list<char> kinds, std::initializer_list<real_type> lens) noexcept {
        int i = 0;
        for (const char k : kinds) {
          w.kind[i++] = k;
        }
        w.n = i;
        i   = 0;
        for (const real_type l : lens) {
          w.len[i++] = l;
        }
      };
      switch (c.base) {
        case LpSpLp:
          set({ 'L', 'S', 'L' }, { t, u, v });
          break;
        case LpSpRp:
          set({ 'L', 'S', 'R' }, { t, u, v });
          break;
        case LpRmL:
          set({ 'L', 'R', 'L' }, { t, u, v });
          break;
        case LpRupLumRm:
          set({ 'L', 'R', 'L', 'R' }, { t, u, -u, v });
          break;
        case LpRumLumRp:
          set({ 'L', 'R', 'L', 'R' }, { t, u, u, v });
          break;
        case LpRmSmLm:
          set({ 'L', 'R', 'S', 'L' }, { t, -half_pi, u, v });
          break;
        case LpRmSmRm:
          set({ 'L', 'R', 'S', 'R' }, { t, -half_pi, u, v });
          break;
        case LpRmSLmRp:
          set({ 'L', 'R', 'S', 'L', 'R' }, { t, -half_pi, u, -half_pi, v });
          break;
      }
      if (c.symmetry & TIMEFLIP) {
        for (int i = 0; i < w.n; ++i) {
          w.len[i] = -w.len[i];
        }
      }
      if (c.symmetry & REFLECT) {
        for (int i = 0; i < w.n; ++i) {
          w.kind[i] = w.kind[i] == 'L' ? 'R' : w.kind[i] == 'R' ? 'L' : 'S';
        }
      }
      if (c.symmetry & BACKWARDS) {
        for (int i = 0, j = w.n - 1; i < j; ++i, --j) {
          std::swap(w.kind[i], w.kind[j]);
          std::swap(w.len[i], w.len[j]);
        }
      }
      w.length = total_length(c.base, t, u, v);
      return w;
    }

    // -- Exhaustive search --------------------------------------------------------------------------------------------

    // The shortest candidate; the first one of the order of OMPL among those of the same length. The loop over the
    // candidates is unrolled: each evaluation is then specialized for its base word and symmetry.
    template <std::size_t... I>
    Word exhaustive_unrolled(const Query &q, std::index_sequence<I...>) noexcept {
      int best         = -1;
      real_type L_best = std::numeric_limits<real_type>::infinity();
      real_type tb = 0, ub = 0, vb = 0;
      auto try_one = [&]<std::size_t K>() noexcept {
        real_type t = 0, u = 0, v = 0;
        if (evaluate(candidates[K], q, t, u, v)) {
          const real_type L = total_length(candidates[K].base, t, u, v);
          if (L < L_best) {
            L_best = L;
            best   = static_cast<int>(K);
            tb     = t;
            ub     = u;
            vb     = v;
          }
        }
      };
      (try_one.template operator()<I>(), ...);
      return best < 0 ? Word{} : make_word(candidates[best], tb, ub, vb);
    }

    Word exhaustive(const Query &q) noexcept {
      return exhaustive_unrolled(q, std::make_index_sequence<std::size(candidates)>{});
    }

    // -- Accelerated: the partition of Ibrahim, Decré and Swevers
    // ------------------------------------------------------

    // The 20 kinds of paths P1 .. P20 of the paper as candidates on the query mirrored into the first quadrant.
    constexpr Candidate path_types[21] = {
      { LpSpLp, 0 },                                 // unused
      { LpSpRp, 0 },                                 // P1  l+ s+ r+
      { LpSpLp, 0 },                                 // P2  l+ s+ l+
      { LpRmSmRm, BACKWARDS | TIMEFLIP | REFLECT },  // P3  l+ s+ l+ r-
      { LpRmSmLm, BACKWARDS | TIMEFLIP },            // P4  l+ s+ r+ l-
      { LpRmSmLm, REFLECT },                         // P5  r+ l- s- r-
      { LpRmSmRm, REFLECT },                         // P6  r+ l- s- l-
      { LpSpRp, REFLECT },                           // P7  r+ s+ l+
      { LpRmSmLm, BACKWARDS | TIMEFLIP | REFLECT },  // P8  r+ s+ l+ r-
      { LpRmSLmRp, TIMEFLIP | REFLECT },             // P9  r- l+ s+ r+ l-
      { LpRmSmLm, TIMEFLIP | REFLECT },              // P10 r- l+ s+ r+
      { LpRmSmRm, TIMEFLIP | REFLECT },              // P11 r- l+ s+ l+
      { LpRmSLmRp, REFLECT },                        // P12 r+ l- s- r- l+
      { LpRumLumRp, TIMEFLIP | REFLECT },            // P13 r- l+ r+ l-
      { LpRmL, TIMEFLIP | REFLECT },                 // P14 r- l+ r+- (r+ l+ r+- too, see shortest())
      { LpRmL, 0 },                                  // P15 l+ r- l+
      { LpRmL, BACKWARDS | TIMEFLIP },               // P16 l+ r+ l-
      { LpRumLumRp, REFLECT },                       // P17 r+ l- r- l+
      { LpRmL, REFLECT },                            // P18 r+ l- r+- (l- r+ l- in the text of the paper)
      { LpRupLumRm, TIMEFLIP },                      // P19 l- r- l+ r+
      { LpRupLumRm, 0 },                             // P20 l+ r+ l- r-
    };

    // Kind of the shortest path of a query in the first quadrant (x, y >= 0), its heading th in [-pi, pi): Algorithms
    // 3, 5 and 6 of the paper with r = 1, the start at the origin with heading 0, as the reference implementation of
    // the authors resolves the pseudocode. The quantities are computed in the branches that need them.
    int partition(real_type x, real_type y, real_type th, real_type s, real_type c) noexcept {
      const real_type c0Rx = 0, c0Ry = -1;         // centers of the turning circles at the start
      const real_type c0Lx = 0, c0Ly = 1;
      const real_type cfRx = x + s, cfRy = y - c;  // and at the end
      const real_type cfLx = x - s, cfLy = y + c;
      const real_type LL = norm(c0Lx - cfLx, c0Ly - cfLy);
      const real_type LR = norm(c0Lx - cfRx, c0Ly - cfRy);
      const real_type RL = norm(c0Rx - cfLx, c0Ry - cfLy);
      const real_type RR = norm(c0Rx - cfRx, c0Ry - cfRy);
      const real_type K  = 2 * std::numbers::sqrt2_v<real_type>;
      // signed distance along the final heading from the final point to the projection of the start's right center
      auto t2 = [&]() noexcept {
        return (c0Rx - x) * c + (c0Ry - y) * s;
      };
      auto beta0 = [&]() noexcept {
        return std::atan2(y, x);
      };

      const bool set_B = (RR <= K && LL <= K && LR <= 2) || (RR <= K && LL <= K && RL <= 2) ||
                         (LR <= 2 && LL <= K && RL <= 2);              // Algorithm 3, Proposition 1
      if (!set_B) {                                                    // Algorithm 5
        if (th >= 0) {
          if (cfLy <= c0Ly && cfRy <= c0Ly) {                          // Lemma 3
            const real_type d  = t2();
            const real_type d1 = norm(d * c + x - c0Rx, d * s + y - c0Ry);
            return d <= -2 || d1 <= 1 ? 7 : 8;                         // Proposition 6
          }
          const real_type LfL0 = std::atan2(cfLy - c0Ly, cfLx - c0Lx);
          if (th < std::abs(LfL0)) {                                   // Proposition 4
            if (th > std::atan2(cfLy - c0Ry, cfLx - c0Rx)) {           // Proposition 9
              return 11;
            }
            if (cfRx >= 2 || cfRy <= c0Ly) {                           // Proposition 10
              return 1;
            }
            return std::abs(t2()) <= 2 ? 9 : 10;                       // Proposition 12
          }
          if (cfLx < 0) {                                              // Proposition 11
            return 11;
          }
          return th > LfL0 + half_pi ? 3 : 2;                          // Proposition 3
        }
        if (th < 2 * beta0() - pi) {                                   // Proposition 7
          if (th < std::atan2(c0Ry - cfLy, c0Rx - cfLx)) {             // Proposition 8
            return 6;
          }
          return std::abs(t2()) <= 2 ? 12 : 5;                         // Proposition 13
        }
        const real_type t1 = (c0Lx - x) * c + (c0Ly - y) * s;
        if (t1 <= -2 || std::atan2(cfRy - c0Ly, cfRx - c0Lx) <= th) {  // Proposition 5
          return 1;
        }
        return cfLx >= 2 ? 4 : 9;                                      // Proposition 14
      }

      // Algorithm 6
      if (RL >= std::sqrt(real_type{ 20 })) {   // Proposition 15
        return th > 2 * beta0() - pi ? 9 : 12;  // Proposition 16
      }
      const real_type alpha = RL >= 2 ? std::acos((3 + RL * RL / 4) / (2 * RL)) : 0;
      // lengths of P13 and P17 from the geometry of their four arcs (Fig. 17), and of P19 and P20 (Fig. 21)
      auto c13_beta13 = [&](real_type &beta13, real_type &U13) noexcept {
        const real_type c13sq = (RL * RL + 4) / 2 - 4;
        beta13                = std::acos((4 + RL * RL - c13sq) / (4 * RL));
        U13                   = std::acos((8 - c13sq) / 8);
      };
      auto U19 = [&]() noexcept {
        return std::acos((LR / 2 + 1) / 2);  // also U20 and gamma
      };
      auto L0Rf = [&]() noexcept {
        return std::atan2(c0Ly - cfRy, c0Lx - cfRx);
      };
      if (th >= 0) {
        if (th < half_pi) {
          const real_type R0Lf = std::atan2(c0Ry - cfLy, c0Rx - cfLx);
          if (alpha >= th - half_pi - R0Lf) {  // Proposition 17
            real_type beta13 = 0, U13 = 0;
            c13_beta13(beta13, U13);
            const real_type T13 = R0Lf + half_pi + beta13;
            const real_type u19 = U19();
            const real_type V19 = wrap_to_2pi(u19 - (th + half_pi - L0Rf()));
            return T13 <= V19 || T13 + U13 <= 2 * u19 ? 13 : 19;  // Proposition 26
          }
          if (RL <= 2) {
            return 14;
          }
          const real_type beta3 = std::atan2(cfRy - c0Ly, cfRx - c0Lx) + half_pi;
          return beta3 >= U19() ? 14 : 19;    // Proposition 22
        }
        return LR <= 2 && RL <= 2 ? 15 : 14;  // Proposition 20
      }
      const real_type LfR0  = std::atan2(cfLy - c0Ry, cfLx - c0Rx);
      const real_type beta1 = half_pi - LfR0;
      if (th >= 2 * LfR0 - pi) {  // Proposition 19
        const real_type u20 = U19();
        if (alpha > beta1) {      // Proposition 18
          real_type beta13 = 0, U13 = 0;
          c13_beta13(beta13, U13);
          const real_type T13 = LfR0 - half_pi + beta13;
          const real_type T20 = wrap_to_2pi(u20 - (half_pi - L0Rf()));
          return T13 - th <= T20 || T13 + U13 <= th + 2 * u20 ? 13 : 20;  // Proposition 27
        }
        const real_type O = 4 * std::sin(u20 / 2);
        return O <= LL || O <= RR ? 16 : 20;                              // Proposition 23
      }
      const real_type u20 = U19();
      if (alpha >= -th - beta1) {                                         // Proposition 21
        real_type beta17 = 0, U17 = 0;
        c13_beta13(beta17, U17);
        const real_type T17 = half_pi - LfR0 + beta17;
        const real_type T20 = wrap_to_2pi(u20 - (half_pi - L0Rf()));
        return T17 <= T20 || T17 + U17 <= 2 * u20 ? 17 : 20;    // Proposition 25
      }
      return 4 * std::sin(u20 / 2) <= RR || RL <= 2 ? 18 : 20;  // Proposition 24
    }

    // The shortest word to q.
    Word shortest(const Query &q, ReedsSheppMethod method) noexcept {
      if (method == ReedsSheppMethod::exhaustive) {
        return exhaustive(q);
      }
      // mirror into the first quadrant (Algorithm 1): the mirrors are the symmetries timeflip, reflect and both
      std::uint8_t mirror = 0;
      if (q.x <= 0 && q.y >= 0) {
        mirror = TIMEFLIP;
      } else if (q.x <= 0 && q.y <= 0) {
        mirror = TIMEFLIP | REFLECT;
      } else if (q.x >= 0 && q.y <= 0) {
        mirror = REFLECT;
      }
      const real_type xm = (mirror & TIMEFLIP) ? -q.x : q.x;
      const real_type ym = (mirror & REFLECT) ? -q.y : q.y;
      const bool flip    = mirror == TIMEFLIP || mirror == REFLECT;  // the heading changes sign
      const int P        = partition(xm, ym, wrap_to_pi(flip ? -q.phi : q.phi), flip ? -q.s : q.s, q.c);
      // the candidate of the mirrored query applied to the query: the symmetries compose
      const Candidate c{ path_types[P].base, static_cast<std::uint8_t>(path_types[P].symmetry ^ mirror) };
      // P14 also covers paths whose first arc goes the other way (CC|C), as the reference implementation of the
      // authors, which does not check the signs of the lengths: there the first length is negative
      real_type t = 0, u = 0, v = 0;
      if (evaluate(c, q, t, u, v, P == 14)) {
        return make_word(c, t, u, v);
      }
      return exhaustive(q);  // outside the domain or the signs of the formula: at the boundary of a region
    }

    // The query in units of the turning radius, in the frame of the start; false for invalid input.
    bool normalize(real_type x0,
                   real_type y0,
                   real_type theta0,
                   real_type x1,
                   real_type y1,
                   real_type theta1,
                   real_type k_max,
                   Query &q) noexcept {
      if (!(k_max > 0) || !std::isfinite(k_max) || !std::isfinite(x0) || !std::isfinite(y0) || !std::isfinite(theta0) ||
          !std::isfinite(x1) || !std::isfinite(y1) || !std::isfinite(theta1)) {
        return false;
      }
      const real_type dx = (x1 - x0) * k_max;
      const real_type dy = (y1 - y0) * k_max;
      const real_type c  = std::cos(theta0);
      const real_type s  = std::sin(theta0);
      q.x                = c * dx + s * dy;
      q.y                = -s * dx + c * dy;
      q.phi              = theta1 - theta0;
      q.s                = std::sin(q.phi);
      q.c                = std::cos(q.phi);
      return std::isfinite(q.x) && std::isfinite(q.y);
    }

    // -- Free final heading -------------------------------------------------------------------------------------------

    // The shortest word to the point (x, y), in the frame and units of the start, with the final heading free: section
    // III of the paper. In its frame (start heading pi / 2, the point (px, py) = (-y, x) mirrored into px, py >= 0,
    // right circle centered at (1, 0), left one at (-1, 0)) the shortest path is
    //   R1, outside the right circle, ahead of it or left of its center: r+ T s+ U, the segment tangent to it;
    //   R2, at distance >= sqrt(5) from the left center, to the right of the right center and less than 1 ahead:
    //       l- T r+ pi/2 s+ U, the segment tangent to the left circle;
    //   R3, the rest (inside the right circle): l- T r+ U, the final right center at distance 2 from the left one and
    //       1 from the point.
    // The closed forms of the paper (Table II) are written here with the real geometry of its equations (4), (6), (8).
    Word to_point(real_type x, real_type y) noexcept {
      real_type px       = -y;
      real_type py       = x;
      const bool swap    = px < 0;            // left and right: the symmetry reflect
      const bool flip    = py < 0;            // ahead and behind: the symmetry timeflip
      px                 = std::abs(px);
      py                 = std::abs(py);
      const real_type d1 = norm(px - 1, py);  // from the right center
      const real_type d2 = norm(px + 1, py);  // from the left center
      Word w;
      auto set = [&](std::initializer_list<char> kinds, std::initializer_list<real_type> lens) noexcept {
        int i = 0;
        for (const char k : kinds) {
          w.kind[i++] = k;
        }
        w.n = i;
        i   = 0;
        for (const real_type l : lens) {
          w.len[i++] = l;
        }
      };
      if (d1 >= 1 && (py >= 1 || px < 1)) {  // R1
        const real_type U = std::sqrt(std::max(real_type{ 0 }, d1 * d1 - 1));
        const real_type T = std::atan2(U, real_type{ -1 }) - std::atan2(py, px - 1);
        set({ 'R', 'S' }, { T, U });
      } else if (d2 >= std::sqrt(real_type{ 5 }) && py < 1 && px > 1) {  // R2
        // the segment starts 2 past the point where its line touches the left circle: V = 2 + U from there
        const real_type V = std::sqrt(d2 * d2 - 1);
        const real_type T = std::atan2(real_type{ 1 }, V) - std::atan2(py, px + 1);
        set({ 'L', 'R', 'S' }, { -T, half_pi, V - 2 });
      } else {  // R3: of the two intersections of the circles the one of the shorter path
        const real_type a  = (3 + d2 * d2) / (2 * d2);
        const real_type h  = std::sqrt(std::max(real_type{ 0 }, 4 - a * a));
        const real_type ux = (px + 1) / d2;
        const real_type uy = py / d2;
        real_type best_T = 0, best_U = 0, best = std::numeric_limits<real_type>::infinity();
        for (const real_type sgn : { real_type{ 1 }, real_type{ -1 } }) {
          const real_type fx = -1 + a * ux - sgn * h * uy;  // final right center
          const real_type fy = a * uy + sgn * h * ux;
          const real_type T  = wrap_to_2pi(-std::atan2(fy, fx + 1));
          // the right arc from the end of l- T, (-cos T, sin T) from the center, clockwise to the point
          const real_type U = wrap_to_2pi(std::atan2(std::sin(T), -std::cos(T)) - std::atan2(py - fy, px - fx));
          if (T + U < best) {
            best   = T + U;
            best_T = T;
            best_U = U;
          }
        }
        set({ 'L', 'R' }, { -best_T, best_U });
      }
      w.length = 0;
      for (int k = 0; k < w.n; ++k) {
        if (swap) {
          w.kind[k] = w.kind[k] == 'L' ? 'R' : w.kind[k] == 'R' ? 'L' : 'S';
        }
        if (flip) {
          w.len[k] = -w.len[k];
        }
        w.length += std::abs(w.len[k]);
      }
      return w;
    }

    // The segments of a word in the direction of travel, from the start; the end of an arc of radius 1 / k turning by
    // a from the heading h is the start plus (sin(h + a) - sin(h), cos(h) - cos(h + a)) / k.
    ReedsSheppResult make_result(const Word &w,
                                 real_type x0,
                                 real_type y0,
                                 real_type theta0,
                                 real_type k_max) noexcept {
      ReedsSheppResult r;
      const real_type radius = 1 / k_max;
      real_type px = x0, py = y0, heading = theta0;
      real_type sh = std::sin(heading), ch = std::cos(heading);
      for (int i = 0; i < w.n; ++i) {
        const real_type l    = w.len[i];
        const bool back      = l < 0;
        const real_type turn = w.kind[i] == 'L' ? 1 : w.kind[i] == 'R' ? -1 : 0;
        const auto k         = static_cast<std::size_t>(i);
        r.segments[k]        = ClothoidCurve({ px, py, back ? heading + pi : heading, (back ? -turn : turn) * k_max },
                                             0,
                                             std::abs(l) * radius);
        r.reverse[k]         = back;
        r.word[k]            = w.kind[i];
        if (turn == 0) {
          px += l * radius * ch;
          py += l * radius * sh;
        } else {
          heading += turn * l;
          const real_type sn = std::sin(heading);
          const real_type cn = std::cos(heading);
          px += turn * radius * (sn - sh);
          py += turn * radius * (ch - cn);
          sh = sn;
          ch = cn;
        }
      }
      r.count  = static_cast<std::size_t>(w.n);
      r.status = Status::ok;
      return r;
    }

  }  // namespace

  // -- ReedsSheppResult -----------------------------------------------------------------------------------------------

  namespace {

    // The segment that holds the distance s, and s on it: the first segment of positive length that ends at or after
    // s, so that at a cusp the vehicle is on the segment it arrives on.
    std::pair<std::size_t, real_type> locate_driven(const ReedsSheppResult &r, real_type s) noexcept {
      CLOTHOIDS_ASSERT(r.count > 0);
      std::size_t last = 0;  // the last segment of positive length, where s past the end is clipped
      real_type acc    = 0;
      for (std::size_t i = 0; i < r.count; ++i) {
        const real_type L = r.segments[i].length();
        if (L > 0) {
          if (s <= acc + L) {
            return { i, std::max(s - acc, real_type{ 0 }) };
          }
          last = i;
        }
        acc += L;
      }
      return { last, r.segments[last].length() };
    }

  }  // namespace

  Pose ReedsSheppResult::pose(real_type s) const noexcept {
    const auto [i, si] = locate_driven(*this, s);
    const CurveState q = segments[i].state(si);
    return { q.x, q.y, reverse[i] ? q.theta + pi : q.theta };
  }

  bool ReedsSheppResult::backward(real_type s) const noexcept {
    return reverse[locate_driven(*this, s).first];
  }

  std::size_t ReedsSheppResult::gear_changes() const noexcept {
    std::size_t changes = 0;
    int previous        = -1;  // direction of the last segment of positive length, -1 before the first one
    for (std::size_t i = 0; i < count; ++i) {
      if (segments[i].length() > 0) {
        const int d = reverse[i] ? 1 : 0;
        changes += previous >= 0 && d != previous ? 1 : 0;
        previous = d;
      }
    }
    return changes;
  }

  // -- Builders -------------------------------------------------------------------------------------------------------

  ReedsSheppResult build_reeds_shepp(const Pose &p0,
                                     const Pose &p1,
                                     real_type k_max,
                                     ReedsSheppMethod method) noexcept {
    const auto [x0, y0, theta0] = p0;
    const auto [x1, y1, theta1] = p1;
    Query q{};
    if (!normalize(x0, y0, theta0, x1, y1, theta1, k_max, q)) {
      return {};
    }
    const Word w = shortest(q, method);
    if (w.n == 0) {
      ReedsSheppResult r;
      r.status = Status::not_converged;  // not reached: some candidate always exists
      return r;
    }
    return make_result(w, x0, y0, theta0, k_max);
  }

  ReedsSheppResult build_reeds_shepp_to_point(const Pose &p0, const Vec2 &p1, real_type k_max) noexcept {
    const auto [x0, y0, theta0] = p0;
    const auto [x1, y1]         = p1;
    Query q{};
    if (!normalize(x0, y0, theta0, x1, y1, theta0, k_max, q)) {
      return {};
    }
    return make_result(to_point(q.x, q.y), x0, y0, theta0, k_max);
  }

  real_type reeds_shepp_length_to_point(const Pose &p0, const Vec2 &p1, real_type k_max) noexcept {
    const auto [x0, y0, theta0] = p0;
    const auto [x1, y1]         = p1;
    Query q{};
    if (!normalize(x0, y0, theta0, x1, y1, theta0, k_max, q)) {
      return std::numeric_limits<real_type>::quiet_NaN();
    }
    return to_point(q.x, q.y).length / k_max;
  }

  real_type reeds_shepp_length(const Pose &p0, const Pose &p1, real_type k_max, ReedsSheppMethod method) noexcept {
    const auto [x0, y0, theta0] = p0;
    const auto [x1, y1, theta1] = p1;
    Query q{};
    if (!normalize(x0, y0, theta0, x1, y1, theta1, k_max, q)) {
      return std::numeric_limits<real_type>::quiet_NaN();
    }
    return shortest(q, method).length / k_max;
  }

}  // namespace clothoids
