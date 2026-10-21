// Fresnel integrals.
//
// The algorithms are the ones of the original library (E. Bertolazzi,
// M. Frego, "G1 fitting with clothoids", Math. Methods Appl. Sci., 2015);
// see docs/TOFIX.md for the differences.

#include "clothoids/fresnel.hpp"

#include <cmath>

namespace clothoids {

  namespace {

    constexpr real_type one_over_pi = std::numbers::inv_pi_v<real_type>;
    constexpr real_type
        one_over_sqrt_pi = std::numbers::inv_sqrtpi_v<real_type>;

    // |a| below this threshold: expand in powers of a around a = 0.
    constexpr real_type small_a_threshold = 0.01;
    // Largest number of terms of the expansion in a.
    constexpr int max_a_series_terms = 10;
    // Moments of the a = 0 case needed by the expansion.
    constexpr int max_zero_moments = static_cast<int>(max_fresnel_moments) +
                                     4 * max_a_series_terms + 2;
    // Terms of the expansion in a smaller than this are dropped.
    constexpr real_type a_series_cutoff = 1e-20;
    // Relative accuracy of the Lommel series.
    constexpr real_type lommel_tolerance = 0.01 * machine_epsilon;

    // Rational approximation of the auxiliary functions f and g for
    // 1 <= x < 6. From W. J. Thompson, "Atlas for computing mathematical
    // functions", Wiley 1997 (code by V. S. Telasula).
    constexpr real_type fn[] = {
      0.49999988085884732562,  1.3511177791210715095,
      1.3175407836168659241,   1.1861149300293854992,
      0.7709627298888346769,   0.4173874338787963957,
      0.19044202705272903923,  0.06655998896627697537,
      0.022789258616785717418, 0.0040116689358507943804,
      0.0012192036851249883877
    };

    constexpr real_type fd[] = { 1.0,
                                 2.7022305772400260215,
                                 4.2059268151438492767,
                                 4.5221882840107715516,
                                 3.7240352281630359588,
                                 2.4589286254678152943,
                                 1.3125491629443702962,
                                 0.5997685720120932908,
                                 0.20907680750378849485,
                                 0.07159621634657901433,
                                 0.012602969513793714191,
                                 0.0038302423512931250065 };

    constexpr real_type gn[] = {
      0.50000014392706344801,   0.032346434925349128728,
      0.17619325157863254363,   0.038606273170706486252,
      0.023693692309257725361,  0.007092018516845033662,
      0.0012492123212412087428, 0.00044023040894778468486,
      -8.80266827476172521e-6,  -1.4033554916580018648e-8,
      2.3509221782155474353e-10
    };

    constexpr real_type gd[] = { 1.0,
                                 2.0646987497019598937,
                                 2.9109311766948031235,
                                 2.6561936751333032911,
                                 2.0195563983177268073,
                                 1.1167891129189363902,
                                 0.57267874755973172715,
                                 0.19408481169593070798,
                                 0.07634808341431248904,
                                 0.011573247407207865977,
                                 0.0044099273693067311209,
                                 -0.00009070958410429993314 };

    // X_k(a,b,0), Y_k(a,b,0) for |a| >= small_a_threshold, via the Fresnel
    // integrals: the quadratic phase is completed to a square.
    //
    // TOFIX: inherited from the original, moment k is a combination of the
    // differences of C, S at ell and ell + z divided by z^(k+1), with
    // z = sqrt(|a|/pi): just above the threshold (z ~ 0.06) the cancellation
    // gives absolute errors up to 1e-12 (k = 0, 1), 2e-8 (k = 2), 1e-4
    // (k = 3) and 0.3 (k = 4) for |b| = 40 (see docs/TOFIX.md). Positions
    // use k = 0 only and k = 2 enters only Jacobians and derivatives; a larger
    // threshold for N > 1 would fix it at the cost of a slower series.
    template <std::size_t NK>
    void eval_xy_a_large(real_type a,
                         real_type b,
                         real_type X[],
                         real_type Y[]) noexcept {
      static_assert(NK >= 1 && NK <= max_fresnel_moments);

      const real_type s    = a > 0 ? 1 : -1;
      const real_type absa = std::abs(a);
      const real_type z    = one_over_sqrt_pi * std::sqrt(absa);
      const real_type ell  = s * b * one_over_sqrt_pi / std::sqrt(absa);
      const real_type g    = -0.5 * s * (b * b) / absa;
      real_type cg         = std::cos(g) / z;
      real_type sg         = std::sin(g) / z;

      const FresnelMoments<NK> Fl = fresnel_moments<NK>(ell);
      const FresnelMoments<NK> Fz = fresnel_moments<NK>(ell + z);

      const real_type dC0 = Fz.C[0] - Fl.C[0];
      const real_type dS0 = Fz.S[0] - Fl.S[0];
      X[0]                = cg * dC0 - s * sg * dS0;
      Y[0]                = sg * dC0 + s * cg * dS0;

      if constexpr (NK > 1) {
        cg /= z;
        sg /= z;
        const real_type dC1 = Fz.C[1] - Fl.C[1];
        const real_type dS1 = Fz.S[1] - Fl.S[1];
        real_type DC        = dC1 - ell * dC0;
        real_type DS        = dS1 - ell * dS0;
        X[1]                = cg * DC - s * sg * DS;
        Y[1]                = sg * DC + s * cg * DS;

        if constexpr (NK > 2) {
          const real_type dC2 = Fz.C[2] - Fl.C[2];
          const real_type dS2 = Fz.S[2] - Fl.S[2];
          DC                  = dC2 + ell * (ell * dC0 - 2 * dC1);
          DS                  = dS2 + ell * (ell * dS0 - 2 * dS1);
          cg /= z;
          sg /= z;
          X[2] = cg * DC - s * sg * DS;
          Y[2] = sg * DC + s * cg * DS;

          if constexpr (NK > 3) {
            const real_type dC3 = Fz.C[3] - Fl.C[3];
            const real_type dS3 = Fz.S[3] - Fl.S[3];
            DC = dC3 + ell * (-3 * dC2 + ell * (3 * dC1 - ell * dC0));
            DS = dS3 + ell * (-3 * dS2 + ell * (3 * dS1 - ell * dS0));
            cg /= z;
            sg /= z;
            X[3] = cg * DC - s * sg * DS;
            Y[3] = sg * DC + s * cg * DS;

            if constexpr (NK > 4) {
              const real_type dC4 = Fz.C[4] - Fl.C[4];
              const real_type dS4 = Fz.S[4] - Fl.S[4];
              DC = dC4 + ell * (-4 * dC3 +
                                ell * (6 * dC2 + ell * (-4 * dC1 + ell * dC0)));
              DS = dS4 + ell * (-4 * dS3 +
                                ell * (6 * dS2 + ell * (-4 * dS1 + ell * dS0)));
              cg /= z;
              sg /= z;
              X[4] = cg * DC - s * sg * DS;
              Y[4] = sg * DC + s * cg * DS;
            }
          }
        }
      }
    }

    // Reduced Lommel function, used for the moments of the a = 0 case where
    // the recurrence is unstable.
    real_type lommel_reduced(real_type mu, real_type nu, real_type b) noexcept {
      real_type tmp = 1 / ((mu + nu + 1) * (mu - nu + 1));
      real_type res = tmp;
      for (int n = 1; n <= 100; ++n) {
        tmp *= (-b / (2 * n + mu - nu + 1)) * (b / (2 * n + mu + nu + 1));
        res += tmp;
        if (std::abs(tmp) < std::abs(res) * lommel_tolerance) {
          break;
        }
      }
      return res;
    }

    // X_k(0,b,0), Y_k(0,b,0) for k = 0..nk-1.
    void eval_xy_a_zero(int nk,
                        real_type b,
                        real_type X[],
                        real_type Y[]) noexcept {
      const real_type sb = std::sin(b);
      const real_type cb = std::cos(b);
      const real_type b2 = b * b;
      if (std::abs(b) < 1e-3) {
        X[0] = 1 - (b2 / 6) * (1 - (b2 / 20) * (1 - (b2 / 42)));
        Y[0] = (b / 2) * (1 - (b2 / 12) * (1 - (b2 / 30)));
      } else {
        X[0] = sb / b;
        Y[0] = (1 - cb) / b;
      }
      // The recurrence is stable while k < 2|b|.
      int m = static_cast<int>(std::floor(2 * std::abs(b)));
      if (m >= nk) {
        m = nk - 1;
      }
      if (m < 1) {
        m = 1;
      }
      for (int k = 1; k < m; ++k) {
        X[k] = (sb - k * Y[k - 1]) / b;
        Y[k] = (k * X[k - 1] - cb) / b;
      }
      // Lommel functions for the unstable part.
      if (m < nk) {
        const real_type A = b * sb;
        const real_type D = sb - b * cb;
        const real_type B = b * D;
        const real_type C = -b2 * sb;
        real_type rLa     = lommel_reduced(m + 0.5, 1.5, b);
        real_type rLd     = lommel_reduced(m + 0.5, 0.5, b);
        for (int k = m; k < nk; ++k) {
          const real_type rLb = lommel_reduced(k + 1.5, 0.5, b);
          const real_type rLc = lommel_reduced(k + 1.5, 1.5, b);
          X[k]                = (k * A * rLa + B * rLb + cb) / (1 + k);
          Y[k]                = (C * rLc + sb) / (2 + k) + D * rLd;
          rLa                 = rLc;
          rLd                 = rLb;
        }
      }
    }

    // X_k(a,b,0), Y_k(a,b,0) for |a| < small_a_threshold: series in a.
    template <std::size_t NK>
    void eval_xy_a_small(real_type a,
                         real_type b,
                         real_type X[],
                         real_type Y[]) noexcept {
      static_assert(NK >= 1 && NK <= max_fresnel_moments);

      const real_type aa = -(a * a) / 4;

      // Number of terms: stop as soon as the next one is negligible.
      int p = 0;
      for (real_type t = 1; p < max_a_series_terms; ++p) {
        const int n = p + 1;
        t *= aa / (2 * n * (2 * n - 1));
        if (std::abs(t) < a_series_cutoff) {
          break;
        }
      }

      real_type X0[max_zero_moments];
      real_type Y0[max_zero_moments];
      const int nk = static_cast<int>(NK);
      eval_xy_a_zero(nk + 4 * p + 2, b, X0, Y0);

      for (int j = 0; j < nk; ++j) {
        X[j] = X0[j] - (a / 2) * Y0[j + 2];
        Y[j] = Y0[j] + (a / 2) * X0[j + 2];
      }

      real_type t = 1;
      for (int n = 1; n <= p; ++n) {
        t *= aa / (2 * n * (2 * n - 1));
        const real_type bf = a / (4 * n + 2);
        for (int j = 0; j < nk; ++j) {
          const int jj = 4 * n + j;
          X[j] += t * (X0[jj] - bf * Y0[jj + 2]);
          Y[j] += t * (Y0[jj] + bf * X0[jj + 2]);
        }
      }
    }

    // C(y), S(y); SinU and CosU are sin and cos of pi/2 y^2, used when
    // |y| >= 1 (the callers often need them too).
    FresnelCS fresnel_cs(real_type y, real_type SinU, real_type CosU) noexcept {
      constexpr real_type eps = 1e-15;
      const real_type x       = std::abs(y);
      FresnelCS r;

      if (x < 1) {
        // Power series.
        const real_type s = half_pi * (x * x);
        const real_type t = -s * s;
        real_type term;

        real_type twofn   = 0;
        real_type fact    = 1;
        real_type denterm = 1;
        real_type numterm = 1;
        real_type sum     = 1;
        do {
          twofn += 2;
          fact *= twofn * (twofn - 1);
          denterm += 4;
          numterm *= t;
          term = numterm / (fact * denterm);
          sum += term;
        } while (std::abs(term) > eps * std::abs(sum));
        r.C = x * sum;

        twofn   = 1;
        fact    = 1;
        denterm = 3;
        numterm = 1;
        sum     = 1.0 / 3.0;
        do {
          twofn += 2;
          fact *= twofn * (twofn - 1);
          denterm += 4;
          numterm *= t;
          term = numterm / (fact * denterm);
          sum += term;
        } while (std::abs(term) > eps * std::abs(sum));
        r.S = half_pi * sum * (x * x * x);
      } else if (x < 6) {
        // Rational approximation of f and g.
        real_type sumn = 0;
        real_type sumd = fd[11];
        for (int k = 10; k >= 0; --k) {
          sumn = fn[k] + x * sumn;
          sumd = fd[k] + x * sumd;
        }
        const real_type f = sumn / sumd;

        sumn = 0;
        sumd = gd[11];
        for (int k = 10; k >= 0; --k) {
          sumn = gn[k] + x * sumn;
          sumd = gd[k] + x * sumd;
        }
        const real_type g = sumn / sumd;
        r.C               = 0.5 + f * SinU - g * CosU;
        r.S               = 0.5 - f * CosU - g * SinU;
      } else {
        // Asymptotic expansions of f and g. For x >= 6 the ratio of two
        // consecutive terms stays below 0.05 for the first 20 terms, so the
        // loops always converge well before the bound.
        constexpr real_type eps10 = 0.1 * eps;
        constexpr int max_terms   = 20;
        const real_type s         = pi * (x * x);
        const real_type t         = -1 / (s * s);

        real_type numterm = -1;
        real_type term    = 1;
        real_type sum     = 1;
        for (int i = 0; i < max_terms; ++i) {
          numterm += 4;
          term *= numterm * (numterm - 2) * t;
          sum += term;
          if (std::abs(term) <= eps10 * std::abs(sum)) {
            break;
          }
        }
        const real_type f = sum / (pi * x);

        numterm = -1;
        term    = 1;
        sum     = 1;
        for (int i = 0; i < max_terms; ++i) {
          numterm += 4;
          term *= numterm * (numterm + 2) * t;
          sum += term;
          if (std::abs(term) <= eps10 * std::abs(sum)) {
            break;
          }
        }
        const real_type px = pi * x;
        const real_type g  = sum / (px * px * x);
        r.C                = 0.5 + f * SinU - g * CosU;
        r.S                = 0.5 - f * CosU - g * SinU;
      }
      if (y < 0) {
        r.C = -r.C;
        r.S = -r.S;
      }
      return r;
    }

  }  // namespace

  FresnelCS fresnel_cs(real_type y) noexcept {
    if (std::abs(y) < 1) {
      return fresnel_cs(y, 0, 0);
    }
    const real_type U = half_pi * (y * y);
    return fresnel_cs(y, std::sin(U), std::cos(U));
  }

  template <std::size_t N>
  FresnelMoments<N> fresnel_moments(real_type t) noexcept {
    static_assert(N >= 1);
    if constexpr (N == 1) {
      const FresnelCS cs = fresnel_cs(t);
      return { { cs.C }, { cs.S } };
    } else {
      FresnelMoments<N> m;
      const real_type tt = half_pi * (t * t);
      const real_type ss = std::sin(tt);
      const real_type cc = std::cos(tt);
      const FresnelCS cs = fresnel_cs(t, ss, cc);
      m.C[0]             = cs.C;
      m.S[0]             = cs.S;
      // int_0^t s^k cos(pi/2 s^2) ds by parts:
      //   C_k = (t^{k-1} sin(pi/2 t^2) - (k-1) S_{k-2}) / pi
      //   S_k = ((k-1) C_{k-2} - t^{k-1} cos(pi/2 t^2)) / pi
      m.C[1]        = ss * one_over_pi;
      m.S[1]        = (1 - cc) * one_over_pi;
      real_type tk1 = 1;
      for (std::size_t k = 2; k < N; ++k) {
        tk1 *= t;
        const auto km1 = static_cast<real_type>(k - 1);
        m.C[k]         = one_over_pi * ((tk1 * ss) - km1 * m.S[k - 2]);
        m.S[k]         = one_over_pi * (km1 * m.C[k - 2] - (tk1 * cc));
      }
      return m;
    }
  }

  template <std::size_t N>
  FresnelMoments<N> generalized_fresnel_moments(real_type a,
                                                real_type b,
                                                real_type c) noexcept {
    return generalized_fresnel_moments<N>(a, b, std::cos(c), std::sin(c));
  }

  template <std::size_t N>
  FresnelMoments<N> generalized_fresnel_moments(real_type a,
                                                real_type b,
                                                real_type cosc,
                                                real_type sinc) noexcept {
    static_assert(N >= 1 && N <= max_fresnel_moments);
    FresnelMoments<N> m;
    if (std::abs(a) < small_a_threshold) {
      eval_xy_a_small<N>(a, b, m.C.data(), m.S.data());
    } else {
      eval_xy_a_large<N>(a, b, m.C.data(), m.S.data());
    }
    for (std::size_t k = 0; k < N; ++k) {
      const real_type xx = m.C[k];
      const real_type yy = m.S[k];
      m.C[k]             = xx * cosc - yy * sinc;
      m.S[k]             = xx * sinc + yy * cosc;
    }
    return m;
  }

  FresnelCS generalized_fresnel_cs(real_type a,
                                   real_type b,
                                   real_type c) noexcept {
    const FresnelMoments<1> m = generalized_fresnel_moments<1>(a, b, c);
    return { m.C[0], m.S[0] };
  }

  template FresnelMoments<1> fresnel_moments<1>(real_type) noexcept;
  template FresnelMoments<2> fresnel_moments<2>(real_type) noexcept;
  template FresnelMoments<3> fresnel_moments<3>(real_type) noexcept;
  template FresnelMoments<4> fresnel_moments<4>(real_type) noexcept;
  template FresnelMoments<5> fresnel_moments<5>(real_type) noexcept;
  template FresnelMoments<1> generalized_fresnel_moments<1>(real_type,
                                                            real_type,
                                                            real_type) noexcept;
  template FresnelMoments<2> generalized_fresnel_moments<2>(real_type,
                                                            real_type,
                                                            real_type) noexcept;
  template FresnelMoments<3> generalized_fresnel_moments<3>(real_type,
                                                            real_type,
                                                            real_type) noexcept;
  template FresnelMoments<4> generalized_fresnel_moments<4>(real_type,
                                                            real_type,
                                                            real_type) noexcept;
  template FresnelMoments<5> generalized_fresnel_moments<5>(real_type,
                                                            real_type,
                                                            real_type) noexcept;

  template FresnelMoments<1> generalized_fresnel_moments<1>(real_type,
                                                            real_type,
                                                            real_type,
                                                            real_type) noexcept;
  template FresnelMoments<2> generalized_fresnel_moments<2>(real_type,
                                                            real_type,
                                                            real_type,
                                                            real_type) noexcept;
  template FresnelMoments<3> generalized_fresnel_moments<3>(real_type,
                                                            real_type,
                                                            real_type,
                                                            real_type) noexcept;
  template FresnelMoments<4> generalized_fresnel_moments<4>(real_type,
                                                            real_type,
                                                            real_type,
                                                            real_type) noexcept;
  template FresnelMoments<5> generalized_fresnel_moments<5>(real_type,
                                                            real_type,
                                                            real_type,
                                                            real_type) noexcept;

}  // namespace clothoids
