// The deprecated interface of the original library, on top of this one: every function forwards to the new interface.

#include "clothoids/compat.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <ostream>
#include <span>
#include <sstream>
#include <stdexcept>

#include "clothoids/angles.hpp"
#include "clothoids/fresnel.hpp"
#include "clothoids/g1.hpp"
#include "clothoids/g2_hermite.hpp"
#include "clothoids/io.hpp"
#include "clothoids/spline_g2.hpp"

// The definitions name the deprecated declarations they define.
#if defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#elif defined(_MSC_VER)
#pragma warning(disable : 4996)
#endif

namespace clothoids::compat {

  namespace {

    bool use_sae = false;  // set by lib_use_SAE()

    [[noreturn]] void fail(const char *what, Status st) {
      throw std::runtime_error(std::string(what) + " failed: " + std::string(clothoids::to_string(st)));
    }

    void check(const char *what, Status st) {
      if (!ok(st)) {
        fail(what, st);
      }
    }

    std::size_t count(integer n) {
      if (n < 0) {
        throw std::runtime_error("negative number of points");
      }
      return static_cast<std::size_t>(n);
    }

    template <std::size_t N>
    void moments(real_type x, real_type C[], real_type S[]) {
      const FresnelMoments<N> m = fresnel_moments<N>(x);
      std::copy_n(m.C.begin(), N, C);
      std::copy_n(m.S.begin(), N, S);
    }

    template <std::size_t N>
    void generalized(real_type a, real_type b, real_type c, real_type C[], real_type S[]) {
      const FresnelMoments<N> m = generalized_fresnel_moments<N>(a, b, c);
      std::copy_n(m.C.begin(), N, C);
      std::copy_n(m.S.begin(), N, S);
    }

    // All the results of a query that writes to a span, with a buffer that grows to hold them.
    template <typename F>
    std::vector<Intersection> all_intersections(F &&query) {
      std::vector<Intersection> out(16);
      IntersectionResult r = query(std::span<Intersection>(out));
      if (r.status == Status::capacity_exceeded) {
        out.resize(r.count);
        r = query(std::span<Intersection>(out));
      }
      out.resize(r.ok() ? r.count : 0);
      return out;
    }

    // Intersections of two curves of this library, each a clothoid or a list, the offsets positive on the left.
    std::vector<Intersection> intersections(const clothoids::ClothoidCurve *c1,
                                            const clothoids::ClothoidList *l1,
                                            real_type o1,
                                            const clothoids::ClothoidCurve *c2,
                                            const clothoids::ClothoidList *l2,
                                            real_type o2) {
      if (l1 != nullptr && l2 != nullptr) {
        return all_intersections([&](std::span<Intersection> out) {
          return l1->intersect(*l2, out, o1, o2);
        });
      }
      if (l1 != nullptr) {
        return all_intersections([&](std::span<Intersection> out) {
          return l1->intersect(*c2, out, o1, o2);
        });
      }
      if (l2 == nullptr) {
        return all_intersections([&](std::span<Intersection> out) {
          return c1->intersect(*c2, out, o1, o2);
        });
      }
      // a clothoid and a list: the list first, then the abscissae swapped and sorted on the clothoid
      std::vector<Intersection> v = all_intersections([&](std::span<Intersection> out) {
        return l2->intersect(*c1, out, o2, o1);
      });
      for (Intersection &x : v) {
        std::swap(x.s1, x.s2);
        std::swap(x.s1_end, x.s2_end);
      }
      std::sort(v.begin(), v.end(), [](const Intersection &a, const Intersection &b) {
        return a.s1 < b.s1;
      });
      return v;
    }

    bool collides(const clothoids::ClothoidCurve *c1,
                  const clothoids::ClothoidList *l1,
                  real_type o1,
                  const clothoids::ClothoidCurve *c2,
                  const clothoids::ClothoidList *l2,
                  real_type o2) {
      if (l1 != nullptr && l2 != nullptr) {
        return l1->collision(*l2, o1, o2);
      }
      if (l1 != nullptr) {
        return l1->collision(*c2, o1, o2);
      }
      if (l2 != nullptr) {
        return l2->collision(*c1, o2, o1);
      }
      return c1->collision(*c2, o1, o2);
    }

    void append(const std::vector<Intersection> &v, IntersectList &ilist) {
      for (const Intersection &x : v) {
        ilist.emplace_back(x.s1, x.s2);
      }
    }

    // Closest of the samples 0, ds, 2 ds, ... of a curve to (qx, qy).
    template <typename C>
    real_type
    by_sample(const C &c, real_type ds, real_type qx, real_type qy, real_type &X, real_type &Y, real_type &S) {
      if (!(ds > 0)) {
        throw std::runtime_error("closest_point_by_sample: the step must be positive");
      }
      const real_type L = c.length();
      real_type best    = std::numeric_limits<real_type>::infinity();
      for (real_type s = 0;; s += ds) {
        const real_type si = std::min(s, L);
        const Vec2 p       = c.eval(si);
        const real_type d  = std::hypot(p.x - qx, p.y - qy);
        if (d < best) {
          best = d;
          X    = p.x;
          Y    = p.y;
          S    = si;
        }
        if (si >= L) {
          break;
        }
      }
      return best;
    }

  }  // namespace

  // -- Types and settings ---------------------------------------------------------------------------------------------

  std::string_view to_string(CurveType t) noexcept {
    switch (t) {
      case CurveType::LINE:
        return "LINE";
      case CurveType::POLYLINE:
        return "POLYLINE";
      case CurveType::CIRCLE:
        return "CIRCLE";
      case CurveType::BIARC:
        return "BIARC";
      case CurveType::BIARC_LIST:
        return "BIARC_LIST";
      case CurveType::CLOTHOID:
        return "CLOTHOID";
      case CurveType::CLOTHOID_LIST:
        return "CLOTHOID_LIST";
      case CurveType::DUBINS:
        return "DUBINS";
      case CurveType::DUBINS3P:
        return "DUBINS3P";
    }
    return "?";
  }

  void lib_use_ISO() noexcept {
    use_sae = false;
  }

  void lib_use_SAE() noexcept {
    use_sae = true;
  }

  void noAABBtree() noexcept {}

  void yesAABBtree() noexcept {}

  // -- Fresnel integrals ----------------------------------------------------------------------------------------------

  void FresnelCS(real_type x, real_type &C, real_type &S) {
    const clothoids::FresnelCS f = fresnel_cs(x);
    C                            = f.C;
    S                            = f.S;
  }

  void FresnelCS(integer nk, real_type x, real_type C[], real_type S[]) {
    switch (nk) {
      case 1:
        moments<1>(x, C, S);
        break;
      case 2:
        moments<2>(x, C, S);
        break;
      case 3:
        moments<3>(x, C, S);
        break;
      case 4:
        moments<4>(x, C, S);
        break;
      case 5:
        moments<5>(x, C, S);
        break;
      default:
        throw std::runtime_error("FresnelCS: nk must be in [1, 5]");
    }
  }

  void GeneralizedFresnelCS(integer nk, real_type a, real_type b, real_type c, real_type intC[], real_type intS[]) {
    switch (nk) {
      case 1:
        generalized<1>(a, b, c, intC, intS);
        break;
      case 2:
        generalized<2>(a, b, c, intC, intS);
        break;
      case 3:
        generalized<3>(a, b, c, intC, intS);
        break;
      case 4:
        generalized<4>(a, b, c, intC, intS);
        break;
      case 5:
        generalized<5>(a, b, c, intC, intS);
        break;
      default:
        throw std::runtime_error("GeneralizedFresnelCS: nk must be in [1, 5]");
    }
  }

  void GeneralizedFresnelCS(real_type a, real_type b, real_type c, real_type &intC, real_type &intS) {
    const clothoids::FresnelCS f = generalized_fresnel_cs(a, b, c);
    intC                         = f.C;
    intS                         = f.S;
  }

  // -- G1 derivatives and spline angles -------------------------------------------------------------------------------

  void xy_to_guess_angle(integer npts,
                         const real_type x[],
                         const real_type y[],
                         real_type theta[],
                         real_type theta_min[],
                         real_type theta_max[],
                         real_type omega[],
                         real_type len[]) {
    const std::size_t n = count(npts);
    if (n < 2) {
      throw std::runtime_error("xy_to_guess_angle: at least 2 points");
    }
    const std::size_t ne = n - 1;
    for (std::size_t j = 0; j < ne; ++j) {
      omega[j] = std::atan2(y[j + 1] - y[j], x[j + 1] - x[j]);
      len[j]   = std::hypot(y[j + 1] - y[j], x[j + 1] - x[j]);
      if (j > 0) {
        omega[j] = unwrap_angle(omega[j], omega[j - 1]);
      }
    }
    guess_spline_angles({ x, n }, { y, n }, { theta, n });
    const real_type dangle = 0.99 * pi;
    theta_min[0]           = omega[0] - dangle;
    theta_max[0]           = omega[0] + dangle;
    theta_min[ne]          = omega[ne - 1] - dangle;
    theta_max[ne]          = omega[ne - 1] + dangle;
    for (std::size_t j = 1; j < ne; ++j) {
      theta_min[j] = std::min(omega[j - 1], omega[j]) - dangle;
      theta_max[j] = std::max(omega[j - 1], omega[j]) + dangle;
    }
  }

  namespace {

    // The fields of G2derivative from the derivatives of this library: A = dk L^2 and B = k0 L by the product rule.
    void first_derivatives(const clothoids::ClothoidCurve &c, const G1Derivatives &d, G2derivative &G) {
      const real_type L = c.length(), k = c.kappa_begin(), dk = c.dkappa();
      G.L     = L;
      G.k0    = k;
      G.dk    = dk;
      G.k1    = c.kappa_end();
      G.L__L  = d.length.d_theta0;
      G.L__R  = d.length.d_theta1;
      G.k__L  = d.kappa0.d_theta0;
      G.k__R  = d.kappa0.d_theta1;
      G.dk__L = d.dkappa.d_theta0;
      G.dk__R = d.dkappa.d_theta1;
      G.A     = dk * L * L;
      G.A__L  = G.dk__L * L * L + 2 * dk * L * G.L__L;
      G.A__R  = G.dk__R * L * L + 2 * dk * L * G.L__R;
      G.B     = k * L;
      G.B__L  = G.k__L * L + k * G.L__L;
      G.B__R  = G.k__R * L + k * G.L__R;
    }

    void second_derivatives(const G1SecondDerivatives &dd, G2derivative &G) {
      const real_type L = G.L, k = G.k0, dk = G.dk;
      G.L__LL  = dd.length.d_theta0_theta0;
      G.L__LR  = dd.length.d_theta0_theta1;
      G.L__RR  = dd.length.d_theta1_theta1;
      G.k__LL  = dd.kappa0.d_theta0_theta0;
      G.k__LR  = dd.kappa0.d_theta0_theta1;
      G.k__RR  = dd.kappa0.d_theta1_theta1;
      G.dk__LL = dd.dkappa.d_theta0_theta0;
      G.dk__LR = dd.dkappa.d_theta0_theta1;
      G.dk__RR = dd.dkappa.d_theta1_theta1;
      // A = dk L^2: A_ab = dk_ab L^2 + 2 L (dk_a L_b + dk_b L_a) + 2 dk (L_a L_b + L L_ab)
      auto A2 = [&](real_type dka, real_type dkb, real_type dkab, real_type La, real_type Lb, real_type Lab) {
        return dkab * L * L + 2 * L * (dka * Lb + dkb * La) + 2 * dk * (La * Lb + L * Lab);
      };
      // B = k L: B_ab = k_ab L + k_a L_b + k_b L_a + k L_ab
      auto B2 = [&](real_type ka, real_type kb, real_type kab, real_type La, real_type Lb, real_type Lab) {
        return kab * L + ka * Lb + kb * La + k * Lab;
      };
      G.A__LL = A2(G.dk__L, G.dk__L, G.dk__LL, G.L__L, G.L__L, G.L__LL);
      G.A__LR = A2(G.dk__L, G.dk__R, G.dk__LR, G.L__L, G.L__R, G.L__LR);
      G.A__RR = A2(G.dk__R, G.dk__R, G.dk__RR, G.L__R, G.L__R, G.L__RR);
      G.B__LL = B2(G.k__L, G.k__L, G.k__LL, G.L__L, G.L__L, G.L__LL);
      G.B__LR = B2(G.k__L, G.k__R, G.k__LR, G.L__L, G.L__R, G.L__LR);
      G.B__RR = B2(G.k__R, G.k__R, G.k__RR, G.L__R, G.L__R, G.L__RR);
    }

  }  // namespace

  // -- BaseCurve ------------------------------------------------------------------------------------------------------

  BaseCurve::BaseCurve(std::string_view name)
      : m_name(name) {}

  std::string_view BaseCurve::name() const {
    return m_name;
  }

  std::string_view BaseCurve::type_name() const {
    return to_string(type());
  }

  real_type BaseCurve::length_SAE(real_type offs) const {
    return length_ISO(-offs);
  }

  void BaseCurve::bbox_SAE(real_type offs, real_type &xmin, real_type &ymin, real_type &xmax, real_type &ymax) const {
    bbox_ISO(-offs, xmin, ymin, xmax, ymax);
  }

  real_type BaseCurve::x_begin_ISO(real_type offs) const {
    return X_ISO(0, offs);
  }

  real_type BaseCurve::y_begin_ISO(real_type offs) const {
    return Y_ISO(0, offs);
  }

  real_type BaseCurve::x_end_ISO(real_type offs) const {
    return X_ISO(length(), offs);
  }

  real_type BaseCurve::y_end_ISO(real_type offs) const {
    return Y_ISO(length(), offs);
  }

  real_type BaseCurve::x_begin_SAE(real_type offs) const {
    return x_begin_ISO(-offs);
  }

  real_type BaseCurve::y_begin_SAE(real_type offs) const {
    return y_begin_ISO(-offs);
  }

  real_type BaseCurve::x_end_SAE(real_type offs) const {
    return x_end_ISO(-offs);
  }

  real_type BaseCurve::y_end_SAE(real_type offs) const {
    return y_end_ISO(-offs);
  }

  real_type BaseCurve::tx_begin() const {
    return std::cos(theta_begin());
  }

  real_type BaseCurve::ty_begin() const {
    return std::sin(theta_begin());
  }

  real_type BaseCurve::tx_end() const {
    return std::cos(theta_end());
  }

  real_type BaseCurve::ty_end() const {
    return std::sin(theta_end());
  }

  real_type BaseCurve::nx_begin_ISO() const {
    return -ty_begin();
  }

  real_type BaseCurve::ny_begin_ISO() const {
    return tx_begin();
  }

  real_type BaseCurve::nx_end_ISO() const {
    return -ty_end();
  }

  real_type BaseCurve::ny_end_ISO() const {
    return tx_end();
  }

  real_type BaseCurve::nx_begin_SAE() const {
    return ty_begin();
  }

  real_type BaseCurve::ny_begin_SAE() const {
    return -tx_begin();
  }

  real_type BaseCurve::nx_end_SAE() const {
    return ty_end();
  }

  real_type BaseCurve::ny_end_SAE() const {
    return -tx_end();
  }

  real_type BaseCurve::kappa(real_type s) const {
    return theta_D(s);
  }

  real_type BaseCurve::kappa_D(real_type s) const {
    return theta_DD(s);
  }

  real_type BaseCurve::kappa_DD(real_type s) const {
    return theta_DDD(s);
  }

  // The tangent T = (cos theta, sin theta) and its derivatives, with T' = k N, N = (-sin theta, cos theta), N' = -k T
  // and k'' = 0: T'' = k' N - k^2 T, T''' = -3 k k' T - k^3 N.

  real_type BaseCurve::tx(real_type s) const {
    return std::cos(theta(s));
  }

  real_type BaseCurve::ty(real_type s) const {
    return std::sin(theta(s));
  }

  real_type BaseCurve::tx_D(real_type s) const {
    return -std::sin(theta(s)) * theta_D(s);
  }

  real_type BaseCurve::ty_D(real_type s) const {
    return std::cos(theta(s)) * theta_D(s);
  }

  real_type BaseCurve::tx_DD(real_type s) const {
    const real_type th = theta(s), k = theta_D(s), dk = theta_DD(s);
    return -std::sin(th) * dk - k * k * std::cos(th);
  }

  real_type BaseCurve::ty_DD(real_type s) const {
    const real_type th = theta(s), k = theta_D(s), dk = theta_DD(s);
    return std::cos(th) * dk - k * k * std::sin(th);
  }

  real_type BaseCurve::tx_DDD(real_type s) const {
    const real_type th = theta(s), k = theta_D(s), dk = theta_DD(s);
    return -3 * k * dk * std::cos(th) + k * k * k * std::sin(th);
  }

  real_type BaseCurve::ty_DDD(real_type s) const {
    const real_type th = theta(s), k = theta_D(s), dk = theta_DD(s);
    return -3 * k * dk * std::sin(th) - k * k * k * std::cos(th);
  }

  real_type BaseCurve::nx_ISO(real_type s) const {
    return -ty(s);
  }

  real_type BaseCurve::nx_ISO_D(real_type s) const {
    return -ty_D(s);
  }

  real_type BaseCurve::nx_ISO_DD(real_type s) const {
    return -ty_DD(s);
  }

  real_type BaseCurve::nx_ISO_DDD(real_type s) const {
    return -ty_DDD(s);
  }

  real_type BaseCurve::ny_ISO(real_type s) const {
    return tx(s);
  }

  real_type BaseCurve::ny_ISO_D(real_type s) const {
    return tx_D(s);
  }

  real_type BaseCurve::ny_ISO_DD(real_type s) const {
    return tx_DD(s);
  }

  real_type BaseCurve::ny_ISO_DDD(real_type s) const {
    return tx_DDD(s);
  }

  real_type BaseCurve::nx_SAE(real_type s) const {
    return ty(s);
  }

  real_type BaseCurve::nx_SAE_D(real_type s) const {
    return ty_D(s);
  }

  real_type BaseCurve::nx_SAE_DD(real_type s) const {
    return ty_DD(s);
  }

  real_type BaseCurve::nx_SAE_DDD(real_type s) const {
    return ty_DDD(s);
  }

  real_type BaseCurve::ny_SAE(real_type s) const {
    return -tx(s);
  }

  real_type BaseCurve::ny_SAE_D(real_type s) const {
    return -tx_D(s);
  }

  real_type BaseCurve::ny_SAE_DD(real_type s) const {
    return -tx_DD(s);
  }

  real_type BaseCurve::ny_SAE_DDD(real_type s) const {
    return -tx_DDD(s);
  }

  void BaseCurve::tg(real_type s, real_type &tg_x, real_type &tg_y) const {
    tg_x = tx(s);
    tg_y = ty(s);
  }

  void BaseCurve::tg_D(real_type s, real_type &tg_x_D, real_type &tg_y_D) const {
    tg_x_D = tx_D(s);
    tg_y_D = ty_D(s);
  }

  void BaseCurve::tg_DD(real_type s, real_type &tg_x_DD, real_type &tg_y_DD) const {
    tg_x_DD = tx_DD(s);
    tg_y_DD = ty_DD(s);
  }

  void BaseCurve::tg_DDD(real_type s, real_type &tg_x_DDD, real_type &tg_y_DDD) const {
    tg_x_DDD = tx_DDD(s);
    tg_y_DDD = ty_DDD(s);
  }

  void BaseCurve::nor_ISO(real_type s, real_type &nx, real_type &ny) const {
    nx = nx_ISO(s);
    ny = ny_ISO(s);
  }

  void BaseCurve::nor_ISO_D(real_type s, real_type &nx_D, real_type &ny_D) const {
    nx_D = nx_ISO_D(s);
    ny_D = ny_ISO_D(s);
  }

  void BaseCurve::nor_ISO_DD(real_type s, real_type &nx_DD, real_type &ny_DD) const {
    nx_DD = nx_ISO_DD(s);
    ny_DD = ny_ISO_DD(s);
  }

  void BaseCurve::nor_ISO_DDD(real_type s, real_type &nx_DDD, real_type &ny_DDD) const {
    nx_DDD = nx_ISO_DDD(s);
    ny_DDD = ny_ISO_DDD(s);
  }

  void BaseCurve::nor_SAE(real_type s, real_type &nx, real_type &ny) const {
    nx = nx_SAE(s);
    ny = ny_SAE(s);
  }

  void BaseCurve::nor_SAE_D(real_type s, real_type &nx_D, real_type &ny_D) const {
    nx_D = nx_SAE_D(s);
    ny_D = ny_SAE_D(s);
  }

  void BaseCurve::nor_SAE_DD(real_type s, real_type &nx_DD, real_type &ny_DD) const {
    nx_DD = nx_SAE_DD(s);
    ny_DD = ny_SAE_DD(s);
  }

  void BaseCurve::nor_SAE_DDD(real_type s, real_type &nx_DDD, real_type &ny_DDD) const {
    nx_DDD = nx_SAE_DDD(s);
    ny_DDD = ny_SAE_DDD(s);
  }

  void BaseCurve::evaluate(real_type s, real_type &th, real_type &k, real_type &x, real_type &y) const {
    evaluate_ISO(s, 0, th, k, x, y);
  }

  void BaseCurve::evaluate_SAE(real_type s, real_type offs, real_type &th, real_type &k, real_type &x, real_type &y)
      const {
    evaluate_ISO(s, -offs, th, k, x, y);
  }

  real_type BaseCurve::X(real_type s) const {
    real_type x, y;
    eval(s, x, y);
    return x;
  }

  real_type BaseCurve::Y(real_type s) const {
    real_type x, y;
    eval(s, x, y);
    return y;
  }

  real_type BaseCurve::X_D(real_type s) const {
    real_type x, y;
    eval_D(s, x, y);
    return x;
  }

  real_type BaseCurve::Y_D(real_type s) const {
    real_type x, y;
    eval_D(s, x, y);
    return y;
  }

  real_type BaseCurve::X_DD(real_type s) const {
    real_type x, y;
    eval_DD(s, x, y);
    return x;
  }

  real_type BaseCurve::Y_DD(real_type s) const {
    real_type x, y;
    eval_DD(s, x, y);
    return y;
  }

  real_type BaseCurve::X_DDD(real_type s) const {
    real_type x, y;
    eval_DDD(s, x, y);
    return x;
  }

  real_type BaseCurve::Y_DDD(real_type s) const {
    real_type x, y;
    eval_DDD(s, x, y);
    return y;
  }

  real_type BaseCurve::X_ISO(real_type s, real_type offs) const {
    real_type x, y;
    eval_ISO(s, offs, x, y);
    return x;
  }

  real_type BaseCurve::Y_ISO(real_type s, real_type offs) const {
    real_type x, y;
    eval_ISO(s, offs, x, y);
    return y;
  }

  real_type BaseCurve::X_ISO_D(real_type s, real_type offs) const {
    real_type x, y;
    eval_ISO_D(s, offs, x, y);
    return x;
  }

  real_type BaseCurve::Y_ISO_D(real_type s, real_type offs) const {
    real_type x, y;
    eval_ISO_D(s, offs, x, y);
    return y;
  }

  real_type BaseCurve::X_ISO_DD(real_type s, real_type offs) const {
    real_type x, y;
    eval_ISO_DD(s, offs, x, y);
    return x;
  }

  real_type BaseCurve::Y_ISO_DD(real_type s, real_type offs) const {
    real_type x, y;
    eval_ISO_DD(s, offs, x, y);
    return y;
  }

  real_type BaseCurve::X_ISO_DDD(real_type s, real_type offs) const {
    real_type x, y;
    eval_ISO_DDD(s, offs, x, y);
    return x;
  }

  real_type BaseCurve::Y_ISO_DDD(real_type s, real_type offs) const {
    real_type x, y;
    eval_ISO_DDD(s, offs, x, y);
    return y;
  }

  real_type BaseCurve::X_SAE(real_type s, real_type offs) const {
    return X_ISO(s, -offs);
  }

  real_type BaseCurve::Y_SAE(real_type s, real_type offs) const {
    return Y_ISO(s, -offs);
  }

  real_type BaseCurve::X_SAE_D(real_type s, real_type offs) const {
    return X_ISO_D(s, -offs);
  }

  real_type BaseCurve::Y_SAE_D(real_type s, real_type offs) const {
    return Y_ISO_D(s, -offs);
  }

  real_type BaseCurve::X_SAE_DD(real_type s, real_type offs) const {
    return X_ISO_DD(s, -offs);
  }

  real_type BaseCurve::Y_SAE_DD(real_type s, real_type offs) const {
    return Y_ISO_DD(s, -offs);
  }

  real_type BaseCurve::X_SAE_DDD(real_type s, real_type offs) const {
    return X_ISO_DDD(s, -offs);
  }

  real_type BaseCurve::Y_SAE_DDD(real_type s, real_type offs) const {
    return Y_ISO_DDD(s, -offs);
  }

  void BaseCurve::eval_SAE(real_type s, real_type offs, real_type &x, real_type &y) const {
    eval_ISO(s, -offs, x, y);
  }

  void BaseCurve::eval_SAE_D(real_type s, real_type offs, real_type &x_D, real_type &y_D) const {
    eval_ISO_D(s, -offs, x_D, y_D);
  }

  void BaseCurve::eval_SAE_DD(real_type s, real_type offs, real_type &x_DD, real_type &y_DD) const {
    eval_ISO_DD(s, -offs, x_DD, y_DD);
  }

  void BaseCurve::eval_SAE_DDD(real_type s, real_type offs, real_type &x_DDD, real_type &y_DDD) const {
    eval_ISO_DDD(s, -offs, x_DDD, y_DDD);
  }

  bool BaseCurve::collision(const BaseCurve *pC) const {
    return collision_ISO(0, pC, 0);
  }

  bool BaseCurve::collision_ISO(real_type offs, const BaseCurve *pC, real_type offs_C) const {
    if (pC == nullptr) {
      throw std::runtime_error("collision with a null curve");
    }
    return collides(curve_impl(), list_impl(), offs, pC->curve_impl(), pC->list_impl(), offs_C);
  }

  bool BaseCurve::collision_SAE(real_type offs, const BaseCurve *pC, real_type offs_C) const {
    return collision_ISO(-offs, pC, -offs_C);
  }

  void BaseCurve::intersect(const BaseCurve *pC, IntersectList &ilist) const {
    intersect_ISO(0, pC, 0, ilist);
  }

  void BaseCurve::intersect_ISO(real_type offs, const BaseCurve *pC, real_type offs_C, IntersectList &ilist) const {
    if (pC == nullptr) {
      throw std::runtime_error("intersection with a null curve");
    }
    append(intersections(curve_impl(), list_impl(), offs, pC->curve_impl(), pC->list_impl(), offs_C), ilist);
  }

  void BaseCurve::intersect_SAE(real_type offs, const BaseCurve *pC, real_type offs_C, IntersectList &ilist) const {
    intersect_ISO(-offs, pC, -offs_C, ilist);
  }

  integer BaseCurve::closest_point_SAE(real_type qx,
                                       real_type qy,
                                       real_type &x,
                                       real_type &y,
                                       real_type &s,
                                       real_type &t,
                                       real_type &dst) const {
    const integer res = closest_point_ISO(qx, qy, x, y, s, t, dst);
    t                 = -t;
    return res;
  }

  integer BaseCurve::closest_point_SAE(real_type qx,
                                       real_type qy,
                                       real_type offs,
                                       real_type &x,
                                       real_type &y,
                                       real_type &s,
                                       real_type &t,
                                       real_type &dst) const {
    const integer res = closest_point_ISO(qx, qy, -offs, x, y, s, t, dst);
    t                 = -t;
    return res;
  }

  real_type BaseCurve::distance(real_type qx, real_type qy) const {
    return distance_ISO(qx, qy, 0);
  }

  real_type BaseCurve::distance_ISO(real_type qx, real_type qy, real_type offs) const {
    real_type x, y, s, t, dst;
    closest_point_ISO(qx, qy, offs, x, y, s, t, dst);
    return dst;
  }

  real_type BaseCurve::distance_SAE(real_type qx, real_type qy, real_type offs) const {
    return distance_ISO(qx, qy, -offs);
  }

  bool BaseCurve::findST_ISO(real_type x, real_type y, real_type &s, real_type &t) const {
    real_type X, Y, dst;
    closest_point_ISO(x, y, X, Y, s, t, dst);
    return true;
  }

  bool BaseCurve::findST_SAE(real_type x, real_type y, real_type &s, real_type &t) const {
    real_type X, Y, dst;
    closest_point_SAE(x, y, X, Y, s, t, dst);
    return true;
  }

  const clothoids::ClothoidCurve *BaseCurve::curve_impl() const noexcept {
    return nullptr;
  }

  const clothoids::ClothoidList *BaseCurve::list_impl() const noexcept {
    return nullptr;
  }

  // -- Intersections of two curves ------------------------------------------------------------------------------------

  bool collision(const BaseCurve *pC1, const BaseCurve *pC2) {
    return pC1->collision(pC2);
  }

  bool collision_ISO(const BaseCurve *pC1, real_type offs_C1, const BaseCurve *pC2, real_type offs_C2) {
    return pC1->collision_ISO(offs_C1, pC2, offs_C2);
  }

  bool collision_SAE(const BaseCurve *pC1, real_type offs_C1, const BaseCurve *pC2, real_type offs_C2) {
    return pC1->collision_SAE(offs_C1, pC2, offs_C2);
  }

  bool collision(const BaseCurve *pC1, real_type offs_C1, const BaseCurve *pC2, real_type offs_C2) {
    return use_sae ? collision_SAE(pC1, offs_C1, pC2, offs_C2) : collision_ISO(pC1, offs_C1, pC2, offs_C2);
  }

  void intersect(const BaseCurve *pC1, const BaseCurve *pC2, IntersectList &ilist) {
    pC1->intersect(pC2, ilist);
  }

  void intersect_ISO(const BaseCurve *pC1,
                     real_type offs_C1,
                     const BaseCurve *pC2,
                     real_type offs_C2,
                     IntersectList &ilist) {
    pC1->intersect_ISO(offs_C1, pC2, offs_C2, ilist);
  }

  void intersect_SAE(const BaseCurve *pC1,
                     real_type offs_C1,
                     const BaseCurve *pC2,
                     real_type offs_C2,
                     IntersectList &ilist) {
    pC1->intersect_SAE(offs_C1, pC2, offs_C2, ilist);
  }

  void intersect(const BaseCurve *pC1,
                 real_type offs_C1,
                 const BaseCurve *pC2,
                 real_type offs_C2,
                 IntersectList &ilist) {
    if (use_sae) {
      intersect_SAE(pC1, offs_C1, pC2, offs_C2, ilist);
    } else {
      intersect_ISO(pC1, offs_C1, pC2, offs_C2, ilist);
    }
  }

  // -- CurveAdapter ---------------------------------------------------------------------------------------------------

  namespace detail {

    template <typename Impl>
    inline constexpr bool is_list = std::is_same_v<Impl, clothoids::ClothoidList>;

    template <typename Impl>
    CurveAdapter<Impl>::CurveAdapter(std::string_view name)
        : BaseCurve(name) {}

    template <typename Impl>
    CurveType CurveAdapter<Impl>::type() const {
      return is_list<Impl> ? CurveType::CLOTHOID_LIST : CurveType::CLOTHOID;
    }

    template <typename Impl>
    real_type CurveAdapter<Impl>::length() const {
      return m_impl.length();
    }

    template <typename Impl>
    real_type CurveAdapter<Impl>::length_ISO(real_type offs) const {
      return m_impl.length(offs);
    }

    template <typename Impl>
    void CurveAdapter<Impl>::bbox(real_type &xmin, real_type &ymin, real_type &xmax, real_type &ymax) const {
      bbox_ISO(0, xmin, ymin, xmax, ymax);
    }

    template <typename Impl>
    void CurveAdapter<Impl>::bbox_ISO(real_type offs,
                                      real_type &xmin,
                                      real_type &ymin,
                                      real_type &xmax,
                                      real_type &ymax) const {
      if constexpr (is_list<Impl>) {
        if (m_impl.empty()) {
          throw std::runtime_error("bbox of an empty list");
        }
      }
      const BoundingBox b = m_impl.bounding_box(offs);
      xmin                = b.x_min;
      ymin                = b.y_min;
      xmax                = b.x_max;
      ymax                = b.y_max;
    }

    template <typename Impl>
    real_type CurveAdapter<Impl>::theta_begin() const {
      return m_impl.theta_begin();
    }

    template <typename Impl>
    real_type CurveAdapter<Impl>::theta_end() const {
      return m_impl.theta_end();
    }

    template <typename Impl>
    real_type CurveAdapter<Impl>::kappa_begin() const {
      return m_impl.kappa_begin();
    }

    template <typename Impl>
    real_type CurveAdapter<Impl>::kappa_end() const {
      return m_impl.kappa_end();
    }

    template <typename Impl>
    real_type CurveAdapter<Impl>::x_begin() const {
      return m_impl.x_begin();
    }

    template <typename Impl>
    real_type CurveAdapter<Impl>::y_begin() const {
      return m_impl.y_begin();
    }

    template <typename Impl>
    real_type CurveAdapter<Impl>::x_end() const {
      return m_impl.x_end();
    }

    template <typename Impl>
    real_type CurveAdapter<Impl>::y_end() const {
      return m_impl.y_end();
    }

    template <typename Impl>
    real_type CurveAdapter<Impl>::theta(real_type s) const {
      return m_impl.theta(s);
    }

    template <typename Impl>
    real_type CurveAdapter<Impl>::theta_D(real_type s) const {
      return m_impl.kappa(s);
    }

    template <typename Impl>
    real_type CurveAdapter<Impl>::theta_DD(real_type s) const {
      return m_impl.kappa_D(s);
    }

    template <typename Impl>
    real_type CurveAdapter<Impl>::theta_DDD(real_type) const {
      return 0;
    }

    template <typename Impl>
    void CurveAdapter<Impl>::evaluate_ISO(real_type s,
                                          real_type offs,
                                          real_type &th,
                                          real_type &k,
                                          real_type &x,
                                          real_type &y) const {
      const CurveState q = m_impl.state(s, offs);
      th                 = q.theta;
      k                  = q.kappa;
      x                  = q.x;
      y                  = q.y;
    }

    template <typename Impl>
    void CurveAdapter<Impl>::eval(real_type s, real_type &x, real_type &y) const {
      const Vec2 p = m_impl.eval(s);
      x            = p.x;
      y            = p.y;
    }

    template <typename Impl>
    void CurveAdapter<Impl>::eval_D(real_type s, real_type &x_D, real_type &y_D) const {
      const Vec2 p = m_impl.eval_D(s);
      x_D          = p.x;
      y_D          = p.y;
    }

    template <typename Impl>
    void CurveAdapter<Impl>::eval_DD(real_type s, real_type &x_DD, real_type &y_DD) const {
      const Vec2 p = m_impl.eval_DD(s);
      x_DD         = p.x;
      y_DD         = p.y;
    }

    template <typename Impl>
    void CurveAdapter<Impl>::eval_DDD(real_type s, real_type &x_DDD, real_type &y_DDD) const {
      const Vec2 p = m_impl.eval_DDD(s);
      x_DDD        = p.x;
      y_DDD        = p.y;
    }

    template <typename Impl>
    void CurveAdapter<Impl>::eval_ISO(real_type s, real_type offs, real_type &x, real_type &y) const {
      const Vec2 p = m_impl.eval(s, offs);
      x            = p.x;
      y            = p.y;
    }

    template <typename Impl>
    void CurveAdapter<Impl>::eval_ISO_D(real_type s, real_type offs, real_type &x_D, real_type &y_D) const {
      const Vec2 p = m_impl.eval_D(s, offs);
      x_D          = p.x;
      y_D          = p.y;
    }

    template <typename Impl>
    void CurveAdapter<Impl>::eval_ISO_DD(real_type s, real_type offs, real_type &x_DD, real_type &y_DD) const {
      const Vec2 p = m_impl.eval_DD(s, offs);
      x_DD         = p.x;
      y_DD         = p.y;
    }

    template <typename Impl>
    void CurveAdapter<Impl>::eval_ISO_DDD(real_type s, real_type offs, real_type &x_DDD, real_type &y_DDD) const {
      const Vec2 p = m_impl.eval_DDD(s, offs);
      x_DDD        = p.x;
      y_DDD        = p.y;
    }

    template <typename Impl>
    void CurveAdapter<Impl>::translate(real_type tx, real_type ty) {
      m_impl.translate(tx, ty);
    }

    template <typename Impl>
    void CurveAdapter<Impl>::rotate(real_type angle, real_type cx, real_type cy) {
      m_impl.rotate(angle, cx, cy);
    }

    template <typename Impl>
    void CurveAdapter<Impl>::scale(real_type sc) {
      m_impl.scale(sc);
    }

    template <typename Impl>
    void CurveAdapter<Impl>::reverse() {
      m_impl.reverse();
    }

    template <typename Impl>
    void CurveAdapter<Impl>::change_origin(real_type newx0, real_type newy0) {
      m_impl.change_origin(newx0, newy0);
    }

    template <typename Impl>
    void CurveAdapter<Impl>::trim(real_type s_begin, real_type s_end) {
      if constexpr (is_list<Impl>) {
        check("trim", m_impl.trim(s_begin, s_end));
      } else {
        if (!(s_begin < s_end)) {
          throw std::runtime_error("trim: s_begin must be < s_end");
        }
        m_impl.trim(s_begin, s_end);
      }
    }

    template <typename Impl>
    integer CurveAdapter<Impl>::closest_point_ISO(real_type qx,
                                                  real_type qy,
                                                  real_type &x,
                                                  real_type &y,
                                                  real_type &s,
                                                  real_type &t,
                                                  real_type &dst) const {
      return closest_point_ISO(qx, qy, 0, x, y, s, t, dst);
    }

    template <typename Impl>
    integer CurveAdapter<Impl>::closest_point_ISO(real_type qx,
                                                  real_type qy,
                                                  real_type offs,
                                                  real_type &x,
                                                  real_type &y,
                                                  real_type &s,
                                                  real_type &t,
                                                  real_type &dst) const {
      if constexpr (is_list<Impl>) {
        if (m_impl.empty()) {
          throw std::runtime_error("closest_point_ISO on an empty list");
        }
      }
      const ClosestPoint p = m_impl.closest_point(qx, qy, offs);
      x                    = p.point.x;
      y                    = p.point.y;
      s                    = p.s;
      t                    = p.t;
      dst                  = p.distance;
      if constexpr (is_list<Impl>) {
        const auto seg = static_cast<integer>(p.segment);
        return p.orthogonal ? seg : -(seg + 1);
      } else {
        return p.orthogonal ? 1 : -1;
      }
    }

    template <typename Impl>
    void CurveAdapter<Impl>::info(std::ostream &stream) const {
      stream << to_string(type()) << ' ' << name() << ": length " << length() << ", from (" << x_begin() << ", "
             << y_begin() << ") angle " << theta_begin() << " to (" << x_end() << ", " << y_end() << ") angle "
             << theta_end() << '\n';
    }

    template <typename Impl>
    const Impl &CurveAdapter<Impl>::impl() const noexcept {
      return m_impl;
    }

    template <typename Impl>
    Impl &CurveAdapter<Impl>::impl() noexcept {
      return m_impl;
    }

    template <typename Impl>
    const clothoids::ClothoidCurve *CurveAdapter<Impl>::curve_impl() const noexcept {
      if constexpr (is_list<Impl>) {
        return nullptr;
      } else {
        return &m_impl;
      }
    }

    template <typename Impl>
    const clothoids::ClothoidList *CurveAdapter<Impl>::list_impl() const noexcept {
      if constexpr (is_list<Impl>) {
        return &m_impl;
      } else {
        return nullptr;
      }
    }

    template class CurveAdapter<clothoids::ClothoidCurve>;
    template class CurveAdapter<clothoids::ClothoidList>;

  }  // namespace detail

  // -- ClothoidCurve --------------------------------------------------------------------------------------------------

  ClothoidCurve::ClothoidCurve(std::string_view name)
      : CurveAdapter(name) {}

  ClothoidCurve::ClothoidCurve(real_type x0,
                               real_type y0,
                               real_type theta0,
                               real_type k,
                               real_type dk,
                               real_type L,
                               std::string_view name)
      : CurveAdapter(name) {
    build(x0, y0, theta0, k, dk, L);
  }

  ClothoidCurve::ClothoidCurve(const real_type P0[],
                               real_type theta0,
                               const real_type P1[],
                               real_type theta1,
                               const std::string &name)
      : CurveAdapter(name) {
    build_G1(P0[0], P0[1], theta0, P1[0], P1[1], theta1);
  }

  void ClothoidCurve::copy(const ClothoidCurve &c) {
    m_impl = c.m_impl;
  }

  void ClothoidCurve::build(real_type x0, real_type y0, real_type theta0, real_type k, real_type dk, real_type L) {
    if (!(L >= 0)) {
      throw std::runtime_error("ClothoidCurve::build: the length must be >= 0");
    }
    m_impl = clothoids::ClothoidCurve({ x0, y0, theta0, k }, dk, L);
  }

  void ClothoidCurve::build(const ClothoidCurve &C) {
    copy(C);
  }

  int ClothoidCurve::build_G1(real_type x0,
                              real_type y0,
                              real_type theta0,
                              real_type x1,
                              real_type y1,
                              real_type theta1,
                              real_type tol) {
    const G1Result r = clothoids::build_G1({ x0, y0, theta0 },
                                           { x1, y1, theta1 },
                                           G1Options{ tol, G1Options{}.max_iterations });
    check("ClothoidCurve::build_G1", r.status);
    m_impl = r.curve;
    return std::max(r.iterations, 1);
  }

  int ClothoidCurve::build_G1_D(real_type x0,
                                real_type y0,
                                real_type theta0,
                                real_type x1,
                                real_type y1,
                                real_type theta1,
                                G2derivative &G,
                                real_type tol) {
    const G1ResultD r = clothoids::build_G1_D({ x0, y0, theta0 },
                                              { x1, y1, theta1 },
                                              G1Options{ tol, G1Options{}.max_iterations });
    check("ClothoidCurve::build_G1_D", r.status);
    m_impl = r.curve;
    first_derivatives(r.curve, r.derivatives, G);
    return std::max(r.iterations, 1);
  }

  int ClothoidCurve::build_G1_DD(real_type x0,
                                 real_type y0,
                                 real_type theta0,
                                 real_type x1,
                                 real_type y1,
                                 real_type theta1,
                                 G2derivative &G,
                                 real_type tol) {
    const G1ResultDD r = clothoids::build_G1_DD({ x0, y0, theta0 },
                                                { x1, y1, theta1 },
                                                G1Options{ tol, G1Options{}.max_iterations });
    check("ClothoidCurve::build_G1_DD", r.status);
    m_impl = r.curve;
    first_derivatives(r.curve, r.derivatives, G);
    second_derivatives(r.second_derivatives, G);
    return std::max(r.iterations, 1);
  }

  real_type ClothoidCurve::dkappa() const {
    return m_impl.dkappa();
  }

  real_type ClothoidCurve::theta_total_variation() const {
    return m_impl.theta_total_variation();
  }

  real_type ClothoidCurve::theta_min_max(real_type &thMin, real_type &thMax) const {
    const Interval r = m_impl.theta_range();
    thMin            = r.min;
    thMax            = r.max;
    return r.max - r.min;
  }

  real_type ClothoidCurve::delta_theta() const {
    return m_impl.theta_end() - m_impl.theta_begin();
  }

  real_type ClothoidCurve::curvature_min_max(real_type &kMin, real_type &kMax) const {
    const Interval r = m_impl.kappa_range();
    kMin             = r.min;
    kMax             = r.max;
    return r.max - r.min;
  }

  real_type ClothoidCurve::curvature_total_variation() const {
    return m_impl.kappa_total_variation();
  }

  real_type ClothoidCurve::integral_curvature2() const {
    return m_impl.integral_curvature2();
  }

  real_type ClothoidCurve::integral_jerk2() const {
    return m_impl.integral_jerk2();
  }

  real_type ClothoidCurve::integral_snap2() const {
    return m_impl.integral_snap2();
  }

  void ClothoidCurve::change_curvilinear_origin(real_type s0, real_type newL) {
    m_impl.change_curvilinear_origin(s0, newL);
  }

  void ClothoidCurve::optimized_sample_ISO(real_type offs,
                                           integer npts,
                                           real_type max_angle,
                                           std::vector<real_type> &s) const {
    if (npts < 1) {
      throw std::runtime_error("optimized_sample_ISO: npts must be positive");
    }
    const real_type max_length = m_impl.length() > 0 ? m_impl.length() / npts : 1;
    std::vector<real_type> out(static_cast<std::size_t>(npts) + 16);
    SampleResult r = m_impl.sample(max_angle, max_length, out, offs);
    if (r.status == Status::capacity_exceeded) {
      out.resize(r.count);
      r = m_impl.sample(max_angle, max_length, out, offs);
    }
    check("optimized_sample_ISO", r.status);
    s.assign(out.begin(), out.begin() + static_cast<std::ptrdiff_t>(r.count));
  }

  void ClothoidCurve::optimized_sample_SAE(real_type offs,
                                           integer npts,
                                           real_type max_angle,
                                           std::vector<real_type> &s) const {
    optimized_sample_ISO(-offs, npts, max_angle, s);
  }

  real_type ClothoidCurve::closest_point_by_sample(real_type ds,
                                                   real_type qx,
                                                   real_type qy,
                                                   real_type &X,
                                                   real_type &Y,
                                                   real_type &S) const {
    return by_sample(m_impl, ds, qx, qy, X, Y, S);
  }

  real_type ClothoidCurve::distance_by_sample(real_type ds, real_type qx, real_type qy, real_type &S) const {
    real_type X, Y;
    return closest_point_by_sample(ds, qx, qy, X, Y, S);
  }

  real_type ClothoidCurve::distance_by_sample(real_type ds, real_type qx, real_type qy) const {
    real_type S;
    return distance_by_sample(ds, qx, qy, S);
  }

  bool ClothoidCurve::collision(const ClothoidCurve &C) const {
    return m_impl.collision(C.m_impl);
  }

  bool ClothoidCurve::collision_ISO(real_type offs, const ClothoidCurve &C, real_type offs_C) const {
    return m_impl.collision(C.m_impl, offs, offs_C);
  }

  void ClothoidCurve::intersect(const ClothoidCurve &C, IntersectList &ilist) const {
    intersect_ISO(0, C, 0, ilist);
  }

  void ClothoidCurve::intersect_ISO(real_type offs,
                                    const ClothoidCurve &C,
                                    real_type offs_C,
                                    IntersectList &ilist) const {
    append(intersections(&m_impl, nullptr, offs, &C.m_impl, nullptr, offs_C), ilist);
  }

  std::string ClothoidCurve::info() const {
    std::ostringstream os;
    info(os);
    return os.str();
  }

  // -- ClothoidList ---------------------------------------------------------------------------------------------------

  ClothoidList::ClothoidList(std::string_view name)
      : CurveAdapter(name) {}

  ClothoidList::ClothoidList(const ClothoidCurve &c)
      : CurveAdapter(c.name()) {
    build(c);
  }

  ClothoidList::ClothoidList(const G2solve2arc &C, std::string_view name)
      : CurveAdapter(name) {
    build(C);
  }

  ClothoidList::ClothoidList(const G2solve3arc &C, std::string_view name)
      : CurveAdapter(name) {
    build(C);
  }

  ClothoidList::ClothoidList(const G2solveCLC &C, std::string_view name)
      : CurveAdapter(name) {
    build(C);
  }

  void ClothoidList::init() {
    m_impl.clear();
  }

  void ClothoidList::reserve(integer n) {
    check("ClothoidList::reserve", m_impl.reserve(count(n)));
  }

  void ClothoidList::copy(const ClothoidList &L) {
    check("ClothoidList::copy", m_impl.assign(L.m_impl));
  }

  void ClothoidList::build(const ClothoidCurve &c) {
    init();
    push_back(c);
  }

  void ClothoidList::build(const ClothoidList &L) {
    copy(L);
  }

  void ClothoidList::build(const G2solve2arc &C) {
    init();
    push_back(C);
  }

  void ClothoidList::build(const G2solve3arc &C) {
    init();
    push_back(C);
  }

  void ClothoidList::build(const G2solveCLC &C) {
    init();
    push_back(C);
  }

  bool ClothoidList::build(real_type x0,
                           real_type y0,
                           real_type theta0,
                           integer n,
                           const real_type s[],
                           const real_type kappa[]) {
    const std::size_t m = count(n);
    return ok(m_impl.build_from_curvature({ x0, y0, theta0 }, { s, m }, { kappa, m }));
  }

  bool ClothoidList::build(real_type x0,
                           real_type y0,
                           real_type theta0,
                           const std::vector<real_type> &s,
                           const std::vector<real_type> &kappa) {
    return ok(m_impl.build_from_curvature({ x0, y0, theta0 }, s, kappa));
  }

  bool ClothoidList::build_raw(integer n,
                               const real_type x[],
                               const real_type y[],
                               const real_type abscissa[],
                               const real_type theta[],
                               const real_type kappa[]) {
    const std::size_t m = count(n);
    return ok(m_impl.build_from_nodes({ x, m }, { y, m }, { abscissa, m }, { theta, m }, { kappa, m }));
  }

  bool ClothoidList::build_raw(const std::vector<real_type> &x,
                               const std::vector<real_type> &y,
                               const std::vector<real_type> &abscissa,
                               const std::vector<real_type> &theta,
                               const std::vector<real_type> &kappa) {
    return ok(m_impl.build_from_nodes(x, y, abscissa, theta, kappa));
  }

  void ClothoidList::push_back(const ClothoidCurve &c) {
    check("ClothoidList::push_back", m_impl.push_back(c.impl()));
  }

  void ClothoidList::push_back(const ClothoidList &c) {
    check("ClothoidList::push_back", m_impl.push_back(c.m_impl));
  }

  void ClothoidList::push_back(const G2solve2arc &c) {
    push_back(c.S0());
    push_back(c.S1());
  }

  void ClothoidList::push_back(const G2solve3arc &c) {
    push_back(c.S0());
    push_back(c.SM());
    push_back(c.S1());
  }

  void ClothoidList::push_back(const G2solveCLC &c) {
    push_back(c.S0());
    push_back(c.SM());
    push_back(c.S1());
  }

  void ClothoidList::push_back(real_type kappa0, real_type dkappa, real_type L) {
    if (m_impl.empty()) {
      throw std::runtime_error("ClothoidList::push_back: empty list");
    }
    check("ClothoidList::push_back", m_impl.push_back(kappa0, dkappa, L));
  }

  void ClothoidList::push_back(real_type x0,
                               real_type y0,
                               real_type theta0,
                               real_type kappa0,
                               real_type dkappa,
                               real_type L) {
    check("ClothoidList::push_back", m_impl.push_back(clothoids::ClothoidCurve({ x0, y0, theta0, kappa0 }, dkappa, L)));
  }

  void ClothoidList::push_back_G1(real_type x1, real_type y1, real_type theta1) {
    if (m_impl.empty()) {
      throw std::runtime_error("ClothoidList::push_back_G1: empty list");
    }
    check("ClothoidList::push_back_G1", m_impl.push_back_G1({ x1, y1, theta1 }));
  }

  void ClothoidList::push_back_G1(real_type x0,
                                  real_type y0,
                                  real_type theta0,
                                  real_type x1,
                                  real_type y1,
                                  real_type theta1) {
    check("ClothoidList::push_back_G1", m_impl.push_back_G1({ x0, y0, theta0 }, { x1, y1, theta1 }));
  }

  bool ClothoidList::is_closed() const {
    return m_impl.is_closed();
  }

  void ClothoidList::make_closed() {
    m_impl.make_closed();
  }

  void ClothoidList::make_open() {
    m_impl.make_open();
  }

  real_type ClothoidList::closure_gap_x() const {
    return x_end() - x_begin();
  }

  real_type ClothoidList::closure_gap_y() const {
    return y_end() - y_begin();
  }

  real_type ClothoidList::closure_gap_tx() const {
    return tx_end() - tx_begin();
  }

  real_type ClothoidList::closure_gap_ty() const {
    return ty_end() - ty_begin();
  }

  bool ClothoidList::closure_check(real_type tol_xy, real_type tol_tg) const {
    return std::abs(closure_gap_x()) < tol_xy && std::abs(closure_gap_y()) < tol_xy &&
           std::abs(closure_gap_tx()) < tol_tg && std::abs(closure_gap_ty()) < tol_tg;
  }

  bool ClothoidList::build_G1(integer n, const real_type x[], const real_type y[]) {
    const std::size_t m = count(n);
    return ok(m_impl.build_G1({ x, m }, { y, m }));
  }

  bool ClothoidList::build_G1(integer n, const real_type x[], const real_type y[], const real_type theta[]) {
    const std::size_t m = count(n);
    return ok(m_impl.build_G1({ x, m }, { y, m }, { theta, m }));
  }

  bool ClothoidList::build_G2(integer n,
                              const real_type x[],
                              const real_type y[],
                              real_type theta_init,
                              real_type kappa_init,
                              real_type theta_end,
                              real_type kappa_end) {
    const std::size_t m = count(n);
    return ok(m_impl.build_G2({ x, m }, { y, m }, { theta_init, kappa_init }, { theta_end, kappa_end }));
  }

  bool ClothoidList::build_G2(integer n,
                              const real_type x[],
                              const real_type y[],
                              real_type theta_init,
                              real_type theta_end) {
    const std::size_t m = count(n);
    return ok(m_impl.build_G2({ x, m }, { y, m }, theta_init, theta_end));
  }

  bool ClothoidList::build_G2_cyclic(integer n, const real_type x[], const real_type y[]) {
    const std::size_t m = count(n);
    return ok(m_impl.build_G2_cyclic({ x, m }, { y, m }));
  }

  ClothoidCurve ClothoidList::get(integer idx) const {
    if (idx < 0 || static_cast<std::size_t>(idx) >= m_impl.num_segments()) {
      throw std::runtime_error("ClothoidList::get: index out of range");
    }
    ClothoidCurve c(name());
    c.impl() = m_impl.segment(static_cast<std::size_t>(idx));
    return c;
  }

  ClothoidCurve ClothoidList::get_at_s(real_type s) const {
    return get(find_at_s(s));
  }

  std::vector<ClothoidCurve> ClothoidList::get_list() const {
    std::vector<ClothoidCurve> v;
    v.reserve(m_impl.num_segments());
    for (integer i = 0; i < num_segments(); ++i) {
      v.push_back(get(i));
    }
    return v;
  }

  integer ClothoidList::num_segments() const {
    return static_cast<integer>(m_impl.num_segments());
  }

  void ClothoidList::wrap_in_range(real_type &s) const {
    const real_type L = m_impl.length();
    if (L > 0) {
      s = std::fmod(s, L);
      if (s < 0) {
        s += L;
      }
    }
  }

  integer ClothoidList::find_at_s(real_type &s) const {
    if (m_impl.empty()) {
      throw std::runtime_error("ClothoidList::find_at_s: empty list");
    }
    s = m_impl.wrap(s);
    return static_cast<integer>(m_impl.find_segment(s));
  }

  real_type ClothoidList::segment_length(integer nseg) const {
    return get(nseg).length();
  }

  real_type ClothoidList::segment_length_ISO(integer nseg, real_type offs) const {
    return get(nseg).length_ISO(offs);
  }

  real_type ClothoidList::segment_length_SAE(integer nseg, real_type offs) const {
    return segment_length_ISO(nseg, -offs);
  }

  void ClothoidList::get_SK(real_type s[], real_type kappa[]) const {
    const std::size_t n = m_impl.num_segments();
    for (std::size_t i = 0; i < n; ++i) {
      s[i]     = m_impl.abscissae()[i];
      kappa[i] = m_impl.segment(i).kappa_begin();
    }
    if (n > 0) {
      s[n]     = m_impl.length();
      kappa[n] = m_impl.segment(n - 1).kappa_end();
    }
  }

  void ClothoidList::get_SK(std::vector<real_type> &s, std::vector<real_type> &kappa) const {
    s.resize(m_impl.num_segments() + 1);
    kappa.resize(m_impl.num_segments() + 1);
    get_SK(s.data(), kappa.data());
  }

  void ClothoidList::get_STK(real_type s[], real_type theta[], real_type kappa[]) const {
    get_SK(s, kappa);
    const std::size_t n = m_impl.num_segments();
    for (std::size_t i = 0; i < n; ++i) {
      theta[i] = m_impl.segment(i).theta_begin();
    }
    if (n > 0) {
      theta[n] = m_impl.segment(n - 1).theta_end();
    }
  }

  void ClothoidList::get_STK(std::vector<real_type> &s,
                             std::vector<real_type> &theta,
                             std::vector<real_type> &kappa) const {
    s.resize(m_impl.num_segments() + 1);
    theta.resize(m_impl.num_segments() + 1);
    kappa.resize(m_impl.num_segments() + 1);
    get_STK(s.data(), theta.data(), kappa.data());
  }

  void ClothoidList::get_XY(real_type x[], real_type y[]) const {
    const std::size_t n = m_impl.num_segments();
    for (std::size_t i = 0; i < n; ++i) {
      x[i] = m_impl.segment(i).x_begin();
      y[i] = m_impl.segment(i).y_begin();
    }
    if (n > 0) {
      x[n] = m_impl.segment(n - 1).x_end();
      y[n] = m_impl.segment(n - 1).y_end();
    }
  }

  void ClothoidList::get_delta_theta(real_type delta_theta[]) const {
    for (std::size_t i = 0; i + 1 < m_impl.num_segments(); ++i) {
      delta_theta[i] = m_impl.joint_gap(i).theta;
    }
  }

  void ClothoidList::get_delta_kappa(real_type deltaKappa[]) const {
    for (std::size_t i = 0; i + 1 < m_impl.num_segments(); ++i) {
      deltaKappa[i] = m_impl.joint_gap(i).kappa;
    }
  }

  void ClothoidList::trim(real_type s_begin, real_type s_end, ClothoidList &newCL) const {
    check("ClothoidList::trim", m_impl.trim(s_begin, s_end, newCL.m_impl));
  }

  real_type ClothoidList::closest_point_by_sample(real_type ds,
                                                  real_type qx,
                                                  real_type qy,
                                                  real_type &X,
                                                  real_type &Y,
                                                  real_type &S) const {
    return by_sample(m_impl, ds, qx, qy, X, Y, S);
  }

  integer ClothoidList::closest_segment(real_type qx, real_type qy) const {
    if (m_impl.empty()) {
      throw std::runtime_error("ClothoidList::closest_segment: empty list");
    }
    return static_cast<integer>(m_impl.closest_point(qx, qy).segment);
  }

  namespace {

    integer range_output(const ClosestPoint &p,
                         real_type &x,
                         real_type &y,
                         real_type &s,
                         real_type &t,
                         real_type &dst,
                         integer &icurve) {
      x      = p.point.x;
      y      = p.point.y;
      s      = p.s;
      t      = p.t;
      dst    = p.distance;
      icurve = static_cast<integer>(p.segment);
      return p.orthogonal ? 1 : -1;
    }

  }  // namespace

  integer ClothoidList::closest_point_in_range_ISO(real_type qx,
                                                   real_type qy,
                                                   integer icurve_begin,
                                                   integer icurve_end,
                                                   real_type &x,
                                                   real_type &y,
                                                   real_type &s,
                                                   real_type &t,
                                                   real_type &dst,
                                                   integer &icurve) const {
    const integer n = num_segments();
    if (n == 0) {
      throw std::runtime_error("ClothoidList::closest_point_in_range_ISO: empty list");
    }
    const auto first = static_cast<std::size_t>(((icurve_begin % n) + n) % n);
    const auto last  = static_cast<std::size_t>(((icurve_end % n) + n) % n);
    return range_output(m_impl.closest_point_in_range(qx, qy, first, last), x, y, s, t, dst, icurve);
  }

  integer ClothoidList::closest_point_in_range_SAE(real_type qx,
                                                   real_type qy,
                                                   integer icurve_begin,
                                                   integer icurve_end,
                                                   real_type &x,
                                                   real_type &y,
                                                   real_type &s,
                                                   real_type &t,
                                                   real_type &dst,
                                                   integer &icurve) const {
    const integer res = closest_point_in_range_ISO(qx, qy, icurve_begin, icurve_end, x, y, s, t, dst, icurve);
    t                 = -t;
    return res;
  }

  integer ClothoidList::closest_point_in_s_range_ISO(real_type qx,
                                                     real_type qy,
                                                     real_type s_begin,
                                                     real_type s_end,
                                                     real_type &x,
                                                     real_type &y,
                                                     real_type &s,
                                                     real_type &t,
                                                     real_type &dst,
                                                     integer &icurve) const {
    if (m_impl.empty()) {
      throw std::runtime_error("ClothoidList::closest_point_in_s_range_ISO: empty list");
    }
    return range_output(m_impl.closest_point_in_s_range(qx, qy, s_begin, s_end), x, y, s, t, dst, icurve);
  }

  integer ClothoidList::closest_point_in_s_range_SAE(real_type qx,
                                                     real_type qy,
                                                     real_type s_begin,
                                                     real_type s_end,
                                                     real_type &x,
                                                     real_type &y,
                                                     real_type &s,
                                                     real_type &t,
                                                     real_type &dst,
                                                     integer &icurve) const {
    const integer res = closest_point_in_s_range_ISO(qx, qy, s_begin, s_end, x, y, s, t, dst, icurve);
    t                 = -t;
    return res;
  }

  integer ClothoidList::findST1(real_type x, real_type y, real_type &s, real_type &t) const {
    return findST1(0, num_segments() - 1, x, y, s, t);
  }

  integer ClothoidList::findST1(integer ibegin, integer iend, real_type x, real_type y, real_type &s, real_type &t)
      const {
    if (ibegin < 0 || ibegin > iend || iend >= num_segments()) {
      throw std::runtime_error("ClothoidList::findST1: bad range of segments");
    }
    real_type X, Y, dst;
    integer icurve    = 0;
    const integer res = closest_point_in_range_ISO(x, y, ibegin, iend, X, Y, s, t, dst, icurve);
    return res > 0 ? icurve : -(1 + icurve);
  }

  bool ClothoidList::collision(const ClothoidList &CL) const {
    return m_impl.collision(CL.m_impl);
  }

  bool ClothoidList::collision_ISO(real_type offs, const ClothoidList &CL, real_type offs_C) const {
    return m_impl.collision(CL.m_impl, offs, offs_C);
  }

  void ClothoidList::intersect(const ClothoidList &CL, IntersectList &ilist) const {
    intersect_ISO(0, CL, 0, ilist);
  }

  void ClothoidList::intersect_ISO(real_type offs,
                                   const ClothoidList &CL,
                                   real_type offs_obj,
                                   IntersectList &ilist) const {
    append(m_impl.intersect(CL.m_impl, offs, offs_obj), ilist);
  }

  void ClothoidList::export_table(std::ostream &stream) const {
    check("ClothoidList::export_table", clothoids::export_table(stream, m_impl));
  }

  void ClothoidList::save(std::ostream &stream) const {
    check("ClothoidList::save", clothoids::save(stream, m_impl));
  }

  namespace {

    // The next line that is not empty or a comment, trimmed, as the original reads it.
    bool read_data_line(std::istream &stream, std::string &out) {
      for (std::string line; std::getline(stream, line);) {
        const auto first = line.find_first_not_of(" \t\r\n");
        if (first == std::string::npos || line[first] == '#') {
          continue;
        }
        const auto last = line.find_last_not_of(" \t\r\n");
        out             = line.substr(first, last - first + 1);
        return true;
      }
      return false;
    }

    // Exactly four numbers x y theta kappa.
    bool parse_state(const std::string &line, real_type v[4]) {
      std::istringstream iss(line);
      if (!(iss >> v[0] >> v[1] >> v[2] >> v[3])) {
        return false;
      }
      iss >> std::ws;
      return iss.eof();
    }

  }  // namespace

  void ClothoidList::load(std::istream &stream, real_type epsi, bool has_header) {
    init();
    if (!stream.good()) {
      throw std::runtime_error("ClothoidList::load: input stream is not valid");
    }
    std::size_t expected = 0;
    std::string line;
    if (has_header) {
      if (!read_data_line(stream, line) || line != "CLOTHOID_LIST") {
        throw std::runtime_error("ClothoidList::load: invalid file type, expected CLOTHOID_LIST");
      }
      long long n = 0;
      if (!read_data_line(stream, line) || !(std::istringstream(line) >> n) || n <= 0) {
        throw std::runtime_error("ClothoidList::load: invalid segment count");
      }
      expected = static_cast<std::size_t>(n);
    }
    std::size_t loaded = 0;
    while (!has_header || loaded < expected) {
      std::string line0, line1;
      real_type p0[4], p1[4];
      if (!read_data_line(stream, line0) || !read_data_line(stream, line1) || !parse_state(line0, p0) ||
          !parse_state(line1, p1)) {
        break;
      }
      ClothoidCurve c("ClothoidList::load");
      c.build_G1(p0[0], p0[1], p0[2], p1[0], p1[1], p1[2]);
      const real_type err = std::max(std::abs(p0[3] - c.kappa_begin()), std::abs(p1[3] - c.kappa_end())) * c.length();
      if (!(err < epsi)) {
        throw std::runtime_error("ClothoidList::load: curvature tolerance exceeded");
      }
      push_back(c);
      ++loaded;
    }
    if (has_header && loaded != expected) {
      throw std::runtime_error("ClothoidList::load: segment count mismatch");
    }
  }

  std::string ClothoidList::info() const {
    std::ostringstream os;
    info(os);
    return os.str();
  }

  // -- G2 Hermite solvers ---------------------------------------------------------------------------------------------

  namespace {

    void set_curve(ClothoidCurve &c, const clothoids::ClothoidCurve &v) {
      c.impl() = v;
    }

  }  // namespace

  int G2solve2arc::build(real_type x0,
                         real_type y0,
                         real_type theta0,
                         real_type kappa0,
                         real_type x1,
                         real_type y1,
                         real_type theta1,
                         real_type kappa1) {
    const G2Solution<2> r = build_G2_2clothoids({ x0, y0, theta0, kappa0 }, { x1, y1, theta1, kappa1 }, m_options);
    if (!r.ok()) {
      return -1;
    }
    set_curve(m_S0, r.segments[0]);
    set_curve(m_S1, r.segments[1]);
    return r.iterations;
  }

  void G2solve2arc::set_tolerance(real_type tol) {
    m_options.tolerance = tol;
  }

  void G2solve2arc::set_max_iter(integer miter) {
    m_options.max_iterations = miter;
  }

  const ClothoidCurve &G2solve2arc::S0() const {
    return m_S0;
  }

  const ClothoidCurve &G2solve2arc::S1() const {
    return m_S1;
  }

  int G2solveCLC::build(real_type x0,
                        real_type y0,
                        real_type theta0,
                        real_type kappa0,
                        real_type x1,
                        real_type y1,
                        real_type theta1,
                        real_type kappa1) {
    const G2Solution<3> r = build_G2_CLC({ x0, y0, theta0, kappa0 }, { x1, y1, theta1, kappa1 }, m_options);
    if (!r.ok()) {
      return -1;
    }
    set_curve(m_S0, r.segments[0]);
    set_curve(m_SM, r.segments[1]);
    set_curve(m_S1, r.segments[2]);
    return r.iterations;
  }

  void G2solveCLC::set_tolerance(real_type tol) {
    m_options.tolerance = tol;
  }

  void G2solveCLC::set_max_iter(integer miter) {
    m_options.max_iterations = miter;
  }

  const ClothoidCurve &G2solveCLC::S0() const {
    return m_S0;
  }

  const ClothoidCurve &G2solveCLC::SM() const {
    return m_SM;
  }

  const ClothoidCurve &G2solveCLC::S1() const {
    return m_S1;
  }

  void G2solve3arc::set_tolerance(real_type tol) {
    m_options.tolerance = tol;
  }

  void G2solve3arc::set_max_iter(integer miter) {
    m_options.max_iterations = miter;
  }

  void G2solve3arc::set(const G2Solution<3> &sol) {
    set_curve(m_S0, sol.segments[0]);
    set_curve(m_SM, sol.segments[1]);
    set_curve(m_S1, sol.segments[2]);
  }

  int G2solve3arc::build(real_type x0,
                         real_type y0,
                         real_type theta0,
                         real_type kappa0,
                         real_type x1,
                         real_type y1,
                         real_type theta1,
                         real_type kappa1,
                         real_type Dmax,
                         real_type dmax) {
    G2ThreeClothoidOptions options = m_options;
    options.max_angle_variation    = Dmax;
    options.max_angle_divergence   = dmax;
    const G2Solution<3> r = build_G2_3clothoids({ x0, y0, theta0, kappa0 }, { x1, y1, theta1, kappa1 }, options);
    if (!r.ok()) {
      return -1;
    }
    set(r);
    return r.iterations;
  }

  int G2solve3arc::build_fixed_length(real_type s0,
                                      real_type x0,
                                      real_type y0,
                                      real_type theta0,
                                      real_type kappa0,
                                      real_type s1,
                                      real_type x1,
                                      real_type y1,
                                      real_type theta1,
                                      real_type kappa1) {
    const G2Solution<3> r = build_G2_3clothoids_fixed_length(s0,
                                                             { x0, y0, theta0, kappa0 },
                                                             s1,
                                                             { x1, y1, theta1, kappa1 },
                                                             m_options);
    if (!r.ok()) {
      return -1;
    }
    set(r);
    return r.iterations;
  }

  const ClothoidCurve &G2solve3arc::S0() const {
    return m_S0;
  }

  const ClothoidCurve &G2solve3arc::S1() const {
    return m_S1;
  }

  const ClothoidCurve &G2solve3arc::SM() const {
    return m_SM;
  }

  clothoids::ClothoidList G2solve3arc::as_list() const {
    clothoids::ClothoidList L;
    check("G2solve3arc", L.push_back(m_S0.impl()));
    check("G2solve3arc", L.push_back(m_SM.impl()));
    check("G2solve3arc", L.push_back(m_S1.impl()));
    return L;
  }

  real_type G2solve3arc::total_length() const {
    return m_S0.length() + m_SM.length() + m_S1.length();
  }

  real_type G2solve3arc::theta_total_variation() const {
    return m_S0.theta_total_variation() + m_SM.theta_total_variation() + m_S1.theta_total_variation();
  }

  real_type G2solve3arc::curvature_total_variation() const {
    return m_S0.curvature_total_variation() + m_SM.curvature_total_variation() + m_S1.curvature_total_variation();
  }

  real_type G2solve3arc::integral_curvature2() const {
    return m_S0.integral_curvature2() + m_SM.integral_curvature2() + m_S1.integral_curvature2();
  }

  real_type G2solve3arc::integral_jerk2() const {
    return m_S0.integral_jerk2() + m_SM.integral_jerk2() + m_S1.integral_jerk2();
  }

  real_type G2solve3arc::integral_snap2() const {
    return m_S0.integral_snap2() + m_SM.integral_snap2() + m_S1.integral_snap2();
  }

  real_type G2solve3arc::theta_min_max(real_type &thMin, real_type &thMax) const {
    real_type a, b;
    m_S0.theta_min_max(thMin, thMax);
    m_SM.theta_min_max(a, b);
    thMin = std::min(thMin, a);
    thMax = std::max(thMax, b);
    m_S1.theta_min_max(a, b);
    thMin = std::min(thMin, a);
    thMax = std::max(thMax, b);
    return thMax - thMin;
  }

  real_type G2solve3arc::delta_theta() const {
    return m_S1.theta_end() - m_S0.theta_begin();
  }

  real_type G2solve3arc::curvature_min_max(real_type &kMin, real_type &kMax) const {
    real_type a, b;
    m_S0.curvature_min_max(kMin, kMax);
    m_SM.curvature_min_max(a, b);
    kMin = std::min(kMin, a);
    kMax = std::max(kMax, b);
    m_S1.curvature_min_max(a, b);
    kMin = std::min(kMin, a);
    kMax = std::max(kMax, b);
    return kMax - kMin;
  }

  real_type G2solve3arc::theta(real_type s) const {
    return as_list().theta(s);
  }

  real_type G2solve3arc::theta_D(real_type s) const {
    return as_list().kappa(s);
  }

  real_type G2solve3arc::theta_DD(real_type s) const {
    return as_list().kappa_D(s);
  }

  real_type G2solve3arc::theta_DDD(real_type) const {
    return 0;
  }

  real_type G2solve3arc::X(real_type s) const {
    return as_list().eval(s).x;
  }

  real_type G2solve3arc::Y(real_type s) const {
    return as_list().eval(s).y;
  }

  real_type G2solve3arc::x_begin() const {
    return m_S0.x_begin();
  }

  real_type G2solve3arc::y_begin() const {
    return m_S0.y_begin();
  }

  real_type G2solve3arc::kappa_begin() const {
    return m_S0.kappa_begin();
  }

  real_type G2solve3arc::theta_begin() const {
    return m_S0.theta_begin();
  }

  real_type G2solve3arc::x_end() const {
    return m_S1.x_end();
  }

  real_type G2solve3arc::y_end() const {
    return m_S1.y_end();
  }

  real_type G2solve3arc::kappa_end() const {
    return m_S1.kappa_end();
  }

  real_type G2solve3arc::theta_end() const {
    return m_S1.theta_end();
  }

  void G2solve3arc::eval(real_type s, real_type &theta, real_type &kappa, real_type &x, real_type &y) const {
    const CurveState q = as_list().state(s);
    theta              = q.theta;
    kappa              = q.kappa;
    x                  = q.x;
    y                  = q.y;
  }

  void G2solve3arc::eval(real_type s, real_type &x, real_type &y) const {
    const Vec2 p = as_list().eval(s);
    x            = p.x;
    y            = p.y;
  }

  void G2solve3arc::eval_D(real_type s, real_type &x_D, real_type &y_D) const {
    const Vec2 p = as_list().eval_D(s);
    x_D          = p.x;
    y_D          = p.y;
  }

  void G2solve3arc::eval_DD(real_type s, real_type &x_DD, real_type &y_DD) const {
    const Vec2 p = as_list().eval_DD(s);
    x_DD         = p.x;
    y_DD         = p.y;
  }

  void G2solve3arc::eval_DDD(real_type s, real_type &x_DDD, real_type &y_DDD) const {
    const Vec2 p = as_list().eval_DDD(s);
    x_DDD        = p.x;
    y_DDD        = p.y;
  }

  void G2solve3arc::eval_ISO(real_type s, real_type offs, real_type &x, real_type &y) const {
    const Vec2 p = as_list().eval(s, offs);
    x            = p.x;
    y            = p.y;
  }

  void G2solve3arc::eval_ISO_D(real_type s, real_type offs, real_type &x_D, real_type &y_D) const {
    const Vec2 p = as_list().eval_D(s, offs);
    x_D          = p.x;
    y_D          = p.y;
  }

  void G2solve3arc::eval_ISO_DD(real_type s, real_type offs, real_type &x_DD, real_type &y_DD) const {
    const Vec2 p = as_list().eval_DD(s, offs);
    x_DD         = p.x;
    y_DD         = p.y;
  }

  void G2solve3arc::eval_ISO_DDD(real_type s, real_type offs, real_type &x_DDD, real_type &y_DDD) const {
    const Vec2 p = as_list().eval_DDD(s, offs);
    x_DDD        = p.x;
    y_DDD        = p.y;
  }

  void G2solve3arc::rotate(real_type angle, real_type cx, real_type cy) {
    m_S0.rotate(angle, cx, cy);
    m_SM.rotate(angle, cx, cy);
    m_S1.rotate(angle, cx, cy);
  }

  void G2solve3arc::translate(real_type tx, real_type ty) {
    m_S0.translate(tx, ty);
    m_SM.translate(tx, ty);
    m_S1.translate(tx, ty);
  }

  void G2solve3arc::reverse() {
    std::swap(m_S0.impl(), m_S1.impl());
    m_S0.reverse();
    m_SM.reverse();
    m_S1.reverse();
  }

  // -- ClothoidSplineG2 -----------------------------------------------------------------------------------------------

  std::string_view to_string(TargetType t) {
    constexpr std::string_view names[] = { "P1", "P2", "P3", "P4", "P5", "P6", "P7", "P8", "P9" };
    return names[static_cast<std::size_t>(t)];
  }

  void ClothoidSplineG2::setP4() {
    m_tt = TargetType::P4;
  }

  void ClothoidSplineG2::setP5() {
    m_tt = TargetType::P5;
  }

  void ClothoidSplineG2::setP6() {
    m_tt = TargetType::P6;
  }

  void ClothoidSplineG2::setP7() {
    m_tt = TargetType::P7;
  }

  void ClothoidSplineG2::setP8() {
    m_tt = TargetType::P8;
  }

  void ClothoidSplineG2::setP9() {
    m_tt = TargetType::P9;
  }

  TargetType ClothoidSplineG2::get_target() const {
    return m_tt;
  }

  void ClothoidSplineG2::build(const real_type xvec[], const real_type yvec[], integer npts) {
    const std::size_t n = count(npts);
    m_x.assign(xvec, xvec + n);
    m_y.assign(yvec, yvec + n);
  }

  void ClothoidSplineG2::build(integer npts, const real_type xvec[], const real_type yvec[], real_type theta[]) {
    if (!build_PN(npts, xvec, yvec, theta, TargetType::P4)) {
      throw std::runtime_error("ClothoidSplineG2::build failed");
    }
  }

  bool ClothoidSplineG2::build_P1(integer npts,
                                  const real_type xvec[],
                                  const real_type yvec[],
                                  real_type theta[],
                                  real_type theta_init,
                                  real_type theta_end) {
    build(xvec, yvec, npts);
    m_tt                = TargetType::P1;
    const std::size_t n = m_x.size();
    std::vector<real_type> ws(spline_workspace_size(n));
    return spline_angles_G2(m_x, m_y, theta_init, theta_end, { theta, n }, ws).ok();
  }

  bool ClothoidSplineG2::build_P2(integer npts, const real_type xvec[], const real_type yvec[], real_type theta[]) {
    build(xvec, yvec, npts);
    m_tt                = TargetType::P2;
    const std::size_t n = m_x.size();
    std::vector<real_type> ws(spline_workspace_size(n));
    return spline_angles_G2_cyclic(m_x, m_y, { theta, n }, ws).ok();
  }

  bool ClothoidSplineG2::build_PN(integer npts,
                                  const real_type xvec[],
                                  const real_type yvec[],
                                  real_type theta[],
                                  TargetType tt) {
    build(xvec, yvec, npts);
    m_tt                = tt;
    const std::size_t n = m_x.size();
    if (n < 2) {
      return false;
    }
    std::vector<real_type> ws(spline_workspace_size(n));
    SplineTarget target{};
    switch (tt) {
      case TargetType::P1: {
        std::vector<real_type> guess(n);
        guess_spline_angles(m_x, m_y, guess);
        return spline_angles_G2(m_x, m_y, guess.front(), guess.back(), { theta, n }, ws).ok();
      }
      case TargetType::P2:
        return spline_angles_G2_cyclic(m_x, m_y, { theta, n }, ws).ok();
      case TargetType::P3:
        return false;
      case TargetType::P4:
        target = SplineTarget::min_end_dkappa;
        break;
      case TargetType::P5:
        target = SplineTarget::min_end_lengths;
        break;
      case TargetType::P6:
        target = SplineTarget::min_length;
        break;
      case TargetType::P7:
        target = SplineTarget::min_kappa2;
        break;
      case TargetType::P8:
        target = SplineTarget::min_dkappa2;
        break;
      case TargetType::P9:
        target = SplineTarget::min_jerk2;
        break;
    }
    return spline_angles_G2_optimal(m_x, m_y, target, { theta, n }, ws).ok();
  }

  integer ClothoidSplineG2::numPnts() const {
    return static_cast<integer>(m_x.size());
  }

  integer ClothoidSplineG2::numTheta() const {
    return numPnts();
  }

  integer ClothoidSplineG2::numConstraints() const {
    return m_tt == TargetType::P1 || m_tt == TargetType::P2 ? numPnts() : numPnts() - 2;
  }

  bool ClothoidSplineG2::objective(const real_type theta[], real_type &f) const {
    const std::size_t n = m_x.size();
    if (n < 2 || m_tt == TargetType::P1 || m_tt == TargetType::P2 || m_tt == TargetType::P3) {
      return false;
    }
    std::vector<clothoids::ClothoidCurve> c(n - 1);
    for (std::size_t j = 0; j + 1 < n; ++j) {
      const G1Result r = clothoids::build_G1({ m_x[j], m_y[j], theta[j] }, { m_x[j + 1], m_y[j + 1], theta[j + 1] });
      if (!r.ok()) {
        return false;
      }
      c[j] = r.curve;
    }
    f = 0;
    switch (m_tt) {
      case TargetType::P4:
        f = c.front().dkappa() * c.front().dkappa() + c.back().dkappa() * c.back().dkappa();
        break;
      case TargetType::P5:
        f = c.front().length() + c.back().length();
        break;
      case TargetType::P6:
        for (const auto &cj : c) {
          f += cj.length();
        }
        break;
      case TargetType::P7:
        for (const auto &cj : c) {
          f += cj.integral_curvature2();
        }
        break;
      case TargetType::P8:
        for (const auto &cj : c) {
          f += cj.length() * cj.dkappa() * cj.dkappa();
        }
        break;
      case TargetType::P9:
        for (const auto &cj : c) {
          f += cj.integral_jerk2();
        }
        break;
      default:
        return false;
    }
    return true;
  }

  void ClothoidSplineG2::guess(real_type theta_guess[], real_type theta_min[], real_type theta_max[]) const {
    const std::size_t n = m_x.size();
    std::vector<real_type> omega(n), len(n);
    xy_to_guess_angle(numPnts(), m_x.data(), m_y.data(), theta_guess, theta_min, theta_max, omega.data(), len.data());
  }

  std::string ClothoidSplineG2::info() const {
    std::ostringstream os;
    info(os);
    return os.str();
  }

  void ClothoidSplineG2::info(std::ostream &stream) const {
    stream << "ClothoidSplineG2: " << m_x.size() << " points, target " << to_string(m_tt) << '\n';
  }

}  // namespace clothoids::compat
