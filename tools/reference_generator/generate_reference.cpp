// Reference data generator.
//
// Links against the ORIGINAL library (https://github.com/ebertolazzi/Clothoids, branch Clothoids3.0) and writes a C++
// header with golden values that the unit tests of this project compare against. It is not part of the normal build:
// see tools/reference_generator/CMakeLists.txt.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "Clothoids.hh"
#include "clothoids/clothoids.hpp"
#include "clothoids/io.hpp"

namespace {

  using G2lib::real_type;

  constexpr real_type PI = 3.14159265358979323846264338328;

  FILE *out = nullptr;

  void emit_array(const char *name, const std::vector<real_type> &v) {
    std::fprintf(out, "inline constexpr double %s[] = {", name);
    for (std::size_t i = 0; i < v.size(); ++i)
      std::fprintf(out, "%s%.17g", i == 0 ? "" : ", ", v[i]);
    std::fprintf(out, "};\n");
  }

  void emit_curve(const G2lib::ClothoidCurve &c) {
    std::fprintf(out,
                 "{%.17g, %.17g, %.17g, %.17g, %.17g, %.17g}",
                 c.x_begin(),
                 c.y_begin(),
                 c.theta_begin(),
                 c.kappa_begin(),
                 c.dkappa(),
                 c.length());
  }

  // -- Fresnel integrals ----------------------------------------------------------------------------------------------
  void fresnel() {
    std::fprintf(out, "inline constexpr FresnelRow fresnel[] = {\n");
    std::vector<real_type> xs;
    for (int i = -80; i <= 80; ++i)
      xs.push_back(i * 0.125);
    for (real_type x : { 0.999, 1.0, 1.001, 5.999, 6.0, 6.001, 12.3, 25.0, 100.0, -0.3333, 1e-8 })
      xs.push_back(x);
    for (real_type x : xs) {
      real_type C, S;
      G2lib::FresnelCS(x, C, S);
      real_type Cm[5], Sm[5];
      G2lib::FresnelCS(5, x, Cm, Sm);
      std::fprintf(out,
                   "  {%.17g, %.17g, %.17g, {%.17g, %.17g, %.17g, %.17g, "
                   "%.17g}, {%.17g, %.17g, %.17g, %.17g, %.17g}},\n",
                   x,
                   C,
                   S,
                   Cm[0],
                   Cm[1],
                   Cm[2],
                   Cm[3],
                   Cm[4],
                   Sm[0],
                   Sm[1],
                   Sm[2],
                   Sm[3],
                   Sm[4]);
    }
    std::fprintf(out, "};\n\n");

    std::fprintf(out, "inline constexpr GeneralizedFresnelRow generalized_fresnel[] = {\n");
    for (real_type a :
         { -80.0, -7.0, -0.5, -0.0101, -0.0099, -1e-4, 0.0, 1e-7, 3e-3, 0.0099, 0.0101, 0.4, 3.0, 25.0 }) {
      for (real_type b : { -25.0, -3.0, -1e-4, 0.0, 0.6, 2.4, 9.0, 40.0 }) {
        for (real_type c : { 0.0, 0.7, -2.2 }) {
          real_type C[5], S[5], C1, S1;
          G2lib::GeneralizedFresnelCS(5, a, b, c, C, S);
          G2lib::GeneralizedFresnelCS(a, b, c, C1, S1);
          std::fprintf(out,
                       "  {%.17g, %.17g, %.17g, %.17g, %.17g, {%.17g, %.17g, %.17g, %.17g, %.17g}, "
                       "{%.17g, %.17g, %.17g, %.17g, %.17g}},\n",
                       a,
                       b,
                       c,
                       C1,
                       S1,
                       C[0],
                       C[1],
                       C[2],
                       C[3],
                       C[4],
                       S[0],
                       S[1],
                       S[2],
                       S[3],
                       S[4]);
        }
      }
    }
    std::fprintf(out, "};\n\n");
  }

  // -- ClothoidCurve evaluation ---------------------------------------------------------------------------------------
  void curve_eval() {
    struct P {
      real_type x0, y0, th0, k0, dk, L;
    };
    const P curves[] = {
      { 0, 0, 0, 0, 0, 2 },          { 1, -2, 0.3, 0.5, 0, 3 },           { 0, 0, 0, 0, 1, 2 },
      { -1, 3, 2.5, -0.7, 0.35, 4 }, { 0.5, 0.25, -1.2, 1.5, -2.0, 1.3 }, { 2, 2, PI, 0.01, 1e-4, 50 },
      { 0, 0, 0.1, 0, 0.004, 1.0 },  { 3, -4, -3.0, -2.0, 6.0, 0.9 },
    };
    std::fprintf(out, "inline constexpr CurveEvalRow curve_eval[] = {\n");
    for (const auto &p : curves) {
      G2lib::ClothoidCurve c{ "c" };
      c.build(p.x0, p.y0, p.th0, p.k0, p.dk, p.L);
      for (int i = 0; i <= 6; ++i) {
        const real_type s = p.L * i / 6.0;
        real_type x, y, xd, yd, xdd, ydd, xddd, yddd, xo, yo;
        c.eval(s, x, y);
        c.eval_D(s, xd, yd);
        c.eval_DD(s, xdd, ydd);
        c.eval_DDD(s, xddd, yddd);
        c.eval_ISO(s, 0.37, xo, yo);
        std::fprintf(out, "  {");
        emit_curve(c);
        std::fprintf(out,
                     ", %.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %.17g, "
                     "%.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %.17g},\n",
                     s,
                     x,
                     y,
                     c.theta(s),
                     c.kappa(s),
                     xd,
                     yd,
                     xdd,
                     ydd,
                     xddd,
                     yddd,
                     xo,
                     yo,
                     c.integral_curvature2());
      }
    }
    std::fprintf(out, "};\n\n");
  }

  // -- G1 Hermite interpolation ---------------------------------------------------------------------------------------
  void g1() {
    std::fprintf(out, "inline constexpr G1Row g1[] = {\n");
    const real_type ths[] = { -3.0, -2.0, -0.7, 0.0, 0.4, 1.5, 2.9 };
    struct E {
      real_type x0, y0, x1, y1;
    };
    const E ends[] = { { 0, 0, 1, 0 }, { -1, 2, 3, 0.5 }, { 10, -5, 9.5, -8 } };
    for (const auto &e : ends) {
      for (real_type th0 : ths) {
        for (real_type th1 : ths) {
          G2lib::ClothoidCurve c{ "c" };
          G2lib::G2derivative G{};
          int ok = 1;
          try {
            c.build_G1_D(e.x0, e.y0, th0, e.x1, e.y1, th1, G);
          } catch (const std::exception &) {
            ok = 0;
          }
          std::fprintf(out,
                       "  {%.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %d, "
                       "%.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %.17g},\n",
                       e.x0,
                       e.y0,
                       th0,
                       e.x1,
                       e.y1,
                       th1,
                       ok,
                       c.length(),
                       c.kappa_begin(),
                       c.dkappa(),
                       G.L__L,
                       G.L__R,
                       G.k__L,
                       G.k__R,
                       G.dk__L,
                       G.dk__R);
        }
      }
    }
    std::fprintf(out, "};\n\n");
  }

  void g1_dd() {
    std::fprintf(out, "inline constexpr G1DDRow g1_dd[] = {\n");
    const real_type ths[] = { -3.0, -2.0, -0.7, 0.0, 0.4, 1.5, 2.9 };
    struct E {
      real_type x0, y0, x1, y1;
    };
    const E ends[] = { { 0, 0, 1, 0 }, { -1, 2, 3, 0.5 }, { 10, -5, 9.5, -8 } };
    for (const auto &e : ends) {
      for (real_type th0 : ths) {
        for (real_type th1 : ths) {
          G2lib::ClothoidCurve c{ "c" };
          G2lib::G2derivative G{};
          int ok = 1;
          try {
            c.build_G1_DD(e.x0, e.y0, th0, e.x1, e.y1, th1, G);
          } catch (const std::exception &) {
            ok = 0;
          }
          std::fprintf(out,
                       "  {%.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %d, "
                       "%.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %.17g},\n",
                       e.x0,
                       e.y0,
                       th0,
                       e.x1,
                       e.y1,
                       th1,
                       ok,
                       G.L__LL,
                       G.L__LR,
                       G.L__RR,
                       G.k__LL,
                       G.k__LR,
                       G.k__RR,
                       G.dk__LL,
                       G.dk__LR,
                       G.dk__RR);
        }
      }
    }
    std::fprintf(out, "};\n\n");
  }

  // -- G2 Hermite interpolation ---------------------------------------------------------------------------------------
  template <typename SOLVER, int NSEG>
  void g2_hermite(const char *name, const std::vector<real_type> &ks) {
    std::fprintf(out, "inline constexpr G2HermiteRow %s[] = {\n", name);
    const real_type ths[] = { -2.6, -1.0, 0.3, 1.9 };
    struct E {
      real_type x0, y0, x1, y1;
    };
    const E ends[] = { { -1, 0, 1, 0 }, { 1, 2, 3.5, -1 } };
    for (const auto &e : ends) {
      for (real_type th0 : ths) {
        for (real_type th1 : ths) {
          for (real_type k0 : ks) {
            for (real_type k1 : ks) {
              SOLVER solver;
              int iter = -1;
              try {
                iter = solver.build(e.x0, e.y0, th0, k0, e.x1, e.y1, th1, k1);
              } catch (const std::exception &) {
                iter = -2;
              }
              std::fprintf(out,
                           "  {%.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %d, {",
                           e.x0,
                           e.y0,
                           th0,
                           k0,
                           e.x1,
                           e.y1,
                           th1,
                           k1,
                           iter);
              if (iter >= 0) {
                if constexpr (NSEG == 2) {
                  emit_curve(solver.S0());
                  std::fprintf(out, ", ");
                  emit_curve(solver.S1());
                } else {
                  emit_curve(solver.S0());
                  std::fprintf(out, ", ");
                  emit_curve(solver.SM());
                  std::fprintf(out, ", ");
                  emit_curve(solver.S1());
                }
              }
              std::fprintf(out, "}},\n");
            }
          }
        }
      }
    }
    std::fprintf(out, "};\n\n");
  }

  // -- Closest point of a curve ---------------------------------------------------------------------------------------
  // Offset 0 only: with an offset the original returns a wrong normal coordinate t (see docs/ORIGINAL_LIBRARY.md,
  // Fixed).
  void curve_closest() {
    struct P {
      real_type x0, y0, th0, k0, dk, L;
    };
    const P curves[] = {
      { 0, 0, 0, 0, 0, 2 },
      { 1, -2, 0.3, 0.5, 0, 3 },
      { 0, 0, 0, 0, 1, 2 },
      { -1, 3, 2.5, -0.7, 0.35, 4 },
      { 0.5, 0.25, -1.2, 1.5, -2.0, 1.3 },
      { 2, 2, PI, 0.01, 1e-4, 50 },
      { 3, -4, -3.0, -2.0, 6.0, 0.9 },
      { 0, 0, 0, 0.2, 2.5, 6 },
      { 1, 1, 1, 3, -1.5, 5 },
      { 0, 0, -0.5, 4, 0, 9 },
      { -2, 0.5, 0.2, -0.3, -0.8, 12 },
    };
    std::fprintf(out, "inline constexpr CurveClosestRow curve_closest[] = {\n");
    for (const auto &p : curves) {
      G2lib::ClothoidCurve c{ "c" };
      c.build(p.x0, p.y0, p.th0, p.k0, p.dk, p.L);
      real_type xmin, ymin, xmax, ymax;
      c.bbox(xmin, ymin, xmax, ymax);
      const real_type w = xmax - xmin + 1;
      const real_type h = ymax - ymin + 1;
      for (int i = 0; i <= 4; ++i) {
        for (int j = 0; j <= 4; ++j) {
          const real_type qx = xmin - 0.5 + w * i / 4.0 + 0.0123 * j;
          const real_type qy = ymin - 0.5 + h * j / 4.0 - 0.0071 * i;
          real_type x, y, s, t, dst;
          c.closest_point_ISO(qx, qy, x, y, s, t, dst);
          std::fprintf(out, "  {");
          emit_curve(c);
          std::fprintf(out, ", %.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %.17g},\n", qx, qy, x, y, s, t, dst);
        }
      }
    }
    std::fprintf(out, "};\n\n");
  }

  // -- Splines and lists ----------------------------------------------------------------------------------------------
  struct Dataset {
    std::string name;
    std::vector<real_type> x, y;
  };

  std::vector<Dataset> open_datasets() {
    std::vector<Dataset> d;
    d.push_back({ "d5", { 0, 1, 2, 3, 4 }, { 0, 1, 0.5, 2, 1 } });
    d.push_back({ "d6", { 0, 1, 2, 3, 4, 5 }, { 0, 1, 0, -1, 0, 1 } });
    d.push_back({ "d4", { 0, 2, 4, 6 }, { 0, 3, 1, 4 } });
    d.push_back({ "d3", { 0, 1, 2 }, { 0, 1, 0 } });
    d.push_back({ "d2", { 0, 3 }, { 0, 1 } });
    {
      Dataset s{ "spiral", {}, {} };
      for (int i = 0; i < 12; ++i) {
        const real_type t = 0.5 * i;
        const real_type r = 1 + 0.3 * t;
        s.x.push_back(r * std::cos(t));
        s.y.push_back(r * std::sin(t));
      }
      d.push_back(s);
    }
    {
      Dataset s{ "step", {}, {} };
      for (int i = 0; i < 16; ++i) {
        s.x.push_back(i);
        s.y.push_back(i < 8 ? 0 : 1);
      }
      d.push_back(s);
    }
    return d;
  }

  std::vector<Dataset> closed_datasets() {
    std::vector<Dataset> d;
    d.push_back({ "hexa", { 0, 2, 4, 4, 2, 0 }, { 0, 3, 2, 0, -1, 0 } });
    d.push_back(
        { "shape27",
          { 2.9265642,  2.6734362,  2.5109322,  1.9078122, 1.1859282,  1.9249962,  2.8265562,  0.0046842,  -2.826567,
            -1.9437558, -1.1859438, -1.9062558, -2.501565, -2.6734386, -2.9265642, -2.6187522, -1.1406318, -0.8968758,
            -1.4562558, -1.9062558, -0.0046878, 1.9078122, 1.4468682,  0.8968722,  1.1406282,  2.6187522,  2.9265642 },
          { -1.707808758, -1.707808758, -2.367185958, -2.582810358, -2.582810358, -1.167184758, 0.915619242,
            3.178123242,  0.915619242,  -1.150000758, -2.582810358, -2.582810358, -2.393750358, -1.707808758,
            -1.707808758, -3.178123242, -3.178123242, -2.989063158, -0.915616758, 0.925003242,  2.953123242,
            0.925003242,  -0.915616758, -2.989063158, -3.178123242, -3.178123242, -1.707808758 } });
    {
      Dataset s{ "circle9", {}, {} };
      for (int i = 0; i <= 8; ++i) {
        s.x.push_back(2 * std::cos(2 * PI * i / 8));
        s.y.push_back(2 * std::sin(2 * PI * i / 8));
      }
      s.x.back() = s.x.front();
      s.y.back() = s.y.front();
      d.push_back(s);
    }
    return d;
  }

  void emit_dataset(const Dataset &d) {
    emit_array((d.name + "_x").c_str(), d.x);
    emit_array((d.name + "_y").c_str(), d.y);
  }

  void emit_list(const std::string &name, const G2lib::ClothoidList &L) {
    if (L.num_segments() == 0)
      return;
    std::fprintf(out, "inline constexpr CurveParams %s[] = {\n", name.c_str());
    for (int i = 0; i < L.num_segments(); ++i) {
      std::fprintf(out, "  ");
      emit_curve(L.get(i));
      std::fprintf(out, ",\n");
    }
    std::fprintf(out, "};\n");
  }

  // -- Intersections --------------------------------------------------------------------------------------------------

  // Uniform in [-1, 1) from the mt19937 sequence, which is the same everywhere (std::uniform_real_distribution is not).
  struct Uniform {
    std::mt19937 g{ 2024 };
    real_type operator()() {
      return static_cast<real_type>(g()) / 4294967296.0 * 2 - 1;
    }
  };

  void curve_intersections() {
    Uniform U;
    std::fprintf(out, "inline constexpr IntersectRow curve_intersections[] = {\n");
    for (int k = 0; k < 150; ++k) {
      const real_type a[6] = { U(), U(), 3 * U(), 2 * U(), 2 * U(), 3 + 2 * U() };
      const real_type b[6] = { U(), U(), 3 * U(), 2 * U(), 2 * U(), 3 + 2 * U() };
      const real_type oa   = k % 3 == 0 ? 0 : 0.3 * U();
      const real_type ob   = k % 4 == 0 ? 0 : 0.3 * U();
      G2lib::ClothoidCurve A{ "A" };
      G2lib::ClothoidCurve B{ "B" };
      A.build(a[0], a[1], a[2], a[3], a[4], a[5]);
      B.build(b[0], b[1], b[2], b[3], b[4], b[5]);
      G2lib::IntersectList ilist;
      A.intersect_ISO(oa, B, ob, ilist);
      const int n = static_cast<int>(std::min<std::size_t>(ilist.size(), 32));
      std::fprintf(out, "  {");
      emit_curve(A);
      std::fprintf(out, ", %.17g, ", oa);
      emit_curve(B);
      std::fprintf(out, ", %.17g, %d, {", ob, n);
      for (int i = 0; i < n; ++i)
        std::fprintf(out, "%s%.17g", i == 0 ? "" : ", ", ilist[static_cast<std::size_t>(i)].first);
      std::fprintf(out, "}, {");
      for (int i = 0; i < n; ++i)
        std::fprintf(out, "%s%.17g", i == 0 ? "" : ", ", ilist[static_cast<std::size_t>(i)].second);
      std::fprintf(out, "}},\n");
    }
    std::fprintf(out, "};\n\n");
  }

  void list_intersections() {
    Uniform U;
    std::vector<std::string> rows;
    for (int k = 0; k < 12; ++k) {
      const int n1 = 4 + k % 5;
      const int n2 = 3 + k % 4;
      std::vector<real_type> x1, y1, x2, y2;
      for (int i = 0; i < n1; ++i) {
        x1.push_back(i + 0.4 * U());
        y1.push_back(2 * U());
      }
      for (int i = 0; i < n2; ++i) {
        y2.push_back(1.3 * i - 3 + 0.4 * U());
        x2.push_back(2 + 2 * U());
      }
      G2lib::ClothoidList A{ "A" };
      G2lib::ClothoidList B{ "B" };
      A.build_G2(n1, x1.data(), y1.data(), 0.4 * U(), 0.4 * U());
      B.build_G2(n2, x2.data(), y2.data(), 1.5 + 0.4 * U(), 1.5 + 0.4 * U());
      const real_type oa = k % 3 == 0 ? 0 : 0.2 * U();
      const real_type ob = k % 2 == 0 ? 0 : 0.2 * U();
      G2lib::IntersectList ilist;
      A.intersect_ISO(oa, B, ob, ilist);
      const std::string na = "intersect_list_a" + std::to_string(k);
      const std::string nb = "intersect_list_b" + std::to_string(k);
      emit_list(na, A);
      emit_list(nb, B);
      const int n     = static_cast<int>(std::min<std::size_t>(ilist.size(), 64));
      std::string row = "  {" + na + ", " + std::to_string(A.num_segments()) + ", " + nb + ", " +
                        std::to_string(B.num_segments()) + ", ";
      char buf[64];
      std::snprintf(buf, sizeof(buf), "%.17g, %.17g, %d, {", oa, ob, n);
      row += buf;
      for (int i = 0; i < n; ++i) {
        std::snprintf(buf, sizeof(buf), "%s%.17g", i == 0 ? "" : ", ", ilist[static_cast<std::size_t>(i)].first);
        row += buf;
      }
      row += "}, {";
      for (int i = 0; i < n; ++i) {
        std::snprintf(buf, sizeof(buf), "%s%.17g", i == 0 ? "" : ", ", ilist[static_cast<std::size_t>(i)].second);
        row += buf;
      }
      rows.push_back(row + "}},\n");
    }
    std::fprintf(out, "inline constexpr ListIntersectRow list_intersections[] = {\n");
    for (const std::string &r : rows)
      std::fprintf(out, "%s", r.c_str());
    std::fprintf(out, "};\n\n");
  }

  // -- Offset lengths, trims and lists of piecewise linear curvature -------------------------------------------------

  void offset_lengths() {
    Uniform U;
    std::fprintf(out, "inline constexpr OffsetLengthRow offset_lengths[] = {\n");
    for (int k = 0; k < 60; ++k) {
      const real_type a[6] = { U(), U(), 3 * U(), 2 * U(), 2 * U(), 3 + 2 * U() };
      const real_type offs = k % 6 == 0 ? 0 : 2 * U();  // also past the cusps of the offset curves
      G2lib::ClothoidCurve C{ "C" };
      C.build(a[0], a[1], a[2], a[3], a[4], a[5]);
      std::fprintf(out, "  {");
      emit_curve(C);
      std::fprintf(out, ", %.17g, %.17g},\n", offs, C.length_ISO(offs));
    }
    std::fprintf(out, "};\n\n");
  }

  void list_trims() {
    Uniform U;
    std::vector<std::string> rows;
    for (int k = 0; k < 6; ++k) {
      const int n = 4 + k;
      std::vector<real_type> x, y;
      for (int i = 0; i < n; ++i) {
        x.push_back(i + 0.4 * U());
        y.push_back(2 * U());
      }
      G2lib::ClothoidList L{ "L" };
      L.build_G2(n, x.data(), y.data(), 0.4 * U(), 0.4 * U());
      const std::string name = "trim_list_" + std::to_string(k);
      emit_list(name, L);
      const real_type len = L.length();
      for (int j = 0; j < 3; ++j) {
        // inside the list, between abscissae random enough to miss the breakpoints
        const real_type s_begin = len * (0.25 + 0.2 * U());
        const real_type s_end   = j == 2 ? s_begin + 0.01 * len * (1.5 + U()) : len * (0.75 + 0.2 * U());
        G2lib::ClothoidList part{ "part" };
        L.trim(s_begin, s_end, part);
        const std::string pname = name + "_part_" + std::to_string(j);
        emit_list(pname, part);
        char buf[256];
        std::snprintf(buf,
                      sizeof(buf),
                      "  {%s, %d, %.17g, %.17g, %s, %d},\n",
                      name.c_str(),
                      L.num_segments(),
                      s_begin,
                      s_end,
                      pname.c_str(),
                      part.num_segments());
        rows.emplace_back(buf);
      }
    }
    std::fprintf(out, "inline constexpr ListTrimRow list_trims[] = {\n");
    for (const std::string &r : rows)
      std::fprintf(out, "%s", r.c_str());
    std::fprintf(out, "};\n\n");
  }

  void curvature_lists() {
    Uniform U;
    std::vector<std::string> rows;
    for (int k = 0; k < 8; ++k) {
      const int n = 2 + k;
      std::vector<real_type> s{ 2 * U() }, kappa{ U() };
      for (int i = 1; i < n; ++i) {
        s.push_back(s.back() + 1.5 + U());
        kappa.push_back(1.5 * U());
      }
      const real_type x0 = U(), y0 = U(), theta0 = 3 * U();
      G2lib::ClothoidList L{ "L" };
      L.build(x0, y0, theta0, n, s.data(), kappa.data());
      const std::string name = "curvature_list_" + std::to_string(k);
      emit_array((name + "_s").c_str(), s);
      emit_array((name + "_kappa").c_str(), kappa);
      emit_list(name, L);
      char buf[512];
      std::snprintf(buf,
                    sizeof(buf),
                    "  {%.17g, %.17g, %.17g, %s_s, %s_kappa, %d, %s, %d},\n",
                    x0,
                    y0,
                    theta0,
                    name.c_str(),
                    name.c_str(),
                    n,
                    name.c_str(),
                    L.num_segments());
      rows.emplace_back(buf);
    }
    std::fprintf(out, "inline constexpr CurvatureListRow curvature_lists[] = {\n");
    for (const std::string &r : rows)
      std::fprintf(out, "%s", r.c_str());
    std::fprintf(out, "};\n\n");
  }

  // -- Circle arcs and biarcs -----------------------------------------------------------------------------------------

  void emit_arc(const G2lib::CircleArc &c) {
    std::fprintf(out,
                 "{%.17g, %.17g, %.17g, %.17g, 0, %.17g}",
                 c.x_begin(),
                 c.y_begin(),
                 c.theta_begin(),
                 c.kappa_begin(),
                 c.length());
  }

  void arcs() {
    Uniform U;
    std::fprintf(out, "inline constexpr ArcG1Row arcs_G1[] = {\n");
    for (int k = 0; k < 40; ++k) {
      // theta0 within 0.9 pi of the direction w of the chord: the original does not reduce the angle between them
      // to [-pi, pi] (see docs/ORIGINAL_LIBRARY.md, Fixed)
      const real_type x0 = U(), y0 = U(), w = 3 * U(), d = 0.5 + 2 * (U() + 1);
      const real_type theta0 = w + 0.9 * PI * U();
      const real_type x1 = x0 + d * std::cos(w), y1 = y0 + d * std::sin(w);
      G2lib::CircleArc C{ "C" };
      C.build_G1(x0, y0, theta0, x1, y1);
      std::fprintf(out, "  {%.17g, %.17g, %.17g, %.17g, %.17g, ", x0, y0, theta0, x1, y1);
      emit_arc(C);
      std::fprintf(out, "},\n");
    }
    std::fprintf(out, "};\n\n");

    std::fprintf(out, "inline constexpr Arc3PRow arcs_3P[] = {\n");
    for (int k = 0; k < 40; ++k) {
      const real_type p[6] = { U(), U(), U() + 1.5, U(), U() + 3, U() + 0.5 * k / 40.0 };
      G2lib::CircleArc C{ "C" };
      C.build_3P(p[0], p[1], p[2], p[3], p[4], p[5]);
      std::fprintf(out, "  {%.17g, %.17g, %.17g, %.17g, %.17g, %.17g, ", p[0], p[1], p[2], p[3], p[4], p[5]);
      emit_arc(C);
      std::fprintf(out, "},\n");
    }
    std::fprintf(out, "};\n\n");

    std::fprintf(out, "inline constexpr BiarcRow biarcs[] = {\n");
    for (int k = 0; k < 60; ++k) {
      const real_type a[6] = { U(), U(), 4 * U(), U() + 2, U(), 4 * U() };
      G2lib::Biarc B{ "B" };
      const bool ok = B.build(a[0], a[1], a[2], a[3], a[4], a[5]);
      std::fprintf(out, "  {%.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %d, {", a[0], a[1], a[2], a[3], a[4], a[5], ok);
      emit_arc(B.C0());
      std::fprintf(out, ", ");
      emit_arc(B.C1());
      std::fprintf(out, "}},\n");
    }
    std::fprintf(out, "};\n\n");

    std::fprintf(out, "inline constexpr Biarc3PRow biarcs_3P[] = {\n");
    for (int k = 0; k < 40; ++k) {
      const real_type p[6] = { U(), U(), U() + 1.5, 2 * U(), U() + 3, 2 * U() };
      G2lib::Biarc B{ "B" };
      const bool ok = B.build_3P(p[0], p[1], p[2], p[3], p[4], p[5]);
      std::fprintf(out, "  {%.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %d, {", p[0], p[1], p[2], p[3], p[4], p[5], ok);
      emit_arc(B.C0());
      std::fprintf(out, ", ");
      emit_arc(B.C1());
      std::fprintf(out, "}},\n");
    }
    std::fprintf(out, "};\n\n");

    std::vector<std::string> rows;
    for (int k = 0; k < 8; ++k) {
      const int n = 2 + k;
      std::vector<real_type> x, y, theta;
      for (int i = 0; i < n; ++i) {
        x.push_back(i + 0.4 * U());
        y.push_back(1.5 * U());
        theta.push_back(U());
      }
      const bool given = k % 2 == 0;
      G2lib::BiarcList L{ "L" };
      if (given) {
        L.build_G1(n, x.data(), y.data(), theta.data());
      } else {
        L.build_G1(n, x.data(), y.data());
      }
      const std::string name = "biarc_list_" + std::to_string(k);
      emit_array((name + "_x").c_str(), x);
      emit_array((name + "_y").c_str(), y);
      if (given) {
        emit_array((name + "_theta").c_str(), theta);
      }
      std::fprintf(out, "inline constexpr CurveParams %s[] = {\n", name.c_str());
      for (int i = 0; i < L.num_segments(); ++i) {
        std::fprintf(out, "  ");
        emit_arc(L.get(i).C0());
        std::fprintf(out, ",\n  ");
        emit_arc(L.get(i).C1());
        std::fprintf(out, ",\n");
      }
      std::fprintf(out, "};\n");
      char buf[512];
      std::snprintf(buf,
                    sizeof(buf),
                    "  {%s_x, %s_y, %s, %d, %s, %d},\n",
                    name.c_str(),
                    name.c_str(),
                    given ? (name + "_theta").c_str() : "nullptr",
                    n,
                    name.c_str(),
                    2 * L.num_segments());
      rows.emplace_back(buf);
    }
    std::fprintf(out, "inline constexpr BiarcListRow biarc_lists[] = {\n");
    for (const std::string &r : rows)
      std::fprintf(out, "%s", r.c_str());
    std::fprintf(out, "};\n\n");
  }

  // -- Dubins paths ---------------------------------------------------------------------------------------------------

  void dubins() {
    Uniform U;
    std::fprintf(out, "inline constexpr DubinsRow dubins_paths[] = {\n");
    for (int k = 0; k < 120; ++k) {
      // from far apart (CSC) to close (CCC) points, in units of the turning radius; every 20th pair coincides
      const real_type x0 = U(), y0 = U(), theta0 = 4 * U(), theta1 = 4 * U();
      const real_type r = k % 20 == 0 ? 0 : 0.1 + 2 * (U() + 1), w = 4 * U();
      const real_type x1 = x0 + r * std::cos(w), y1 = y0 + r * std::sin(w);
      const real_type k_max = 0.5 + 1.5 * (U() + 1);
      G2lib::Dubins D{ "D" };
      const bool ok = D.build(x0, y0, theta0, x1, y1, theta1, k_max);
      std::fprintf(out,
                   "  {%.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %d, %d, {",
                   x0,
                   y0,
                   theta0,
                   x1,
                   y1,
                   theta1,
                   k_max,
                   ok,
                   static_cast<int>(D.icode()));
      emit_arc(D.C0());
      std::fprintf(out, ", ");
      emit_arc(D.C1());
      std::fprintf(out, ", ");
      emit_arc(D.C2());
      std::fprintf(out, "}, {%.17g, %.17g}},\n", D.length_Dalpha(), D.length_Dbeta());
    }
    std::fprintf(out, "};\n\n");
  }

  void dubins_3p() {
    Uniform U;
    const G2lib::Dubins3pBuildType methods[6] = { G2lib::Dubins3pBuildType::SAMPLE_ONE_DEGREE,
                                                  G2lib::Dubins3pBuildType::PATTERN_SEARCH,
                                                  G2lib::Dubins3pBuildType::PATTERN_TRICHOTOMY,
                                                  G2lib::Dubins3pBuildType::PATTERN_SEARCH_WITH_ALGO_BRACKET,
                                                  G2lib::Dubins3pBuildType::PATTERN_TRICHOTOMY_WITH_ALGO_BRACKET,
                                                  G2lib::Dubins3pBuildType::ELLIPSE };
    std::fprintf(out, "inline constexpr Dubins3pRow dubins_3p[] = {\n");
    for (int k = 0; k < 60; ++k) {
      const real_type p[9] = {
        2 * U(), 2 * U(), 4 * U(), 2 * U(), 2 * U(), 2 * U(), 2 * U(), 4 * U(), 0.5 + (U() + 1)
      };
      int ok[6], ev[6], t0[6], t1[6];
      real_type len[6], thm[6];
      for (int m = 0; m < 6; ++m) {
        G2lib::Dubins3p D{ "D" };
        ok[m]  = D.build(p[0], p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[8], methods[m]);
        len[m] = D.length();
        thm[m] = D.theta3_begin();
        ev[m]  = D.num_evaluation();
        t0[m]  = D.icode0();
        t1[m]  = D.icode1();
      }
      std::fprintf(out, "  {");
      for (real_type v : p)
        std::fprintf(out, "%.17g, ", v);
      auto ints = [](const int *v) {
        std::fprintf(out, "{%d, %d, %d, %d, %d, %d}", v[0], v[1], v[2], v[3], v[4], v[5]);
      };
      auto reals = [](const real_type *v) {
        std::fprintf(out, "{%.17g, %.17g, %.17g, %.17g, %.17g, %.17g}", v[0], v[1], v[2], v[3], v[4], v[5]);
      };
      ints(ok);
      std::fprintf(out, ", ");
      reals(len);
      std::fprintf(out, ", ");
      reals(thm);
      std::fprintf(out, ", ");
      ints(ev);
      std::fprintf(out, ", ");
      ints(t0);
      std::fprintf(out, ", ");
      ints(t1);
      std::fprintf(out, "},\n");
    }
    std::fprintf(out, "};\n\n");
  }

  // -- Polylines ------------------------------------------------------------------------------------------------------

  void polylines() {
    Uniform U;
    std::vector<std::string> rows;
    for (int k = 0; k < 9; ++k) {
      const int n = 3 + k % 3;
      std::vector<real_type> x, y;
      for (int i = 0; i < n; ++i) {
        x.push_back(2 * i + 0.5 * U());
        y.push_back(1.5 * U());
      }
      G2lib::ClothoidList L{ "L" };
      L.build_G2(n, x.data(), y.data(), U(), U());
      const real_type tol    = k / 3 == 0 ? 0.1 : k / 3 == 1 ? 0.01 : 0.001;
      const std::string name = "polyline_list_" + std::to_string(k);
      emit_list(name, L);
      G2lib::PolyLine P{ "P" };
      P.build(L, tol);
      std::vector<real_type> px(static_cast<std::size_t>(P.num_segments() + 1)), py(px.size());
      P.polygon(px.data(), py.data());
      emit_array((name + "_x").c_str(), px);
      emit_array((name + "_y").c_str(), py);
      char buf[512];
      std::snprintf(buf,
                    sizeof(buf),
                    "  {%s, %d, %.17g, %s_x, %s_y, %d},\n",
                    name.c_str(),
                    L.num_segments(),
                    tol,
                    name.c_str(),
                    name.c_str(),
                    static_cast<int>(px.size()));
      rows.emplace_back(buf);
    }
    std::fprintf(out, "inline constexpr PolylineRow polylines[] = {\n");
    for (const std::string &r : rows)
      std::fprintf(out, "%s", r.c_str());
    std::fprintf(out, "};\n\n");

    rows.clear();
    for (int k = 0; k < 10; ++k) {
      std::vector<real_type> x1, y1, x2, y2;
      for (int i = 0; i < 6; ++i) {
        x1.push_back(i + 0.4 * U());
        y1.push_back(U());
        x2.push_back(U());
        y2.push_back(i + 0.4 * U() - 2.5);
      }
      G2lib::PolyLine P1{ "P1" }, P2{ "P2" };
      P1.build(6, x1.data(), y1.data());
      P2.build(6, x2.data(), y2.data());
      std::vector<real_type> s1, s2;
      P1.intersect(P2, s1, s2);
      const std::string name = "polyline_cross_" + std::to_string(k);
      emit_array((name + "_x1").c_str(), x1);
      emit_array((name + "_y1").c_str(), y1);
      emit_array((name + "_x2").c_str(), x2);
      emit_array((name + "_y2").c_str(), y2);
      s1.push_back(0);  // never empty
      s2.push_back(0);
      emit_array((name + "_s1").c_str(), s1);
      emit_array((name + "_s2").c_str(), s2);
      char buf[512];
      std::snprintf(buf,
                    sizeof(buf),
                    "  {%s_x1, %s_y1, 6, %s_x2, %s_y2, 6, %s_s1, %s_s2, %d},\n",
                    name.c_str(),
                    name.c_str(),
                    name.c_str(),
                    name.c_str(),
                    name.c_str(),
                    name.c_str(),
                    static_cast<int>(s1.size()) - 1);
      rows.emplace_back(buf);
    }
    std::fprintf(out, "inline constexpr PolylineIntersectRow polyline_intersections[] = {\n");
    for (const std::string &r : rows)
      std::fprintf(out, "%s", r.c_str());
    std::fprintf(out, "};\n\n");
  }

  // -- Files ----------------------------------------------------------------------------------------------------------
  // A list saved by the original, to be loaded by this library, and the largest error on the parameters when the
  // original loads the same list saved by this library.
  void files() {
    const std::vector<real_type> x{ 0, 1, 2, 3, 4 };
    const std::vector<real_type> y{ 0, 1, 0.5, 2, 1 };
    G2lib::ClothoidList L{ "L" };
    L.build_G2(static_cast<int>(x.size()), x.data(), y.data(), 0.3, 0.1, -0.2, -0.3);
    std::ostringstream saved;
    L.save(saved);
    std::fprintf(out, "inline constexpr const char *original_saved_list = R\"(%s)\";\n", saved.str().c_str());
    emit_list("original_saved_list_segments", L);

    clothoids::ClothoidList ours;
    if (ours.build_G2(x, y, { 0.3, 0.1 }, { -0.2, -0.3 }) != clothoids::Status::ok) {
      std::fprintf(stderr, "files: build_G2 failed\n");
      std::exit(1);
    }
    std::ostringstream ours_saved;
    if (clothoids::save(ours_saved, ours) != clothoids::Status::ok) {
      std::fprintf(stderr, "files: save failed\n");
      std::exit(1);
    }
    std::istringstream in(ours_saved.str());
    G2lib::ClothoidList back{ "back" };
    back.load(in);
    real_type error = back.num_segments() == static_cast<int>(ours.num_segments()) ? 0 : 1e300;
    for (int i = 0; i < back.num_segments() && error < 1e300; ++i) {
      const G2lib::ClothoidCurve &b     = back.get(i);
      const clothoids::ClothoidCurve &c = ours.segment(static_cast<std::size_t>(i));
      for (const auto &[u, v] : { std::pair{ b.x_begin(), c.x_begin() },
                                  std::pair{ b.y_begin(), c.y_begin() },
                                  std::pair{ b.theta_begin(), c.theta_begin() },
                                  std::pair{ b.kappa_begin(), c.kappa_begin() },
                                  std::pair{ b.dkappa(), c.dkappa() },
                                  std::pair{ b.length(), c.length() } }) {
        error = std::max(error, std::abs(u - v) / std::max<real_type>(1, std::abs(v)));
      }
    }
    std::fprintf(out, "inline constexpr double original_load_of_saved_list_error = %.17g;\n\n", error);
  }

  // Closest points of a list on a grid of query points: the whole list and ranges of segments (closest_point_in_s_range
  // of the original can return points out of the range, see docs/ORIGINAL_LIBRARY.md, Fixed).
  void list_closest(std::vector<std::string> &rows,
                    const std::string &name,
                    const G2lib::ClothoidList &L,
                    bool closed) {
    real_type xmin, ymin, xmax, ymax;
    L.bbox(xmin, ymin, xmax, ymax);
    const int nseg = L.num_segments();
    auto row       = [&](int first, int last, real_type qx, real_type qy) {
      real_type x, y, s, t, dst;
      int segment = 0;
      if (first < 0) {
        const int r = L.closest_point_ISO(qx, qy, x, y, s, t, dst);
        segment     = r >= 0 ? r : -(r + 1);
      } else {
        L.closest_point_in_range_ISO(qx, qy, first, last, x, y, s, t, dst, segment);
      }
      char buf[512];
      std::snprintf(buf,
                    sizeof(buf),
                    "  {%s, %d, %d, %d, %d, %.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %.17g, %d},\n",
                    name.c_str(),
                    nseg,
                    closed ? 1 : 0,
                    first,
                    last,
                    qx,
                    qy,
                    x,
                    y,
                    s,
                    t,
                    dst,
                    segment);
      rows.emplace_back(buf);
    };
    const real_type w = xmax - xmin + 1;
    const real_type h = ymax - ymin + 1;
    for (int i = 0; i <= 4; ++i) {
      for (int j = 0; j <= 4; ++j) {
        const real_type qx = xmin - 0.5 + w * i / 4.0 + 0.0137 * j;
        const real_type qy = ymin - 0.5 + h * j / 4.0 - 0.0059 * i;
        row(-1, -1, qx, qy);
        if (nseg >= 3 && (i + j) % 3 == 0) {
          row(1, nseg - 2, qx, qy);
          if (closed) {
            row(nseg - 2, 1, qx, qy);
          }
        }
      }
    }
  }

  void splines() {
    using G2lib::TargetType;
    const auto opened = open_datasets();
    const auto closed = closed_datasets();
    for (const auto &d : opened)
      emit_dataset(d);
    for (const auto &d : closed)
      emit_dataset(d);
    std::fprintf(out, "\n");

    struct P1Case {
      const char *ds;
      real_type th0, th1;
    };
    const P1Case p1cases[] = { { "d5", PI / 4, -PI / 4 }, { "d6", 0, PI / 4 }, { "d4", 0.3, -0.2 },
                               { "d3", 0.5, -0.5 },       { "d2", 0.2, 0.4 },  { "spiral", 1.0, 4.0 },
                               { "step", 0, 0 } };

    std::vector<std::string> rows;
    int id = 0;
    // -- P1 -----------------------------------------------------------------------------------------------------------
    for (const auto &c : p1cases) {
      const Dataset *d = nullptr;
      for (const auto &dd : opened)
        if (dd.name == c.ds)
          d = &dd;
      const int n = static_cast<int>(d->x.size());
      std::vector<real_type> theta(n);
      G2lib::ClothoidSplineG2 sp;
      bool ok = false;
      try {
        ok = sp.build_P1(n, d->x.data(), d->y.data(), theta.data(), c.th0, c.th1);
      } catch (const std::exception &) {
        ok = false;
      }
      const std::string tname = "spline_theta_" + std::to_string(id);
      emit_array(tname.c_str(), theta);
      char buf[512];
      std::snprintf(buf,
                    sizeof(buf),
                    "  {\"%s\", 1, %.17g, %.17g, %d, %s_x, %s_y, %s, %d},\n",
                    c.ds,
                    c.th0,
                    c.th1,
                    ok ? 1 : 0,
                    c.ds,
                    c.ds,
                    tname.c_str(),
                    n);
      rows.emplace_back(buf);
      ++id;
    }
    // -- P2 -----------------------------------------------------------------------------------------------------------
    for (const auto &d : closed) {
      const int n = static_cast<int>(d.x.size());
      std::vector<real_type> theta(n);
      G2lib::ClothoidSplineG2 sp;
      bool ok = false;
      try {
        ok = sp.build_P2(n, d.x.data(), d.y.data(), theta.data());
      } catch (const std::exception &) {
        ok = false;
      }
      const std::string tname = "spline_theta_" + std::to_string(id);
      emit_array(tname.c_str(), theta);
      char buf[512];
      std::snprintf(buf,
                    sizeof(buf),
                    "  {\"%s\", 2, 0, 0, %d, %s_x, %s_y, %s, %d},\n",
                    d.name.c_str(),
                    ok ? 1 : 0,
                    d.name.c_str(),
                    d.name.c_str(),
                    tname.c_str(),
                    n);
      rows.emplace_back(buf);
      ++id;
    }
    // -- P4 .. P9 -----------------------------------------------------------------------------------------------------
    const TargetType targets[] = { TargetType::P4, TargetType::P5, TargetType::P6,
                                   TargetType::P7, TargetType::P8, TargetType::P9 };
    const char *pn_ds[]        = { "d5", "d6", "d4", "d3", "spiral" };
    for (int it = 0; it < 6; ++it) {
      for (const char *ds : pn_ds) {
        const Dataset *d = nullptr;
        for (const auto &dd : opened)
          if (dd.name == ds)
            d = &dd;
        const int n = static_cast<int>(d->x.size());
        std::vector<real_type> theta(n);
        G2lib::ClothoidSplineG2 sp;
        bool ok = false;
        try {
          ok = sp.build_PN(n, d->x.data(), d->y.data(), theta.data(), targets[it]);
        } catch (const std::exception &) {
          ok = false;
        }
        const std::string tname = "spline_theta_" + std::to_string(id);
        emit_array(tname.c_str(), theta);
        char buf[512];
        std::snprintf(buf,
                      sizeof(buf),
                      "  {\"%s\", %d, 0, 0, %d, %s_x, %s_y, %s, %d},\n",
                      ds,
                      it + 4,
                      ok ? 1 : 0,
                      ds,
                      ds,
                      tname.c_str(),
                      n);
        rows.emplace_back(buf);
        ++id;
      }
    }
    std::fprintf(out, "\ninline constexpr SplineRow splines[] = {\n");
    for (const auto &r : rows)
      std::fputs(r.c_str(), out);
    std::fprintf(out, "};\n\n");

    // -- ClothoidList builders ----------------------------------------------------------------------------------------
    std::vector<std::string> lrows;
    std::vector<std::string> crows;
    int lid       = 0;
    auto add_list = [&](const char *kind,
                        const Dataset &d,
                        const G2lib::ClothoidList &L,
                        bool ok,
                        real_type a,
                        real_type b,
                        real_type c,
                        real_type e) {
      const std::string lname = "list_" + std::to_string(lid++);
      emit_list(lname, L);
      char buf[512];
      std::snprintf(buf,
                    sizeof(buf),
                    "  {\"%s\", \"%s\", %.17g, %.17g, %.17g, %.17g, %d, %s_x, %s_y, %d, %s, %d},\n",
                    kind,
                    d.name.c_str(),
                    a,
                    b,
                    c,
                    e,
                    ok ? 1 : 0,
                    d.name.c_str(),
                    d.name.c_str(),
                    static_cast<int>(d.x.size()),
                    L.num_segments() > 0 ? lname.c_str() : "nullptr",
                    L.num_segments());
      lrows.emplace_back(buf);
      if (ok && L.num_segments() > 0) {
        list_closest(crows, lname, L, std::string(kind) == "G2C");
      }
    };
    for (const auto &d : opened) {
      const int n = static_cast<int>(d.x.size());
      {
        G2lib::ClothoidList L{ "L" };
        bool ok = false;
        try {
          ok = L.build_G1(n, d.x.data(), d.y.data());
        } catch (const std::exception &) {
          ok = false;
        }
        add_list("G1", d, L, ok, 0, 0, 0, 0);
      }
      if (n >= 3) {
        G2lib::ClothoidList L{ "L" };
        bool ok = false;
        try {
          ok = L.build_G2(n, d.x.data(), d.y.data(), 0.3, 0.1, -0.4, -0.2);
        } catch (const std::exception &) {
          ok = false;
        }
        add_list("G2K", d, L, ok, 0.3, 0.1, -0.4, -0.2);
      }
    }
    for (const auto &d : closed) {
      const int n = static_cast<int>(d.x.size());
      {
        G2lib::ClothoidList L{ "L" };
        bool ok = false;
        try {
          ok = L.build_G1(n, d.x.data(), d.y.data());
        } catch (const std::exception &) {
          ok = false;
        }
        add_list("G1", d, L, ok, 0, 0, 0, 0);
      }
      {
        G2lib::ClothoidList L{ "L" };
        bool ok = false;
        try {
          ok = L.build_G2_cyclic(n, d.x.data(), d.y.data());
        } catch (const std::exception &) {
          ok = false;
        }
        add_list("G2C", d, L, ok, 0, 0, 0, 0);
      }
      {
        G2lib::ClothoidList L{ "L" };
        bool ok = false;
        try {
          ok = L.build_G2(n, d.x.data(), d.y.data(), PI / 2, 0, PI / 2, 0);
        } catch (const std::exception &) {
          ok = false;
        }
        add_list("G2K", d, L, ok, PI / 2, 0, PI / 2, 0);
      }
    }
    std::fprintf(out, "\ninline constexpr ListRow lists[] = {\n");
    for (const auto &r : lrows)
      std::fputs(r.c_str(), out);
    std::fprintf(out, "};\n\n");
    std::fprintf(out, "inline constexpr ListClosestRow list_closest[] = {\n");
    for (const auto &r : crows)
      std::fputs(r.c_str(), out);
    std::fprintf(out, "};\n\n");
  }

}  // namespace

int main(int argc, char **argv) {
  if (argc != 3) {
    std::fprintf(stderr, "usage: %s <output-header> <reference-commit>\n", argv[0]);
    return 1;
  }
  out = std::fopen(argv[1], "w");
  if (out == nullptr)
    return 1;

  std::fprintf(out,
               "// clang-format off\n"
               "// Generated by tools/reference_generator from ebertolazzi/Clothoids@%s.\n"
               "// Do not edit by hand.\n"
               "#pragma once\n\n"
               "#include \"reference_types.hpp\"\n\n"
               "namespace reference {\n\n",
               argv[2]);

  fresnel();
  curve_eval();
  curve_closest();
  g1();
  g1_dd();
  g2_hermite<G2lib::G2solve2arc, 2>("g2_2arc", { -1.0, 0.0, 0.7 });
  g2_hermite<G2lib::G2solveCLC, 3>("g2_clc", { -1.0, 0.4, 2.0 });
  g2_hermite<G2lib::G2solve3arc, 3>("g2_3arc", { -1.0, 0.0, 0.1, 2.0 });
  splines();
  files();
  curve_intersections();
  list_intersections();
  offset_lengths();
  list_trims();
  curvature_lists();
  arcs();
  dubins();
  dubins_3p();
  polylines();

  std::fprintf(out, "}  // namespace reference\n");
  std::fclose(out);
  return 0;
}
