// Run the same computations with the original library (G2lib) and with this one (clothoids) and print the timings. Both
// libraries are linked in the same executable: their symbols live in different namespaces.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <exception>
#include <vector>

#include "Clothoids.hh"
#include "clothoids/clothoids.hpp"

namespace {

  using clock_type = std::chrono::steady_clock;

  volatile double sink = 0;

  template <class F>
  double best_time_us(F &&f, int repeat = 7) {
    double best = 1e300;
    for (int r = 0; r < repeat; ++r) {
      const auto t0 = clock_type::now();
      f();
      const auto t1 = clock_type::now();
      best          = std::min(best, std::chrono::duration<double, std::micro>(t1 - t0).count());
    }
    return best;
  }

  void report(const char *name, double t_original, double t_new, int ops) {
    std::fprintf(stderr, "%-40s %12.3f %12.3f %8.2fx\n", name, t_original / ops, t_new / ops, t_original / t_new);
  }

  struct Dataset {
    std::vector<double> x, y;
  };

  Dataset spiral(int n) {
    Dataset d;
    for (int i = 0; i < n; ++i) {
      const double t = 0.5 * i;
      const double r = 1 + 0.3 * t;
      d.x.push_back(r * std::cos(t));
      d.y.push_back(r * std::sin(t));
    }
    return d;
  }

  Dataset closed_shape(int n) {
    Dataset d;
    for (int i = 0; i < n; ++i) {
      const double t = 2 * M_PI * i / (n - 1);
      d.x.push_back((2 + 0.5 * std::cos(3 * t)) * std::cos(t));
      d.y.push_back((2 + 0.5 * std::cos(3 * t)) * std::sin(t));
    }
    d.x.back() = d.x.front();
    d.y.back() = d.y.front();
    return d;
  }

}  // namespace

int main() {
  // The results go to stderr: PIPAL prints its iterations on stdout.
  std::fprintf(stderr, "%-40s %12s %12s %9s\n", "microseconds per operation", "original", "new", "speedup");

  {
    constexpr int N = 100000;
    const double t0 = best_time_us([&] {
      for (int i = 0; i < N; ++i) {
        double C, S;
        G2lib::FresnelCS(-8 + 16.0 * i / N, C, S);
        sink = sink + C + S;
      }
    });
    const double t1 = best_time_us([&] {
      for (int i = 0; i < N; ++i) {
        const auto f = clothoids::fresnel_cs(-8 + 16.0 * i / N);
        sink         = sink + f.C + f.S;
      }
    });
    report("fresnel_cs", t0, t1, N);
  }

  for (double amax : { 0.01, 10.0 }) {
    constexpr int N = 100000;
    const double t0 = best_time_us([&] {
      for (int i = 0; i < N; ++i) {
        double C[3], S[3];
        const double a = amax * (i % 1000) / 1000.0;
        G2lib::GeneralizedFresnelCS(3, a, 2.0 * (i % 7) - 6, 0.3, C, S);
        sink = sink + C[2] + S[2];
      }
    });
    const double t1 = best_time_us([&] {
      for (int i = 0; i < N; ++i) {
        const double a = amax * (i % 1000) / 1000.0;
        const auto m   = clothoids::generalized_fresnel_moments<3>(a, 2.0 * (i % 7) - 6, 0.3);
        sink           = sink + m.C[2] + m.S[2];
      }
    });
    report(amax < 1 ? "generalized_fresnel<3>, |a| < 0.01" : "generalized_fresnel<3>, |a| < 10", t0, t1, N);
  }

  {
    constexpr int N = 100000;
    G2lib::ClothoidCurve c0{ "c" };
    c0.build(0.5, 0.25, -1.2, 1.5, -2.0, 1.3);
    const clothoids::ClothoidCurve c1({ 0.5, 0.25, -1.2, 1.5 }, -2.0, 1.3);
    const double t0 = best_time_us([&] {
      for (int i = 0; i < N; ++i) {
        double x, y;
        c0.eval(1.3 * i / N, x, y);
        sink = sink + x + y;
      }
    });
    const double t1 = best_time_us([&] {
      for (int i = 0; i < N; ++i) {
        const auto p = c1.eval(1.3 * i / N);
        sink         = sink + p.x + p.y;
      }
    });
    report("ClothoidCurve::eval", t0, t1, N);
  }

  {
    constexpr int N = 20000;
    const double t0 = best_time_us([&] {
      G2lib::ClothoidCurve c{ "c" };
      for (int i = 0; i < N; ++i) {
        c.build_G1(0, 0, -3 + 6.0 * (i % 101) / 100, 1, 0.3, -3 + 6.0 * (i % 37) / 36);
        sink = sink + c.length();
      }
    });
    const double t1 = best_time_us([&] {
      for (int i = 0; i < N; ++i) {
        const auto r = clothoids::build_G1({ 0, 0, -3 + 6.0 * (i % 101) / 100 }, { 1, 0.3, -3 + 6.0 * (i % 37) / 36 });
        sink         = sink + r.curve.length();
      }
    });
    report("build_G1", t0, t1, N);
  }

  {
    constexpr int N = 20000;
    const double t0 = best_time_us([&] {
      G2lib::ClothoidCurve c{ "c" };
      G2lib::G2derivative G;
      for (int i = 0; i < N; ++i) {
        c.build_G1_D(0, 0, -3 + 6.0 * (i % 101) / 100, 1, 0.3, -3 + 6.0 * (i % 37) / 36, G);
        sink = sink + G.k__L;
      }
    });
    const double t1 = best_time_us([&] {
      for (int i = 0; i < N; ++i) {
        const auto r = clothoids::build_G1_D({ 0, 0, -3 + 6.0 * (i % 101) / 100 },
                                             { 1, 0.3, -3 + 6.0 * (i % 37) / 36 });
        sink         = sink + r.derivatives.kappa0.d_theta0;
      }
    });
    report("build_G1_D", t0, t1, N);
  }

  {
    const double kur[] = { 0, 0.1, -0.1, 1, -1, 10, -10 };
    int ops            = 0;
    auto loop          = [&](auto &&solve) {
      ops = 0;
      for (double k0 : kur) {
        for (double k1 : kur) {
          for (int i = 0; i < 16; ++i) {
            for (int j = 0; j < 16; ++j) {
              const double th0 = -0.999 * M_PI + 1.998 * M_PI * i / 15;
              const double th1 = -0.999 * M_PI + 1.998 * M_PI * j / 15;
              solve(th0, k0, th1, k1);
              ++ops;
            }
          }
        }
      }
    };
    const double t0 = best_time_us([&] {
      loop([&](double th0, double k0, double th1, double k1) {
        G2lib::G2solve3arc s;
        sink = sink + s.build(0, 0, th0, k0, 1, 0, th1, k1);
      });
    });
    const double t1 = best_time_us([&] {
      loop([&](double th0, double k0, double th1, double k1) {
        sink = sink + clothoids::build_G2_3clothoids({ 0, 0, th0, k0 }, { 1, 0, th1, k1 }).iterations;
      });
    });
    report("G2 3-arc Hermite", t0, t1, ops);
  }

  for (int n : { 27, 200 }) {
    const Dataset d = spiral(n);
    const double t0 = best_time_us([&] {
      G2lib::ClothoidList L{ "L" };
      L.build_G2(n, d.x.data(), d.y.data(), 1.0, 4.0);
      sink = sink + L.length();
    });
    std::vector<double> ws(clothoids::list_workspace_size(static_cast<std::size_t>(n)));
    clothoids::ClothoidList L1;
    const double t1 = best_time_us([&] {
      static_cast<void>(L1.build_G2(d.x, d.y, 1.0, 4.0, ws));
      sink = sink + L1.length();
    });
    char name[64];
    std::snprintf(name, sizeof(name), "ClothoidList::build_G2 (P1), n = %d", n);
    report(name, t0, t1, 1);
  }

  for (int n : { 27, 200 }) {
    const Dataset d = closed_shape(n);
    const double t0 = best_time_us([&] {
      G2lib::ClothoidList L{ "L" };
      L.build_G2_cyclic(n, d.x.data(), d.y.data());
      sink = sink + L.length();
    });
    std::vector<double> ws(clothoids::list_workspace_size(static_cast<std::size_t>(n)));
    clothoids::ClothoidList L1;
    const double t1 = best_time_us([&] {
      static_cast<void>(L1.build_G2_cyclic(d.x, d.y, ws));
      sink = sink + L1.length();
    });
    char name[64];
    std::snprintf(name, sizeof(name), "ClothoidList::build_G2_cyclic, n = %d", n);
    report(name, t0, t1, 1);
  }

  {
    const Dataset d = spiral(12);
    const int n     = 12;
    std::vector<double> theta(12);
    const G2lib::TargetType tt[]       = { G2lib::TargetType::P6, G2lib::TargetType::P7 };
    const clothoids::SplineTarget nt[] = { clothoids::SplineTarget::min_length, clothoids::SplineTarget::min_kappa2 };
    for (int k = 0; k < 2; ++k) {
      const double t0 = best_time_us(
          [&] {
            G2lib::ClothoidSplineG2 sp;
            try {
              sp.build_PN(n, d.x.data(), d.y.data(), theta.data(), tt[k]);
            } catch (const std::exception &) {}
            sink = sink + theta[0];
          },
          3);
      std::vector<double> ws(clothoids::spline_workspace_size(12));
      const double t1 = best_time_us([&] {
        static_cast<void>(clothoids::spline_angles_G2_optimal(d.x, d.y, nt[k], theta, ws));
        sink = sink + theta[0];
      });
      report(k == 0 ? "optimal spline P6, n = 12 (PIPAL vs new)" : "optimal spline P7, n = 12 (PIPAL vs new)",
             t0,
             t1,
             1);
    }
  }

  {
    const Dataset d = closed_shape(200);
    G2lib::ClothoidList L0{ "L" };
    L0.build_G2_cyclic(200, d.x.data(), d.y.data());
    clothoids::ClothoidList L1;
    static_cast<void>(L1.build_G2_cyclic(d.x, d.y));
    constexpr int N = 100000;
    const double t0 = best_time_us([&] {
      for (int i = 0; i < N; ++i) {
        double x, y;
        L0.eval(L0.length() * i / N, x, y);
        sink = sink + x;
      }
    });
    const double t1 = best_time_us([&] {
      for (int i = 0; i < N; ++i) {
        sink = sink + L1.eval(L1.length() * i / N).x;
      }
    });
    report("ClothoidList::eval, 199 segments", t0, t1, N);
    const double t2 = best_time_us([&] {
      std::size_t hint = 0;
      for (int i = 0; i < N; ++i) {
        const auto l = L1.locate(L1.length() * i / N, hint);
        hint         = l.index;
        sink         = sink + L1.segment(l.index).eval(l.s).x;
      }
    });
    report("ClothoidList::eval with hint (new only)", t0, t2, N);
  }

  // -- Closest point ------------------------------------------------------------------------------------------------
  {
    // Curves of the tests: lines, circles, clothoids with and without an inflection point, a spiral.
    const double P[][6] = {
      { 0, 0, 0, 0, 0, 2 },          { 1, -2, 0.3, 0.5, 0, 3 },           { 0, 0, 0, 0, 1, 2 },
      { -1, 3, 2.5, -0.7, 0.35, 4 }, { 0.5, 0.25, -1.2, 1.5, -2.0, 1.3 }, { 0, 0, 0, 0.2, 2.5, 6 }
    };
    std::vector<G2lib::ClothoidCurve> c0;
    std::vector<clothoids::ClothoidCurve> c1;
    for (const auto &p : P) {
      c0.emplace_back("c");
      c0.back().build(p[0], p[1], p[2], p[3], p[4], p[5]);
      c1.emplace_back(clothoids::CurveState{ p[0], p[1], p[2], p[3] }, p[4], p[5]);
    }
    constexpr int G = 40;  // G x G query points per curve
    const int N     = static_cast<int>(c1.size()) * G * G;
    for (const double offset : { 0.0, 0.3 }) {
      const double t0 = best_time_us([&] {
        for (const auto &c : c0) {
          for (int i = 0; i < G * G; ++i) {
            double x, y, s, t, d;
            c.closest_point_ISO(-3 + 6.0 * (i % G) / G, -3 + 6.0 * (i / G) / G, offset, x, y, s, t, d);
            sink = sink + d;
          }
        }
      });
      const double t1 = best_time_us([&] {
        for (const auto &c : c1) {
          for (int i = 0; i < G * G; ++i) {
            sink = sink + c.closest_point(-3 + 6.0 * (i % G) / G, -3 + 6.0 * (i / G) / G, offset).distance;
          }
        }
      });
      report(offset == 0 ? "ClothoidCurve closest point" : "ClothoidCurve closest point, offset", t0, t1, N);
    }
  }

  // A spiral of 256 turns: the original builds an AABB tree of the offset curve on the first query and keeps it.
  {
    G2lib::ClothoidCurve c0{ "c" };
    c0.build(0, 0, 0, 0, 1, std::sqrt(1024 * clothoids::pi));
    const clothoids::ClothoidCurve c1({ 0, 0, 0, 0 }, 1, std::sqrt(1024 * clothoids::pi));
    const clothoids::BoundingBox box = c1.bounding_box();
    constexpr int G                  = 40;
    auto qx                          = [&](int i) {
      return box.x_min - 1 + (box.x_max - box.x_min + 2) * (i % G) / (G - 1);
    };
    auto qy = [&](int i) {
      return box.y_min - 1 + (box.y_max - box.y_min + 2) * (i / G) / (G - 1);
    };
    for (const double offset : { 0.0, -0.3 }) {
      double x, y, s, t, d;
      c0.closest_point_ISO(qx(0), qy(0), offset, x, y, s, t, d);
      const double t0 = best_time_us([&] {
        for (int i = 0; i < G * G; ++i) {
          c0.closest_point_ISO(qx(i), qy(i), offset, x, y, s, t, d);
          sink = sink + d;
        }
      });
      const double t1 = best_time_us([&] {
        for (int i = 0; i < G * G; ++i) {
          sink = sink + c1.closest_point(qx(i), qy(i), offset).distance;
        }
      });
      report(offset == 0 ? "Curve closest point, 256 turns" : "Curve closest point, 256 turns, offset", t0, t1, G * G);
    }
  }

  // Lists: the original builds its AABB tree on the first query and keeps it; the index of the new one is built with
  // the list. The query points are on a grid over the bounding box of the list.
  auto list_closest = [](const char *name, const Dataset &d, bool g2, int G) {
    const int n = static_cast<int>(d.x.size());
    G2lib::ClothoidList L0{ "L" };
    clothoids::ClothoidList L1;
    if (g2) {
      L0.build_G2_cyclic(n, d.x.data(), d.y.data());
      static_cast<void>(L1.build_G2_cyclic(d.x, d.y));
    } else {
      L0.build_G1(n, d.x.data(), d.y.data());
      static_cast<void>(L1.build_G1(d.x, d.y));
    }
    const clothoids::BoundingBox b = L1.bounding_box();
    auto qx                        = [&](int i) {
      return b.x_min - 1 + (b.x_max - b.x_min + 2) * (i % G) / G;
    };
    auto qy = [&](int i) {
      return b.y_min - 1 + (b.y_max - b.y_min + 2) * (i / G) / G;
    };
    double max_difference = 0;
    for (int i = 0; i < G * G; ++i) {
      double x, y, s, t, dst;
      L0.closest_point_ISO(qx(i), qy(i), x, y, s, t, dst);
      max_difference = std::max(max_difference, std::abs(dst - L1.closest_point(qx(i), qy(i)).distance));
    }
    const double t0 = best_time_us([&] {
      for (int i = 0; i < G * G; ++i) {
        double x, y, s, t, dst;
        L0.closest_point_ISO(qx(i), qy(i), x, y, s, t, dst);
        sink = sink + dst;
      }
    });
    const double t1 = best_time_us([&] {
      for (int i = 0; i < G * G; ++i) {
        sink = sink + L1.closest_point(qx(i), qy(i)).distance;
      }
    });
    report(name, t0, t1, G * G);
    std::fprintf(stderr, "%-40s %12.1e\n", "  largest difference of the distances", max_difference);

    // a window of 5 segments, as when tracking a point along the list
    const int nseg  = L0.num_segments();
    const double t2 = best_time_us([&] {
      for (int i = 0; i < G * G; ++i) {
        const int first = (i * 7) % (nseg - 5);
        double x, y, s, t, dst;
        int segment;
        L0.closest_point_in_range_ISO(qx(i), qy(i), first, first + 4, x, y, s, t, dst, segment);
        sink = sink + dst;
      }
    });
    const double t3 = best_time_us([&] {
      for (int i = 0; i < G * G; ++i) {
        const auto first = static_cast<std::size_t>((i * 7) % (nseg - 5));
        sink             = sink + L1.closest_point_in_range(qx(i), qy(i), first, first + 4).distance;
      }
    });
    report("  in a range of 5 segments", t2, t3, G * G);
  };
  list_closest("ClothoidList closest point, 199 segments", closed_shape(200), true, 50);
  {
    // G1 list through a random walk of 10000 points
    Dataset walk{ { 0 }, { 0 } };
    unsigned state = 1;
    double angle   = 0;
    for (int i = 1; i < 10000; ++i) {
      state = state * 1664525u + 1013904223u;
      angle += 1.2 * (static_cast<double>(state >> 8) / 16777216.0 - 0.5);
      walk.x.push_back(walk.x.back() + std::cos(angle));
      walk.y.push_back(walk.y.back() + std::sin(angle));
    }
    list_closest("ClothoidList closest point, 9999 segments", walk, false, 50);
  }

  // Intersections. The original caches the AABB trees of the triangles of the offset curves in the objects: the
  // repeated calls below reuse them, which favors it.
  {
    unsigned state = 7;
    auto U         = [&] {
      state = state * 1664525u + 1013904223u;
      return static_cast<double>(state >> 8) / 8388608.0 - 1;
    };
    constexpr int P = 200;
    std::vector<G2lib::ClothoidCurve> a0, b0;
    std::vector<clothoids::ClothoidCurve> a1, b1;
    for (int k = 0; k < P; ++k) {
      const double pa[6] = { U(), U(), 3 * U(), 2 * U(), 2 * U(), 3 + 2 * U() };
      const double pb[6] = { U(), U(), 3 * U(), 2 * U(), 2 * U(), 3 + 2 * U() };
      a0.emplace_back("a");
      b0.emplace_back("b");
      a0.back().build(pa[0], pa[1], pa[2], pa[3], pa[4], pa[5]);
      b0.back().build(pb[0], pb[1], pb[2], pb[3], pb[4], pb[5]);
      a1.emplace_back(clothoids::CurveState{ pa[0], pa[1], pa[2], pa[3] }, pa[4], pa[5]);
      b1.emplace_back(clothoids::CurveState{ pb[0], pb[1], pb[2], pb[3] }, pb[4], pb[5]);
    }
    for (const double offset : { 0.0, 0.2 }) {
      std::size_t n0 = 0, n1 = 0;
      const double t0 = best_time_us([&] {
        n0 = 0;
        for (int k = 0; k < P; ++k) {
          G2lib::IntersectList ilist;
          a0[k].intersect_ISO(offset, b0[k], -offset, ilist);
          n0 += ilist.size();
        }
      });
      std::array<clothoids::Intersection, 64> out;
      const double t1 = best_time_us([&] {
        n1 = 0;
        for (int k = 0; k < P; ++k) {
          n1 += a1[k].intersect(b1[k], out, offset, -offset).count;
        }
      });
      report(offset == 0 ? "ClothoidCurve intersect (200 pairs)" : "ClothoidCurve intersect, offsets 0.2", t0, t1, P);
      std::fprintf(stderr, "%-40s %12zu %12zu\n", "  points found (original with duplicates)", n0, n1);
      // the first query of new curves: the original builds its trees
      const double t2 = best_time_us([&] {
        for (int k = 0; k < P; ++k) {
          G2lib::ClothoidCurve a{ "a" }, b{ "b" };
          a.build(a1[k].x_begin(),
                  a1[k].y_begin(),
                  a1[k].theta_begin(),
                  a1[k].kappa_begin(),
                  a1[k].dkappa(),
                  a1[k].length());
          b.build(b1[k].x_begin(),
                  b1[k].y_begin(),
                  b1[k].theta_begin(),
                  b1[k].kappa_begin(),
                  b1[k].dkappa(),
                  b1[k].length());
          G2lib::IntersectList ilist;
          a.intersect_ISO(offset, b, -offset, ilist);
          sink = sink + static_cast<double>(ilist.size());
        }
      });
      report("  first query of new curves", t2, t1, P);
    }
  }
  {
    // the closed curve of 199 segments and a copy rotated about its center
    const Dataset d = closed_shape(200);
    Dataset r       = d;
    for (std::size_t i = 0; i < d.x.size(); ++i) {
      r.x[i] = std::cos(0.3) * d.x[i] - std::sin(0.3) * d.y[i];
      r.y[i] = std::sin(0.3) * d.x[i] + std::cos(0.3) * d.y[i];
    }
    const int n = static_cast<int>(d.x.size());
    G2lib::ClothoidList A0{ "A" }, B0{ "B" };
    A0.build_G2_cyclic(n, d.x.data(), d.y.data());
    B0.build_G2_cyclic(n, r.x.data(), r.y.data());
    clothoids::ClothoidList A1, B1;
    static_cast<void>(A1.build_G2_cyclic(d.x, d.y));
    static_cast<void>(B1.build_G2_cyclic(r.x, r.y));
    for (const double offset : { 0.0, 0.1 }) {
      std::size_t n0 = 0, n1 = 0;
      const double t0 = best_time_us([&] {
        G2lib::IntersectList ilist;
        A0.intersect_ISO(offset, B0, -offset, ilist);
        n0 = ilist.size();
      });
      std::array<clothoids::Intersection, 256> out;
      const double t1 = best_time_us([&] {
        n1 = A1.intersect(B1, out, offset, -offset).count;
      });
      report(offset == 0 ? "ClothoidList intersect, 199 x 199" : "ClothoidList intersect, offsets 0.1", t0, t1, 1);
      std::fprintf(stderr, "%-40s %12zu %12zu\n", "  points found (original with duplicates)", n0, n1);
    }
  }
  {
    // a spiral of 16 turns and a copy rotated by 0.4: nearly parallel everywhere, 0.12 apart
    const Dataset d = spiral(200);
    const int n     = static_cast<int>(d.x.size());
    G2lib::ClothoidList A0{ "A" };
    A0.build_G2(n, d.x.data(), d.y.data(), 1.0, 4.0);
    G2lib::ClothoidList B0{ A0 };
    B0.rotate(0.4, 0, 0);
    clothoids::ClothoidList A1;
    static_cast<void>(A1.build_G2(d.x, d.y, 1.0, 4.0));
    clothoids::ClothoidList B1;
    static_cast<void>(B1.assign(A1));
    B1.rotate(0.4, 0, 0);
    std::size_t n0 = 0, n1 = 0;
    const double t0 = best_time_us([&] {
      G2lib::IntersectList ilist;
      A0.intersect(B0, ilist);
      n0 = ilist.size();
    });
    std::array<clothoids::Intersection, 256> out;
    const double t1 = best_time_us([&] {
      n1 = A1.intersect(B1, out).count;
    });
    report("ClothoidList intersect, rotated spiral", t0, t1, 1);
    std::fprintf(stderr, "%-40s %12zu %12zu\n", "  points found (original with duplicates)", n0, n1);
  }
  return 0;
}
