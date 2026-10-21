// Run the same computations with the original library (G2lib) and with this
// one (clothoids) and print the timings. Both libraries are linked in the
// same executable: their symbols live in different namespaces.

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
      best          = std::min(
          best,
          std::chrono::duration<double, std::micro>(t1 - t0).count());
    }
    return best;
  }

  void report(const char *name, double t_original, double t_new, int ops) {
    std::fprintf(stderr,
                 "%-40s %12.3f %12.3f %8.2fx\n",
                 name,
                 t_original / ops,
                 t_new / ops,
                 t_original / t_new);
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
  std::fprintf(stderr,
               "%-40s %12s %12s %9s\n",
               "microseconds per operation",
               "original",
               "new",
               "speedup");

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
        const auto m   = clothoids::generalized_fresnel_moments<3>(
            a,
            2.0 * (i % 7) - 6,
            0.3);
        sink = sink + m.C[2] + m.S[2];
      }
    });
    report(amax < 1 ? "generalized_fresnel<3>, |a| < 0.01"
                    : "generalized_fresnel<3>, |a| < 10",
           t0,
           t1,
           N);
  }

  {
    constexpr int N = 100000;
    G2lib::ClothoidCurve c0{ "c" };
    c0.build(0.5, 0.25, -1.2, 1.5, -2.0, 1.3);
    const clothoids::ClothoidCurve c1(0.5, 0.25, -1.2, 1.5, -2.0, 1.3);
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
        c.build_G1(0,
                   0,
                   -3 + 6.0 * (i % 101) / 100,
                   1,
                   0.3,
                   -3 + 6.0 * (i % 37) / 36);
        sink = sink + c.length();
      }
    });
    const double t1 = best_time_us([&] {
      for (int i = 0; i < N; ++i) {
        const auto r = clothoids::build_G1(0,
                                           0,
                                           -3 + 6.0 * (i % 101) / 100,
                                           1,
                                           0.3,
                                           -3 + 6.0 * (i % 37) / 36);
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
        c.build_G1_D(0,
                     0,
                     -3 + 6.0 * (i % 101) / 100,
                     1,
                     0.3,
                     -3 + 6.0 * (i % 37) / 36,
                     G);
        sink = sink + G.k__L;
      }
    });
    const double t1 = best_time_us([&] {
      for (int i = 0; i < N; ++i) {
        const auto r = clothoids::build_G1_D(0,
                                             0,
                                             -3 + 6.0 * (i % 101) / 100,
                                             1,
                                             0.3,
                                             -3 + 6.0 * (i % 37) / 36);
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
        sink = sink +
               clothoids::solve_G2_3arc({ 0, 0, th0, k0 }, { 1, 0, th1, k1 })
                   .iterations;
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
    std::vector<double> ws(
        clothoids::list_workspace_size(static_cast<std::size_t>(n)));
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
    std::vector<double> ws(
        clothoids::list_workspace_size(static_cast<std::size_t>(n)));
    clothoids::ClothoidList L1;
    const double t1 = best_time_us([&] {
      static_cast<void>(L1.build_G2_cyclic(d.x, d.y, ws));
      sink = sink + L1.length();
    });
    char name[64];
    std::snprintf(name,
                  sizeof(name),
                  "ClothoidList::build_G2_cyclic, n = %d",
                  n);
    report(name, t0, t1, 1);
  }

  {
    const Dataset d = spiral(12);
    const int n     = 12;
    std::vector<double> theta(12);
    const G2lib::TargetType tt[]       = { G2lib::TargetType::P6,
                                           G2lib::TargetType::P7 };
    const clothoids::SplineTarget nt[] = {
      clothoids::SplineTarget::min_length,
      clothoids::SplineTarget::min_kappa2
    };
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
        static_cast<void>(
            clothoids::spline_angles_G2_optimal(d.x, d.y, nt[k], theta, ws));
        sink = sink + theta[0];
      });
      report(k == 0 ? "optimal spline P6, n = 12 (PIPAL vs new)"
                    : "optimal spline P7, n = 12 (PIPAL vs new)",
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
  return 0;
}
