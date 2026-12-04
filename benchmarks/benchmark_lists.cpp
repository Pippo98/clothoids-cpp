// Dynamic (ClothoidList) against fixed capacity (FixedClothoidList) lists, the fixed one with and without the spatial
// index. Build it linked with the static and with the shared library to compare the two as well.

#include <algorithm>
#include <array>
#include <chrono>
#include <clothoids/clothoids.hpp>
#include <cmath>
#include <cstdio>
#include <vector>

namespace {

  using clock_type = std::chrono::steady_clock;

  volatile double sink = 0;

  // Best of several runs, in nanoseconds per operation.
  template <class F>
  double ns_per_op(F &&f, int ops, int repeat = 9) {
    double best = 1e300;
    for (int r = 0; r < repeat; ++r) {
      const auto t0 = clock_type::now();
      f();
      const auto t1 = clock_type::now();
      best          = std::min(best, std::chrono::duration<double, std::nano>(t1 - t0).count());
    }
    return best / ops;
  }

  // The ratio compares the lists that do the same work: both keep the spatial index up to date.
  void row(const char *name, double dynamic_ns, double fixed_ns, double unindexed_ns) {
    std::printf("%-44s %12.1f %12.1f %12.1f %8.2fx\n", name, dynamic_ns, fixed_ns, unindexed_ns, dynamic_ns / fixed_ns);
  }

  constexpr std::size_t max_points = 256;

  clothoids::ClothoidListBuffer<max_points + 3> buffer;
  clothoids::ClothoidListBuffer<max_points + 3> unindexed_buffer;  // its index is not used
  std::array<double, clothoids::list_workspace_size_v<max_points>> workspace;

  void spiral(std::size_t n, std::vector<double> &x, std::vector<double> &y) {
    x.clear();
    y.clear();
    for (std::size_t i = 0; i < n; ++i) {
      const double t = 0.5 * static_cast<double>(i);
      x.push_back((1 + 0.3 * t) * std::cos(t));
      y.push_back((1 + 0.3 * t) * std::sin(t));
    }
  }

}  // namespace

int main() {
  std::printf("%-44s %12s %12s %12s %9s\n", "nanoseconds per operation", "dynamic", "fixed", "fixed, no idx", "ratio");
  std::vector<double> x, y;
  constexpr std::size_t sizes[] = { 8, 27, 200 };
  for (std::size_t n : sizes) {
    spiral(n, x, y);
    char name[80];
    const int reps = n < 100 ? 2000 : 100;
    clothoids::FixedClothoidList F(buffer.segments, buffer.abscissae, buffer.index);
    clothoids::FixedClothoidList U(unindexed_buffer.segments, unindexed_buffer.abscissae);

    // ClothoidList::build_G2 without a workspace allocates it at each call; a new list also allocates its segments.
    const double t_new_list = ns_per_op(
        [&] {
          for (int r = 0; r < reps; ++r) {
            clothoids::ClothoidList L;
            static_cast<void>(L.build_G2(x, y, 1.0, 4.0));
            sink = sink + L.length();
          }
        },
        reps);
    clothoids::ClothoidList L;
    const double t_reused = ns_per_op(
        [&] {
          for (int r = 0; r < reps; ++r) {
            static_cast<void>(L.build_G2(x, y, 1.0, 4.0));
            sink = sink + L.length();
          }
        },
        reps);
    auto build_with_workspace = [&](clothoids::ClothoidListBase &list) {
      return ns_per_op(
          [&] {
            for (int r = 0; r < reps; ++r) {
              static_cast<void>(list.build_G2(x, y, 1.0, 4.0, workspace));
              sink = sink + list.length();
            }
          },
          reps);
    };
    const double t_dyn_ws    = build_with_workspace(L);
    const double t_fixed     = build_with_workspace(F);
    const double t_unindexed = build_with_workspace(U);
    std::snprintf(name, sizeof(name), "build_G2, n = %zu, new list each time", n);
    row(name, t_new_list, t_fixed, t_unindexed);
    std::snprintf(name, sizeof(name), "build_G2, n = %zu, reused list", n);
    row(name, t_reused, t_fixed, t_unindexed);
    std::snprintf(name, sizeof(name), "build_G2, n = %zu, reused list and workspace", n);
    row(name, t_dyn_ws, t_fixed, t_unindexed);

    // evaluation
    constexpr int N  = 200000;
    const double len = L.length();
    auto eval_random = [&](const clothoids::ClothoidListBase &list) {
      return ns_per_op(
          [&] {
            for (int i = 0; i < N; ++i) {
              sink = sink + list.eval(len * ((i * 7919) % N) / N).x;
            }
          },
          N);
    };
    std::snprintf(name, sizeof(name), "eval, random s, %zu segments", n - 1);
    row(name, eval_random(L), eval_random(F), eval_random(U));
    auto theta_sorted = [&](const clothoids::ClothoidListBase &list) {
      return ns_per_op(
          [&] {
            double s = 0;
            for (int i = 0; i < N; ++i) {
              s += list.theta(len * i / N);
            }
            sink = s;
          },
          N);
    };
    std::snprintf(name, sizeof(name), "theta, sorted s, %zu segments", n - 1);
    row(name, theta_sorted(L), theta_sorted(F), theta_sorted(U));

    // intersections with the spiral rotated by 0.4: the scan of the list without index tries all the pairs of boxes
    clothoids::ClothoidList R;
    static_cast<void>(R.assign(L));
    R.rotate(0.4, 0, 0);
    std::array<clothoids::Intersection, 512> crossings;
    auto intersect = [&](const clothoids::ClothoidListBase &list) {
      return ns_per_op(
          [&] {
            for (int r = 0; r < 10; ++r) {
              sink = sink + static_cast<double>(list.intersect(R, crossings).count);
            }
          },
          10);
    };
    std::snprintf(name, sizeof(name), "intersect with a copy, %zu segments", n - 1);
    row(name, intersect(L), intersect(F), intersect(U));
  }

  // filling a list one segment at a time
  {
    constexpr int n    = 256;
    constexpr int reps = 2000;
    const clothoids::ClothoidCurve c({ 0, 0, 0, 0.1 }, 0.01, 1);
    clothoids::FixedClothoidList F(buffer.segments, buffer.abscissae, buffer.index);
    clothoids::FixedClothoidList U(unindexed_buffer.segments, unindexed_buffer.abscissae);
    const double t_dyn = ns_per_op(
        [&] {
          for (int r = 0; r < reps; ++r) {
            clothoids::ClothoidList L;
            for (int i = 0; i < n; ++i) {
              static_cast<void>(L.push_back(c));
            }
            sink = sink + L.length();
          }
        },
        reps * n);
    auto fill = [&](clothoids::FixedClothoidList &list) {
      return ns_per_op(
          [&] {
            for (int r = 0; r < reps; ++r) {
              list.clear();
              for (int i = 0; i < n; ++i) {
                static_cast<void>(list.push_back(c));
              }
              sink = sink + list.length();
            }
          },
          reps * n);
    };
    row("push_back, 256 segments into a new list", t_dyn, fill(F), fill(U));
  }

  // single curve: theta and kappa are inline, eval calls into the library
  {
    constexpr int N = 1000000;
    const clothoids::ClothoidCurve c({ 0.5, 0.25, -1.2, 1.5 }, -2.0, 1.3);
    const double t_tk = ns_per_op(
        [&] {
          double s = 0;
          for (int i = 0; i < N; ++i) {
            s += c.theta(1e-6 * i) + c.kappa(1e-6 * i);
          }
          sink = s;
        },
        N);
    const double t_eval = ns_per_op(
        [&] {
          double s = 0;
          for (int i = 0; i < N; ++i) {
            s += c.eval(1e-6 * i).x;
          }
          sink = s;
        },
        N);
    std::printf("\nClothoidCurve: theta + kappa %.2f ns, eval %.2f ns\n", t_tk, t_eval);
  }

  // Collision checks of a path of 50 segments with moved copies of itself, and the same checks repeated with a
  // CollisionHint, as a planner checks a path that moves a little at a time.
  {
    std::vector<double> px, py;
    for (int i = 0; i <= 50; ++i) {
      px.push_back(1.6 * i);
      py.push_back(3 * std::sin(0.4 * i));
    }
    clothoids::ClothoidList L;
    static_cast<void>(L.build_G2(px, py, 0.0, 0.0));
    std::printf("\nnanoseconds per collision check, a path of %zu segments\n", L.num_segments());
    auto copies = [&](double angle, double step, double dy) {
      std::vector<clothoids::ClothoidList> v(64);
      for (std::size_t k = 0; k < v.size(); ++k) {
        static_cast<void>(v[k].assign(L));
        v[k].rotate(angle + step * static_cast<double>(k), 40 + 0.05 * static_cast<double>(k), 0);
        v[k].translate(0, dy);
      }
      return v;
    };
    auto check = [&](const char *name, const std::vector<clothoids::ClothoidList> &v, double offset) {
      constexpr int reps = 200;
      const int ops      = reps * static_cast<int>(v.size());
      const double plain = ns_per_op(
          [&] {
            for (int r = 0; r < reps; ++r) {
              for (const clothoids::ClothoidList &m : v) {
                sink = sink + static_cast<double>(L.collision(m, offset, offset));
              }
            }
          },
          ops);
      clothoids::CollisionHint hint;
      const double hinted = ns_per_op(
          [&] {
            for (int r = 0; r < reps; ++r) {
              for (const clothoids::ClothoidList &m : v) {
                sink = sink + static_cast<double>(L.collision(m, hint, offset, offset));
              }
            }
          },
          ops);
      std::printf("%-60s %10.1f %10.1f (hint)\n", name, plain, hinted);
    };
    check("far apart", copies(0, 0, 100), 0);
    check("parallel, 1 apart, no collision", copies(0, 0, 1), 0);
    check("crossing at 3 to 9 degrees, offsets 0.3", copies(0.05, 0.001, 0), 0.3);
    check("crossing at 34 to 41 degrees, offsets 0.3", copies(0.6, 0.002, 0), 0.3);
  }
  return 0;
}
