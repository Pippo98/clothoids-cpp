// Dynamic (ClothoidList) against fixed capacity (FixedClothoidList) lists.
// Build it linked with the static and with the shared library to compare
// the two as well.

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
      best          = std::min(
          best,
          std::chrono::duration<double, std::nano>(t1 - t0).count());
    }
    return best / ops;
  }

  void row(const char *name, double dynamic_ns, double fixed_ns) {
    std::printf("%-44s %12.1f %12.1f %8.2fx\n",
                name,
                dynamic_ns,
                fixed_ns,
                dynamic_ns / fixed_ns);
  }

  constexpr std::size_t max_points = 256;

  clothoids::ClothoidListBuffer<max_points + 3> buffer;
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
  std::printf("%-44s %12s %12s %9s\n",
              "nanoseconds per operation",
              "dynamic",
              "fixed",
              "ratio");
  std::vector<double> x, y;
  constexpr std::size_t sizes[] = { 8, 27, 200 };
  for (std::size_t n : sizes) {
    spiral(n, x, y);
    char name[80];
    const int reps = n < 100 ? 2000 : 100;
    clothoids::FixedClothoidList F(buffer.segments, buffer.abscissae);

    // ClothoidList::build_G2 without a workspace allocates it at each call;
    // a new list also allocates its segments.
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
    const double t_dyn_ws = ns_per_op(
        [&] {
          for (int r = 0; r < reps; ++r) {
            static_cast<void>(L.build_G2(x, y, 1.0, 4.0, workspace));
            sink = sink + L.length();
          }
        },
        reps);
    const double t_fixed = ns_per_op(
        [&] {
          for (int r = 0; r < reps; ++r) {
            static_cast<void>(F.build_G2(x, y, 1.0, 4.0, workspace));
            sink = sink + F.length();
          }
        },
        reps);
    std::snprintf(name,
                  sizeof(name),
                  "build_G2, n = %zu, new list each time",
                  n);
    row(name, t_new_list, t_fixed);
    std::snprintf(name, sizeof(name), "build_G2, n = %zu, reused list", n);
    row(name, t_reused, t_fixed);
    std::snprintf(name,
                  sizeof(name),
                  "build_G2, n = %zu, reused list and workspace",
                  n);
    row(name, t_dyn_ws, t_fixed);

    // evaluation
    constexpr int N       = 200000;
    const double len      = L.length();
    const double t_eval_d = ns_per_op(
        [&] {
          for (int i = 0; i < N; ++i) {
            sink = sink + L.eval(len * ((i * 7919) % N) / N).x;
          }
        },
        N);
    const double t_eval_f = ns_per_op(
        [&] {
          for (int i = 0; i < N; ++i) {
            sink = sink + F.eval(len * ((i * 7919) % N) / N).x;
          }
        },
        N);
    std::snprintf(name, sizeof(name), "eval, random s, %zu segments", n - 1);
    row(name, t_eval_d, t_eval_f);
    const double t_theta_d = ns_per_op(
        [&] {
          double s = 0;
          for (int i = 0; i < N; ++i) {
            s += L.theta(len * i / N);
          }
          sink = s;
        },
        N);
    const double t_theta_f = ns_per_op(
        [&] {
          double s = 0;
          for (int i = 0; i < N; ++i) {
            s += F.theta(len * i / N);
          }
          sink = s;
        },
        N);
    std::snprintf(name, sizeof(name), "theta, sorted s, %zu segments", n - 1);
    row(name, t_theta_d, t_theta_f);
  }

  // filling a list one segment at a time
  {
    constexpr int n    = 256;
    constexpr int reps = 2000;
    const clothoids::ClothoidCurve c(0, 0, 0, 0.1, 0.01, 1);
    clothoids::FixedClothoidList F(buffer.segments, buffer.abscissae);
    const double t_dyn = ns_per_op(
        [&] {
          for (int r = 0; r < reps; ++r) {
            clothoids::ClothoidList L;
            for (int i = 0; i < n; ++i) {
              L.push_back(c);
            }
            sink = sink + L.length();
          }
        },
        reps * n);
    const double t_fix = ns_per_op(
        [&] {
          for (int r = 0; r < reps; ++r) {
            F.clear();
            for (int i = 0; i < n; ++i) {
              F.push_back(c);
            }
            sink = sink + F.length();
          }
        },
        reps * n);
    row("push_back, 256 segments into a new list", t_dyn, t_fix);
  }

  // single curve accessors (calls into the library)
  {
    constexpr int N = 1000000;
    const clothoids::ClothoidCurve c(0.5, 0.25, -1.2, 1.5, -2.0, 1.3);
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
    std::printf("\nClothoidCurve: theta + kappa %.2f ns, eval %.2f ns\n",
                t_tk,
                t_eval);
  }
  return 0;
}
