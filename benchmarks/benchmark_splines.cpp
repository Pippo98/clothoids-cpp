// Spline angles from the default guess (cold start) against a warm start from the solution for the same points moved
// by an offset along y, as in an optimizer that moves the points by small steps; and the cost of the adjoint.

#include <algorithm>
#include <chrono>
#include <clothoids/clothoids.hpp>
#include <cmath>
#include <cstdio>
#include <vector>

namespace {

  using clock_type = std::chrono::steady_clock;

  volatile double sink = 0;

  // Best of several runs, in microseconds per operation.
  template <class F>
  double us_per_op(F &&f, int ops, int repeat = 9) {
    double best = 1e300;
    for (int r = 0; r < repeat; ++r) {
      const auto t0 = clock_type::now();
      f();
      const auto t1 = clock_type::now();
      best          = std::min(best, std::chrono::duration<double, std::micro>(t1 - t0).count());
    }
    return best / ops;
  }

  struct Points {
    std::vector<double> x, y;
  };

  // An open wiggly line, or a closed loop (last point = first point).
  Points points(std::size_t n, bool closed) {
    Points p;
    for (std::size_t k = 0; k < n; ++k) {
      const double i = static_cast<double>(k);
      if (closed) {
        const double t = 2 * M_PI * i / static_cast<double>(n - 1);
        const double r = 30 + 4 * std::sin(3 * t);
        p.x.push_back(r * std::cos(t));
        p.y.push_back(0.7 * r * std::sin(t));
      } else {
        p.x.push_back(2 * i + 0.3 * std::sin(1.7 * i));
        p.y.push_back(1.5 * std::sin(0.6 * i) + 0.2 * std::cos(2.3 * i));
      }
    }
    if (closed) {
      p.x.back() = p.x[0];
      p.y.back() = p.y[0];
    }
    return p;
  }

  void run(std::size_t n, bool closed) {
    const Points p = points(n, closed);
    std::vector<double> ws(clothoids::spline_workspace_size(n)), theta0(n), theta(n);
    clothoids::SplineOptions cold;
    clothoids::SplineOptions warm;
    warm.warm_start = true;
    auto solve      = [&](const std::vector<double> &y, std::vector<double> &t, const clothoids::SplineOptions &o) {
      return closed ? clothoids::spline_angles_G2_cyclic(p.x, y, t, ws, o)
                    : clothoids::spline_angles_G2(p.x, y, 0.4, -0.2, t, ws, o);
    };
    if (!solve(p.y, theta0, cold).ok()) {
      std::printf("%s, n = %zu: the spline does not converge\n", closed ? "P2" : "P1", n);
      return;
    }
    constexpr int ops = 200;
    for (double offset : { 1e-4, 1e-3, 1e-2, 1e-1 }) {
      std::vector<double> y = p.y;
      for (std::size_t i = 0; i < n; ++i) {
        y[i] += offset * std::sin(0.9 * static_cast<double>(i));
      }
      if (closed) {
        y.back() = y[0];
      }
      int it_cold = 0;
      int it_warm = 0;
      auto time   = [&](const clothoids::SplineOptions &o, int &iterations) {
        return us_per_op(
            [&] {
              for (int k = 0; k < ops; ++k) {
                theta      = theta0;
                iterations = solve(y, theta, o).iterations;
                sink       = sink + theta[n / 2];
              }
            },
            ops);
      };
      const double t_cold = time(cold, it_cold);
      const double t_warm = time(warm, it_warm);
      std::printf("%s, n = %3zu, offset %.0e %10.1f (%d) %10.1f (%d) %7.2fx\n",
                  closed ? "P2" : "P1",
                  n,
                  offset,
                  t_cold,
                  it_cold,
                  t_warm,
                  it_warm,
                  t_cold / t_warm);
    }

    // the adjoint at the solution, against one cold solve
    std::vector<clothoids::SegmentGradient> g(n - 1, clothoids::SegmentGradient{ 1, 0, 0, 0 });
    std::vector<double> dx(n), dy(n);
    const double t_adjoint = us_per_op(
        [&] {
          for (int k = 0; k < ops; ++k) {
            const auto r = closed ? clothoids::spline_adjoint_G2_cyclic(p.x, p.y, theta0, g, dx, dy, ws)
                                  : clothoids::spline_adjoint_G2(p.x, p.y, theta0, g, dx, dy, ws);
            sink         = sink + dx[n / 2] + static_cast<double>(r.ok());
          }
        },
        ops);
    std::printf("%s, n = %3zu, adjoint %18.1f\n", closed ? "P2" : "P1", n, t_adjoint);
  }

}  // namespace

int main() {
  std::printf("microseconds per call (Newton iterations)    cold start   warm start   speedup\n");
  for (bool closed : { false, true }) {
    for (std::size_t n : { 30u, 200u }) {
      run(n, closed);
    }
  }
  return 0;
}
