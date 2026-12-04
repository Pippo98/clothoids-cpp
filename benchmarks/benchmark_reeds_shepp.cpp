// Time per query of the Reeds-Shepp solvers: the accelerated partition against the exhaustive search, the length
// alone and the path with its segments, for goals near the start (with cusps) and far from it.

#include <chrono>
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

#include "clothoids/reeds_shepp.hpp"

namespace {

  struct Query {
    double x0, y0, th0, x1, y1, th1, k;
  };

  std::vector<Query> queries(std::size_t n, double reach) {
    std::mt19937_64 g(17);
    std::uniform_real_distribution<double> U(-1, 1);
    std::vector<Query> q(n);
    for (auto &e : q) {
      e = { 0, 0, 0, reach * U(g), reach * U(g), clothoids::pi * U(g), 1 };
    }
    return q;
  }

  // Best of 9 runs over all the queries, in nanoseconds per query.
  template <class F>
  double ns_per_query(const std::vector<Query> &q, F &&f) {
    double best = 1e300;
    for (int r = 0; r < 9; ++r) {
      volatile double sink = 0;
      const auto t0        = std::chrono::steady_clock::now();
      for (const Query &e : q) {
        sink = sink + f(e);
      }
      const auto t1 = std::chrono::steady_clock::now();
      best          = std::min(best, std::chrono::duration<double, std::nano>(t1 - t0).count());
    }
    return best / static_cast<double>(q.size());
  }

}  // namespace

int main() {
  using clothoids::ReedsSheppMethod;
  std::printf("%-30s %14s %14s %9s\n", "nanoseconds per query", "accelerated", "exhaustive", "ratio");
  for (const double reach : { 2.0, 20.0 }) {
    const std::vector<Query> q = queries(200000, reach);
    for (const bool with_path : { false, true }) {
      auto query = [with_path](ReedsSheppMethod m) {
        return [with_path, m](const Query &e) {
          return with_path ? clothoids::build_reeds_shepp({ e.x0, e.y0, e.th0 }, { e.x1, e.y1, e.th1 }, e.k, m)
                                 .segments[0]
                                 .length()
                           : clothoids::reeds_shepp_length({ e.x0, e.y0, e.th0 }, { e.x1, e.y1, e.th1 }, e.k, m);
        };
      };
      const double a = ns_per_query(q, query(ReedsSheppMethod::accelerated));
      const double e = ns_per_query(q, query(ReedsSheppMethod::exhaustive));
      char name[64];
      std::snprintf(name, sizeof(name), "%s, goals within %g r", with_path ? "path" : "length", reach);
      std::printf("%-30s %14.1f %14.1f %8.1fx\n", name, a, e, e / a);
    }
  }
  return 0;
}
