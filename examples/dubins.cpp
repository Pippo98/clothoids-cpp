// Dubins paths: shortest forward-only paths with bounded curvature, between two poses and through a waypoint.

#include <clothoids/clothoids.hpp>
#include <cstdio>
#include <utility>

int main() {
  constexpr double k_max = 0.5;

  const clothoids::Pose start{ .x = 0, .y = 0, .theta = 0.4 };
  const clothoids::Pose goal{ .x = 4, .y = 4, .theta = 2.5 };
  const clothoids::DubinsResult p = clothoids::build_dubins(start, goal, k_max);
  if (!p.ok()) {
    std::printf("failed: %s\n", clothoids::to_string(p.status).data());
    return 1;
  }
  std::printf("%s, length %.6f\n", clothoids::to_string(p.type).data(), p.length());
  for (const clothoids::ClothoidCurve &c : p.segments) {
    std::printf("  kappa %6.3f  L %8.5f\n", c.kappa_begin(), c.length());
  }

  // the gradient of the length with respect to the end angles, against finite differences
  constexpr double h      = 1e-6;
  clothoids::Pose start_h = start;
  clothoids::Pose goal_h  = goal;
  start_h.theta += h;
  goal_h.theta += h;
  const double d0 = (clothoids::build_dubins(start_h, goal, k_max).length() - p.length()) / h;
  const double d1 = (clothoids::build_dubins(start, goal_h, k_max).length() - p.length()) / h;
  std::printf("dL/dtheta0 %.6f (fd %.6f)  dL/dtheta1 %.6f (fd %.6f)\n",
              p.length_gradient.d_theta0,
              d0,
              p.length_gradient.d_theta1,
              d1);

  // a tighter turn makes the path shorter
  for (double k : { 0.25, 0.5, 1.0, 2.0 }) {
    const clothoids::DubinsResult r = clothoids::build_dubins({ 0, 0, 0 }, { 4, 4, clothoids::pi }, k);
    std::printf("k_max %4.2f: %s %8.4f\n", k, clothoids::to_string(r.type).data(), r.length());
  }

  // through the waypoint (2, 1), the angle there searched by each method
  using clothoids::Dubins3pMethod;
  const std::pair<const char *, Dubins3pMethod> methods[] = {
    { "sample", Dubins3pMethod::sample },
    { "pattern search", Dubins3pMethod::pattern_search },
    { "trichotomy + roots", Dubins3pMethod::pattern_trichotomy_bracket },
    { "ellipse", Dubins3pMethod::ellipse },
  };
  for (const auto &[name, method] : methods) {
    const clothoids::Dubins3pResult q = clothoids::build_dubins_3p({ 0, 0, 0 },
                                                                   { 2, 1 },
                                                                   { 4, 0, -1 },
                                                                   1.0,
                                                                   { .method = method });
    std::printf("%-20s length %.6f, theta at the waypoint %8.5f, %4d evaluations\n",
                name,
                q.length(),
                q.theta_middle(),
                q.evaluations);
  }

  // a route through several waypoints, greedily: each search keeps the path to the next waypoint and starts the
  // following one there, with the angle it found
  constexpr int n   = 5;
  const double wx[] = { 0, 3, 6, 6, 2 };
  const double wy[] = { 0, 2, 0, 4, 5 };
  clothoids::ClothoidList route;
  clothoids::Dubins3pResult q;
  double theta = 0;
  for (int i = 0; i + 2 < n; ++i) {
    const clothoids::Pose from{ wx[i], wy[i], theta };
    const clothoids::Vec2 via{ wx[i + 1], wy[i + 1] };
    const clothoids::Pose to{ wx[i + 2], wy[i + 2], clothoids::pi };
    q = clothoids::build_dubins_3p(from, via, to, k_max);
    if (!q.ok() || route.push_back(q.paths[0]) != clothoids::Status::ok) {
      return 1;
    }
    theta = q.theta_middle();
  }
  if (route.push_back(q.paths[1]) != clothoids::Status::ok) {
    return 1;
  }
  std::printf("route: %zu segments, length %.4f, ends at (%.4f, %.4f)\n",
              route.num_segments(),
              route.length(),
              route.x_end(),
              route.y_end());
  return 0;
}
