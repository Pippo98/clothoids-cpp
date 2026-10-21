// Join two curve states (position, angle and curvature) with three clothoids
// and sample the result.

#include <clothoids/clothoids.hpp>
#include <cstdio>

int main() {
  const clothoids::CurveState start{ 0, 0, 0.5, 0.2 };  // x, y, theta, kappa
  const clothoids::CurveState goal{ 6, 2, -1.0, -0.3 };

  const clothoids::G2Solution<3> sol = clothoids::solve_G2_3arc(start, goal);
  if (!sol.ok()) {
    std::printf("solver failed: %s\n", clothoids::to_string(sol.status).data());
    return 1;
  }
  std::printf("converged in %d iterations, length %.6f\n",
              sol.iterations,
              sol.length());
  for (const clothoids::ClothoidCurve &c : sol.segments) {
    std::printf(
        "  x0 = %9.5f  y0 = %9.5f  theta0 = %9.5f  kappa0 = %9.5f  dkappa = "
        "%9.5f  L = %8.5f\n",
        c.x_begin(),
        c.y_begin(),
        c.theta_begin(),
        c.kappa_begin(),
        c.dkappa(),
        c.length());
  }

  // the three segments as one curve
  clothoids::ClothoidList path;
  path.push_back(sol);
  std::printf("\n%10s %10s %10s %10s %10s\n", "s", "x", "y", "theta", "kappa");
  std::size_t hint = 0;
  for (int i = 0; i <= 10; ++i) {
    const double s                     = path.length() * i / 10;
    const clothoids::SegmentLocation l = path.locate(s, hint);  // O(1) in order
    hint                               = l.index;
    const clothoids::CurveState p      = path.segment(l.index).state(l.s);
    std::printf("%10.5f %10.5f %10.5f %10.5f %10.5f\n",
                s,
                p.x,
                p.y,
                p.theta,
                p.kappa);
  }
  return 0;
}
