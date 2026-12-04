// G1 Hermite interpolation: one clothoid between two poses, and its derivatives with respect to the end angles and
// points, e.g. for optimizing the angles of a path.

#include <clothoids/clothoids.hpp>
#include <cmath>
#include <cstdio>

int main() {
  const clothoids::Pose start{ .x = 0, .y = 0, .theta = 0.3 };
  const clothoids::Pose goal{ .x = 4, .y = 1, .theta = -0.2 };
  const clothoids::G1Result r = clothoids::build_G1(start, goal);
  if (!r.ok()) {
    std::printf("failed: %s\n", clothoids::to_string(r.status).data());
    return 1;
  }
  const clothoids::ClothoidCurve &c = r.curve;
  std::printf("%d iterations: kappa %.6f -> %.6f, dkappa %.6f, L %.6f\n",
              r.iterations,
              c.kappa_begin(),
              c.kappa_end(),
              c.dkappa(),
              c.length());
  std::printf("int kappa^2 %.6f, kappa in [%.4f, %.4f], theta turns by %.4f\n",
              c.integral_curvature2(),
              c.kappa_range().min,
              c.kappa_range().max,
              c.theta_total_variation());

  const clothoids::G1ResultD d = clothoids::build_G1_D(start, goal);
  if (!d.ok()) {
    return 1;
  }
  const clothoids::G1Derivatives &g = d.derivatives;
  std::printf("dL/dtheta0 %9.5f  dL/dtheta1 %9.5f\n", g.length.d_theta0, g.length.d_theta1);
  std::printf("dkappa0/dtheta0 %9.5f  dkappa1/dtheta1 %9.5f\n", g.kappa0.d_theta0, g.kappa1.d_theta1);
  const clothoids::PointSensitivity &pl = d.point_derivatives.length;
  std::printf("dL/dx0 %9.5f  dL/dy0 %9.5f  dL/dx1 %9.5f  dL/dy1 %9.5f\n", pl.d_x0, pl.d_y0, pl.d_x1, pl.d_y1);

  // Newton on theta1 for the shortest clothoid, with the second derivatives
  clothoids::Pose end = goal;
  for (int it = 0; it < 10; ++it) {
    const clothoids::G1ResultDD dd = clothoids::build_G1_DD(start, end);
    if (!dd.ok()) {
      return 1;
    }
    const double grad = dd.derivatives.length.d_theta1;
    std::printf("theta1 %10.7f  L %.10f  dL/dtheta1 %9.2e\n", end.theta, dd.curve.length(), grad);
    if (std::abs(grad) < 1e-12) {
      break;
    }
    end.theta -= grad / dd.second_derivatives.length.d_theta1_theta1;
  }

  // the same poses joined segment by segment: a G1 list through points with given angles
  const double x[]     = { 0, 4, 8, 12 };
  const double y[]     = { 0, 1, 0, 2 };
  const double theta[] = { 0.3, -0.2, 0.0, 0.8 };
  clothoids::ClothoidList path;
  if (path.build_G1(x, y, theta) != clothoids::Status::ok) {
    return 1;
  }
  std::printf("\nG1 list: %zu segments, length %.4f, curvature jumps:", path.num_segments(), path.length());
  for (std::size_t i = 0; i + 1 < path.num_segments(); ++i) {
    std::printf(" %.4f", path.joint_gap(i).kappa);
  }
  std::printf(", largest %.4f\n", path.max_joint_gap().kappa);
  return 0;
}
