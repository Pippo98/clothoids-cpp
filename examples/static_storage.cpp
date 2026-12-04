// Use without heap: a list that holds its storage and workspace, as a static variable on a microcontroller. The library
// is also built and run with -fno-exceptions -fno-rtti by the test suite with this file.

#include <array>
#include <clothoids/clothoids.hpp>
#include <cstdio>

namespace {

  // up to 32 segments, the G2 splines through up to 33 points (n points give n - 1 segments)
  clothoids::StaticClothoidList<32> path;

}  // namespace

int main() {
  const std::array<double, 7> x{ 0, 1.5, 3, 4.5, 6, 7.5, 9 };
  const std::array<double, 7> y{ 0, 0.8, 0.2, -0.6, 0.1, 0.9, 0 };

  // zero angle and curvature at both ends: n + 3 segments
  const clothoids::Status st = path.build_G2(x, y, { .theta = 0, .kappa = 0 }, { .theta = 0, .kappa = 0 });
  if (st != clothoids::Status::ok) {
    std::printf("build failed: %s\n", clothoids::to_string(st).data());
    return 1;
  }
  // continuity check of the curvature at the joints
  const double max_jump = path.max_joint_gap().kappa;
  std::printf("%zu segments, length %.6f, max curvature jump %.3e\n", path.num_segments(), path.length(), max_jump);
  // position of a point in the frame of the path: abscissa and lateral offset (positive on the left)
  const clothoids::ClosestPoint p = path.closest_point(5.0, 1.0);
  std::printf("point (5, 1): s = %.6f, t = %.6f on segment %zu\n", p.s, p.t, p.segment);
  return max_jump < 1e-8 && p.ok() ? 0 : 1;
}
