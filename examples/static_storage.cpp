// Use without heap: fixed capacity list and workspace in static storage, as on a microcontroller. The library is also
// built and run with -fno-exceptions -fno-rtti by the test suite with this file.

#include <array>
#include <clothoids/clothoids.hpp>
#include <cstdio>

namespace {

  constexpr std::size_t max_points = 32;

  clothoids::ClothoidListBuffer<max_points + 3> buffer;
  clothoids::FixedClothoidList path(buffer.segments, buffer.abscissae, buffer.index);
  std::array<double, clothoids::list_workspace_size_v<max_points>> workspace;

}  // namespace

int main() {
  const std::array<double, 7> x{ 0, 1.5, 3, 4.5, 6, 7.5, 9 };
  const std::array<double, 7> y{ 0, 0.8, 0.2, -0.6, 0.1, 0.9, 0 };

  const clothoids::Status st = path.build_G2(x, y, 0.0, 0.0, 0.0, 0.0, workspace);
  if (st != clothoids::Status::ok) {
    std::printf("build failed: %s\n", clothoids::to_string(st).data());
    return 1;
  }
  // continuity check of the curvature at the joints
  double max_jump = 0;
  for (std::size_t i = 0; i + 1 < path.num_segments(); ++i) {
    const double jump = path.segment(i).kappa_end() - path.segment(i + 1).kappa_begin();
    max_jump          = jump > max_jump ? jump : (-jump > max_jump ? -jump : max_jump);
  }
  std::printf("%zu segments, length %.6f, max curvature jump %.3e\n", path.num_segments(), path.length(), max_jump);
  // position of a point in the frame of the path: abscissa and lateral offset (positive on the left, ISO)
  const clothoids::ClosestPoint p = path.closest_point_ISO(5.0, 1.0);
  std::printf("point (5, 1): s = %.6f, t = %.6f on segment %zu\n", p.s, p.t, p.segment);
  return max_jump < 1e-8 && p.ok() ? 0 : 1;
}
