// Reeds-Shepp paths: a car that also drives backward, parking and a cost map of the lengths.

#include <clothoids/clothoids.hpp>
#include <cmath>
#include <cstdio>

namespace {

  void print(const char *name, const clothoids::ReedsSheppResult &p) {
    if (!p.ok()) {
      std::printf("%s failed: %s\n", name, clothoids::to_string(p.status).data());
      return;
    }
    std::printf("%s: %s, length %.4f\n", name, p.word.data(), p.length());
    for (std::size_t i = 0; i < p.count; ++i) {
      const clothoids::ClothoidCurve &c = p.segments[i];
      std::printf("  %-8s kappa %7.3f  L %7.4f\n", p.reverse[i] ? "backward" : "forward", c.kappa_begin(), c.length());
    }
  }

}  // namespace

int main() {
  constexpr double k_max = 1 / 4.5;  // turning radius 4.5 m

  // parallel parking: the slot is behind, on the right
  const clothoids::Pose car{ .x = 0, .y = 0, .theta = 0 };
  const clothoids::Pose slot{ .x = -6, .y = -2.5, .theta = 0 };
  const clothoids::ReedsSheppResult park = clothoids::build_reeds_shepp(car, slot, k_max);
  print("parallel parking", park);

  // the car along the path: its heading is the angle of the path, plus pi where it drives backward
  std::printf("%zu changes of direction\n\n%8s %8s %8s %8s %9s\n", park.gear_changes(), "s", "x", "y", "heading", "");
  for (int i = 0; i <= 8; ++i) {
    const double s          = park.length() * i / 8;
    const clothoids::Pose q = park.pose(s);
    std::printf("%8.3f %8.3f %8.3f %8.3f %9s\n",
                s,
                q.x,
                q.y,
                std::remainder(q.theta, 2 * clothoids::pi),
                park.backward(s) ? "backward" : "forward");
  }

  // as a list, e.g. to check it for collisions: the segments in the direction of travel
  clothoids::ClothoidList path;
  if (!ok(path.push_back(park))) {
    return 1;
  }
  std::printf("as a list: %zu segments, length %.4f\n", path.num_segments(), path.length());

  // turning around in a narrow street
  print("\nU-turn", clothoids::build_reeds_shepp(car, { 0, 3, clothoids::pi }, k_max));

  // the exhaustive search gives the same length, about ten times slower
  const double a = clothoids::reeds_shepp_length(car, { 3, 4, 2 }, k_max);
  const double e = clothoids::reeds_shepp_length(car, { 3, 4, 2 }, k_max, clothoids::ReedsSheppMethod::exhaustive);
  std::printf("\naccelerated %.12f  exhaustive %.12f\n", a, e);

  // the final heading free: to a waypoint
  print("\nto the point (3, 1)", clothoids::build_reeds_shepp_to_point(car, { 3, 1 }, k_max));

  // lengths only, as a planner uses them: the cost of reaching each cell of a grid
  std::printf("\ncost to reach the cells, start at the center heading +x\n");
  for (int j = 4; j >= -4; --j) {
    for (int i = -6; i <= 6; ++i) {
      std::printf("%5.1f", clothoids::reeds_shepp_length_to_point(car, { 2.0 * i, 2.0 * j }, k_max));
    }
    std::printf("\n");
  }
  return 0;
}
