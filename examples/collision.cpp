// Intersections and collisions: crossing roads, a shared stretch, a vehicle of finite width against obstacles, and
// repeated checks of candidate paths with a CollisionHint.

#include <array>
#include <clothoids/clothoids.hpp>
#include <cstdio>
#include <span>
#include <vector>

namespace {

  void print(std::span<const clothoids::Intersection> found) {
    for (const clothoids::Intersection &x : found) {
      if (x.overlap) {
        std::printf("  shared from s1 = %.4f to %.4f, s2 = %.4f to %.4f\n", x.s1, x.s1_end, x.s2, x.s2_end);
      } else {
        std::printf("  (%8.4f, %8.4f)  s1 = %8.4f (segment %zu)  s2 = %8.4f (segment %zu)\n",
                    x.point.x,
                    x.point.y,
                    x.s1,
                    x.segment1,
                    x.s2,
                    x.segment2);
      }
    }
  }

  const char *yes_no(bool b) {
    return b ? "yes" : "no";
  }

}  // namespace

int main() {
  const std::vector<double> x{ 0, 10, 20, 30, 40 };
  const std::vector<double> y{ 0, 6, 0, -6, 0 };
  clothoids::ClothoidList road;
  if (road.build_G2(x, y, 0.5, 0.5) != clothoids::Status::ok) {
    return 1;
  }

  std::printf("a straight road crossing it:\n");
  const clothoids::ClothoidCurve straight({ .x = 0, .y = 1, .theta = 0, .kappa = 0 }, 0, 40);  // dkappa, length
  print(road.intersect(straight));

  std::printf("its left edge, 2 m from the center:\n");
  print(road.intersect(straight, 2.0));
  std::printf("its right edge:\n");
  print(road.intersect(straight, -2.0));

  std::printf("a part of the road overlaps the road:\n");
  clothoids::ClothoidList part;
  if (road.trim(12, 25, part) != clothoids::Status::ok) {
    return 1;
  }
  print(road.intersect(part));

  // without heap: the intersections written to a buffer, which reports when it is too small
  std::array<clothoids::Intersection, 1> out;
  const clothoids::IntersectionResult r = road.intersect(straight, out);
  std::printf("a buffer of one place: %s, %zu places needed\n", clothoids::to_string(r.status).data(), r.count);

  // a parked car, its outline a closed polyline
  clothoids::ClothoidList car;
  const std::array<double, 5> cx{ 18, 22.5, 22.5, 18, 18 };
  const std::array<double, 5> cy{ 2.2, 2.2, 4.0, 4.0, 2.2 };
  if (car.build_polyline(cx, cy) != clothoids::Status::ok) {
    return 1;
  }
  // a vehicle 1.8 m wide driving the road: its sides are the offset curves at +-0.9 m
  std::printf("\nparked car: hits the center line %s, the left side %s, the right side %s\n",
              yes_no(road.collision(car)),
              yes_no(road.collision(car, 0.9)),
              yes_no(road.collision(car, -0.9)));
  // with a margin: the car outline grown by 0.5 m as well, outward is on the right of a counterclockwise outline
  constexpr double margin = -0.5;
  std::printf("with a margin of 0.5 m around the car: %s\n", yes_no(road.collision(car, 0.9, margin)));

  // a planner tries lateral shifts of the road and keeps the first one free of the car; the hint makes the
  // repeated checks start from the pair of segments that collided last time
  clothoids::CollisionHint hint;
  clothoids::ClothoidList candidate;
  for (int k = 0; k <= 10; ++k) {
    const double shift = 0.5 * k;
    if (candidate.assign(road) != clothoids::Status::ok) {
      return 1;
    }
    candidate.translate(0, -shift);
    const bool hit = candidate.collision(car, hint, 0.9) || candidate.collision(car, hint, -0.9);
    std::printf("%.1f m to the right: %s", shift, hit ? "collides" : "free\n");
    if (!hit) {
      break;
    }
    std::printf(", segments %zu and %zu\n", hint.segment1, hint.segment2);
  }
  return 0;
}
