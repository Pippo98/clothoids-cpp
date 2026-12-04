// A closed race track built from its curvature profile: parts of it, its borders, sampling for drawing, and
// transformations.

#include <clothoids/clothoids.hpp>
#include <cmath>
#include <cstdio>
#include <vector>

int main() {
  // straight, clothoid into a 180 degree corner of radius 20, straight, same corner: an oval
  constexpr double r   = 20;
  constexpr double l   = 15;                     // length of the transition clothoids
  constexpr double arc = clothoids::pi * r - l;  // the corner turns by pi in total
  const std::vector<double> s{ 0,
                               100,
                               100 + l,
                               100 + l + arc,
                               100 + 2 * l + arc,
                               200 + 2 * l + arc,
                               200 + 3 * l + arc,
                               200 + 3 * l + 2 * arc,
                               200 + 4 * l + 2 * arc };
  const std::vector<double> kappa{ 0, 0, 1 / r, 1 / r, 0, 0, 1 / r, 1 / r, 0 };

  clothoids::ClothoidList track;
  if (track.build_from_curvature({ .x = 0, .y = 0, .theta = 0 }, s, kappa) != clothoids::Status::ok) {
    return 1;
  }
  const clothoids::JointGap closing = track.closing_gap();
  std::printf("%zu segments, length %.4f, closes within %.1e, angle %.1e\n",
              track.num_segments(),
              track.length(),
              std::hypot(closing.x, closing.y),
              closing.theta);
  track.make_closed();
  std::printf("closed: s = -10 and s = length - 10 are the same point: (%.4f, %.4f) (%.4f, %.4f)\n",
              track.X(-10),
              track.Y(-10),
              track.X(track.length() - 10),
              track.Y(track.length() - 10));

  // the breakpoints give the list back
  std::vector<double> bx, by, bs, btheta, bkappa;
  for (std::size_t i = 0; i <= track.num_segments(); ++i) {
    const clothoids::CurveState q = i < track.num_segments() ? track.segment(i).state_begin() : track.state_end();
    bx.push_back(q.x);
    by.push_back(q.y);
    btheta.push_back(q.theta);
    bkappa.push_back(q.kappa);
    bs.push_back(track.abscissae()[i]);
  }
  clothoids::ClothoidList copy;
  if (copy.build_from_nodes(bx, by, bs, btheta, bkappa) != clothoids::Status::ok) {
    return 1;
  }
  std::printf("rebuilt from the nodes, at s = 200: (%.6f, %.6f), original (%.6f, %.6f)\n",
              copy.X(200),
              copy.Y(200),
              track.X(200),
              track.Y(200));

  // a sector across the start line: on a closed list trim goes forward across the closing point
  clothoids::ClothoidList sector;
  if (track.trim(track.length() - 30, 50, sector) != clothoids::Status::ok) {
    return 1;
  }
  std::printf("sector: %zu segments, length %.4f, starts at (%.4f, %.4f)\n",
              sector.num_segments(),
              sector.length(),
              sector.x_begin(),
              sector.y_begin());

  // the borders, 6 m to each side
  constexpr double half_width      = 6;
  const clothoids::BoundingBox box = track.bounding_box(-half_width);
  std::printf("inner border %.4f m, outer border %.4f m\n", track.length(half_width), track.length(-half_width));
  std::printf("outer border in [%.3f, %.3f] x [%.3f, %.3f]\n", box.x_min, box.x_max, box.y_min, box.y_max);

  // points to draw the outer border: the tangent turns at most 5 degrees, at most 10 m between two points
  const std::vector<double> draw = track.sample(5 * clothoids::pi / 180, 10, -half_width);
  std::printf("outer border drawn with %zu points:", draw.size());
  for (std::size_t i = 0; i < draw.size(); i += draw.size() / 6) {
    const clothoids::Vec2 p = track.eval(draw[i], -half_width);
    std::printf(" (%.1f, %.1f)", p.x, p.y);
  }
  std::printf("\n");

  // the same track moved to another place and driven the other way
  clothoids::ClothoidList other;
  if (other.assign(track) != clothoids::Status::ok) {
    return 1;
  }
  other.rotate(clothoids::half_pi, 0, 0);
  other.translate(300, 0);
  other.reverse();
  std::printf("moved and reversed: starts at (%.4f, %.4f) heading %.4f, corners curvature %.4f\n",
              other.x_begin(),
              other.y_begin(),
              other.theta_begin(),
              other.kappa(other.length() - 100 - l - arc / 2));

  // the sector, then a pit lane leaving it
  clothoids::ClothoidList pit;
  if (pit.push_back(sector) != clothoids::Status::ok ||
      pit.push_back_G1({ .x = sector.x_end() + 40, .y = sector.y_end() - 15, .theta = 0 }) != clothoids::Status::ok) {
    return 1;
  }
  std::printf("sector and pit lane: %zu segments, length %.4f\n", pit.num_segments(), pit.length());
  return 0;
}
