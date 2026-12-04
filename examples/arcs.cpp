// Segments, circle arcs, biarcs and polylines: curves of constant curvature, with every operation of the clothoids.

#include <array>
#include <clothoids/clothoids.hpp>
#include <cmath>
#include <cstdio>

namespace {

  void print(const char *name, const clothoids::ClothoidCurve &c) {
    std::printf("%-22s from (%6.3f, %6.3f) to (%6.3f, %6.3f)  theta %7.4f -> %7.4f  kappa %7.4f  L %7.4f\n",
                name,
                c.x_begin(),
                c.y_begin(),
                c.x_end(),
                c.y_end(),
                c.theta_begin(),
                c.theta_end(),
                c.kappa_begin(),
                c.length());
  }

}  // namespace

int main() {
  const clothoids::ArcResult seg = clothoids::build_segment({ 0, 0 }, { 3, 4 });
  const clothoids::ArcResult g1  = clothoids::build_arc_G1({ 0, 0, 0 }, { 2, 2 });
  const clothoids::ArcResult p3  = clothoids::build_arc_3P({ -1, 0 }, { 0, 1 }, { 1, 0 });
  if (!seg.ok() || !g1.ok() || !p3.ok()) {
    return 1;
  }
  print("segment", seg.curve);
  print("arc, initial tangent", g1.curve);
  print("arc through 3 points", p3.curve);
  // a point behind the tangent has no arc
  std::printf("arc to a point behind: %s\n",
              clothoids::to_string(clothoids::build_arc_G1({ 0, 0, 0 }, { -1, 0 }).status).data());

  // biarcs: two arcs joining two poses, or through three points
  const clothoids::BiarcResult b = clothoids::build_biarc({ 0, 0, 0.3 }, { 4, 1, -0.4 });
  if (!b.ok()) {
    return 1;
  }
  print("biarc, first", b.segments[0]);
  print("biarc, second", b.segments[1]);
  const clothoids::CurveState m = b.state_middle();
  std::printf("they meet at (%.4f, %.4f), theta %.4f; total length %.4f\n", m.x, m.y, m.theta, b.length());

  const clothoids::BiarcResult b3 = clothoids::build_biarc_3P({ 0, 0 }, { 2, 1.5 }, { 4, 0 });
  if (!b3.ok()) {
    return 1;
  }
  print("biarc 3P, first", b3.segments[0]);
  print("biarc 3P, second", b3.segments[1]);

  // a path made of arcs and segments, appended one at a time from the end of the list
  clothoids::ClothoidList path;
  if (path.push_back(seg.curve) != clothoids::Status::ok ||
      path.push_back_biarc({ 6, 4, 0 }) != clothoids::Status::ok ||
      path.push_back_segment({ 9, 4 }) != clothoids::Status::ok ||
      path.push_back_G1({ 12, 7, clothoids::half_pi }) != clothoids::Status::ok) {  // a clothoid
    return 1;
  }
  std::printf("\npath: %zu segments, length %.4f\n", path.num_segments(), path.length());
  for (std::size_t i = 0; i + 1 < path.num_segments(); ++i) {
    const clothoids::JointGap g = path.joint_gap(i);
    std::printf("  joint %zu: position gap %.1e, angle gap %.1e, curvature jump %8.4f\n",
                i,
                std::hypot(g.x, g.y),
                g.theta,
                g.kappa);
  }

  // biarcs through points: G1, the curvature jumps at the points and at the middle of each pair
  const std::array<double, 5> x{ 0, 2, 4, 6, 8 };
  const std::array<double, 5> y{ 0, 1, 0, 1, 0 };
  clothoids::ClothoidList biarcs;
  if (biarcs.build_biarc_G1(x, y) != clothoids::Status::ok) {
    return 1;
  }
  clothoids::ClothoidList spline;
  if (spline.build_G2(x, y, 0.0, 0.0) != clothoids::Status::ok) {
    return 1;
  }
  std::printf("\nthrough the points: biarcs %zu segments L %.4f, G2 clothoids %zu segments L %.4f\n",
              biarcs.num_segments(),
              biarcs.length(),
              spline.num_segments(),
              spline.length());

  // polylines approximating the spline: more vertices for a smaller tolerance
  clothoids::ClothoidList poly;
  for (double tol : { 0.1, 0.01, 0.001 }) {
    if (poly.build_polyline(spline, tol) != clothoids::Status::ok) {
      return 1;
    }
    std::printf("polyline within %5.3f: %3zu segments, length %.6f\n", tol, poly.num_segments(), poly.length());
  }
  return 0;
}
