// A vehicle on a road: its position in the frame of the road (abscissa and lateral offset), the lane it is in, and
// the curvature ahead.

#include <clothoids/clothoids.hpp>
#include <cmath>
#include <cstdio>
#include <vector>

int main() {
  const std::vector<double> x{ 0, 20, 40, 60, 80, 100 };
  const std::vector<double> y{ 0, 5, 0, -10, -5, 10 };
  clothoids::ClothoidList road;
  if (road.build_G2(x, y, 0.0, 0.5) != clothoids::Status::ok) {
    return 1;
  }

  // two lanes 3.5 m wide, the center line between them
  constexpr double lane = 3.5;

  // GPS fixes of the vehicle, in order
  const std::vector<clothoids::Vec2> fixes{
    { 1, -1.6 }, { 15, 2.1 }, { 31, 3.9 }, { 47, -4.0 }, { 62, -7.5 }, { 79, -6.2 }, { 96, 8.0 },
  };

  std::printf("%8s %8s %8s %6s %10s\n", "s", "t", "dist", "lane", "kappa+20m");
  double s = 0;
  for (const clothoids::Vec2 &q : fixes) {
    // the vehicle moves less than 30 m between two fixes: search only there, also avoids jumping to another
    // part of the road that comes close
    const clothoids::ClosestPoint p = road.closest_point_in_s_range(q.x, q.y, s - 5, s + 30);
    s                               = p.s;
    const char *in_lane             = std::abs(p.t) > lane ? "off" : (p.t > 0 ? "left" : "right");
    std::printf("%8.3f %8.3f %8.3f %6s %10.5f\n", p.s, p.t, p.distance, in_lane, road.kappa(p.s + 20));
  }

  // SAE: the same point, the offset positive on the right
  const clothoids::ClosestPoint iso = road.closest_point(47, -4);
  const clothoids::ClosestPoint sae = road.closest_point_SAE(47, -4);
  std::printf("\nISO t = %.4f, SAE t = %.4f\n", iso.t, sae.t);

  // distance from the edge of the road: the closest point of the offset curve
  const clothoids::ClosestPoint edge = road.closest_point(47, -4, -lane);
  std::printf("distance from the right edge %.4f, the edge passes through q with offset %.4f\n",
              edge.t,
              -lane + edge.t);

  // the right edge itself: point, heading and curvature at the abscissa of the center line
  const clothoids::CurveState e = road.state(iso.s, -lane);
  std::printf("right edge at s = %.3f: (%.3f, %.3f), theta %.4f, kappa %.5f\n", iso.s, e.x, e.y, e.theta, e.kappa);
  std::printf("lengths: left edge %.3f, center %.3f, right edge %.3f\n",
              road.length(lane),
              road.length(),
              road.length(-lane));

  // a single curve has the same queries: the segment found by the list, alone
  const clothoids::ClothoidCurve &c = road.segment(iso.segment);
  const clothoids::ClosestPoint ps  = c.closest_point(47, -4);
  std::printf("on segment %zu alone: s = %.4f (list s = %.4f), t = %.4f\n",
              iso.segment,
              ps.s + road.abscissae()[iso.segment],
              iso.s,
              ps.t);
  return 0;
}
