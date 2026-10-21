#include "clothoids/clothoid_list.hpp"

#include <algorithm>
#include <cmath>

namespace clothoids {

  ThreePointAngles three_point_angles(Vec2 p0, Vec2 p1, Vec2 p2) noexcept {
    // Biarc through the three points: two circle arcs meeting at p1 with a
    // common tangent; see E. Bertolazzi, M. Frego, "A note on robust biarc
    // computation", Computer-Aided Design and Applications, 16(5), 2019.
    auto g = [](real_type alpha, real_type out[3]) {
      const real_type so  = std::sin(alpha);
      const real_type co  = std::cos(alpha);
      const real_type oco = alpha * co;
      out[0]              = so + oco;
      out[1]              = 2 * co - alpha * so;
      out[2]              = -3 * so - oco;
    };
    ThreePointAngles r;
    const real_type dxa = p1.x - p0.x;
    const real_type dya = p1.y - p0.y;
    const real_type dxb = p2.x - p1.x;
    const real_type dyb = p2.y - p1.y;
    const real_type La  = std::hypot(dya, dxa);
    const real_type Lb  = std::hypot(dyb, dxb);
    if (!(La > 0 && Lb > 0)) {
      return r;
    }
    const real_type arg = std::clamp((dxa * dxb + dya * dyb) / (La * Lb),
                                     real_type{ -1 },
                                     real_type{ 1 });
    const real_type om  = std::acos(arg);
    real_type at        = (La / (La + Lb)) * om;
    real_type bt        = (Lb / (La + Lb)) * om;
    // Halley iterations
    real_type Delta = 0;
    for (int iter = 0; iter < 10 && !r.ok; ++iter) {
      real_type ga[3], gb[3];
      g(at + Delta, ga);
      g(bt - Delta, gb);
      const real_type f   = ga[0] / La - gb[0] / Lb;
      const real_type df  = ga[1] / La + gb[1] / Lb;
      const real_type ddf = ga[2] / La - gb[2] / Lb;
      const real_type h   = (df * f) / (df * df - 0.5 * f * ddf);
      Delta -= h;
      r.ok = std::abs(h) < 1e-10 && std::abs(f) < 1e-10;
    }
    if (!r.ok) {
      return r;
    }
    at += Delta;
    bt -= Delta;
    const real_type omega_a = std::atan2(dya, dxa);
    const real_type omega_b = std::atan2(dyb, dxb);
    real_type tha           = omega_a;
    real_type thb           = omega_b;
    if (dxa * dyb < dya * dxb) {
      tha += at;
      thb += bt;
    } else {
      tha -= at;
      thb -= bt;
    }
    r.theta_begin  = tha;
    r.theta_middle = thb;
    // end angle of the circle arc from p1 (angle thb) to p2
    r.theta_end = 2 * omega_b - thb;
    return r;
  }

}  // namespace clothoids
