// Projection of a point on a clothoid arc and on its offset curves (private header). Nothing here allocates.
#pragma once

#include "clothoids/clothoid_curve.hpp"
#include "clothoids/config.hpp"

namespace clothoids::detail {

  // Smallest arc length h >= 0 at which the angle variation kappa0 h + dkappa h^2 / 2 of a clothoid equals dtheta,
  // when the angle moves monotonically towards dtheta (the sign of kappa0 is not used: at an inflection point it can
  // be wrong by rounding); +inf when the angle does not reach dtheta.
  [[nodiscard]] real_type length_to_angle(real_type kappa0, real_type dkappa, real_type dtheta) noexcept;

  // Abscissa in [0, length] of a point of an arc, or of an offset curve, closest to a query point.
  struct ArcProjection {
    real_type s{ 0 };
    bool converged{ true };  // false when an iteration hit its limit: s is the best estimate
    bool cusp{ false };      // the offset curve stops at s (1 = offset kappa): q need not be on the normal there
  };

  // Projection on the arc (offset 0): E. Bertolazzi, M. Frego, "Point-clothoid distance and projection computation",
  // SIAM J. Sci. Comput. 41(5), 2019.
  [[nodiscard]] ArcProjection project_on_arc(const ClothoidCurve &c, real_type qx, real_type qy) noexcept;

  // Projection on the offset curve eval_ISO(s, offset): osculating circle iteration on pieces of the arc that turn by a
  // small angle, found by halving the arc and skipping the halves that cannot be closer than the best point found, so
  // that the cost does not grow with the number of turns.
  [[nodiscard]] ArcProjection project_on_offset_arc(const ClothoidCurve &c,
                                                    real_type qx,
                                                    real_type qy,
                                                    real_type offset) noexcept;

}  // namespace clothoids::detail
