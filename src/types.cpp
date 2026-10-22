#include "clothoids/types.hpp"

#include <algorithm>
#include <cmath>

namespace clothoids {

  real_type Interval::width() const noexcept {
    return max - min;
  }

  bool BoundingBox::empty() const noexcept {
    return !(x_min <= x_max && y_min <= y_max);
  }

  real_type BoundingBox::distance(real_type x, real_type y) const noexcept {
    const real_type dx = std::max({ x_min - x, real_type{ 0 }, x - x_max });
    const real_type dy = std::max({ y_min - y, real_type{ 0 }, y - y_max });
    return std::hypot(dx, dy);
  }

  std::string_view to_string(Status s) noexcept {
    switch (s) {
      case Status::ok:
        return "ok";
      case Status::invalid_input:
        return "invalid_input";
      case Status::not_converged:
        return "not_converged";
      case Status::singular:
        return "singular";
      case Status::out_of_range:
        return "out_of_range";
      case Status::capacity_exceeded:
        return "capacity_exceeded";
      case Status::out_of_memory:
        return "out_of_memory";
    }
    return "unknown";
  }

  bool ClosestPoint::ok() const noexcept {
    return status == Status::ok;
  }

}  // namespace clothoids
