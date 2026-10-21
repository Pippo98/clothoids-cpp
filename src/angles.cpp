#include "clothoids/angles.hpp"

#include <cmath>

namespace clothoids {

  real_type normalize_angle(real_type angle) noexcept {
    angle = std::fmod(angle, two_pi);
    if (angle < -pi) {
      angle += two_pi;
    } else if (angle > pi) {
      angle -= two_pi;
    }
    return angle;
  }

  real_type remove_2pi(real_type angle) noexcept {
    return angle - two_pi * std::round(angle / two_pi);
  }

  real_type unwrap_angle(real_type angle, real_type reference) noexcept {
    return reference + remove_2pi(angle - reference);
  }

}  // namespace clothoids
