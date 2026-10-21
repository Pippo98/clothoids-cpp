// Angle helpers.
#pragma once

#include <cmath>

#include "clothoids/config.hpp"

namespace clothoids {

  // Map an angle to [-pi, pi].
  [[nodiscard]] inline real_type normalize_angle(real_type angle) noexcept {
    angle = std::fmod(angle, two_pi);
    if (angle < -pi) {
      angle += two_pi;
    } else if (angle > pi) {
      angle -= two_pi;
    }
    return angle;
  }

  // Remove the multiple of 2*pi nearest to `angle` (the result is in
  // [-pi, pi]); used to compare angles modulo 2*pi.
  [[nodiscard]] inline real_type remove_2pi(real_type angle) noexcept {
    return angle - two_pi * std::round(angle / two_pi);
  }

  // Shift `angle` by multiples of 2*pi so that it lies in
  // [reference - pi, reference + pi].
  [[nodiscard]] inline real_type unwrap_angle(real_type angle,
                                              real_type reference) noexcept {
    return reference + remove_2pi(angle - reference);
  }

}  // namespace clothoids
