// Angle helpers.
#pragma once

#include "clothoids/config.hpp"

namespace clothoids {

  // Map an angle to [-pi, pi].
  [[nodiscard]] real_type normalize_angle(real_type angle) noexcept;

  // Remove the multiple of 2*pi nearest to `angle` (the result is in
  // [-pi, pi]); used to compare angles modulo 2*pi.
  [[nodiscard]] real_type remove_2pi(real_type angle) noexcept;

  // Shift `angle` by multiples of 2*pi so that it lies in
  // [reference - pi, reference + pi].
  [[nodiscard]] real_type unwrap_angle(real_type angle,
                                       real_type reference) noexcept;

}  // namespace clothoids
