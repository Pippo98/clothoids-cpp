/// @file
/// @brief Reduction of angles modulo 2 pi.
#pragma once

#include "clothoids/config.hpp"

namespace clothoids {

  /// @defgroup angles Angles
  /// @brief Reduction of angles modulo 2 pi.
  /// @{

  /// @brief Maps an angle to [-pi, pi].
  /// @param angle Angle, in radians.
  /// @return The angle plus a multiple of 2 pi, in [-pi, pi].
  [[nodiscard]] real_type normalize_angle(real_type angle) noexcept;

  /// @brief Removes the multiple of 2 pi nearest to an angle; used to compare angles modulo 2 pi.
  /// @param angle Angle, in radians.
  /// @return angle - 2 pi k, with k the integer nearest to angle / (2 pi): a value in [-pi, pi].
  [[nodiscard]] real_type remove_2pi(real_type angle) noexcept;

  /// @brief Shifts an angle by multiples of 2 pi to bring it within pi of a reference angle.
  /// @param angle Angle, in radians.
  /// @param reference Reference angle, in radians.
  /// @return The angle plus a multiple of 2 pi, in [reference - pi, reference + pi].
  [[nodiscard]] real_type unwrap_angle(real_type angle, real_type reference) noexcept;

  /// @}

}  // namespace clothoids
