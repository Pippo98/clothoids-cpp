/// @file
/// @brief Floating point type, mathematical constants and the assertion hook.
#pragma once

#include <limits>
#include <numbers>

/// @defgroup config Configuration
/// @brief Floating point type, mathematical constants and the assertion hook.
///
/// The core of the library never allocates, never throws and never does I/O, so it can be used on embedded targets
/// built with -fno-exceptions -fno-rtti.

/// @def CLOTHOIDS_ASSERT(cond)
/// @ingroup config
/// @brief Checks a precondition whose violation is a programming error, e.g. an out of range segment index.
///
/// The default is `assert(cond)`, which compiles to nothing with NDEBUG. Define the macro before including any header
/// of the library to plug in a custom handler (e.g. a breakpoint or a fault handler on a microcontroller). The checks
/// of the inline functions of the headers are compiled with the program, those of the functions in `src/` with the
/// library: each follows the NDEBUG and the definition of the macro of its own build.
#ifndef CLOTHOIDS_ASSERT
#include <cassert>
#define CLOTHOIDS_ASSERT(cond) assert(cond)
#endif

namespace clothoids {

  /// @addtogroup config
  /// @{

  /// @brief Floating point type of every real quantity of the library.
  using real_type = double;

  /// @name Constants
  /// @{

  /// @brief pi.
  inline constexpr real_type pi = std::numbers::pi_v<real_type>;

  /// @brief 2 pi.
  inline constexpr real_type two_pi = 2 * pi;

  /// @brief pi / 2.
  inline constexpr real_type half_pi = pi / 2;

  /// @brief Difference between 1 and the next representable real_type.
  inline constexpr real_type machine_epsilon = std::numeric_limits<real_type>::epsilon();

  /// @}

  /// @}

}  // namespace clothoids
