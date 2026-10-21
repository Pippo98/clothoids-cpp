// Basic types, constants and the assertion hook.
//
// The core of the library never allocates, never throws and never does I/O, so
// it can be used on embedded targets built with -fno-exceptions -fno-rtti.
#pragma once

#include <limits>
#include <numbers>

// CLOTHOIDS_ASSERT checks preconditions that are programming errors (for
// example an out of range segment index). It compiles to nothing with NDEBUG.
// Define it before including any header of the library to plug in a custom
// handler (e.g. a breakpoint or a fault handler on a microcontroller).
#ifndef CLOTHOIDS_ASSERT
#include <cassert>
#define CLOTHOIDS_ASSERT(cond) assert(cond)
#endif

namespace clothoids {

  using real_type = double;

  inline constexpr real_type pi      = std::numbers::pi_v<real_type>;
  inline constexpr real_type two_pi  = 2 * pi;
  inline constexpr real_type half_pi = pi / 2;
  inline constexpr real_type
      machine_epsilon = std::numeric_limits<real_type>::epsilon();

}  // namespace clothoids
