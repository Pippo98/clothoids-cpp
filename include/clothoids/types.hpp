// Small value types shared by the whole library.
//
// Results are returned by value in named structs instead of being written into
// output reference arguments, so every quantity has one name across the API.
#pragma once

#include <cstdint>
#include <string_view>

#include "clothoids/config.hpp"

namespace clothoids {

  // A point or a vector of the plane.
  struct Vec2 {
    real_type x{ 0 };
    real_type y{ 0 };

    friend constexpr bool operator==(const Vec2 &, const Vec2 &) = default;
  };

  // Position, heading and curvature of a curve at one abscissa; it is also the
  // datum of each end of a G2 Hermite problem.
  struct CurveState {
    real_type x{ 0 };
    real_type y{ 0 };
    real_type theta{ 0 };
    real_type kappa{ 0 };

    friend constexpr bool operator==(const CurveState &,
                                     const CurveState &) = default;
  };

  // Closed interval [min, max].
  struct Interval {
    real_type min{ 0 };
    real_type max{ 0 };

    [[nodiscard]] constexpr real_type width() const noexcept {
      return max - min;
    }
  };

  // Outcome of every operation that can fail.
  enum class Status : std::uint8_t {
    ok = 0,
    invalid_input,  // e.g. coincident points, too few points, zero curvature
    not_converged,  // the iterative solver hit the iteration limit
    singular,       // singular linear system
    out_of_range,   // the solution exists but is not admissible
    capacity_exceeded,  // a static container or workspace is too small
  };

  [[nodiscard]] constexpr std::string_view to_string(Status s) noexcept {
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
    }
    return "unknown";
  }

}  // namespace clothoids
