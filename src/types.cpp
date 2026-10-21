#include "clothoids/types.hpp"

namespace clothoids {

  real_type Interval::width() const noexcept {
    return max - min;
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
    }
    return "unknown";
  }

}  // namespace clothoids
