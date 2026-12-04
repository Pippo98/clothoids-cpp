// Must not compile with -Werror=deprecated-declarations: every use of the compatibility layer is a warning
// (compat_deprecation_warnings test).

#include "clothoids/compat.hpp"

int main() {
  clothoids::compat::ClothoidCurve c{ "c" };
  c.build(0, 0, 0, 0, 0, 1);
  return c.length() > 0 ? 0 : 1;
}
