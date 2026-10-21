// The static API must never touch the heap: the global allocation functions
// are replaced to count the calls.

#include <array>
#include <atomic>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <cstdlib>
#include <new>

#include "clothoids/clothoids.hpp"

namespace {

  std::atomic<std::size_t> allocations{ 0 };

  void *counted_alloc(std::size_t n) {
    ++allocations;
    if (void *p = std::malloc(n == 0 ? 1 : n)) {
      return p;
    }
    throw std::bad_alloc();
  }

}  // namespace

void *operator new(std::size_t n) {
  return counted_alloc(n);
}
void *operator new[](std::size_t n) {
  return counted_alloc(n);
}
void operator delete(void *p) noexcept {
  std::free(p);
}
void operator delete[](void *p) noexcept {
  std::free(p);
}
void operator delete(void *p, std::size_t) noexcept {
  std::free(p);
}
void operator delete[](void *p, std::size_t) noexcept {
  std::free(p);
}
// the nothrow forms too: every allocation must pair with the free above
void *operator new(std::size_t n, const std::nothrow_t &) noexcept {
  ++allocations;
  return std::malloc(n == 0 ? 1 : n);
}
void *operator new[](std::size_t n, const std::nothrow_t &) noexcept {
  ++allocations;
  return std::malloc(n == 0 ? 1 : n);
}
void operator delete(void *p, const std::nothrow_t &) noexcept {
  std::free(p);
}
void operator delete[](void *p, const std::nothrow_t &) noexcept {
  std::free(p);
}

namespace {

  constexpr std::size_t npts = 24;

  // Static storage, as on a microcontroller.
  clothoids::ClothoidListBuffer<npts + 3> buffer;
  clothoids::FixedClothoidList list(buffer.segments, buffer.abscissae);
  std::array<double, clothoids::list_workspace_size_v<npts>> workspace;
  std::array<double, npts> x;
  std::array<double, npts> y;

}  // namespace

// Linked with the static library the check covers the library code on every
// platform; with the shared one on Windows it is trivially true (see below).
TEST_CASE("the static API does not allocate", "[static]") {
  for (std::size_t i = 0; i < npts; ++i) {
    const double t = 2 * clothoids::pi * static_cast<double>(i) / (npts - 1);
    x[i]           = (2 + 0.5 * std::cos(3 * t)) * std::cos(t);
    y[i]           = (2 + 0.5 * std::cos(3 * t)) * std::sin(t);
  }
  x.back() = x.front();
  y.back() = y.front();

  using clothoids::Status;
  Status st[6];
  double sum = 0;

  const std::size_t before = allocations.load();
  st[0]                    = list.build_G2_cyclic(x, y, workspace);
  for (int k = 0; k <= 1000; ++k) {
    sum += list.eval(list.length() * k / 1000.0).x + list.kappa(0.01 * k);
  }
  st[1]         = list.build_G2(x, y, 0.1, -0.2, workspace);
  st[2]         = list.build_G2(x, y, 0.1, 0.0, -0.2, 0.3, workspace);
  st[3]         = list.build_G2_optimal(x,
                                        y,
                                        clothoids::SplineTarget::min_kappa2,
                                        workspace);
  st[4]         = list.build_G1(x, y);
  const auto g2 = clothoids::solve_G2_3arc({ 0, 0, 0.3, 0.1 },
                                           { 2, 1, -0.4, 0.2 });
  st[5]         = g2.status;
  sum += clothoids::generalized_fresnel_moments<5>(0.3, 1.2, 0.4).C[4];
  const std::size_t after = allocations.load();

  CHECK(after == before);
  for (Status s : st) {
    CHECK(s == Status::ok);
  }
  CHECK(std::isfinite(sum));
}

TEST_CASE("allocations are counted", "[static]") {
  // Sanity check of the counter, with an allocation of this executable: a
  // Windows DLL keeps the operator new of its C runtime, so through the
  // shared library the allocations are counted only on ELF and Mach-O
  // systems. A direct call of operator new cannot be optimized away.
  const std::size_t before = allocations.load();
  void *p                  = ::operator new(16);
  const std::size_t after  = allocations.load();
  ::operator delete(p);
  CHECK(after == before + 1);
}
