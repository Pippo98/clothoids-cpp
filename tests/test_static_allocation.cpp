// The static API must never touch the heap: the global allocation functions are replaced to count the calls. The
// non-throwing ones, used by ClothoidList, can also be made to fail.

#include <array>
#include <atomic>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <cstdlib>
#include <new>

#include "clothoids/clothoids.hpp"

namespace {

  std::atomic<std::size_t> allocations{ 0 };
  std::atomic<bool> fail_nothrow_allocations{ false };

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
  return fail_nothrow_allocations ? nullptr : std::malloc(n == 0 ? 1 : n);
}
void *operator new[](std::size_t n, const std::nothrow_t &) noexcept {
  ++allocations;
  return fail_nothrow_allocations ? nullptr : std::malloc(n == 0 ? 1 : n);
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
  clothoids::FixedClothoidList list(buffer.segments, buffer.abscissae, buffer.index);
  std::array<double, clothoids::list_workspace_size_v<npts>> workspace;
  std::array<double, npts> x;
  std::array<double, npts> y;

}  // namespace

// Linked with the static library the check covers the library code on every platform; with the shared one on Windows it
// is trivially true (see below).
TEST_CASE("the static API does not allocate", "[static]") {
  for (std::size_t i = 0; i < npts; ++i) {
    const double t = 2 * clothoids::pi * static_cast<double>(i) / (npts - 1);
    x[i]           = (2 + 0.5 * std::cos(3 * t)) * std::cos(t);
    y[i]           = (2 + 0.5 * std::cos(3 * t)) * std::sin(t);
  }
  x.back() = x.front();
  y.back() = y.front();

  using clothoids::Status;
  Status st[16];
  double sum = 0;

  const std::size_t before = allocations.load();
  st[0]                    = list.build_G2_cyclic(x, y, workspace);
  for (int k = 0; k <= 1000; ++k) {
    sum += list.eval(list.length() * k / 1000.0).x + list.kappa(0.01 * k);
  }
  for (int k = 0; k <= 100; ++k) {  // through the spatial index
    const double qx = 3 * std::cos(0.1 * k);
    const double qy = 2 * std::sin(0.1 * k);
    sum += list.closest_point(qx, qy, 0.1).distance + list.closest_point_SAE(qx, qy).t;
    sum += list.closest_point_in_range(qx, qy, 20, 3).s + list.closest_point_in_s_range(qx, qy, 5, 2).s;
    sum += list.segment(2).closest_point(qx, qy, -0.2).distance;
  }
  // intersections and collisions: of the list with its offset and with an arc, of two arcs
  std::array<clothoids::Intersection, 64> crossings;
  const clothoids::ClothoidCurve line({ -4, 0.1, 0.05, 0 }, 0, 8);
  std::size_t found = list.intersect(list, crossings, 0, 0.6).count + list.intersect(line, crossings).count;
  found += list.segment(3).intersect(line, crossings, 0.2).count;
  found += static_cast<std::size_t>(list.collision(line, 0.3)) + static_cast<std::size_t>(list.collision_SAE(list));
  st[1]         = list.build_G2(x, y, 0.1, -0.2, workspace);
  st[2]         = list.build_G2(x, y, { 0.1, 0.0 }, { -0.2, 0.3 }, workspace);
  st[3]         = list.build_G2_optimal(x, y, clothoids::SplineTarget::min_kappa2, workspace);
  st[4]         = list.build_G1(x, y);
  const auto g2 = clothoids::build_G2_3clothoids({ 0, 0, 0.3, 0.1 }, { 2, 1, -0.4, 0.2 });
  st[5]         = g2.status;
  sum += clothoids::generalized_fresnel_moments<5>(0.3, 1.2, 0.4).C[4];
  // offset curves, sampling, parts and joints
  sum += list.length(0.2) + list.bounding_box(-0.3).x_max + list.state(1.5, 0.2).kappa;
  std::array<double, 256> samples;
  const clothoids::SampleResult sampled = list.sample(0.1, 0.5, samples, 0.1);
  sum += list.joint_gap(3).kappa;
  st[6] = sampled.status;
  std::array<double, 4> s_nodes{ 0, 1, 2, 3 };
  std::array<double, 4> k_nodes{ 0.1, -0.2, 0.3, 0 };
  clothoids::ClothoidListBuffer<npts + 3> part_buffer;
  clothoids::FixedClothoidList part(part_buffer.segments, part_buffer.abscissae, part_buffer.index);
  st[7] = list.trim(2, 3, part);
  st[8] = part.build_from_curvature({ 0, 0, 0 }, s_nodes, k_nodes) == Status::ok ? part.push_back(list)
                                                                                 : Status::singular;
  st[8] = st[8] == Status::ok ? part.trim(1, 4) : st[8];
  // segments, circle arcs and biarcs
  st[9] = part.build_biarc_G1(std::span(x).first(8), std::span(y).first(8));
  sum += clothoids::build_arc_3P({ 0, 0 }, { 1, 1 }, { 2, 0 }).curve.length() +
         clothoids::build_segment({ 0, 0 }, { 1, 1 }).curve.length();
  const clothoids::BiarcResult b = clothoids::build_biarc_3P({ 0, 0 }, { 1, 1 }, { 2, 0 });
  st[10]                         = b.status == Status::ok ? part.push_back(b) : b.status;
  st[10]                         = st[10] == Status::ok ? part.push_back_biarc({ 5, 0, 0 }) : st[10];
  // Dubins paths
  const clothoids::DubinsResult dp = clothoids::build_dubins({ 0, 0, 0.3 }, { 4, 1, -0.5 }, 1.5);
  st[11]                           = dp.status == Status::ok ? part.push_back(dp) : dp.status;
  sum += dp.derivatives.length.d_theta0;
  const clothoids::Dubins3pResult d3 = clothoids::build_dubins_3p({ 0, 0, 0 }, { 2, 1 }, { 4, 0, -1 }, 1);
  st[12]                             = d3.status == Status::ok ? part.push_back(d3) : d3.status;
  // Reeds-Shepp paths
  const clothoids::ReedsSheppResult rs = clothoids::build_reeds_shepp({ 0, 0, 0 }, { -1, 2, 1 }, 1.5);
  sum += rs.length() +
         clothoids::reeds_shepp_length({ 0, 0, 0 }, { 3, 1, -2 }, 1, clothoids::ReedsSheppMethod::exhaustive);
  sum += clothoids::build_reeds_shepp_to_point({ 0, 0, 0 }, { 0.3, -0.2 }, 1).length() +
         clothoids::reeds_shepp_length_to_point({ 1, 2, 3 }, { -1, 0 }, 0.5);
  // polylines
  clothoids::ClothoidListBuffer<128> poly_buffer;
  clothoids::FixedClothoidList poly(poly_buffer.segments, poly_buffer.abscissae, poly_buffer.index);
  st[13] = poly.build_polyline(x, y);
  st[14] = st[13] == Status::ok ? poly.build_polyline(part, 0.5) : st[13];
  st[15] = rs.status;
  sum += poly.closest_point(1, 1).distance;
  // a list that holds its storage and workspace
  static clothoids::StaticClothoidList<npts> held;
  if (held.build_G2_cyclic(x, y) != Status::ok ||
      held.build_G2(x, y, { 0, 0 }, { 0, 0 }) != Status::capacity_exceeded) {
    st[15] = Status::invalid_input;
  }
  sum += held.max_joint_gap().kappa;
  const std::size_t after = allocations.load();

  CHECK(after == before);
  CHECK(found > 0);
  CHECK(list.has_index());
  for (Status s : st) {
    CHECK(s == Status::ok);
  }
  CHECK(std::isfinite(sum));
}

TEST_CASE("allocations are counted", "[static]") {
  // Sanity check of the counter, with an allocation of this executable: a Windows DLL keeps the operator new of its C
  // runtime, so through the shared library the allocations are counted only on ELF and Mach-O systems. A direct call of
  // operator new cannot be optimized away.
  const std::size_t before = allocations.load();
  void *p                  = ::operator new(16);
  const std::size_t after  = allocations.load();
  ::operator delete(p);
  CHECK(after == before + 1);
}

TEST_CASE("a failed allocation of ClothoidList is reported as a status", "[static]") {
  // Through a Windows DLL the library keeps the operator new of its C runtime (see above) and cannot be made to fail.
  const std::size_t before = allocations.load();
  {
    clothoids::ClothoidList probe;
    static_cast<void>(probe.reserve(1));
  }
  if (allocations.load() == before) {
    SKIP("the allocations of the library do not go through this executable");
  }

  using clothoids::Status;
  const std::array<double, 5> px{ 0, 1, 2, 3, 4 };
  const std::array<double, 5> py{ 0, 1, 0.5, 2, 1 };
  clothoids::ClothoidList L;
  REQUIRE(L.build_G1(px, py) == Status::ok);  // capacity: exactly 4 segments
  const clothoids::Vec2 p = L.eval(2.5);

  clothoids::ClothoidList empty;
  fail_nothrow_allocations  = true;
  const Status st_segments  = empty.build_G1(px, py);        // storage of the segments
  const Status st_workspace = L.build_G2(px, py, 0.1, 0.2);  // workspace of the spline solver
  const Status st_grow      = L.push_back(L.segment(0));     // geometric growth
  const Status st_copy      = empty.assign(L);
  const Status st_reserve   = empty.reserve(10);
  bool copy_threw           = false;
  try {
    const clothoids::ClothoidList copy(L);
  } catch (const std::bad_alloc &) {
    copy_threw = true;
  }
  bool assignment_threw = false;
  try {
    empty = L;
  } catch (const std::bad_alloc &) {
    assignment_threw = true;
  }
  fail_nothrow_allocations = false;

  CHECK(st_segments == Status::out_of_memory);
  CHECK(st_workspace == Status::out_of_memory);
  CHECK(st_grow == Status::out_of_memory);
  CHECK(st_copy == Status::out_of_memory);
  CHECK(st_reserve == Status::out_of_memory);
  CHECK(copy_threw);  // the copy cannot return a Status
  CHECK(assignment_threw);
  // a failure leaves the list as it was
  CHECK(empty.empty());
  CHECK(L.num_segments() == 4);
  CHECK(L.eval(2.5) == p);
  CHECK(L.push_back(L.segment(0)) == Status::ok);
}
