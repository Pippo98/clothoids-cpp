#include "clothoids/clothoid_list.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <memory>
#include <new>
#include <type_traits>
#include <utility>
#include <vector>

#include "clothoids/angles.hpp"
#include "clothoids/g1.hpp"
#include "intersection.hpp"

namespace clothoids {

  namespace {

    bool coincide(real_type x0, real_type y0, real_type x1, real_type y1) noexcept {
      const real_type scale = 1 + std::max({ std::abs(x0), std::abs(y0), std::abs(x1), std::abs(y1) });
      return std::hypot(x1 - x0, y1 - y0) <= 1e-10 * scale;
    }

    // The angles of the builders live in their workspace and are no guess: never a warm start.
    SplineOptions cold_start(SplineOptions options) noexcept {
      options.warm_start = false;
      return options;
    }

    // Angles at the points followed by the workspace of the spline solver.
    Status split_workspace(std::size_t npts,
                           std::span<real_type> workspace,
                           std::span<real_type> &theta,
                           std::span<real_type> &ws) noexcept {
      if (workspace.size() < list_workspace_size(npts)) {
        return Status::capacity_exceeded;
      }
      theta = workspace.first(npts);
      ws    = workspace.subspan(npts);
      return Status::ok;
    }

    // Uninitialized storage of n segments, null when the allocation fails. ClothoidCurve is an implicit-lifetime type,
    // so operator new[] creates the objects; the segments past the content are written before they are read, and are
    // not constructed twice when the storage grows.
    ClothoidCurve *allocate_segments(std::size_t n) noexcept {
      static_assert(std::is_trivially_copyable_v<ClothoidCurve> && std::is_trivially_destructible_v<ClothoidCurve>);
      if (n > std::numeric_limits<std::size_t>::max() / sizeof(ClothoidCurve)) {
        return nullptr;
      }
      return static_cast<ClothoidCurve *>(::operator new[](n * sizeof(ClothoidCurve), std::nothrow));
    }

    // Failure of the copy of a ClothoidList, which cannot return a Status: the only exception of the library. Without
    // exceptions the program aborts, as the standard containers do.
    [[noreturn]] void copy_failed() {
#if defined(__cpp_exceptions) || defined(__EXCEPTIONS) || defined(_CPPUNWIND)
      throw std::bad_alloc();
#else
      std::abort();
#endif
    }

    void free_storage(ClothoidCurve *segments, real_type *abscissae, BoundingBox *index) noexcept {
      ::operator delete[](segments);
      delete[] abscissae;
      delete[] index;
    }

    BoundingBox merge(const BoundingBox &a, const BoundingBox &b) noexcept {
      return { std::min(a.x_min, b.x_min),
               std::min(a.y_min, b.y_min),
               std::max(a.x_max, b.x_max),
               std::max(a.y_max, b.y_max) };
    }

    // True when r is closer than best; on a tie the orthogonal projection wins.
    bool better(const ClosestPoint &r, const ClosestPoint &best) noexcept {
      return r.distance < best.distance || (r.distance == best.distance && r.orthogonal && !best.orthogonal);
    }

    // The part of a segment between two of its abscissae, the segment itself when they are its ends.
    ClothoidCurve piece(const ClothoidCurve &c, real_type s_begin, real_type s_end) noexcept {
      const real_type a = std::max(s_begin, real_type{ 0 });
      const real_type b = std::min(s_end, c.length());
      if (a <= 0 && b >= c.length()) {
        return c;
      }
      ClothoidCurve r = c;
      r.trim(a, std::max(a, b));
      return r;
    }

    // True when the abscissae increase: s[k] < s[k + 1].
    bool increasing(std::span<const real_type> s) noexcept {
      for (std::size_t k = 1; k < s.size(); ++k) {
        if (!(s[k - 1] < s[k])) {
          return false;
        }
      }
      return true;
    }

    // Calls build(workspace) with the list_workspace_size(npts) reals of a workspace allocated on the heap.
    template <class Build>
    Status with_workspace(std::size_t npts, Build &&build) noexcept {
      const std::size_t size = list_workspace_size(npts);
      const std::unique_ptr<real_type[]> workspace(new (std::nothrow) real_type[size]());
      if (!workspace) {
        return Status::out_of_memory;
      }
      return build(std::span<real_type>(workspace.get(), size));
    }

  }  // namespace

  // -- Workspace ------------------------------------------------------------------------------------------------------

  std::size_t list_workspace_size(std::size_t npts) noexcept {
    return npts + spline_workspace_size(npts);
  }

  // -- Spatial index size ---------------------------------------------------------------------------------------------

  std::size_t list_index_size(std::size_t nseg) noexcept {
    return nseg == 0 ? 0 : 2 * std::bit_ceil(nseg);
  }

  // -- ClothoidListBase: building segment by segment ------------------------------------------------------------------

  void ClothoidListBase::clear() noexcept {
    m_size   = 0;
    m_closed = false;
    rebuild_index();
  }

  Status ClothoidListBase::assign(const ClothoidListBase &other) noexcept {
    if (&other == this) {
      return Status::ok;
    }
    if (const Status st = reserve_storage(other.m_size); st != Status::ok) {
      return st;
    }
    std::copy_n(other.m_segments, other.m_size, m_segments);
    if (other.m_size > 0) {
      std::copy_n(other.m_s, other.m_size + 1, m_s);
    }
    m_size   = other.m_size;
    m_closed = other.m_closed;
    rebuild_index(other.index_leaves());
    return Status::ok;
  }

  void ClothoidListBase::append(const ClothoidCurve &c) noexcept {
    CLOTHOIDS_ASSERT(m_size < m_capacity);
    if (m_size == 0) {
      m_s[0] = 0;
    }
    m_segments[m_size] = c;
    m_s[m_size + 1]    = m_s[m_size] + c.length();
    ++m_size;
    update_index(m_size - 1);
  }

  void ClothoidListBase::append(std::span<const ClothoidCurve> cs) noexcept {
    for (const ClothoidCurve &c : cs) {
      append(c);
    }
  }

  ClothoidCurve ClothoidListBase::from_end(real_type kappa0, real_type dkappa, real_type length) const noexcept {
    CLOTHOIDS_ASSERT(!empty());
    const ClothoidCurve &e = m_segments[last()];
    const Vec2 p           = e.end_point();
    return ClothoidCurve({ p.x, p.y, e.theta_end(), kappa0 }, dkappa, length);
  }

  Status ClothoidListBase::push_back(const ClothoidCurve &c) noexcept {
    const ClothoidCurve segment = c;  // c can be a segment of this list, freed when the storage grows
    if (const Status st = reserve_storage(m_size + 1); st != Status::ok) {
      return st;
    }
    append(segment);
    return Status::ok;
  }

  Status ClothoidListBase::push_back(real_type kappa0, real_type dkappa, real_type length) noexcept {
    return push_back(from_end(kappa0, dkappa, length));
  }

  // The overloads below make room for all the segments first, so that a failure appends none of them.

  Status ClothoidListBase::push_back(const G2Solution<2> &sol) noexcept {
    if (const Status st = reserve_storage(m_size + 2); st != Status::ok) {
      return st;
    }
    append(sol.segments);
    return Status::ok;
  }

  Status ClothoidListBase::push_back(const G2Solution<3> &sol) noexcept {
    if (const Status st = reserve_storage(m_size + 3); st != Status::ok) {
      return st;
    }
    append(sol.segments);
    return Status::ok;
  }

  Status ClothoidListBase::push_back(const BiarcResult &biarc) noexcept {
    if (const Status st = reserve_storage(m_size + 2); st != Status::ok) {
      return st;
    }
    append(biarc.segments);
    return Status::ok;
  }

  Status ClothoidListBase::push_back(const DubinsResult &path) noexcept {
    if (const Status st = reserve_storage(m_size + 3); st != Status::ok) {
      return st;
    }
    append(path.segments);
    return Status::ok;
  }

  Status ClothoidListBase::push_back(const Dubins3pResult &path) noexcept {
    if (const Status st = reserve_storage(m_size + 6); st != Status::ok) {
      return st;
    }
    append(path.paths[0].segments);
    append(path.paths[1].segments);
    return Status::ok;
  }

  Status ClothoidListBase::push_back(const ReedsSheppResult &path) noexcept {
    if (const Status st = reserve_storage(m_size + path.count); st != Status::ok) {
      return st;
    }
    append(std::span<const ClothoidCurve>(path.segments).first(path.count));
    return Status::ok;
  }

  Status ClothoidListBase::push_back(const ClothoidListBase &other) noexcept {
    const std::size_t n = other.m_size;
    if (const Status st = reserve_storage(m_size + n); st != Status::ok) {
      return st;
    }
    // when other is this list, its first n segments are appended; the storage does not change below
    for (std::size_t k = 0; k < n; ++k) {
      append(other.m_segments[k]);
    }
    return Status::ok;
  }

  Status ClothoidListBase::push_back_G1(const Pose &p1) noexcept {
    CLOTHOIDS_ASSERT(!empty());
    const ClothoidCurve &e = m_segments[last()];
    const Vec2 p           = e.end_point();
    return push_back_G1({ p.x, p.y, e.theta_end() }, p1);
  }

  Status ClothoidListBase::push_back_G1(const Pose &p0, const Pose &p1) noexcept {
    const auto [x0, y0, theta0] = p0;
    const auto [x1, y1, theta1] = p1;
    const G1Result r            = clothoids::build_G1({ x0, y0, theta0 }, { x1, y1, theta1 });
    if (!r.ok()) {
      return r.status;
    }
    return push_back(r.curve);
  }

  Status ClothoidListBase::push_back_segment(const Vec2 &p1) noexcept {
    const auto [x1, y1] = p1;
    CLOTHOIDS_ASSERT(!empty());
    const Vec2 p        = m_segments[last()].end_point();
    const ArcResult seg = build_segment({ p.x, p.y }, { x1, y1 });
    if (!seg.ok()) {
      return seg.status;
    }
    return push_back(seg.curve);
  }

  Status ClothoidListBase::push_back_biarc(const Pose &p1) noexcept {
    CLOTHOIDS_ASSERT(!empty());
    const ClothoidCurve &e = m_segments[last()];
    const Vec2 p           = e.end_point();
    return push_back_biarc({ p.x, p.y, e.theta_end() }, p1);
  }

  Status ClothoidListBase::push_back_biarc(const Pose &p0, const Pose &p1) noexcept {
    const auto [x0, y0, theta0] = p0;
    const auto [x1, y1, theta1] = p1;
    const BiarcResult r         = build_biarc({ x0, y0, theta0 }, { x1, y1, theta1 });
    if (!r.ok()) {
      return r.status;
    }
    return push_back(r);
  }

  // -- ClothoidListBase: building through points ----------------------------------------------------------------------

  Status ClothoidListBase::build_G1(std::span<const real_type> x,
                                    std::span<const real_type> y,
                                    std::span<const real_type> theta) noexcept {
    const std::size_t n = x.size();
    if (n < 2 || y.size() != n || theta.size() != n) {
      return Status::invalid_input;
    }
    clear();
    if (const Status st = reserve_storage(n - 1); st != Status::ok) {
      return st;
    }
    for (std::size_t k = 1; k < n; ++k) {
      const G1Result r = clothoids::build_G1({ x[k - 1], y[k - 1], theta[k - 1] }, { x[k], y[k], theta[k] });
      if (!r.ok()) {
        clear();
        return r.status;
      }
      append(r.curve);
    }
    adjust_angles();
    return Status::ok;
  }

  Status ClothoidListBase::build_G1(std::span<const real_type> x, std::span<const real_type> y) noexcept {
    const std::size_t n = x.size();
    if (n < 2 || y.size() != n) {
      return Status::invalid_input;
    }
    clear();
    if (const Status st = reserve_storage(n - 1); st != Status::ok) {
      return st;
    }
    auto add = [&](std::size_t k, real_type th0, real_type th1) noexcept {
      const G1Result r = clothoids::build_G1({ x[k], y[k], th0 }, { x[k + 1], y[k + 1], th1 });
      if (r.ok()) {
        append(r.curve);
      }
      return r.status;
    };
    auto point = [&](std::size_t k) noexcept {
      return Vec2{ x[k], y[k] };
    };
    Status st = Status::ok;
    if (n == 2) {
      const real_type th = std::atan2(y[1] - y[0], x[1] - x[0]);
      st                 = add(0, th, th);
    } else {
      const bool cyclic = coincide(x[0], y[0], x[n - 1], y[n - 1]);
      real_type theta_c = 0;
      if (cyclic) {
        const ThreePointAngles b = three_point_angles(point(n - 2), point(0), point(1));
        if (!b.ok) {
          return Status::invalid_input;
        }
        theta_c = b.theta_middle;
      }
      ThreePointAngles b = three_point_angles(point(0), point(1), point(2));
      if (!b.ok) {
        return Status::invalid_input;
      }
      real_type theta0 = cyclic ? theta_c : b.theta_begin;
      real_type theta1 = b.theta_middle;
      st               = add(0, theta0, theta1);
      for (std::size_t k = 2; k + 1 < n && st == Status::ok; ++k) {
        theta0 = theta1;
        b      = three_point_angles(point(k - 1), point(k), point(k + 1));
        if (!b.ok) {
          st = Status::invalid_input;
          break;
        }
        theta1 = b.theta_middle;
        st     = add(k - 1, theta0, theta1);
      }
      if (st == Status::ok) {
        st = add(n - 2, theta1, cyclic ? theta_c : b.theta_end);
      }
    }
    if (st != Status::ok) {
      clear();
      return st;
    }
    adjust_angles();
    return Status::ok;
  }

  Status ClothoidListBase::build_biarc_G1(std::span<const real_type> x,
                                          std::span<const real_type> y,
                                          std::span<const real_type> theta) noexcept {
    const std::size_t n = x.size();
    if (n < 2 || y.size() != n || theta.size() != n) {
      return Status::invalid_input;
    }
    clear();
    if (const Status st = reserve_storage(2 * (n - 1)); st != Status::ok) {
      return st;
    }
    for (std::size_t k = 1; k < n; ++k) {
      const BiarcResult r = build_biarc({ x[k - 1], y[k - 1], theta[k - 1] }, { x[k], y[k], theta[k] });
      if (!r.ok()) {
        clear();
        return r.status;
      }
      append(r.segments);
    }
    adjust_angles();
    return Status::ok;
  }

  Status ClothoidListBase::build_biarc_G1(std::span<const real_type> x, std::span<const real_type> y) noexcept {
    const std::size_t n = x.size();
    if (n < 2 || y.size() != n) {
      return Status::invalid_input;
    }
    clear();
    if (const Status st = reserve_storage(2 * (n - 1)); st != Status::ok) {
      return st;
    }
    // The angles of guess_spline_angles(), computed along the way: the mean of the directions of the chords at each
    // point, weighted by the inverse of their lengths.
    auto chord = [&](std::size_t k, real_type &omega, real_type &len) noexcept {
      omega = std::atan2(y[k + 1] - y[k], x[k + 1] - x[k]);
      len   = std::hypot(y[k + 1] - y[k], x[k + 1] - x[k]);
    };
    auto mean = [](real_type omega_L, real_type len_L, real_type omega_R, real_type len_R) noexcept {
      omega_R = unwrap_angle(omega_R, omega_L);
      return (omega_L / len_L + omega_R / len_R) / (1 / len_L + 1 / len_R);
    };
    real_type omega_L = 0;
    real_type len_L   = 0;
    chord(0, omega_L, len_L);
    real_type theta0  = omega_L;
    real_type theta_c = 0;  // angle at the closing point
    const bool cyclic = n > 2 && coincide(x[0], y[0], x[n - 1], y[n - 1]);
    if (cyclic) {
      real_type omega = 0;
      real_type len   = 0;
      chord(n - 2, omega, len);
      theta_c = mean(omega, len, omega_L, len_L);
      theta0  = theta_c;
    }
    for (std::size_t k = 1; k < n; ++k) {
      real_type theta1 = omega_L;
      if (k + 1 < n) {
        real_type omega_R = 0;
        real_type len_R   = 0;
        chord(k, omega_R, len_R);
        theta1  = mean(omega_L, len_L, omega_R, len_R);
        omega_L = omega_R;
        len_L   = len_R;
      } else if (cyclic) {
        theta1 = theta_c;
      }
      const BiarcResult r = build_biarc({ x[k - 1], y[k - 1], theta0 }, { x[k], y[k], theta1 });
      if (!r.ok()) {
        clear();
        return r.status;
      }
      append(r.segments);
      theta0 = theta1;
    }
    adjust_angles();
    return Status::ok;
  }

  Status ClothoidListBase::build_dubins_route(std::span<const real_type> x,
                                              std::span<const real_type> y,
                                              real_type theta_init,
                                              real_type theta_end,
                                              real_type k_max,
                                              const Dubins3pOptions &options) noexcept {
    const std::size_t n = x.size();
    if (n < 2 || y.size() != n) {
      return Status::invalid_input;
    }
    clear();
    if (const Status st = reserve_storage(3 * (n - 1)); st != Status::ok) {
      return st;
    }
    if (n == 2) {
      const DubinsResult r = build_dubins({ x[0], y[0], theta_init }, { x[1], y[1], theta_end }, k_max);
      if (!r.ok()) {
        return r.status;
      }
      append(r.segments);
      return Status::ok;
    }
    // the angle at an inner point k as build_biarc_G1(): the mean of the directions of the chords, weighted by the
    // inverse of their lengths
    auto guess = [&](std::size_t k) noexcept {
      const real_type omega_L = std::atan2(y[k] - y[k - 1], x[k] - x[k - 1]);
      const real_type len_L   = std::hypot(y[k] - y[k - 1], x[k] - x[k - 1]);
      const real_type omega_R = unwrap_angle(std::atan2(y[k + 1] - y[k], x[k + 1] - x[k]), omega_L);
      const real_type len_R   = std::hypot(y[k + 1] - y[k], x[k + 1] - x[k]);
      return (omega_L / len_L + omega_R / len_R) / (1 / len_L + 1 / len_R);
    };
    real_type theta = theta_init;
    for (std::size_t k = 0; k + 2 < n; ++k) {
      const bool last        = k + 3 == n;
      const Pose far         = { x[k + 2], y[k + 2], last ? theta_end : guess(k + 2) };
      const Dubins3pResult r = build_dubins_3p({ x[k], y[k], theta }, { x[k + 1], y[k + 1] }, far, k_max, options);
      if (!r.ok()) {
        clear();
        return r.status;
      }
      append(r.paths[0].segments);
      if (last) {
        append(r.paths[1].segments);
      }
      theta = r.theta_middle();
    }
    return Status::ok;
  }

  Status ClothoidListBase::build_polyline(std::span<const real_type> x, std::span<const real_type> y) noexcept {
    const std::size_t n = x.size();
    if (n < 2 || y.size() != n) {
      return Status::invalid_input;
    }
    for (std::size_t k = 1; k < n; ++k) {
      if (!build_segment({ x[k - 1], y[k - 1] }, { x[k], y[k] }).ok()) {
        return Status::invalid_input;
      }
    }
    clear();
    if (const Status st = reserve_storage(n - 1); st != Status::ok) {
      return st;
    }
    for (std::size_t k = 1; k < n; ++k) {
      append(build_segment({ x[k - 1], y[k - 1] }, { x[k], y[k] }).curve);
    }
    adjust_angles();
    return Status::ok;
  }

  namespace {

    // Number of chords of the same length for a segment of the list: an arc with its largest curvature stays within
    // tol of them when each one subtends 2 acos(1 - kappa tol), as PolyLine::push_back of the original.
    std::size_t polyline_pieces(const ClothoidCurve &c, real_type tol) noexcept {
      const real_type k = std::max(std::abs(c.kappa_begin()), std::abs(c.kappa_end()));
      const real_type t = k * tol - 1;
      if (!(t > -1) || t >= 1) {  // a segment, or a tolerance beyond the diameter
        return 1;
      }
      return static_cast<std::size_t>(std::max(real_type{ 1 }, std::ceil(c.length() * k / (2 * (pi - std::acos(t))))));
    }

  }  // namespace

  Status ClothoidListBase::build_polyline(const ClothoidListBase &other, real_type tolerance) noexcept {
    if (&other == this || other.empty() || !(tolerance > 0)) {
      return Status::invalid_input;
    }
    std::size_t count = 0;
    for (std::size_t k = 0; k < other.m_size; ++k) {
      if (other.m_segments[k].length() > 0) {
        count += polyline_pieces(other.m_segments[k], tolerance);
      }
    }
    clear();
    if (const Status st = reserve_storage(count); st != Status::ok) {
      return st;
    }
    Vec2 prev = { other.m_segments[0].x_begin(), other.m_segments[0].y_begin() };
    auto add  = [&](Vec2 p) noexcept {
      const ArcResult seg = build_segment({ prev.x, prev.y }, { p.x, p.y });
      if (seg.ok()) {  // a vertex on the previous one is skipped
        append(seg.curve);
        prev = p;
      }
    };
    for (std::size_t k = 0; k < other.m_size; ++k) {
      const ClothoidCurve &c = other.m_segments[k];
      if (!(c.length() > 0)) {
        continue;
      }
      const std::size_t ns = polyline_pieces(c, tolerance);
      for (std::size_t i = 1; i < ns; ++i) {
        add(c.eval(static_cast<real_type>(i) * c.length() / static_cast<real_type>(ns)));
      }
      add(c.end_point());
    }
    if (empty()) {
      return Status::invalid_input;  // a list of length 0
    }
    adjust_angles();
    if (other.m_closed) {
      make_closed();
    }
    return Status::ok;
  }

  Status ClothoidListBase::build_polyline(const ClothoidCurve &curve, real_type tolerance) noexcept {
    std::array<ClothoidCurve, 1> segment{ curve };
    std::array<real_type, 2> abscissae{};
    FixedClothoidList one(segment, abscissae);
    if (const Status st = one.push_back(curve); st != Status::ok) {
      return st;
    }
    return build_polyline(one, tolerance);
  }

  Status ClothoidListBase::build_G2(std::span<const real_type> x,
                                    std::span<const real_type> y,
                                    real_type theta_init,
                                    real_type theta_end,
                                    std::span<real_type> workspace,
                                    const SplineOptions &options) noexcept {
    std::span<real_type> theta;
    std::span<real_type> ws;
    if (Status st = split_workspace(x.size(), workspace, theta, ws); st != Status::ok) {
      return st;
    }
    const SplineResult r = spline_angles_G2(x, y, theta_init, theta_end, theta, ws, cold_start(options));
    if (!r.ok()) {
      clear();
      return r.status;
    }
    return build_G1(x, y, theta);
  }

  Status ClothoidListBase::build_G2(std::span<const real_type> x,
                                    std::span<const real_type> y,
                                    const EndCondition &begin,
                                    const EndCondition &end,
                                    std::span<real_type> workspace,
                                    const SplineOptions &options) noexcept {
    const auto [theta_init, kappa_init] = begin;
    const auto [theta_end, kappa_end]   = end;
    const std::size_t n                 = x.size();
    if (n < 2 || y.size() != n) {
      return Status::invalid_input;
    }
    clear();
    const CurveState p_begin{ x[0], y[0], theta_init, kappa_init };
    const CurveState p_end{ x[n - 1], y[n - 1], theta_end, kappa_end };
    if (n == 2) {
      const G2Solution<3> s = build_G2_3clothoids(p_begin, p_end);
      if (!s.ok()) {
        return s.status;
      }
      return push_back(s);
    }
    if (const Status st = reserve_storage(n + 3); st != Status::ok) {
      return st;
    }
    std::span<real_type> theta;
    std::span<real_type> ws;
    if (Status st = split_workspace(n, workspace, theta, ws); st != Status::ok) {
      return st;
    }
    const SplineResult r = spline_angles_G2(x, y, theta_init, theta_end, theta, ws, cold_start(options));
    if (!r.ok()) {
      return r.status;
    }
    auto fail = [&](Status st) noexcept {
      clear();
      return st;
    };
    // first segment
    G1Result c = clothoids::build_G1({ x[0], y[0], theta[0] }, { x[1], y[1], theta[1] });
    if (!c.ok()) {
      return fail(c.status);
    }
    G2Solution<3> s = build_G2_3clothoids(p_begin, { x[1], y[1], c.curve.theta_end(), c.curve.kappa_end() });
    if (!s.ok()) {
      return fail(s.status);
    }
    append(s.segments);
    // interior segments
    for (std::size_t k = 2; k + 1 < n; ++k) {
      c = clothoids::build_G1({ x[k - 1], y[k - 1], theta[k - 1] }, { x[k], y[k], theta[k] });
      if (!c.ok()) {
        return fail(c.status);
      }
      append(c.curve);
    }
    // last segment
    s = build_G2_3clothoids(m_segments[last()].state_end(), p_end);
    if (!s.ok()) {
      return fail(s.status);
    }
    append(s.segments);
    adjust_angles();
    return Status::ok;
  }

  Status ClothoidListBase::build_G2_cyclic(std::span<const real_type> x,
                                           std::span<const real_type> y,
                                           std::span<real_type> workspace,
                                           const SplineOptions &options) noexcept {
    const std::size_t n = x.size();
    if (n < 3 || y.size() != n || !coincide(x[0], y[0], x[n - 1], y[n - 1])) {
      clear();
      return Status::invalid_input;
    }
    std::span<real_type> theta;
    std::span<real_type> ws;
    if (Status st = split_workspace(n, workspace, theta, ws); st != Status::ok) {
      return st;
    }
    const SplineResult r = spline_angles_G2_cyclic(x, y, theta, ws, cold_start(options));
    if (!r.ok()) {
      clear();
      return r.status;
    }
    const Status st = build_G1(x, y, theta);
    if (st == Status::ok) {
      make_closed();
    }
    return st;
  }

  Status ClothoidListBase::build_G2_optimal(std::span<const real_type> x,
                                            std::span<const real_type> y,
                                            SplineTarget target,
                                            std::span<real_type> workspace,
                                            const SplineOptions &options) noexcept {
    std::span<real_type> theta;
    std::span<real_type> ws;
    if (Status st = split_workspace(x.size(), workspace, theta, ws); st != Status::ok) {
      return st;
    }
    const SplineResult r = spline_angles_G2_optimal(x, y, target, theta, ws, cold_start(options));
    if (!r.ok()) {
      clear();
      return r.status;
    }
    return build_G1(x, y, theta);
  }

  // -- ClothoidListBase: building from the data at the breakpoints ----------------------------------------------------

  Status ClothoidListBase::build_from_curvature(const Pose &start,
                                                std::span<const real_type> s,
                                                std::span<const real_type> kappa) noexcept {
    const auto [x0, y0, theta0] = start;
    const std::size_t n         = s.size();
    if (n < 2 || kappa.size() != n || !increasing(s)) {
      return Status::invalid_input;
    }
    if (const Status st = reserve_storage(n - 1); st != Status::ok) {
      return st;
    }
    clear();
    const real_type L = s[1] - s[0];
    append(ClothoidCurve({ x0, y0, theta0, kappa[0] }, (kappa[1] - kappa[0]) / L, L));
    for (std::size_t k = 1; k + 1 < n; ++k) {
      const real_type h = s[k + 1] - s[k];
      append(from_end(kappa[k], (kappa[k + 1] - kappa[k]) / h, h));
    }
    return Status::ok;
  }

  Status ClothoidListBase::build_from_nodes(std::span<const real_type> x,
                                            std::span<const real_type> y,
                                            std::span<const real_type> s,
                                            std::span<const real_type> theta,
                                            std::span<const real_type> kappa) noexcept {
    const std::size_t n = x.size();
    if (n < 2 || y.size() != n || s.size() != n || theta.size() != n || kappa.size() != n || !increasing(s)) {
      return Status::invalid_input;
    }
    if (const Status st = reserve_storage(n - 1); st != Status::ok) {
      return st;
    }
    clear();
    for (std::size_t k = 0; k + 1 < n; ++k) {
      const real_type L = s[k + 1] - s[k];
      append(ClothoidCurve({ x[k], y[k], theta[k], kappa[k] }, (kappa[k + 1] - kappa[k]) / L, L));
    }
    return Status::ok;
  }

  // -- ClothoidListBase: closure --------------------------------------------------------------------------------------

  JointGap ClothoidListBase::joint_gap(std::size_t i) const noexcept {
    CLOTHOIDS_ASSERT(i < m_size);
    const CurveState e = m_segments[i].state_end();
    const CurveState b = m_segments[i + 1 == m_size ? 0 : i + 1].state_begin();
    return { b.x - e.x, b.y - e.y, remove_2pi(b.theta - e.theta), b.kappa - e.kappa };
  }

  JointGap ClothoidListBase::closing_gap() const noexcept {
    CLOTHOIDS_ASSERT(!empty());
    return joint_gap(m_size - 1);
  }

  JointGap ClothoidListBase::max_joint_gap() const noexcept {
    JointGap m;
    const std::size_t joints = m_closed ? m_size : (m_size == 0 ? 0 : m_size - 1);
    for (std::size_t i = 0; i < joints; ++i) {
      const JointGap g = joint_gap(i);
      m.x              = std::max(m.x, std::abs(g.x));
      m.y              = std::max(m.y, std::abs(g.y));
      m.theta          = std::max(m.theta, std::abs(g.theta));
      m.kappa          = std::max(m.kappa, std::abs(g.kappa));
    }
    return m;
  }

  // -- ClothoidListBase: segment lookup -------------------------------------------------------------------------------

  std::size_t ClothoidListBase::find_segment(real_type s) const noexcept {
    return locate(s).index;
  }

  SegmentLocation ClothoidListBase::locate(real_type s) const noexcept {
    CLOTHOIDS_ASSERT(!empty());
    return find(wrap(s));
  }

  // -- ClothoidListBase: initial and final state ----------------------------------------------------------------------

  real_type ClothoidListBase::x_end() const noexcept {
    return m_segments[last()].x_end();
  }

  real_type ClothoidListBase::y_end() const noexcept {
    return m_segments[last()].y_end();
  }

  CurveState ClothoidListBase::state_end() const noexcept {
    return m_segments[last()].state_end();
  }

  // -- ClothoidListBase: angle and curvature --------------------------------------------------------------------------

  real_type ClothoidListBase::theta(real_type s) const noexcept {
    const SegmentLocation l = locate(s);
    return m_segments[l.index].theta(l.s);
  }

  real_type ClothoidListBase::kappa(real_type s) const noexcept {
    const SegmentLocation l = locate(s);
    return m_segments[l.index].kappa(l.s);
  }

  real_type ClothoidListBase::kappa_D(real_type s) const noexcept {
    return m_segments[locate(s).index].dkappa();
  }

  // -- ClothoidListBase: position and derivatives ---------------------------------------------------------------------

  Vec2 ClothoidListBase::eval(real_type s) const noexcept {
    const SegmentLocation l = locate(s);
    return m_segments[l.index].eval(l.s);
  }

  real_type ClothoidListBase::X(real_type s) const noexcept {
    return eval(s).x;
  }

  real_type ClothoidListBase::Y(real_type s) const noexcept {
    return eval(s).y;
  }

  Vec2 ClothoidListBase::eval_D(real_type s) const noexcept {
    const SegmentLocation l = locate(s);
    return m_segments[l.index].eval_D(l.s);
  }

  Vec2 ClothoidListBase::eval_DD(real_type s) const noexcept {
    const SegmentLocation l = locate(s);
    return m_segments[l.index].eval_DD(l.s);
  }

  Vec2 ClothoidListBase::eval_DDD(real_type s) const noexcept {
    const SegmentLocation l = locate(s);
    return m_segments[l.index].eval_DDD(l.s);
  }

  Vec2 ClothoidListBase::tangent(real_type s) const noexcept {
    return eval_D(s);
  }

  Vec2 ClothoidListBase::normal(real_type s) const noexcept {
    const SegmentLocation l = locate(s);
    return m_segments[l.index].normal(l.s);
  }

  CurveState ClothoidListBase::state(real_type s) const noexcept {
    const SegmentLocation l = locate(s);
    return m_segments[l.index].state(l.s);
  }

  // -- ClothoidListBase: offset curve (ISO) ---------------------------------------------------------------------------

  Vec2 ClothoidListBase::eval(real_type s, real_type offset) const noexcept {
    const SegmentLocation l = locate(s);
    return m_segments[l.index].eval(l.s, offset);
  }

  Vec2 ClothoidListBase::eval_D(real_type s, real_type offset) const noexcept {
    const SegmentLocation l = locate(s);
    return m_segments[l.index].eval_D(l.s, offset);
  }

  Vec2 ClothoidListBase::eval_DD(real_type s, real_type offset) const noexcept {
    const SegmentLocation l = locate(s);
    return m_segments[l.index].eval_DD(l.s, offset);
  }

  Vec2 ClothoidListBase::eval_DDD(real_type s, real_type offset) const noexcept {
    const SegmentLocation l = locate(s);
    return m_segments[l.index].eval_DDD(l.s, offset);
  }

  CurveState ClothoidListBase::state(real_type s, real_type offset) const noexcept {
    const SegmentLocation l = locate(s);
    return m_segments[l.index].state(l.s, offset);
  }

  real_type ClothoidListBase::length(real_type offset) const noexcept {
    real_type L = 0;
    for (const ClothoidCurve &c : segments()) {
      L += c.length(offset);
    }
    return L;
  }

  // -- ClothoidListBase: offset curve (SAE) ---------------------------------------------------------------------------

  Vec2 ClothoidListBase::eval_SAE(real_type s, real_type offset) const noexcept {
    return eval(s, -offset);
  }

  Vec2 ClothoidListBase::eval_SAE_D(real_type s, real_type offset) const noexcept {
    return eval_D(s, -offset);
  }

  Vec2 ClothoidListBase::eval_SAE_DD(real_type s, real_type offset) const noexcept {
    return eval_DD(s, -offset);
  }

  Vec2 ClothoidListBase::eval_SAE_DDD(real_type s, real_type offset) const noexcept {
    return eval_DDD(s, -offset);
  }

  CurveState ClothoidListBase::state_SAE(real_type s, real_type offset) const noexcept {
    return state(s, -offset);
  }

  real_type ClothoidListBase::length_SAE(real_type offset) const noexcept {
    return length(-offset);
  }

  // -- ClothoidListBase: closest point --------------------------------------------------------------------------------

  ClosestPoint ClothoidListBase::closest_point(real_type qx, real_type qy, real_type offset) const noexcept {
    const std::size_t k = last();
    return closest_point_in(qx, qy, offset, { 0, 0 }, { k, m_segments[k].length() });
  }

  ClosestPoint ClothoidListBase::closest_point_SAE(real_type qx, real_type qy, real_type offset) const noexcept {
    ClosestPoint r = closest_point(qx, qy, -offset);
    r.t            = -r.t;
    return r;
  }

  ClosestPoint ClothoidListBase::closest_point_in_range(real_type qx,
                                                        real_type qy,
                                                        std::size_t first_segment,
                                                        std::size_t last_segment,
                                                        real_type offset) const noexcept {
    CLOTHOIDS_ASSERT(first_segment < m_size && last_segment < m_size);
    auto range = [&](std::size_t first, std::size_t last) noexcept {
      return closest_point_in(qx, qy, offset, { first, 0 }, { last, m_segments[last].length() });
    };
    if (first_segment <= last_segment) {
      return range(first_segment, last_segment);
    }
    CLOTHOIDS_ASSERT(m_closed);
    const ClosestPoint a = range(first_segment, last());
    const ClosestPoint b = range(0, last_segment);
    return better(b, a) ? b : a;
  }

  ClosestPoint ClothoidListBase::closest_point_in_range_SAE(real_type qx,
                                                            real_type qy,
                                                            std::size_t first_segment,
                                                            std::size_t last_segment,
                                                            real_type offset) const noexcept {
    ClosestPoint r = closest_point_in_range(qx, qy, first_segment, last_segment, -offset);
    r.t            = -r.t;
    return r;
  }

  ClosestPoint ClothoidListBase::closest_point_in_s_range(real_type qx,
                                                          real_type qy,
                                                          real_type s_begin,
                                                          real_type s_end,
                                                          real_type offset) const noexcept {
    CLOTHOIDS_ASSERT(!empty());
    const real_type L = length();
    auto range        = [&](real_type a, real_type b) noexcept {  // 0 <= a <= b <= L
      return closest_point_in(qx, qy, offset, find(a), find(b));
    };
    if (!m_closed) {
      CLOTHOIDS_ASSERT(s_begin <= s_end);
      return range(std::clamp(std::min(s_begin, s_end), real_type{ 0 }, L),
                   std::clamp(std::max(s_begin, s_end), real_type{ 0 }, L));
    }
    if (s_end - s_begin >= L) {
      return closest_point(qx, qy, offset);
    }
    const real_type a = wrap(s_begin);
    const real_type b = wrap(s_end);
    if (a <= b) {
      return range(a, b);
    }
    const ClosestPoint r1 = range(a, L);  // across the closing point
    const ClosestPoint r2 = range(0, b);
    return better(r2, r1) ? r2 : r1;
  }

  ClosestPoint ClothoidListBase::closest_point_in_s_range_SAE(real_type qx,
                                                              real_type qy,
                                                              real_type s_begin,
                                                              real_type s_end,
                                                              real_type offset) const noexcept {
    ClosestPoint r = closest_point_in_s_range(qx, qy, s_begin, s_end, -offset);
    r.t            = -r.t;
    return r;
  }

  // -- ClothoidListBase: intersections --------------------------------------------------------------------------------

  namespace {

    bool boxes_overlap(const BoundingBox &a, real_type ma, const BoundingBox &b, real_type mb) noexcept {
      // false for an empty box (infinite bounds)
      return a.x_min - ma <= b.x_max + mb && b.x_min - mb <= a.x_max + ma && a.y_min - ma <= b.y_max + mb &&
             b.y_min - mb <= a.y_max + ma;
    }

    real_type box_scale(const BoundingBox &b, real_type offset) noexcept {
      if (b.empty()) {
        return 0;
      }
      return std::max({ std::abs(b.x_min), std::abs(b.x_max), std::abs(b.y_min), std::abs(b.y_max) }) +
             std::abs(offset);
    }

    // The intersections of segment i of a list with segment j of another (or an arc), in the abscissae of the lists.
    class SegmentSink final : public detail::IntersectionSink {
     public:
      explicit SegmentSink(detail::IntersectionCollector &out) noexcept
          : m_out(out) {}

      // Segment i, starting at abscissa s1 of the first list, and segment j at s2 of the second one; a point at the
      // end of a segment belongs to the next segment, unless it is the last one of an open list.
      void set(std::size_t i,
               const ClothoidCurve &c1,
               real_type offset,
               real_type s1,
               bool end1,
               std::size_t j,
               const ClothoidCurve &c2,
               real_type s2,
               bool end2) noexcept {
        m_i      = i;
        m_c1     = &c1;
        m_offset = offset;
        m_s1     = s1;
        m_len1   = end1 ? std::numeric_limits<real_type>::infinity() : c1.length();
        m_j      = j;
        m_s2     = s2;
        m_len2   = end2 ? std::numeric_limits<real_type>::infinity() : c2.length();
      }

      bool add(const detail::ArcIntersection &x) noexcept override {
        if (!x.overlap && (x.s1 >= m_len1 || x.s2 >= m_len2)) {
          return true;
        }
        return m_out.add({ m_s1 + x.s1,
                           m_s2 + x.s2,
                           m_c1->eval(x.s1, m_offset),
                           m_i,
                           m_j,
                           x.overlap,
                           m_s1 + x.s1_end,
                           m_s2 + x.s2_end });
      }

     private:
      detail::IntersectionCollector &m_out;
      const ClothoidCurve *m_c1{ nullptr };
      real_type m_offset{ 0 };
      std::size_t m_i{ 0 };
      std::size_t m_j{ 0 };
      real_type m_s1{ 0 };
      real_type m_s2{ 0 };
      real_type m_len1{ 0 };
      real_type m_len2{ 0 };
    };

    // The parts of the segments of a list (detail::arc_parts()) for one offset, kept while a search runs: a segment
    // meets several segments of the other list, mostly one after the other in the traversal of the trees. Direct
    // mapped by the index of the segment; the parts are not initialized until a segment takes their place.
    class PartsCache {
     public:
      PartsCache(const ClothoidCurve *segments, real_type offset) noexcept
          : m_segments(segments),
            m_offset(offset) {
        m_key.fill(std::numeric_limits<std::size_t>::max());
      }

      const detail::ArcParts &get(std::size_t k) noexcept {
        const std::size_t slot = k % slots;
        if (m_key[slot] != k) {
          m_parts[slot] = detail::arc_parts(m_segments[k], m_offset);
          m_key[slot]   = k;
        }
        return m_parts[slot];
      }

     private:
      static constexpr std::size_t slots = 16;
      const ClothoidCurve *m_segments;
      real_type m_offset;
      std::array<std::size_t, slots> m_key;
      std::array<detail::ArcParts, slots> m_parts;
    };

  }  // namespace

  IntersectionResult ClothoidListBase::intersect_impl(const ClothoidListBase *other_list,
                                                      const ClothoidCurve *other_curve,
                                                      std::span<Intersection> out,
                                                      real_type offset,
                                                      real_type other_offset,
                                                      bool stop_at_first,
                                                      CollisionHint *hint) const noexcept {
    detail::IntersectionCollector collector(out, stop_at_first);
    const std::size_t n2 = other_list != nullptr ? other_list->m_size : 1;
    if (m_size == 0 || n2 == 0) {
      return collector.finish(0);
    }
    auto segment2 = [&](std::size_t j) noexcept -> const ClothoidCurve & {
      return other_list != nullptr ? other_list->m_segments[j] : *other_curve;
    };
    const BoundingBox box2 = other_list != nullptr ? other_list->bounding_box() : other_curve->bounding_box();
    const real_type scale  = std::max(box_scale(bounding_box(), offset), box_scale(box2, other_offset));
    // one tolerance for all the pairs of segments, from the size of the lists
    const detail::IntersectionTolerance tol = detail::intersection_tolerance(scale);
    // the boxes of the segments are those of the arcs: the offset curves are within |offset| of them
    const real_type slack = tol.distance;
    const real_type m1    = std::abs(offset) + slack;
    const real_type m2    = std::abs(other_offset) + slack;
    if (!boxes_overlap(bounding_box(), m1, box2, m2)) {
      return collector.finish(tol.abscissa);
    }

    SegmentSink sink(collector);
    PartsCache parts1(m_segments, offset);
    PartsCache parts2(other_list != nullptr ? other_list->m_segments : other_curve, other_offset);
    // false when the search stops at an intersection: a collision test records the pair of segments in the hint
    auto solve_pair = [&](std::size_t i, std::size_t j) noexcept {
      const ClothoidCurve &c1 = m_segments[i];
      const ClothoidCurve &c2 = segment2(j);
      sink.set(i,
               c1,
               offset,
               m_s[i],
               i + 1 == m_size && !m_closed,
               j,
               c2,
               other_list != nullptr ? other_list->m_s[j] : 0,
               other_list == nullptr || (j + 1 == n2 && !other_list->m_closed));
      if (detail::intersect_arcs(c1, offset, parts1.get(i), c2, other_offset, parts2.get(j), tol, sink)) {
        return true;
      }
      if (hint != nullptr) {
        *hint = { i, j };
      }
      return false;
    };
    auto leaf_box1 = [&](std::size_t i) noexcept {
      return m_index != nullptr ? m_index[m_leaves + i] : m_segments[i].bounding_box();
    };
    auto leaf_box2 = [&](std::size_t j) noexcept {
      return other_list == nullptr            ? box2
             : other_list->m_index != nullptr ? other_list->m_index[other_list->m_leaves + j]
                                              : other_list->m_segments[j].bounding_box();
    };
    // The pair of the hint first; the search skips it after.
    std::size_t tried1 = m_size;
    std::size_t tried2 = n2;
    if (hint != nullptr && hint->segment1 < m_size && hint->segment2 < n2) {
      tried1 = hint->segment1;
      tried2 = hint->segment2;
      if (boxes_overlap(leaf_box1(tried1), m1, leaf_box2(tried2), m2) && !solve_pair(tried1, tried2)) {
        return collector.finish(tol.abscissa);
      }
    }
    auto solve = [&](std::size_t i, std::size_t j) noexcept {
      return (i == tried1 && j == tried2) || solve_pair(i, j);
    };

    // A point at a joint is found on the segment that ends there or on the next one: it belongs to the next one.
    auto finish = [&]() noexcept {
      const IntersectionResult r = collector.finish(tol.abscissa);
      for (Intersection &x : collector.written()) {
        x.segment1 = find(x.s1).index;
        x.segment2 = other_list != nullptr ? other_list->find(x.s2).index : 0;
      }
      return r;
    };

    const bool indexed = m_index != nullptr && (other_list == nullptr || other_list->m_index != nullptr);
    if (!indexed) {
      // Scan: the pairs of segments whose boxes overlap.
      for (std::size_t i = 0; i < m_size; ++i) {
        const BoundingBox b1 = leaf_box1(i);
        if (!boxes_overlap(b1, m1, box2, m2)) {
          continue;
        }
        for (std::size_t j = 0; j < n2; ++j) {
          if (boxes_overlap(b1, m1, leaf_box2(j), m2) && !solve(i, j)) {
            return finish();
          }
        }
      }
      return finish();
    }

    // Depth first traversal of the two trees (an arc is a tree of one leaf): each step pops a pair of nodes whose
    // boxes overlap and pushes the pairs with the children of the larger node, so that the stack holds at most one
    // pair per level of the two trees, plus one.
    const std::size_t leaves2 = other_list != nullptr ? other_list->m_leaves : 1;
    auto node2                = [&](std::size_t id) noexcept -> const BoundingBox                &{
      return other_list != nullptr ? other_list->m_index[id] : box2;
    };
    struct NodePair {
      std::size_t a, b;  // node ids; leaf k is node leaves + k
    };
    std::array<NodePair, 2 * std::numeric_limits<std::size_t>::digits + 2> stack;
    std::size_t top = 0;
    stack[top++]    = { 1, 1 };
    auto size       = [](const BoundingBox &b) noexcept {
      return (b.x_max - b.x_min) + (b.y_max - b.y_min);
    };
    while (top > 0) {
      const NodePair p      = stack[--top];
      const BoundingBox &ba = m_index[p.a];
      const BoundingBox &bb = node2(p.b);
      if (!boxes_overlap(ba, m1, bb, m2)) {
        continue;
      }
      const bool leaf_a = p.a >= m_leaves;
      const bool leaf_b = p.b >= leaves2;
      if (leaf_a && leaf_b) {
        if (!solve(p.a - m_leaves, p.b - leaves2)) {
          break;
        }
        continue;
      }
      if (leaf_b || (!leaf_a && size(ba) >= size(bb))) {
        stack[top++] = { 2 * p.a + 1, p.b };
        stack[top++] = { 2 * p.a, p.b };
      } else {
        stack[top++] = { p.a, 2 * p.b + 1 };
        stack[top++] = { p.a, 2 * p.b };
      }
    }
    return finish();
  }

  IntersectionResult ClothoidListBase::intersect(const ClothoidListBase &other,
                                                 std::span<Intersection> out,
                                                 real_type offset,
                                                 real_type other_offset) const noexcept {
    return intersect_impl(&other, nullptr, out, offset, other_offset, false, nullptr);
  }

  IntersectionResult ClothoidListBase::intersect_SAE(const ClothoidListBase &other,
                                                     std::span<Intersection> out,
                                                     real_type offset,
                                                     real_type other_offset) const noexcept {
    return intersect_impl(&other, nullptr, out, -offset, -other_offset, false, nullptr);
  }

  IntersectionResult ClothoidListBase::intersect(const ClothoidCurve &other,
                                                 std::span<Intersection> out,
                                                 real_type offset,
                                                 real_type other_offset) const noexcept {
    return intersect_impl(nullptr, &other, out, offset, other_offset, false, nullptr);
  }

  IntersectionResult ClothoidListBase::intersect_SAE(const ClothoidCurve &other,
                                                     std::span<Intersection> out,
                                                     real_type offset,
                                                     real_type other_offset) const noexcept {
    return intersect_impl(nullptr, &other, out, -offset, -other_offset, false, nullptr);
  }

  bool ClothoidListBase::collision(const ClothoidListBase &other,
                                   real_type offset,
                                   real_type other_offset) const noexcept {
    return intersect_impl(&other, nullptr, {}, offset, other_offset, true, nullptr).count > 0;
  }

  bool ClothoidListBase::collision_SAE(const ClothoidListBase &other,
                                       real_type offset,
                                       real_type other_offset) const noexcept {
    return intersect_impl(&other, nullptr, {}, -offset, -other_offset, true, nullptr).count > 0;
  }

  bool ClothoidListBase::collision(const ClothoidCurve &other,
                                   real_type offset,
                                   real_type other_offset) const noexcept {
    return intersect_impl(nullptr, &other, {}, offset, other_offset, true, nullptr).count > 0;
  }

  bool ClothoidListBase::collision_SAE(const ClothoidCurve &other,
                                       real_type offset,
                                       real_type other_offset) const noexcept {
    return intersect_impl(nullptr, &other, {}, -offset, -other_offset, true, nullptr).count > 0;
  }

  bool ClothoidListBase::collision(const ClothoidListBase &other,
                                   CollisionHint &hint,
                                   real_type offset,
                                   real_type other_offset) const noexcept {
    return intersect_impl(&other, nullptr, {}, offset, other_offset, true, &hint).count > 0;
  }

  bool ClothoidListBase::collision_SAE(const ClothoidListBase &other,
                                       CollisionHint &hint,
                                       real_type offset,
                                       real_type other_offset) const noexcept {
    return intersect_impl(&other, nullptr, {}, -offset, -other_offset, true, &hint).count > 0;
  }

  bool ClothoidListBase::collision(const ClothoidCurve &other,
                                   CollisionHint &hint,
                                   real_type offset,
                                   real_type other_offset) const noexcept {
    return intersect_impl(nullptr, &other, {}, offset, other_offset, true, &hint).count > 0;
  }

  bool ClothoidListBase::collision_SAE(const ClothoidCurve &other,
                                       CollisionHint &hint,
                                       real_type offset,
                                       real_type other_offset) const noexcept {
    return intersect_impl(nullptr, &other, {}, -offset, -other_offset, true, &hint).count > 0;
  }

  // -- ClothoidListBase: spatial index --------------------------------------------------------------------------------

  bool ClothoidListBase::has_index() const noexcept {
    return m_index != nullptr;
  }

  BoundingBox ClothoidListBase::bounding_box() const noexcept {
    if (m_index != nullptr) {
      return m_index[1];
    }
    BoundingBox box;
    for (const ClothoidCurve &c : segments()) {
      box = merge(box, c.bounding_box());
    }
    return box;
  }

  BoundingBox ClothoidListBase::bounding_box(real_type offset) const noexcept {
    if (offset == 0) {
      return bounding_box();
    }
    BoundingBox box;
    for (const ClothoidCurve &c : segments()) {
      box = merge(box, c.bounding_box(offset));
    }
    return box;
  }

  BoundingBox ClothoidListBase::bounding_box_SAE(real_type offset) const noexcept {
    return bounding_box(-offset);
  }

  // -- ClothoidListBase: sampling -------------------------------------------------------------------------------------

  SampleResult ClothoidListBase::sample(real_type max_angle,
                                        real_type max_length,
                                        std::span<real_type> out,
                                        real_type offset) const noexcept {
    CLOTHOIDS_ASSERT(!empty());
    // Each segment writes its abscissae over the last one of the previous segment, its abscissa 0, and they are moved
    // to the abscissae of the list.
    std::size_t count = 1;
    for (std::size_t k = 0; k < m_size; ++k) {
      const ClothoidCurve &c = m_segments[k];
      const std::size_t pos  = count - 1;
      const SampleResult r   = c.sample(max_angle, max_length, out.subspan(std::min(pos, out.size())), offset);
      if (r.status == Status::invalid_input) {
        return { r.status, 0 };
      }
      for (std::size_t j = pos; j < std::min(pos + r.count, out.size()); ++j) {
        out[j] = out[j] == c.length() ? m_s[k + 1] : m_s[k] + out[j];
      }
      count = pos + r.count;
    }
    return { count > out.size() ? Status::capacity_exceeded : Status::ok, count };
  }

  SampleResult ClothoidListBase::sample_SAE(real_type max_angle,
                                            real_type max_length,
                                            std::span<real_type> out,
                                            real_type offset) const noexcept {
    return sample(max_angle, max_length, out, -offset);
  }

  // -- ClothoidListBase: transformations ------------------------------------------------------------------------------

  void ClothoidListBase::translate(real_type dx, real_type dy) noexcept {
    for (ClothoidCurve &c : std::span(m_segments, m_size)) {
      c.translate(dx, dy);
    }
    if (m_index != nullptr) {
      for (BoundingBox &b : std::span(m_index + 1, 2 * m_leaves - 1)) {  // the empty boxes stay empty
        b = { b.x_min + dx, b.y_min + dy, b.x_max + dx, b.y_max + dy };
      }
    }
  }

  void ClothoidListBase::rotate(real_type angle, real_type cx, real_type cy) noexcept {
    for (ClothoidCurve &c : std::span(m_segments, m_size)) {
      c.rotate(angle, cx, cy);
    }
    rebuild_index();
  }

  void ClothoidListBase::scale(real_type factor) noexcept {
    if (empty()) {
      return;
    }
    Vec2 p = m_segments[0].begin_point();
    for (ClothoidCurve &c : std::span(m_segments, m_size)) {
      c.scale(factor);
      c.change_origin(p.x, p.y);
      p = c.end_point();
    }
    update_abscissae();
    rebuild_index();
  }

  void ClothoidListBase::reverse() noexcept {
    if (empty()) {
      return;
    }
    std::reverse(m_segments, m_segments + m_size);
    m_segments[0].reverse();
    Vec2 p = m_segments[0].end_point();
    for (std::size_t k = 1; k < m_size; ++k) {
      ClothoidCurve &c = m_segments[k];
      c.reverse();
      c.change_origin(p.x, p.y);
      p = c.end_point();
    }
    adjust_angles();
    update_abscissae();
    rebuild_index();
  }

  void ClothoidListBase::change_origin(real_type x0, real_type y0) noexcept {
    if (!empty()) {
      translate(x0 - x_begin(), y0 - y_begin());
    }
  }

  Status ClothoidListBase::trim(real_type s_begin, real_type s_end) noexcept {
    TrimRange r;
    if (const Status st = trim_range(s_begin, s_end, r); st != Status::ok) {
      return st;
    }
    if (const Status st = reserve_storage(r.count); st != Status::ok) {
      return st;
    }
    const std::size_t n = m_size;
    if (r.wrapped) {
      // segments first, ..., n - 1, 0, ..., last; the segment first once more at the end when last == first
      std::rotate(m_segments, m_segments + r.first, m_segments + n);
      if (r.count > n) {
        m_segments[n] = m_segments[0];
      }
      m_segments[0]           = piece(m_segments[0], r.s_first, m_segments[0].length());
      m_segments[r.count - 1] = piece(m_segments[r.count - 1], 0, r.s_last);
    } else {
      if (r.first > 0) {
        std::copy(m_segments + r.first, m_segments + r.last + 1, m_segments);
      }
      if (r.count == 1) {
        m_segments[0] = piece(m_segments[0], r.s_first, r.s_last);
      } else {
        m_segments[0]           = piece(m_segments[0], r.s_first, m_segments[0].length());
        m_segments[r.count - 1] = piece(m_segments[r.count - 1], 0, r.s_last);
      }
    }
    m_size   = r.count;
    m_closed = false;
    m_s[0]   = 0;
    update_abscissae();
    if (r.wrapped) {
      adjust_angles();  // across the closing point
    }
    rebuild_index();
    return Status::ok;
  }

  Status ClothoidListBase::trim(real_type s_begin, real_type s_end, ClothoidListBase &out) const noexcept {
    if (&out == this) {
      return out.trim(s_begin, s_end);
    }
    TrimRange r;
    if (const Status st = trim_range(s_begin, s_end, r); st != Status::ok) {
      return st;
    }
    if (const Status st = out.reserve_storage(r.count); st != Status::ok) {
      return st;
    }
    out.clear();
    if (r.count == 1) {
      out.append(piece(m_segments[r.first], r.s_first, r.s_last));
      return Status::ok;
    }
    out.append(piece(m_segments[r.first], r.s_first, m_segments[r.first].length()));
    for (std::size_t j = 1; j + 1 < r.count; ++j) {
      out.append(m_segments[(r.first + j) % m_size]);
    }
    out.append(piece(m_segments[r.last], 0, r.s_last));
    if (r.wrapped) {
      out.adjust_angles();  // across the closing point
    }
    return Status::ok;
  }

  // -- ClothoidListBase: storage --------------------------------------------------------------------------------------

  void ClothoidListBase::set_storage(ClothoidCurve *segments,
                                     real_type *abscissae,
                                     BoundingBox *index,
                                     std::size_t capacity) noexcept {
    m_segments = segments;
    m_s        = abscissae;
    m_capacity = capacity;
    m_index    = capacity > 0 ? index : nullptr;
    m_leaves   = m_index != nullptr ? std::bit_ceil(capacity) : 0;
  }

  void ClothoidListBase::rebuild_index(const BoundingBox *leaves) noexcept {
    if (m_index == nullptr) {
      return;
    }
    for (std::size_t k = 0; k < m_leaves; ++k) {
      if (k >= m_size) {
        m_index[m_leaves + k] = BoundingBox{};
      } else {
        m_index[m_leaves + k] = leaves != nullptr ? leaves[k] : m_segments[k].bounding_box();
      }
    }
    for (std::size_t i = m_leaves - 1; i > 0; --i) {
      m_index[i] = merge(m_index[2 * i], m_index[2 * i + 1]);
    }
  }

  const BoundingBox *ClothoidListBase::index_leaves() const noexcept {
    return m_index != nullptr ? m_index + m_leaves : nullptr;
  }

  void ClothoidListBase::set_content(std::size_t num_segments, bool closed) noexcept {
    CLOTHOIDS_ASSERT(num_segments <= m_capacity);
    m_size   = num_segments;
    m_closed = closed;
  }

  // -- ClothoidListBase: helpers --------------------------------------------------------------------------------------

  // The segments of the part of the list from s_begin to s_end, see trim().
  Status ClothoidListBase::trim_range(real_type s_begin, real_type s_end, TrimRange &range) const noexcept {
    if (empty() || !(s_begin <= s_end || m_closed) || std::isnan(s_begin) || std::isnan(s_end)) {
      return Status::invalid_input;
    }
    const real_type L = length();
    real_type a       = 0;  // start, in [0, L]
    real_type b       = 0;  // end, in [a, L], or in (0, L] when wrapped
    bool wrapped      = false;
    if (!m_closed) {
      a = std::clamp(s_begin, real_type{ 0 }, L);
      b = std::clamp(s_end, real_type{ 0 }, L);
    } else {
      a = wrap(s_begin);
      if (a >= L) {
        a = 0;  // wrap() rounded a tiny negative abscissa to L
      }
      // b is taken exactly, without sums that round: an end at a breakpoint must stay at that breakpoint. A range of
      // L or more is the whole loop from a.
      if (s_end - s_begin >= L) {
        b       = a > 0 ? a : L;
        wrapped = a > 0;
      } else {
        const real_type w = wrap(s_end) < L ? wrap(s_end) : 0;
        if (w >= a) {
          b = w;  // w == a: an empty part
        } else if (w == 0) {
          b = L;  // up to the closing point
        } else {
          b       = w;
          wrapped = true;
        }
      }
    }
    const real_type *first = m_s + 1;  // interior breakpoints
    const real_type *end   = m_s + m_size;
    // the segment where the part starts, and the one where it ends: at a breakpoint, the one ending there
    range.first   = find(a).index;
    range.last    = static_cast<std::size_t>(std::lower_bound(first, end, b) - first);
    range.wrapped = wrapped;
    if (!wrapped && range.last < range.first) {
      range.last = range.first;  // empty part at a breakpoint
    }
    // at the end of a segment its length, which m_s[k + 1] - m_s[k] can miss by a rounding
    auto local = [&](real_type s, std::size_t k) noexcept {
      return s == m_s[k + 1] ? m_segments[k].length() : s - m_s[k];
    };
    range.s_first = local(a, range.first);
    range.s_last  = local(b, range.last);
    range.count   = wrapped ? m_size - range.first + range.last + 1 : range.last - range.first + 1;
    return Status::ok;
  }

  // Segment index and local abscissa of an abscissa, without wrapping.
  SegmentLocation ClothoidListBase::find(real_type s) const noexcept {
    const real_type *first = m_s + 1;  // interior breakpoints
    const real_type *end   = m_s + m_size;
    const auto idx         = static_cast<std::size_t>(std::upper_bound(first, end, s) - first);
    return { idx, s - m_s[idx] };
  }

  // Make the angle of each segment the closest one to the final angle of the previous segment.
  void ClothoidListBase::adjust_angles() noexcept {
    for (std::size_t k = 1; k < m_size; ++k) {
      const ClothoidCurve &c = m_segments[k];
      const real_type theta0 = unwrap_angle(c.theta_begin(), m_segments[k - 1].theta_end());
      if (theta0 != c.theta_begin()) {
        m_segments[k] = ClothoidCurve({ c.x_begin(), c.y_begin(), theta0, c.kappa_begin() }, c.dkappa(), c.length());
        update_index(k);
      }
    }
  }

  void ClothoidListBase::update_abscissae() noexcept {
    for (std::size_t k = 0; k < m_size; ++k) {
      m_s[k + 1] = m_s[k] + m_segments[k].length();
    }
  }

  // Box of segment k in the spatial index, and of the nodes above it.
  void ClothoidListBase::update_index(std::size_t k) noexcept {
    if (m_index == nullptr) {
      return;
    }
    std::size_t i = m_leaves + k;
    m_index[i]    = m_segments[k].bounding_box();
    for (i /= 2; i > 0; i /= 2) {
      m_index[i] = merge(m_index[2 * i], m_index[2 * i + 1]);
    }
  }

  // Closest point on the segments first.index, ..., last.index, the first one from its abscissa first.s and the last
  // one up to last.s. The segments are visited only when their bounding box, enlarged by the offset, can hold a point
  // closer than the best one found.
  ClosestPoint ClothoidListBase::closest_point_in(real_type qx,
                                                  real_type qy,
                                                  real_type offset,
                                                  SegmentLocation first,
                                                  SegmentLocation last) const noexcept {
    ClosestPoint best;
    best.distance = std::numeric_limits<real_type>::infinity();
    auto solve    = [&](std::size_t k) noexcept {
      const ClothoidCurve &c = m_segments[k];
      const real_type lo     = k == first.index ? first.s : 0;
      const real_type hi     = k == last.index ? last.s : c.length();
      ClosestPoint r;
      if (lo > 0 || hi < c.length()) {
        ClothoidCurve part = c;
        part.trim(lo, hi);
        r = part.closest_point(qx, qy, offset);
        r.s += lo;
      } else {
        r = c.closest_point(qx, qy, offset);
      }
      r.s += m_s[k];
      r.segment = k;
      if (better(r, best)) {
        best = r;
      }
    };
    const real_type margin = std::abs(offset);

    if (m_index == nullptr) {
      // Scan. A segment lies in the disk of radius its length around its initial point: first the segment with the
      // smallest bound, then the others that can be closer.
      auto bound = [&](std::size_t k) noexcept {
        const ClothoidCurve &c = m_segments[k];
        return std::hypot(qx - c.x_begin(), qy - c.y_begin()) - c.length() - margin;
      };
      std::size_t k_min   = first.index;
      real_type bound_min = bound(k_min);
      for (std::size_t k = first.index + 1; k <= last.index; ++k) {
        if (const real_type b = bound(k); b < bound_min) {
          k_min     = k;
          bound_min = b;
        }
      }
      solve(k_min);
      for (std::size_t k = first.index; k <= last.index; ++k) {
        if (k != k_min && bound(k) < best.distance) {
          solve(k);
        }
      }
      return best;
    }

    // Depth first branch and bound on the tree, the nearer child first; each step pops one node and pushes at most
    // two, so the stack holds at most one node per level plus one. The segments reached are not solved at once: the
    // distance of their start bounds the result from above, which prunes the tree before any solution, and they are
    // solved later, nearer box first, when the buffer is full.
    struct Node {
      std::size_t id;   // leaf k is node m_leaves + k
      real_type bound;  // lower bound of the distance of the points in its box
    };
    // Node id covers the leaves [id size - m_leaves, (id + 1) size - m_leaves) with size = m_leaves / 2^depth.
    auto size = [&](std::size_t id) noexcept {
      return m_leaves >> (static_cast<unsigned>(std::bit_width(id)) - 1);
    };
    auto bound = [&](std::size_t id) noexcept {
      return std::max(real_type{ 0 }, m_index[id].distance(qx, qy) - margin);
    };
    // distance of the start of segment k, or of its part in the range
    auto start_distance = [&](std::size_t k) noexcept {
      const ClothoidCurve &c = m_segments[k];
      if (k == first.index && first.s > 0) {
        const Vec2 p = c.eval(first.s, offset);
        return std::hypot(p.x - qx, p.y - qy);
      }
      const real_type th = c.theta_begin();
      return std::hypot(c.x_begin() - offset * std::sin(th) - qx, c.y_begin() + offset * std::cos(th) - qy);
    };
    real_type upper = best.distance;  // distance of a point of the range: the result is not farther
    std::array<Node, 32> waiting;
    std::size_t nwaiting = 0;
    auto solve_waiting   = [&]() noexcept {
      std::sort(waiting.begin(),
                waiting.begin() + static_cast<std::ptrdiff_t>(nwaiting),
                [](const Node &a, const Node &b) {
                  return a.bound < b.bound;
                });
      for (std::size_t i = 0; i < nwaiting && waiting[i].bound < best.distance; ++i) {
        solve(waiting[i].id - m_leaves);
      }
      nwaiting = 0;
      upper    = std::min(upper, best.distance);
    };

    std::array<Node, std::numeric_limits<std::size_t>::digits + 1> stack;
    std::size_t top = 0;
    stack[top++]    = { 1, bound(1) };
    while (top > 0) {
      const Node node = stack[--top];
      if (node.bound >= upper) {
        continue;
      }
      if (node.id >= m_leaves) {
        upper               = std::min(upper, start_distance(node.id - m_leaves));
        waiting[nwaiting++] = node;
        if (nwaiting == waiting.size()) {
          solve_waiting();
        }
        continue;
      }
      std::array<Node, 2> children;
      std::size_t nchildren = 0;
      for (const std::size_t id : { 2 * node.id, 2 * node.id + 1 }) {
        const std::size_t n     = size(id);
        const std::size_t begin = id * n - m_leaves;
        if (begin > last.index || begin + n <= first.index) {
          continue;  // outside the range
        }
        if (const real_type b = bound(id); b < upper) {
          children[nchildren++] = { id, b };
        }
      }
      if (nchildren == 2 && children[0].bound < children[1].bound) {
        std::swap(children[0], children[1]);
      }
      for (std::size_t i = 0; i < nchildren; ++i) {
        stack[top++] = children[i];
      }
    }
    solve_waiting();
    return best;
  }

  // -- ClothoidList ---------------------------------------------------------------------------------------------------

  ClothoidList::ClothoidList() noexcept = default;

  ClothoidList::ClothoidList(const ClothoidList &other)
      : ClothoidListBase() {
    if (assign(other) != Status::ok) {
      copy_failed();
    }
  }

  ClothoidList::ClothoidList(ClothoidList &&other) noexcept
      : ClothoidListBase() {
    take_storage(other);
  }

  ClothoidList &ClothoidList::operator=(const ClothoidList &other) {
    if (assign(other) != Status::ok) {  // assign() leaves the list unchanged
      copy_failed();
    }
    return *this;
  }

  ClothoidList &ClothoidList::operator=(ClothoidList &&other) noexcept {
    if (this != &other) {
      release_storage();
      take_storage(other);
    }
    return *this;
  }

  ClothoidList::~ClothoidList() {
    release_storage();
  }

  Status ClothoidList::reserve(std::size_t nseg) noexcept {
    return reserve_storage(nseg);
  }

  Status ClothoidList::build_G2(std::span<const real_type> x,
                                std::span<const real_type> y,
                                real_type theta_init,
                                real_type theta_end,
                                const SplineOptions &options) noexcept {
    return with_workspace(x.size(), [&](std::span<real_type> ws) noexcept {
      return build_G2(x, y, theta_init, theta_end, ws, options);
    });
  }

  Status ClothoidList::build_G2(std::span<const real_type> x,
                                std::span<const real_type> y,
                                const EndCondition &begin,
                                const EndCondition &end,
                                const SplineOptions &options) noexcept {
    return with_workspace(x.size(), [&](std::span<real_type> ws) noexcept {
      return build_G2(x, y, begin, end, ws, options);
    });
  }

  Status ClothoidList::build_G2_cyclic(std::span<const real_type> x,
                                       std::span<const real_type> y,
                                       const SplineOptions &options) noexcept {
    return with_workspace(x.size(), [&](std::span<real_type> ws) noexcept {
      return build_G2_cyclic(x, y, ws, options);
    });
  }

  Status ClothoidList::build_G2_optimal(std::span<const real_type> x,
                                        std::span<const real_type> y,
                                        SplineTarget target,
                                        const SplineOptions &options) noexcept {
    return with_workspace(x.size(), [&](std::span<real_type> ws) noexcept {
      return build_G2_optimal(x, y, target, ws, options);
    });
  }

  Status ClothoidList::reserve_storage(std::size_t nseg) noexcept {
    if (nseg <= capacity()) {
      return Status::ok;
    }
    // geometric growth for push_back, exact size for the builders
    const std::size_t n           = std::max(nseg, 2 * capacity());
    ClothoidCurve *const segments = allocate_segments(n);
    real_type *const abscissae    = new (std::nothrow) real_type[n + 1];
    BoundingBox *const index      = new (std::nothrow) BoundingBox[list_index_size(n)];
    if (segments == nullptr || abscissae == nullptr || index == nullptr) {
      free_storage(segments, abscissae, index);
      return Status::out_of_memory;
    }
    const std::size_t size = num_segments();
    std::copy_n(m_segment_storage, size, segments);
    if (size > 0) {
      std::copy_n(m_abscissa_storage, size + 1, abscissae);
    }
    const BoundingBox *const leaves   = index_leaves();  // the boxes of the segments, in the old storage
    ClothoidCurve *const old_segments = std::exchange(m_segment_storage, segments);
    real_type *const old_abscissae    = std::exchange(m_abscissa_storage, abscissae);
    BoundingBox *const old_index      = std::exchange(m_index_storage, index);
    set_storage(segments, abscissae, index, n);
    rebuild_index(leaves);
    free_storage(old_segments, old_abscissae, old_index);
    return Status::ok;
  }

  // Take the storage and the content of another list, which is left empty and without storage.
  void ClothoidList::take_storage(ClothoidList &other) noexcept {
    m_segment_storage  = std::exchange(other.m_segment_storage, nullptr);
    m_abscissa_storage = std::exchange(other.m_abscissa_storage, nullptr);
    m_index_storage    = std::exchange(other.m_index_storage, nullptr);
    set_storage(m_segment_storage, m_abscissa_storage, m_index_storage, other.capacity());
    set_content(other.num_segments(), other.is_closed());
    other.set_storage(nullptr, nullptr, nullptr, 0);
    other.set_content(0, false);
  }

  // Free the storage; the caller sets a new one.
  void ClothoidList::release_storage() noexcept {
    free_storage(m_segment_storage, m_abscissa_storage, m_index_storage);
    m_segment_storage  = nullptr;
    m_abscissa_storage = nullptr;
    m_index_storage    = nullptr;
  }

  // -- ClothoidList: results in vectors -------------------------------------------------------------------------------

  namespace {

    // Runs a query that writes to a span, with a span large enough for all its results.
    template <typename T, typename Query>
    std::vector<T> all_results(std::size_t guess, Query &&query) {
      std::vector<T> out(guess);
      auto r = query(std::span<T>(out));
      if (r.status == Status::capacity_exceeded) {
        out.resize(r.count);
        r = query(std::span<T>(out));
      }
      out.resize(r.status == Status::ok ? r.count : 0);
      return out;
    }

  }  // namespace

  std::vector<Intersection> ClothoidList::intersect(const ClothoidListBase &other,
                                                    real_type offset,
                                                    real_type other_offset) const {
    return all_results<Intersection>(16, [&](std::span<Intersection> out) {
      return ClothoidListBase::intersect(other, out, offset, other_offset);
    });
  }

  std::vector<Intersection> ClothoidList::intersect_SAE(const ClothoidListBase &other,
                                                        real_type offset,
                                                        real_type other_offset) const {
    return intersect(other, -offset, -other_offset);
  }

  std::vector<Intersection> ClothoidList::intersect(const ClothoidCurve &other,
                                                    real_type offset,
                                                    real_type other_offset) const {
    return all_results<Intersection>(16, [&](std::span<Intersection> out) {
      return ClothoidListBase::intersect(other, out, offset, other_offset);
    });
  }

  std::vector<Intersection> ClothoidList::intersect_SAE(const ClothoidCurve &other,
                                                        real_type offset,
                                                        real_type other_offset) const {
    return intersect(other, -offset, -other_offset);
  }

  std::vector<real_type> ClothoidList::sample(real_type max_angle, real_type max_length, real_type offset) const {
    if (empty()) {
      return {};
    }
    return all_results<real_type>(64, [&](std::span<real_type> out) {
      return ClothoidListBase::sample(max_angle, max_length, out, offset);
    });
  }

  std::vector<real_type> ClothoidList::sample_SAE(real_type max_angle, real_type max_length, real_type offset) const {
    return sample(max_angle, max_length, -offset);
  }

  // -- FixedClothoidList ----------------------------------------------------------------------------------------------

  FixedClothoidList::FixedClothoidList(std::span<ClothoidCurve> segments,
                                       std::span<real_type> abscissae,
                                       std::span<BoundingBox> index) noexcept {
    const std::size_t cap = abscissae.empty() ? 0 : std::min(segments.size(), abscissae.size() - 1);
    CLOTHOIDS_ASSERT(index.empty() || index.size() >= list_index_size(cap));
    set_storage(segments.data(), abscissae.data(), index.size() >= list_index_size(cap) ? index.data() : nullptr, cap);
    rebuild_index();
  }

  Status FixedClothoidList::reserve_storage(std::size_t nseg) noexcept {
    return nseg <= capacity() ? Status::ok : Status::capacity_exceeded;
  }

  // -- Tangent guess --------------------------------------------------------------------------------------------------

  ThreePointAngles three_point_angles(Vec2 p0, Vec2 p1, Vec2 p2) noexcept {
    // Biarc through the three points: two circle arcs meeting at p1 with a common tangent; see E. Bertolazzi, M. Frego,
    // "A note on robust biarc computation", Computer-Aided Design and Applications, 16(5), 2019.
    auto g = [](real_type alpha, real_type out[3]) noexcept {
      const real_type so  = std::sin(alpha);
      const real_type co  = std::cos(alpha);
      const real_type oco = alpha * co;
      out[0]              = so + oco;
      out[1]              = 2 * co - alpha * so;
      out[2]              = -3 * so - oco;
    };
    ThreePointAngles r;
    const real_type dxa = p1.x - p0.x;
    const real_type dya = p1.y - p0.y;
    const real_type dxb = p2.x - p1.x;
    const real_type dyb = p2.y - p1.y;
    const real_type La  = std::hypot(dya, dxa);
    const real_type Lb  = std::hypot(dyb, dxb);
    if (!(La > 0 && Lb > 0)) {
      return r;
    }
    const real_type arg = std::clamp((dxa * dxb + dya * dyb) / (La * Lb), real_type{ -1 }, real_type{ 1 });
    const real_type om  = std::acos(arg);
    real_type at        = (La / (La + Lb)) * om;
    real_type bt        = (Lb / (La + Lb)) * om;
    // Halley iterations on the split Delta of the turn om between the arcs, as in the original: 10 steps from
    // Delta = 0. They can wander off and fail; then the root between the ends -at and bt of the splits where both arcs
    // turn the same way is taken (the equation changes sign there: f = -g(om) / Lb and g(om) / La), by Halley steps
    // safeguarded by bisection.
    auto step = [&](real_type Delta, real_type &f) noexcept {
      real_type ga[3], gb[3];
      g(at + Delta, ga);
      g(bt - Delta, gb);
      f                   = ga[0] / La - gb[0] / Lb;
      const real_type df  = ga[1] / La + gb[1] / Lb;
      const real_type ddf = ga[2] / La - gb[2] / Lb;
      return (df * f) / (df * df - 0.5 * f * ddf);
    };
    real_type Delta = 0;
    for (int iter = 0; iter < 10 && !r.ok; ++iter) {
      real_type f       = 0;
      const real_type h = step(Delta, f);
      Delta -= h;
      r.ok = std::abs(h) < 1e-10 && std::abs(f) < 1e-10;
    }
    const bool rising = std::sin(om) + om * std::cos(om) > 0;  // the sign of g(om)
    real_type lo      = -at;
    real_type hi      = bt;
    if (!r.ok) {
      Delta = 0;
    }
    for (int iter = 0; iter < 100 && !r.ok; ++iter) {
      real_type f    = 0;
      real_type next = Delta - step(Delta, f);
      if ((f < 0) == rising) {
        lo = Delta;
      } else {
        hi = Delta;
      }
      if (!(next >= lo && next <= hi)) {
        next = (lo + hi) / 2;
      }
      const real_type h = Delta - next;
      Delta             = next;
      r.ok              = std::abs(h) < 1e-10 && std::abs(f) < 1e-10;
    }
    if (!r.ok) {
      return r;
    }
    at += Delta;
    bt -= Delta;
    const real_type omega_a = std::atan2(dya, dxa);
    const real_type omega_b = std::atan2(dyb, dxb);
    real_type tha           = omega_a;
    real_type thb           = omega_b;
    if (dxa * dyb < dya * dxb) {
      tha += at;
      thb += bt;
    } else {
      tha -= at;
      thb -= bt;
    }
    r.theta_begin  = tha;
    r.theta_middle = thb;
    // end angle of the circle arc from p1 (angle thb) to p2
    r.theta_end = 2 * omega_b - thb;
    return r;
  }

}  // namespace clothoids
