// A sequence of clothoids parametrized by the cumulated arc length.
//
// BasicClothoidList<Capacity> stores the segments in a std::vector when
// Capacity is dynamic_capacity (the ClothoidList alias) and in inline arrays
// of fixed size otherwise (StaticClothoidList<N>, no heap at all).
//
// The builders that solve for the spline angles need list_workspace_size(n)
// reals of scratch memory; the dynamic list allocates it when not given.
//
// Evaluation at an abscissa s outside [0, length()] extends the first or the
// last segment, unless the list is closed: then s is wrapped.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <type_traits>
#include <vector>

#include "clothoids/angles.hpp"
#include "clothoids/clothoid_curve.hpp"
#include "clothoids/config.hpp"
#include "clothoids/g1.hpp"
#include "clothoids/g2_hermite.hpp"
#include "clothoids/spline_g2.hpp"
#include "clothoids/static_vector.hpp"
#include "clothoids/types.hpp"

namespace clothoids {

  inline constexpr std::size_t dynamic_capacity = std::dynamic_extent;

  // Reals of scratch memory needed by the list builders for npts points.
  [[nodiscard]] constexpr std::size_t list_workspace_size(
      std::size_t npts) noexcept {
    return npts + spline_workspace_size(npts);
  }

  // Angles at the three points of the biarc through them (used to guess the
  // tangents of a G1 list).
  struct ThreePointAngles {
    bool ok{ false };
    real_type theta_begin{ 0 };
    real_type theta_middle{ 0 };
    real_type theta_end{ 0 };
  };

  [[nodiscard]] ThreePointAngles three_point_angles(Vec2 p0,
                                                    Vec2 p1,
                                                    Vec2 p2) noexcept;

  // Segment index and local abscissa of a list abscissa.
  struct SegmentLocation {
    std::size_t index{ 0 };
    real_type s{ 0 };
  };

  template <std::size_t Capacity = dynamic_capacity>
  class BasicClothoidList {
   public:
    static constexpr bool is_static = Capacity != dynamic_capacity;

    BasicClothoidList() = default;

    // -- building
    // ---------------------------------------------------------------

    void clear() noexcept {
      m_segments.clear();
      m_s.clear();
      m_closed = false;
    }

    void reserve(std::size_t nseg)
      requires(!is_static)
    {
      m_segments.reserve(nseg);
      m_s.reserve(nseg + 1);
    }

    // Append a segment; it is not checked that it starts where the list ends.
    // Returns false if the capacity is exhausted.
    bool push_back(const ClothoidCurve &c) {
      if constexpr (is_static) {
        if (m_segments.size() == Capacity) {
          return false;
        }
      }
      if (m_s.empty()) {
        m_s.push_back(0);
      }
      m_segments.push_back(c);
      m_s.push_back(m_s.back() + c.length());
      return true;
    }

    // Append a segment starting at the end of the list.
    bool push_back(real_type kappa0, real_type dkappa, real_type length) {
      CLOTHOIDS_ASSERT(!empty());
      const ClothoidCurve &e = m_segments.back();
      const Vec2 p           = e.end_point();
      return push_back(
          ClothoidCurve(p.x, p.y, e.theta_end(), kappa0, dkappa, length));
    }

    template <std::size_t N>
    bool push_back(const G2Solution<N> &sol) {
      for (const ClothoidCurve &c : sol.segments) {
        if (!push_back(c)) {
          return false;
        }
      }
      return true;
    }

    // Append the G1 clothoid from the end of the list to (x1, y1, theta1).
    Status push_back_G1(real_type x1, real_type y1, real_type theta1) {
      CLOTHOIDS_ASSERT(!empty());
      const ClothoidCurve &e = m_segments.back();
      const Vec2 p           = e.end_point();
      const G1Result r       = clothoids::build_G1(p.x,
                                                   p.y,
                                                   e.theta_end(),
                                                   x1,
                                                   y1,
                                                   theta1);
      if (!r.ok()) {
        return r.status;
      }
      return push_back(r.curve) ? Status::ok : Status::capacity_exceeded;
    }

    // G1 list through the points with the given angles.
    Status build_G1(std::span<const real_type> x,
                    std::span<const real_type> y,
                    std::span<const real_type> theta) {
      const std::size_t n = x.size();
      if (n < 2 || y.size() != n || theta.size() != n) {
        return Status::invalid_input;
      }
      clear();
      if (!fits(n - 1)) {
        return Status::capacity_exceeded;
      }
      for (std::size_t k = 1; k < n; ++k) {
        const G1Result r = clothoids::build_G1(x[k - 1],
                                               y[k - 1],
                                               theta[k - 1],
                                               x[k],
                                               y[k],
                                               theta[k]);
        if (!r.ok()) {
          clear();
          return r.status;
        }
        push_back(r.curve);
      }
      adjust_angles();
      return Status::ok;
    }

    // G1 list through the points; the angles are those of the biarcs through
    // each triple of consecutive points.
    Status build_G1(std::span<const real_type> x,
                    std::span<const real_type> y) {
      const std::size_t n = x.size();
      if (n < 2 || y.size() != n) {
        return Status::invalid_input;
      }
      clear();
      if (!fits(n - 1)) {
        return Status::capacity_exceeded;
      }
      auto add = [&](std::size_t k, real_type th0, real_type th1) {
        const G1Result r = clothoids::build_G1(x[k],
                                               y[k],
                                               th0,
                                               x[k + 1],
                                               y[k + 1],
                                               th1);
        if (r.ok()) {
          push_back(r.curve);
        }
        return r.status;
      };
      auto point = [&](std::size_t k) {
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
          const ThreePointAngles b = three_point_angles(point(n - 2),
                                                        point(0),
                                                        point(1));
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

    // G2 spline with assigned initial and final angle (target P1).
    Status build_G2(std::span<const real_type> x,
                    std::span<const real_type> y,
                    real_type theta_init,
                    real_type theta_end,
                    std::span<real_type> workspace,
                    const SplineOptions &options = {}) {
      std::span<real_type> theta;
      std::span<real_type> ws;
      if (Status st = split_workspace(x.size(), workspace, theta, ws);
          st != Status::ok) {
        return st;
      }
      const SplineResult
          r = spline_angles_G2(x, y, theta_init, theta_end, theta, ws, options);
      if (!r.ok()) {
        clear();
        return r.status;
      }
      return build_G1(x, y, theta);
    }

    // G2 spline with assigned angle and curvature at both ends: the spline
    // of target P1 whose first and last segments are replaced by the
    // three-arc G2 Hermite solution (n + 3 segments, 3 when n = 2).
    Status build_G2(std::span<const real_type> x,
                    std::span<const real_type> y,
                    real_type theta_init,
                    real_type kappa_init,
                    real_type theta_end,
                    real_type kappa_end,
                    std::span<real_type> workspace,
                    const SplineOptions &options = {}) {
      const std::size_t n = x.size();
      if (n < 2 || y.size() != n) {
        return Status::invalid_input;
      }
      clear();
      const CurveState p_begin{ x[0], y[0], theta_init, kappa_init };
      const CurveState p_end{ x[n - 1], y[n - 1], theta_end, kappa_end };
      if (n == 2) {
        const G2Solution<3> s = solve_G2_3arc(p_begin, p_end);
        if (!s.ok()) {
          return s.status;
        }
        return push_back(s) ? Status::ok : Status::capacity_exceeded;
      }
      if (!fits(n + 3)) {
        return Status::capacity_exceeded;
      }
      std::span<real_type> theta;
      std::span<real_type> ws;
      if (Status st = split_workspace(n, workspace, theta, ws);
          st != Status::ok) {
        return st;
      }
      const SplineResult
          r = spline_angles_G2(x, y, theta_init, theta_end, theta, ws, options);
      if (!r.ok()) {
        return r.status;
      }
      auto fail = [&](Status st) {
        clear();
        return st;
      };
      // first segment
      G1Result c = clothoids::build_G1(x[0],
                                       y[0],
                                       theta[0],
                                       x[1],
                                       y[1],
                                       theta[1]);
      if (!c.ok()) {
        return fail(c.status);
      }
      G2Solution<3> s = solve_G2_3arc(
          p_begin,
          { x[1], y[1], c.curve.theta_end(), c.curve.kappa_end() });
      if (!s.ok()) {
        return fail(s.status);
      }
      push_back(s);
      // interior segments
      for (std::size_t k = 2; k + 1 < n; ++k) {
        c = clothoids::build_G1(x[k - 1],
                                y[k - 1],
                                theta[k - 1],
                                x[k],
                                y[k],
                                theta[k]);
        if (!c.ok()) {
          return fail(c.status);
        }
        push_back(c.curve);
      }
      // last segment
      s = solve_G2_3arc(m_segments.back().state_end(), p_end);
      if (!s.ok()) {
        return fail(s.status);
      }
      push_back(s);
      adjust_angles();
      return Status::ok;
    }

    // Closed G2 spline (target P2); the last point must coincide with the
    // first one. The list is marked as closed.
    Status build_G2_cyclic(std::span<const real_type> x,
                           std::span<const real_type> y,
                           std::span<real_type> workspace,
                           const SplineOptions &options = {}) {
      const std::size_t n = x.size();
      if (n < 3 || y.size() != n || !coincide(x[0], y[0], x[n - 1], y[n - 1])) {
        clear();
        return Status::invalid_input;
      }
      std::span<real_type> theta;
      std::span<real_type> ws;
      if (Status st = split_workspace(n, workspace, theta, ws);
          st != Status::ok) {
        return st;
      }
      const SplineResult r = spline_angles_G2_cyclic(x, y, theta, ws, options);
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

    // G2 spline whose free angles minimize `target` (targets P4 .. P9).
    Status build_G2_optimal(std::span<const real_type> x,
                            std::span<const real_type> y,
                            SplineTarget target,
                            std::span<real_type> workspace,
                            const SplineOptions &options = {}) {
      std::span<real_type> theta;
      std::span<real_type> ws;
      if (Status st = split_workspace(x.size(), workspace, theta, ws);
          st != Status::ok) {
        return st;
      }
      const SplineResult r = spline_angles_G2_optimal(x,
                                                      y,
                                                      target,
                                                      theta,
                                                      ws,
                                                      options);
      if (!r.ok()) {
        clear();
        return r.status;
      }
      return build_G1(x, y, theta);
    }

    // Overloads of the dynamic list that allocate the workspace.
    Status build_G2(std::span<const real_type> x,
                    std::span<const real_type> y,
                    real_type theta_init,
                    real_type theta_end,
                    const SplineOptions &options = {})
      requires(!is_static)
    {
      std::vector<real_type> ws(list_workspace_size(x.size()));
      return build_G2(x, y, theta_init, theta_end, ws, options);
    }

    Status build_G2(std::span<const real_type> x,
                    std::span<const real_type> y,
                    real_type theta_init,
                    real_type kappa_init,
                    real_type theta_end,
                    real_type kappa_end,
                    const SplineOptions &options = {})
      requires(!is_static)
    {
      std::vector<real_type> ws(list_workspace_size(x.size()));
      return build_G2(x,
                      y,
                      theta_init,
                      kappa_init,
                      theta_end,
                      kappa_end,
                      ws,
                      options);
    }

    Status build_G2_cyclic(std::span<const real_type> x,
                           std::span<const real_type> y,
                           const SplineOptions &options = {})
      requires(!is_static)
    {
      std::vector<real_type> ws(list_workspace_size(x.size()));
      return build_G2_cyclic(x, y, ws, options);
    }

    Status build_G2_optimal(std::span<const real_type> x,
                            std::span<const real_type> y,
                            SplineTarget target,
                            const SplineOptions &options = {})
      requires(!is_static)
    {
      std::vector<real_type> ws(list_workspace_size(x.size()));
      return build_G2_optimal(x, y, target, ws, options);
    }

    // -- queries
    // ----------------------------------------------------------------

    [[nodiscard]] std::size_t num_segments() const noexcept {
      return m_segments.size();
    }
    [[nodiscard]] bool empty() const noexcept {
      return m_segments.empty();
    }
    [[nodiscard]] static constexpr std::size_t capacity() noexcept {
      return Capacity;
    }
    [[nodiscard]] const ClothoidCurve &segment(std::size_t i) const noexcept {
      CLOTHOIDS_ASSERT(i < m_segments.size());
      return m_segments[i];
    }
    [[nodiscard]] std::span<const ClothoidCurve> segments() const noexcept {
      return { m_segments.data(), m_segments.size() };
    }
    // Abscissa of the start of each segment followed by the total length
    // (num_segments() + 1 values, empty for an empty list).
    [[nodiscard]] std::span<const real_type> abscissae() const noexcept {
      return { m_s.data(), m_s.size() };
    }
    [[nodiscard]] real_type length() const noexcept {
      return m_s.empty() ? 0 : m_s.back();
    }

    void make_closed() noexcept {
      m_closed = true;
    }
    void make_open() noexcept {
      m_closed = false;
    }
    [[nodiscard]] bool is_closed() const noexcept {
      return m_closed;
    }

    // Index of the segment containing s (binary search).
    [[nodiscard]] std::size_t find_segment(real_type s) const noexcept {
      return locate(s).index;
    }

    // Segment index and local abscissa of s (binary search).
    [[nodiscard]] SegmentLocation locate(real_type s) const noexcept {
      CLOTHOIDS_ASSERT(!empty());
      s                     = wrap(s);
      const auto first      = m_s.begin() + 1;
      const auto last       = m_s.end() - 1;
      const std::size_t idx = static_cast<std::size_t>(
          std::upper_bound(first, last, s) - first);
      return { idx, s - m_s[idx] };
    }

    // As locate(s), checking first segment `hint` and the next one: O(1)
    // when the list is sampled in order.
    [[nodiscard]] SegmentLocation locate(real_type s,
                                         std::size_t hint) const noexcept {
      CLOTHOIDS_ASSERT(!empty());
      s                   = wrap(s);
      const std::size_t n = m_segments.size();
      for (std::size_t i = hint; i < n && i <= hint + 1; ++i) {
        const bool after_begin = i == 0 || s >= m_s[i];
        const bool before_end  = i + 1 == n || s < m_s[i + 1];
        if (after_begin && before_end) {
          return { i, s - m_s[i] };
        }
      }
      return locate(s);
    }

    // -- evaluation
    // -------------------------------------------------------------

    [[nodiscard]] Vec2 eval(real_type s) const noexcept {
      const SegmentLocation l = locate(s);
      return m_segments[l.index].eval(l.s);
    }
    [[nodiscard]] Vec2 eval_D(real_type s) const noexcept {
      const SegmentLocation l = locate(s);
      return m_segments[l.index].eval_D(l.s);
    }
    [[nodiscard]] Vec2 eval_DD(real_type s) const noexcept {
      const SegmentLocation l = locate(s);
      return m_segments[l.index].eval_DD(l.s);
    }
    [[nodiscard]] Vec2 eval_DDD(real_type s) const noexcept {
      const SegmentLocation l = locate(s);
      return m_segments[l.index].eval_DDD(l.s);
    }
    [[nodiscard]] Vec2 eval_ISO(real_type s, real_type offset) const noexcept {
      const SegmentLocation l = locate(s);
      return m_segments[l.index].eval_ISO(l.s, offset);
    }
    [[nodiscard]] Vec2 eval_ISO_D(real_type s,
                                  real_type offset) const noexcept {
      const SegmentLocation l = locate(s);
      return m_segments[l.index].eval_ISO_D(l.s, offset);
    }
    [[nodiscard]] Vec2 eval_ISO_DD(real_type s,
                                   real_type offset) const noexcept {
      const SegmentLocation l = locate(s);
      return m_segments[l.index].eval_ISO_DD(l.s, offset);
    }
    [[nodiscard]] Vec2 eval_ISO_DDD(real_type s,
                                    real_type offset) const noexcept {
      const SegmentLocation l = locate(s);
      return m_segments[l.index].eval_ISO_DDD(l.s, offset);
    }
    [[nodiscard]] real_type X(real_type s) const noexcept {
      return eval(s).x;
    }
    [[nodiscard]] real_type Y(real_type s) const noexcept {
      return eval(s).y;
    }
    [[nodiscard]] real_type theta(real_type s) const noexcept {
      const SegmentLocation l = locate(s);
      return m_segments[l.index].theta(l.s);
    }
    [[nodiscard]] real_type kappa(real_type s) const noexcept {
      const SegmentLocation l = locate(s);
      return m_segments[l.index].kappa(l.s);
    }
    [[nodiscard]] real_type kappa_D(real_type s) const noexcept {
      return m_segments[locate(s).index].dkappa();
    }
    [[nodiscard]] Vec2 tangent(real_type s) const noexcept {
      return eval_D(s);
    }
    [[nodiscard]] Vec2 normal(real_type s) const noexcept {
      const SegmentLocation l = locate(s);
      return m_segments[l.index].normal(l.s);
    }
    [[nodiscard]] CurveState state(real_type s) const noexcept {
      const SegmentLocation l = locate(s);
      return m_segments[l.index].state(l.s);
    }

    [[nodiscard]] CurveState state_begin() const noexcept {
      return segment(0).state_begin();
    }
    [[nodiscard]] CurveState state_end() const noexcept {
      return m_segments[last()].state_end();
    }
    [[nodiscard]] real_type x_begin() const noexcept {
      return segment(0).x_begin();
    }
    [[nodiscard]] real_type y_begin() const noexcept {
      return segment(0).y_begin();
    }
    [[nodiscard]] real_type theta_begin() const noexcept {
      return segment(0).theta_begin();
    }
    [[nodiscard]] real_type kappa_begin() const noexcept {
      return segment(0).kappa_begin();
    }
    [[nodiscard]] real_type x_end() const noexcept {
      return m_segments[last()].x_end();
    }
    [[nodiscard]] real_type y_end() const noexcept {
      return m_segments[last()].y_end();
    }
    [[nodiscard]] real_type theta_end() const noexcept {
      return m_segments[last()].theta_end();
    }
    [[nodiscard]] real_type kappa_end() const noexcept {
      return m_segments[last()].kappa_end();
    }

    // -- transformations ------------------------------------------------------

    void translate(real_type dx, real_type dy) noexcept {
      for (ClothoidCurve &c : m_segments) {
        c.translate(dx, dy);
      }
    }
    void rotate(real_type angle, real_type cx, real_type cy) noexcept {
      for (ClothoidCurve &c : m_segments) {
        c.rotate(angle, cx, cy);
      }
    }
    // Scale by factor > 0 around the initial point.
    void scale(real_type factor) noexcept {
      if (empty()) {
        return;
      }
      Vec2 p = m_segments[0].begin_point();
      for (ClothoidCurve &c : m_segments) {
        c.scale(factor);
        c.change_origin(p.x, p.y);
        p = c.end_point();
      }
      update_abscissae();
    }
    // Traverse the list in the opposite direction (theta(s) stays
    // continuous).
    void reverse() noexcept {
      if (empty()) {
        return;
      }
      std::reverse(m_segments.begin(), m_segments.end());
      m_segments[0].reverse();
      Vec2 p = m_segments[0].end_point();
      for (std::size_t k = 1; k < m_segments.size(); ++k) {
        ClothoidCurve &c = m_segments[k];
        c.reverse();
        c.change_origin(p.x, p.y);
        p = c.end_point();
      }
      adjust_angles();
      update_abscissae();
    }

   private:
    using segment_container = std::conditional_t<
        is_static,
        StaticVector<ClothoidCurve, Capacity>,
        std::vector<ClothoidCurve>>;
    using abscissa_container = std::conditional_t<
        is_static,
        StaticVector<real_type, (is_static ? Capacity + 1 : 1)>,
        std::vector<real_type>>;

    [[nodiscard]] static bool fits(std::size_t nseg) noexcept {
      return !is_static || nseg <= Capacity;
    }

    [[nodiscard]] static bool coincide(real_type x0,
                                       real_type y0,
                                       real_type x1,
                                       real_type y1) noexcept {
      const real_type scale = 1 + std::max({ std::abs(x0),
                                             std::abs(y0),
                                             std::abs(x1),
                                             std::abs(y1) });
      return std::hypot(x1 - x0, y1 - y0) <= 1e-10 * scale;
    }

    static Status split_workspace(std::size_t npts,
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

    [[nodiscard]] std::size_t last() const noexcept {
      CLOTHOIDS_ASSERT(!empty());
      return m_segments.size() - 1;
    }

    [[nodiscard]] real_type wrap(real_type s) const noexcept {
      if (!m_closed) {
        return s;
      }
      const real_type L = m_s.back();
      s                 = std::fmod(s, L);
      return s < 0 ? s + L : s;
    }

    // Make the angle of each segment the closest one to the final angle of
    // the previous segment.
    void adjust_angles() noexcept {
      for (std::size_t k = 1; k < m_segments.size(); ++k) {
        const real_type th     = m_segments[k - 1].theta_end();
        const ClothoidCurve &c = m_segments[k];
        m_segments[k] = ClothoidCurve(c.x_begin(),
                                      c.y_begin(),
                                      unwrap_angle(c.theta_begin(), th),
                                      c.kappa_begin(),
                                      c.dkappa(),
                                      c.length());
      }
    }

    void update_abscissae() noexcept {
      for (std::size_t k = 0; k < m_segments.size(); ++k) {
        m_s[k + 1] = m_s[k] + m_segments[k].length();
      }
    }

    segment_container m_segments;
    abscissa_container m_s;  // m_s[i] = abscissa of the start of segment i
    bool m_closed{ false };
  };

  using ClothoidList = BasicClothoidList<>;

  template <std::size_t N>
  using StaticClothoidList = BasicClothoidList<N>;

}  // namespace clothoids
