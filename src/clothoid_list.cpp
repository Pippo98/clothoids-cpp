#include "clothoids/clothoid_list.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

#include "clothoids/angles.hpp"
#include "clothoids/g1.hpp"

namespace clothoids {

  namespace {

    bool coincide(real_type x0,
                  real_type y0,
                  real_type x1,
                  real_type y1) noexcept {
      const real_type scale = 1 + std::max({ std::abs(x0),
                                             std::abs(y0),
                                             std::abs(x1),
                                             std::abs(y1) });
      return std::hypot(x1 - x0, y1 - y0) <= 1e-10 * scale;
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

  }  // namespace

  std::size_t list_workspace_size(std::size_t npts) noexcept {
    return npts + spline_workspace_size(npts);
  }

  ThreePointAngles three_point_angles(Vec2 p0, Vec2 p1, Vec2 p2) noexcept {
    // Biarc through the three points: two circle arcs meeting at p1 with a
    // common tangent; see E. Bertolazzi, M. Frego, "A note on robust biarc
    // computation", Computer-Aided Design and Applications, 16(5), 2019.
    auto g = [](real_type alpha, real_type out[3]) {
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
    const real_type arg = std::clamp((dxa * dxb + dya * dyb) / (La * Lb),
                                     real_type{ -1 },
                                     real_type{ 1 });
    const real_type om  = std::acos(arg);
    real_type at        = (La / (La + Lb)) * om;
    real_type bt        = (Lb / (La + Lb)) * om;
    // Halley iterations
    real_type Delta = 0;
    for (int iter = 0; iter < 10 && !r.ok; ++iter) {
      real_type ga[3], gb[3];
      g(at + Delta, ga);
      g(bt - Delta, gb);
      const real_type f   = ga[0] / La - gb[0] / Lb;
      const real_type df  = ga[1] / La + gb[1] / Lb;
      const real_type ddf = ga[2] / La - gb[2] / Lb;
      const real_type h   = (df * f) / (df * df - 0.5 * f * ddf);
      Delta -= h;
      r.ok = std::abs(h) < 1e-10 && std::abs(f) < 1e-10;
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

  // ---------------------------------------------------------------------------
  // ClothoidListBase: storage
  // ---------------------------------------------------------------------------

  void ClothoidListBase::set_storage(ClothoidCurve *segments,
                                     real_type *abscissae,
                                     std::size_t capacity) noexcept {
    m_segments = segments;
    m_s        = abscissae;
    m_capacity = capacity;
  }

  void ClothoidListBase::set_content(std::size_t num_segments,
                                     bool closed) noexcept {
    CLOTHOIDS_ASSERT(num_segments <= m_capacity);
    m_size   = num_segments;
    m_closed = closed;
  }

  // ---------------------------------------------------------------------------
  // ClothoidListBase: building
  // ---------------------------------------------------------------------------

  void ClothoidListBase::clear() noexcept {
    m_size   = 0;
    m_closed = false;
  }

  Status ClothoidListBase::assign(const ClothoidListBase &other) {
    if (&other == this) {
      return Status::ok;
    }
    if (!reserve_storage(other.m_size)) {
      return Status::capacity_exceeded;
    }
    std::copy_n(other.m_segments, other.m_size, m_segments);
    if (other.m_size > 0) {
      std::copy_n(other.m_s, other.m_size + 1, m_s);
    }
    m_size   = other.m_size;
    m_closed = other.m_closed;
    return Status::ok;
  }

  bool ClothoidListBase::push_back(const ClothoidCurve &c) {
    if (!reserve_storage(m_size + 1)) {
      return false;
    }
    if (m_size == 0) {
      m_s[0] = 0;
    }
    m_segments[m_size] = c;
    m_s[m_size + 1]    = m_s[m_size] + c.length();
    ++m_size;
    return true;
  }

  bool ClothoidListBase::push_back(real_type kappa0,
                                   real_type dkappa,
                                   real_type length) {
    CLOTHOIDS_ASSERT(!empty());
    const ClothoidCurve &e = m_segments[last()];
    const Vec2 p           = e.end_point();
    return push_back(
        ClothoidCurve(p.x, p.y, e.theta_end(), kappa0, dkappa, length));
  }

  bool ClothoidListBase::push_back(const G2Solution<2> &sol) {
    return push_back(sol.segments[0]) && push_back(sol.segments[1]);
  }

  bool ClothoidListBase::push_back(const G2Solution<3> &sol) {
    return push_back(sol.segments[0]) && push_back(sol.segments[1]) &&
           push_back(sol.segments[2]);
  }

  Status ClothoidListBase::push_back_G1(real_type x1,
                                        real_type y1,
                                        real_type theta1) {
    CLOTHOIDS_ASSERT(!empty());
    const ClothoidCurve &e = m_segments[last()];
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

  Status ClothoidListBase::build_G1(std::span<const real_type> x,
                                    std::span<const real_type> y,
                                    std::span<const real_type> theta) {
    const std::size_t n = x.size();
    if (n < 2 || y.size() != n || theta.size() != n) {
      return Status::invalid_input;
    }
    clear();
    if (!reserve_storage(n - 1)) {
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

  Status ClothoidListBase::build_G1(std::span<const real_type> x,
                                    std::span<const real_type> y) {
    const std::size_t n = x.size();
    if (n < 2 || y.size() != n) {
      return Status::invalid_input;
    }
    clear();
    if (!reserve_storage(n - 1)) {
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

  Status ClothoidListBase::build_G2(std::span<const real_type> x,
                                    std::span<const real_type> y,
                                    real_type theta_init,
                                    real_type theta_end,
                                    std::span<real_type> workspace,
                                    const SplineOptions &options) {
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

  Status ClothoidListBase::build_G2(std::span<const real_type> x,
                                    std::span<const real_type> y,
                                    real_type theta_init,
                                    real_type kappa_init,
                                    real_type theta_end,
                                    real_type kappa_end,
                                    std::span<real_type> workspace,
                                    const SplineOptions &options) {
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
      if (!reserve_storage(3)) {
        return Status::capacity_exceeded;
      }
      push_back(s);
      return Status::ok;
    }
    if (!reserve_storage(n + 3)) {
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
    s = solve_G2_3arc(m_segments[last()].state_end(), p_end);
    if (!s.ok()) {
      return fail(s.status);
    }
    push_back(s);
    adjust_angles();
    return Status::ok;
  }

  Status ClothoidListBase::build_G2_cyclic(std::span<const real_type> x,
                                           std::span<const real_type> y,
                                           std::span<real_type> workspace,
                                           const SplineOptions &options) {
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

  Status ClothoidListBase::build_G2_optimal(std::span<const real_type> x,
                                            std::span<const real_type> y,
                                            SplineTarget target,
                                            std::span<real_type> workspace,
                                            const SplineOptions &options) {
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

  // ---------------------------------------------------------------------------
  // ClothoidListBase: queries
  // ---------------------------------------------------------------------------

  std::size_t ClothoidListBase::num_segments() const noexcept {
    return m_size;
  }

  bool ClothoidListBase::empty() const noexcept {
    return m_size == 0;
  }

  std::size_t ClothoidListBase::capacity() const noexcept {
    return m_capacity;
  }

  const ClothoidCurve &ClothoidListBase::segment(std::size_t i) const noexcept {
    CLOTHOIDS_ASSERT(i < m_size);
    return m_segments[i];
  }

  std::span<const ClothoidCurve> ClothoidListBase::segments() const noexcept {
    return { m_segments, m_size };
  }

  std::span<const real_type> ClothoidListBase::abscissae() const noexcept {
    if (m_size == 0) {
      return {};
    }
    return { m_s, m_size + 1 };
  }

  real_type ClothoidListBase::length() const noexcept {
    return m_size == 0 ? 0 : m_s[m_size];
  }

  void ClothoidListBase::make_closed() noexcept {
    m_closed = true;
  }

  void ClothoidListBase::make_open() noexcept {
    m_closed = false;
  }

  bool ClothoidListBase::is_closed() const noexcept {
    return m_closed;
  }

  std::size_t ClothoidListBase::find_segment(real_type s) const noexcept {
    return locate(s).index;
  }

  SegmentLocation ClothoidListBase::locate(real_type s) const noexcept {
    CLOTHOIDS_ASSERT(!empty());
    s                      = wrap(s);
    const real_type *first = m_s + 1;  // interior breakpoints
    const real_type *end   = m_s + m_size;
    const auto idx = static_cast<std::size_t>(std::upper_bound(first, end, s) -
                                              first);
    return { idx, s - m_s[idx] };
  }

  SegmentLocation ClothoidListBase::locate(real_type s,
                                           std::size_t hint) const noexcept {
    CLOTHOIDS_ASSERT(!empty());
    s = wrap(s);
    for (std::size_t i = hint; i < m_size && i <= hint + 1; ++i) {
      const bool after_begin = i == 0 || s >= m_s[i];
      const bool before_end  = i + 1 == m_size || s < m_s[i + 1];
      if (after_begin && before_end) {
        return { i, s - m_s[i] };
      }
    }
    return locate(s);
  }

  // ---------------------------------------------------------------------------
  // ClothoidListBase: evaluation
  // ---------------------------------------------------------------------------

  Vec2 ClothoidListBase::eval(real_type s) const noexcept {
    const SegmentLocation l = locate(s);
    return m_segments[l.index].eval(l.s);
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

  Vec2 ClothoidListBase::eval_ISO(real_type s,
                                  real_type offset) const noexcept {
    const SegmentLocation l = locate(s);
    return m_segments[l.index].eval_ISO(l.s, offset);
  }

  Vec2 ClothoidListBase::eval_ISO_D(real_type s,
                                    real_type offset) const noexcept {
    const SegmentLocation l = locate(s);
    return m_segments[l.index].eval_ISO_D(l.s, offset);
  }

  Vec2 ClothoidListBase::eval_ISO_DD(real_type s,
                                     real_type offset) const noexcept {
    const SegmentLocation l = locate(s);
    return m_segments[l.index].eval_ISO_DD(l.s, offset);
  }

  Vec2 ClothoidListBase::eval_ISO_DDD(real_type s,
                                      real_type offset) const noexcept {
    const SegmentLocation l = locate(s);
    return m_segments[l.index].eval_ISO_DDD(l.s, offset);
  }

  real_type ClothoidListBase::X(real_type s) const noexcept {
    return eval(s).x;
  }

  real_type ClothoidListBase::Y(real_type s) const noexcept {
    return eval(s).y;
  }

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

  CurveState ClothoidListBase::state_begin() const noexcept {
    return segment(0).state_begin();
  }

  CurveState ClothoidListBase::state_end() const noexcept {
    return m_segments[last()].state_end();
  }

  real_type ClothoidListBase::x_begin() const noexcept {
    return segment(0).x_begin();
  }

  real_type ClothoidListBase::y_begin() const noexcept {
    return segment(0).y_begin();
  }

  real_type ClothoidListBase::theta_begin() const noexcept {
    return segment(0).theta_begin();
  }

  real_type ClothoidListBase::kappa_begin() const noexcept {
    return segment(0).kappa_begin();
  }

  real_type ClothoidListBase::x_end() const noexcept {
    return m_segments[last()].x_end();
  }

  real_type ClothoidListBase::y_end() const noexcept {
    return m_segments[last()].y_end();
  }

  real_type ClothoidListBase::theta_end() const noexcept {
    return m_segments[last()].theta_end();
  }

  real_type ClothoidListBase::kappa_end() const noexcept {
    return m_segments[last()].kappa_end();
  }

  // ---------------------------------------------------------------------------
  // ClothoidListBase: transformations
  // ---------------------------------------------------------------------------

  void ClothoidListBase::translate(real_type dx, real_type dy) noexcept {
    for (ClothoidCurve &c : std::span(m_segments, m_size)) {
      c.translate(dx, dy);
    }
  }

  void ClothoidListBase::rotate(real_type angle,
                                real_type cx,
                                real_type cy) noexcept {
    for (ClothoidCurve &c : std::span(m_segments, m_size)) {
      c.rotate(angle, cx, cy);
    }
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
  }

  // ---------------------------------------------------------------------------
  // ClothoidListBase: helpers
  // ---------------------------------------------------------------------------

  real_type ClothoidListBase::wrap(real_type s) const noexcept {
    if (!m_closed) {
      return s;
    }
    const real_type L = m_s[m_size];
    s                 = std::fmod(s, L);
    return s < 0 ? s + L : s;
  }

  std::size_t ClothoidListBase::last() const noexcept {
    CLOTHOIDS_ASSERT(!empty());
    return m_size - 1;
  }

  // Make the angle of each segment the closest one to the final angle of the
  // previous segment.
  void ClothoidListBase::adjust_angles() noexcept {
    for (std::size_t k = 1; k < m_size; ++k) {
      const real_type th     = m_segments[k - 1].theta_end();
      const ClothoidCurve &c = m_segments[k];
      m_segments[k]          = ClothoidCurve(c.x_begin(),
                                             c.y_begin(),
                                             unwrap_angle(c.theta_begin(), th),
                                             c.kappa_begin(),
                                             c.dkappa(),
                                             c.length());
    }
  }

  void ClothoidListBase::update_abscissae() noexcept {
    for (std::size_t k = 0; k < m_size; ++k) {
      m_s[k + 1] = m_s[k] + m_segments[k].length();
    }
  }

  // ---------------------------------------------------------------------------
  // ClothoidList
  // ---------------------------------------------------------------------------

  ClothoidList::ClothoidList() noexcept = default;

  ClothoidList::ClothoidList(const ClothoidList &other)
      : ClothoidListBase() {
    assign(other);
  }

  ClothoidList::ClothoidList(ClothoidList &&other) noexcept
      : ClothoidListBase(),
        m_segment_storage(std::move(other.m_segment_storage)),
        m_abscissa_storage(std::move(other.m_abscissa_storage)) {
    adopt_storage();
    set_content(other.num_segments(), other.is_closed());
    other.adopt_storage();
    other.set_content(0, false);
  }

  ClothoidList &ClothoidList::operator=(const ClothoidList &other) {
    assign(other);
    return *this;
  }

  ClothoidList &ClothoidList::operator=(ClothoidList &&other) noexcept {
    if (this != &other) {
      m_segment_storage  = std::move(other.m_segment_storage);
      m_abscissa_storage = std::move(other.m_abscissa_storage);
      adopt_storage();
      set_content(other.num_segments(), other.is_closed());
      other.m_segment_storage.clear();
      other.m_abscissa_storage.clear();
      other.adopt_storage();
      other.set_content(0, false);
    }
    return *this;
  }

  ClothoidList::~ClothoidList() = default;

  void ClothoidList::reserve(std::size_t nseg) {
    reserve_storage(nseg);
  }

  bool ClothoidList::reserve_storage(std::size_t nseg) {
    if (nseg <= capacity()) {
      return true;
    }
    // geometric growth for push_back, exact size for the builders
    const std::size_t n = std::max(nseg, 2 * capacity());
    m_segment_storage.resize(n);
    m_abscissa_storage.resize(n + 1);
    adopt_storage();
    return true;
  }

  void ClothoidList::adopt_storage() noexcept {
    set_storage(m_segment_storage.data(),
                m_abscissa_storage.data(),
                m_segment_storage.size());
  }

  Status ClothoidList::build_G2(std::span<const real_type> x,
                                std::span<const real_type> y,
                                real_type theta_init,
                                real_type theta_end,
                                const SplineOptions &options) {
    std::vector<real_type> ws(list_workspace_size(x.size()));
    return build_G2(x, y, theta_init, theta_end, ws, options);
  }

  Status ClothoidList::build_G2(std::span<const real_type> x,
                                std::span<const real_type> y,
                                real_type theta_init,
                                real_type kappa_init,
                                real_type theta_end,
                                real_type kappa_end,
                                const SplineOptions &options) {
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

  Status ClothoidList::build_G2_cyclic(std::span<const real_type> x,
                                       std::span<const real_type> y,
                                       const SplineOptions &options) {
    std::vector<real_type> ws(list_workspace_size(x.size()));
    return build_G2_cyclic(x, y, ws, options);
  }

  Status ClothoidList::build_G2_optimal(std::span<const real_type> x,
                                        std::span<const real_type> y,
                                        SplineTarget target,
                                        const SplineOptions &options) {
    std::vector<real_type> ws(list_workspace_size(x.size()));
    return build_G2_optimal(x, y, target, ws, options);
  }

  // ---------------------------------------------------------------------------
  // FixedClothoidList
  // ---------------------------------------------------------------------------

  FixedClothoidList::FixedClothoidList(
      std::span<ClothoidCurve> segments,
      std::span<real_type> abscissae) noexcept {
    const std::size_t cap = abscissae.empty() ? 0
                                              : std::min(segments.size(),
                                                         abscissae.size() - 1);
    set_storage(segments.data(), abscissae.data(), cap);
  }

  bool FixedClothoidList::reserve_storage(std::size_t nseg) noexcept {
    return nseg <= capacity();
  }

}  // namespace clothoids
