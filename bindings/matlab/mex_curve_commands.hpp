// Commands shared by the MEX files of the curves, ClothoidCurve and ClothoidList: the methods of CurveBase.m.
//
// The abscissae s and the offsets are arrays of the same size, or one of them is a scalar; the results have the size
// of the larger one. A positive offset is on the left of the curve (ISO convention), except for the closest point and
// intersection commands, which take the convention 'ISO' or 'SAE' (positive offset on the right) as an option.
#pragma once

#include <algorithm>
#include <cmath>
#include <span>
#include <type_traits>
#include <utility>
#include <vector>

#include "clothoids/clothoids.hpp"
#include "mex_utils.hpp"

namespace {

  using clothoids::BoundingBox;
  using clothoids::ClosestPoint;
  using clothoids::ClothoidCurve;
  using clothoids::ClothoidList;
  using clothoids::CurveState;
  using clothoids::Intersection;
  using clothoids::IntersectionResult;
  using clothoids::Status;
  using clothoids::Vec2;

  // -- Helpers --------------------------------------------------------------------------------------------------------

  // Evaluation and the initial and final state need at least one segment.
  template <typename T>
  const T &nonempty(const T &curve) {
    if constexpr (std::is_same_v<T, ClothoidList>) {
      require(!curve.empty(), "the list is empty");
    }
    return curve;
  }

  // The clothoid of the six arguments x0, y0, theta0, kappa0, dkappa, L from prhs[i].
  inline ClothoidCurve get_curve(const mxArray *prhs[], int i) {
    const double x0     = get_scalar(prhs[i], "x0");
    const double y0     = get_scalar(prhs[i + 1], "y0");
    const double theta0 = get_scalar(prhs[i + 2], "theta0");
    const double kappa0 = get_scalar(prhs[i + 3], "kappa0");
    const double dkappa = get_scalar(prhs[i + 4], "dkappa");
    const double length = get_scalar(prhs[i + 5], "L");
    require(length >= 0, "the length L must be >= 0");
    return { { x0, y0, theta0, kappa0 }, dkappa, length };
  }

  // The abscissae of prhs[i] and the optional offsets of prhs[i + 1].
  class Abscissae {
   public:
    Abscissae(int nrhs, const mxArray *prhs[], int i)
        : m_shape(prhs[i]),
          m_s(get_array(prhs[i], "s")) {
      if (nrhs > i + 1) {
        m_offset = get_array(prhs[i + 1], "offset");
        if (m_offset.size() != 1 && m_s.size() == 1) {
          m_shape = prhs[i + 1];
        } else if (m_offset.size() != 1 && m_offset.size() != m_s.size()) {
          raise("argument", "s and offset must have the same number of elements, or one of them must be a scalar");
        }
      }
    }

    // Number of points.
    [[nodiscard]] std::size_t size() const {
      return mxGetNumberOfElements(m_shape);
    }

    [[nodiscard]] bool has_offset() const {
      return !m_offset.empty();
    }

    [[nodiscard]] double s(std::size_t k) const {
      return m_s.size() == 1 ? m_s[0] : m_s[k];
    }

    [[nodiscard]] double offset(std::size_t k) const {
      return m_offset.size() == 1 ? m_offset[0] : m_offset[k];
    }

    // An output with the size of the larger input.
    mxArray *new_output(double *&data) const {
      return new_matrix_like(m_shape, data);
    }

    [[nodiscard]] const mxArray *shape() const {
      return m_shape;
    }

   private:
    const mxArray *m_shape;
    std::span<const double> m_s;
    std::span<const double> m_offset;
  };

  // Outputs of nrows values per point, for the points of an input array (shape): a nrows x n matrix for a single
  // output, else one array per value with the size of the input.
  class PointOutputs {
   public:
    PointOutputs(int nlhs, mxArray *plhs[], const mxArray *shape, int nrows)
        : m_stride(nlhs <= 1 ? nrows : 1) {
      if (nlhs <= 1) {
        plhs[0] = new_matrix(static_cast<std::size_t>(nrows), mxGetNumberOfElements(shape), m_data[0]);
        for (int r = 1; r < nrows && m_data[0] != nullptr; ++r) {
          m_data[r] = m_data[0] + r;
        }
      } else {
        for (int r = 0; r < nlhs; ++r) {
          plhs[r] = new_matrix_like(shape, m_data[r]);
        }
        for (int r = nlhs; r < nrows; ++r) {
          m_data[r] = nullptr;  // not requested
        }
      }
    }

    PointOutputs(int nlhs, mxArray *plhs[], const Abscissae &s, int nrows)
        : PointOutputs(nlhs, plhs, s.shape(), nrows) {}

    void set(int row, std::size_t k, double v) {
      if (m_data[row] != nullptr) {
        m_data[row][k * static_cast<std::size_t>(m_stride)] = v;
      }
    }

   private:
    double *m_data[8]{};
    int m_stride;
  };

  // Query points qx, qy of prhs[i], prhs[i + 1], followed by the optional arguments offset and convention ('ISO' or
  // 'SAE') at prhs[options], prhs[options + 1].
  class QueryPoints {
   public:
    QueryPoints(int nrhs, const mxArray *prhs[], int i, int options)
        : m_shape(prhs[i]),
          m_qx(get_array(prhs[i], "qx")),
          m_qy(get_array(prhs[i + 1], "qy")) {
      if (m_qx.size() != m_qy.size()) {
        raise("argument", "qx and qy must have the same number of elements");
      }
      if (nrhs > options) {
        m_offset = get_scalar(prhs[options], "offset");
      }
      if (nrhs > options + 1) {
        const ShortString convention = get_string(prhs[options + 1], "convention");
        m_sae                        = convention.view() == "SAE";
        if (!m_sae && convention.view() != "ISO") {
          raise("argument", "the convention must be 'ISO' or 'SAE'");
        }
      }
    }

    [[nodiscard]] std::size_t size() const {
      return m_qx.size();
    }

    [[nodiscard]] const mxArray *shape() const {
      return m_shape;
    }

    // Closest point of the k-th query point, closest(qx, qy, offset) with the ISO convention.
    template <typename F>
    [[nodiscard]] ClosestPoint closest(std::size_t k, F &&closest_ISO) const {
      ClosestPoint r = closest_ISO(m_qx[k], m_qy[k], m_sae ? -m_offset : m_offset);
      if (m_sae) {
        r.t = -r.t;
      }
      check(r.status);
      return r;
    }

   private:
    const mxArray *m_shape;
    std::span<const double> m_qx;
    std::span<const double> m_qy;
    double m_offset{ 0 };
    bool m_sae{ false };
  };

  // The optional offset of prhs[i] and convention ('ISO' or 'SAE') of prhs[i + 1], as an ISO offset.
  inline double get_offset_ISO(int nrhs, const mxArray *prhs[], int i) {
    double offset = nrhs > i ? get_scalar(prhs[i], "offset") : 0;
    if (nrhs > i + 1) {
      const ShortString convention = get_string(prhs[i + 1], "convention");
      if (convention.view() == "SAE") {
        offset = -offset;
      } else if (convention.view() != "ISO") {
        raise("argument", "the convention must be 'ISO' or 'SAE'");
      }
    }
    return offset;
  }

  // Outputs x, y, s, t, iflag, dst (and the 1-based segment for a list) of the closest points; iflag is 1 when the
  // projection is orthogonal, -1 otherwise.
  template <typename F>
  void set_closest_points(int nlhs, mxArray *plhs[], const QueryPoints &q, bool with_segment, F &&closest_ISO) {
    PointOutputs out(nlhs, plhs, q.shape(), with_segment ? 7 : 6);
    for (std::size_t k = 0; k < q.size(); ++k) {
      const ClosestPoint r = q.closest(k, closest_ISO);
      out.set(0, k, r.point.x);
      out.set(1, k, r.point.y);
      out.set(2, k, r.s);
      out.set(3, k, r.t);
      out.set(4, k, r.orthogonal ? 1 : -1);
      out.set(5, k, r.distance);
      if (with_segment) {
        out.set(6, k, static_cast<double>(r.segment + 1));
      }
    }
  }

  // -- Lifetime -------------------------------------------------------------------------------------------------------

  template <typename T>
  void do_delete(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 2, 2);
    objects<T>().remove(prhs[1]);
  }

  template <typename T>
  void do_copy(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 1, 2, 2);
    const T &curve = object<T>(nrhs, prhs);
    if constexpr (std::is_same_v<T, ClothoidList>) {
      Status st = Status::ok;
      {
        ClothoidList copy;
        st = copy.assign(curve);
        if (st == Status::ok) {
          plhs[0] = objects<T>().add(std::move(copy));
        }
      }
      check(st);
    } else {
      plhs[0] = objects<T>().add(T(curve));
    }
  }

  // -- Values ---------------------------------------------------------------------------------------------------------

  // A value without arguments, e.g. length(); needs_segments is false for the values defined on an empty list.
  template <typename T, auto F, bool needs_segments = true>
  void do_value(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 1, 2, 2);
    const T &curve = object<T>(nrhs, prhs);
    plhs[0]        = new_scalar(static_cast<double>(needs_segments ? (nonempty(curve).*F)() : (curve.*F)()));
  }

  // A function of the abscissa, e.g. theta(s).
  template <typename T, auto F>
  void do_function_of_s(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 1, 3, 3);
    const T &curve = nonempty(object<T>(nrhs, prhs));
    const Abscissae s(nrhs, prhs, 2);
    double *v = nullptr;
    plhs[0]   = s.new_output(v);
    for (std::size_t k = 0; k < s.size(); ++k) {
      v[k] = (curve.*F)(s.s(k));
    }
  }

  // The point (order 0) or its derivative of order 1 to 3, on the curve or on its offset curve.
  template <int order, typename T>
  Vec2 eval_order(const T &curve, double s) noexcept {
    if constexpr (order == 0) {
      return curve.eval(s);
    } else if constexpr (order == 1) {
      return curve.eval_D(s);
    } else if constexpr (order == 2) {
      return curve.eval_DD(s);
    } else {
      return curve.eval_DDD(s);
    }
  }

  template <int order, typename T>
  Vec2 eval_order(const T &curve, double s, double offset) noexcept {
    if constexpr (order == 0) {
      return curve.eval(s, offset);
    } else if constexpr (order == 1) {
      return curve.eval_D(s, offset);
    } else if constexpr (order == 2) {
      return curve.eval_DD(s, offset);
    } else {
      return curve.eval_DDD(s, offset);
    }
  }

  // A point or a derivative, on the curve or on its offset curve.
  template <typename T, int order>
  void do_eval(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 2, 3, 4);
    const T &curve = nonempty(object<T>(nrhs, prhs));
    const Abscissae s(nrhs, prhs, 2);
    PointOutputs out(nlhs, plhs, s, 2);
    for (std::size_t k = 0; k < s.size(); ++k) {
      const Vec2 p = s.has_offset() ? eval_order<order>(curve, s.s(k), s.offset(k)) : eval_order<order>(curve, s.s(k));
      out.set(0, k, p.x);
      out.set(1, k, p.y);
    }
  }

  // Point, angle and curvature; with an offset, those of the offset curve (see ClothoidCurve::state()).
  template <typename T>
  void do_evaluate(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 4, 3, 4);
    const T &curve = nonempty(object<T>(nrhs, prhs));
    const Abscissae s(nrhs, prhs, 2);
    PointOutputs out(nlhs, plhs, s, 4);
    for (std::size_t k = 0; k < s.size(); ++k) {
      const CurveState p = s.has_offset() ? curve.state(s.s(k), s.offset(k)) : curve.state(s.s(k));
      out.set(0, k, p.x);
      out.set(1, k, p.y);
      out.set(2, k, p.theta);
      out.set(3, k, p.kappa);
    }
  }

  // -- Closest point --------------------------------------------------------------------------------------------------

  template <typename T>
  void do_closest_point(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    constexpr bool is_list = std::is_same_v<T, ClothoidList>;
    check_call(nlhs, nrhs, is_list ? 7 : 6, 4, 6);
    const T &curve = nonempty(object<T>(nrhs, prhs));
    const QueryPoints q(nrhs, prhs, 2, 4);
    set_closest_points(nlhs, plhs, q, is_list, [&](double qx, double qy, double offset) {
      return curve.closest_point(qx, qy, offset);
    });
  }

  template <typename T>
  void do_distance(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 1, 4, 6);
    const T &curve = nonempty(object<T>(nrhs, prhs));
    const QueryPoints q(nrhs, prhs, 2, 4);
    double *dst = nullptr;
    plhs[0]     = new_matrix_like(q.shape(), dst);
    for (std::size_t k = 0; k < q.size(); ++k) {
      dst[k] = q.closest(k, [&](double qx, double qy, double offset) {
                  return curve.closest_point(qx, qy, offset);
                }).distance;
    }
  }

  // L = obj.length([offset [, convention]]): the length of the curve or of its offset curve.
  template <typename T>
  void do_length(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 1, 2, 4);
    const T &curve = object<T>(nrhs, prhs);
    plhs[0]        = new_scalar(nrhs > 2 ? curve.length(get_offset_ISO(nrhs, prhs, 2)) : curve.length());
  }

  template <typename T>
  void do_bounding_box(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 4, 2, 4);
    const T &curve        = nonempty(object<T>(nrhs, prhs));
    const BoundingBox b   = curve.bounding_box(get_offset_ISO(nrhs, prhs, 2));
    const double values[] = { b.x_min, b.y_min, b.x_max, b.y_max };
    set_values(nlhs, plhs, values);
  }

  // s = obj.sample(max_angle, max_length [, offset [, convention]]): a row of abscissae.
  template <typename T>
  void do_sample(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 1, 4, 6);
    const T &curve          = nonempty(object<T>(nrhs, prhs));
    const double max_angle  = get_scalar(prhs[2], "max_angle");
    const double max_length = get_scalar(prhs[3], "max_length");
    require(max_angle > 0 && max_length > 0, "max_angle and max_length must be > 0");
    const double offset             = get_offset_ISO(nrhs, prhs, 4);
    const clothoids::SampleResult r = curve.sample(max_angle, max_length, {}, offset);
    double *s                       = nullptr;
    plhs[0]                         = new_matrix(1, r.count, s);
    check(curve.sample(max_angle, max_length, std::span<double>(s, r.count), offset).status);
  }

  // -- Transformations ------------------------------------------------------------------------------------------------

  template <typename T>
  void do_translate(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 4, 4);
    T &curve        = object<T>(nrhs, prhs);
    const double dx = get_scalar(prhs[2], "dx");
    const double dy = get_scalar(prhs[3], "dy");
    curve.translate(dx, dy);
  }

  template <typename T>
  void do_rotate(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 5, 5);
    T &curve           = object<T>(nrhs, prhs);
    const double angle = get_scalar(prhs[2], "angle");
    const double cx    = get_scalar(prhs[3], "cx");
    const double cy    = get_scalar(prhs[4], "cy");
    curve.rotate(angle, cx, cy);
  }

  template <typename T>
  void do_scale(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 3, 3);
    T &curve            = object<T>(nrhs, prhs);
    const double factor = get_scalar(prhs[2], "factor");
    require(factor > 0, "the scale factor must be > 0");
    curve.scale(factor);
  }

  template <typename T>
  void do_reverse(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 2, 2);
    object<T>(nrhs, prhs).reverse();
  }

  // -- Intersections --------------------------------------------------------------------------------------------------
  // The other curve comes as the matrix of its segments, one row [x0 y0 theta0 kappa0 dkappa L] each, and its closure
  // flag: the C++ object of another class lives in its own MEX file. Then come the optional offsets and convention.

  struct OtherCurve {
    std::span<const double> rows;  // the matrix, column major
    std::size_t nseg{ 0 };
    bool closed{ false };
    double offset{ 0 };
    double other_offset{ 0 };
  };

  inline OtherCurve get_other(int nrhs, const mxArray *prhs[]) {
    OtherCurve o;
    o.rows = get_array(prhs[2], "segments");
    o.nseg = mxGetM(prhs[2]);
    if (mxGetN(prhs[2]) != 6 || o.nseg == 0) {
      raise("argument", "the other curve must be given as a nonempty n x 6 matrix of segments");
    }
    for (std::size_t i = 0; i < o.nseg; ++i) {
      require(o.rows[5 * o.nseg + i] >= 0, "the lengths of the segments must be >= 0");
    }
    o.closed = get_scalar(prhs[3], "closed") != 0;
    if (nrhs > 4) {
      o.offset = get_scalar(prhs[4], "offset");
    }
    if (nrhs > 5) {
      o.other_offset = get_scalar(prhs[5], "other_offset");
    }
    if (nrhs > 6) {
      const ShortString convention = get_string(prhs[6], "convention");
      if (convention.view() == "SAE") {
        o.offset       = -o.offset;
        o.other_offset = -o.other_offset;
      } else if (convention.view() != "ISO") {
        raise("argument", "the convention must be 'ISO' or 'SAE'");
      }
    }
    return o;
  }

  // The intersections (ISO offsets) of a curve with the other one; nothing here raises an error, so that the vectors
  // and the list are released.
  template <typename T>
  std::vector<Intersection> intersections(const T &curve, const OtherCurve &o, bool stop_at_first) {
    ClothoidList other;
    for (std::size_t i = 0; i < o.nseg; ++i) {
      static_cast<void>(other.push_back(
          ClothoidCurve({ o.rows[i], o.rows[o.nseg + i], o.rows[2 * o.nseg + i], o.rows[3 * o.nseg + i] },
                        o.rows[4 * o.nseg + i],
                        o.rows[5 * o.nseg + i])));  // out of memory: a shorter list, no error raised here
    }
    if (o.closed) {
      other.make_closed();
    }
    if (stop_at_first) {
      bool hit = false;
      if constexpr (std::is_same_v<T, ClothoidList>) {
        hit = curve.collision(other, o.offset, o.other_offset);
      } else {
        hit = other.collision(curve, o.other_offset, o.offset);
      }
      return std::vector<Intersection>(hit ? 1 : 0);
    }
    // a second call with the room it asks for
    auto solve = [&](std::span<Intersection> out) {
      if constexpr (std::is_same_v<T, ClothoidList>) {
        return curve.intersect(other, out, o.offset, o.other_offset);
      } else if (o.nseg == 1) {
        return curve.intersect(other.segment(0), out, o.offset, o.other_offset);
      } else {
        return other.intersect(curve, out, o.other_offset, o.offset);
      }
    };
    std::vector<Intersection> x(16);
    IntersectionResult r = solve(x);
    if (r.status == Status::capacity_exceeded) {
      x.resize(r.count);
      r = solve(x);
    }
    x.resize(std::min(x.size(), r.count));
    if constexpr (!std::is_same_v<T, ClothoidList>) {
      if (o.nseg > 1) {
        // the abscissae on the arc first
        for (Intersection &e : x) {
          std::swap(e.s1, e.s2);
          std::swap(e.s1_end, e.s2_end);
          if (e.s1_end < e.s1) {
            std::swap(e.s1, e.s1_end);
            std::swap(e.s2, e.s2_end);
          }
        }
        std::sort(x.begin(), x.end(), [](const Intersection &a, const Intersection &b) {
          return a.s1 < b.s1 || (a.s1 == b.s1 && a.s2 < b.s2);
        });
      }
    }
    return x;
  }

  // [s1, s2, overlap, s1_end, s2_end] = obj.intersect(segments, closed [, offset, other_offset [, convention]]), as
  // columns; overlap is logical.
  template <typename T>
  void do_intersect(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 5, 4, 7);
    const T &curve                    = nonempty(object<T>(nrhs, prhs));
    const OtherCurve o                = get_other(nrhs, prhs);
    const std::vector<Intersection> x = intersections(curve, o, false);
    const std::size_t n               = x.size();
    const int outputs                 = std::max(nlhs, 1);
    double *col[5]{};
    for (int k = 0; k < outputs; ++k) {
      plhs[k] = k == 2 ? mxCreateLogicalMatrix(n, 1) : new_matrix(n, 1, col[k]);
    }
    for (std::size_t i = 0; i < n; ++i) {
      const double v[5] = { x[i].s1, x[i].s2, 0, x[i].s1_end, x[i].s2_end };
      for (int k = 0; k < outputs; ++k) {
        if (k == 2) {
          mxGetLogicals(plhs[2])[i] = x[i].overlap;
        } else {
          col[k][i] = v[k];
        }
      }
    }
  }

  // ok = obj.collision(segments, closed [, offset, other_offset [, convention]])
  template <typename T>
  void do_collision(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 1, 4, 7);
    const T &curve     = nonempty(object<T>(nrhs, prhs));
    const OtherCurve o = get_other(nrhs, prhs);
    const bool hit     = !intersections(curve, o, true).empty();
    plhs[0]            = mxCreateLogicalScalar(hit);
  }

  // -- Table ----------------------------------------------------------------------------------------------------------

  template <typename T>
  constexpr Command curve_commands[] = {
    { "delete", do_delete<T>, "obj.delete()" },
    { "copy", do_copy<T>, "B = A.copy()" },
    { "length", do_length<T>, "L = obj.length([offset [, 'ISO' or 'SAE']])" },
    { "x_begin", do_value<T, &T::x_begin>, "x = obj.x_begin()" },
    { "y_begin", do_value<T, &T::y_begin>, "y = obj.y_begin()" },
    { "theta_begin", do_value<T, &T::theta_begin>, "theta = obj.theta_begin()" },
    { "kappa_begin", do_value<T, &T::kappa_begin>, "kappa = obj.kappa_begin()" },
    { "x_end", do_value<T, &T::x_end>, "x = obj.x_end()" },
    { "y_end", do_value<T, &T::y_end>, "y = obj.y_end()" },
    { "theta_end", do_value<T, &T::theta_end>, "theta = obj.theta_end()" },
    { "kappa_end", do_value<T, &T::kappa_end>, "kappa = obj.kappa_end()" },
    { "eval", do_eval<T, 0>, "[x, y] = obj.eval(s [, offset])" },
    { "eval_D", do_eval<T, 1>, "[dx, dy] = obj.eval_D(s [, offset])" },
    { "eval_DD", do_eval<T, 2>, "[ddx, ddy] = obj.eval_DD(s [, offset])" },
    { "eval_DDD", do_eval<T, 3>, "[dddx, dddy] = obj.eval_DDD(s [, offset])" },
    { "evaluate", do_evaluate<T>, "[x, y, theta, kappa] = obj.evaluate(s [, offset])" },
    { "theta", do_function_of_s<T, &T::theta>, "theta = obj.theta(s)" },
    { "theta_D", do_function_of_s<T, &T::kappa>, "dtheta = obj.theta_D(s)" },
    { "theta_DD", do_function_of_s<T, &T::kappa_D>, "ddtheta = obj.theta_DD(s)" },
    { "kappa", do_function_of_s<T, &T::kappa>, "kappa = obj.kappa(s)" },
    { "kappa_D", do_function_of_s<T, &T::kappa_D>, "dkappa = obj.kappa_D(s)" },
    { "closest_point",
      do_closest_point<T>,
      std::is_same_v<T, ClothoidList>
          ? "[x, y, s, t, iflag, dst, segment] = obj.closest_point(qx, qy [, offset [, 'ISO' or 'SAE']])"
          : "[x, y, s, t, iflag, dst] = obj.closest_point(qx, qy [, offset [, 'ISO' or 'SAE']])" },
    { "distance", do_distance<T>, "dst = obj.distance(qx, qy [, offset [, 'ISO' or 'SAE']])" },
    { "bounding_box",
      do_bounding_box<T>,
      "[x_min, y_min, x_max, y_max] = obj.bounding_box([offset [, 'ISO' or 'SAE']])" },
    { "sample", do_sample<T>, "s = obj.sample(max_angle, max_length [, offset [, 'ISO' or 'SAE']])" },
    { "intersect",
      do_intersect<T>,
      "[s1, s2, overlap, s1_end, s2_end] = obj.intersect(other [, offset, other_offset [, 'ISO' or 'SAE']])" },
    { "collision", do_collision<T>, "ok = obj.collision(other [, offset, other_offset [, 'ISO' or 'SAE']])" },
    { "translate", do_translate<T>, "obj.translate(dx, dy)" },
    { "rotate", do_rotate<T>, "obj.rotate(angle, cx, cy)" },
    { "scale", do_scale<T>, "obj.scale(factor)" },
    { "reverse", do_reverse<T>, "obj.reverse()" },
  };

}  // namespace
