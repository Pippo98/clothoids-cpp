// C interface: a thin layer over the C++ library.

#include "clothoids_c.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <new>
#include <span>

#include "clothoids/clothoids.hpp"
#include "clothoids/io.hpp"

namespace {

  using namespace clothoids;

  int code(Status s) noexcept {
    return static_cast<int>(s);
  }

  std::size_t size(int n) noexcept {
    return n > 0 ? static_cast<std::size_t>(n) : 0;
  }

  void write(const ClothoidCurve &c, double *out) noexcept {
    out[0] = c.x_begin();
    out[1] = c.y_begin();
    out[2] = c.theta_begin();
    out[3] = c.kappa_begin();
    out[4] = c.dkappa();
    out[5] = c.length();
  }

  ClothoidCurve read(const double *in) noexcept {
    return { { in[0], in[1], in[2], in[3] }, in[4], in[5] };
  }

  CurveState state(const double *in) noexcept {
    return { in[0], in[1], in[2], in[3] };
  }

  // The list of nseg clothoids; Status::invalid_input when nseg < 1.
  Status read(int nseg, const double clothoids[], int closed, ClothoidList &L) noexcept {
    if (nseg < 1) {
      return Status::invalid_input;
    }
    if (const Status st = L.reserve(size(nseg)); st != Status::ok) {
      return st;
    }
    for (std::size_t i = 0; i < size(nseg); ++i) {
      static_cast<void>(L.push_back(read(clothoids + 6 * i)));  // cannot fail: the storage is reserved
    }
    if (closed != 0) {
      L.make_closed();
    }
    return Status::ok;
  }

  // Writes the closest points of the query points, given by closest_ISO(qx, qy, offset) with the ISO convention, as 7
  // doubles each.
  template <class F>
  int write_closest(int nq,
                    const double qx[],
                    const double qy[],
                    double offset,
                    int convention,
                    double out[],
                    F &&closest_ISO) noexcept {
    if (nq < 0 || (convention != CLOTHOIDS_ISO && convention != CLOTHOIDS_SAE)) {
      return CLOTHOIDS_INVALID_INPUT;
    }
    const bool sae = convention == CLOTHOIDS_SAE;
    Status status  = Status::ok;
    for (std::size_t k = 0; k < size(nq); ++k) {
      const ClosestPoint r = closest_ISO(qx[k], qy[k], sae ? -offset : offset);
      double *o            = out + 7 * k;
      o[0]                 = r.point.x;
      o[1]                 = r.point.y;
      o[2]                 = r.s;
      o[3]                 = sae ? -r.t : r.t;
      o[4]                 = r.distance;
      o[5]                 = static_cast<double>(r.segment);
      o[6]                 = r.orthogonal ? 1 : 0;
      if (r.status != Status::ok) {
        status = r.status;
      }
    }
    return code(status);
  }

  template <std::size_t N>
  int write(const G2Solution<N> &sol, double *out) noexcept {
    if (sol.ok()) {
      for (std::size_t i = 0; i < N; ++i) {
        write(sol.segments[i], out + 6 * i);
      }
    }
    return code(sol.status);
  }

  int write(const ArcResult &r, double *out) noexcept {
    if (r.ok()) {
      write(r.curve, out);
    }
    return code(r.status);
  }

  int write(const BiarcResult &r, double *out) noexcept {
    if (r.ok()) {
      write(r.segments[0], out);
      write(r.segments[1], out + 6);
    }
    return code(r.status);
  }

  int write(const ClothoidList &L, Status st, int capacity, double *out, int *nseg) noexcept {
    nseg[0] = 0;
    if (st != Status::ok) {
      return code(st);
    }
    if (L.num_segments() > size(capacity)) {
      return code(Status::capacity_exceeded);
    }
    for (std::size_t i = 0; i < L.num_segments(); ++i) {
      write(L.segment(i), out + 6 * i);
    }
    nseg[0] = static_cast<int>(L.num_segments());
    return code(Status::ok);
  }

  bool valid_convention(int convention) noexcept {
    return convention == CLOTHOIDS_ISO || convention == CLOTHOIDS_SAE;
  }

  // The intersections given by intersect(span, offset1, offset2) with the ISO convention, as 9 doubles each.
  template <class F>
  int write_intersections(double offset1,
                          double offset2,
                          int convention,
                          int capacity,
                          double out[],
                          int count[1],
                          F &&intersect) noexcept {
    count[0] = 0;
    if (capacity < 0 || !valid_convention(convention)) {
      return code(Status::invalid_input);
    }
    const std::unique_ptr<Intersection[]> buffer(new (std::nothrow) Intersection[size(capacity) + 1]);
    if (!buffer) {
      return code(Status::out_of_memory);
    }
    const double sign          = convention == CLOTHOIDS_SAE ? -1 : 1;
    const IntersectionResult r = intersect(std::span<Intersection>(buffer.get(), size(capacity)),
                                           sign * offset1,
                                           sign * offset2);
    count[0]                   = static_cast<int>(r.count);
    if (r.ok()) {
      for (std::size_t i = 0; i < r.count; ++i) {
        const Intersection &x = buffer[i];
        double *o             = out + 9 * i;
        o[0]                  = x.s1;
        o[1]                  = x.s2;
        o[2]                  = x.point.x;
        o[3]                  = x.point.y;
        o[4]                  = static_cast<double>(x.segment1);
        o[5]                  = static_cast<double>(x.segment2);
        o[6]                  = x.overlap ? 1 : 0;
        o[7]                  = x.s1_end;
        o[8]                  = x.s2_end;
      }
    }
    return code(r.status);
  }

  // The functions of io.hpp on a file. The streams can throw (std::bad_alloc), which must not reach a C caller.
  std::filesystem::path file_path(const char *path) {
    return { reinterpret_cast<const char8_t *>(path) };
  }

  template <class Write>
  int write_file(const char *path, int nseg, const double clothoids[], Write &&write_list) noexcept {
    if (path == nullptr) {
      return code(Status::invalid_input);
    }
    ClothoidList L;
    if (const Status st = read(nseg, clothoids, 0, L); st != Status::ok) {
      return code(st);
    }
    try {
      std::ofstream out(file_path(path), std::ios::binary);
      if (!out) {
        return code(Status::io_error);
      }
      const Status st = write_list(out, L);
      out.close();
      return code(st != Status::ok ? st : (out ? Status::ok : Status::io_error));
    } catch (...) {
      return code(Status::io_error);
    }
  }

  template <class Read>
  int read_file(const char *path,
                int capacity,
                double clothoids[],
                int nseg[1],
                int line[1],
                Read &&read_list) noexcept {
    nseg[0] = 0;
    line[0] = 0;
    if (path == nullptr || capacity < 0) {
      return code(Status::invalid_input);
    }
    ClothoidList L;
    LoadResult r;
    try {
      std::ifstream in(file_path(path), std::ios::binary);
      if (!in) {
        return code(Status::io_error);
      }
      r = read_list(in, L);
    } catch (...) {
      return code(Status::io_error);
    }
    line[0] = static_cast<int>(r.line);
    if (!r.ok()) {
      return code(r.status);
    }
    if (L.num_segments() > size(capacity)) {
      nseg[0] = static_cast<int>(L.num_segments());
      return code(Status::capacity_exceeded);
    }
    for (std::size_t i = 0; i < L.num_segments(); ++i) {
      write(L.segment(i), clothoids + 6 * i);
    }
    nseg[0] = static_cast<int>(L.num_segments());
    return code(Status::ok);
  }

  template <class Solve>
  int spline(int npts, double *theta, Solve &&solve) noexcept {
    if (npts < 2) {
      return code(Status::invalid_input);
    }
    const std::size_t n = spline_workspace_size(size(npts));
    const std::unique_ptr<double[]> ws(new (std::nothrow) double[n]());
    if (!ws) {
      return code(Status::out_of_memory);
    }
    return code(solve(std::span<double>(theta, size(npts)), std::span<double>(ws.get(), n)).status);
  }

  // Run a spline adjoint with the segment gradients unpacked from 4 (npts - 1) values and a workspace allocated here.
  template <class Adjoint>
  int spline_adjoint(int npts, const double *gradient, Adjoint &&adjoint) noexcept {
    if (npts < 2) {
      return code(Status::invalid_input);
    }
    const std::size_t n  = size(npts);
    const std::size_t nw = spline_workspace_size(n);
    const std::unique_ptr<double[]> ws(new (std::nothrow) double[nw]());
    const std::unique_ptr<SegmentGradient[]> g(new (std::nothrow) SegmentGradient[n - 1]);
    if (!ws || !g) {
      return code(Status::out_of_memory);
    }
    for (std::size_t j = 0; j + 1 < n; ++j) {
      g[j] = SegmentGradient{ gradient[4 * j], gradient[4 * j + 1], gradient[4 * j + 2], gradient[4 * j + 3] };
    }
    return code(adjoint(n, std::span<const SegmentGradient>(g.get(), n - 1), std::span<double>(ws.get(), nw)));
  }

  SplineTarget target(int t) noexcept {
    return static_cast<SplineTarget>(t);
  }

  bool valid_target(int t) noexcept {
    return t >= CLOTHOIDS_MIN_END_DKAPPA && t <= CLOTHOIDS_MIN_JERK2;
  }

}  // namespace

extern "C" {

const char *clothoids_version(void) noexcept {
  return clothoids::version().data();  // a string literal: null terminated
}

const char *clothoids_status_name(int status) noexcept {
  if (status < CLOTHOIDS_OK || status > CLOTHOIDS_IO_ERROR) {
    return "unknown";
  }
  return to_string(static_cast<Status>(status)).data();
}

int clothoids_fresnel_cs(double x, double cs[2]) noexcept {
  const FresnelCS f = fresnel_cs(x);
  cs[0]             = f.C;
  cs[1]             = f.S;
  return CLOTHOIDS_OK;
}

int clothoids_generalized_fresnel(int nk, double a, double b, double c, double C[], double S[]) noexcept {
  auto out = [&](const auto &m) noexcept {
    for (std::size_t k = 0; k < m.C.size(); ++k) {
      C[k] = m.C[k];
      S[k] = m.S[k];
    }
    return CLOTHOIDS_OK;
  };
  switch (nk) {
    case 1:
      return out(generalized_fresnel_moments<1>(a, b, c));
    case 2:
      return out(generalized_fresnel_moments<2>(a, b, c));
    case 3:
      return out(generalized_fresnel_moments<3>(a, b, c));
    case 4:
      return out(generalized_fresnel_moments<4>(a, b, c));
    case 5:
      return out(generalized_fresnel_moments<5>(a, b, c));
    default:
      return CLOTHOIDS_INVALID_INPUT;
  }
}

int clothoids_build_G1(const double p0[3], const double p1[3], double clothoid[6]) noexcept {
  const double x0 = p0[0], y0 = p0[1], theta0 = p0[2];
  const double x1 = p1[0], y1 = p1[1], theta1 = p1[2];
  const G1Result r = build_G1({ x0, y0, theta0 }, { x1, y1, theta1 });
  if (r.ok()) {
    write(r.curve, clothoid);
  }
  return code(r.status);
}

int clothoids_build_G1_D(const double p0[3],
                         const double p1[3],
                         double clothoid[6],
                         double derivatives[8],
                         double point_derivatives[16]) noexcept {
  const double x0 = p0[0], y0 = p0[1], theta0 = p0[2];
  const double x1 = p1[0], y1 = p1[1], theta1 = p1[2];
  const G1ResultD r = build_G1_D({ x0, y0, theta0 }, { x1, y1, theta1 });
  if (r.ok()) {
    write(r.curve, clothoid);
    const G1Derivatives &d       = r.derivatives;
    const G1PointDerivatives &pd = r.point_derivatives;
    std::size_t i                = 0;
    for (const AngleSensitivity &q : { d.length, d.kappa0, d.dkappa, d.kappa1 }) {
      derivatives[i++] = q.d_theta0;
      derivatives[i++] = q.d_theta1;
    }
    i = 0;
    for (const PointSensitivity &q : { pd.length, pd.kappa0, pd.dkappa, pd.kappa1 }) {
      point_derivatives[i++] = q.d_x0;
      point_derivatives[i++] = q.d_y0;
      point_derivatives[i++] = q.d_x1;
      point_derivatives[i++] = q.d_y1;
    }
  }
  return code(r.status);
}

int clothoids_build_G1_DD(const double p0[3],
                          const double p1[3],
                          double clothoid[6],
                          double derivatives[8],
                          double second_derivatives[12]) noexcept {
  const double x0 = p0[0], y0 = p0[1], theta0 = p0[2];
  const double x1 = p1[0], y1 = p1[1], theta1 = p1[2];
  const G1ResultDD r = build_G1_DD({ x0, y0, theta0 }, { x1, y1, theta1 });
  if (r.ok()) {
    write(r.curve, clothoid);
    const G1Derivatives &d        = r.derivatives;
    const G1SecondDerivatives &dd = r.second_derivatives;
    std::size_t i                 = 0;
    for (const AngleSensitivity &q : { d.length, d.kappa0, d.dkappa, d.kappa1 }) {
      derivatives[i++] = q.d_theta0;
      derivatives[i++] = q.d_theta1;
    }
    i = 0;
    for (const AngleSensitivity2 &q : { dd.length, dd.kappa0, dd.dkappa, dd.kappa1 }) {
      second_derivatives[i++] = q.d_theta0_theta0;
      second_derivatives[i++] = q.d_theta0_theta1;
      second_derivatives[i++] = q.d_theta1_theta1;
    }
  }
  return code(r.status);
}

int clothoids_build_G2_3clothoids(const double p0[4], const double p1[4], double clothoids[18]) noexcept {
  return write(build_G2_3clothoids(state(p0), state(p1)), clothoids);
}

int clothoids_build_G2_2clothoids(const double p0[4], const double p1[4], double clothoids[12]) noexcept {
  return write(build_G2_2clothoids(state(p0), state(p1)), clothoids);
}

int clothoids_build_G2_CLC(const double p0[4], const double p1[4], double clothoids[18]) noexcept {
  return write(build_G2_CLC(state(p0), state(p1)), clothoids);
}

int clothoids_build_segment(const double p0[2], const double p1[2], double clothoid[6]) noexcept {
  const double x0 = p0[0], y0 = p0[1];
  const double x1 = p1[0], y1 = p1[1];
  return write(build_segment({ x0, y0 }, { x1, y1 }), clothoid);
}

int clothoids_build_arc_G1(const double p0[3], const double p1[2], double clothoid[6]) noexcept {
  const double x0 = p0[0], y0 = p0[1], theta0 = p0[2];
  const double x1 = p1[0], y1 = p1[1];
  return write(build_arc_G1({ x0, y0, theta0 }, { x1, y1 }), clothoid);
}

int clothoids_build_arc_3P(const double p0[2], const double p1[2], const double p2[2], double clothoid[6]) noexcept {
  const double x0 = p0[0], y0 = p0[1];
  const double x1 = p1[0], y1 = p1[1];
  const double x2 = p2[0], y2 = p2[1];
  return write(build_arc_3P({ x0, y0 }, { x1, y1 }, { x2, y2 }), clothoid);
}

int clothoids_build_biarc(const double p0[3], const double p1[3], double clothoids[12]) noexcept {
  const double x0 = p0[0], y0 = p0[1], theta0 = p0[2];
  const double x1 = p1[0], y1 = p1[1], theta1 = p1[2];
  return write(build_biarc({ x0, y0, theta0 }, { x1, y1, theta1 }), clothoids);
}

int clothoids_build_biarc_3P(const double p0[2],
                             const double p1[2],
                             const double p2[2],
                             double clothoids[12]) noexcept {
  const double x0 = p0[0], y0 = p0[1];
  const double x1 = p1[0], y1 = p1[1];
  const double x2 = p2[0], y2 = p2[1];
  return write(build_biarc_3P({ x0, y0 }, { x1, y1 }, { x2, y2 }), clothoids);
}

int clothoids_list_build_biarc_G1(int npts,
                                  const double x[],
                                  const double y[],
                                  const double theta[],
                                  int capacity,
                                  double clothoids[],
                                  int nseg[1]) noexcept {
  ClothoidList L;
  const Status st = L.build_biarc_G1({ x, size(npts) }, { y, size(npts) }, { theta, size(npts) });
  return write(L, st, capacity, clothoids, nseg);
}

int clothoids_list_build_biarc_G1_guess(int npts,
                                        const double x[],
                                        const double y[],
                                        int capacity,
                                        double clothoids[],
                                        int nseg[1]) noexcept {
  ClothoidList L;
  const Status st = L.build_biarc_G1({ x, size(npts) }, { y, size(npts) });
  return write(L, st, capacity, clothoids, nseg);
}

int clothoids_list_build_polyline(int npts,
                                  const double x[],
                                  const double y[],
                                  int capacity,
                                  double clothoids[],
                                  int nseg[1]) noexcept {
  ClothoidList L;
  const Status st = L.build_polyline({ x, size(npts) }, { y, size(npts) });
  return write(L, st, capacity, clothoids, nseg);
}

int clothoids_list_build_polyline_approx(int nseg,
                                         const double clothoids[],
                                         double tolerance,
                                         int capacity,
                                         double polyline[],
                                         int nseg_polyline[1]) noexcept {
  nseg_polyline[0] = 0;
  ClothoidList L;
  if (const Status st = read(nseg, clothoids, 0, L); st != Status::ok) {
    return code(st);
  }
  ClothoidList P;
  const Status st = P.build_polyline(L, tolerance);
  return write(P, st, capacity, polyline, nseg_polyline);
}

int clothoids_build_dubins(const double start[3],
                           const double goal[3],
                           double k_max,
                           double clothoids[18],
                           int type[1],
                           double gradient[2]) noexcept {
  const double x0 = start[0], y0 = start[1], theta0 = start[2];
  const double x1 = goal[0], y1 = goal[1], theta1 = goal[2];
  const DubinsResult r = build_dubins({ x0, y0, theta0 }, { x1, y1, theta1 }, k_max);
  if (r.ok()) {
    for (std::size_t i = 0; i < 3; ++i) {
      write(r.segments[i], clothoids + 6 * i);
    }
    type[0]     = static_cast<int>(r.type);
    gradient[0] = r.derivatives.length.d_theta0;
    gradient[1] = r.derivatives.length.d_theta1;
  }
  return code(r.status);
}

int clothoids_build_dubins_3p(const double start[3],
                              const double middle[2],
                              const double goal[3],
                              double k_max,
                              int method,
                              double tolerance,
                              double clothoids[36],
                              int types[2],
                              int evaluations[1]) noexcept {
  const double xi = start[0], yi = start[1], thetai = start[2];
  const double xm = middle[0], ym = middle[1];
  const double xf = goal[0], yf = goal[1], thetaf = goal[2];
  if (method < 0 || method > static_cast<int>(Dubins3pMethod::ellipse)) {
    return code(Status::invalid_input);
  }
  Dubins3pOptions options;
  options.method = static_cast<Dubins3pMethod>(method);
  if (tolerance != 0) {
    options.tolerance = tolerance;
  }
  const Dubins3pResult r = build_dubins_3p({ xi, yi, thetai }, { xm, ym }, { xf, yf, thetaf }, k_max, options);
  if (r.ok() || r.status == Status::not_converged) {
    for (std::size_t p = 0; p < 2; ++p) {
      for (std::size_t i = 0; i < 3; ++i) {
        write(r.paths[p].segments[i], clothoids + 18 * p + 6 * i);
      }
      types[p] = static_cast<int>(r.paths[p].type);
    }
    evaluations[0] = r.evaluations;
  }
  return code(r.status);
}

int clothoids_list_build_dubins_route(int npts,
                                      const double x[],
                                      const double y[],
                                      double theta_init,
                                      double theta_end,
                                      double k_max,
                                      int method,
                                      int capacity,
                                      double clothoids[],
                                      int nseg[1]) noexcept {
  nseg[0] = 0;
  if (method < 0 || method > static_cast<int>(Dubins3pMethod::ellipse)) {
    return code(Status::invalid_input);
  }
  Dubins3pOptions options;
  options.method = static_cast<Dubins3pMethod>(method);
  ClothoidList L;
  const Status st = L.build_dubins_route({ x, size(npts) }, { y, size(npts) }, theta_init, theta_end, k_max, options);
  return write(L, st, capacity, clothoids, nseg);
}

int clothoids_build_reeds_shepp(const double start[3],
                                const double goal[3],
                                double k_max,
                                int method,
                                double clothoids[30],
                                int reverse[5],
                                int count[1]) noexcept {
  const double x0 = start[0], y0 = start[1], theta0 = start[2];
  const double x1 = goal[0], y1 = goal[1], theta1 = goal[2];
  count[0] = 0;
  if (method != 0 && method != 1) {
    return code(Status::invalid_input);
  }
  const ReedsSheppResult r = build_reeds_shepp({ x0, y0, theta0 },
                                               { x1, y1, theta1 },
                                               k_max,
                                               static_cast<ReedsSheppMethod>(method));
  if (r.ok()) {
    for (std::size_t i = 0; i < r.count; ++i) {
      write(r.segments[i], clothoids + 6 * i);
      reverse[i] = r.reverse[i] ? 1 : 0;
    }
    count[0] = static_cast<int>(r.count);
  }
  return code(r.status);
}

int clothoids_reeds_shepp_length(const double start[3],
                                 int n,
                                 const double x1[],
                                 const double y1[],
                                 const double theta1[],
                                 double k_max,
                                 int method,
                                 double lengths[]) noexcept {
  const double x0 = start[0], y0 = start[1], theta0 = start[2];
  if (n < 0 || (method != 0 && method != 1)) {
    return code(Status::invalid_input);
  }
  bool ok = true;
  for (std::size_t i = 0; i < size(n); ++i) {
    lengths[i] = reeds_shepp_length({ x0, y0, theta0 },
                                    { x1[i], y1[i], theta1[i] },
                                    k_max,
                                    static_cast<ReedsSheppMethod>(method));
    ok         = ok && !std::isnan(lengths[i]);
  }
  return code(ok ? Status::ok : Status::invalid_input);
}

int clothoids_build_reeds_shepp_to_point(const double start[3],
                                         const double point[2],
                                         double k_max,
                                         double clothoids[18],
                                         int reverse[3],
                                         int count[1]) noexcept {
  const double x0 = start[0], y0 = start[1], theta0 = start[2];
  const double x1 = point[0], y1 = point[1];
  count[0]                 = 0;
  const ReedsSheppResult r = build_reeds_shepp_to_point({ x0, y0, theta0 }, { x1, y1 }, k_max);
  if (r.ok()) {
    for (std::size_t i = 0; i < r.count; ++i) {
      write(r.segments[i], clothoids + 6 * i);
      reverse[i] = r.reverse[i] ? 1 : 0;
    }
    count[0] = static_cast<int>(r.count);
  }
  return code(r.status);
}

int clothoids_reeds_shepp_length_to_point(const double start[3],
                                          int n,
                                          const double x1[],
                                          const double y1[],
                                          double k_max,
                                          double lengths[]) noexcept {
  const double x0 = start[0], y0 = start[1], theta0 = start[2];
  if (n < 0) {
    return code(Status::invalid_input);
  }
  bool ok = true;
  for (std::size_t i = 0; i < size(n); ++i) {
    lengths[i] = reeds_shepp_length_to_point({ x0, y0, theta0 }, { x1[i], y1[i] }, k_max);
    ok         = ok && !std::isnan(lengths[i]);
  }
  return code(ok ? Status::ok : Status::invalid_input);
}

int clothoids_reeds_shepp_pose(int count,
                               const double clothoids[],
                               const int reverse[],
                               double s,
                               double pose[3],
                               int backward[1]) noexcept {
  if (count < 1 || count > 5) {
    return code(Status::invalid_input);
  }
  ReedsSheppResult r;
  r.status = Status::ok;
  r.count  = static_cast<std::size_t>(count);
  for (std::size_t i = 0; i < r.count; ++i) {
    r.segments[i] = read(clothoids + 6 * i);
    r.reverse[i]  = reverse[i] != 0;
  }
  const Pose p = r.pose(s);
  pose[0]      = p.x;
  pose[1]      = p.y;
  pose[2]      = p.theta;
  backward[0]  = r.backward(s) ? 1 : 0;
  return code(Status::ok);
}

int clothoids_spline_angles(int npts,
                            const double x[],
                            const double y[],
                            double theta_init,
                            double theta_end,
                            double theta[]) noexcept {
  return spline(npts, theta, [&](std::span<double> th, std::span<double> ws) noexcept {
    return spline_angles_G2({ x, size(npts) }, { y, size(npts) }, theta_init, theta_end, th, ws);
  });
}

int clothoids_spline_angles_cyclic(int npts, const double x[], const double y[], double theta[]) noexcept {
  return spline(npts, theta, [&](std::span<double> th, std::span<double> ws) noexcept {
    return spline_angles_G2_cyclic({ x, size(npts) }, { y, size(npts) }, th, ws);
  });
}

int clothoids_spline_angles_warm(int npts,
                                 const double x[],
                                 const double y[],
                                 double theta_init,
                                 double theta_end,
                                 double theta[]) noexcept {
  SplineOptions opt;
  opt.warm_start = true;
  return spline(npts, theta, [&](std::span<double> th, std::span<double> ws) noexcept {
    return spline_angles_G2({ x, size(npts) }, { y, size(npts) }, theta_init, theta_end, th, ws, opt);
  });
}

int clothoids_spline_angles_cyclic_warm(int npts, const double x[], const double y[], double theta[]) noexcept {
  SplineOptions opt;
  opt.warm_start = true;
  return spline(npts, theta, [&](std::span<double> th, std::span<double> ws) noexcept {
    return spline_angles_G2_cyclic({ x, size(npts) }, { y, size(npts) }, th, ws, opt);
  });
}

int clothoids_spline_angles_optimal(int npts, const double x[], const double y[], int t, double theta[]) noexcept {
  if (!valid_target(t)) {
    return CLOTHOIDS_INVALID_INPUT;
  }
  return spline(npts, theta, [&](std::span<double> th, std::span<double> ws) noexcept {
    return spline_angles_G2_optimal({ x, size(npts) }, { y, size(npts) }, target(t), th, ws);
  });
}

int clothoids_spline_adjoint(int npts,
                             const double x[],
                             const double y[],
                             const double theta[],
                             const double gradient[],
                             double d_x[],
                             double d_y[],
                             double d_theta_ends[2]) noexcept {
  return spline_adjoint(npts, gradient, [&](std::size_t n, auto g, auto ws) noexcept {
    const SplineAdjointResult r = spline_adjoint_G2({ x, n }, { y, n }, { theta, n }, g, { d_x, n }, { d_y, n }, ws);
    if (r.ok()) {
      d_theta_ends[0] = r.d_theta_init;
      d_theta_ends[1] = r.d_theta_end;
    }
    return r.status;
  });
}

int clothoids_spline_adjoint_cyclic(int npts,
                                    const double x[],
                                    const double y[],
                                    const double theta[],
                                    const double gradient[],
                                    double d_x[],
                                    double d_y[]) noexcept {
  return spline_adjoint(npts, gradient, [&](std::size_t n, auto g, auto ws) noexcept {
    return spline_adjoint_G2_cyclic({ x, n }, { y, n }, { theta, n }, g, { d_x, n }, { d_y, n }, ws).status;
  });
}

int clothoids_list_build_G1(int npts,
                            const double x[],
                            const double y[],
                            const double theta[],
                            int capacity,
                            double clothoids[],
                            int nseg[1]) noexcept {
  ClothoidList L;
  const Status st = L.build_G1({ x, size(npts) }, { y, size(npts) }, { theta, size(npts) });
  return write(L, st, capacity, clothoids, nseg);
}

int clothoids_list_build_G1_guess(int npts,
                                  const double x[],
                                  const double y[],
                                  int capacity,
                                  double clothoids[],
                                  int nseg[1]) noexcept {
  ClothoidList L;
  const Status st = L.build_G1({ x, size(npts) }, { y, size(npts) });
  return write(L, st, capacity, clothoids, nseg);
}

int clothoids_list_build_G2(int npts,
                            const double x[],
                            const double y[],
                            double theta_init,
                            double theta_end,
                            int capacity,
                            double clothoids[],
                            int nseg[1]) noexcept {
  ClothoidList L;
  const Status st = L.build_G2({ x, size(npts) }, { y, size(npts) }, theta_init, theta_end);
  return write(L, st, capacity, clothoids, nseg);
}

int clothoids_list_build_G2_kappa(int npts,
                                  const double x[],
                                  const double y[],
                                  const double begin[2],
                                  const double end[2],
                                  int capacity,
                                  double clothoids[],
                                  int nseg[1]) noexcept {
  const double theta_init = begin[0], kappa_init = begin[1];
  const double theta_end = end[0], kappa_end = end[1];
  ClothoidList L;
  const Status st = L.build_G2({ x, size(npts) },
                               { y, size(npts) },
                               { theta_init, kappa_init },
                               { theta_end, kappa_end });
  return write(L, st, capacity, clothoids, nseg);
}

int clothoids_list_build_G2_cyclic(int npts,
                                   const double x[],
                                   const double y[],
                                   int capacity,
                                   double clothoids[],
                                   int nseg[1]) noexcept {
  ClothoidList L;
  const Status st = L.build_G2_cyclic({ x, size(npts) }, { y, size(npts) });
  return write(L, st, capacity, clothoids, nseg);
}

int clothoids_list_build_G2_optimal(int npts,
                                    const double x[],
                                    const double y[],
                                    int t,
                                    int capacity,
                                    double clothoids[],
                                    int nseg[1]) noexcept {
  if (!valid_target(t)) {
    nseg[0] = 0;
    return CLOTHOIDS_INVALID_INPUT;
  }
  ClothoidList L;
  const Status st = L.build_G2_optimal({ x, size(npts) }, { y, size(npts) }, target(t));
  return write(L, st, capacity, clothoids, nseg);
}

int clothoids_list_eval(int nseg,
                        const double clothoids[],
                        int closed,
                        int ns,
                        const double s[],
                        double offset,
                        double x[],
                        double y[],
                        double theta[],
                        double kappa[]) noexcept {
  if (ns < 0) {
    return CLOTHOIDS_INVALID_INPUT;
  }
  ClothoidList L;
  if (const Status st = read(nseg, clothoids, closed, L); st != Status::ok) {
    return code(st);
  }
  std::size_t hint = 0;
  for (std::size_t i = 0; i < size(ns); ++i) {
    const SegmentLocation l = L.locate(s[i], hint);
    hint                    = l.index;
    const ClothoidCurve &c  = L.segment(l.index);
    const Vec2 p            = c.eval(l.s, offset);
    x[i]                    = p.x;
    y[i]                    = p.y;
    theta[i]                = c.theta(l.s);
    kappa[i]                = c.kappa(l.s);
  }
  return CLOTHOIDS_OK;
}

int clothoids_list_build_from_curvature(const double start[3],
                                        int npts,
                                        const double s[],
                                        const double kappa[],
                                        int capacity,
                                        double clothoids[],
                                        int nseg[1]) noexcept {
  const double x0 = start[0], y0 = start[1], theta0 = start[2];
  ClothoidList L;
  const std::size_t n = size(npts);
  const Status st     = L.build_from_curvature({ x0, y0, theta0 }, { s, n }, { kappa, n });
  return write(L, st, capacity, clothoids, nseg);
}

int clothoids_list_build_from_nodes(int npts,
                                    const double x[],
                                    const double y[],
                                    const double s[],
                                    const double theta[],
                                    const double kappa[],
                                    int capacity,
                                    double clothoids[],
                                    int nseg[1]) noexcept {
  ClothoidList L;
  const std::size_t n = size(npts);
  const Status st     = L.build_from_nodes({ x, n }, { y, n }, { s, n }, { theta, n }, { kappa, n });
  return write(L, st, capacity, clothoids, nseg);
}

int clothoids_list_trim(int nseg,
                        const double clothoids[],
                        int closed,
                        double s_begin,
                        double s_end,
                        int capacity,
                        double part[],
                        int nseg_part[1]) noexcept {
  nseg_part[0] = 0;
  ClothoidList L;
  if (const Status st = read(nseg, clothoids, closed, L); st != Status::ok) {
    return code(st);
  }
  ClothoidList P;
  const Status st = L.trim(s_begin, s_end, P);
  return write(P, st, capacity, part, nseg_part);
}

int clothoids_list_joint_gaps(int nseg, const double clothoids[], double gaps[]) noexcept {
  ClothoidList L;
  if (const Status st = read(nseg, clothoids, 0, L); st != Status::ok) {
    return code(st);
  }
  for (std::size_t i = 0; i < L.num_segments(); ++i) {
    const JointGap g = L.joint_gap(i);
    gaps[4 * i]      = g.x;
    gaps[4 * i + 1]  = g.y;
    gaps[4 * i + 2]  = g.theta;
    gaps[4 * i + 3]  = g.kappa;
  }
  return CLOTHOIDS_OK;
}

int clothoids_list_length(int nseg,
                          const double clothoids[],
                          double offset,
                          int convention,
                          double length[1]) noexcept {
  ClothoidList L;
  if (!valid_convention(convention)) {
    return CLOTHOIDS_INVALID_INPUT;
  }
  if (const Status st = read(nseg, clothoids, 0, L); st != Status::ok) {
    return code(st);
  }
  length[0] = L.length(convention == CLOTHOIDS_SAE ? -offset : offset);
  return CLOTHOIDS_OK;
}

int clothoids_list_bounding_box(int nseg,
                                const double clothoids[],
                                double offset,
                                int convention,
                                double box[4]) noexcept {
  ClothoidList L;
  if (!valid_convention(convention)) {
    return CLOTHOIDS_INVALID_INPUT;
  }
  if (const Status st = read(nseg, clothoids, 0, L); st != Status::ok) {
    return code(st);
  }
  const BoundingBox b = L.bounding_box(convention == CLOTHOIDS_SAE ? -offset : offset);
  box[0]              = b.x_min;
  box[1]              = b.y_min;
  box[2]              = b.x_max;
  box[3]              = b.y_max;
  return CLOTHOIDS_OK;
}

int clothoids_list_sample(int nseg,
                          const double clothoids[],
                          double offset,
                          int convention,
                          double max_angle,
                          double max_length,
                          int capacity,
                          double s[],
                          int count[1]) noexcept {
  count[0] = 0;
  ClothoidList L;
  if (capacity < 0 || !valid_convention(convention)) {
    return CLOTHOIDS_INVALID_INPUT;
  }
  if (const Status st = read(nseg, clothoids, 0, L); st != Status::ok) {
    return code(st);
  }
  const SampleResult r = L.sample(max_angle,
                                  max_length,
                                  std::span<double>(s, size(capacity)),
                                  convention == CLOTHOIDS_SAE ? -offset : offset);
  count[0]             = static_cast<int>(std::min<std::size_t>(r.count, std::numeric_limits<int>::max()));
  return code(r.status);
}

int clothoids_closest_point(const double clothoid[6],
                            int nq,
                            const double qx[],
                            const double qy[],
                            double offset,
                            int convention,
                            double closest[]) noexcept {
  if (!(clothoid[5] >= 0)) {
    return CLOTHOIDS_INVALID_INPUT;
  }
  const ClothoidCurve c = read(clothoid);
  return write_closest(nq, qx, qy, offset, convention, closest, [&](double x, double y, double o) noexcept {
    return c.closest_point(x, y, o);
  });
}

int clothoids_list_closest_point(int nseg,
                                 const double clothoids[],
                                 int closed,
                                 int nq,
                                 const double qx[],
                                 const double qy[],
                                 double offset,
                                 int convention,
                                 double closest[]) noexcept {
  ClothoidList L;
  if (const Status st = read(nseg, clothoids, closed, L); st != Status::ok) {
    return code(st);
  }
  return write_closest(nq, qx, qy, offset, convention, closest, [&](double x, double y, double o) noexcept {
    return L.closest_point(x, y, o);
  });
}

int clothoids_list_closest_point_in_range(int nseg,
                                          const double clothoids[],
                                          int closed,
                                          int first_segment,
                                          int last_segment,
                                          int nq,
                                          const double qx[],
                                          const double qy[],
                                          double offset,
                                          int convention,
                                          double closest[]) noexcept {
  if (first_segment < 0 || first_segment >= nseg || last_segment < 0 || last_segment >= nseg ||
      (first_segment > last_segment && closed == 0)) {
    return CLOTHOIDS_INVALID_INPUT;
  }
  ClothoidList L;
  if (const Status st = read(nseg, clothoids, closed, L); st != Status::ok) {
    return code(st);
  }
  const std::size_t first = size(first_segment);
  const std::size_t last  = size(last_segment);
  return write_closest(nq, qx, qy, offset, convention, closest, [&](double x, double y, double o) noexcept {
    return L.closest_point_in_range(x, y, first, last, o);
  });
}

int clothoids_list_closest_point_in_s_range(int nseg,
                                            const double clothoids[],
                                            int closed,
                                            double s_begin,
                                            double s_end,
                                            int nq,
                                            const double qx[],
                                            const double qy[],
                                            double offset,
                                            int convention,
                                            double closest[]) noexcept {
  if (s_begin > s_end && closed == 0) {
    return CLOTHOIDS_INVALID_INPUT;
  }
  ClothoidList L;
  if (const Status st = read(nseg, clothoids, closed, L); st != Status::ok) {
    return code(st);
  }
  return write_closest(nq, qx, qy, offset, convention, closest, [&](double x, double y, double o) noexcept {
    return L.closest_point_in_s_range(x, y, s_begin, s_end, o);
  });
}

int clothoids_intersect(const double clothoid1[6],
                        const double clothoid2[6],
                        double offset1,
                        double offset2,
                        int convention,
                        int capacity,
                        double intersections[],
                        int count[1]) noexcept {
  if (!(clothoid1[5] >= 0) || !(clothoid2[5] >= 0)) {
    count[0] = 0;
    return CLOTHOIDS_INVALID_INPUT;
  }
  const ClothoidCurve a = read(clothoid1);
  const ClothoidCurve b = read(clothoid2);
  return write_intersections(offset1,
                             offset2,
                             convention,
                             capacity,
                             intersections,
                             count,
                             [&](std::span<Intersection> out, double o1, double o2) noexcept {
                               return a.intersect(b, out, o1, o2);
                             });
}

int clothoids_list_intersect(int nseg1,
                             const double clothoids1[],
                             int closed1,
                             int nseg2,
                             const double clothoids2[],
                             int closed2,
                             double offset1,
                             double offset2,
                             int convention,
                             int capacity,
                             double intersections[],
                             int count[1]) noexcept {
  count[0] = 0;
  ClothoidList A;
  ClothoidList B;
  if (const Status st = read(nseg1, clothoids1, closed1, A); st != Status::ok) {
    return code(st);
  }
  if (const Status st = read(nseg2, clothoids2, closed2, B); st != Status::ok) {
    return code(st);
  }
  return write_intersections(offset1,
                             offset2,
                             convention,
                             capacity,
                             intersections,
                             count,
                             [&](std::span<Intersection> out, double o1, double o2) noexcept {
                               return A.intersect(B, out, o1, o2);
                             });
}

int clothoids_collision(const double clothoid1[6],
                        const double clothoid2[6],
                        double offset1,
                        double offset2,
                        int convention,
                        int collide[1]) noexcept {
  collide[0] = 0;
  if (!(clothoid1[5] >= 0) || !(clothoid2[5] >= 0) || !valid_convention(convention)) {
    return CLOTHOIDS_INVALID_INPUT;
  }
  const double sign = convention == CLOTHOIDS_SAE ? -1 : 1;
  collide[0]        = read(clothoid1).collision(read(clothoid2), sign * offset1, sign * offset2) ? 1 : 0;
  return CLOTHOIDS_OK;
}

int clothoids_list_collision(int nseg1,
                             const double clothoids1[],
                             int closed1,
                             int nseg2,
                             const double clothoids2[],
                             int closed2,
                             double offset1,
                             double offset2,
                             int convention,
                             int collide[1]) noexcept {
  collide[0] = 0;
  if (!valid_convention(convention)) {
    return CLOTHOIDS_INVALID_INPUT;
  }
  ClothoidList A;
  ClothoidList B;
  if (const Status st = read(nseg1, clothoids1, closed1, A); st != Status::ok) {
    return code(st);
  }
  if (const Status st = read(nseg2, clothoids2, closed2, B); st != Status::ok) {
    return code(st);
  }
  const double sign = convention == CLOTHOIDS_SAE ? -1 : 1;
  collide[0]        = A.collision(B, sign * offset1, sign * offset2) ? 1 : 0;
  return CLOTHOIDS_OK;
}

int clothoids_list_collision_hint(int nseg1,
                                  const double clothoids1[],
                                  int closed1,
                                  int nseg2,
                                  const double clothoids2[],
                                  int closed2,
                                  double offset1,
                                  double offset2,
                                  int convention,
                                  int hint[2],
                                  int collide[1]) noexcept {
  collide[0] = 0;
  if (!valid_convention(convention)) {
    return CLOTHOIDS_INVALID_INPUT;
  }
  ClothoidList A;
  ClothoidList B;
  if (const Status st = read(nseg1, clothoids1, closed1, A); st != Status::ok) {
    return code(st);
  }
  if (const Status st = read(nseg2, clothoids2, closed2, B); st != Status::ok) {
    return code(st);
  }
  // a negative index is no segment
  auto segment = [](int k) noexcept {
    return k >= 0 ? static_cast<std::size_t>(k) : CollisionHint::none;
  };
  CollisionHint h{ segment(hint[0]), segment(hint[1]) };
  const double sign = convention == CLOTHOIDS_SAE ? -1 : 1;
  collide[0]        = A.collision(B, h, sign * offset1, sign * offset2) ? 1 : 0;
  if (collide[0] != 0) {
    hint[0] = static_cast<int>(h.segment1);
    hint[1] = static_cast<int>(h.segment2);
  }
  return CLOTHOIDS_OK;
}

int clothoids_list_save(const char *path, int nseg, const double clothoids[]) noexcept {
  return write_file(path, nseg, clothoids, [](std::ostream &out, const ClothoidList &L) {
    return save(out, L);
  });
}

int clothoids_list_load(const char *path,
                        double tolerance,
                        int capacity,
                        double clothoids[],
                        int nseg[1],
                        int line[1]) noexcept {
  return read_file(path, capacity, clothoids, nseg, line, [&](std::istream &in, ClothoidList &L) {
    return load(in, L, LoadOptions{ tolerance });
  });
}

int clothoids_list_export_table(const char *path, int nseg, const double clothoids[]) noexcept {
  return write_file(path, nseg, clothoids, [](std::ostream &out, const ClothoidList &L) {
    return export_table(out, L);
  });
}

int clothoids_list_import_table(const char *path, int capacity, double clothoids[], int nseg[1], int line[1]) noexcept {
  return read_file(path, capacity, clothoids, nseg, line, [](std::istream &in, ClothoidList &L) {
    return import_table(in, L);
  });
}

}  // extern "C"
