// C interface: a thin layer over the C++ library.

#include "clothoids_c.h"

#include <cstddef>
#include <span>
#include <vector>

#include "clothoids/clothoids.hpp"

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
    return { in[0], in[1], in[2], in[3], in[4], in[5] };
  }

  CurveState state(const double *in) noexcept {
    return { in[0], in[1], in[2], in[3] };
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

  int write(const ClothoidList &L,
            Status st,
            int capacity,
            double *out,
            int *nseg) noexcept {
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

  template <class Solve>
  int spline(int npts, double *theta, Solve &&solve) {
    if (npts < 2) {
      return code(Status::invalid_input);
    }
    std::vector<double> ws(spline_workspace_size(size(npts)));
    return code(solve(std::span<double>(theta, size(npts)), ws).status);
  }

  SplineTarget target(int t) noexcept {
    return static_cast<SplineTarget>(t);
  }

  bool valid_target(int t) noexcept {
    return t >= CLOTHOIDS_MIN_END_DKAPPA && t <= CLOTHOIDS_MIN_JERK2;
  }

}  // namespace

extern "C" {

const char *clothoids_status_name(int status) {
  if (status < CLOTHOIDS_OK || status > CLOTHOIDS_CAPACITY_EXCEEDED) {
    return "unknown";
  }
  return to_string(static_cast<Status>(status)).data();
}

int clothoids_fresnel_cs(double x, double cs[2]) {
  const FresnelCS f = fresnel_cs(x);
  cs[0]             = f.C;
  cs[1]             = f.S;
  return CLOTHOIDS_OK;
}

int clothoids_generalized_fresnel(int nk,
                                  double a,
                                  double b,
                                  double c,
                                  double C[],
                                  double S[]) {
  auto out = [&](const auto &m) {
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

int clothoids_build_G1(double x0,
                       double y0,
                       double theta0,
                       double x1,
                       double y1,
                       double theta1,
                       double clothoid[6]) {
  const G1Result r = build_G1(x0, y0, theta0, x1, y1, theta1);
  if (r.ok()) {
    write(r.curve, clothoid);
  }
  return code(r.status);
}

int clothoids_G2_3arc(const double p0[4],
                      const double p1[4],
                      double clothoids[18]) {
  return write(solve_G2_3arc(state(p0), state(p1)), clothoids);
}

int clothoids_G2_2arc(const double p0[4],
                      const double p1[4],
                      double clothoids[12]) {
  return write(solve_G2_2arc(state(p0), state(p1)), clothoids);
}

int clothoids_G2_CLC(const double p0[4],
                     const double p1[4],
                     double clothoids[18]) {
  return write(solve_G2_CLC(state(p0), state(p1)), clothoids);
}

int clothoids_spline_angles(int npts,
                            const double x[],
                            const double y[],
                            double theta_init,
                            double theta_end,
                            double theta[]) {
  return spline(npts, theta, [&](std::span<double> th, std::span<double> ws) {
    return spline_angles_G2({ x, size(npts) },
                            { y, size(npts) },
                            theta_init,
                            theta_end,
                            th,
                            ws);
  });
}

int clothoids_spline_angles_cyclic(int npts,
                                   const double x[],
                                   const double y[],
                                   double theta[]) {
  return spline(npts, theta, [&](std::span<double> th, std::span<double> ws) {
    return spline_angles_G2_cyclic({ x, size(npts) },
                                   { y, size(npts) },
                                   th,
                                   ws);
  });
}

int clothoids_spline_angles_optimal(int npts,
                                    const double x[],
                                    const double y[],
                                    int t,
                                    double theta[]) {
  if (!valid_target(t)) {
    return CLOTHOIDS_INVALID_INPUT;
  }
  return spline(npts, theta, [&](std::span<double> th, std::span<double> ws) {
    return spline_angles_G2_optimal({ x, size(npts) },
                                    { y, size(npts) },
                                    target(t),
                                    th,
                                    ws);
  });
}

int clothoids_list_G1(int npts,
                      const double x[],
                      const double y[],
                      const double theta[],
                      int capacity,
                      double clothoids[],
                      int nseg[1]) {
  ClothoidList L;
  const Status st = L.build_G1({ x, size(npts) },
                               { y, size(npts) },
                               { theta, size(npts) });
  return write(L, st, capacity, clothoids, nseg);
}

int clothoids_list_G1_guess(int npts,
                            const double x[],
                            const double y[],
                            int capacity,
                            double clothoids[],
                            int nseg[1]) {
  ClothoidList L;
  const Status st = L.build_G1({ x, size(npts) }, { y, size(npts) });
  return write(L, st, capacity, clothoids, nseg);
}

int clothoids_list_G2(int npts,
                      const double x[],
                      const double y[],
                      double theta_init,
                      double theta_end,
                      int capacity,
                      double clothoids[],
                      int nseg[1]) {
  ClothoidList L;
  const Status st = L.build_G2({ x, size(npts) },
                               { y, size(npts) },
                               theta_init,
                               theta_end);
  return write(L, st, capacity, clothoids, nseg);
}

int clothoids_list_G2_kappa(int npts,
                            const double x[],
                            const double y[],
                            double theta_init,
                            double kappa_init,
                            double theta_end,
                            double kappa_end,
                            int capacity,
                            double clothoids[],
                            int nseg[1]) {
  ClothoidList L;
  const Status st = L.build_G2({ x, size(npts) },
                               { y, size(npts) },
                               theta_init,
                               kappa_init,
                               theta_end,
                               kappa_end);
  return write(L, st, capacity, clothoids, nseg);
}

int clothoids_list_G2_cyclic(int npts,
                             const double x[],
                             const double y[],
                             int capacity,
                             double clothoids[],
                             int nseg[1]) {
  ClothoidList L;
  const Status st = L.build_G2_cyclic({ x, size(npts) }, { y, size(npts) });
  return write(L, st, capacity, clothoids, nseg);
}

int clothoids_list_G2_optimal(int npts,
                              const double x[],
                              const double y[],
                              int t,
                              int capacity,
                              double clothoids[],
                              int nseg[1]) {
  if (!valid_target(t)) {
    nseg[0] = 0;
    return CLOTHOIDS_INVALID_INPUT;
  }
  ClothoidList L;
  const Status st = L.build_G2_optimal({ x, size(npts) },
                                       { y, size(npts) },
                                       target(t));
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
                        double kappa[]) {
  if (nseg < 1 || ns < 0) {
    return CLOTHOIDS_INVALID_INPUT;
  }
  ClothoidList L;
  L.reserve(size(nseg));
  for (std::size_t i = 0; i < size(nseg); ++i) {
    L.push_back(read(clothoids + 6 * i));
  }
  if (closed != 0) {
    L.make_closed();
  }
  std::size_t hint = 0;
  for (std::size_t i = 0; i < size(ns); ++i) {
    const SegmentLocation l = L.locate(s[i], hint);
    hint                    = l.index;
    const ClothoidCurve &c  = L.segment(l.index);
    const Vec2 p            = c.eval_ISO(l.s, offset);
    x[i]                    = p.x;
    y[i]                    = p.y;
    theta[i]                = c.theta(l.s);
    kappa[i]                = c.kappa(l.s);
  }
  return CLOTHOIDS_OK;
}

}  // extern "C"
