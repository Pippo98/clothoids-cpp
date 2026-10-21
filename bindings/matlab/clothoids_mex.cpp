// MATLAB / Octave interface: a thin, stateless layer over the C++ library.
//
// A clothoid is a row [x0 y0 theta0 kappa0 dkappa length]; a list of
// clothoids is a matrix with one such row per segment; a curve state is
// [x y theta kappa]. Every call returns the status as its last output (a
// char array, 'ok' on success).
//
//   [C, S]               = clothoids_mex('fresnel', x)
//   [C, S]               = clothoids_mex('generalized_fresnel', nk, a, b, c)
//   [P, status, iter]    = clothoids_mex('g1', x0, y0, theta0, x1, y1, theta1)
//   [P, status, iter]    = clothoids_mex('g2_2arc' | 'g2_clc' | 'g2_3arc', p0,
//   p1) [theta, status, it]  = clothoids_mex('spline_angles', x, y, theta0,
//   theta1) [theta, status, it]  = clothoids_mex('spline_angles_cyclic', x, y)
//   [theta, status, it]  = clothoids_mex('spline_angles_optimal', x, y, target)
//   [P, status]          = clothoids_mex('list_G1', x, y [, theta])
//   [P, status]          = clothoids_mex('list_G2', x, y, theta0, theta1)
//   [P, status]          = clothoids_mex('list_G2', x, y, theta0, kappa0,
//   theta1, kappa1) [P, status]          = clothoids_mex('list_G2_cyclic', x,
//   y) [P, status]          = clothoids_mex('list_G2_optimal', x, y, target)
//   [x, y, theta, kappa] = clothoids_mex('eval', P, s [, offset [, closed]])
//   [dx, dy]             = clothoids_mex('eval_D' | 'eval_DD' | 'eval_DDD', P,
//   s)
//
// target is one of 'min_end_dkappa', 'min_end_lengths', 'min_length',
// 'min_kappa2', 'min_dkappa2', 'min_jerk2'.
//
// Only the C MEX API is used, so the file builds with MATLAB (matlab_add_mex
// in CMake) and with Octave (mkoctfile --mex).

#include <mex.h>

#include <cstdlib>
#include <cstring>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include "clothoids/clothoids.hpp"

namespace {

  using namespace clothoids;

  [[noreturn]] void fail(const char *msg) {
    mexErrMsgIdAndTxt("clothoids:mex", "%s", msg);
    std::abort();  // not reached: mexErrMsgIdAndTxt does not return
  }

  void check_nargs(int nrhs, int min, int max, const char *usage) {
    if (nrhs < min || nrhs > max) {
      fail(usage);
    }
  }

  std::string get_string(const mxArray *a) {
    if (!mxIsChar(a)) {
      fail("expected a char array");
    }
    char *s = mxArrayToString(a);
    std::string r(s);
    mxFree(s);
    return r;
  }

  double get_scalar(const mxArray *a) {
    if (!mxIsDouble(a) || mxIsComplex(a) || mxGetNumberOfElements(a) != 1) {
      fail("expected a real scalar");
    }
    return mxGetScalar(a);
  }

  std::span<const double> get_vector(const mxArray *a) {
    if (!mxIsDouble(a) || mxIsComplex(a)) {
      fail("expected a real vector");
    }
    return { mxGetPr(a), mxGetNumberOfElements(a) };
  }

  CurveState get_state(const mxArray *a) {
    const std::span<const double> v = get_vector(a);
    if (v.size() != 4) {
      fail("a curve state is [x y theta kappa]");
    }
    return { v[0], v[1], v[2], v[3] };
  }

  SplineTarget get_target(const mxArray *a) {
    const std::string t = get_string(a);
    for (SplineTarget s : { SplineTarget::min_end_dkappa,
                            SplineTarget::min_end_lengths,
                            SplineTarget::min_length,
                            SplineTarget::min_kappa2,
                            SplineTarget::min_dkappa2,
                            SplineTarget::min_jerk2 }) {
      if (t == to_string(s)) {
        return s;
      }
    }
    fail("unknown spline target");
  }

  mxArray *make_status(Status s) {
    const std::string_view v = to_string(s);
    return mxCreateString(std::string(v).c_str());
  }

  mxArray *make_scalar(double v) {
    return mxCreateDoubleScalar(v);
  }

  // Column vector (or row vector when `row`) with the given values.
  mxArray *make_vector(std::span<const double> v, bool row = false) {
    mxArray *a = row ? mxCreateDoubleMatrix(1, v.size(), mxREAL)
                     : mxCreateDoubleMatrix(v.size(), 1, mxREAL);
    if (!v.empty()) {
      std::memcpy(mxGetPr(a), v.data(), v.size() * sizeof(double));
    }
    return a;
  }

  // nseg x 6 matrix with the parameters of the segments.
  mxArray *make_segments(std::span<const ClothoidCurve> segs) {
    const std::size_t n = segs.size();
    mxArray *a          = mxCreateDoubleMatrix(n, 6, mxREAL);
    double *p           = mxGetPr(a);  // column major
    for (std::size_t i = 0; i < n; ++i) {
      const ClothoidCurve &c = segs[i];
      p[i]                   = c.x_begin();
      p[i + n]               = c.y_begin();
      p[i + 2 * n]           = c.theta_begin();
      p[i + 3 * n]           = c.kappa_begin();
      p[i + 4 * n]           = c.dkappa();
      p[i + 5 * n]           = c.length();
    }
    return a;
  }

  ClothoidList get_list(const mxArray *a) {
    if (!mxIsDouble(a) || mxIsComplex(a) || mxGetN(a) != 6 || mxGetM(a) == 0) {
      fail("a list of clothoids is a nseg x 6 matrix");
    }
    const std::size_t n = mxGetM(a);
    const double *p     = mxGetPr(a);
    ClothoidList L;
    L.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
      L.push_back(ClothoidCurve(p[i],
                                p[i + n],
                                p[i + 2 * n],
                                p[i + 3 * n],
                                p[i + 4 * n],
                                p[i + 5 * n]));
    }
    return L;
  }

  void check_xy(std::span<const double> x, std::span<const double> y) {
    if (x.size() != y.size()) {
      fail("x and y must have the same size");
    }
  }

  // ------------------------------------------------------------------------

  void do_fresnel(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_nargs(nrhs, 1, 1, "[C, S] = clothoids_mex('fresnel', x)");
    const std::span<const double> x = get_vector(prhs[0]);
    std::vector<double> C(x.size()), S(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
      const FresnelCS f = fresnel_cs(x[i]);
      C[i]              = f.C;
      S[i]              = f.S;
    }
    plhs[0] = make_vector(C);
    if (nlhs > 1) {
      plhs[1] = make_vector(S);
    }
  }

  template <std::size_t N>
  void moments(double a, double b, double c, int nlhs, mxArray *plhs[]) {
    const FresnelMoments<N> m = generalized_fresnel_moments<N>(a, b, c);
    plhs[0]                   = make_vector(m.C, true);
    if (nlhs > 1) {
      plhs[1] = make_vector(m.S, true);
    }
  }

  void do_generalized_fresnel(int nlhs,
                              mxArray *plhs[],
                              int nrhs,
                              const mxArray *prhs[]) {
    check_nargs(nrhs,
                4,
                4,
                "[C, S] = clothoids_mex('generalized_fresnel', nk, a, b, c)");
    const double nk = get_scalar(prhs[0]);
    const double a  = get_scalar(prhs[1]);
    const double b  = get_scalar(prhs[2]);
    const double c  = get_scalar(prhs[3]);
    if (nk == 1) {
      moments<1>(a, b, c, nlhs, plhs);
    } else if (nk == 2) {
      moments<2>(a, b, c, nlhs, plhs);
    } else if (nk == 3) {
      moments<3>(a, b, c, nlhs, plhs);
    } else if (nk == 4) {
      moments<4>(a, b, c, nlhs, plhs);
    } else if (nk == 5) {
      moments<5>(a, b, c, nlhs, plhs);
    } else {
      fail("nk must be in 1..5");
    }
  }

  void do_g1(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_nargs(nrhs,
                6,
                6,
                "[P, status, iter] = clothoids_mex('g1', x0, y0, theta0, x1, "
                "y1, theta1)");
    double v[6];
    for (int i = 0; i < 6; ++i) {
      v[i] = get_scalar(prhs[i]);
    }
    const G1Result r = build_G1(v[0], v[1], v[2], v[3], v[4], v[5]);
    plhs[0]          = make_segments({ &r.curve, r.ok() ? 1u : 0u });
    if (nlhs > 1) {
      plhs[1] = make_status(r.status);
    }
    if (nlhs > 2) {
      plhs[2] = make_scalar(r.iterations);
    }
  }

  template <std::size_t N>
  void g2_outputs(const G2Solution<N> &s, int nlhs, mxArray *plhs[]) {
    plhs[0] = make_segments({ s.segments.data(), s.ok() ? N : 0 });
    if (nlhs > 1) {
      plhs[1] = make_status(s.status);
    }
    if (nlhs > 2) {
      plhs[2] = make_scalar(s.iterations);
    }
  }

  void do_g2(std::string_view cmd,
             int nlhs,
             mxArray *plhs[],
             int nrhs,
             const mxArray *prhs[]) {
    check_nargs(nrhs,
                2,
                2,
                "[P, status, iter] = clothoids_mex('g2_3arc', p0, p1)");
    const CurveState p0 = get_state(prhs[0]);
    const CurveState p1 = get_state(prhs[1]);
    if (cmd == "g2_2arc") {
      g2_outputs(solve_G2_2arc(p0, p1), nlhs, plhs);
    } else if (cmd == "g2_clc") {
      g2_outputs(solve_G2_CLC(p0, p1), nlhs, plhs);
    } else {
      g2_outputs(solve_G2_3arc(p0, p1), nlhs, plhs);
    }
  }

  void do_spline_angles(std::string_view cmd,
                        int nlhs,
                        mxArray *plhs[],
                        int nrhs,
                        const mxArray *prhs[]) {
    const bool open    = cmd == "spline_angles";
    const bool cyclic  = cmd == "spline_angles_cyclic";
    const int expected = open ? 4 : (cyclic ? 2 : 3);
    check_nargs(nrhs, expected, expected, "wrong number of arguments");
    const std::span<const double> x = get_vector(prhs[0]);
    const std::span<const double> y = get_vector(prhs[1]);
    check_xy(x, y);
    std::vector<double> theta(x.size());
    std::vector<double> ws(spline_workspace_size(x.size()));
    SplineResult r;
    if (open) {
      r = spline_angles_G2(x,
                           y,
                           get_scalar(prhs[2]),
                           get_scalar(prhs[3]),
                           theta,
                           ws);
    } else if (cyclic) {
      r = spline_angles_G2_cyclic(x, y, theta, ws);
    } else {
      r = spline_angles_G2_optimal(x, y, get_target(prhs[2]), theta, ws);
    }
    plhs[0] = make_vector(theta, true);
    if (nlhs > 1) {
      plhs[1] = make_status(r.status);
    }
    if (nlhs > 2) {
      plhs[2] = make_scalar(r.iterations);
    }
  }

  void do_list(std::string_view cmd,
               int nlhs,
               mxArray *plhs[],
               int nrhs,
               const mxArray *prhs[]) {
    if (nrhs < 2) {
      fail("[P, status] = clothoids_mex('list_...', x, y, ...)");
    }
    const std::span<const double> x = get_vector(prhs[0]);
    const std::span<const double> y = get_vector(prhs[1]);
    check_xy(x, y);
    ClothoidList L;
    Status st = Status::invalid_input;
    if (cmd == "list_G1") {
      check_nargs(nrhs,
                  2,
                  3,
                  "[P, status] = clothoids_mex('list_G1', x, y [, theta])");
      st = nrhs == 2 ? L.build_G1(x, y) : L.build_G1(x, y, get_vector(prhs[2]));
    } else if (cmd == "list_G2") {
      if (nrhs == 4) {
        st = L.build_G2(x, y, get_scalar(prhs[2]), get_scalar(prhs[3]));
      } else if (nrhs == 6) {
        st = L.build_G2(x,
                        y,
                        get_scalar(prhs[2]),
                        get_scalar(prhs[3]),
                        get_scalar(prhs[4]),
                        get_scalar(prhs[5]));
      } else {
        fail(
            "clothoids_mex('list_G2', x, y, theta0, [kappa0,] theta1 [, "
            "kappa1])");
      }
    } else if (cmd == "list_G2_cyclic") {
      check_nargs(nrhs,
                  2,
                  2,
                  "[P, status] = clothoids_mex('list_G2_cyclic', x, y)");
      st = L.build_G2_cyclic(x, y);
    } else {
      check_nargs(
          nrhs,
          3,
          3,
          "[P, status] = clothoids_mex('list_G2_optimal', x, y, target)");
      st = L.build_G2_optimal(x, y, get_target(prhs[2]));
    }
    plhs[0] = make_segments(L.segments());
    if (nlhs > 1) {
      plhs[1] = make_status(st);
    }
  }

  void do_eval(std::string_view cmd,
               int nlhs,
               mxArray *plhs[],
               int nrhs,
               const mxArray *prhs[]) {
    check_nargs(nrhs,
                2,
                4,
                "[x, y, theta, kappa] = clothoids_mex('eval', P, s [, offset "
                "[, closed]])");
    ClothoidList L                  = get_list(prhs[0]);
    const std::span<const double> s = get_vector(prhs[1]);
    const double offset             = nrhs > 2 ? get_scalar(prhs[2]) : 0.0;
    if (nrhs > 3 && get_scalar(prhs[3]) != 0) {
      L.make_closed();
    }
    const std::size_t n = s.size();
    std::vector<double> a(n), b(n), th, k;
    const bool full = cmd == "eval";
    if (full) {
      th.resize(n);
      k.resize(n);
    }
    std::size_t hint = 0;
    for (std::size_t i = 0; i < n; ++i) {
      const SegmentLocation l = L.locate(s[i], hint);
      hint                    = l.index;
      const ClothoidCurve &c  = L.segment(l.index);
      Vec2 v;
      if (cmd == "eval_D") {
        v = c.eval_ISO_D(l.s, offset);
      } else if (cmd == "eval_DD") {
        v = c.eval_ISO_DD(l.s, offset);
      } else if (cmd == "eval_DDD") {
        v = c.eval_ISO_DDD(l.s, offset);
      } else {
        v     = c.eval_ISO(l.s, offset);
        th[i] = c.theta(l.s);
        k[i]  = c.kappa(l.s);
      }
      a[i] = v.x;
      b[i] = v.y;
    }
    plhs[0] = make_vector(a);
    if (nlhs > 1) {
      plhs[1] = make_vector(b);
    }
    if (full && nlhs > 2) {
      plhs[2] = make_vector(th);
    }
    if (full && nlhs > 3) {
      plhs[3] = make_vector(k);
    }
  }

}  // namespace

extern "C" void mexFunction(int nlhs,
                            mxArray *plhs[],
                            int nrhs,
                            const mxArray *prhs[]) {
  if (nrhs < 1) {
    fail("usage: clothoids_mex(command, ...), see clothoids_mex.cpp");
  }
  const std::string cmd = get_string(prhs[0]);
  const std::string_view c(cmd);
  --nrhs;
  ++prhs;
  if (c == "fresnel") {
    do_fresnel(nlhs, plhs, nrhs, prhs);
  } else if (c == "generalized_fresnel") {
    do_generalized_fresnel(nlhs, plhs, nrhs, prhs);
  } else if (c == "g1") {
    do_g1(nlhs, plhs, nrhs, prhs);
  } else if (c == "g2_2arc" || c == "g2_clc" || c == "g2_3arc") {
    do_g2(c, nlhs, plhs, nrhs, prhs);
  } else if (c == "spline_angles" || c == "spline_angles_cyclic" ||
             c == "spline_angles_optimal") {
    do_spline_angles(c, nlhs, plhs, nrhs, prhs);
  } else if (c == "list_G1" || c == "list_G2" || c == "list_G2_cyclic" ||
             c == "list_G2_optimal") {
    do_list(c, nlhs, plhs, nrhs, prhs);
  } else if (c == "eval" || c == "eval_D" || c == "eval_DD" ||
             c == "eval_DDD") {
    do_eval(c, nlhs, plhs, nrhs, prhs);
  } else {
    fail("unknown command");
  }
}
