// MEX file of ClothoidCurve.m: a single clothoid arc. The calling convention is described in mex_utils.hpp.

#include "clothoids/clothoids.hpp"
#include "mex_curve_commands.hpp"
#include "mex_utils.hpp"

namespace {

  using clothoids::AngleSensitivity;
  using clothoids::AngleSensitivity2;
  using clothoids::G1Derivatives;
  using clothoids::G1PointDerivatives;
  using clothoids::G1Result;
  using clothoids::G1ResultD;
  using clothoids::G1ResultDD;
  using clothoids::G1SecondDerivatives;
  using clothoids::Interval;
  using clothoids::PointSensitivity;

  // -- Construction ---------------------------------------------------------------------------------------------------

  void do_new(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 1, 1, 7);
    if (nrhs != 1 && nrhs != 7) {
      raise_usage("wrong number of arguments");
    }
    ClothoidCurve curve = nrhs == 7 ? get_curve(prhs, 1) : ClothoidCurve();
    plhs[0]             = objects<ClothoidCurve>().add(std::move(curve));
  }

  void do_build(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 8, 8);
    ClothoidCurve &curve = object<ClothoidCurve>(nrhs, prhs);
    curve                = get_curve(prhs, 2);
  }

  void do_build_G1(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 1, 8, 8);
    ClothoidCurve &curve = object<ClothoidCurve>(nrhs, prhs);
    const double x0      = get_scalar(prhs[2], "x0");
    const double y0      = get_scalar(prhs[3], "y0");
    const double theta0  = get_scalar(prhs[4], "theta0");
    const double x1      = get_scalar(prhs[5], "x1");
    const double y1      = get_scalar(prhs[6], "y1");
    const double theta1  = get_scalar(prhs[7], "theta1");
    const G1Result r     = clothoids::build_G1({ x0, y0, theta0 }, { x1, y1, theta1 });
    check(r.status);
    curve   = r.curve;
    plhs[0] = new_scalar(r.iterations);
  }

  // C.build_segment(x0, y0, x1, y1), C.build_arc_G1(x0, y0, theta0, x1, y1), C.build_arc_3P(x0, y0, x1, y1, x2, y2):
  // the arguments, all scalars, are passed to the builder in order.
  template <int N, auto Build>
  void do_build_arc(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, N + 2, N + 2);
    ClothoidCurve &curve = object<ClothoidCurve>(nrhs, prhs);
    double a[6]          = {};
    for (int i = 0; i < N; ++i) {
      a[i] = get_scalar(prhs[i + 2], "argument");
    }
    clothoids::ArcResult r;
    if constexpr (N == 4) {         // two points
      r = Build({ a[0], a[1] }, { a[2], a[3] });
    } else if constexpr (N == 5) {  // a pose and a point
      r = Build({ a[0], a[1], a[2] }, { a[3], a[4] });
    } else {                        // three points
      r = Build({ a[0], a[1] }, { a[2], a[3] }, { a[4], a[5] });
    }
    check(r.status);
    curve = r.curve;
  }

  // The 4 x 2 matrix of the derivatives with respect to the end angles, one row for each of length, kappa0, dkappa,
  // kappa1.
  mxArray *angle_derivatives(const G1Derivatives &d) {
    const AngleSensitivity rows[] = { d.length, d.kappa0, d.dkappa, d.kappa1 };
    double *D                     = nullptr;
    mxArray *a                    = new_matrix(4, 2, D);
    for (std::size_t i = 0; i < 4; ++i) {
      D[i]     = rows[i].d_theta0;
      D[4 + i] = rows[i].d_theta1;
    }
    return a;
  }

  // [iter, D, DP]: D is 4 x 2, DP is 4 x 4 (columns x0, y0, x1, y1), one row for each of length, kappa0, dkappa,
  // kappa1.
  void do_build_G1_D(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 3, 8, 8);
    ClothoidCurve &curve = object<ClothoidCurve>(nrhs, prhs);
    const double x0      = get_scalar(prhs[2], "x0");
    const double y0      = get_scalar(prhs[3], "y0");
    const double theta0  = get_scalar(prhs[4], "theta0");
    const double x1      = get_scalar(prhs[5], "x1");
    const double y1      = get_scalar(prhs[6], "y1");
    const double theta1  = get_scalar(prhs[7], "theta1");
    const G1ResultD r    = clothoids::build_G1_D({ x0, y0, theta0 }, { x1, y1, theta1 });
    check(r.status);
    curve   = r.curve;
    plhs[0] = new_scalar(r.iterations);
    if (nlhs > 1) {
      plhs[1] = angle_derivatives(r.derivatives);
    }
    if (nlhs > 2) {
      const G1PointDerivatives &pd  = r.point_derivatives;
      const PointSensitivity rows[] = { pd.length, pd.kappa0, pd.dkappa, pd.kappa1 };
      double *DP                    = nullptr;
      plhs[2]                       = new_matrix(4, 4, DP);
      for (std::size_t i = 0; i < 4; ++i) {
        DP[i]      = rows[i].d_x0;
        DP[4 + i]  = rows[i].d_y0;
        DP[8 + i]  = rows[i].d_x1;
        DP[12 + i] = rows[i].d_y1;
      }
    }
  }

  // [iter, D, DD]: D is 4 x 2, DD is 4 x 3, one row for each of length, kappa0, dkappa, kappa1.
  void do_build_G1_DD(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 3, 8, 8);
    ClothoidCurve &curve = object<ClothoidCurve>(nrhs, prhs);
    const double x0      = get_scalar(prhs[2], "x0");
    const double y0      = get_scalar(prhs[3], "y0");
    const double theta0  = get_scalar(prhs[4], "theta0");
    const double x1      = get_scalar(prhs[5], "x1");
    const double y1      = get_scalar(prhs[6], "y1");
    const double theta1  = get_scalar(prhs[7], "theta1");
    const G1ResultDD r   = clothoids::build_G1_DD({ x0, y0, theta0 }, { x1, y1, theta1 });
    check(r.status);
    curve   = r.curve;
    plhs[0] = new_scalar(r.iterations);
    if (nlhs > 1) {
      plhs[1] = angle_derivatives(r.derivatives);
    }
    if (nlhs > 2) {
      const G1SecondDerivatives &dd  = r.second_derivatives;
      const AngleSensitivity2 rows[] = { dd.length, dd.kappa0, dd.dkappa, dd.kappa1 };
      double *DD                     = nullptr;
      plhs[2]                        = new_matrix(4, 3, DD);
      for (std::size_t i = 0; i < 4; ++i) {
        DD[i]     = rows[i].d_theta0_theta0;
        DD[4 + i] = rows[i].d_theta0_theta1;
        DD[8 + i] = rows[i].d_theta1_theta1;
      }
    }
  }

  // -- Parameters -----------------------------------------------------------------------------------------------------

  void do_get_pars(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 6, 2, 2);
    const ClothoidCurve &c = object<ClothoidCurve>(nrhs, prhs);
    const double pars[]    = { c.x_begin(), c.y_begin(), c.theta_begin(), c.kappa_begin(), c.dkappa(), c.length() };
    set_values(nlhs, plhs, pars);
  }

  template <auto F>
  void do_range(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 2, 2, 2);
    const Interval r     = (object<ClothoidCurve>(nrhs, prhs).*F)();
    const double range[] = { r.min, r.max };
    set_values(nlhs, plhs, range);
  }

  // -- Transformations ------------------------------------------------------------------------------------------------

  void do_change_origin(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 4, 4);
    ClothoidCurve &curve = object<ClothoidCurve>(nrhs, prhs);
    const double x0      = get_scalar(prhs[2], "x0");
    const double y0      = get_scalar(prhs[3], "y0");
    curve.change_origin(x0, y0);
  }

  void do_trim(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 4, 4);
    ClothoidCurve &curve = object<ClothoidCurve>(nrhs, prhs);
    const double s_begin = get_scalar(prhs[2], "s_begin");
    const double s_end   = get_scalar(prhs[3], "s_end");
    require(s_begin <= s_end, "s_begin must be <= s_end");
    curve.trim(s_begin, s_end);
  }

  void do_change_curvilinear_origin(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 4, 4);
    ClothoidCurve &curve = object<ClothoidCurve>(nrhs, prhs);
    const double s0      = get_scalar(prhs[2], "s0");
    const double length  = get_scalar(prhs[3], "L");
    require(length >= 0, "the length L must be >= 0");
    curve.change_curvilinear_origin(s0, length);
  }

  // -- Table ----------------------------------------------------------------------------------------------------------

  using C = ClothoidCurve;

  constexpr Command commands[] = {
    { "new", do_new, "C = ClothoidCurve() or C = ClothoidCurve({ x0, y0, theta0, kappa0 }, dkappa, L)" },
    { "build", do_build, "C.build(x0, y0, theta0, kappa0, dkappa, L)" },
    { "build_G1", do_build_G1, "iter = C.build_G1(x0, y0, theta0, x1, y1, theta1)" },
    { "build_G1_D", do_build_G1_D, "[iter, D, DP] = C.build_G1_D(x0, y0, theta0, x1, y1, theta1)" },
    { "build_G1_DD", do_build_G1_DD, "[iter, D, DD] = C.build_G1_DD(x0, y0, theta0, x1, y1, theta1)" },
    { "build_segment", do_build_arc<4, clothoids::build_segment>, "C.build_segment(x0, y0, x1, y1)" },
    { "build_arc_G1", do_build_arc<5, clothoids::build_arc_G1>, "C.build_arc_G1(x0, y0, theta0, x1, y1)" },
    { "build_arc_3P", do_build_arc<6, clothoids::build_arc_3P>, "C.build_arc_3P(x0, y0, x1, y1, x2, y2)" },
    { "get_pars", do_get_pars, "[x0, y0, theta0, kappa0, dkappa, L] = C.get_pars()" },
    { "dkappa", do_value<C, &C::dkappa>, "dkappa = C.dkappa()" },
    { "change_origin", do_change_origin, "C.change_origin(x0, y0)" },
    { "trim", do_trim, "C.trim(s_begin, s_end)" },
    { "change_curvilinear_origin", do_change_curvilinear_origin, "C.change_curvilinear_origin(s0, L)" },
    { "integral_curvature2", do_value<C, &C::integral_curvature2>, "v = C.integral_curvature2()" },
    { "integral_jerk2", do_value<C, &C::integral_jerk2>, "v = C.integral_jerk2()" },
    { "integral_snap2", do_value<C, &C::integral_snap2>, "v = C.integral_snap2()" },
    { "theta_total_variation", do_value<C, &C::theta_total_variation>, "v = C.theta_total_variation()" },
    { "kappa_total_variation", do_value<C, &C::kappa_total_variation>, "v = C.kappa_total_variation()" },
    { "theta_range", do_range<&C::theta_range>, "[theta_min, theta_max] = C.theta_range()" },
    { "kappa_range", do_range<&C::kappa_range>, "[kappa_min, kappa_max] = C.kappa_range()" },
  };

}  // namespace

extern "C" void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
  dispatch("ClothoidCurve", { commands, curve_commands<ClothoidCurve> }, nlhs, plhs, nrhs, prhs);
}
