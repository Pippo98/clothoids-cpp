// MEX file of ClothoidList.m: a sequence of clothoids, its builders and the spline angles (static methods, without an
// object). The calling convention is described in mex_utils.hpp.

#include <algorithm>
#include <fstream>
#include <span>
#include <type_traits>
#include <utility>

#include "clothoids/clothoids.hpp"
#include "clothoids/io.hpp"
#include "mex_curve_commands.hpp"
#include "mex_utils.hpp"

namespace {

  using clothoids::G2Solution;
  using clothoids::LoadResult;
  using clothoids::SplineResult;
  using clothoids::SplineTarget;

  // -- Helpers --------------------------------------------------------------------------------------------------------

  // Coordinates x, y of the points of prhs[i], prhs[i + 1].
  struct Points {
    std::span<const double> x;
    std::span<const double> y;
  };

  Points get_points(const mxArray *prhs[], int i) {
    const Points p{ get_array(prhs[i], "x"), get_array(prhs[i + 1], "y") };
    if (p.x.size() != p.y.size()) {
      raise("argument", "x and y must have the same number of elements");
    }
    return p;
  }

  // The state x, y, theta, kappa of prhs[i] .. prhs[i + 3]; end (0 or 1) is the suffix of the names in the messages.
  CurveState get_state(const mxArray *prhs[], int i, int end) {
    static constexpr const char *names[2][4] = { { "x0", "y0", "theta0", "kappa0" },
                                                 { "x1", "y1", "theta1", "kappa1" } };
    return { get_scalar(prhs[i], names[end][0]),
             get_scalar(prhs[i + 1], names[end][1]),
             get_scalar(prhs[i + 2], names[end][2]),
             get_scalar(prhs[i + 3], names[end][3]) };
  }

  SplineTarget get_target(const mxArray *a) {
    const ShortString name = get_string(a, "target");
    for (SplineTarget t : { SplineTarget::min_end_dkappa,
                            SplineTarget::min_end_lengths,
                            SplineTarget::min_length,
                            SplineTarget::min_kappa2,
                            SplineTarget::min_dkappa2,
                            SplineTarget::min_jerk2 }) {
      if (to_string(t) == name.view()) {
        return t;
      }
    }
    raise("argument",
          "unknown target '%s', the targets are min_end_dkappa, min_end_lengths, min_length, min_kappa2, "
          "min_dkappa2, min_jerk2",
          name.text);
  }

  // -- Construction ---------------------------------------------------------------------------------------------------

  void do_new(int nlhs, mxArray *plhs[], int nrhs, const mxArray *[]) {
    check_call(nlhs, nrhs, 1, 1, 1);
    plhs[0] = objects<ClothoidList>().add(ClothoidList());
  }

  void do_reserve(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 3, 3);
    ClothoidList &list = object<ClothoidList>(nrhs, prhs);
    check(list.reserve(get_integer(prhs[2], "n", 0)));
  }

  void do_push_back(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 5, 8);
    ClothoidList &list = object<ClothoidList>(nrhs, prhs);
    if (nrhs == 8) {
      check(list.push_back(get_curve(prhs, 2)));
    } else if (nrhs == 5) {
      const double kappa0 = get_scalar(prhs[2], "kappa0");
      const double dkappa = get_scalar(prhs[3], "dkappa");
      const double length = get_scalar(prhs[4], "L");
      require(length >= 0, "the length L must be >= 0");
      require(!list.empty(), "the list is empty");
      check(list.push_back(kappa0, dkappa, length));
    } else {
      raise_usage("wrong number of arguments");
    }
  }

  // list.push_back_list(other): the segments of another list (the handle of prhs[2]), or of this one.
  void do_push_back_list(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 3, 3);
    ClothoidList &list        = object<ClothoidList>(nrhs, prhs);
    const ClothoidList &other = objects<ClothoidList>().get(prhs[2]);
    check(list.push_back(other));
  }

  void do_push_back_G1(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 5, 8);
    ClothoidList &list = object<ClothoidList>(nrhs, prhs);
    if (nrhs == 8) {
      const double x0     = get_scalar(prhs[2], "x0");
      const double y0     = get_scalar(prhs[3], "y0");
      const double theta0 = get_scalar(prhs[4], "theta0");
      const double x1     = get_scalar(prhs[5], "x1");
      const double y1     = get_scalar(prhs[6], "y1");
      const double theta1 = get_scalar(prhs[7], "theta1");
      check(list.push_back_G1({ x0, y0, theta0 }, { x1, y1, theta1 }));
      return;
    }
    if (nrhs != 5) {
      raise_usage("wrong number of arguments");
    }
    const double x1     = get_scalar(prhs[2], "x1");
    const double y1     = get_scalar(prhs[3], "y1");
    const double theta1 = get_scalar(prhs[4], "theta1");
    require(!list.empty(), "the list is empty");
    check(list.push_back_G1({ x1, y1, theta1 }));
  }

  void do_push_back_segment(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 4, 4);
    ClothoidList &list = object<ClothoidList>(nrhs, prhs);
    const double x1    = get_scalar(prhs[2], "x1");
    const double y1    = get_scalar(prhs[3], "y1");
    require(!list.empty(), "the list is empty");
    check(list.push_back_segment({ x1, y1 }));
  }

  void do_push_back_biarc(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 5, 8);
    ClothoidList &list = object<ClothoidList>(nrhs, prhs);
    if (nrhs == 8) {
      const double x0     = get_scalar(prhs[2], "x0");
      const double y0     = get_scalar(prhs[3], "y0");
      const double theta0 = get_scalar(prhs[4], "theta0");
      const double x1     = get_scalar(prhs[5], "x1");
      const double y1     = get_scalar(prhs[6], "y1");
      const double theta1 = get_scalar(prhs[7], "theta1");
      check(list.push_back_biarc({ x0, y0, theta0 }, { x1, y1, theta1 }));
      return;
    }
    if (nrhs != 5) {
      raise_usage("wrong number of arguments");
    }
    const double x1     = get_scalar(prhs[2], "x1");
    const double y1     = get_scalar(prhs[3], "y1");
    const double theta1 = get_scalar(prhs[4], "theta1");
    require(!list.empty(), "the list is empty");
    check(list.push_back_biarc({ x1, y1, theta1 }));
  }

  // -- Builders through points ----------------------------------------------------------------------------------------

  void do_build_G1(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 4, 5);
    ClothoidList &list = object<ClothoidList>(nrhs, prhs);
    const Points p     = get_points(prhs, 2);
    if (nrhs == 4) {
      check(list.build_G1(p.x, p.y));
      return;
    }
    const std::span<const double> theta = get_array(prhs[4], "theta");
    if (theta.size() != p.x.size()) {
      raise("argument", "theta must have the same number of elements as x");
    }
    check(list.build_G1(p.x, p.y, theta));
  }

  void do_build_polyline(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 4, 4);
    ClothoidList &list = object<ClothoidList>(nrhs, prhs);
    const Points p     = get_points(prhs, 2);
    check(list.build_polyline(p.x, p.y));
  }

  // list.build_polyline_list(other, tol): the handle of another list in prhs[2].
  void do_build_polyline_list(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 4, 4);
    ClothoidList &list        = object<ClothoidList>(nrhs, prhs);
    const ClothoidList &other = objects<ClothoidList>().get(prhs[2]);
    require(&other != &list, "the list to approximate must be another one");
    check(list.build_polyline(other, get_scalar(prhs[3], "tolerance")));
  }

  // list.build_polyline_curve(x0, y0, theta0, kappa0, dkappa, L, tol).
  void do_build_polyline_curve(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 9, 9);
    ClothoidList &list = object<ClothoidList>(nrhs, prhs);
    check(list.build_polyline(get_curve(prhs, 2), get_scalar(prhs[8], "tolerance")));
  }

  void do_build_biarc_G1(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 4, 5);
    ClothoidList &list = object<ClothoidList>(nrhs, prhs);
    const Points p     = get_points(prhs, 2);
    if (nrhs == 4) {
      check(list.build_biarc_G1(p.x, p.y));
      return;
    }
    const std::span<const double> theta = get_array(prhs[4], "theta");
    if (theta.size() != p.x.size()) {
      raise("argument", "theta must have the same number of elements as x");
    }
    check(list.build_biarc_G1(p.x, p.y, theta));
  }

  void do_build_G2(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 6, 8);
    ClothoidList &list = object<ClothoidList>(nrhs, prhs);
    const Points p     = get_points(prhs, 2);
    if (nrhs == 6) {
      const double theta0 = get_scalar(prhs[4], "theta0");
      const double theta1 = get_scalar(prhs[5], "theta1");
      check(list.build_G2(p.x, p.y, theta0, theta1));
    } else if (nrhs == 8) {
      const double theta0 = get_scalar(prhs[4], "theta0");
      const double kappa0 = get_scalar(prhs[5], "kappa0");
      const double theta1 = get_scalar(prhs[6], "theta1");
      const double kappa1 = get_scalar(prhs[7], "kappa1");
      check(list.build_G2(p.x, p.y, { theta0, kappa0 }, { theta1, kappa1 }));
    } else {
      raise_usage("wrong number of arguments");
    }
  }

  void do_build_G2_cyclic(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 4, 4);
    ClothoidList &list = object<ClothoidList>(nrhs, prhs);
    const Points p     = get_points(prhs, 2);
    check(list.build_G2_cyclic(p.x, p.y));
  }

  void do_build_G2_optimal(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 5, 5);
    ClothoidList &list        = object<ClothoidList>(nrhs, prhs);
    const Points p            = get_points(prhs, 2);
    const SplineTarget target = get_target(prhs[4]);
    check(list.build_G2_optimal(p.x, p.y, target));
  }

  // -- Builders from the data at the breakpoints ----------------------------------------------------------------------

  // The array of prhs[i] with the number of elements of the abscissae s.
  std::span<const double> get_like(const mxArray *a, const char *name, std::size_t n) {
    const std::span<const double> v = get_array(a, name);
    if (v.size() != n) {
      raise("argument", "%s must have the same number of elements as s", name);
    }
    return v;
  }

  void do_build_from_curvature(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 7, 7);
    ClothoidList &list                  = object<ClothoidList>(nrhs, prhs);
    const double x0                     = get_scalar(prhs[2], "x0");
    const double y0                     = get_scalar(prhs[3], "y0");
    const double theta0                 = get_scalar(prhs[4], "theta0");
    const std::span<const double> s     = get_array(prhs[5], "s");
    const std::span<const double> kappa = get_like(prhs[6], "kappa", s.size());
    check(list.build_from_curvature({ x0, y0, theta0 }, s, kappa));
  }

  void do_build_from_nodes(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 7, 7);
    ClothoidList &list                  = object<ClothoidList>(nrhs, prhs);
    const std::span<const double> s     = get_array(prhs[4], "s");
    const std::span<const double> x     = get_like(prhs[2], "x", s.size());
    const std::span<const double> y     = get_like(prhs[3], "y", s.size());
    const std::span<const double> theta = get_like(prhs[5], "theta", s.size());
    const std::span<const double> kappa = get_like(prhs[6], "kappa", s.size());
    check(list.build_from_nodes(x, y, s, theta, kappa));
  }

  // -- G2 Hermite builders --------------------------------------------------------------------------------------------

  // Replaces the content of the list with a solution and returns its iterations.
  template <std::size_t N>
  void set_solution(mxArray *plhs[], ClothoidList &list, const G2Solution<N> &solution) {
    check(solution.status);
    list.clear();
    check(list.push_back(solution));
    plhs[0] = new_scalar(solution.iterations);
  }

  // build_G2_2clothoids, build_G2_CLC or build_G2_3clothoids between the states of prhs[2] .. prhs[5] and prhs[6] ..
  // prhs[9].
  template <auto Solve>
  void do_build_hermite(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 1, 10, 10);
    ClothoidList &list  = object<ClothoidList>(nrhs, prhs);
    const CurveState p0 = get_state(prhs, 2, 0);
    const CurveState p1 = get_state(prhs, 6, 1);
    set_solution(plhs, list, Solve(p0, p1, {}));
  }

  // list.build_biarc(x0, y0, theta0, x1, y1, theta1) and list.build_biarc_3P(x0, y0, x1, y1, x2, y2): the list of the
  // two arcs.
  template <auto Build>
  void do_build_biarc(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 8, 8);
    ClothoidList &list = object<ClothoidList>(nrhs, prhs);
    double a[6];
    for (int i = 0; i < 6; ++i) {
      a[i] = get_scalar(prhs[i + 2], "argument");
    }
    clothoids::BiarcResult r;
    if constexpr (std::is_invocable_v<decltype(Build), clothoids::Pose, clothoids::Pose>) {  // two poses
      r = Build({ a[0], a[1], a[2] }, { a[3], a[4], a[5] });
    } else {                                                                                 // three points
      r = Build({ a[0], a[1] }, { a[2], a[3] }, { a[4], a[5] });
    }
    check(r.status);
    list.clear();
    check(list.push_back(r));
  }

  // [code, gradient] = list.build_dubins(x0, y0, theta0, x1, y1, theta1, k_max): the list of the three segments, the
  // kind of the path (0 LSL .. 5 RLR, named by ClothoidList.m) and the derivatives of its length with respect to
  // theta0 and theta1.
  void do_build_dubins(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 2, 9, 9);
    ClothoidList &list = object<ClothoidList>(nrhs, prhs);
    double a[7];
    const char *names[] = { "x0", "y0", "theta0", "x1", "y1", "theta1", "k_max" };
    for (int i = 0; i < 7; ++i) {
      a[i] = get_scalar(prhs[i + 2], names[i]);
    }
    const clothoids::DubinsResult r = clothoids::build_dubins({ a[0], a[1], a[2] }, { a[3], a[4], a[5] }, a[6]);
    check(r.status);
    list.clear();
    check(list.push_back(r));
    plhs[0] = new_scalar(static_cast<double>(r.type));
    if (nlhs > 1) {
      double *g = nullptr;
      plhs[1]   = new_matrix(1, 2, g);
      g[0]      = r.derivatives.length.d_theta0;
      g[1]      = r.derivatives.length.d_theta1;
    }
  }

  // The search method of build_dubins_3p, by name.
  clothoids::Dubins3pMethod get_dubins_3p_method(const mxArray *a) {
    const ShortString method             = get_string(a, "method");
    constexpr std::string_view methods[] = {
      "sample", "pattern_search", "pattern_trichotomy", "pattern_search_bracket", "pattern_trichotomy_bracket",
      "ellipse"
    };
    const auto it = std::find(std::begin(methods), std::end(methods), method.view());
    if (it == std::end(methods)) {
      raise("argument",
            "unknown method '%s': one of sample, pattern_search, pattern_trichotomy, pattern_search_bracket, "
            "pattern_trichotomy_bracket, ellipse",
            method.text);
    }
    return static_cast<clothoids::Dubins3pMethod>(it - std::begin(methods));
  }

  // [codes, evaluations] = list.build_dubins_3p(xi, yi, thetai, xm, ym, xf, yf, thetaf, k_max [, method [, tol]]):
  // the list of the six segments, the kinds of the two paths (0 LSL .. 5 RLR) and the number of pairs computed.
  void do_build_dubins_3p(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 2, 11, 13);
    ClothoidList &list = object<ClothoidList>(nrhs, prhs);
    double a[9];
    const char *names[] = { "xi", "yi", "thetai", "xm", "ym", "xf", "yf", "thetaf", "k_max" };
    for (int i = 0; i < 9; ++i) {
      a[i] = get_scalar(prhs[i + 2], names[i]);
    }
    clothoids::Dubins3pOptions options;
    if (nrhs > 11) {
      options.method = get_dubins_3p_method(prhs[11]);
    }
    if (nrhs > 12) {
      options.tolerance = get_scalar(prhs[12], "tolerance");
    }
    const clothoids::Dubins3pResult r = clothoids::build_dubins_3p({ a[0], a[1], a[2] },
                                                                   { a[3], a[4] },
                                                                   { a[5], a[6], a[7] },
                                                                   a[8],
                                                                   options);
    check(r.status);
    list.clear();
    check(list.push_back(r));
    double *codes = nullptr;
    plhs[0]       = new_matrix(1, 2, codes);
    codes[0]      = static_cast<double>(r.paths[0].type);
    codes[1]      = static_cast<double>(r.paths[1].type);
    if (nlhs > 1) {
      plhs[1] = new_scalar(r.evaluations);
    }
  }

  // list.build_dubins_route(x, y, theta0, theta1, k_max [, method]): Dubins paths through the points, the angles at the
  // inner points found by a greedy search.
  void do_build_dubins_route(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 7, 8);
    ClothoidList &list  = object<ClothoidList>(nrhs, prhs);
    const Points p      = get_points(prhs, 2);
    const double theta0 = get_scalar(prhs[4], "theta0");
    const double theta1 = get_scalar(prhs[5], "theta1");
    const double k_max  = get_scalar(prhs[6], "k_max");
    clothoids::Dubins3pOptions options;
    if (nrhs > 7) {
      options.method = get_dubins_3p_method(prhs[7]);
    }
    check(list.build_dubins_route(p.x, p.y, theta0, theta1, k_max, options));
  }

  // [x, y, heading, backward] = list.reeds_shepp_pose(reverse, s): the vehicle after driving s along the Reeds-Shepp
  // path in the list, reverse(i) true for the segments driven backward.
  void do_reeds_shepp_pose(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 4, 4, 4);
    const ClothoidList &list = nonempty(object<ClothoidList>(nrhs, prhs));
    const auto reverse       = get_array(prhs[2], "reverse");
    const auto s             = get_array(prhs[3], "s");
    require(list.num_segments() <= 5 && reverse.size() == list.num_segments(),
            "reverse must have one value per segment of a Reeds-Shepp path (at most 5)");
    clothoids::ReedsSheppResult r;
    r.status = clothoids::Status::ok;
    r.count  = list.num_segments();
    for (std::size_t i = 0; i < r.count; ++i) {
      r.segments[i] = list.segment(i);
      r.reverse[i]  = reverse[i] != 0;
    }
    double *out[4]{};
    for (int k = 0; k < std::max(nlhs, 1); ++k) {
      plhs[k] = new_matrix_like(prhs[3], out[k]);
    }
    for (std::size_t i = 0; i < s.size(); ++i) {
      const clothoids::Pose q = r.pose(s[i]);
      const double v[4]       = { q.x, q.y, q.theta, r.backward(s[i]) ? 1.0 : 0.0 };
      for (int k = 0; k < std::max(nlhs, 1); ++k) {
        out[k][i] = v[k];
      }
    }
  }

  clothoids::ReedsSheppMethod get_reeds_shepp_method(const mxArray *a) {
    const ShortString m = get_string(a, "method");
    if (m.view() == "accelerated") {
      return clothoids::ReedsSheppMethod::accelerated;
    }
    if (m.view() != "exhaustive") {
      raise("argument", "unknown method '%s': accelerated or exhaustive", m.text);
    }
    return clothoids::ReedsSheppMethod::exhaustive;
  }

  // [kinds, reverse] = list.build_reeds_shepp(x0, y0, theta0, x1, y1, theta1, k_max [, method]): the list of the
  // segments, the kind of each one as a character code ('L', 'R', 'S') and 1 for those driven backward (ClothoidList.m
  // makes them a char row and a logical row).
  void do_build_reeds_shepp(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 2, 9, 10);
    ClothoidList &list = object<ClothoidList>(nrhs, prhs);
    double a[7];
    const char *names[] = { "x0", "y0", "theta0", "x1", "y1", "theta1", "k_max" };
    for (int i = 0; i < 7; ++i) {
      a[i] = get_scalar(prhs[i + 2], names[i]);
    }
    const auto method = nrhs > 9 ? get_reeds_shepp_method(prhs[9]) : clothoids::ReedsSheppMethod::accelerated;
    const clothoids::ReedsSheppResult r = clothoids::build_reeds_shepp({ a[0], a[1], a[2] },
                                                                       { a[3], a[4], a[5] },
                                                                       a[6],
                                                                       method);
    check(r.status);
    list.clear();
    check(list.push_back(r));
    double *kinds = nullptr;
    plhs[0]       = new_matrix(1, r.count, kinds);
    for (std::size_t i = 0; i < r.count; ++i) {
      kinds[i] = static_cast<double>(r.word[i]);
    }
    if (nlhs > 1) {
      double *back = nullptr;
      plhs[1]      = new_matrix(1, r.count, back);
      for (std::size_t i = 0; i < r.count; ++i) {
        back[i] = r.reverse[i] ? 1 : 0;
      }
    }
  }

  // [kinds, reverse] = list.build_reeds_shepp_to_point(x0, y0, theta0, x1, y1, k_max): as build_reeds_shepp, the final
  // heading free.
  void do_build_reeds_shepp_to_point(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 2, 8, 8);
    ClothoidList &list = object<ClothoidList>(nrhs, prhs);
    double a[6];
    const char *names[] = { "x0", "y0", "theta0", "x1", "y1", "k_max" };
    for (int i = 0; i < 6; ++i) {
      a[i] = get_scalar(prhs[i + 2], names[i]);
    }
    const clothoids::ReedsSheppResult r = clothoids::build_reeds_shepp_to_point({ a[0], a[1], a[2] },
                                                                                { a[3], a[4] },
                                                                                a[5]);
    check(r.status);
    list.clear();
    check(list.push_back(r));
    double *kinds = nullptr;
    plhs[0]       = new_matrix(1, r.count, kinds);
    for (std::size_t i = 0; i < r.count; ++i) {
      kinds[i] = static_cast<double>(r.word[i]);
    }
    if (nlhs > 1) {
      double *back = nullptr;
      plhs[1]      = new_matrix(1, r.count, back);
      for (std::size_t i = 0; i < r.count; ++i) {
        back[i] = r.reverse[i] ? 1 : 0;
      }
    }
  }

  // L = ClothoidList.reeds_shepp_length_to_point(x0, y0, theta0, x1, y1, k_max): x1 and y1 arrays of the same size.
  void do_reeds_shepp_length_to_point(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 1, 7, 7);
    const double x0                  = get_scalar(prhs[1], "x0");
    const double y0                  = get_scalar(prhs[2], "y0");
    const double theta0              = get_scalar(prhs[3], "theta0");
    const std::span<const double> x1 = get_array(prhs[4], "x1");
    const std::span<const double> y1 = get_array(prhs[5], "y1");
    const double k_max               = get_scalar(prhs[6], "k_max");
    if (y1.size() != x1.size()) {
      raise("argument", "x1 and y1 must have the same number of elements");
    }
    require(k_max > 0, "k_max must be > 0");
    double *L = nullptr;
    plhs[0]   = new_matrix_like(prhs[4], L);
    for (std::size_t i = 0; i < x1.size(); ++i) {
      L[i] = clothoids::reeds_shepp_length_to_point({ x0, y0, theta0 }, { x1[i], y1[i] }, k_max);
    }
  }

  // L = ClothoidList.reeds_shepp_length(x0, y0, theta0, x1, y1, theta1, k_max [, method]): x1, y1 and theta1 arrays
  // of the same size, the rest scalars; L has their size.
  void do_reeds_shepp_length(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 1, 8, 9);
    const double x0                   = get_scalar(prhs[1], "x0");
    const double y0                   = get_scalar(prhs[2], "y0");
    const double theta0               = get_scalar(prhs[3], "theta0");
    const std::span<const double> x1  = get_array(prhs[4], "x1");
    const std::span<const double> y1  = get_array(prhs[5], "y1");
    const std::span<const double> th1 = get_array(prhs[6], "theta1");
    const double k_max                = get_scalar(prhs[7], "k_max");
    const auto method = nrhs > 8 ? get_reeds_shepp_method(prhs[8]) : clothoids::ReedsSheppMethod::accelerated;
    if (y1.size() != x1.size() || th1.size() != x1.size()) {
      raise("argument", "x1, y1 and theta1 must have the same number of elements");
    }
    require(k_max > 0, "k_max must be > 0");
    double *L = nullptr;
    plhs[0]   = new_matrix_like(prhs[4], L);
    for (std::size_t i = 0; i < x1.size(); ++i) {
      L[i] = clothoids::reeds_shepp_length({ x0, y0, theta0 }, { x1[i], y1[i], th1[i] }, k_max, method);
    }
  }

  void do_build_G2_3clothoids_fixed_length(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 1, 12, 12);
    ClothoidList &list   = object<ClothoidList>(nrhs, prhs);
    const double length0 = get_scalar(prhs[2], "L0");
    const CurveState p0  = get_state(prhs, 3, 0);
    const double length1 = get_scalar(prhs[7], "L1");
    const CurveState p1  = get_state(prhs, 8, 1);
    set_solution(plhs, list, clothoids::build_G2_3clothoids_fixed_length(length0, p0, length1, p1));
  }

  // -- Segments -------------------------------------------------------------------------------------------------------

  void do_get(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 6, 3, 3);
    const ClothoidList &list = object<ClothoidList>(nrhs, prhs);
    const std::size_t i      = get_integer(prhs[2], "i", 1);
    if (i > list.num_segments()) {
      raise("argument", "i = %zu is larger than the number of segments, %zu", i, list.num_segments());
    }
    const ClothoidCurve &c = list.segment(i - 1);
    const double pars[]    = { c.x_begin(), c.y_begin(), c.theta_begin(), c.kappa_begin(), c.dkappa(), c.length() };
    set_values(nlhs, plhs, pars);
  }

  void do_segments(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 1, 2, 2);
    const std::span<const ClothoidCurve> segments = object<ClothoidList>(nrhs, prhs).segments();
    const std::size_t n                           = segments.size();
    double *p                                     = nullptr;
    plhs[0]                                       = new_matrix(n, 6, p);
    for (std::size_t i = 0; i < n; ++i) {
      const ClothoidCurve &c = segments[i];
      p[i]                   = c.x_begin();
      p[i + n]               = c.y_begin();
      p[i + 2 * n]           = c.theta_begin();
      p[i + 3 * n]           = c.kappa_begin();
      p[i + 4 * n]           = c.dkappa();
      p[i + 5 * n]           = c.length();
    }
  }

  void do_abscissae(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 1, 2, 2);
    const std::span<const double> s = object<ClothoidList>(nrhs, prhs).abscissae();
    set_values(1, plhs, s);
  }

  void do_find_segment(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 1, 3, 3);
    const ClothoidList &list = nonempty(object<ClothoidList>(nrhs, prhs));
    const Abscissae s(nrhs, prhs, 2);
    double *index = nullptr;
    plhs[0]       = s.new_output(index);
    for (std::size_t k = 0; k < s.size(); ++k) {
      index[k] = static_cast<double>(list.find_segment(s.s(k)) + 1);
    }
  }

  // -- Closure --------------------------------------------------------------------------------------------------------

  // [dx, dy, dtheta, dkappa] = list.joint_gaps(): columns, one row per segment, the last one the gap that closes the
  // list; a single output is the num_segments x 4 matrix.
  void do_joint_gaps(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 4, 2, 2);
    const ClothoidList &list = nonempty(object<ClothoidList>(nrhs, prhs));
    const std::size_t n      = list.num_segments();
    double *col[4]{};
    if (nlhs <= 1) {
      plhs[0] = new_matrix(n, 4, col[0]);
      for (std::size_t k = 1; k < 4; ++k) {
        col[k] = col[0] + k * n;
      }
    } else {
      for (int k = 0; k < nlhs; ++k) {
        plhs[k] = new_matrix(n, 1, col[k]);
      }
    }
    for (std::size_t i = 0; i < n; ++i) {
      const clothoids::JointGap g = list.joint_gap(i);
      const double v[4]           = { g.x, g.y, g.theta, g.kappa };
      for (std::size_t k = 0; k < 4; ++k) {
        if (col[k] != nullptr) {
          col[k][i] = v[k];
        }
      }
    }
  }

  // [dx, dy, dtheta, dkappa] = list.max_joint_gap(): the largest absolute jumps at the joints, and where a closed list
  // closes.
  void do_max_joint_gap(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 4, 2, 2);
    const clothoids::JointGap g = object<ClothoidList>(nrhs, prhs).max_joint_gap();
    const double values[]       = { g.x, g.y, g.theta, g.kappa };
    set_values(nlhs, plhs, values);
  }

  // [dx, dy, dtheta, dkappa] = list.closing_gap(): the jumps from the end of the list to its start.
  void do_closing_gap(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 4, 2, 2);
    const clothoids::JointGap g = nonempty(object<ClothoidList>(nrhs, prhs)).closing_gap();
    const double values[]       = { g.x, g.y, g.theta, g.kappa };
    set_values(nlhs, plhs, values);
  }

  void do_make_closed(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 2, 2);
    object<ClothoidList>(nrhs, prhs).make_closed();
  }

  void do_make_open(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 2, 2);
    object<ClothoidList>(nrhs, prhs).make_open();
  }

  void do_is_closed(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 1, 2, 2);
    plhs[0] = mxCreateLogicalScalar(object<ClothoidList>(nrhs, prhs).is_closed());
  }

  // -- Transformations ------------------------------------------------------------------------------------------------

  void do_change_origin(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 4, 4);
    ClothoidList &list = object<ClothoidList>(nrhs, prhs);
    const double x0    = get_scalar(prhs[2], "x0");
    const double y0    = get_scalar(prhs[3], "y0");
    list.change_origin(x0, y0);
  }

  void do_trim(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 4, 4);
    ClothoidList &list = object<ClothoidList>(nrhs, prhs);
    require(!list.empty(), "the list is empty");
    const double s_begin = get_scalar(prhs[2], "s_begin");
    const double s_end   = get_scalar(prhs[3], "s_end");
    require(s_begin <= s_end || list.is_closed(), "s_begin must be <= s_end on an open list");
    check(list.trim(s_begin, s_end));
  }

  // -- Files ----------------------------------------------------------------------------------------------------------
  // The streams and the lists are destroyed before an error is raised: mexErrMsgIdAndTxt does not unwind the stack.

  struct FileName {
    char text[4096]{};
  };

  FileName get_file_name(const mxArray *a) {
    if (!mxIsChar(a)) {
      raise("argument", "the file name must be a char array");
    }
    FileName f;
    if (mxGetString(a, f.text, sizeof(f.text)) != 0) {
      raise("argument", "the file name is too long");
    }
    return f;
  }

  template <auto Write>
  void do_write_file(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 3, 3);
    const ClothoidList &list = object<ClothoidList>(nrhs, prhs);
    const FileName file      = get_file_name(prhs[2]);
    const Status st          = [&] {
      std::ofstream out(file.text, std::ios::binary);
      if (!out) {
        return Status::io_error;
      }
      const Status s = Write(out, list);
      out.close();
      return s != Status::ok ? s : (out ? Status::ok : Status::io_error);
    }();
    check(st);
  }

  // Reads into a new list, which replaces the content of the object only on success.
  template <class Read>
  void read_file(int nrhs, const mxArray *prhs[], Read &&read) {
    ClothoidList &list  = object<ClothoidList>(nrhs, prhs);
    const FileName file = get_file_name(prhs[2]);
    const LoadResult r  = [&] {
      std::ifstream in(file.text, std::ios::binary);
      if (!in) {
        return LoadResult{ Status::io_error, 0 };
      }
      ClothoidList loaded;
      const LoadResult res = read(in, loaded);
      if (res.ok()) {
        list = std::move(loaded);
      }
      return res;
    }();
    if (!r.ok() && r.line > 0) {
      const std::string_view name = clothoids::to_string(r.status);
      raise(name, "failed with status %.*s at line %zu", static_cast<int>(name.size()), name.data(), r.line);
    }
    check(r.status);
  }

  void do_load(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 3, 4);
    const double tolerance = nrhs > 3 ? get_scalar(prhs[3], "tol") : clothoids::LoadOptions{}.tolerance;
    read_file(nrhs, prhs, [&](std::istream &in, ClothoidList &L) {
      return clothoids::load(in, L, clothoids::LoadOptions{ tolerance });
    });
  }

  void do_import_table(int nlhs, mxArray *[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 0, 3, 3);
    read_file(nrhs, prhs, [](std::istream &in, ClothoidList &L) {
      return clothoids::import_table(in, L);
    });
  }

  // -- Spline angles --------------------------------------------------------------------------------------------------

  // Angles at the points of prhs[1], prhs[2] computed by solve(points, theta, workspace, options), and the
  // iterations; guess (or nullptr), one angle per point, is a warm start.
  template <typename Solver>
  void spline_angles(int nlhs, mxArray *plhs[], const mxArray *prhs[], const mxArray *guess, Solver solve) {
    const Points p = get_points(prhs, 1);
    double *theta  = nullptr;
    plhs[0]        = new_matrix_like(prhs[1], theta);
    clothoids::SplineOptions options;
    if (guess != nullptr) {
      const std::span<const double> g = get_array(guess, "guess");
      require(g.size() == p.x.size(), "the guess must have one angle per point");
      std::copy(g.begin(), g.end(), theta);
      options.warm_start = true;
    }
    const std::size_t n = clothoids::spline_workspace_size(p.x.size());
    // released by MATLAB when an error is raised
    auto *workspace      = static_cast<double *>(mxMalloc((n > 0 ? n : 1) * sizeof(double)));
    const SplineResult r = solve(p, std::span<double>(theta, p.x.size()), std::span<double>(workspace, n), options);
    mxFree(workspace);
    check(r.status);
    if (nlhs > 1) {
      plhs[1] = new_scalar(r.iterations);
    }
  }

  void do_spline_angles_G2(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 2, 5, 6);
    const double theta0 = get_scalar(prhs[3], "theta0");
    const double theta1 = get_scalar(prhs[4], "theta1");
    spline_angles(nlhs,
                  plhs,
                  prhs,
                  nrhs > 5 ? prhs[5] : nullptr,
                  [=](const Points &p, std::span<double> theta, std::span<double> ws, const auto &opt) {
                    return clothoids::spline_angles_G2(p.x, p.y, theta0, theta1, theta, ws, opt);
                  });
  }

  void do_spline_angles_G2_cyclic(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 2, 3, 4);
    spline_angles(nlhs,
                  plhs,
                  prhs,
                  nrhs > 3 ? prhs[3] : nullptr,
                  [](const Points &p, std::span<double> theta, std::span<double> ws, const auto &opt) {
                    return clothoids::spline_angles_G2_cyclic(p.x, p.y, theta, ws, opt);
                  });
  }

  void do_spline_angles_G2_optimal(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 2, 4, 5);
    const SplineTarget target = get_target(prhs[3]);
    spline_angles(nlhs,
                  plhs,
                  prhs,
                  nrhs > 4 ? prhs[4] : nullptr,
                  [=](const Points &p, std::span<double> theta, std::span<double> ws, const auto &opt) {
                    return clothoids::spline_angles_G2_optimal(p.x, p.y, target, theta, ws, opt);
                  });
  }

  void do_guess_spline_angles(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 1, 3, 3);
    const Points p = get_points(prhs, 1);
    require(p.x.size() >= 2, "at least 2 points are needed");
    double *theta = nullptr;
    plhs[0]       = new_matrix_like(prhs[1], theta);
    clothoids::guess_spline_angles(p.x, p.y, std::span<double>(theta, p.x.size()));
  }

  // [dx, dy, dtheta] = spline_adjoint_G2(x, y, theta, G): G is (n - 1) x 4, one row per segment with the derivatives
  // of J with respect to the length, kappa0, dkappa and kappa1; dtheta = [d/dtheta0, d/dtheta1].
  // [dx, dy, dtheta] of one of the spline adjoints: x, y, theta, G in prhs[1..4], G (n - 1) x 4 with one row per
  // segment.
  template <typename Adjoint>
  void spline_adjoint(int nlhs, mxArray *plhs[], const mxArray *prhs[], Adjoint adjoint) {
    const Points p                   = get_points(prhs, 1);
    const std::span<const double> th = get_array(prhs[3], "theta");
    const std::span<const double> G  = get_array(prhs[4], "G");
    const std::size_t n              = p.x.size();
    require(n >= 2, "at least 2 points are needed");
    require(th.size() == n, "theta must have one angle per point");
    require(mxGetM(prhs[4]) == n - 1 && mxGetN(prhs[4]) == 4, "G must be (n - 1) x 4");
    const std::size_t nw = clothoids::spline_workspace_size(n);
    // released by MATLAB when an error is raised; the workspace also holds dy when it is not returned
    auto *workspace = static_cast<double *>(mxMalloc((nw + n) * sizeof(double)));
    auto *gradient  = static_cast<clothoids::SegmentGradient *>(mxMalloc((n - 1) * sizeof(clothoids::SegmentGradient)));
    for (std::size_t j = 0; j + 1 < n; ++j) {
      gradient[j] = { G[j], G[j + (n - 1)], G[j + 2 * (n - 1)], G[j + 3 * (n - 1)] };
    }
    double *dx = nullptr;
    double *dy = workspace + nw;
    plhs[0]    = new_matrix_like(prhs[1], dx);
    if (nlhs > 1) {
      plhs[1] = new_matrix_like(prhs[1], dy);
    }
    const clothoids::SplineAdjointResult r = adjoint(p,
                                                     th,
                                                     std::span<const clothoids::SegmentGradient>(gradient, n - 1),
                                                     std::span<double>(dx, n),
                                                     std::span<double>(dy, n),
                                                     std::span<double>(workspace, nw));
    mxFree(gradient);
    mxFree(workspace);
    check(r.status);
    if (nlhs > 2) {
      double *dt = nullptr;
      plhs[2]    = new_matrix(1, 2, dt);
      dt[0]      = r.d_theta_init;
      dt[1]      = r.d_theta_end;
    }
  }

  void do_spline_adjoint_G2(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 3, 5, 5);
    spline_adjoint(nlhs, plhs, prhs, [](const Points &p, auto th, auto g, auto dx, auto dy, auto ws) {
      return clothoids::spline_adjoint_G2(p.x, p.y, th, g, dx, dy, ws);
    });
  }

  void do_spline_adjoint_G2_cyclic(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 2, 5, 5);
    spline_adjoint(nlhs, plhs, prhs, [](const Points &p, auto th, auto g, auto dx, auto dy, auto ws) {
      return clothoids::spline_adjoint_G2_cyclic(p.x, p.y, th, g, dx, dy, ws);
    });
  }

  // -- Closest point in a range --------------------------------------------------------------------------------------

  void do_closest_point_in_range(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 7, 6, 8);
    const ClothoidList &list = nonempty(object<ClothoidList>(nrhs, prhs));
    const std::size_t first  = get_integer(prhs[4], "first", 1) - 1;
    const std::size_t last   = get_integer(prhs[5], "last", 1) - 1;
    require(first < list.num_segments() && last < list.num_segments(), "the segments must be in 1..num_segments()");
    require(first <= last || list.is_closed(), "first must be <= last on an open list");
    const QueryPoints q(nrhs, prhs, 2, 6);
    set_closest_points(nlhs, plhs, q, true, [&](double qx, double qy, double offset) {
      return list.closest_point_in_range(qx, qy, first, last, offset);
    });
  }

  void do_closest_point_in_s_range(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
    check_call(nlhs, nrhs, 7, 6, 8);
    const ClothoidList &list = nonempty(object<ClothoidList>(nrhs, prhs));
    const double s_begin     = get_scalar(prhs[4], "s_begin");
    const double s_end       = get_scalar(prhs[5], "s_end");
    require(s_begin <= s_end || list.is_closed(), "s_begin must be <= s_end on an open list");
    const QueryPoints q(nrhs, prhs, 2, 6);
    set_closest_points(nlhs, plhs, q, true, [&](double qx, double qy, double offset) {
      return list.closest_point_in_s_range(qx, qy, s_begin, s_end, offset);
    });
  }

  // -- Table ----------------------------------------------------------------------------------------------------------

  using L = ClothoidList;

  constexpr Command commands[] = {
    { "new", do_new, "list = ClothoidList()" },
    { "reserve", do_reserve, "list.reserve(n)" },
    { "push_back",
      do_push_back,
      "list.push_back(C), list.push_back(x0, y0, theta0, kappa0, dkappa, L) or list.push_back(kappa0, dkappa, L)" },
    { "push_back_list", do_push_back_list, "list.push_back(other_list)" },
    { "push_back_G1",
      do_push_back_G1,
      "list.push_back_G1({ x1, y1, theta1 }) or list.push_back_G1({ x0, y0, theta0 }, { x1, y1, theta1 })" },
    { "push_back_segment", do_push_back_segment, "list.push_back_segment({ x1, y1 })" },
    { "push_back_biarc",
      do_push_back_biarc,
      "list.push_back_biarc({ x1, y1, theta1 }) or list.push_back_biarc({ x0, y0, theta0 }, { x1, y1, theta1 })" },
    { "build_from_curvature", do_build_from_curvature, "list.build_from_curvature({ x0, y0, theta0 }, s, kappa)" },
    { "build_from_nodes", do_build_from_nodes, "list.build_from_nodes(x, y, s, theta, kappa)" },
    { "build_G1", do_build_G1, "list.build_G1(x, y [, theta])" },
    { "build_biarc_G1", do_build_biarc_G1, "list.build_biarc_G1(x, y [, theta])" },
    { "build_polyline", do_build_polyline, "list.build_polyline(x, y)" },
    { "build_polyline_list", do_build_polyline_list, "list.build_polyline(other, tol)" },
    { "build_polyline_curve", do_build_polyline_curve, "list.build_polyline(C, tol)" },
    { "build_biarc", do_build_biarc<clothoids::build_biarc>, "list.build_biarc(x0, y0, theta0, x1, y1, theta1)" },
    { "build_biarc_3P", do_build_biarc<clothoids::build_biarc_3P>, "list.build_biarc_3P(x0, y0, x1, y1, x2, y2)" },
    { "build_dubins", do_build_dubins, "[type, gradient] = list.build_dubins(x0, y0, theta0, x1, y1, theta1, k_max)" },
    { "build_reeds_shepp",
      do_build_reeds_shepp,
      "[word, reverse] = list.build_reeds_shepp(x0, y0, theta0, x1, y1, theta1, k_max [, method])" },
    { "reeds_shepp_length",
      do_reeds_shepp_length,
      "L = ClothoidList.reeds_shepp_length(x0, y0, theta0, x1, y1, theta1, k_max [, method])" },
    { "build_reeds_shepp_to_point",
      do_build_reeds_shepp_to_point,
      "[word, reverse] = list.build_reeds_shepp_to_point(x0, y0, theta0, x1, y1, k_max)" },
    { "reeds_shepp_length_to_point",
      do_reeds_shepp_length_to_point,
      "L = ClothoidList.reeds_shepp_length_to_point(x0, y0, theta0, x1, y1, k_max)" },
    { "build_dubins_3p",
      do_build_dubins_3p,
      "[types, evaluations] = list.build_dubins_3p(xi, yi, thetai, xm, ym, xf, yf, thetaf, k_max [, method [, tol]])" },
    { "build_dubins_route", do_build_dubins_route, "list.build_dubins_route(x, y, theta0, theta1, k_max [, method])" },
    { "reeds_shepp_pose", do_reeds_shepp_pose, "[x, y, heading, backward] = list.reeds_shepp_pose(reverse, s)" },
    { "build_G2",
      do_build_G2,
      "list.build_G2(x, y, theta0, theta1) or list.build_G2(x, y, theta0, kappa0, theta1, kappa1)" },
    { "build_G2_cyclic", do_build_G2_cyclic, "list.build_G2_cyclic(x, y)" },
    { "build_G2_optimal", do_build_G2_optimal, "list.build_G2_optimal(x, y, target)" },
    { "build_G2_2clothoids",
      do_build_hermite<clothoids::build_G2_2clothoids>,
      "iter = list.build_G2_2clothoids(x0, y0, theta0, kappa0, x1, y1, theta1, kappa1)" },
    { "build_G2_CLC",
      do_build_hermite<clothoids::build_G2_CLC>,
      "iter = list.build_G2_CLC(x0, y0, theta0, kappa0, x1, y1, theta1, kappa1)" },
    { "build_G2_3clothoids",
      do_build_hermite<clothoids::build_G2_3clothoids>,
      "iter = list.build_G2_3clothoids(x0, y0, theta0, kappa0, x1, y1, theta1, kappa1)" },
    { "build_G2_3clothoids_fixed_length",
      do_build_G2_3clothoids_fixed_length,
      "iter = list.build_G2_3clothoids_fixed_length(L0, x0, y0, theta0, kappa0, L1, x1, y1, theta1, kappa1)" },
    { "num_segments", do_value<L, &L::num_segments, false>, "n = list.num_segments()" },
    { "get", do_get, "C = list.get(i) or [x0, y0, theta0, kappa0, dkappa, L] = list.get(i)" },
    { "segments", do_segments, "P = list.segments()" },
    { "abscissae", do_abscissae, "s = list.abscissae()" },
    { "find_segment", do_find_segment, "i = list.find_segment(s)" },
    { "make_closed", do_make_closed, "list.make_closed()" },
    { "make_open", do_make_open, "list.make_open()" },
    { "is_closed", do_is_closed, "closed = list.is_closed()" },
    { "joint_gaps", do_joint_gaps, "[dx, dy, dtheta, dkappa] = list.joint_gaps()" },
    { "max_joint_gap", do_max_joint_gap, "[dx, dy, dtheta, dkappa] = list.max_joint_gap()" },
    { "closing_gap", do_closing_gap, "[dx, dy, dtheta, dkappa] = list.closing_gap()" },
    { "change_origin", do_change_origin, "list.change_origin(x0, y0)" },
    { "trim", do_trim, "list.trim(s_begin, s_end)" },
    { "save",
      do_write_file<[](std::ostream &o, const ClothoidList &l) {
        return clothoids::save(o, l);
      }>,
      "list.save(filename)" },
    { "load", do_load, "list.load(filename [, tol])" },
    { "export_table",
      do_write_file<[](std::ostream &o, const ClothoidList &l) {
        return clothoids::export_table(o, l);
      }>,
      "list.export_table(filename)" },
    { "import_table", do_import_table, "list.import_table(filename)" },
    { "closest_point_in_range",
      do_closest_point_in_range,
      "[x, y, s, t, iflag, dst, segment] = list.closest_point_in_range(qx, qy, first, last [, offset [, 'ISO' or "
      "'SAE']])" },
    { "closest_point_in_s_range",
      do_closest_point_in_s_range,
      "[x, y, s, t, iflag, dst, segment] = list.closest_point_in_s_range(qx, qy, s_begin, s_end [, offset [, 'ISO' "
      "or 'SAE']])" },
    { "spline_angles_G2",
      do_spline_angles_G2,
      "[theta, iter] = ClothoidList.spline_angles_G2(x, y, theta0, theta1[, guess])" },
    { "spline_angles_G2_cyclic",
      do_spline_angles_G2_cyclic,
      "[theta, iter] = ClothoidList.spline_angles_G2_cyclic(x, y[, guess])" },
    { "spline_angles_G2_optimal",
      do_spline_angles_G2_optimal,
      "[theta, iter] = ClothoidList.spline_angles_G2_optimal(x, y, target[, guess])" },
    { "spline_adjoint_G2", do_spline_adjoint_G2, "[dx, dy, dtheta] = ClothoidList.spline_adjoint_G2(x, y, theta, G)" },
    { "spline_adjoint_G2_cyclic",
      do_spline_adjoint_G2_cyclic,
      "[dx, dy] = ClothoidList.spline_adjoint_G2_cyclic(x, y, theta, G)" },
    { "guess_spline_angles", do_guess_spline_angles, "theta = ClothoidList.guess_spline_angles(x, y)" },
  };

}  // namespace

extern "C" void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
  dispatch("ClothoidList", { commands, curve_commands<ClothoidList> }, nlhs, plhs, nrhs, prhs);
}
