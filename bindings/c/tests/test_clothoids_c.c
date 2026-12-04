/* Calls the C interface through dlopen/dlsym, as a foreign function interface (Maple's define_external) does. */

#include <dlfcn.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "clothoids_c.h"

static int failures = 0;

static void check(int ok, const char *what) {
  if (!ok) {
    printf("FAILED: %s\n", what);
    ++failures;
  }
}

static int near(double a, double b, double tol) {
  return fabs(a - b) <= tol;
}

typedef const char *(*status_name_fn)(int);
typedef const char *(*version_fn)(void);
typedef int (*fresnel_fn)(double, double *);
typedef int (*g1_fn)(const double *, const double *, double *);
typedef int (*g1_d_fn)(const double *, const double *, double *, double *, double *);
typedef int (*g1_dd_fn)(const double *, const double *, double *, double *, double *);
typedef int (*g2_fn)(const double *, const double *, double *);
typedef int (*angles_fn)(int, const double *, const double *, double, double, double *);
typedef int (
    *adjoint_fn)(int, const double *, const double *, const double *, const double *, double *, double *, double *);
typedef int (
    *adjoint_cyclic_fn)(int, const double *, const double *, const double *, const double *, double *, double *);
typedef int (*angles_cyclic_fn)(int, const double *, const double *, double *);
typedef int (*angles_optimal_fn)(int, const double *, const double *, int, double *);
typedef int (*list_g2_fn)(int, const double *, const double *, double, double, int, double *, int *);
typedef int (*list_g2k_fn)(int, const double *, const double *, const double *, const double *, int, double *, int *);
typedef int (*list_g1_fn)(int, const double *, const double *, const double *, int, double *, int *);
typedef int (*list_g1_guess_fn)(int, const double *, const double *, int, double *, int *);
typedef int (
    *list_eval_fn)(int, const double *, int, int, const double *, double, double *, double *, double *, double *);
typedef int (*closest_fn)(const double *, int, const double *, const double *, double, int, double *);
typedef int (*list_closest_fn)(int, const double *, int, int, const double *, const double *, double, int, double *);
typedef int (*list_closest_range_fn)(int,
                                     const double *,
                                     int,
                                     int,
                                     int,
                                     int,
                                     const double *,
                                     const double *,
                                     double,
                                     int,
                                     double *);
typedef int (*list_closest_s_range_fn)(int,
                                       const double *,
                                       int,
                                       double,
                                       double,
                                       int,
                                       const double *,
                                       const double *,
                                       double,
                                       int,
                                       double *);

typedef int (*intersect_fn)(const double *, const double *, double, double, int, int, double *, int *);
typedef int (
    *list_intersect_fn)(int, const double *, int, int, const double *, int, double, double, int, int, double *, int *);
typedef int (*collision_fn)(const double *, const double *, double, double, int, int *);
typedef int (*list_collision_fn)(int, const double *, int, int, const double *, int, double, double, int, int *);
typedef int (
    *list_collision_hint_fn)(int, const double *, int, int, const double *, int, double, double, int, int *, int *);
typedef int (*list_save_fn)(const char *, int, const double *);
typedef int (*list_load_fn)(const char *, double, int, double *, int *, int *);
typedef int (*list_import_fn)(const char *, int, double *, int *, int *);
typedef int (*list_from_curvature_fn)(const double *, int, const double *, const double *, int, double *, int *);
typedef int (*list_from_nodes_fn)(int,
                                  const double *,
                                  const double *,
                                  const double *,
                                  const double *,
                                  const double *,
                                  int,
                                  double *,
                                  int *);
typedef int (*list_trim_fn)(int, const double *, int, double, double, int, double *, int *);
typedef int (*list_joint_gaps_fn)(int, const double *, double *);
typedef int (*list_length_fn)(int, const double *, double, int, double *);
typedef int (*list_sample_fn)(int, const double *, double, int, double, double, int, double *, int *);
typedef int (*segment_fn)(const double *, const double *, double *);
typedef int (*arc_g1_fn)(const double *, const double *, double *);
typedef int (*three_points_fn)(const double *, const double *, const double *, double *);
typedef int (*list_polyline_approx_fn)(int, const double *, double, int, double *, int *);
typedef int (*reeds_shepp_fn)(const double *, const double *, double, int, double *, int *, int *);
typedef int (
    *reeds_shepp_length_fn)(const double *, int, const double *, const double *, const double *, double, int, double *);
typedef int (*reeds_shepp_to_point_fn)(const double *, const double *, double, double *, int *, int *);
typedef int (*reeds_shepp_length_to_point_fn)(const double *, int, const double *, const double *, double, double *);
typedef int (*dubins_fn)(const double *, const double *, double, double *, int *, double *);
typedef int (*dubins_route_fn)(int, const double *, const double *, double, double, double, int, int, double *, int *);
typedef int (*reeds_shepp_pose_fn)(int, const double *, const int *, double, double *, int *);
typedef int (
    *dubins_3p_fn)(const double *, const double *, const double *, double, int, double, double *, int *, int *);

/* ISO C does not allow converting the void * of dlsym to a function pointer: copy the bits instead (POSIX guarantees
   they are the same). */
#define LOAD(var, name)                          \
  do {                                           \
    void *p_ = dlsym(lib, name);                 \
    if (p_ == NULL) {                            \
      printf("FAILED: %s not exported\n", name); \
      ++failures;                                \
    }                                            \
    memcpy(&(var), &p_, sizeof(var));            \
  } while (0)

int main(int argc, char **argv) {
  if (argc != 2) {
    printf("usage: %s <path of the clothoids_c library>\n", argv[0]);
    return 1;
  }
  void *lib = dlopen(argv[1], RTLD_NOW | RTLD_LOCAL);
  if (lib == NULL) {
    printf("FAILED: dlopen: %s\n", dlerror());
    return 1;
  }
  status_name_fn status_name;
  version_fn version;
  fresnel_fn fresnel;
  g1_fn g1;
  g1_d_fn g1_d;
  g1_dd_fn g1_dd;
  g2_fn g2_3arc;
  angles_fn angles, angles_warm;
  adjoint_fn adjoint;
  adjoint_cyclic_fn adjoint_cyclic;
  angles_cyclic_fn cyclic, cyclic_warm;
  angles_optimal_fn optimal;
  list_g1_fn list_g1;
  list_g1_guess_fn list_g1g;
  segment_fn segment;
  arc_g1_fn arc_g1;
  three_points_fn arc_3p, biarc_3p;
  g1_fn biarc;
  list_g1_fn list_biarc;
  list_g1_guess_fn list_biarc_guess;
  dubins_fn dubins;
  reeds_shepp_fn reeds_shepp;
  reeds_shepp_length_fn reeds_shepp_length;
  reeds_shepp_to_point_fn reeds_shepp_to_point;
  reeds_shepp_length_to_point_fn reeds_shepp_length_to_point;
  list_g1_guess_fn list_polyline;
  list_polyline_approx_fn list_polyline_approx;
  dubins_3p_fn dubins_3p;
  dubins_route_fn dubins_route;
  reeds_shepp_pose_fn reeds_shepp_pose;
  list_g2_fn list_g2;
  list_g2k_fn list_g2k;
  list_eval_fn list_eval;
  closest_fn closest;
  list_closest_fn list_closest;
  list_closest_range_fn list_closest_range;
  list_closest_s_range_fn list_closest_s_range;
  intersect_fn intersect;
  list_intersect_fn list_intersect;
  collision_fn collision;
  list_collision_fn list_collision;
  list_collision_hint_fn list_collision_hint;
  list_save_fn list_save, list_export;
  list_load_fn list_load;
  list_import_fn list_import;
  list_from_curvature_fn from_curvature;
  list_from_nodes_fn from_nodes;
  list_trim_fn list_trim;
  list_joint_gaps_fn joint_gaps;
  list_length_fn list_length, list_box;
  list_sample_fn list_sample;
  LOAD(status_name, "clothoids_status_name");
  LOAD(version, "clothoids_version");
  LOAD(fresnel, "clothoids_fresnel_cs");
  LOAD(g1, "clothoids_build_G1");
  LOAD(g1_d, "clothoids_build_G1_D");
  LOAD(g1_dd, "clothoids_build_G1_DD");
  LOAD(intersect, "clothoids_intersect");
  LOAD(list_intersect, "clothoids_list_intersect");
  LOAD(collision, "clothoids_collision");
  LOAD(list_collision, "clothoids_list_collision");
  LOAD(list_collision_hint, "clothoids_list_collision_hint");
  LOAD(list_save, "clothoids_list_save");
  LOAD(list_load, "clothoids_list_load");
  LOAD(list_export, "clothoids_list_export_table");
  LOAD(list_import, "clothoids_list_import_table");
  LOAD(from_curvature, "clothoids_list_build_from_curvature");
  LOAD(from_nodes, "clothoids_list_build_from_nodes");
  LOAD(list_trim, "clothoids_list_trim");
  LOAD(joint_gaps, "clothoids_list_joint_gaps");
  LOAD(list_length, "clothoids_list_length");
  LOAD(list_box, "clothoids_list_bounding_box");
  LOAD(list_sample, "clothoids_list_sample");
  LOAD(g2_3arc, "clothoids_build_G2_3clothoids");
  LOAD(angles, "clothoids_spline_angles");
  LOAD(angles_warm, "clothoids_spline_angles_warm");
  LOAD(cyclic_warm, "clothoids_spline_angles_cyclic_warm");
  LOAD(adjoint, "clothoids_spline_adjoint");
  LOAD(adjoint_cyclic, "clothoids_spline_adjoint_cyclic");
  LOAD(cyclic, "clothoids_spline_angles_cyclic");
  LOAD(optimal, "clothoids_spline_angles_optimal");
  LOAD(segment, "clothoids_build_segment");
  LOAD(arc_g1, "clothoids_build_arc_G1");
  LOAD(arc_3p, "clothoids_build_arc_3P");
  LOAD(biarc, "clothoids_build_biarc");
  LOAD(biarc_3p, "clothoids_build_biarc_3P");
  LOAD(list_biarc, "clothoids_list_build_biarc_G1");
  LOAD(list_biarc_guess, "clothoids_list_build_biarc_G1_guess");
  LOAD(dubins, "clothoids_build_dubins");
  LOAD(reeds_shepp, "clothoids_build_reeds_shepp");
  LOAD(reeds_shepp_length, "clothoids_reeds_shepp_length");
  LOAD(reeds_shepp_to_point, "clothoids_build_reeds_shepp_to_point");
  LOAD(reeds_shepp_length_to_point, "clothoids_reeds_shepp_length_to_point");
  LOAD(list_polyline, "clothoids_list_build_polyline");
  LOAD(list_polyline_approx, "clothoids_list_build_polyline_approx");
  LOAD(dubins_3p, "clothoids_build_dubins_3p");
  LOAD(dubins_route, "clothoids_list_build_dubins_route");
  LOAD(reeds_shepp_pose, "clothoids_reeds_shepp_pose");
  LOAD(list_g1, "clothoids_list_build_G1");
  LOAD(list_g1g, "clothoids_list_build_G1_guess");
  LOAD(list_g2, "clothoids_list_build_G2");
  LOAD(list_g2k, "clothoids_list_build_G2_kappa");
  LOAD(list_eval, "clothoids_list_eval");
  LOAD(closest, "clothoids_closest_point");
  LOAD(list_closest, "clothoids_list_closest_point");
  LOAD(list_closest_range, "clothoids_list_closest_point_in_range");
  LOAD(list_closest_s_range, "clothoids_list_closest_point_in_s_range");
  if (failures > 0) {
    return 1;
  }

  /* status names and Fresnel integrals */
  check(strcmp(version(), CLOTHOIDS_EXPECTED_VERSION) == 0, "version");
  check(strcmp(status_name(CLOTHOIDS_NOT_CONVERGED), "not_converged") == 0, "status name");
  check(strcmp(status_name(CLOTHOIDS_OUT_OF_MEMORY), "out_of_memory") == 0, "status name out of memory");
  check(strcmp(status_name(CLOTHOIDS_IO_ERROR), "io_error") == 0, "status name io error");
  check(strcmp(status_name(CLOTHOIDS_IO_ERROR + 1), "unknown") == 0, "status name unknown");
  double cs[2];
  check(fresnel(1.0, cs) == CLOTHOIDS_OK && near(cs[0], 0.7798934003768228, 1e-14) &&
            near(cs[1], 0.4382591473903548, 1e-14),
        "fresnel");

  /* G1 */
  double c[6];
  check(g1((const double[]){ 0, 0, 0.3 }, (const double[]){ 2, 1, -0.4 }, c) == CLOTHOIDS_OK && c[5] > 2, "G1");
  check(g1((const double[]){ 1, 1, 0 }, (const double[]){ 1, 1, 0 }, c) == CLOTHOIDS_INVALID_INPUT,
        "G1 coincident points");

  /* G1 with derivatives: the same clothoid, and the mixed second derivatives of the length in the right slot */
  double cd[6], d1[8], d2[12];
  check(
      g1_dd((const double[]){ 0, 0, 0.3 }, (const double[]){ 2, 1, -0.4 }, cd, d1, d2) == CLOTHOIDS_OK && cd[5] == c[5],
      "G1 DD");
  {
    const double h = 1e-5;
    double dp[8], dm[8], d2p[12], tmp[6];
    g1_dd((const double[]){ 0, 0, 0.3 }, (const double[]){ 2, 1, -0.4 + h }, tmp, dp, d2p);
    g1_dd((const double[]){ 0, 0, 0.3 }, (const double[]){ 2, 1, -0.4 - h }, tmp, dm, d2p);
    check(near(d2[1], (dp[0] - dm[0]) / (2 * h), 1e-6), "G1 DD mixed derivative of the length");
  }

  /* G1 with point derivatives: the angle derivatives of G1 DD, and d kappa1 / d y1 (slot 4 * 3 + 3) */
  double ca[6], a1[8], pd[16];
  check(g1_d((const double[]){ 0, 0, 0.3 }, (const double[]){ 2, 1, -0.4 }, ca, a1, pd) == CLOTHOIDS_OK &&
            ca[5] == c[5] && a1[3] == d1[3],
        "G1 D");
  {
    const double h = 1e-6;
    double cp[6], cm[6];
    g1((const double[]){ 0, 0, 0.3 }, (const double[]){ 2, 1 + h, -0.4 }, cp);
    g1((const double[]){ 0, 0, 0.3 }, (const double[]){ 2, 1 - h, -0.4 }, cm);
    const double k1p = cp[3] + cp[4] * cp[5];
    const double k1m = cm[3] + cm[4] * cm[5];
    check(near(pd[15], (k1p - k1m) / (2 * h), 1e-6) && pd[13] == -pd[15],
          "G1 D derivative of kappa1 with respect to y1");
  }

  /* G2 three arcs, evaluated at its end */
  const double p0[4] = { 0, 0, 0.5, 0.2 };
  const double p1[4] = { 6, 2, -1.0, -0.3 };
  double arcs[18];
  check(g2_3arc(p0, p1, arcs) == CLOTHOIDS_OK, "G2 3arc");
  const double s_end = arcs[5] + arcs[11] + arcs[17];
  double ex, ey, eth, ek;
  check(list_eval(3, arcs, 0, 1, &s_end, 0.0, &ex, &ey, &eth, &ek) == CLOTHOIDS_OK && near(ex, 6, 1e-9) &&
            near(ey, 2, 1e-9) && near(ek, -0.3, 1e-9),
        "G2 3arc end state");

  /* splines */
  const double x[5] = { 0, 1, 2, 3, 4 };
  const double y[5] = { 0, 1, 0.5, 2, 1 };
  double theta[5];
  check(angles(5, x, y, 0.3, -0.2, theta) == CLOTHOIDS_OK && theta[0] == 0.3 && theta[4] == -0.2, "spline angles");
  {
    /* warm start from the solution: the same angles */
    double tw[5];
    for (int i = 0; i < 5; ++i) {
      tw[i] = theta[i];
    }
    int same = angles_warm(5, x, y, 0.3, -0.2, tw) == CLOTHOIDS_OK;
    for (int i = 0; i < 5; ++i) {
      same = same && near(tw[i], theta[i], 1e-12);
    }
    check(same, "spline angles, warm start");
    tw[2] = NAN;
    check(angles_warm(5, x, y, 0.3, -0.2, tw) == CLOTHOIDS_INVALID_INPUT, "spline angles, warm start from NaN");
  }
  {
    /* adjoint of the total length: dJ/dL = 1 for every segment, against a central difference in y[2] */
    double g[16] = { 0 }, dx[5], dy[5], dth[2];
    for (int j = 0; j < 4; ++j) {
      g[4 * j] = 1;
    }
    check(adjoint(5, x, y, theta, g, dx, dy, dth) == CLOTHOIDS_OK, "spline adjoint");
    const double h = 1e-6;
    double total[2];
    for (int s = 0; s < 2; ++s) {
      double yy[5] = { 0, 1, 0.5, 2, 1 }, th[5], seg[6];
      yy[2] += s == 0 ? h : -h;
      angles(5, x, yy, 0.3, -0.2, th);
      total[s] = 0;
      for (int j = 0; j < 4; ++j) {
        g1((const double[]){ x[j], yy[j], th[j] }, (const double[]){ x[j + 1], yy[j + 1], th[j + 1] }, seg);
        total[s] += seg[5];
      }
    }
    check(near(dy[2], (total[0] - total[1]) / (2 * h), 1e-6), "spline adjoint against a finite difference");
    check(adjoint(1, x, y, theta, g, dx, dy, dth) == CLOTHOIDS_INVALID_INPUT, "spline adjoint with one point");
  }
  check(optimal(5, x, y, CLOTHOIDS_MIN_JERK2, theta) == CLOTHOIDS_OK, "optimal angles");
  check(optimal(5, x, y, 17, theta) == CLOTHOIDS_INVALID_INPUT, "invalid target");
  const double cx[6] = { 0, 2, 4, 4, 2, 0 };
  const double cy[6] = { 0, 3, 2, 0, -1, 0 };
  double ctheta[6];
  check(cyclic(6, cx, cy, ctheta) == CLOTHOIDS_OK, "cyclic angles");
  {
    double tw[6];
    for (int i = 0; i < 6; ++i) {
      tw[i] = ctheta[i];
    }
    int same = cyclic_warm(6, cx, cy, tw) == CLOTHOIDS_OK;
    for (int i = 0; i < 6; ++i) {
      same = same && near(tw[i], ctheta[i], 1e-12);
    }
    check(same, "cyclic angles, warm start");
  }
  {
    /* adjoint of the total length of the closed spline, against a central difference in x[2] */
    double g[20] = { 0 }, dx[6], dy[6];
    for (int j = 0; j < 5; ++j) {
      g[4 * j] = 1;
    }
    check(adjoint_cyclic(6, cx, cy, ctheta, g, dx, dy) == CLOTHOIDS_OK && dx[0] == dx[5], "cyclic spline adjoint");
    const double h = 1e-6;
    double total[2];
    for (int s = 0; s < 2; ++s) {
      double xx[6] = { 0, 2, 4, 4, 2, 0 }, th[6], seg[6];
      xx[2] += s == 0 ? h : -h;
      cyclic(6, xx, cy, th);
      total[s] = 0;
      for (int j = 0; j < 5; ++j) {
        g1((const double[]){ xx[j], cy[j], th[j] }, (const double[]){ xx[j + 1], cy[j + 1], th[j + 1] }, seg);
        total[s] += seg[5];
      }
    }
    check(near(dx[2], (total[0] - total[1]) / (2 * h), 1e-6), "cyclic spline adjoint against a finite difference");
    check(adjoint_cyclic(2, cx, cy, ctheta, g, dx, dy) == CLOTHOIDS_INVALID_INPUT, "cyclic adjoint with two points");
  }

  /* lists */
  double segs[6 * 8];
  int nseg = -1;
  check(list_g2(5, x, y, 0.3, -0.2, 8, segs, &nseg) == CLOTHOIDS_OK && nseg == 4, "list G2");
  check(list_g2(5, x, y, 0.3, -0.2, 3, segs, &nseg) == CLOTHOIDS_CAPACITY_EXCEEDED && nseg == 0, "list G2 capacity");
  check(
      list_g2k(5, x, y, (const double[]){ 0.3, 0.1 }, (const double[]){ -0.2, -0.1 }, 8, segs, &nseg) == CLOTHOIDS_OK &&
          nseg == 8,
      "list G2 with curvatures");
  check(list_g1g(5, x, y, 8, segs, &nseg) == CLOTHOIDS_OK && nseg == 4, "list G1, guessed angles");
  check(list_g1(5, x, y, theta, 8, segs, &nseg) == CLOTHOIDS_OK && nseg == 4, "list G1");

  /* segments, circle arcs and biarcs */
  check(segment((const double[]){ 1, 2 }, (const double[]){ 4, 6 }, c) == CLOTHOIDS_OK && c[5] == 5 && c[3] == 0 &&
            c[4] == 0,
        "segment");
  check(segment((const double[]){ 1, 2 }, (const double[]){ 1, 2 }, c) == CLOTHOIDS_INVALID_INPUT,
        "segment between coincident points");
  check(arc_g1((const double[]){ 1, 0, 1.5707963267948966 }, (const double[]){ 0, 1 }, c) == CLOTHOIDS_OK &&
            near(c[3], 1, 1e-14) && near(c[5], 1.5707963267948966, 1e-14),
        "arc G1");
  check(arc_3p((const double[]){ 1, 0 }, (const double[]){ 0, 1 }, (const double[]){ -1, 0 }, c) == CLOTHOIDS_OK &&
            near(c[5], 3.141592653589793, 1e-14),
        "arc 3P");
  check(arc_3p((const double[]){ 0, 0 }, (const double[]){ 3, 3 }, (const double[]){ 1, 1 }, c) ==
            CLOTHOIDS_INVALID_INPUT,
        "arc 3P on aligned points out of order");
  double two[12];
  check(biarc((const double[]){ 1, 0, 1.5707963267948966 }, (const double[]){ -1, 0, -1.5707963267948966 }, two) ==
                CLOTHOIDS_OK &&
            near(two[5] + two[11], 3.141592653589793, 1e-14) && near(two[7], 1, 1e-14),
        "biarc");
  check(biarc_3p((const double[]){ 0, 0 }, (const double[]){ 1, 1 }, (const double[]){ 2, 0 }, two) == CLOTHOIDS_OK &&
            near(two[6], 1, 1e-14) && near(two[7], 1, 1e-14),
        "biarc 3P");
  check(list_biarc(5, x, y, theta, 8, segs, &nseg) == CLOTHOIDS_OK && nseg == 8, "list of biarcs");
  check(list_biarc_guess(5, x, y, 8, segs, &nseg) == CLOTHOIDS_OK && nseg == 8 && segs[4] == 0,
        "list of biarcs, guessed angles");
  check(list_biarc_guess(5, x, y, 7, segs, &nseg) == CLOTHOIDS_CAPACITY_EXCEEDED && nseg == 0,
        "list of biarcs capacity");

  /* polylines: through points, and within 0.01 of a circle of radius 2 (32 chords) */
  {
    check(list_polyline(5, x, y, 8, segs, &nseg) == CLOTHOIDS_OK && nseg == 4 && segs[3] == 0 && segs[4] == 0,
          "polyline");
    const double circle[6] = { 2, 0, 1.5707963267948966, 0.5, 0, 4 * 3.141592653589793 };
    double chords[6 * 40];
    int nchords = 0;
    check(list_polyline_approx(1, circle, 0.01, 40, chords, &nchords) == CLOTHOIDS_OK && nchords == 32,
          "polyline approximating a circle");
    check(list_polyline_approx(1, circle, 0.01, 31, chords, &nchords) == CLOTHOIDS_CAPACITY_EXCEEDED,
          "polyline capacity");
  }

  /* Reeds-Shepp paths: straight back, and the lengths of three goals with both methods */
  {
    double rs[30];
    int rev[5], count = 0, backward = 0;
    check(
        reeds_shepp((const double[]){ 0, 0, 0 }, (const double[]){ -5, 0, 0 }, 1, 0, rs, rev, &count) == CLOTHOIDS_OK &&
            count >= 3,
        "Reeds-Shepp path");
    double total = 0;
    for (int i = 0; i < count; ++i) {
      total += rs[6 * i + 5];
      backward = backward || (rev[i] && rs[6 * i + 5] > 0);
    }
    check(near(total, 5, 1e-14) && backward, "Reeds-Shepp path straight back");
    double pose[3];
    int back = 0;
    check(reeds_shepp_pose(count, rs, rev, total, pose, &back) == CLOTHOIDS_OK && near(pose[0], -5, 1e-12) &&
              near(pose[1], 0, 1e-12) && near(remainder(pose[2], 2 * 3.141592653589793), 0, 1e-12) && back == 1,
          "Reeds-Shepp pose at the goal");
    check(reeds_shepp_pose(0, rs, rev, 0, pose, &back) == CLOTHOIDS_INVALID_INPUT, "Reeds-Shepp pose without segments");
    check(reeds_shepp((const double[]){ 0, 0, 0 }, (const double[]){ -5, 0, 0 }, 1, 2, rs, rev, &count) ==
              CLOTHOIDS_INVALID_INPUT,
          "Reeds-Shepp unknown method");
    const double gx[3] = { -1, 3, 0.5 }, gy[3] = { 2, 1, -0.2 }, gt[3] = { 1, -2, 3 };
    double la[3], le[3];
    check(reeds_shepp_length((const double[]){ 0, 0, 0 }, 3, gx, gy, gt, 1.5, 0, la) == CLOTHOIDS_OK &&
              reeds_shepp_length((const double[]){ 0, 0, 0 }, 3, gx, gy, gt, 1.5, 1, le) == CLOTHOIDS_OK &&
              near(la[0], le[0], 1e-12) && near(la[1], le[1], 1e-12) && near(la[2], le[2], 1e-12),
          "Reeds-Shepp lengths");
    check(reeds_shepp_length((const double[]){ 0, 0, 0 }, 3, gx, gy, gt, 0, 0, la) == CLOTHOIDS_INVALID_INPUT,
          "Reeds-Shepp k_max = 0");
    /* to a point: the length of the path, at most that with any final heading of the three goals */
    double pts[18], lp[3];
    int prev[3], pcount = 0;
    check(
        reeds_shepp_to_point((const double[]){ 0, 0, 0 }, (const double[]){ gx[0], gy[0] }, 1.5, pts, prev, &pcount) ==
                CLOTHOIDS_OK &&
            pcount >= 2 &&
            reeds_shepp_length_to_point((const double[]){ 0, 0, 0 }, 3, gx, gy, 1.5, lp) == CLOTHOIDS_OK &&
            lp[0] <= le[0] + 1e-12 && lp[1] <= le[1] + 1e-12 && lp[2] <= le[2] + 1e-12,
        "Reeds-Shepp to a point");
    {
      double total = 0;
      for (int i = 0; i < pcount; ++i) {
        total += pts[6 * i + 5];
      }
      check(near(total, lp[0], 1e-12), "Reeds-Shepp to a point: length of the path");
    }
  }

  /* Dubins paths: a half circle to the left */
  {
    double three[18], grad[2];
    int kind = -1;
    check(dubins((const double[]){ 0, 0, 0 }, (const double[]){ 0, 2, 3.141592653589793 }, 1, three, &kind, grad) ==
                  CLOTHOIDS_OK &&
              kind == 0 && near(three[5] + three[11] + three[17], 3.141592653589793, 1e-14) && three[3] == 1,
          "Dubins path");
    check(dubins((const double[]){ 0, 0, 0 }, (const double[]){ 0, 2, 0 }, 0, three, &kind, grad) ==
              CLOTHOIDS_INVALID_INPUT,
          "Dubins path with k_max = 0");
    double six[36];
    int kinds[2] = { -1, -1 }, evals = 0;
    check(dubins_3p((const double[]){ 0, 0, 0 },
                    (const double[]){ 2, 1 },
                    (const double[]){ 4, 0, -1 },
                    1,
                    4,
                    0,
                    six,
                    kinds,
                    &evals) == CLOTHOIDS_OK &&
              evals > 0 && kinds[0] >= 0 && kinds[1] >= 0 && near(six[18], 2, 1e-14) && near(six[19], 1, 1e-14),
          "Dubins path through three points");
    {
      const double wx[5] = { 0, 3, 6, 6, 2 };
      const double wy[5] = { 0, 2, 0, 4, 5 };
      double route[72];
      int nroute = 0;
      check(dubins_route(5, wx, wy, 0, 3.141592653589793, 0.5, 4, 12, route, &nroute) == CLOTHOIDS_OK && nroute == 12 &&
                near(route[18], 3, 1e-9) && near(route[19], 2, 1e-9),
            "Dubins route");
      check(dubins_route(5, wx, wy, 0, 0, 0.5, 9, 12, route, &nroute) == CLOTHOIDS_INVALID_INPUT,
            "Dubins route with an unknown method");
    }
    check(dubins_3p((const double[]){ 0, 0, 0 },
                    (const double[]){ 2, 1 },
                    (const double[]){ 4, 0, -1 },
                    1,
                    6,
                    0,
                    six,
                    kinds,
                    &evals) == CLOTHOIDS_INVALID_INPUT,
          "Dubins path through three points, unknown method");
  }

  /* the curvature is continuous along a G2 list */
  check(list_g2(5, x, y, 0.3, -0.2, 8, segs, &nseg) == CLOTHOIDS_OK, "list G2 again");
  const double s1   = segs[5]; /* length of the first segment */
  const double s[2] = { s1 - 1e-9, s1 + 1e-9 };
  double px[2], py[2], pth[2], pk[2];
  check(list_eval(nseg, segs, 0, 2, s, 0.0, px, py, pth, pk) == CLOTHOIDS_OK && near(pk[0], pk[1], 1e-6) &&
            near(px[0], 1, 1e-6) && near(py[0], 1, 1e-6),
        "G2 continuity at the first joint");

  /* closest points: x y s t distance segment orthogonal */
  const double line[6] = { 0, 0, 0, 0, 0, 4 };
  const double qx[2]   = { 2, -1 };
  const double qy[2]   = { 1, 0 };
  double cp[14];
  check(closest(line, 2, qx, qy, 0.0, CLOTHOIDS_ISO, cp) == CLOTHOIDS_OK && near(cp[0], 2, 1e-15) && cp[2] == 2 &&
            near(cp[3], 1, 1e-15) && cp[6] == 1 && cp[7 + 2] == 0 && cp[7 + 6] == 0,
        "closest point");
  check(closest(line, 1, qx, qy, 0.5, CLOTHOIDS_SAE, cp) == CLOTHOIDS_OK && near(cp[1], -0.5, 1e-15) &&
            near(cp[3], -1.5, 1e-15),
        "closest point SAE");
  check(closest(line, 1, qx, qy, 0.0, 7, cp) == CLOTHOIDS_INVALID_INPUT, "unknown convention");
  /* the interpolated points are on the list, at the joints between segments 0 and 1 and between 1 and 2 */
  check(list_closest(nseg, segs, 0, 2, x + 1, y + 1, 0.0, CLOTHOIDS_ISO, cp) == CLOTHOIDS_OK && near(cp[4], 0, 1e-9) &&
            cp[5] <= 1 && near(cp[7 + 4], 0, 1e-9) && (cp[7 + 5] == 1 || cp[7 + 5] == 2),
        "the points of a list are on it");
  check(list_closest_range(nseg, segs, 0, 2, 3, 1, x, y, 0.0, CLOTHOIDS_ISO, cp) == CLOTHOIDS_OK && cp[5] == 2 &&
            cp[4] > 0.5,
        "closest point in a range of segments");
  check(list_closest_range(nseg, segs, 0, 3, 2, 1, x, y, 0.0, CLOTHOIDS_ISO, cp) == CLOTHOIDS_INVALID_INPUT,
        "no wrap on an open list");
  check(list_closest_s_range(nseg, segs, 0, 0.5, 1.0, 1, x + 4, y + 4, 0.0, CLOTHOIDS_ISO, cp) == CLOTHOIDS_OK &&
            cp[2] == 1.0,
        "closest point in a range of abscissae");

  /* intersections: a line through the unit circle, which passes (1, 0) at both ends */
  {
    const double lx[6]     = { -2, 0, 0, 0, 0, 4 };
    const double circle[6] = { 1, 0, 1.5707963267948966, 1, 0, 6.283185307179586 };
    double ix[9 * 4];
    int count = -1, collide = -1;
    check(intersect(lx, circle, 0, 0, CLOTHOIDS_ISO, 4, ix, &count) == CLOTHOIDS_OK && count == 3 &&
              near(ix[0], 1, 1e-14) && near(ix[2], -1, 1e-14) && ix[6] == 0 && ix[7] == ix[0],
          "intersect");
    check(intersect(lx, circle, 0.5, 0, CLOTHOIDS_SAE, 4, ix, &count) == CLOTHOIDS_OK && count == 2 &&
              near(ix[3], -0.5, 1e-14),
          "intersect SAE: the line y = -0.5");
    check(intersect(lx, circle, 0, 0, CLOTHOIDS_ISO, 2, ix, &count) == CLOTHOIDS_CAPACITY_EXCEEDED && count >= 3,
          "intersect reports the capacity");
    check(collision(lx, circle, 0, 0, CLOTHOIDS_ISO, &collide) == CLOTHOIDS_OK && collide == 1, "collision");
    check(collision(lx, circle, 3, 0, CLOTHOIDS_ISO, &collide) == CLOTHOIDS_OK && collide == 0, "no collision");
    /* a list and itself share one stretch */
    double total = 0;
    for (int k = 0; k < nseg; ++k) {
      total += segs[6 * k + 5];
    }
    double many[9 * 64];
    check(list_intersect(nseg, segs, 0, nseg, segs, 0, 0, 0, CLOTHOIDS_ISO, 64, many, &count) == CLOTHOIDS_OK &&
              count == 1 && many[6] == 1 && near(many[0], 0, 1e-12) && near(many[7], total, 1e-9),
          "list intersect: a shared stretch");
    /* found in pieces: with too small a capacity, count is enough for a second call */
    if (list_intersect(nseg, segs, 0, nseg, segs, 0, 0, 0, CLOTHOIDS_ISO, 1, ix, &count) ==
        CLOTHOIDS_CAPACITY_EXCEEDED) {
      check(
          count <= 64 &&
              list_intersect(nseg, segs, 0, nseg, segs, 0, 0, 0, CLOTHOIDS_ISO, count, many, &count) == CLOTHOIDS_OK &&
              count == 1,
          "list intersect with the capacity it asked for");
    }
    check(list_collision(nseg, segs, 0, 1, lx, 0, 0, 0, CLOTHOIDS_ISO, &collide) == CLOTHOIDS_OK, "list collision");
    {
      /* the hint: the same result, and the pair of segments where the collision was found */
      int hint[2] = { -1, -1 }, hinted = -1;
      check(list_collision_hint(nseg, segs, 0, 1, lx, 0, 0, 0, CLOTHOIDS_ISO, hint, &hinted) == CLOTHOIDS_OK &&
                hinted == collide && (collide == 0 || (hint[0] >= 0 && hint[0] < nseg && hint[1] == 0)),
            "list collision with a hint");
      const double crossing[6] = { 0.5, -5, 1.5707963267948966, 0, 0, 10 }; /* the line x = 0.5 */
      check(
          list_collision(nseg, segs, 0, 1, crossing, 0, 0, 0, CLOTHOIDS_SAE, &collide) == CLOTHOIDS_OK && collide == 1,
          "list collision with a line");
      hint[0] = 1000; /* out of range: ignored */
      check(list_collision_hint(nseg, segs, 0, 1, crossing, 0, 0, 0, CLOTHOIDS_SAE, hint, &hinted) == CLOTHOIDS_OK &&
                hinted == 1 && hint[0] >= 0 && hint[0] < nseg && hint[1] == 0,
            "a hint out of range is replaced");
      const int kept[2]   = { hint[0], hint[1] };
      const double far[6] = { 0.5, 100, 0, 0, 0, 1 };
      check(list_collision_hint(nseg, segs, 0, 1, far, 0, 0, 0, CLOTHOIDS_ISO, hint, &hinted) == CLOTHOIDS_OK &&
                hinted == 0 && hint[0] == kept[0] && hint[1] == kept[1],
            "no collision keeps the hint");
      check(list_collision_hint(0, segs, 0, 1, far, 0, 0, 0, CLOTHOIDS_ISO, hint, &hinted) == CLOTHOIDS_INVALID_INPUT,
            "list collision with a hint of an empty list");
    }
    check(list_intersect(0, segs, 0, nseg, segs, 0, 0, 0, CLOTHOIDS_ISO, 4, ix, &count) == CLOTHOIDS_INVALID_INPUT,
          "list intersect of an empty list");
  }

  /* parts, breakpoints, joints and offset curves of a list */
  {
    double total = 0;
    for (int i = 0; i < nseg; ++i) {
      total += segs[6 * i + 5];
    }
    double part[6 * 9];
    int npart  = -1;
    double len = 0;
    check(list_trim(nseg, segs, 0, 0.5, total - 0.5, 9, part, &npart) == CLOTHOIDS_OK && npart == nseg, "trim");
    for (int i = 0; i < npart; ++i) {
      len += part[6 * i + 5];
    }
    check(near(len, total - 1, 1e-12), "length of the part");
    check(list_trim(nseg, segs, 0, 2, 1, 9, part, &npart) == CLOTHOIDS_INVALID_INPUT, "trim of a reversed range");
    /* both ends on the first segment: the whole loop but a piece of it, one segment more */
    check(list_trim(nseg, segs, 1, 1, 0.5, 9, part, &npart) == CLOTHOIDS_OK && npart == nseg + 1,
          "trim across the closing point");
    check(list_trim(nseg, segs, 0, 0.5, total - 0.5, 1, part, &npart) == CLOTHOIDS_CAPACITY_EXCEEDED && npart == 0,
          "trim capacity");

    const double sk[3] = { 0, 1, 3 };
    const double kk[3] = { 0, 1, -1 };
    double cl[6 * 2];
    int ncl = -1;
    check(from_curvature((const double[]){ 0, 0, 0 }, 3, sk, kk, 2, cl, &ncl) == CLOTHOIDS_OK && ncl == 2 &&
              near(cl[4], 1, 0) && near(cl[6 + 2], 0.5, 1e-15),
          "list from curvature");
    check(from_curvature((const double[]){ 0, 0, 0 }, 3, kk, sk, 2, cl, &ncl) == CLOTHOIDS_INVALID_INPUT,
          "abscissae not increasing");

    double nx[9], ny[9], ns[9], nth[9], nk[9], back[6 * 8];
    int nback = -1;
    for (int i = 0; i < nseg; ++i) {
      nx[i]     = segs[6 * i];
      ny[i]     = segs[6 * i + 1];
      nth[i]    = segs[6 * i + 2];
      nk[i]     = segs[6 * i + 3];
      ns[i + 1] = (i == 0 ? 0 : ns[i]) + segs[6 * i + 5];
    }
    ns[0] = 0;
    check(list_eval(nseg, segs, 0, 1, &total, 0.0, nx + nseg, ny + nseg, nth + nseg, nk + nseg) == CLOTHOIDS_OK,
          "end state");
    check(from_nodes(nseg + 1, nx, ny, ns, nth, nk, 8, back, &nback) == CLOTHOIDS_OK && nback == nseg &&
              near(back[6 * 2 + 4], segs[6 * 2 + 4], 1e-12),
          "list from the breakpoints");

    double gaps[4 * 8];
    check(joint_gaps(nseg, segs, gaps) == CLOTHOIDS_OK && near(gaps[4], 0, 1e-12) && near(gaps[7], 0, 1e-9) &&
              near(gaps[4 * (nseg - 1)], segs[0] - nx[nseg], 1e-12),
          "joint gaps");

    double l1 = 0, l2 = 0, b1[4], b2[4];
    check(list_length(nseg, segs, 0, CLOTHOIDS_ISO, &l1) == CLOTHOIDS_OK && near(l1, total, 1e-12), "length");
    check(list_length(nseg, segs, 0.2, CLOTHOIDS_ISO, &l1) == CLOTHOIDS_OK &&
              list_length(nseg, segs, -0.2, CLOTHOIDS_SAE, &l2) == CLOTHOIDS_OK && l1 == l2 && l1 != total,
          "length of an offset curve");
    check(list_box(nseg, segs, 0.3, CLOTHOIDS_ISO, b1) == CLOTHOIDS_OK &&
              list_box(nseg, segs, -0.3, CLOTHOIDS_SAE, b2) == CLOTHOIDS_OK && memcmp(b1, b2, sizeof(b1)) == 0 &&
              b1[0] < b1[2] && b1[1] < b1[3],
          "bounding box of an offset curve");
    check(list_length(0, segs, 0, CLOTHOIDS_ISO, &l1) == CLOTHOIDS_INVALID_INPUT, "length of an empty list");

    static double samples[4096];
    int count = -1;
    check(list_sample(nseg, segs, 0.1, CLOTHOIDS_ISO, 0.05, 0.2, 0, NULL, &count) == CLOTHOIDS_CAPACITY_EXCEEDED &&
              count > nseg && count <= 4096,
          "sample count");
    check(list_sample(nseg, segs, 0.1, CLOTHOIDS_ISO, 0.05, 0.2, 4096, samples, &count) == CLOTHOIDS_OK &&
              samples[0] == 0 && near(samples[count - 1], total, 1e-12),
          "sample");
    check(list_sample(nseg, segs, 0.1, CLOTHOIDS_ISO, 0, 0.2, 4096, samples, &count) == CLOTHOIDS_INVALID_INPUT,
          "sample bound not positive");
  }

  /* files: in the working directory of the test */
  {
    const char *file = "clothoids_c_test_list.txt";
    double back[6 * 8];
    int nback = 0, line = -1;
    check(list_save(file, nseg, segs) == CLOTHOIDS_OK, "save");
    check(list_load(file, 1e-8, 8, back, &nback, &line) == CLOTHOIDS_OK && nback == nseg && line == 0 &&
              near(back[6 * (nseg - 1) + 5], segs[6 * (nseg - 1) + 5], 1e-12),
          "load");
    check(list_load(file, 1e-8, 1, back, &nback, &line) == CLOTHOIDS_CAPACITY_EXCEEDED && nback == nseg,
          "load reports the number of clothoids when they do not fit");
    check(list_export(file, nseg, segs) == CLOTHOIDS_OK, "export_table");
    check(list_import(file, 8, back, &nback, &line) == CLOTHOIDS_OK && nback == nseg &&
              memcmp(back, segs, sizeof(double) * 6 * (size_t)nseg) == 0,
          "import_table is exact");
    check(list_load(file, 1e-8, 8, back, &nback, &line) == CLOTHOIDS_INVALID_INPUT && line == 1,
          "a table is not a saved list");
    remove(file);
    check(list_load(file, 1e-8, 8, back, &nback, &line) == CLOTHOIDS_IO_ERROR, "missing file");
    check(list_save(file, 0, segs) == CLOTHOIDS_INVALID_INPUT, "save of an empty list");
  }

  dlclose(lib);
  if (failures == 0) {
    printf("all C interface checks passed\n");
  }
  return failures == 0 ? 0 : 1;
}
