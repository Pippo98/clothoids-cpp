/*
 * C interface of the clothoids library, for C programs and for the foreign
 * function interfaces of other languages (the Maple interface uses it).
 *
 * Plain arrays only, no handles:
 *   a clothoid is 6 doubles   x0 y0 theta0 kappa0 dkappa length
 *   a list of n clothoids is 6 n doubles, one clothoid after the other
 *   a curve state is 4 doubles  x y theta kappa
 * Every function returns a status code (CLOTHOIDS_OK on success).
 */
#ifndef CLOTHOIDS_C_H
#define CLOTHOIDS_C_H

#ifdef __cplusplus
extern "C" {
#endif

#if defined(_WIN32) && defined(CLOTHOIDS_C_BUILDING)
#define CLOTHOIDS_C_API __declspec(dllexport)
#elif defined(_WIN32)
#define CLOTHOIDS_C_API __declspec(dllimport)
#else
#define CLOTHOIDS_C_API __attribute__((visibility("default")))
#endif

/* Status codes, the values of clothoids::Status. */
enum {
  CLOTHOIDS_OK                = 0,
  CLOTHOIDS_INVALID_INPUT     = 1,
  CLOTHOIDS_NOT_CONVERGED     = 2,
  CLOTHOIDS_SINGULAR          = 3,
  CLOTHOIDS_OUT_OF_RANGE      = 4,
  CLOTHOIDS_CAPACITY_EXCEEDED = 5
};

/* Spline targets, the values of clothoids::SplineTarget. */
enum {
  CLOTHOIDS_MIN_END_DKAPPA  = 0, /* P4 */
  CLOTHOIDS_MIN_END_LENGTHS = 1, /* P5 */
  CLOTHOIDS_MIN_LENGTH      = 2, /* P6 */
  CLOTHOIDS_MIN_KAPPA2      = 3, /* P7 */
  CLOTHOIDS_MIN_DKAPPA2     = 4, /* P8 */
  CLOTHOIDS_MIN_JERK2       = 5  /* P9 */
};

/* Name of a status code, e.g. "not_converged". */
CLOTHOIDS_C_API const char *clothoids_status_name(int status);

/* cs = { C(x), S(x) } */
CLOTHOIDS_C_API int clothoids_fresnel_cs(double x, double cs[2]);

/* C[k], S[k] = int_0^1 t^k cos|sin(a/2 t^2 + b t + c) dt, k = 0..nk-1,
   1 <= nk <= 5 */
CLOTHOIDS_C_API int clothoids_generalized_fresnel(int nk,
                                                  double a,
                                                  double b,
                                                  double c,
                                                  double C[],
                                                  double S[]);

/* G1 Hermite interpolation. */
CLOTHOIDS_C_API int clothoids_build_G1(double x0,
                                       double y0,
                                       double theta0,
                                       double x1,
                                       double y1,
                                       double theta1,
                                       double clothoid[6]);

/* G2 Hermite interpolation between the curve states p0 and p1. */
CLOTHOIDS_C_API int clothoids_G2_3arc(const double p0[4],
                                      const double p1[4],
                                      double clothoids[18]);
CLOTHOIDS_C_API int clothoids_G2_2arc(const double p0[4],
                                      const double p1[4],
                                      double clothoids[12]);
CLOTHOIDS_C_API int clothoids_G2_CLC(const double p0[4],
                                     const double p1[4],
                                     double clothoids[18]);

/* Angles of a G2 spline through npts points (see spline_g2.hpp). */
CLOTHOIDS_C_API int clothoids_spline_angles(int npts,
                                            const double x[],
                                            const double y[],
                                            double theta_init,
                                            double theta_end,
                                            double theta[]);
CLOTHOIDS_C_API int clothoids_spline_angles_cyclic(int npts,
                                                   const double x[],
                                                   const double y[],
                                                   double theta[]);
CLOTHOIDS_C_API int clothoids_spline_angles_optimal(int npts,
                                                    const double x[],
                                                    const double y[],
                                                    int target,
                                                    double theta[]);

/* Lists of clothoids through npts points: at most `capacity` clothoids are
   written in `clothoids` (6 capacity doubles), their number in nseg[0].
   A G1 list has npts - 1 segments (as the G2 lists below), a G2 list with
   end curvatures npts + 3 (3 for two points). */
CLOTHOIDS_C_API int clothoids_list_G1(int npts,
                                      const double x[],
                                      const double y[],
                                      const double theta[],
                                      int capacity,
                                      double clothoids[],
                                      int nseg[1]);
/* As clothoids_list_G1, with the angles of the biarcs through each triple of
   consecutive points. */
CLOTHOIDS_C_API int clothoids_list_G1_guess(int npts,
                                            const double x[],
                                            const double y[],
                                            int capacity,
                                            double clothoids[],
                                            int nseg[1]);
CLOTHOIDS_C_API int clothoids_list_G2(int npts,
                                      const double x[],
                                      const double y[],
                                      double theta_init,
                                      double theta_end,
                                      int capacity,
                                      double clothoids[],
                                      int nseg[1]);
CLOTHOIDS_C_API int clothoids_list_G2_kappa(int npts,
                                            const double x[],
                                            const double y[],
                                            double theta_init,
                                            double kappa_init,
                                            double theta_end,
                                            double kappa_end,
                                            int capacity,
                                            double clothoids[],
                                            int nseg[1]);
CLOTHOIDS_C_API int clothoids_list_G2_cyclic(int npts,
                                             const double x[],
                                             const double y[],
                                             int capacity,
                                             double clothoids[],
                                             int nseg[1]);
CLOTHOIDS_C_API int clothoids_list_G2_optimal(int npts,
                                              const double x[],
                                              const double y[],
                                              int target,
                                              int capacity,
                                              double clothoids[],
                                              int nseg[1]);

/* Evaluate the list of nseg clothoids at the ns abscissae s, on the ISO
   offset curve at distance `offset` (0 for the curve itself); a closed list
   (closed != 0) wraps the abscissae. theta and kappa are those of the
   curve. */
CLOTHOIDS_C_API int clothoids_list_eval(int nseg,
                                        const double clothoids[],
                                        int closed,
                                        int ns,
                                        const double s[],
                                        double offset,
                                        double x[],
                                        double y[],
                                        double theta[],
                                        double kappa[]);

#ifdef __cplusplus
}
#endif

#endif
