/**
 * @file
 * @brief C interface of the clothoids library.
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

#ifdef __cplusplus
#define CLOTHOIDS_C_NOEXCEPT noexcept
#else
#define CLOTHOIDS_C_NOEXCEPT
#endif

/**
 * @defgroup c_api C interface
 * @brief The library for C programs and for the foreign function interfaces of other languages (the Maple interface
 * uses it).
 *
 * Plain arrays only, no handles:
 * - a clothoid is 6 doubles: x0 y0 theta0 kappa0 dkappa length (see clothoids::ClothoidCurve);
 * - a list of n clothoids is 6 n doubles, one clothoid after the other;
 * - a curve state is 4 doubles: x y theta kappa (see clothoids::CurveState).
 *
 * Every function returns a status code, #CLOTHOIDS_OK on success, and none throws: the functions that allocate scratch
 * memory return #CLOTHOIDS_OUT_OF_MEMORY when the allocation fails.
 * @{
 */

/**
 * @def CLOTHOIDS_C_API
 * @brief Visibility of the functions of the interface: exported from the library, imported from the Windows DLL.
 */

/**
 * @def CLOTHOIDS_C_NOEXCEPT
 * @brief `noexcept` for C++ callers: no function of the interface throws, a failed allocation returns
 * #CLOTHOIDS_OUT_OF_MEMORY.
 */

/** @brief Status codes, the values of clothoids::Status. */
enum {
  CLOTHOIDS_OK                = 0, /**< Success. */
  CLOTHOIDS_INVALID_INPUT     = 1, /**< Invalid data, e.g. coincident points, too few points, zero curvature. */
  CLOTHOIDS_NOT_CONVERGED     = 2, /**< The iterative solver hit the iteration limit. */
  CLOTHOIDS_SINGULAR          = 3, /**< Singular linear system. */
  CLOTHOIDS_OUT_OF_RANGE      = 4, /**< The solution exists but is not admissible. */
  CLOTHOIDS_CAPACITY_EXCEEDED = 5, /**< The output array is too small. */
  CLOTHOIDS_OUT_OF_MEMORY     = 6, /**< A heap allocation failed. */
  CLOTHOIDS_IO_ERROR          = 7  /**< A file cannot be opened, read or written. */
};

/** @brief Conventions of the offsets and of the normal coordinates of the closest points. */
enum {
  CLOTHOIDS_ISO = 0, /**< Positive on the left of the curve. */
  CLOTHOIDS_SAE = 1  /**< Positive on the right of the curve. */
};

/** @brief Spline targets, the values of clothoids::SplineTarget. */
enum {
  CLOTHOIDS_MIN_END_DKAPPA  = 0, /**< P4: kappa'(0)^2 + kappa'(L)^2. */
  CLOTHOIDS_MIN_END_LENGTHS = 1, /**< P5: length of the first and of the last segment. */
  CLOTHOIDS_MIN_LENGTH      = 2, /**< P6: total length. */
  CLOTHOIDS_MIN_KAPPA2      = 3, /**< P7: int kappa(s)^2 ds. */
  CLOTHOIDS_MIN_DKAPPA2     = 4, /**< P8: int kappa'(s)^2 ds. */
  CLOTHOIDS_MIN_JERK2       = 5  /**< P9: int kappa'(s)^2 + kappa(s)^4 ds. */
};

/**
 * @brief Name of a status code.
 * @param status A status code.
 * @return The name, e.g. "not_converged"; "unknown" for an invalid code.
 */
CLOTHOIDS_C_API const char *clothoids_status_name(int status) CLOTHOIDS_C_NOEXCEPT;

/** @name Fresnel integrals
 * @{
 */

/**
 * @brief Fresnel integrals C(x) and S(x), see clothoids::fresnel_cs().
 * @param x Upper limit of integration.
 * @param[out] cs { C(x), S(x) }.
 * @return #CLOTHOIDS_OK.
 */
CLOTHOIDS_C_API int clothoids_fresnel_cs(double x, double cs[2]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief Moments of the generalized Fresnel integrals, see clothoids::generalized_fresnel_moments().
 *
 * C[k], S[k] = int_0^1 t^k cos|sin(a/2 t^2 + b t + c) dt for k = 0..nk-1.
 * @param nk Number of moments, 1 <= nk <= 5.
 * @param a Coefficient of t^2 / 2 in the phase.
 * @param b Coefficient of t in the phase.
 * @param c Constant term of the phase.
 * @param[out] C Cosine moments, nk values.
 * @param[out] S Sine moments, nk values.
 * @return #CLOTHOIDS_INVALID_INPUT when nk is out of range.
 */
CLOTHOIDS_C_API int clothoids_generalized_fresnel(int nk, double a, double b, double c, double C[], double S[])
    CLOTHOIDS_C_NOEXCEPT;

/** @} */

/** @name G1 and G2 Hermite interpolation
 * @{
 */

/**
 * @brief Clothoid from (x0, y0) with angle theta0 to (x1, y1) with angle theta1, see clothoids::build_G1().
 * @param x0 x coordinate of the initial point.
 * @param y0 y coordinate of the initial point.
 * @param theta0 Initial tangent angle, in radians.
 * @param x1 x coordinate of the final point.
 * @param y1 y coordinate of the final point.
 * @param theta1 Final tangent angle, in radians.
 * @param[out] clothoid The clothoid.
 * @return The status of clothoids::build_G1().
 */
CLOTHOIDS_C_API int clothoids_build_G1(double x0,
                                       double y0,
                                       double theta0,
                                       double x1,
                                       double y1,
                                       double theta1,
                                       double clothoid[6]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief As clothoids_build_G1(), plus the derivatives of the clothoid with respect to the end angles and the end
 *        points, see clothoids::build_G1_D().
 *
 * The derivatives are given for the length, the initial curvature, the curvature derivative and the final curvature,
 * in this order.
 * @param x0 x coordinate of the initial point.
 * @param y0 y coordinate of the initial point.
 * @param theta0 Initial tangent angle, in radians.
 * @param x1 x coordinate of the final point.
 * @param y1 y coordinate of the final point.
 * @param theta1 Final tangent angle, in radians.
 * @param[out] clothoid The clothoid.
 * @param[out] derivatives For each of the four quantities, the derivatives with respect to theta0 and theta1.
 * @param[out] point_derivatives For each of the four quantities, the derivatives with respect to x0, y0, x1 and y1.
 * @return The status of clothoids::build_G1_D().
 */
CLOTHOIDS_C_API int clothoids_build_G1_D(double x0,
                                         double y0,
                                         double theta0,
                                         double x1,
                                         double y1,
                                         double theta1,
                                         double clothoid[6],
                                         double derivatives[8],
                                         double point_derivatives[16]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief As clothoids_build_G1(), plus the first and second derivatives of the clothoid with respect to the end
 *        angles, see clothoids::build_G1_DD().
 *
 * The derivatives are given for the length, the initial curvature, the curvature derivative and the final curvature,
 * in this order.
 * @param x0 x coordinate of the initial point.
 * @param y0 y coordinate of the initial point.
 * @param theta0 Initial tangent angle, in radians.
 * @param x1 x coordinate of the final point.
 * @param y1 y coordinate of the final point.
 * @param theta1 Final tangent angle, in radians.
 * @param[out] clothoid The clothoid.
 * @param[out] derivatives For each of the four quantities, the derivatives with respect to theta0 and theta1.
 * @param[out] second_derivatives For each of the four quantities, the second derivatives with respect to theta0 twice,
 *             theta0 and theta1, and theta1 twice.
 * @return The status of clothoids::build_G1_DD().
 */
CLOTHOIDS_C_API int clothoids_build_G1_DD(double x0,
                                          double y0,
                                          double theta0,
                                          double x1,
                                          double y1,
                                          double theta1,
                                          double clothoid[6],
                                          double derivatives[8],
                                          double second_derivatives[12]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief Three clothoids joining two curve states, see clothoids::build_G2_3clothoids().
 * @param p0 Initial state.
 * @param p1 Final state.
 * @param[out] clothoids The three clothoids.
 * @return The status of clothoids::build_G2_3clothoids().
 */
CLOTHOIDS_C_API int clothoids_G2_3arc(const double p0[4],
                                      const double p1[4],
                                      double clothoids[18]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief Two clothoids joining two curve states, see clothoids::build_G2_2clothoids().
 * @param p0 Initial state.
 * @param p1 Final state.
 * @param[out] clothoids The two clothoids.
 * @return The status of clothoids::build_G2_2clothoids().
 */
CLOTHOIDS_C_API int clothoids_G2_2arc(const double p0[4],
                                      const double p1[4],
                                      double clothoids[12]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief Clothoid, segment and clothoid joining two curve states, see clothoids::build_G2_CLC().
 * @param p0 Initial state, with nonzero curvature.
 * @param p1 Final state, with nonzero curvature.
 * @param[out] clothoids The three clothoids.
 * @return The status of clothoids::build_G2_CLC().
 */
CLOTHOIDS_C_API int clothoids_G2_CLC(const double p0[4], const double p1[4], double clothoids[18]) CLOTHOIDS_C_NOEXCEPT;

/** @} */

/** @name Segments, circle arcs and biarcs
 * Clothoids with zero curvature derivative, see @ref arcs.
 * @{
 */

/**
 * @brief The segment from (x0, y0) to (x1, y1), see clothoids::build_segment().
 * @param x0 x coordinate of the initial point.
 * @param y0 y coordinate of the initial point.
 * @param x1 x coordinate of the final point.
 * @param y1 y coordinate of the final point.
 * @param[out] clothoid The segment.
 * @return The status of clothoids::build_segment().
 */
CLOTHOIDS_C_API int clothoids_segment(double x0, double y0, double x1, double y1, double clothoid[6])
    CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief The circle arc from (x0, y0) with angle theta0 to (x1, y1), see clothoids::build_arc_G1().
 * @param x0 x coordinate of the initial point.
 * @param y0 y coordinate of the initial point.
 * @param theta0 Initial tangent angle, in radians.
 * @param x1 x coordinate of the final point.
 * @param y1 y coordinate of the final point.
 * @param[out] clothoid The arc.
 * @return The status of clothoids::build_arc_G1().
 */
CLOTHOIDS_C_API int clothoids_arc_G1(double x0, double y0, double theta0, double x1, double y1, double clothoid[6])
    CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief The circle arc from (x0, y0) through (x1, y1) to (x2, y2), see clothoids::build_arc_3P().
 * @param x0 x coordinate of the initial point.
 * @param y0 y coordinate of the initial point.
 * @param x1 x coordinate of the intermediate point.
 * @param y1 y coordinate of the intermediate point.
 * @param x2 x coordinate of the final point.
 * @param y2 y coordinate of the final point.
 * @param[out] clothoid The arc.
 * @return The status of clothoids::build_arc_3P().
 */
CLOTHOIDS_C_API int clothoids_arc_3P(double x0,
                                     double y0,
                                     double x1,
                                     double y1,
                                     double x2,
                                     double y2,
                                     double clothoid[6]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief The two circle arcs from (x0, y0) with angle theta0 to (x1, y1) with angle theta1, see
 *        clothoids::build_biarc().
 * @param x0 x coordinate of the initial point.
 * @param y0 y coordinate of the initial point.
 * @param theta0 Initial tangent angle, in radians.
 * @param x1 x coordinate of the final point.
 * @param y1 y coordinate of the final point.
 * @param theta1 Final tangent angle, in radians.
 * @param[out] clothoids The two arcs.
 * @return The status of clothoids::build_biarc().
 */
CLOTHOIDS_C_API int clothoids_biarc(double x0,
                                    double y0,
                                    double theta0,
                                    double x1,
                                    double y1,
                                    double theta1,
                                    double clothoids[12]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief The two circle arcs from (x0, y0) to (x2, y2) meeting at (x1, y1), see clothoids::build_biarc_3P().
 * @param x0 x coordinate of the initial point.
 * @param y0 y coordinate of the initial point.
 * @param x1 x coordinate of the middle point.
 * @param y1 y coordinate of the middle point.
 * @param x2 x coordinate of the final point.
 * @param y2 y coordinate of the final point.
 * @param[out] clothoids The two arcs.
 * @return The status of clothoids::build_biarc_3P().
 */
CLOTHOIDS_C_API int clothoids_biarc_3P(double x0,
                                       double y0,
                                       double x1,
                                       double y1,
                                       double x2,
                                       double y2,
                                       double clothoids[12]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief List of biarcs through the points with the given angles: 2 (npts - 1) circle arcs.
 * @param npts Number of points, at least 2.
 * @param x x coordinates of the points.
 * @param y y coordinates of the points.
 * @param theta Angles at the points.
 * @param capacity Largest number of clothoids that `clothoids` can hold.
 * @param[out] clothoids The arcs.
 * @param[out] nseg Number of arcs written.
 * @return The status of clothoids::ClothoidListBase::build_biarc_G1().
 */
CLOTHOIDS_C_API int clothoids_list_biarc(int npts,
                                         const double x[],
                                         const double y[],
                                         const double theta[],
                                         int capacity,
                                         double clothoids[],
                                         int nseg[1]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief As clothoids_list_biarc(), with the angles of clothoids::guess_spline_angles().
 * @param npts Number of points, at least 2.
 * @param x x coordinates of the points.
 * @param y y coordinates of the points.
 * @param capacity Largest number of clothoids that `clothoids` can hold.
 * @param[out] clothoids The arcs.
 * @param[out] nseg Number of arcs written.
 * @return The status of clothoids::ClothoidListBase::build_biarc_G1().
 */
CLOTHOIDS_C_API int clothoids_list_biarc_guess(int npts,
                                               const double x[],
                                               const double y[],
                                               int capacity,
                                               double clothoids[],
                                               int nseg[1]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief The polyline through the points: npts - 1 segments, see clothoids::ClothoidListBase::build_polyline().
 * @param npts Number of points, at least 2.
 * @param x x coordinates of the points.
 * @param y y coordinates of the points.
 * @param capacity Largest number of clothoids that `clothoids` can hold.
 * @param[out] clothoids The segments.
 * @param[out] nseg Number of segments written.
 * @return The status of clothoids::ClothoidListBase::build_polyline().
 */
CLOTHOIDS_C_API int clothoids_list_polyline(int npts,
                                            const double x[],
                                            const double y[],
                                            int capacity,
                                            double clothoids[],
                                            int nseg[1]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief A polyline with its vertices on a list, within a tolerance of it, see
 *        clothoids::ClothoidListBase::build_polyline(const ClothoidListBase &, real_type).
 * @param nseg Number of clothoids of the list.
 * @param clothoids The clothoids of the list.
 * @param tolerance Largest distance of the list from the polyline, > 0.
 * @param capacity Largest number of segments that `polyline` can hold.
 * @param[out] polyline The segments of the polyline.
 * @param[out] nseg_polyline Number of segments written.
 * @return The status of clothoids::ClothoidListBase::build_polyline().
 */
CLOTHOIDS_C_API int clothoids_list_polyline_approx(int nseg,
                                                   const double clothoids[],
                                                   double tolerance,
                                                   int capacity,
                                                   double polyline[],
                                                   int nseg_polyline[1]) CLOTHOIDS_C_NOEXCEPT;

/** @} */

/** @name Dubins paths
 * @{
 */

/**
 * @brief The shortest path from (x0, y0) with angle theta0 to (x1, y1) with angle theta1 whose curvature is at most
 *        k_max in absolute value, see clothoids::build_dubins().
 * @param x0 x coordinate of the initial point.
 * @param y0 y coordinate of the initial point.
 * @param theta0 Initial tangent angle, in radians.
 * @param x1 x coordinate of the final point.
 * @param y1 y coordinate of the final point.
 * @param theta1 Final tangent angle, in radians.
 * @param k_max Largest curvature, > 0.
 * @param[out] clothoids The three arcs or segments, some of length 0.
 * @param[out] type The kind of the path: 0 LSL, 1 RSR, 2 LSR, 3 RSL, 4 LRL, 5 RLR.
 * @param[out] gradient The derivatives of the length with respect to theta0 and theta1.
 * @return The status of clothoids::build_dubins().
 */
CLOTHOIDS_C_API int clothoids_dubins(double x0,
                                     double y0,
                                     double theta0,
                                     double x1,
                                     double y1,
                                     double theta1,
                                     double k_max,
                                     double clothoids[18],
                                     int type[1],
                                     double gradient[2]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief The shortest path from (xi, yi) with angle thetai through (xm, ym) to (xf, yf) with angle thetaf whose
 *        curvature is at most k_max in absolute value, see clothoids::build_dubins_3p().
 * @param xi x coordinate of the initial point.
 * @param yi y coordinate of the initial point.
 * @param thetai Initial tangent angle, in radians.
 * @param xm x coordinate of the middle point.
 * @param ym y coordinate of the middle point.
 * @param xf x coordinate of the final point.
 * @param yf y coordinate of the final point.
 * @param thetaf Final tangent angle, in radians.
 * @param k_max Largest curvature, > 0.
 * @param method Search method: 0 sample, 1 pattern_search, 2 pattern_trichotomy, 3 pattern_search_bracket,
 *        4 pattern_trichotomy_bracket, 5 ellipse (see clothoids::Dubins3pMethod).
 * @param tolerance Width of the final bracket of the middle angle (clothoids::Dubins3pOptions::tolerance), or 0 for the
 *        default.
 * @param[out] clothoids The six arcs or segments, those of the path to the middle point first; written also with
 *             CLOTHOIDS_NOT_CONVERGED (the best paths found), as types and evaluations.
 * @param[out] types The kinds of the two paths, as in clothoids_dubins().
 * @param[out] evaluations The number of pairs of paths computed.
 * @return The status of clothoids::build_dubins_3p(); CLOTHOIDS_INVALID_INPUT for an unknown method.
 */
CLOTHOIDS_C_API int clothoids_dubins_3p(double xi,
                                        double yi,
                                        double thetai,
                                        double xm,
                                        double ym,
                                        double xf,
                                        double yf,
                                        double thetaf,
                                        double k_max,
                                        int method,
                                        double tolerance,
                                        double clothoids[36],
                                        int types[2],
                                        int evaluations[1]) CLOTHOIDS_C_NOEXCEPT;

/** @} */

/** @name Reeds-Shepp paths
 * @{
 */

/**
 * @brief The shortest path from (x0, y0) with heading theta0 to (x1, y1) with heading theta1 for a vehicle that drives
 *        forward and backward with curvature at most k_max, see clothoids::build_reeds_shepp().
 * @param x0 x coordinate of the initial point.
 * @param y0 y coordinate of the initial point.
 * @param theta0 Initial heading, in radians.
 * @param x1 x coordinate of the final point.
 * @param y1 y coordinate of the final point.
 * @param theta1 Final heading, in radians.
 * @param k_max Largest curvature, > 0.
 * @param method 0 accelerated, 1 exhaustive (see clothoids::ReedsSheppMethod).
 * @param[out] clothoids The segments, in the direction of travel: count of them.
 * @param[out] reverse For each segment, 1 when it is driven backward, else 0.
 * @param[out] count The number of segments, 3 to 5.
 * @return The status of clothoids::build_reeds_shepp(); CLOTHOIDS_INVALID_INPUT for an unknown method.
 */
CLOTHOIDS_C_API int clothoids_reeds_shepp(double x0,
                                          double y0,
                                          double theta0,
                                          double x1,
                                          double y1,
                                          double theta1,
                                          double k_max,
                                          int method,
                                          double clothoids[30],
                                          int reverse[5],
                                          int count[1]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief The lengths of the Reeds-Shepp paths from (x0, y0, theta0) to n goals, see clothoids::reeds_shepp_length().
 * @param x0 x coordinate of the initial point.
 * @param y0 y coordinate of the initial point.
 * @param theta0 Initial heading, in radians.
 * @param n Number of goals.
 * @param x1 x coordinates of the final points.
 * @param y1 y coordinates of the final points.
 * @param theta1 Final headings, in radians.
 * @param k_max Largest curvature, > 0.
 * @param method 0 accelerated, 1 exhaustive.
 * @param[out] lengths The n lengths.
 * @return CLOTHOIDS_INVALID_INPUT when n < 0, k_max is not positive, an argument is not finite or the method is unknown
 *         (the lengths of the invalid goals are NaN), else CLOTHOIDS_OK.
 */
CLOTHOIDS_C_API int clothoids_reeds_shepp_length(double x0,
                                                 double y0,
                                                 double theta0,
                                                 int n,
                                                 const double x1[],
                                                 const double y1[],
                                                 const double theta1[],
                                                 double k_max,
                                                 int method,
                                                 double lengths[]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief The shortest path from (x0, y0) with heading theta0 to the point (x1, y1), the final heading free, see
 *        clothoids::build_reeds_shepp_to_point().
 * @param x0 x coordinate of the initial point.
 * @param y0 y coordinate of the initial point.
 * @param theta0 Initial heading, in radians.
 * @param x1 x coordinate of the final point.
 * @param y1 y coordinate of the final point.
 * @param k_max Largest curvature, > 0.
 * @param[out] clothoids The segments, in the direction of travel: count of them.
 * @param[out] reverse For each segment, 1 when it is driven backward, else 0.
 * @param[out] count The number of segments, 2 or 3.
 * @return The status of clothoids::build_reeds_shepp_to_point().
 */
CLOTHOIDS_C_API int clothoids_reeds_shepp_to_point(double x0,
                                                   double y0,
                                                   double theta0,
                                                   double x1,
                                                   double y1,
                                                   double k_max,
                                                   double clothoids[18],
                                                   int reverse[3],
                                                   int count[1]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief The lengths of the Reeds-Shepp paths from (x0, y0, theta0) to n points, the final headings free, see
 *        clothoids::reeds_shepp_length_to_point().
 * @param x0 x coordinate of the initial point.
 * @param y0 y coordinate of the initial point.
 * @param theta0 Initial heading, in radians.
 * @param n Number of points.
 * @param x1 x coordinates of the points.
 * @param y1 y coordinates of the points.
 * @param k_max Largest curvature, > 0.
 * @param[out] lengths The n lengths.
 * @return CLOTHOIDS_INVALID_INPUT when n < 0, k_max is not positive or an argument is not finite (the lengths of the
 *         invalid points are NaN), else CLOTHOIDS_OK.
 */
CLOTHOIDS_C_API int clothoids_reeds_shepp_length_to_point(double x0,
                                                          double y0,
                                                          double theta0,
                                                          int n,
                                                          const double x1[],
                                                          const double y1[],
                                                          double k_max,
                                                          double lengths[]) CLOTHOIDS_C_NOEXCEPT;

/** @} */

/** @name Spline angles
 * Angles at the points of a G2 clothoid spline, see @ref spline_g2.
 * @{
 */

/**
 * @brief Target P1: angles with assigned initial and final angle, see clothoids::spline_angles_G2().
 * @param npts Number of points, at least 2.
 * @param x x coordinates of the points.
 * @param y y coordinates of the points.
 * @param theta_init Angle at the first point.
 * @param theta_end Angle at the last point.
 * @param[out] theta Angles at the points, npts values.
 * @return The status of clothoids::spline_angles_G2().
 */
CLOTHOIDS_C_API int clothoids_spline_angles(int npts,
                                            const double x[],
                                            const double y[],
                                            double theta_init,
                                            double theta_end,
                                            double theta[]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief Target P2: angles of the periodic spline, see clothoids::spline_angles_G2_cyclic().
 * @param npts Number of points, at least 3; the last point must coincide with the first one.
 * @param x x coordinates of the points.
 * @param y y coordinates of the points.
 * @param[out] theta Angles at the points, npts values.
 * @return The status of clothoids::spline_angles_G2_cyclic().
 */
CLOTHOIDS_C_API int clothoids_spline_angles_cyclic(int npts, const double x[], const double y[], double theta[])
    CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief As clothoids_spline_angles(), starting from the angles in theta (warm start, see
 * clothoids::SplineOptions::warm_start), for instance the solution for nearby points.
 * @param npts Number of points, at least 2.
 * @param x x coordinates of the points.
 * @param y y coordinates of the points.
 * @param theta_init Angle at the first point.
 * @param theta_end Angle at the last point.
 * @param[in,out] theta Initial guess of the angles on entry, the angles on exit, npts values.
 * @return The status of clothoids::spline_angles_G2().
 */
CLOTHOIDS_C_API int clothoids_spline_angles_warm(int npts,
                                                 const double x[],
                                                 const double y[],
                                                 double theta_init,
                                                 double theta_end,
                                                 double theta[]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief As clothoids_spline_angles_cyclic(), starting from the angles in theta (warm start).
 * @param npts Number of points, at least 3; the last point must coincide with the first one.
 * @param x x coordinates of the points.
 * @param y y coordinates of the points.
 * @param[in,out] theta Initial guess of the angles on entry, the angles on exit, npts values.
 * @return The status of clothoids::spline_angles_G2_cyclic().
 */
CLOTHOIDS_C_API int clothoids_spline_angles_cyclic_warm(int npts, const double x[], const double y[], double theta[])
    CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief Targets P4 .. P9: angles whose two free end angles minimize a functional, see
 * clothoids::spline_angles_G2_optimal().
 * @param npts Number of points, at least 2.
 * @param x x coordinates of the points.
 * @param y y coordinates of the points.
 * @param target One of the spline targets, e.g. #CLOTHOIDS_MIN_JERK2.
 * @param[out] theta Angles at the points, npts values.
 * @return #CLOTHOIDS_INVALID_INPUT for an invalid target, else the status of clothoids::spline_angles_G2_optimal().
 */
CLOTHOIDS_C_API int clothoids_spline_angles_optimal(int npts,
                                                    const double x[],
                                                    const double y[],
                                                    int target,
                                                    double theta[]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief Adjoint of target P1: gradient of a functional J with respect to the points, see
 * clothoids::spline_adjoint_G2().
 * @param npts Number of points, at least 2.
 * @param x x coordinates of the points.
 * @param y y coordinates of the points.
 * @param theta Angles of clothoids_spline_angles() at the points, npts values.
 * @param gradient Partial derivatives of J with respect to the length, the initial curvature, the curvature
 *        derivative and the final curvature of each segment, in this order: 4 (npts - 1) values.
 * @param[out] d_x Derivatives of J with respect to x, npts values.
 * @param[out] d_y Derivatives of J with respect to y, npts values.
 * @param[out] d_theta_ends Derivatives of J with respect to the initial and the final angle.
 * @return The status of clothoids::spline_adjoint_G2().
 */
CLOTHOIDS_C_API int clothoids_spline_adjoint(int npts,
                                             const double x[],
                                             const double y[],
                                             const double theta[],
                                             const double gradient[],
                                             double d_x[],
                                             double d_y[],
                                             double d_theta_ends[2]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief Adjoint of target P2: gradient of a functional J with respect to the points of the closed spline, see
 * clothoids::spline_adjoint_G2_cyclic().
 *
 * The first and the last point are the same point: d_x[0] = d_x[npts - 1] (likewise d_y) is the derivative when it
 * moves with both its copies.
 * @param npts Number of points, at least 3; the last point must coincide with the first one.
 * @param x x coordinates of the points.
 * @param y y coordinates of the points.
 * @param theta Angles of clothoids_spline_angles_cyclic() at the points, npts values.
 * @param gradient Partial derivatives of J with respect to the length, the initial curvature, the curvature
 *        derivative and the final curvature of each segment, in this order: 4 (npts - 1) values.
 * @param[out] d_x Derivatives of J with respect to x, npts values.
 * @param[out] d_y Derivatives of J with respect to y, npts values.
 * @return The status of clothoids::spline_adjoint_G2_cyclic().
 */
CLOTHOIDS_C_API int clothoids_spline_adjoint_cyclic(int npts,
                                                    const double x[],
                                                    const double y[],
                                                    const double theta[],
                                                    const double gradient[],
                                                    double d_x[],
                                                    double d_y[]) CLOTHOIDS_C_NOEXCEPT;

/** @} */

/** @name Clothoid lists
 * Lists of clothoids through npts points, see @ref list. At most `capacity` clothoids are written in `clothoids`
 * (6 capacity doubles) and their number in nseg[0]; #CLOTHOIDS_CAPACITY_EXCEEDED is returned when they do not fit.
 * @{
 */

/**
 * @brief G1 list through the points with the given angles: npts - 1 clothoids.
 * @param npts Number of points, at least 2.
 * @param x x coordinates of the points.
 * @param y y coordinates of the points.
 * @param theta Angles at the points.
 * @param capacity Largest number of clothoids that `clothoids` can hold.
 * @param[out] clothoids The clothoids.
 * @param[out] nseg Number of clothoids written.
 * @return The status of clothoids::ClothoidListBase::build_G1().
 */
CLOTHOIDS_C_API int clothoids_list_G1(int npts,
                                      const double x[],
                                      const double y[],
                                      const double theta[],
                                      int capacity,
                                      double clothoids[],
                                      int nseg[1]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief As clothoids_list_G1(), with the angles of the biarcs through each triple of consecutive points.
 * @param npts Number of points, at least 2.
 * @param x x coordinates of the points.
 * @param y y coordinates of the points.
 * @param capacity Largest number of clothoids that `clothoids` can hold.
 * @param[out] clothoids The clothoids.
 * @param[out] nseg Number of clothoids written.
 * @return The status of clothoids::ClothoidListBase::build_G1().
 */
CLOTHOIDS_C_API int clothoids_list_G1_guess(int npts,
                                            const double x[],
                                            const double y[],
                                            int capacity,
                                            double clothoids[],
                                            int nseg[1]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief G2 spline with assigned initial and final angle (target P1): npts - 1 clothoids.
 * @param npts Number of points, at least 2.
 * @param x x coordinates of the points.
 * @param y y coordinates of the points.
 * @param theta_init Angle at the first point.
 * @param theta_end Angle at the last point.
 * @param capacity Largest number of clothoids that `clothoids` can hold.
 * @param[out] clothoids The clothoids.
 * @param[out] nseg Number of clothoids written.
 * @return The status of clothoids::ClothoidListBase::build_G2().
 */
CLOTHOIDS_C_API int clothoids_list_G2(int npts,
                                      const double x[],
                                      const double y[],
                                      double theta_init,
                                      double theta_end,
                                      int capacity,
                                      double clothoids[],
                                      int nseg[1]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief G2 spline with assigned angle and curvature at both ends: npts + 3 clothoids, 3 for two points.
 * @param npts Number of points, at least 2.
 * @param x x coordinates of the points.
 * @param y y coordinates of the points.
 * @param theta_init Angle at the first point.
 * @param kappa_init Curvature at the first point.
 * @param theta_end Angle at the last point.
 * @param kappa_end Curvature at the last point.
 * @param capacity Largest number of clothoids that `clothoids` can hold.
 * @param[out] clothoids The clothoids.
 * @param[out] nseg Number of clothoids written.
 * @return The status of clothoids::ClothoidListBase::build_G2().
 */
CLOTHOIDS_C_API int clothoids_list_G2_kappa(int npts,
                                            const double x[],
                                            const double y[],
                                            double theta_init,
                                            double kappa_init,
                                            double theta_end,
                                            double kappa_end,
                                            int capacity,
                                            double clothoids[],
                                            int nseg[1]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief Closed G2 spline (target P2): npts - 1 clothoids.
 * @param npts Number of points, at least 3; the last point must coincide with the first one.
 * @param x x coordinates of the points.
 * @param y y coordinates of the points.
 * @param capacity Largest number of clothoids that `clothoids` can hold.
 * @param[out] clothoids The clothoids.
 * @param[out] nseg Number of clothoids written.
 * @return The status of clothoids::ClothoidListBase::build_G2_cyclic().
 */
CLOTHOIDS_C_API int clothoids_list_G2_cyclic(int npts,
                                             const double x[],
                                             const double y[],
                                             int capacity,
                                             double clothoids[],
                                             int nseg[1]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief G2 spline whose free end angles minimize a functional (targets P4 .. P9): npts - 1 clothoids.
 * @param npts Number of points, at least 2.
 * @param x x coordinates of the points.
 * @param y y coordinates of the points.
 * @param target One of the spline targets, e.g. #CLOTHOIDS_MIN_JERK2.
 * @param capacity Largest number of clothoids that `clothoids` can hold.
 * @param[out] clothoids The clothoids.
 * @param[out] nseg Number of clothoids written.
 * @return #CLOTHOIDS_INVALID_INPUT for an invalid target, else the status of
 *         clothoids::ClothoidListBase::build_G2_optimal().
 */
CLOTHOIDS_C_API int clothoids_list_G2_optimal(int npts,
                                              const double x[],
                                              const double y[],
                                              int target,
                                              int capacity,
                                              double clothoids[],
                                              int nseg[1]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief Evaluates a list of clothoids, or its ISO offset curve, at several abscissae.
 * @param nseg Number of clothoids, at least 1.
 * @param clothoids The clothoids, 6 nseg doubles.
 * @param closed Nonzero for a closed list: the abscissae are wrapped to [0, length).
 * @param ns Number of abscissae.
 * @param s Arc length abscissae.
 * @param offset Distance of the offset curve, positive on the left; 0 for the list itself.
 * @param[out] x x coordinates of the points of the offset curve, ns values.
 * @param[out] y y coordinates of the points of the offset curve, ns values.
 * @param[out] theta Tangent angles of the list (not of the offset curve), ns values.
 * @param[out] kappa Curvatures of the list (not of the offset curve), ns values.
 * @return #CLOTHOIDS_INVALID_INPUT when nseg < 1 or ns < 0.
 */
CLOTHOIDS_C_API int clothoids_list_eval(int nseg,
                                        const double clothoids[],
                                        int closed,
                                        int ns,
                                        const double s[],
                                        double offset,
                                        double x[],
                                        double y[],
                                        double theta[],
                                        double kappa[]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief List with a piecewise linear curvature: npts - 1 clothoids, see
 * clothoids::ClothoidListBase::build_from_curvature().
 * @param x0 x coordinate of the initial point.
 * @param y0 y coordinate of the initial point.
 * @param theta0 Initial tangent angle.
 * @param npts Number of breakpoints, at least 2.
 * @param s Abscissae of the breakpoints, increasing.
 * @param kappa Curvatures at the breakpoints.
 * @param capacity Largest number of clothoids that `clothoids` can hold.
 * @param[out] clothoids The clothoids.
 * @param[out] nseg Number of clothoids written.
 * @return The status of clothoids::ClothoidListBase::build_from_curvature().
 */
CLOTHOIDS_C_API int clothoids_list_from_curvature(double x0,
                                                  double y0,
                                                  double theta0,
                                                  int npts,
                                                  const double s[],
                                                  const double kappa[],
                                                  int capacity,
                                                  double clothoids[],
                                                  int nseg[1]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief List from the states at its breakpoints: npts - 1 clothoids, see
 * clothoids::ClothoidListBase::build_from_nodes().
 * @param npts Number of breakpoints, at least 2.
 * @param x x coordinates of the breakpoints.
 * @param y y coordinates of the breakpoints.
 * @param s Abscissae of the breakpoints, increasing.
 * @param theta Angles at the breakpoints.
 * @param kappa Curvatures at the breakpoints.
 * @param capacity Largest number of clothoids that `clothoids` can hold.
 * @param[out] clothoids The clothoids.
 * @param[out] nseg Number of clothoids written.
 * @return The status of clothoids::ClothoidListBase::build_from_nodes().
 */
CLOTHOIDS_C_API int clothoids_list_from_nodes(int npts,
                                              const double x[],
                                              const double y[],
                                              const double s[],
                                              const double theta[],
                                              const double kappa[],
                                              int capacity,
                                              double clothoids[],
                                              int nseg[1]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief The part of a list between two abscissae, see clothoids::ClothoidListBase::trim().
 * @param nseg Number of clothoids, at least 1.
 * @param clothoids The clothoids, 6 nseg doubles.
 * @param closed Nonzero for a closed list: then the part goes forward from s_begin to s_end, across the closing point.
 * @param s_begin Abscissa of the start of the part.
 * @param s_end Abscissa of the end of the part.
 * @param capacity Largest number of clothoids that `part` can hold (nseg + 1 is always enough).
 * @param[out] part The clothoids of the part, 6 doubles each.
 * @param[out] nseg_part Number of clothoids written.
 * @return #CLOTHOIDS_INVALID_INPUT when nseg < 1 or s_begin > s_end on an open list.
 */
CLOTHOIDS_C_API int clothoids_list_trim(int nseg,
                                        const double clothoids[],
                                        int closed,
                                        double s_begin,
                                        double s_end,
                                        int capacity,
                                        double part[],
                                        int nseg_part[1]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief Jumps at the joints of a list, see clothoids::ClothoidListBase::joint_gap().
 * @param nseg Number of clothoids, at least 1.
 * @param clothoids The clothoids, 6 nseg doubles.
 * @param[out] gaps 4 nseg doubles, dx dy dtheta dkappa for each joint: the start of clothoid i + 1 minus the end of
 *             clothoid i, the last one from the end of the list to its start (the gap that closes it).
 * @return #CLOTHOIDS_INVALID_INPUT when nseg < 1.
 */
CLOTHOIDS_C_API int clothoids_list_joint_gaps(int nseg, const double clothoids[], double gaps[]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief Length of a list, or of its offset curve, see clothoids::ClothoidListBase::length_ISO(); a clothoid is a
 * list of one.
 * @param nseg Number of clothoids, at least 1.
 * @param clothoids The clothoids, 6 nseg doubles.
 * @param offset Distance of the offset curve, positive on the left with #CLOTHOIDS_ISO, on the right with
 *        #CLOTHOIDS_SAE.
 * @param convention #CLOTHOIDS_ISO or #CLOTHOIDS_SAE.
 * @param[out] length The length.
 * @return #CLOTHOIDS_INVALID_INPUT when nseg < 1 or the convention is unknown.
 */
CLOTHOIDS_C_API int clothoids_list_length(int nseg,
                                          const double clothoids[],
                                          double offset,
                                          int convention,
                                          double length[1]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief Smallest axis-aligned box containing a list, or its offset curve, see
 * clothoids::ClothoidListBase::bounding_box_ISO().
 * @param nseg Number of clothoids, at least 1.
 * @param clothoids The clothoids, 6 nseg doubles.
 * @param offset Distance of the offset curve, as in clothoids_list_length().
 * @param convention #CLOTHOIDS_ISO or #CLOTHOIDS_SAE.
 * @param[out] box x_min y_min x_max y_max.
 * @return #CLOTHOIDS_INVALID_INPUT when nseg < 1 or the convention is unknown.
 */
CLOTHOIDS_C_API int clothoids_list_bounding_box(int nseg,
                                                const double clothoids[],
                                                double offset,
                                                int convention,
                                                double box[4]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief Abscissae for drawing a list, or its offset curve, as a polyline, see
 * clothoids::ClothoidListBase::sample_ISO().
 * @param nseg Number of clothoids, at least 1.
 * @param clothoids The clothoids, 6 nseg doubles.
 * @param offset Distance of the offset curve, as in clothoids_list_length().
 * @param convention #CLOTHOIDS_ISO or #CLOTHOIDS_SAE.
 * @param max_angle Largest turn of the tangent between two consecutive abscissae, > 0 (can be infinite).
 * @param max_length Largest length of the curve between two consecutive abscissae, > 0 (can be infinite).
 * @param capacity Largest number of abscissae that `s` can hold.
 * @param[out] s The abscissae, increasing from 0 to the length.
 * @param[out] count Number of abscissae of the sampling; with #CLOTHOIDS_CAPACITY_EXCEEDED the first `capacity` are
 *             written.
 * @return #CLOTHOIDS_INVALID_INPUT when nseg < 1, capacity < 0, the convention is unknown or a bound is not positive.
 */
CLOTHOIDS_C_API int clothoids_list_sample(int nseg,
                                          const double clothoids[],
                                          double offset,
                                          int convention,
                                          double max_angle,
                                          double max_length,
                                          int capacity,
                                          double s[],
                                          int count[1]) CLOTHOIDS_C_NOEXCEPT;

/** @} */

/**
 * @name Intersections
 * The points common to two clothoids or lists, or to their offset curves, see clothoids::ClothoidCurve::intersect_ISO()
 * and clothoids::ClothoidListBase::intersect_ISO(). Each intersection is written as 9 doubles: s1 s2 x y segment1
 * segment2 overlap s1_end s2_end. s1 and s2 are the abscissae on the first and on the second curve (of the list for a
 * list), (x, y) the point, segment1 and segment2 the indices of the segments of the lists (0 for a clothoid); overlap
 * is 1 for a stretch shared by the two curves, which goes from (s1, s2) to (s1_end, s2_end), else 0 and s1_end = s1,
 * s2_end = s2. The offsets are positive on the left with #CLOTHOIDS_ISO, on the right with #CLOTHOIDS_SAE.
 * @{
 */

/**
 * @brief Intersections of two clothoids, or of their offset curves.
 * @param clothoid1 The first clothoid, 6 doubles.
 * @param clothoid2 The second clothoid, 6 doubles.
 * @param offset1 Offset of the first clothoid.
 * @param offset2 Offset of the second clothoid.
 * @param convention #CLOTHOIDS_ISO or #CLOTHOIDS_SAE.
 * @param capacity Largest number of intersections that `intersections` can hold.
 * @param[out] intersections The intersections, 9 doubles each, sorted by s1.
 * @param[out] count Number of intersections written; with #CLOTHOIDS_CAPACITY_EXCEEDED none is written, and count is
 *             the capacity that holds them.
 * @return #CLOTHOIDS_INVALID_INPUT when a length is negative, capacity < 0 or the convention is unknown.
 */
CLOTHOIDS_C_API int clothoids_intersect(const double clothoid1[6],
                                        const double clothoid2[6],
                                        double offset1,
                                        double offset2,
                                        int convention,
                                        int capacity,
                                        double intersections[],
                                        int count[1]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief Intersections of two lists of clothoids, or of their offset curves.
 * @param nseg1 Number of clothoids of the first list, at least 1.
 * @param clothoids1 The clothoids of the first list, 6 nseg1 doubles.
 * @param closed1 Nonzero for a closed first list.
 * @param nseg2 Number of clothoids of the second list, at least 1.
 * @param clothoids2 The clothoids of the second list, 6 nseg2 doubles.
 * @param closed2 Nonzero for a closed second list.
 * @param offset1 Offset of the first list.
 * @param offset2 Offset of the second list.
 * @param convention #CLOTHOIDS_ISO or #CLOTHOIDS_SAE.
 * @param capacity Largest number of intersections that `intersections` can hold.
 * @param[out] intersections The intersections, 9 doubles each, sorted by s1.
 * @param[out] count As in clothoids_intersect().
 * @return #CLOTHOIDS_INVALID_INPUT when nseg1 < 1, nseg2 < 1, capacity < 0 or the convention is unknown.
 */
CLOTHOIDS_C_API int clothoids_list_intersect(int nseg1,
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
                                             int count[1]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief Whether two clothoids, or their offset curves, have a point in common.
 * @param clothoid1 The first clothoid, 6 doubles.
 * @param clothoid2 The second clothoid, 6 doubles.
 * @param offset1 Offset of the first clothoid.
 * @param offset2 Offset of the second clothoid.
 * @param convention #CLOTHOIDS_ISO or #CLOTHOIDS_SAE.
 * @param[out] collide 1 when they have a point in common, else 0.
 * @return #CLOTHOIDS_INVALID_INPUT when a length is negative or the convention is unknown.
 */
CLOTHOIDS_C_API int clothoids_collision(const double clothoid1[6],
                                        const double clothoid2[6],
                                        double offset1,
                                        double offset2,
                                        int convention,
                                        int collide[1]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief Whether two lists of clothoids, or their offset curves, have a point in common.
 * @param nseg1 Number of clothoids of the first list, at least 1.
 * @param clothoids1 The clothoids of the first list, 6 nseg1 doubles.
 * @param closed1 Nonzero for a closed first list.
 * @param nseg2 Number of clothoids of the second list, at least 1.
 * @param clothoids2 The clothoids of the second list, 6 nseg2 doubles.
 * @param closed2 Nonzero for a closed second list.
 * @param offset1 Offset of the first list.
 * @param offset2 Offset of the second list.
 * @param convention #CLOTHOIDS_ISO or #CLOTHOIDS_SAE.
 * @param[out] collide 1 when they have a point in common, else 0.
 * @return #CLOTHOIDS_INVALID_INPUT when nseg1 < 1, nseg2 < 1 or the convention is unknown.
 */
CLOTHOIDS_C_API int clothoids_list_collision(int nseg1,
                                             const double clothoids1[],
                                             int closed1,
                                             int nseg2,
                                             const double clothoids2[],
                                             int closed2,
                                             double offset1,
                                             double offset2,
                                             int convention,
                                             int collide[1]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief As clothoids_list_collision(), for checks repeated on lists that move or change little: the pair of segments
 * of the hint is solved first, and the pair where a collision is found is stored in it, see clothoids::CollisionHint.
 *
 * The result is the same as without the hint. The lists are built from the arrays at each call, which costs about as
 * much as checking lists that are far apart.
 * @param nseg1 Number of clothoids of the first list, at least 1.
 * @param clothoids1 The clothoids of the first list, 6 nseg1 doubles.
 * @param closed1 Nonzero for a closed first list.
 * @param nseg2 Number of clothoids of the second list, at least 1.
 * @param clothoids2 The clothoids of the second list, 6 nseg2 doubles.
 * @param closed2 Nonzero for a closed second list.
 * @param offset1 Offset of the first list.
 * @param offset2 Offset of the second list.
 * @param convention #CLOTHOIDS_ISO or #CLOTHOIDS_SAE.
 * @param[in,out] hint The segment of the first list and of the second one where the last collision of these lists was
 *                found, {-1, -1} at the first call; ignored when out of range, updated when a collision is found.
 * @param[out] collide 1 when they have a point in common, else 0.
 * @return #CLOTHOIDS_INVALID_INPUT when nseg1 < 1, nseg2 < 1 or the convention is unknown.
 */
CLOTHOIDS_C_API int clothoids_list_collision_hint(int nseg1,
                                                  const double clothoids1[],
                                                  int closed1,
                                                  int nseg2,
                                                  const double clothoids2[],
                                                  int closed2,
                                                  double offset1,
                                                  double offset2,
                                                  int convention,
                                                  int hint[2],
                                                  int collide[1]) CLOTHOIDS_C_NOEXCEPT;

/** @} */

/**
 * @name Files
 * Lists saved to and loaded from text files, see clothoids::save() and clothoids::export_table(). The paths are UTF-8
 * strings; a file that cannot be opened, read or written gives #CLOTHOIDS_IO_ERROR.
 * @{
 */

/**
 * @brief Saves a list in the format of the original library, see clothoids::save().
 * @param path Path of the file, UTF-8.
 * @param nseg Number of clothoids, at least 1.
 * @param clothoids The clothoids, 6 nseg doubles.
 * @return #CLOTHOIDS_INVALID_INPUT when nseg < 1.
 */
CLOTHOIDS_C_API int clothoids_list_save(const char *path, int nseg, const double clothoids[]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief Loads a list saved by clothoids_list_save() or by the original library, see clothoids::load().
 * @param path Path of the file, UTF-8.
 * @param tolerance Largest error allowed on the curvatures of the file, see clothoids::LoadOptions.
 * @param capacity Largest number of clothoids that `clothoids` can hold.
 * @param[out] clothoids The clothoids, 6 doubles each.
 * @param[out] nseg Number of clothoids written; with #CLOTHOIDS_CAPACITY_EXCEEDED, the number of clothoids of the file.
 * @param[out] line Line of the file where an error was found, from 1; 0 when there is none.
 * @return The status of clothoids::load(), or #CLOTHOIDS_CAPACITY_EXCEEDED when the clothoids do not fit.
 */
CLOTHOIDS_C_API int clothoids_list_load(const char *path,
                                        double tolerance,
                                        int capacity,
                                        double clothoids[],
                                        int nseg[1],
                                        int line[1]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief Writes the parameters of the clothoids of a list, one per line, see clothoids::export_table().
 * @param path Path of the file, UTF-8.
 * @param nseg Number of clothoids, at least 1.
 * @param clothoids The clothoids, 6 nseg doubles.
 * @return #CLOTHOIDS_INVALID_INPUT when nseg < 1.
 */
CLOTHOIDS_C_API int clothoids_list_export_table(const char *path,
                                                int nseg,
                                                const double clothoids[]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief Reads a table written by clothoids_list_export_table(), see clothoids::import_table().
 * @param path Path of the file, UTF-8.
 * @param capacity Largest number of clothoids that `clothoids` can hold.
 * @param[out] clothoids The clothoids, 6 doubles each.
 * @param[out] nseg As in clothoids_list_load().
 * @param[out] line As in clothoids_list_load().
 * @return The status of clothoids::import_table(), or #CLOTHOIDS_CAPACITY_EXCEEDED when the clothoids do not fit.
 */
CLOTHOIDS_C_API int clothoids_list_import_table(const char *path,
                                                int capacity,
                                                double clothoids[],
                                                int nseg[1],
                                                int line[1]) CLOTHOIDS_C_NOEXCEPT;

/** @} */

/**
 * @name Closest point
 * The point of a clothoid or of a list, or of an offset curve, closest to each query point (see
 * clothoids::ClosestPoint), written as 7 doubles: x y s t distance segment orthogonal. (x, y) is the closest point and
 * s its abscissa; t is the signed distance of the query point from the offset curve along the normal, the left one with
 * #CLOTHOIDS_ISO and the right one with #CLOTHOIDS_SAE; segment is the index of the segment of a list (0 for a
 * clothoid); orthogonal is 1 when the query point is on the normal at the closest point, 0 when the closest point is
 * an end of the curve or of the range, or a cusp of the offset curve, and the query point is not on the normal there.
 *
 * The functions return #CLOTHOIDS_NOT_CONVERGED when an iteration hit its limit for some query point (all the points
 * are written, with the best estimates). The list functions build the spatial index of the list once per call: pass
 * all the query points of a list in one call.
 * @{
 */

/**
 * @brief Closest points of a clothoid, or of an offset curve.
 * @param clothoid The clothoid, 6 doubles.
 * @param nq Number of query points.
 * @param qx x coordinates of the query points.
 * @param qy y coordinates of the query points.
 * @param offset Distance of the offset curve, positive on the left with #CLOTHOIDS_ISO, on the right with
 *        #CLOTHOIDS_SAE; 0 for the clothoid itself.
 * @param convention #CLOTHOIDS_ISO or #CLOTHOIDS_SAE.
 * @param[out] closest The closest points, 7 nq doubles.
 * @return #CLOTHOIDS_INVALID_INPUT when nq < 0, the length is negative or the convention is unknown.
 */
CLOTHOIDS_C_API int clothoids_closest_point(const double clothoid[6],
                                            int nq,
                                            const double qx[],
                                            const double qy[],
                                            double offset,
                                            int convention,
                                            double closest[]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief Closest points of a list of clothoids, or of an offset curve.
 * @param nseg Number of clothoids, at least 1.
 * @param clothoids The clothoids, 6 nseg doubles.
 * @param closed Nonzero for a closed list.
 * @param nq Number of query points.
 * @param qx x coordinates of the query points.
 * @param qy y coordinates of the query points.
 * @param offset Distance of the offset curve, as in clothoids_closest_point().
 * @param convention #CLOTHOIDS_ISO or #CLOTHOIDS_SAE.
 * @param[out] closest The closest points, 7 nq doubles.
 * @return #CLOTHOIDS_INVALID_INPUT when nseg < 1, nq < 0 or the convention is unknown.
 */
CLOTHOIDS_C_API int clothoids_list_closest_point(int nseg,
                                                 const double clothoids[],
                                                 int closed,
                                                 int nq,
                                                 const double qx[],
                                                 const double qy[],
                                                 double offset,
                                                 int convention,
                                                 double closest[]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief As clothoids_list_closest_point(), on the segments first_segment, ..., last_segment.
 * @param nseg Number of clothoids, at least 1.
 * @param clothoids The clothoids, 6 nseg doubles.
 * @param closed Nonzero for a closed list: then first_segment > last_segment wraps around the end of the list.
 * @param first_segment Index of the first segment of the range, 0-based.
 * @param last_segment Index of the last segment of the range, 0-based.
 * @param nq Number of query points.
 * @param qx x coordinates of the query points.
 * @param qy y coordinates of the query points.
 * @param offset Distance of the offset curve, as in clothoids_closest_point().
 * @param convention #CLOTHOIDS_ISO or #CLOTHOIDS_SAE.
 * @param[out] closest The closest points, 7 nq doubles.
 * @return #CLOTHOIDS_INVALID_INPUT also when a segment index is out of range, or first_segment > last_segment on an
 *         open list.
 */
CLOTHOIDS_C_API int clothoids_list_closest_point_in_range(int nseg,
                                                          const double clothoids[],
                                                          int closed,
                                                          int first_segment,
                                                          int last_segment,
                                                          int nq,
                                                          const double qx[],
                                                          const double qy[],
                                                          double offset,
                                                          int convention,
                                                          double closest[]) CLOTHOIDS_C_NOEXCEPT;

/**
 * @brief As clothoids_list_closest_point(), with the abscissa in [s_begin, s_end].
 * @param nseg Number of clothoids, at least 1.
 * @param clothoids The clothoids, 6 nseg doubles.
 * @param closed Nonzero for a closed list: then the range goes forward from s_begin to s_end, wrapping around the end
 *        of the list.
 * @param s_begin Abscissa of the start of the range.
 * @param s_end Abscissa of the end of the range.
 * @param nq Number of query points.
 * @param qx x coordinates of the query points.
 * @param qy y coordinates of the query points.
 * @param offset Distance of the offset curve, as in clothoids_closest_point().
 * @param convention #CLOTHOIDS_ISO or #CLOTHOIDS_SAE.
 * @param[out] closest The closest points, 7 nq doubles.
 * @return #CLOTHOIDS_INVALID_INPUT also when s_begin > s_end on an open list.
 */
CLOTHOIDS_C_API int clothoids_list_closest_point_in_s_range(int nseg,
                                                            const double clothoids[],
                                                            int closed,
                                                            double s_begin,
                                                            double s_end,
                                                            int nq,
                                                            const double qx[],
                                                            const double qy[],
                                                            double offset,
                                                            int convention,
                                                            double closest[]) CLOTHOIDS_C_NOEXCEPT;

/** @} */

/** @} */

#ifdef __cplusplus
}
#endif

#endif
