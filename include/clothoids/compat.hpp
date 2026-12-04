/// @file
/// @brief Deprecated wrappers with the interface of the original Clothoids library (G2lib), for a gradual migration.
#pragma once

#include <cstddef>
#include <iosfwd>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "clothoids/clothoid_curve.hpp"
#include "clothoids/clothoid_list.hpp"
#include "clothoids/config.hpp"

// The declarations below name the deprecated types among themselves: no warning for those, only for the code that uses
// them.
#if defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#elif defined(_MSC_VER)
#pragma warning(push)
#pragma warning(disable : 4996)
#endif

/// @brief Marks a declaration of the compatibility layer as deprecated, naming its replacement.
#define CLOTHOIDS_COMPAT_DEPRECATED(replacement) [[deprecated("clothoids::compat is deprecated: use " replacement)]]

/// @brief The interface of the original Clothoids library (namespace G2lib), on top of this library.
///
/// Every class and function is deprecated and names its replacement: code written for the original library compiles
/// with `namespace G2lib = clothoids::compat;` and `#include <clothoids/compat.hpp>` instead of `Clothoids.hh`, and
/// each use of the old interface is a compiler warning until it is replaced. Link with `clothoids::compat`.
///
/// The results are those of this library, also where the original is wrong (see the section Fixed of the README): the
/// signed distance of a closest point is measured from the offset curve, the curvature of an offset curve is
/// kappa / (1 - offset kappa), every intersection is reported once. Failures that the original reports by throwing
/// throw std::runtime_error here too. Not provided: the Line, Circle, Biarc, BiarcList, PolyLine, Dubins and Dubins3p
/// classes, triangles and AABB trees (bbTriangle, bb_triangles, build_AABBtree_ISO), GenericContainer setup,
/// autodiff overloads, build_forward and the target P3, Pinfinity, smooth_quasi_G2, build_G2_with_target, export_ruby,
/// the NLP interface of ClothoidSplineG2 but objective (gradient, constraints, jacobian, lagrangian_hessian) and the
/// names of CLOTHOIDS_BACK_COMPATIBILITY.
namespace clothoids::compat {

  /// @defgroup compat Compatibility with the original library
  /// @brief Deprecated: the interface of G2lib on top of this library, see namespace clothoids::compat.
  /// @{

  /// @name Types and settings
  /// @{

  using real_type = clothoids::real_type;  ///< Floating point type, as in the original library.
  using integer   = int;                   ///< Integer type of the original library.

  /// @brief A pair of abscissae (s1, s2) where two curves intersect.
  using Ipair = std::pair<real_type, real_type>;

  /// @brief The intersections of two curves, in the order of the first curve.
  using IntersectList = std::vector<Ipair>;

  /// @brief Kind of a curve, as type() returns it; only CLOTHOID and CLOTHOID_LIST are provided.
  enum class CLOTHOIDS_COMPAT_DEPRECATED("clothoids::ClothoidCurve or clothoids::ClothoidList") CurveType : integer {
    LINE,           ///< Segment.
    POLYLINE,       ///< Polyline.
    CIRCLE,         ///< Circle arc.
    BIARC,          ///< Biarc.
    BIARC_LIST,     ///< List of biarcs.
    CLOTHOID,       ///< Clothoid.
    CLOTHOID_LIST,  ///< List of clothoids.
    DUBINS,         ///< Dubins path.
    DUBINS3P        ///< Dubins path through three points.
  };

  /// @brief Name of a curve type, e.g. "CLOTHOID".
  /// @param t The type.
  CLOTHOIDS_COMPAT_DEPRECATED("clothoids::ClothoidCurve or clothoids::ClothoidList")
  [[nodiscard]] std::string_view to_string(CurveType t) noexcept;

  /// @brief The global intersect() and collision() with offsets take them positive on the left (the default).
  CLOTHOIDS_COMPAT_DEPRECATED("the plain functions, positive on the left") void lib_use_ISO() noexcept;

  /// @brief The global intersect() and collision() with offsets take them positive on the right.
  CLOTHOIDS_COMPAT_DEPRECATED("the _SAE functions") void lib_use_SAE() noexcept;

  /// @brief Does nothing: the lists always use their spatial index.
  CLOTHOIDS_COMPAT_DEPRECATED("nothing: the lists always use their spatial index") void noAABBtree() noexcept;

  /// @brief Does nothing: the lists always use their spatial index.
  CLOTHOIDS_COMPAT_DEPRECATED("nothing: the lists always use their spatial index") void yesAABBtree() noexcept;

  /// @}

  /// @name Fresnel integrals
  /// @{

  /// @brief Fresnel integrals C(x) and S(x).
  /// @param x Argument.
  /// @param[out] C Cosine integral.
  /// @param[out] S Sine integral.
  CLOTHOIDS_COMPAT_DEPRECATED("clothoids::fresnel_cs") void FresnelCS(real_type x, real_type &C, real_type &S);

  /// @brief Moments of the Fresnel integrals, 1 <= nk <= 5; throws std::runtime_error for another nk.
  /// @param nk Number of moments.
  /// @param x Argument.
  /// @param[out] C nk cosine moments.
  /// @param[out] S nk sine moments.
  CLOTHOIDS_COMPAT_DEPRECATED("clothoids::fresnel_moments")
  void FresnelCS(integer nk, real_type x, real_type C[], real_type S[]);

  /// @brief Moments of the generalized Fresnel integrals, 1 <= nk <= 5; throws std::runtime_error for another nk.
  /// @param nk Number of moments.
  /// @param a Coefficient of t^2 / 2 in the phase.
  /// @param b Coefficient of t in the phase.
  /// @param c Constant term of the phase.
  /// @param[out] intC nk cosine moments.
  /// @param[out] intS nk sine moments.
  CLOTHOIDS_COMPAT_DEPRECATED("clothoids::generalized_fresnel_moments")
  void GeneralizedFresnelCS(integer nk, real_type a, real_type b, real_type c, real_type intC[], real_type intS[]);

  /// @brief Generalized Fresnel integrals.
  /// @param a Coefficient of t^2 / 2 in the phase.
  /// @param b Coefficient of t in the phase.
  /// @param c Constant term of the phase.
  /// @param[out] intC Cosine integral.
  /// @param[out] intS Sine integral.
  CLOTHOIDS_COMPAT_DEPRECATED("clothoids::generalized_fresnel_cs")
  void GeneralizedFresnelCS(real_type a, real_type b, real_type c, real_type &intC, real_type &intS);

  /// @}

  /// @name G1 derivatives and spline angles
  /// @{

  /// @brief Derivatives of a G1 clothoid with respect to its end angles: L for the initial angle, R for the final one.
  ///
  /// A = dk L^2 and B = k0 L are the unknowns of the original solver; the other fields are the length L, the initial
  /// and final curvatures k0 and k1, the curvature derivative dk, and their first and second derivatives.
  struct CLOTHOIDS_COMPAT_DEPRECATED("clothoids::build_G1_D or clothoids::build_G1_DD") G2derivative {
    real_type L{ 0 };       ///< Length.
    real_type k0{ 0 };      ///< Initial curvature.
    real_type k1{ 0 };      ///< Final curvature.
    real_type dk{ 0 };      ///< Curvature derivative.
    real_type A{ 0 };       ///< dk L^2.
    real_type A__L{ 0 };    ///< dA / dtheta0.
    real_type A__R{ 0 };    ///< dA / dtheta1.
    real_type A__LL{ 0 };   ///< d2A / dtheta0^2.
    real_type A__LR{ 0 };   ///< d2A / dtheta0 dtheta1.
    real_type A__RR{ 0 };   ///< d2A / dtheta1^2.
    real_type B{ 0 };       ///< k0 L.
    real_type B__L{ 0 };    ///< dB / dtheta0.
    real_type B__R{ 0 };    ///< dB / dtheta1.
    real_type B__LL{ 0 };   ///< d2B / dtheta0^2.
    real_type B__LR{ 0 };   ///< d2B / dtheta0 dtheta1.
    real_type B__RR{ 0 };   ///< d2B / dtheta1^2.
    real_type L__L{ 0 };    ///< dL / dtheta0.
    real_type L__R{ 0 };    ///< dL / dtheta1.
    real_type L__LL{ 0 };   ///< d2L / dtheta0^2.
    real_type L__LR{ 0 };   ///< d2L / dtheta0 dtheta1.
    real_type L__RR{ 0 };   ///< d2L / dtheta1^2.
    real_type k__L{ 0 };    ///< dk0 / dtheta0.
    real_type k__R{ 0 };    ///< dk0 / dtheta1.
    real_type k__LL{ 0 };   ///< d2k0 / dtheta0^2.
    real_type k__LR{ 0 };   ///< d2k0 / dtheta0 dtheta1.
    real_type k__RR{ 0 };   ///< d2k0 / dtheta1^2.
    real_type dk__L{ 0 };   ///< ddk / dtheta0.
    real_type dk__R{ 0 };   ///< ddk / dtheta1.
    real_type dk__LL{ 0 };  ///< d2dk / dtheta0^2.
    real_type dk__LR{ 0 };  ///< d2dk / dtheta0 dtheta1.
    real_type dk__RR{ 0 };  ///< d2dk / dtheta1^2.
  };

  /// @brief Guess of the angles of a spline through npts points, with their bounds, the directions and the lengths of
  /// the chords.
  /// @param npts Number of points, at least 2.
  /// @param x x coordinates of the points.
  /// @param y y coordinates of the points.
  /// @param[out] theta npts guessed angles.
  /// @param[out] theta_min npts lower bounds.
  /// @param[out] theta_max npts upper bounds.
  /// @param[out] omega npts - 1 directions of the chords, unwrapped.
  /// @param[out] len npts - 1 lengths of the chords.
  CLOTHOIDS_COMPAT_DEPRECATED("clothoids::guess_spline_angles")
  void xy_to_guess_angle(integer npts,
                         const real_type x[],
                         const real_type y[],
                         real_type theta[],
                         real_type theta_min[],
                         real_type theta_max[],
                         real_type omega[],
                         real_type len[]);

  /// @}

  class ClothoidCurve;
  class ClothoidList;

  /// @brief Base of the curves of the original library: the queries shared by ClothoidCurve and ClothoidList.
  ///
  /// The functions with the suffix _ISO take the offsets positive on the left, those with _SAE positive on the right.
  class CLOTHOIDS_COMPAT_DEPRECATED("clothoids::ClothoidCurve or clothoids::ClothoidList") BaseCurve {
   public:
    /// @brief No curve without a name.
    BaseCurve() = delete;

    /// @brief Curve with a name.
    /// @param name The name.
    explicit BaseCurve(std::string_view name);

    /// @brief Copy, name included.
    BaseCurve(const BaseCurve &) = default;
    /// @brief Copy, name included.
    BaseCurve &operator=(const BaseCurve &) = default;

    /// @brief Destructor.
    virtual ~BaseCurve() = default;

    /// @name Kind and name
    /// @{

    /// @brief Kind of the curve.
    [[nodiscard]] virtual CurveType type() const = 0;

    /// @brief Name given at construction.
    [[nodiscard]] std::string_view name() const;

    /// @brief Name of the kind of the curve.
    [[nodiscard]] std::string_view type_name() const;

    /// @}

    /// @name Length and box
    /// @{

    /// @brief Length.
    [[nodiscard]] virtual real_type length() const = 0;

    /// @brief Length of the offset curve.
    /// @param offs Offset, positive on the left.
    [[nodiscard]] virtual real_type length_ISO(real_type offs) const = 0;

    /// @brief Length of the offset curve.
    /// @param offs Offset, positive on the right.
    [[nodiscard]] real_type length_SAE(real_type offs) const;

    /// @brief Bounding box.
    /// @param[out] xmin Smallest x.
    /// @param[out] ymin Smallest y.
    /// @param[out] xmax Largest x.
    /// @param[out] ymax Largest y.
    virtual void bbox(real_type &xmin, real_type &ymin, real_type &xmax, real_type &ymax) const = 0;

    /// @brief Bounding box of the offset curve.
    /// @param offs Offset, positive on the left.
    /// @param[out] xmin Smallest x.
    /// @param[out] ymin Smallest y.
    /// @param[out] xmax Largest x.
    /// @param[out] ymax Largest y.
    virtual void bbox_ISO(real_type offs, real_type &xmin, real_type &ymin, real_type &xmax, real_type &ymax) const = 0;

    /// @brief Bounding box of the offset curve.
    /// @param offs Offset, positive on the right.
    /// @param[out] xmin Smallest x.
    /// @param[out] ymin Smallest y.
    /// @param[out] xmax Largest x.
    /// @param[out] ymax Largest y.
    void bbox_SAE(real_type offs, real_type &xmin, real_type &ymin, real_type &xmax, real_type &ymax) const;

    /// @}

    /// @name Ends
    /// @{

    /// @brief Initial angle.
    [[nodiscard]] virtual real_type theta_begin() const = 0;
    /// @brief Final angle.
    [[nodiscard]] virtual real_type theta_end() const = 0;
    /// @brief Initial curvature.
    [[nodiscard]] virtual real_type kappa_begin() const = 0;
    /// @brief Final curvature.
    [[nodiscard]] virtual real_type kappa_end() const = 0;
    /// @brief Initial x.
    [[nodiscard]] virtual real_type x_begin() const = 0;
    /// @brief Initial y.
    [[nodiscard]] virtual real_type y_begin() const = 0;
    /// @brief Final x.
    [[nodiscard]] virtual real_type x_end() const = 0;
    /// @brief Final y.
    [[nodiscard]] virtual real_type y_end() const = 0;
    /// @brief Initial x of the offset curve.
    /// @param offs Offset, positive on the left.
    [[nodiscard]] real_type x_begin_ISO(real_type offs) const;
    /// @brief Initial y of the offset curve.
    /// @param offs Offset, positive on the left.
    [[nodiscard]] real_type y_begin_ISO(real_type offs) const;
    /// @brief Final x of the offset curve.
    /// @param offs Offset, positive on the left.
    [[nodiscard]] real_type x_end_ISO(real_type offs) const;
    /// @brief Final y of the offset curve.
    /// @param offs Offset, positive on the left.
    [[nodiscard]] real_type y_end_ISO(real_type offs) const;
    /// @brief Initial x of the offset curve.
    /// @param offs Offset, positive on the right.
    [[nodiscard]] real_type x_begin_SAE(real_type offs) const;
    /// @brief Initial y of the offset curve.
    /// @param offs Offset, positive on the right.
    [[nodiscard]] real_type y_begin_SAE(real_type offs) const;
    /// @brief Final x of the offset curve.
    /// @param offs Offset, positive on the right.
    [[nodiscard]] real_type x_end_SAE(real_type offs) const;
    /// @brief Final y of the offset curve.
    /// @param offs Offset, positive on the right.
    [[nodiscard]] real_type y_end_SAE(real_type offs) const;
    /// @brief x component of the initial tangent.
    [[nodiscard]] real_type tx_begin() const;
    /// @brief y component of the initial tangent.
    [[nodiscard]] real_type ty_begin() const;
    /// @brief x component of the final tangent.
    [[nodiscard]] real_type tx_end() const;
    /// @brief y component of the final tangent.
    [[nodiscard]] real_type ty_end() const;
    /// @brief x component of the initial normal, on the left.
    [[nodiscard]] real_type nx_begin_ISO() const;
    /// @brief y component of the initial normal, on the left.
    [[nodiscard]] real_type ny_begin_ISO() const;
    /// @brief x component of the final normal, on the left.
    [[nodiscard]] real_type nx_end_ISO() const;
    /// @brief y component of the final normal, on the left.
    [[nodiscard]] real_type ny_end_ISO() const;
    /// @brief x component of the initial normal, on the right.
    [[nodiscard]] real_type nx_begin_SAE() const;
    /// @brief y component of the initial normal, on the right.
    [[nodiscard]] real_type ny_begin_SAE() const;
    /// @brief x component of the final normal, on the right.
    [[nodiscard]] real_type nx_end_SAE() const;
    /// @brief y component of the final normal, on the right.
    [[nodiscard]] real_type ny_end_SAE() const;

    /// @}

    /// @name Angle, curvature, tangent and normal at an abscissa
    /// @{

    /// @brief Angle at s.
    /// @param s Abscissa.
    [[nodiscard]] virtual real_type theta(real_type s) const = 0;
    /// @brief First derivative of the angle at s: the curvature.
    /// @param s Abscissa.
    [[nodiscard]] virtual real_type theta_D(real_type s) const = 0;
    /// @brief Second derivative of the angle at s.
    /// @param s Abscissa.
    [[nodiscard]] virtual real_type theta_DD(real_type s) const = 0;
    /// @brief Third derivative of the angle at s: 0 on a clothoid.
    /// @param s Abscissa.
    [[nodiscard]] virtual real_type theta_DDD(real_type s) const = 0;
    /// @brief Curvature at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type kappa(real_type s) const;
    /// @brief First derivative of the curvature at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type kappa_D(real_type s) const;
    /// @brief Second derivative of the curvature at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type kappa_DD(real_type s) const;
    /// @brief x component of the tangent at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type tx(real_type s) const;
    /// @brief y component of the tangent at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type ty(real_type s) const;
    /// @brief First derivative of tx at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type tx_D(real_type s) const;
    /// @brief First derivative of ty at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type ty_D(real_type s) const;
    /// @brief Second derivative of tx at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type tx_DD(real_type s) const;
    /// @brief Second derivative of ty at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type ty_DD(real_type s) const;
    /// @brief Third derivative of tx at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type tx_DDD(real_type s) const;
    /// @brief Third derivative of ty at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type ty_DDD(real_type s) const;
    /// @brief x component of the normal on the left at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type nx_ISO(real_type s) const;
    /// @brief First derivative of nx_ISO at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type nx_ISO_D(real_type s) const;
    /// @brief Second derivative of nx_ISO at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type nx_ISO_DD(real_type s) const;
    /// @brief Third derivative of nx_ISO at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type nx_ISO_DDD(real_type s) const;
    /// @brief y component of the normal on the left at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type ny_ISO(real_type s) const;
    /// @brief First derivative of ny_ISO at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type ny_ISO_D(real_type s) const;
    /// @brief Second derivative of ny_ISO at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type ny_ISO_DD(real_type s) const;
    /// @brief Third derivative of ny_ISO at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type ny_ISO_DDD(real_type s) const;
    /// @brief x component of the normal on the right at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type nx_SAE(real_type s) const;
    /// @brief First derivative of nx_SAE at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type nx_SAE_D(real_type s) const;
    /// @brief Second derivative of nx_SAE at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type nx_SAE_DD(real_type s) const;
    /// @brief Third derivative of nx_SAE at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type nx_SAE_DDD(real_type s) const;
    /// @brief y component of the normal on the right at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type ny_SAE(real_type s) const;
    /// @brief First derivative of ny_SAE at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type ny_SAE_D(real_type s) const;
    /// @brief Second derivative of ny_SAE at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type ny_SAE_DD(real_type s) const;
    /// @brief Third derivative of ny_SAE at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type ny_SAE_DDD(real_type s) const;
    /// @brief Tangent at s.
    /// @param s Abscissa.
    /// @param[out] tg_x x component.
    /// @param[out] tg_y y component.
    void tg(real_type s, real_type &tg_x, real_type &tg_y) const;
    /// @brief First derivative of the tangent at s.
    /// @param s Abscissa.
    /// @param[out] tg_x_D x component.
    /// @param[out] tg_y_D y component.
    void tg_D(real_type s, real_type &tg_x_D, real_type &tg_y_D) const;
    /// @brief Second derivative of the tangent at s.
    /// @param s Abscissa.
    /// @param[out] tg_x_DD x component.
    /// @param[out] tg_y_DD y component.
    void tg_DD(real_type s, real_type &tg_x_DD, real_type &tg_y_DD) const;
    /// @brief Third derivative of the tangent at s.
    /// @param s Abscissa.
    /// @param[out] tg_x_DDD x component.
    /// @param[out] tg_y_DDD y component.
    void tg_DDD(real_type s, real_type &tg_x_DDD, real_type &tg_y_DDD) const;
    /// @brief Normal on the left at s.
    /// @param s Abscissa.
    /// @param[out] nx x component.
    /// @param[out] ny y component.
    void nor_ISO(real_type s, real_type &nx, real_type &ny) const;
    /// @brief First derivative of the normal on the left at s.
    /// @param s Abscissa.
    /// @param[out] nx_D x component.
    /// @param[out] ny_D y component.
    void nor_ISO_D(real_type s, real_type &nx_D, real_type &ny_D) const;
    /// @brief Second derivative of the normal on the left at s.
    /// @param s Abscissa.
    /// @param[out] nx_DD x component.
    /// @param[out] ny_DD y component.
    void nor_ISO_DD(real_type s, real_type &nx_DD, real_type &ny_DD) const;
    /// @brief Third derivative of the normal on the left at s.
    /// @param s Abscissa.
    /// @param[out] nx_DDD x component.
    /// @param[out] ny_DDD y component.
    void nor_ISO_DDD(real_type s, real_type &nx_DDD, real_type &ny_DDD) const;
    /// @brief Normal on the right at s.
    /// @param s Abscissa.
    /// @param[out] nx x component.
    /// @param[out] ny y component.
    void nor_SAE(real_type s, real_type &nx, real_type &ny) const;
    /// @brief First derivative of the normal on the right at s.
    /// @param s Abscissa.
    /// @param[out] nx_D x component.
    /// @param[out] ny_D y component.
    void nor_SAE_D(real_type s, real_type &nx_D, real_type &ny_D) const;
    /// @brief Second derivative of the normal on the right at s.
    /// @param s Abscissa.
    /// @param[out] nx_DD x component.
    /// @param[out] ny_DD y component.
    void nor_SAE_DD(real_type s, real_type &nx_DD, real_type &ny_DD) const;
    /// @brief Third derivative of the normal on the right at s.
    /// @param s Abscissa.
    /// @param[out] nx_DDD x component.
    /// @param[out] ny_DDD y component.
    void nor_SAE_DDD(real_type s, real_type &nx_DDD, real_type &ny_DDD) const;

    /// @}

    /// @name Points
    /// @{

    /// @brief Angle, curvature and point at s.
    /// @param s Abscissa.
    /// @param[out] th Angle.
    /// @param[out] k Curvature.
    /// @param[out] x x coordinate.
    /// @param[out] y y coordinate.
    void evaluate(real_type s, real_type &th, real_type &k, real_type &x, real_type &y) const;
    /// @brief Angle, curvature and point of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the left.
    /// @param[out] th Angle.
    /// @param[out] k Curvature of the offset curve, kappa / (1 - offs kappa).
    /// @param[out] x x coordinate.
    /// @param[out] y y coordinate.
    virtual void evaluate_ISO(real_type s, real_type offs, real_type &th, real_type &k, real_type &x, real_type &y)
        const = 0;
    /// @brief Angle, curvature and point of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the right.
    /// @param[out] th Angle.
    /// @param[out] k Curvature of the offset curve.
    /// @param[out] x x coordinate.
    /// @param[out] y y coordinate.
    void evaluate_SAE(real_type s, real_type offs, real_type &th, real_type &k, real_type &x, real_type &y) const;
    /// @brief x at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type X(real_type s) const;
    /// @brief y at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type Y(real_type s) const;
    /// @brief First derivative of x at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type X_D(real_type s) const;
    /// @brief First derivative of y at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type Y_D(real_type s) const;
    /// @brief Second derivative of x at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type X_DD(real_type s) const;
    /// @brief Second derivative of y at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type Y_DD(real_type s) const;
    /// @brief Third derivative of x at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type X_DDD(real_type s) const;
    /// @brief Third derivative of y at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type Y_DDD(real_type s) const;
    /// @brief Point at s.
    /// @param s Abscissa.
    /// @param[out] x x coordinate.
    /// @param[out] y y coordinate.
    virtual void eval(real_type s, real_type &x, real_type &y) const = 0;
    /// @brief First derivative of the point at s.
    /// @param s Abscissa.
    /// @param[out] x_D x component.
    /// @param[out] y_D y component.
    virtual void eval_D(real_type s, real_type &x_D, real_type &y_D) const = 0;
    /// @brief Second derivative of the point at s.
    /// @param s Abscissa.
    /// @param[out] x_DD x component.
    /// @param[out] y_DD y component.
    virtual void eval_DD(real_type s, real_type &x_DD, real_type &y_DD) const = 0;
    /// @brief Third derivative of the point at s.
    /// @param s Abscissa.
    /// @param[out] x_DDD x component.
    /// @param[out] y_DDD y component.
    virtual void eval_DDD(real_type s, real_type &x_DDD, real_type &y_DDD) const = 0;
    /// @brief x of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the left.
    [[nodiscard]] real_type X_ISO(real_type s, real_type offs) const;
    /// @brief y of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the left.
    [[nodiscard]] real_type Y_ISO(real_type s, real_type offs) const;
    /// @brief First derivative of x of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the left.
    [[nodiscard]] real_type X_ISO_D(real_type s, real_type offs) const;
    /// @brief First derivative of y of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the left.
    [[nodiscard]] real_type Y_ISO_D(real_type s, real_type offs) const;
    /// @brief Second derivative of x of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the left.
    [[nodiscard]] real_type X_ISO_DD(real_type s, real_type offs) const;
    /// @brief Second derivative of y of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the left.
    [[nodiscard]] real_type Y_ISO_DD(real_type s, real_type offs) const;
    /// @brief Third derivative of x of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the left.
    [[nodiscard]] real_type X_ISO_DDD(real_type s, real_type offs) const;
    /// @brief Third derivative of y of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the left.
    [[nodiscard]] real_type Y_ISO_DDD(real_type s, real_type offs) const;
    /// @brief x of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the right.
    [[nodiscard]] real_type X_SAE(real_type s, real_type offs) const;
    /// @brief y of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the right.
    [[nodiscard]] real_type Y_SAE(real_type s, real_type offs) const;
    /// @brief First derivative of x of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the right.
    [[nodiscard]] real_type X_SAE_D(real_type s, real_type offs) const;
    /// @brief First derivative of y of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the right.
    [[nodiscard]] real_type Y_SAE_D(real_type s, real_type offs) const;
    /// @brief Second derivative of x of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the right.
    [[nodiscard]] real_type X_SAE_DD(real_type s, real_type offs) const;
    /// @brief Second derivative of y of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the right.
    [[nodiscard]] real_type Y_SAE_DD(real_type s, real_type offs) const;
    /// @brief Third derivative of x of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the right.
    [[nodiscard]] real_type X_SAE_DDD(real_type s, real_type offs) const;
    /// @brief Third derivative of y of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the right.
    [[nodiscard]] real_type Y_SAE_DDD(real_type s, real_type offs) const;
    /// @brief Point of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the left.
    /// @param[out] x x coordinate.
    /// @param[out] y y coordinate.
    virtual void eval_ISO(real_type s, real_type offs, real_type &x, real_type &y) const = 0;
    /// @brief First derivative of the point of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the left.
    /// @param[out] x_D x component.
    /// @param[out] y_D y component.
    virtual void eval_ISO_D(real_type s, real_type offs, real_type &x_D, real_type &y_D) const = 0;
    /// @brief Second derivative of the point of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the left.
    /// @param[out] x_DD x component.
    /// @param[out] y_DD y component.
    virtual void eval_ISO_DD(real_type s, real_type offs, real_type &x_DD, real_type &y_DD) const = 0;
    /// @brief Third derivative of the point of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the left.
    /// @param[out] x_DDD x component.
    /// @param[out] y_DDD y component.
    virtual void eval_ISO_DDD(real_type s, real_type offs, real_type &x_DDD, real_type &y_DDD) const = 0;
    /// @brief Point of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the right.
    /// @param[out] x x coordinate.
    /// @param[out] y y coordinate.
    void eval_SAE(real_type s, real_type offs, real_type &x, real_type &y) const;
    /// @brief First derivative of the point of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the right.
    /// @param[out] x_D x component.
    /// @param[out] y_D y component.
    void eval_SAE_D(real_type s, real_type offs, real_type &x_D, real_type &y_D) const;
    /// @brief Second derivative of the point of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the right.
    /// @param[out] x_DD x component.
    /// @param[out] y_DD y component.
    void eval_SAE_DD(real_type s, real_type offs, real_type &x_DD, real_type &y_DD) const;
    /// @brief Third derivative of the point of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the right.
    /// @param[out] x_DDD x component.
    /// @param[out] y_DDD y component.
    void eval_SAE_DDD(real_type s, real_type offs, real_type &x_DDD, real_type &y_DDD) const;

    /// @}

    /// @name Transformations
    /// @{

    /// @brief Translates the curve.
    /// @param tx Shift of x.
    /// @param ty Shift of y.
    virtual void translate(real_type tx, real_type ty) = 0;
    /// @brief Rotates the curve about a point.
    /// @param angle Angle, counterclockwise.
    /// @param cx x of the center.
    /// @param cy y of the center.
    virtual void rotate(real_type angle, real_type cx, real_type cy) = 0;
    /// @brief Scales the curve about its initial point.
    /// @param sc Factor.
    virtual void scale(real_type sc) = 0;
    /// @brief Reverses the direction of the curve.
    virtual void reverse() = 0;
    /// @brief Translates the curve so that it starts at a point.
    /// @param newx0 New initial x.
    /// @param newy0 New initial y.
    virtual void change_origin(real_type newx0, real_type newy0) = 0;
    /// @brief Keeps the part between two abscissae; throws std::runtime_error when it fails.
    /// @param s_begin Initial abscissa.
    /// @param s_end Final abscissa.
    virtual void trim(real_type s_begin, real_type s_end) = 0;

    /// @}

    /// @name Intersections
    /// @{

    /// @brief True when the curve and another one have a point in common.
    /// @param pC The other curve, a ClothoidCurve or a ClothoidList.
    [[nodiscard]] bool collision(const BaseCurve *pC) const;
    /// @brief True when the offset curves have a point in common.
    /// @param offs Offset of this curve, positive on the left.
    /// @param pC The other curve, a ClothoidCurve or a ClothoidList.
    /// @param offs_C Offset of the other curve, positive on the left.
    [[nodiscard]] bool collision_ISO(real_type offs, const BaseCurve *pC, real_type offs_C) const;
    /// @brief True when the offset curves have a point in common.
    /// @param offs Offset of this curve, positive on the right.
    /// @param pC The other curve, a ClothoidCurve or a ClothoidList.
    /// @param offs_C Offset of the other curve, positive on the right.
    [[nodiscard]] bool collision_SAE(real_type offs, const BaseCurve *pC, real_type offs_C) const;
    /// @brief Appends the intersections with another curve to ilist.
    /// @param pC The other curve, a ClothoidCurve or a ClothoidList.
    /// @param[in,out] ilist The pairs (s, s_other) are appended.
    void intersect(const BaseCurve *pC, IntersectList &ilist) const;
    /// @brief Appends the intersections of the offset curves to ilist.
    /// @param offs Offset of this curve, positive on the left.
    /// @param pC The other curve, a ClothoidCurve or a ClothoidList.
    /// @param offs_C Offset of the other curve, positive on the left.
    /// @param[in,out] ilist The pairs (s, s_other) are appended.
    void intersect_ISO(real_type offs, const BaseCurve *pC, real_type offs_C, IntersectList &ilist) const;
    /// @brief Appends the intersections of the offset curves to ilist.
    /// @param offs Offset of this curve, positive on the right.
    /// @param pC The other curve, a ClothoidCurve or a ClothoidList.
    /// @param offs_C Offset of the other curve, positive on the right.
    /// @param[in,out] ilist The pairs (s, s_other) are appended.
    void intersect_SAE(real_type offs, const BaseCurve *pC, real_type offs_C, IntersectList &ilist) const;

    /// @}

    /// @name Closest point
    /// @{

    /// @brief Closest point of the curve to (qx, qy).
    /// @param qx x of the query point.
    /// @param qy y of the query point.
    /// @param[out] x x of the closest point.
    /// @param[out] y y of the closest point.
    /// @param[out] s Its abscissa.
    /// @param[out] t Signed distance of the query point, positive on the left.
    /// @param[out] dst Distance.
    /// @return For a curve 1 when the projection is orthogonal, -1 otherwise; for a list the segment, or -(segment + 1)
    ///         when the projection is not orthogonal.
    virtual integer closest_point_ISO(real_type qx,
                                      real_type qy,
                                      real_type &x,
                                      real_type &y,
                                      real_type &s,
                                      real_type &t,
                                      real_type &dst) const = 0;
    /// @brief Closest point of the offset curve to (qx, qy).
    /// @param qx x of the query point.
    /// @param qy y of the query point.
    /// @param offs Offset, positive on the left.
    /// @param[out] x x of the closest point.
    /// @param[out] y y of the closest point.
    /// @param[out] s Its abscissa.
    /// @param[out] t Signed distance of the query point from the offset curve, positive on the left.
    /// @param[out] dst Distance.
    /// @return As the other closest_point_ISO().
    virtual integer closest_point_ISO(real_type qx,
                                      real_type qy,
                                      real_type offs,
                                      real_type &x,
                                      real_type &y,
                                      real_type &s,
                                      real_type &t,
                                      real_type &dst) const = 0;
    /// @brief As closest_point_ISO(), t positive on the right.
    /// @param qx x of the query point.
    /// @param qy y of the query point.
    /// @param[out] x x of the closest point.
    /// @param[out] y y of the closest point.
    /// @param[out] s Its abscissa.
    /// @param[out] t Signed distance of the query point, positive on the right.
    /// @param[out] dst Distance.
    /// @return As closest_point_ISO().
    integer closest_point_SAE(real_type qx,
                              real_type qy,
                              real_type &x,
                              real_type &y,
                              real_type &s,
                              real_type &t,
                              real_type &dst) const;
    /// @brief As closest_point_ISO() with an offset, the offset and t positive on the right.
    /// @param qx x of the query point.
    /// @param qy y of the query point.
    /// @param offs Offset, positive on the right.
    /// @param[out] x x of the closest point.
    /// @param[out] y y of the closest point.
    /// @param[out] s Its abscissa.
    /// @param[out] t Signed distance of the query point, positive on the right.
    /// @param[out] dst Distance.
    /// @return As closest_point_ISO().
    integer closest_point_SAE(real_type qx,
                              real_type qy,
                              real_type offs,
                              real_type &x,
                              real_type &y,
                              real_type &s,
                              real_type &t,
                              real_type &dst) const;
    /// @brief Distance of (qx, qy) from the curve.
    /// @param qx x of the query point.
    /// @param qy y of the query point.
    [[nodiscard]] real_type distance(real_type qx, real_type qy) const;
    /// @brief Distance of (qx, qy) from the offset curve.
    /// @param qx x of the query point.
    /// @param qy y of the query point.
    /// @param offs Offset, positive on the left.
    [[nodiscard]] real_type distance_ISO(real_type qx, real_type qy, real_type offs) const;
    /// @brief Distance of (qx, qy) from the offset curve.
    /// @param qx x of the query point.
    /// @param qy y of the query point.
    /// @param offs Offset, positive on the right.
    [[nodiscard]] real_type distance_SAE(real_type qx, real_type qy, real_type offs) const;
    /// @brief Abscissa and signed distance, positive on the left, of (x, y); always true.
    /// @param x x of the point.
    /// @param y y of the point.
    /// @param[out] s Abscissa of the closest point.
    /// @param[out] t Signed distance.
    bool findST_ISO(real_type x, real_type y, real_type &s, real_type &t) const;
    /// @brief Abscissa and signed distance, positive on the right, of (x, y); always true.
    /// @param x x of the point.
    /// @param y y of the point.
    /// @param[out] s Abscissa of the closest point.
    /// @param[out] t Signed distance.
    bool findST_SAE(real_type x, real_type y, real_type &s, real_type &t) const;

    /// @}

    /// @brief Writes a description of the curve.
    /// @param stream The stream.
    virtual void info(std::ostream &stream) const = 0;

   protected:
    /// @brief The clothoid of this library behind the curve, or null.
    [[nodiscard]] virtual const clothoids::ClothoidCurve *curve_impl() const noexcept;
    /// @brief The list of this library behind the curve, or null.
    [[nodiscard]] virtual const clothoids::ClothoidList *list_impl() const noexcept;

   private:
    std::string m_name;
  };

  /// @name Intersections of two curves
  /// @{

  /// @brief True when two curves have a point in common.
  /// @param pC1 First curve.
  /// @param pC2 Second curve.
  CLOTHOIDS_COMPAT_DEPRECATED("clothoids::ClothoidListBase::collision")
  [[nodiscard]] bool collision(const BaseCurve *pC1, const BaseCurve *pC2);

  /// @brief True when two offset curves have a point in common.
  /// @param pC1 First curve.
  /// @param offs_C1 Its offset, positive on the left.
  /// @param pC2 Second curve.
  /// @param offs_C2 Its offset, positive on the left.
  CLOTHOIDS_COMPAT_DEPRECATED("clothoids::ClothoidListBase::collision")
  [[nodiscard]] bool collision_ISO(const BaseCurve *pC1, real_type offs_C1, const BaseCurve *pC2, real_type offs_C2);

  /// @brief True when two offset curves have a point in common.
  /// @param pC1 First curve.
  /// @param offs_C1 Its offset, positive on the right.
  /// @param pC2 Second curve.
  /// @param offs_C2 Its offset, positive on the right.
  CLOTHOIDS_COMPAT_DEPRECATED("clothoids::ClothoidListBase::collision_SAE")
  [[nodiscard]] bool collision_SAE(const BaseCurve *pC1, real_type offs_C1, const BaseCurve *pC2, real_type offs_C2);

  /// @brief True when two offset curves have a point in common, in the convention of lib_use_ISO() or lib_use_SAE().
  /// @param pC1 First curve.
  /// @param offs_C1 Its offset.
  /// @param pC2 Second curve.
  /// @param offs_C2 Its offset.
  CLOTHOIDS_COMPAT_DEPRECATED("clothoids::ClothoidListBase::collision")
  [[nodiscard]] bool collision(const BaseCurve *pC1, real_type offs_C1, const BaseCurve *pC2, real_type offs_C2);

  /// @brief Appends the intersections of two curves to ilist.
  /// @param pC1 First curve.
  /// @param pC2 Second curve.
  /// @param[in,out] ilist The pairs (s1, s2) are appended.
  CLOTHOIDS_COMPAT_DEPRECATED("clothoids::ClothoidList::intersect")
  void intersect(const BaseCurve *pC1, const BaseCurve *pC2, IntersectList &ilist);

  /// @brief Appends the intersections of two offset curves to ilist.
  /// @param pC1 First curve.
  /// @param offs_C1 Its offset, positive on the left.
  /// @param pC2 Second curve.
  /// @param offs_C2 Its offset, positive on the left.
  /// @param[in,out] ilist The pairs (s1, s2) are appended.
  CLOTHOIDS_COMPAT_DEPRECATED("clothoids::ClothoidList::intersect")
  void intersect_ISO(const BaseCurve *pC1,
                     real_type offs_C1,
                     const BaseCurve *pC2,
                     real_type offs_C2,
                     IntersectList &ilist);

  /// @brief Appends the intersections of two offset curves to ilist.
  /// @param pC1 First curve.
  /// @param offs_C1 Its offset, positive on the right.
  /// @param pC2 Second curve.
  /// @param offs_C2 Its offset, positive on the right.
  /// @param[in,out] ilist The pairs (s1, s2) are appended.
  CLOTHOIDS_COMPAT_DEPRECATED("clothoids::ClothoidList::intersect_SAE")
  void intersect_SAE(const BaseCurve *pC1,
                     real_type offs_C1,
                     const BaseCurve *pC2,
                     real_type offs_C2,
                     IntersectList &ilist);

  /// @brief Appends the intersections of two offset curves to ilist, in the convention of lib_use_ISO() or
  /// lib_use_SAE().
  /// @param pC1 First curve.
  /// @param offs_C1 Its offset.
  /// @param pC2 Second curve.
  /// @param offs_C2 Its offset.
  /// @param[in,out] ilist The pairs (s1, s2) are appended.
  CLOTHOIDS_COMPAT_DEPRECATED("clothoids::ClothoidList::intersect")
  void intersect(const BaseCurve *pC1,
                 real_type offs_C1,
                 const BaseCurve *pC2,
                 real_type offs_C2,
                 IntersectList &ilist);

  /// @}

  namespace detail {

    /// @brief The queries of BaseCurve on a curve of this library, clothoids::ClothoidCurve or clothoids::ClothoidList:
    /// both have the same names. Instantiated in the library for the two of them.
    /// @tparam Impl The type of the curve.
    template <typename Impl>
    class CurveAdapter : public BaseCurve {
     public:
      /// @brief Empty curve with a name.
      /// @param name The name.
      explicit CurveAdapter(std::string_view name);

      CurveType type() const override;
      real_type length() const override;
      real_type length_ISO(real_type offs) const override;
      void bbox(real_type &xmin, real_type &ymin, real_type &xmax, real_type &ymax) const override;
      void bbox_ISO(real_type offs, real_type &xmin, real_type &ymin, real_type &xmax, real_type &ymax) const override;
      real_type theta_begin() const override;
      real_type theta_end() const override;
      real_type kappa_begin() const override;
      real_type kappa_end() const override;
      real_type x_begin() const override;
      real_type y_begin() const override;
      real_type x_end() const override;
      real_type y_end() const override;
      real_type theta(real_type s) const override;
      real_type theta_D(real_type s) const override;
      real_type theta_DD(real_type s) const override;
      real_type theta_DDD(real_type s) const override;
      void evaluate_ISO(real_type s, real_type offs, real_type &th, real_type &k, real_type &x, real_type &y)
          const override;
      void eval(real_type s, real_type &x, real_type &y) const override;
      void eval_D(real_type s, real_type &x_D, real_type &y_D) const override;
      void eval_DD(real_type s, real_type &x_DD, real_type &y_DD) const override;
      void eval_DDD(real_type s, real_type &x_DDD, real_type &y_DDD) const override;
      void eval_ISO(real_type s, real_type offs, real_type &x, real_type &y) const override;
      void eval_ISO_D(real_type s, real_type offs, real_type &x_D, real_type &y_D) const override;
      void eval_ISO_DD(real_type s, real_type offs, real_type &x_DD, real_type &y_DD) const override;
      void eval_ISO_DDD(real_type s, real_type offs, real_type &x_DDD, real_type &y_DDD) const override;
      void translate(real_type tx, real_type ty) override;
      void rotate(real_type angle, real_type cx, real_type cy) override;
      void scale(real_type sc) override;
      void reverse() override;
      void change_origin(real_type newx0, real_type newy0) override;
      void trim(real_type s_begin, real_type s_end) override;
      integer closest_point_ISO(real_type qx,
                                real_type qy,
                                real_type &x,
                                real_type &y,
                                real_type &s,
                                real_type &t,
                                real_type &dst) const override;
      integer closest_point_ISO(real_type qx,
                                real_type qy,
                                real_type offs,
                                real_type &x,
                                real_type &y,
                                real_type &s,
                                real_type &t,
                                real_type &dst) const override;
      void info(std::ostream &stream) const override;

      /// @brief The curve of this library behind this one.
      [[nodiscard]] const Impl &impl() const noexcept;
      /// @brief The curve of this library behind this one.
      [[nodiscard]] Impl &impl() noexcept;

     protected:
      const clothoids::ClothoidCurve *curve_impl() const noexcept override;
      const clothoids::ClothoidList *list_impl() const noexcept override;

      Impl m_impl{};  ///< The curve of this library.
    };

    extern template class CurveAdapter<clothoids::ClothoidCurve>;
    extern template class CurveAdapter<clothoids::ClothoidList>;

  }  // namespace detail

  /// @brief A clothoid with the interface of the original library.
  class CLOTHOIDS_COMPAT_DEPRECATED("clothoids::ClothoidCurve") ClothoidCurve final
      : public detail::CurveAdapter<clothoids::ClothoidCurve> {
   public:
    using BaseCurve::collision;
    using BaseCurve::collision_ISO;
    using BaseCurve::intersect;
    using BaseCurve::intersect_ISO;

    /// @name Construction
    /// @{

    /// @brief Degenerate clothoid at the origin with a name.
    /// @param name The name.
    explicit ClothoidCurve(std::string_view name);
    /// @brief Clothoid with the given parameters.
    /// @param x0 Initial x.
    /// @param y0 Initial y.
    /// @param theta0 Initial angle.
    /// @param k Initial curvature.
    /// @param dk Curvature derivative.
    /// @param L Length.
    /// @param name The name.
    explicit ClothoidCurve(real_type x0,
                           real_type y0,
                           real_type theta0,
                           real_type k,
                           real_type dk,
                           real_type L,
                           std::string_view name);
    /// @brief The G1 clothoid between two points with their angles; throws std::runtime_error when it fails.
    /// @param P0 Initial point.
    /// @param theta0 Initial angle.
    /// @param P1 Final point.
    /// @param theta1 Final angle.
    /// @param name The name.
    explicit ClothoidCurve(const real_type P0[],
                           real_type theta0,
                           const real_type P1[],
                           real_type theta1,
                           const std::string &name);
    /// @brief Copy of a clothoid.
    /// @param c The clothoid.
    void copy(const ClothoidCurve &c);
    /// @brief Sets the parameters.
    /// @param x0 Initial x.
    /// @param y0 Initial y.
    /// @param theta0 Initial angle.
    /// @param k Initial curvature.
    /// @param dk Curvature derivative.
    /// @param L Length.
    void build(real_type x0, real_type y0, real_type theta0, real_type k, real_type dk, real_type L);
    /// @brief Copy of a clothoid.
    /// @param C The clothoid.
    void build(const ClothoidCurve &C);
    /// @brief G1 clothoid between two points with their angles; throws std::runtime_error when it fails.
    /// @param x0 Initial x.
    /// @param y0 Initial y.
    /// @param theta0 Initial angle.
    /// @param x1 Final x.
    /// @param y1 Final y.
    /// @param theta1 Final angle.
    /// @param tol Tolerance of the Newton method.
    /// @return The number of Newton steps.
    int build_G1(real_type x0,
                 real_type y0,
                 real_type theta0,
                 real_type x1,
                 real_type y1,
                 real_type theta1,
                 real_type tol = 1e-12);
    /// @brief As build_G1(), with the first derivatives in G.
    /// @param x0 Initial x.
    /// @param y0 Initial y.
    /// @param theta0 Initial angle.
    /// @param x1 Final x.
    /// @param y1 Final y.
    /// @param theta1 Final angle.
    /// @param[out] G The derivatives.
    /// @param tol Tolerance of the Newton method.
    /// @return As build_G1().
    int build_G1_D(real_type x0,
                   real_type y0,
                   real_type theta0,
                   real_type x1,
                   real_type y1,
                   real_type theta1,
                   G2derivative &G,
                   real_type tol = 1e-12);
    /// @brief As build_G1(), with the first and second derivatives in G.
    /// @param x0 Initial x.
    /// @param y0 Initial y.
    /// @param theta0 Initial angle.
    /// @param x1 Final x.
    /// @param y1 Final y.
    /// @param theta1 Final angle.
    /// @param[out] G The derivatives.
    /// @param tol Tolerance of the Newton method.
    /// @return As build_G1().
    int build_G1_DD(real_type x0,
                    real_type y0,
                    real_type theta0,
                    real_type x1,
                    real_type y1,
                    real_type theta1,
                    G2derivative &G,
                    real_type tol = 1e-12);

    /// @}

    /// @name Parameters and integrals
    /// @{

    /// @brief Curvature derivative.
    [[nodiscard]] real_type dkappa() const;
    /// @brief Total variation of the angle.
    [[nodiscard]] real_type theta_total_variation() const;
    /// @brief Range of the angle.
    /// @param[out] thMin Smallest angle.
    /// @param[out] thMax Largest angle.
    /// @return thMax - thMin.
    real_type theta_min_max(real_type &thMin, real_type &thMax) const;
    /// @brief Final minus initial angle.
    [[nodiscard]] real_type delta_theta() const;
    /// @brief Range of the curvature.
    /// @param[out] kMin Smallest curvature.
    /// @param[out] kMax Largest curvature.
    /// @return kMax - kMin.
    real_type curvature_min_max(real_type &kMin, real_type &kMax) const;
    /// @brief Total variation of the curvature.
    [[nodiscard]] real_type curvature_total_variation() const;
    /// @brief Integral of the squared curvature.
    [[nodiscard]] real_type integral_curvature2() const;
    /// @brief Integral of the squared jerk.
    [[nodiscard]] real_type integral_jerk2() const;
    /// @brief Integral of the squared snap.
    [[nodiscard]] real_type integral_snap2() const;
    /// @brief Changes the origin of the abscissa and the length.
    /// @param s0 New origin.
    /// @param newL New length.
    void change_curvilinear_origin(real_type s0, real_type newL);

    /// @}

    /// @name Sampling
    /// @{

    /// @brief Abscissae for drawing the offset curve: steps of at most length / npts, the tangent turning by at most
    /// max_angle.
    /// @param offs Offset, positive on the left.
    /// @param npts Number of steps of the length bound.
    /// @param max_angle Largest turn of the tangent between two abscissae.
    /// @param[out] s The abscissae.
    void optimized_sample_ISO(real_type offs, integer npts, real_type max_angle, std::vector<real_type> &s) const;
    /// @brief As optimized_sample_ISO(), the offset positive on the right.
    /// @param offs Offset, positive on the right.
    /// @param npts Number of steps of the length bound.
    /// @param max_angle Largest turn of the tangent between two abscissae.
    /// @param[out] s The abscissae.
    void optimized_sample_SAE(real_type offs, integer npts, real_type max_angle, std::vector<real_type> &s) const;
    /// @brief Closest of the points at the abscissae 0, ds, 2 ds, ... to (qx, qy).
    /// @param ds Step.
    /// @param qx x of the query point.
    /// @param qy y of the query point.
    /// @param[out] X x of the closest sample.
    /// @param[out] Y y of the closest sample.
    /// @param[out] S Its abscissa.
    /// @return The distance.
    real_type closest_point_by_sample(real_type ds,
                                      real_type qx,
                                      real_type qy,
                                      real_type &X,
                                      real_type &Y,
                                      real_type &S) const;
    /// @brief Distance of (qx, qy) from the closest sample, see closest_point_by_sample().
    /// @param ds Step.
    /// @param qx x of the query point.
    /// @param qy y of the query point.
    /// @param[out] S Abscissa of the closest sample.
    real_type distance_by_sample(real_type ds, real_type qx, real_type qy, real_type &S) const;
    /// @brief Distance of (qx, qy) from the closest sample, see closest_point_by_sample().
    /// @param ds Step.
    /// @param qx x of the query point.
    /// @param qy y of the query point.
    [[nodiscard]] real_type distance_by_sample(real_type ds, real_type qx, real_type qy) const;

    /// @}

    /// @name Intersections with another clothoid
    /// @{

    /// @brief True when the clothoids have a point in common.
    /// @param C The other clothoid.
    [[nodiscard]] bool collision(const ClothoidCurve &C) const;
    /// @brief True when the offset curves have a point in common.
    /// @param offs Offset of this clothoid, positive on the left.
    /// @param C The other clothoid.
    /// @param offs_C Its offset, positive on the left.
    [[nodiscard]] bool collision_ISO(real_type offs, const ClothoidCurve &C, real_type offs_C) const;
    /// @brief Appends the intersections to ilist.
    /// @param C The other clothoid.
    /// @param[in,out] ilist The pairs (s, s_other) are appended.
    void intersect(const ClothoidCurve &C, IntersectList &ilist) const;
    /// @brief Appends the intersections of the offset curves to ilist.
    /// @param offs Offset of this clothoid, positive on the left.
    /// @param C The other clothoid.
    /// @param offs_C Its offset, positive on the left.
    /// @param[in,out] ilist The pairs (s, s_other) are appended.
    void intersect_ISO(real_type offs, const ClothoidCurve &C, real_type offs_C, IntersectList &ilist) const;

    /// @}

    /// @brief A description of the clothoid.
    [[nodiscard]] std::string info() const;
    using CurveAdapter::info;
  };

  class G2solve2arc;
  class G2solve3arc;
  class G2solveCLC;

  /// @brief A list of clothoids with the interface of the original library.
  class CLOTHOIDS_COMPAT_DEPRECATED("clothoids::ClothoidList") ClothoidList final
      : public detail::CurveAdapter<clothoids::ClothoidList> {
   public:
    using BaseCurve::collision;
    using BaseCurve::collision_ISO;
    using BaseCurve::intersect;
    using BaseCurve::intersect_ISO;
    using CurveAdapter::trim;

    /// @name Construction
    /// @{

    /// @brief Empty list with a name.
    /// @param name The name.
    explicit ClothoidList(std::string_view name);
    /// @brief List of one clothoid.
    /// @param c The clothoid.
    explicit ClothoidList(const ClothoidCurve &c);
    /// @brief List of the two clothoids of a G2 Hermite solution.
    /// @param C The solution.
    /// @param name The name.
    explicit ClothoidList(const G2solve2arc &C, std::string_view name);
    /// @brief List of the three clothoids of a G2 Hermite solution.
    /// @param C The solution.
    /// @param name The name.
    explicit ClothoidList(const G2solve3arc &C, std::string_view name);
    /// @brief List of the three clothoids of a G2 Hermite solution.
    /// @param C The solution.
    /// @param name The name.
    explicit ClothoidList(const G2solveCLC &C, std::string_view name);
    /// @brief Empties the list.
    void init();
    /// @brief Makes room for n clothoids; throws std::runtime_error when the allocation fails.
    /// @param n Number of clothoids.
    void reserve(integer n);
    /// @brief Copy of a list.
    /// @param L The list.
    void copy(const ClothoidList &L);
    /// @brief List of one clothoid.
    /// @param c The clothoid.
    void build(const ClothoidCurve &c);
    /// @brief Copy of a list.
    /// @param L The list.
    void build(const ClothoidList &L);
    /// @brief List of the two clothoids of a G2 Hermite solution.
    /// @param C The solution.
    void build(const G2solve2arc &C);
    /// @brief List of the three clothoids of a G2 Hermite solution.
    /// @param C The solution.
    void build(const G2solve3arc &C);
    /// @brief List of the three clothoids of a G2 Hermite solution.
    /// @param C The solution.
    void build(const G2solveCLC &C);
    /// @brief List from a pose with a curvature linear between breakpoints.
    /// @param x0 Initial x.
    /// @param y0 Initial y.
    /// @param theta0 Initial angle.
    /// @param n Number of breakpoints.
    /// @param s Increasing abscissae of the breakpoints.
    /// @param kappa Curvatures at the breakpoints.
    /// @return False when the data are not valid.
    bool build(real_type x0, real_type y0, real_type theta0, integer n, const real_type s[], const real_type kappa[]);
    /// @brief As the other build() from a pose.
    /// @param x0 Initial x.
    /// @param y0 Initial y.
    /// @param theta0 Initial angle.
    /// @param s Increasing abscissae of the breakpoints.
    /// @param kappa Curvatures at the breakpoints.
    /// @return False when the data are not valid.
    bool build(real_type x0,
               real_type y0,
               real_type theta0,
               const std::vector<real_type> &s,
               const std::vector<real_type> &kappa);
    /// @brief List from the states at the breakpoints.
    /// @param n Number of breakpoints.
    /// @param x x at the breakpoints.
    /// @param y y at the breakpoints.
    /// @param abscissa Increasing abscissae.
    /// @param theta Angles at the breakpoints.
    /// @param kappa Curvatures at the breakpoints.
    /// @return False when the data are not valid.
    bool build_raw(integer n,
                   const real_type x[],
                   const real_type y[],
                   const real_type abscissa[],
                   const real_type theta[],
                   const real_type kappa[]);
    /// @brief As the other build_raw().
    /// @param x x at the breakpoints.
    /// @param y y at the breakpoints.
    /// @param abscissa Increasing abscissae.
    /// @param theta Angles at the breakpoints.
    /// @param kappa Curvatures at the breakpoints.
    /// @return False when the data are not valid.
    bool build_raw(const std::vector<real_type> &x,
                   const std::vector<real_type> &y,
                   const std::vector<real_type> &abscissa,
                   const std::vector<real_type> &theta,
                   const std::vector<real_type> &kappa);

    /// @}

    /// @name Appending
    /// Each throws std::runtime_error when it fails.
    /// @{

    /// @brief Appends a clothoid.
    /// @param c The clothoid.
    void push_back(const ClothoidCurve &c);
    /// @brief Appends the clothoids of a list.
    /// @param c The list.
    void push_back(const ClothoidList &c);
    /// @brief Appends the clothoids of a G2 Hermite solution.
    /// @param c The solution.
    void push_back(const G2solve2arc &c);
    /// @brief Appends the clothoids of a G2 Hermite solution.
    /// @param c The solution.
    void push_back(const G2solve3arc &c);
    /// @brief Appends the clothoids of a G2 Hermite solution.
    /// @param c The solution.
    void push_back(const G2solveCLC &c);
    /// @brief Appends a clothoid from the end of the list.
    /// @param kappa0 Initial curvature.
    /// @param dkappa Curvature derivative.
    /// @param L Length.
    void push_back(real_type kappa0, real_type dkappa, real_type L);
    /// @brief Appends a clothoid.
    /// @param x0 Initial x.
    /// @param y0 Initial y.
    /// @param theta0 Initial angle.
    /// @param kappa0 Initial curvature.
    /// @param dkappa Curvature derivative.
    /// @param L Length.
    void push_back(real_type x0, real_type y0, real_type theta0, real_type kappa0, real_type dkappa, real_type L);
    /// @brief Appends the G1 clothoid from the end of the list to a pose.
    /// @param x1 Final x.
    /// @param y1 Final y.
    /// @param theta1 Final angle.
    void push_back_G1(real_type x1, real_type y1, real_type theta1);
    /// @brief Appends the G1 clothoid between two poses.
    /// @param x0 Initial x.
    /// @param y0 Initial y.
    /// @param theta0 Initial angle.
    /// @param x1 Final x.
    /// @param y1 Final y.
    /// @param theta1 Final angle.
    void push_back_G1(real_type x0, real_type y0, real_type theta0, real_type x1, real_type y1, real_type theta1);

    /// @}

    /// @name Closed lists
    /// @{

    /// @brief True for a closed list.
    [[nodiscard]] bool is_closed() const;
    /// @brief Marks the list as closed.
    void make_closed();
    /// @brief Marks the list as open.
    void make_open();
    /// @brief Final minus initial x.
    [[nodiscard]] real_type closure_gap_x() const;
    /// @brief Final minus initial y.
    [[nodiscard]] real_type closure_gap_y() const;
    /// @brief Final minus initial x of the tangent.
    [[nodiscard]] real_type closure_gap_tx() const;
    /// @brief Final minus initial y of the tangent.
    [[nodiscard]] real_type closure_gap_ty() const;
    /// @brief True when the list closes within the tolerances.
    /// @param tol_xy Tolerance of the position.
    /// @param tol_tg Tolerance of the tangent.
    [[nodiscard]] bool closure_check(real_type tol_xy = 1e-6, real_type tol_tg = 1e-6) const;

    /// @}

    /// @name Splines
    /// Each returns false when it fails.
    /// @{

    /// @brief G1 clothoids through points, the angles guessed.
    /// @param n Number of points.
    /// @param x x coordinates.
    /// @param y y coordinates.
    bool build_G1(integer n, const real_type x[], const real_type y[]);
    /// @brief G1 clothoids through points with their angles.
    /// @param n Number of points.
    /// @param x x coordinates.
    /// @param y y coordinates.
    /// @param theta Angles.
    bool build_G1(integer n, const real_type x[], const real_type y[], const real_type theta[]);
    /// @brief G2 spline with the angles and the curvatures at the ends.
    /// @param n Number of points.
    /// @param x x coordinates.
    /// @param y y coordinates.
    /// @param theta_init Initial angle.
    /// @param kappa_init Initial curvature.
    /// @param theta_end Final angle.
    /// @param kappa_end Final curvature.
    bool build_G2(integer n,
                  const real_type x[],
                  const real_type y[],
                  real_type theta_init,
                  real_type kappa_init,
                  real_type theta_end,
                  real_type kappa_end);
    /// @brief G2 spline with the angles at the ends.
    /// @param n Number of points.
    /// @param x x coordinates.
    /// @param y y coordinates.
    /// @param theta_init Initial angle.
    /// @param theta_end Final angle.
    bool build_G2(integer n, const real_type x[], const real_type y[], real_type theta_init, real_type theta_end);
    /// @brief Closed G2 spline; the last point must coincide with the first one.
    /// @param n Number of points.
    /// @param x x coordinates.
    /// @param y y coordinates.
    bool build_G2_cyclic(integer n, const real_type x[], const real_type y[]);

    /// @}

    /// @name Segments
    /// @{

    /// @brief Copy of a clothoid of the list.
    /// @param idx Index, 0-based.
    [[nodiscard]] ClothoidCurve get(integer idx) const;
    /// @brief Copy of the clothoid at an abscissa.
    /// @param s Abscissa.
    [[nodiscard]] ClothoidCurve get_at_s(real_type s) const;
    /// @brief Copies of all the clothoids.
    [[nodiscard]] std::vector<ClothoidCurve> get_list() const;
    /// @brief Number of clothoids.
    [[nodiscard]] integer num_segments() const;
    /// @brief Wraps an abscissa into the length of the list.
    /// @param[in,out] s The abscissa.
    void wrap_in_range(real_type &s) const;
    /// @brief Index of the clothoid holding an abscissa, wrapped on a closed list.
    /// @param[in,out] s The abscissa, wrapped.
    integer find_at_s(real_type &s) const;
    /// @brief Length of a clothoid.
    /// @param nseg Index.
    [[nodiscard]] real_type segment_length(integer nseg) const;
    /// @brief Length of the offset curve of a clothoid.
    /// @param nseg Index.
    /// @param offs Offset, positive on the left.
    [[nodiscard]] real_type segment_length_ISO(integer nseg, real_type offs) const;
    /// @brief Length of the offset curve of a clothoid.
    /// @param nseg Index.
    /// @param offs Offset, positive on the right.
    [[nodiscard]] real_type segment_length_SAE(integer nseg, real_type offs) const;
    /// @brief Abscissae and curvatures at the breakpoints, num_segments() + 1 each.
    /// @param[out] s Abscissae.
    /// @param[out] kappa Curvatures.
    void get_SK(real_type s[], real_type kappa[]) const;
    /// @brief As the other get_SK().
    /// @param[out] s Abscissae.
    /// @param[out] kappa Curvatures.
    void get_SK(std::vector<real_type> &s, std::vector<real_type> &kappa) const;
    /// @brief Abscissae, angles and curvatures at the breakpoints, num_segments() + 1 each.
    /// @param[out] s Abscissae.
    /// @param[out] theta Angles.
    /// @param[out] kappa Curvatures.
    void get_STK(real_type s[], real_type theta[], real_type kappa[]) const;
    /// @brief As the other get_STK().
    /// @param[out] s Abscissae.
    /// @param[out] theta Angles.
    /// @param[out] kappa Curvatures.
    void get_STK(std::vector<real_type> &s, std::vector<real_type> &theta, std::vector<real_type> &kappa) const;
    /// @brief Points at the breakpoints, num_segments() + 1 each.
    /// @param[out] x x coordinates.
    /// @param[out] y y coordinates.
    void get_XY(real_type x[], real_type y[]) const;
    /// @brief Jumps of the angle at the num_segments() - 1 joints, in [-pi, pi].
    /// @param[out] delta_theta The jumps.
    void get_delta_theta(real_type delta_theta[]) const;
    /// @brief Jumps of the curvature at the num_segments() - 1 joints.
    /// @param[out] deltaKappa The jumps.
    void get_delta_kappa(real_type deltaKappa[]) const;

    /// @}

    /// @name Parts and transformations
    /// @{

    /// @brief The part between two abscissae, in another list; throws std::runtime_error when it fails.
    /// @param s_begin Initial abscissa.
    /// @param s_end Final abscissa.
    /// @param[out] newCL The part.
    void trim(real_type s_begin, real_type s_end, ClothoidList &newCL) const;

    /// @}

    /// @name Closest points
    /// @{

    /// @brief Closest of the points at the abscissae 0, ds, 2 ds, ... to (qx, qy).
    /// @param ds Step.
    /// @param qx x of the query point.
    /// @param qy y of the query point.
    /// @param[out] X x of the closest sample.
    /// @param[out] Y y of the closest sample.
    /// @param[out] S Its abscissa.
    /// @return The distance.
    real_type closest_point_by_sample(real_type ds,
                                      real_type qx,
                                      real_type qy,
                                      real_type &X,
                                      real_type &Y,
                                      real_type &S) const;
    /// @brief Index of the clothoid closest to (qx, qy).
    /// @param qx x of the query point.
    /// @param qy y of the query point.
    [[nodiscard]] integer closest_segment(real_type qx, real_type qy) const;
    /// @brief Closest point on the clothoids icurve_begin .. icurve_end.
    /// @param qx x of the query point.
    /// @param qy y of the query point.
    /// @param icurve_begin First clothoid.
    /// @param icurve_end Last clothoid.
    /// @param[out] x x of the closest point.
    /// @param[out] y y of the closest point.
    /// @param[out] s Its abscissa.
    /// @param[out] t Signed distance, positive on the left.
    /// @param[out] dst Distance.
    /// @param[out] icurve Index of its clothoid.
    /// @return 1 when the projection is orthogonal, -1 otherwise.
    integer closest_point_in_range_ISO(real_type qx,
                                       real_type qy,
                                       integer icurve_begin,
                                       integer icurve_end,
                                       real_type &x,
                                       real_type &y,
                                       real_type &s,
                                       real_type &t,
                                       real_type &dst,
                                       integer &icurve) const;
    /// @brief As closest_point_in_range_ISO(), t positive on the right.
    /// @param qx x of the query point.
    /// @param qy y of the query point.
    /// @param icurve_begin First clothoid.
    /// @param icurve_end Last clothoid.
    /// @param[out] x x of the closest point.
    /// @param[out] y y of the closest point.
    /// @param[out] s Its abscissa.
    /// @param[out] t Signed distance, positive on the right.
    /// @param[out] dst Distance.
    /// @param[out] icurve Index of its clothoid.
    /// @return As closest_point_in_range_ISO().
    integer closest_point_in_range_SAE(real_type qx,
                                       real_type qy,
                                       integer icurve_begin,
                                       integer icurve_end,
                                       real_type &x,
                                       real_type &y,
                                       real_type &s,
                                       real_type &t,
                                       real_type &dst,
                                       integer &icurve) const;
    /// @brief Closest point with the abscissa in [s_begin, s_end].
    /// @param qx x of the query point.
    /// @param qy y of the query point.
    /// @param s_begin First abscissa.
    /// @param s_end Last abscissa.
    /// @param[out] x x of the closest point.
    /// @param[out] y y of the closest point.
    /// @param[out] s Its abscissa.
    /// @param[out] t Signed distance, positive on the left.
    /// @param[out] dst Distance.
    /// @param[out] icurve Index of its clothoid.
    /// @return 1 when the projection is orthogonal, -1 otherwise.
    integer closest_point_in_s_range_ISO(real_type qx,
                                         real_type qy,
                                         real_type s_begin,
                                         real_type s_end,
                                         real_type &x,
                                         real_type &y,
                                         real_type &s,
                                         real_type &t,
                                         real_type &dst,
                                         integer &icurve) const;
    /// @brief As closest_point_in_s_range_ISO(), t positive on the right.
    /// @param qx x of the query point.
    /// @param qy y of the query point.
    /// @param s_begin First abscissa.
    /// @param s_end Last abscissa.
    /// @param[out] x x of the closest point.
    /// @param[out] y y of the closest point.
    /// @param[out] s Its abscissa.
    /// @param[out] t Signed distance, positive on the right.
    /// @param[out] dst Distance.
    /// @param[out] icurve Index of its clothoid.
    /// @return As closest_point_in_s_range_ISO().
    integer closest_point_in_s_range_SAE(real_type qx,
                                         real_type qy,
                                         real_type s_begin,
                                         real_type s_end,
                                         real_type &x,
                                         real_type &y,
                                         real_type &s,
                                         real_type &t,
                                         real_type &dst,
                                         integer &icurve) const;
    /// @brief Abscissa and signed distance of (x, y) from the clothoid closest to it.
    /// @param x x of the point.
    /// @param y y of the point.
    /// @param[out] s Abscissa.
    /// @param[out] t Signed distance, positive on the left.
    /// @return The index of the clothoid.
    integer findST1(real_type x, real_type y, real_type &s, real_type &t) const;
    /// @brief As the other findST1(), on the clothoids ibegin .. iend.
    /// @param ibegin First clothoid.
    /// @param iend Last clothoid.
    /// @param x x of the point.
    /// @param y y of the point.
    /// @param[out] s Abscissa.
    /// @param[out] t Signed distance, positive on the left.
    /// @return The index of the clothoid.
    integer findST1(integer ibegin, integer iend, real_type x, real_type y, real_type &s, real_type &t) const;

    /// @}

    /// @name Intersections with another list
    /// @{

    /// @brief True when the lists have a point in common.
    /// @param CL The other list.
    [[nodiscard]] bool collision(const ClothoidList &CL) const;
    /// @brief True when the offset curves have a point in common.
    /// @param offs Offset of this list, positive on the left.
    /// @param CL The other list.
    /// @param offs_C Its offset, positive on the left.
    [[nodiscard]] bool collision_ISO(real_type offs, const ClothoidList &CL, real_type offs_C) const;
    /// @brief Appends the intersections to ilist.
    /// @param CL The other list.
    /// @param[in,out] ilist The pairs (s, s_other) are appended.
    void intersect(const ClothoidList &CL, IntersectList &ilist) const;
    /// @brief Appends the intersections of the offset curves to ilist.
    /// @param offs Offset of this list, positive on the left.
    /// @param CL The other list.
    /// @param offs_obj Its offset, positive on the left.
    /// @param[in,out] ilist The pairs (s, s_other) are appended.
    void intersect_ISO(real_type offs, const ClothoidList &CL, real_type offs_obj, IntersectList &ilist) const;

    /// @}

    /// @name Files
    /// @{

    /// @brief Writes the table of the parameters, one clothoid per line.
    /// @param stream The stream.
    void export_table(std::ostream &stream) const;
    /// @brief Writes the list in the format of the original library.
    /// @param stream The stream.
    void save(std::ostream &stream) const;
    /// @brief Reads a list in the format of the original library, as the original does: without a header the
    /// reading stops, silently, at the first pair of lines that is not a segment; std::runtime_error for a
    /// curvature off by more than epsi, a segment that cannot be built, or a header that does not match.
    /// @param stream The stream.
    /// @param epsi Tolerance of the curvatures: |kappa - kappa_file| L at both ends.
    /// @param has_header True when the file starts with the line CLOTHOID_LIST and the number of segments.
    void load(std::istream &stream, real_type epsi = 1e-8, bool has_header = false);

    /// @}

    /// @brief A description of the list.
    [[nodiscard]] std::string info() const;
    using CurveAdapter::info;
  };

  /// @brief G2 Hermite interpolation with two clothoids.
  class CLOTHOIDS_COMPAT_DEPRECATED("clothoids::build_G2_2clothoids") G2solve2arc {
   public:
    /// @brief Solver with the default options.
    G2solve2arc() = default;
    /// @brief Solves between two states.
    /// @param x0 Initial x.
    /// @param y0 Initial y.
    /// @param theta0 Initial angle.
    /// @param kappa0 Initial curvature.
    /// @param x1 Final x.
    /// @param y1 Final y.
    /// @param theta1 Final angle.
    /// @param kappa1 Final curvature.
    /// @return The number of Newton steps, -1 when it fails.
    int build(real_type x0,
              real_type y0,
              real_type theta0,
              real_type kappa0,
              real_type x1,
              real_type y1,
              real_type theta1,
              real_type kappa1);
    /// @brief Tolerance of the Newton method.
    /// @param tol The tolerance.
    void set_tolerance(real_type tol);
    /// @brief Largest number of Newton steps.
    /// @param miter The number.
    void set_max_iter(integer miter);
    /// @brief First clothoid.
    [[nodiscard]] const ClothoidCurve &S0() const;
    /// @brief Second clothoid.
    [[nodiscard]] const ClothoidCurve &S1() const;

   private:
    clothoids::G2Options m_options{};
    ClothoidCurve m_S0{ "G2solve2arc_S0" };
    ClothoidCurve m_S1{ "G2solve2arc_S1" };
  };

  /// @brief G2 Hermite interpolation with clothoid, segment, clothoid.
  class CLOTHOIDS_COMPAT_DEPRECATED("clothoids::build_G2_CLC") G2solveCLC {
   public:
    /// @brief Solver with the default options.
    G2solveCLC() = default;
    /// @brief Solves between two states.
    /// @param x0 Initial x.
    /// @param y0 Initial y.
    /// @param theta0 Initial angle.
    /// @param kappa0 Initial curvature, not zero.
    /// @param x1 Final x.
    /// @param y1 Final y.
    /// @param theta1 Final angle.
    /// @param kappa1 Final curvature, not zero.
    /// @return The number of Newton steps, -1 when it fails.
    int build(real_type x0,
              real_type y0,
              real_type theta0,
              real_type kappa0,
              real_type x1,
              real_type y1,
              real_type theta1,
              real_type kappa1);
    /// @brief Tolerance of the Newton method.
    /// @param tol The tolerance.
    void set_tolerance(real_type tol);
    /// @brief Largest number of Newton steps.
    /// @param miter The number.
    void set_max_iter(integer miter);
    /// @brief First clothoid.
    [[nodiscard]] const ClothoidCurve &S0() const;
    /// @brief Middle segment.
    [[nodiscard]] const ClothoidCurve &SM() const;
    /// @brief Last clothoid.
    [[nodiscard]] const ClothoidCurve &S1() const;

   private:
    clothoids::G2Options m_options{};
    ClothoidCurve m_S0{ "G2solveCLC_S0" };
    ClothoidCurve m_SM{ "G2solveCLC_SM" };
    ClothoidCurve m_S1{ "G2solveCLC_S1" };
  };

  /// @brief G2 Hermite interpolation with three clothoids.
  class CLOTHOIDS_COMPAT_DEPRECATED("clothoids::build_G2_3clothoids") G2solve3arc {
   public:
    /// @brief Solver with the default options.
    G2solve3arc() = default;
    /// @brief Tolerance of the Newton method.
    /// @param tol The tolerance.
    void set_tolerance(real_type tol);
    /// @brief Largest number of Newton steps.
    /// @param miter The number.
    void set_max_iter(integer miter);
    /// @brief Solves between two states.
    /// @param x0 Initial x.
    /// @param y0 Initial y.
    /// @param theta0 Initial angle.
    /// @param kappa0 Initial curvature.
    /// @param x1 Final x.
    /// @param y1 Final y.
    /// @param theta1 Final angle.
    /// @param kappa1 Final curvature.
    /// @param Dmax Largest angle variation of the guess, 0 for the default.
    /// @param dmax Largest angle divergence of the guess, 0 for the default.
    /// @return The number of Newton steps, -1 when it fails.
    int build(real_type x0,
              real_type y0,
              real_type theta0,
              real_type kappa0,
              real_type x1,
              real_type y1,
              real_type theta1,
              real_type kappa1,
              real_type Dmax = 0,
              real_type dmax = 0);
    /// @brief Solves between two states with the lengths of the first and last clothoid assigned.
    /// @param s0 Length of the first clothoid.
    /// @param x0 Initial x.
    /// @param y0 Initial y.
    /// @param theta0 Initial angle.
    /// @param kappa0 Initial curvature.
    /// @param s1 Length of the last clothoid.
    /// @param x1 Final x.
    /// @param y1 Final y.
    /// @param theta1 Final angle.
    /// @param kappa1 Final curvature.
    /// @return The number of Newton steps, -1 when it fails.
    int build_fixed_length(real_type s0,
                           real_type x0,
                           real_type y0,
                           real_type theta0,
                           real_type kappa0,
                           real_type s1,
                           real_type x1,
                           real_type y1,
                           real_type theta1,
                           real_type kappa1);
    /// @brief First clothoid.
    [[nodiscard]] const ClothoidCurve &S0() const;
    /// @brief Last clothoid.
    [[nodiscard]] const ClothoidCurve &S1() const;
    /// @brief Middle clothoid.
    [[nodiscard]] const ClothoidCurve &SM() const;
    /// @brief Total length.
    [[nodiscard]] real_type total_length() const;
    /// @brief Total variation of the angle.
    [[nodiscard]] real_type theta_total_variation() const;
    /// @brief Total variation of the curvature.
    [[nodiscard]] real_type curvature_total_variation() const;
    /// @brief Integral of the squared curvature.
    [[nodiscard]] real_type integral_curvature2() const;
    /// @brief Integral of the squared jerk.
    [[nodiscard]] real_type integral_jerk2() const;
    /// @brief Integral of the squared snap.
    [[nodiscard]] real_type integral_snap2() const;
    /// @brief Range of the angle.
    /// @param[out] thMin Smallest angle.
    /// @param[out] thMax Largest angle.
    /// @return thMax - thMin.
    real_type theta_min_max(real_type &thMin, real_type &thMax) const;
    /// @brief Final minus initial angle.
    [[nodiscard]] real_type delta_theta() const;
    /// @brief Range of the curvature.
    /// @param[out] kMin Smallest curvature.
    /// @param[out] kMax Largest curvature.
    /// @return kMax - kMin.
    real_type curvature_min_max(real_type &kMin, real_type &kMax) const;
    /// @brief Angle at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type theta(real_type s) const;
    /// @brief Curvature at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type theta_D(real_type s) const;
    /// @brief Curvature derivative at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type theta_DD(real_type s) const;
    /// @brief 0.
    /// @param s Abscissa.
    [[nodiscard]] real_type theta_DDD(real_type s) const;
    /// @brief x at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type X(real_type s) const;
    /// @brief y at s.
    /// @param s Abscissa.
    [[nodiscard]] real_type Y(real_type s) const;
    /// @brief Initial x.
    [[nodiscard]] real_type x_begin() const;
    /// @brief Initial y.
    [[nodiscard]] real_type y_begin() const;
    /// @brief Initial curvature.
    [[nodiscard]] real_type kappa_begin() const;
    /// @brief Initial angle.
    [[nodiscard]] real_type theta_begin() const;
    /// @brief Final x.
    [[nodiscard]] real_type x_end() const;
    /// @brief Final y.
    [[nodiscard]] real_type y_end() const;
    /// @brief Final curvature.
    [[nodiscard]] real_type kappa_end() const;
    /// @brief Final angle.
    [[nodiscard]] real_type theta_end() const;
    /// @brief Angle, curvature and point at s.
    /// @param s Abscissa.
    /// @param[out] theta Angle.
    /// @param[out] kappa Curvature.
    /// @param[out] x x coordinate.
    /// @param[out] y y coordinate.
    void eval(real_type s, real_type &theta, real_type &kappa, real_type &x, real_type &y) const;
    /// @brief Point at s.
    /// @param s Abscissa.
    /// @param[out] x x coordinate.
    /// @param[out] y y coordinate.
    void eval(real_type s, real_type &x, real_type &y) const;
    /// @brief First derivative of the point at s.
    /// @param s Abscissa.
    /// @param[out] x_D x component.
    /// @param[out] y_D y component.
    void eval_D(real_type s, real_type &x_D, real_type &y_D) const;
    /// @brief Second derivative of the point at s.
    /// @param s Abscissa.
    /// @param[out] x_DD x component.
    /// @param[out] y_DD y component.
    void eval_DD(real_type s, real_type &x_DD, real_type &y_DD) const;
    /// @brief Third derivative of the point at s.
    /// @param s Abscissa.
    /// @param[out] x_DDD x component.
    /// @param[out] y_DDD y component.
    void eval_DDD(real_type s, real_type &x_DDD, real_type &y_DDD) const;
    /// @brief Point of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the left.
    /// @param[out] x x coordinate.
    /// @param[out] y y coordinate.
    void eval_ISO(real_type s, real_type offs, real_type &x, real_type &y) const;
    /// @brief First derivative of the point of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the left.
    /// @param[out] x_D x component.
    /// @param[out] y_D y component.
    void eval_ISO_D(real_type s, real_type offs, real_type &x_D, real_type &y_D) const;
    /// @brief Second derivative of the point of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the left.
    /// @param[out] x_DD x component.
    /// @param[out] y_DD y component.
    void eval_ISO_DD(real_type s, real_type offs, real_type &x_DD, real_type &y_DD) const;
    /// @brief Third derivative of the point of the offset curve at s.
    /// @param s Abscissa.
    /// @param offs Offset, positive on the left.
    /// @param[out] x_DDD x component.
    /// @param[out] y_DDD y component.
    void eval_ISO_DDD(real_type s, real_type offs, real_type &x_DDD, real_type &y_DDD) const;
    /// @brief Rotates the three clothoids about a point.
    /// @param angle Angle, counterclockwise.
    /// @param cx x of the center.
    /// @param cy y of the center.
    void rotate(real_type angle, real_type cx, real_type cy);
    /// @brief Translates the three clothoids.
    /// @param tx Shift of x.
    /// @param ty Shift of y.
    void translate(real_type tx, real_type ty);
    /// @brief Reverses the direction: the first clothoid becomes the last.
    void reverse();

   private:
    clothoids::ClothoidList as_list() const;
    void set(const clothoids::G2Solution<3> &sol);

    clothoids::G2ThreeClothoidOptions m_options{};
    ClothoidCurve m_S0{ "G2solve3arc_S0" };
    ClothoidCurve m_SM{ "G2solve3arc_SM" };
    ClothoidCurve m_S1{ "G2solve3arc_S1" };
  };

  /// @brief Functionals of the G2 splines: P1 and P2 the end conditions, P4 to P9 the optimal targets.
  enum class CLOTHOIDS_COMPAT_DEPRECATED("clothoids::SplineTarget") TargetType : integer {
    P1,  ///< Assigned end angles.
    P2,  ///< Closed spline.
    P3,  ///< Not provided.
    P4,  ///< Smallest curvature derivative at the ends.
    P5,  ///< Shortest first and last clothoid.
    P6,  ///< Shortest spline.
    P7,  ///< Smallest integral of the squared curvature.
    P8,  ///< Smallest integral of the squared curvature derivative.
    P9   ///< Smallest integral of the squared jerk.
  };

  /// @brief Name of a target, e.g. "P4".
  /// @param t The target.
  CLOTHOIDS_COMPAT_DEPRECATED("clothoids::to_string(SplineTarget)")
  [[nodiscard]] std::string_view to_string(TargetType t);

  /// @brief Angles of the G2 clothoid splines through points.
  class CLOTHOIDS_COMPAT_DEPRECATED("clothoids::spline_angles_G2 and clothoids::ClothoidList::build_G2")
      ClothoidSplineG2 {
   public:
    /// @brief Spline with the target P1.
    ClothoidSplineG2() = default;
    /// @brief Target P4.
    void setP4();
    /// @brief Target P5.
    void setP5();
    /// @brief Target P6.
    void setP6();
    /// @brief Target P7.
    void setP7();
    /// @brief Target P8.
    void setP8();
    /// @brief Target P9.
    void setP9();
    /// @brief The target.
    [[nodiscard]] TargetType get_target() const;
    /// @brief Stores the points.
    /// @param xvec x coordinates.
    /// @param yvec y coordinates.
    /// @param npts Number of points.
    void build(const real_type xvec[], const real_type yvec[], integer npts);
    /// @brief Angles of the spline of target P4 through the points; throws std::runtime_error when it fails.
    /// @param npts Number of points.
    /// @param xvec x coordinates.
    /// @param yvec y coordinates.
    /// @param[out] theta npts angles.
    void build(integer npts, const real_type xvec[], const real_type yvec[], real_type theta[]);
    /// @brief Angles of the spline with assigned end angles.
    /// @param npts Number of points.
    /// @param xvec x coordinates.
    /// @param yvec y coordinates.
    /// @param[out] theta npts angles.
    /// @param theta_init Initial angle.
    /// @param theta_end Final angle.
    /// @return False when it fails.
    bool build_P1(integer npts,
                  const real_type xvec[],
                  const real_type yvec[],
                  real_type theta[],
                  real_type theta_init,
                  real_type theta_end);
    /// @brief Angles of the closed spline.
    /// @param npts Number of points, the last one equal to the first one.
    /// @param xvec x coordinates.
    /// @param yvec y coordinates.
    /// @param[out] theta npts angles.
    /// @return False when it fails.
    bool build_P2(integer npts, const real_type xvec[], const real_type yvec[], real_type theta[]);
    /// @brief Angles of the spline of a target, P1 with the guessed end angles, P2 or P4 to P9.
    /// @param npts Number of points.
    /// @param xvec x coordinates.
    /// @param yvec y coordinates.
    /// @param[out] theta npts angles.
    /// @param tt The target.
    /// @return False when it fails or for P3.
    bool build_PN(integer npts, const real_type xvec[], const real_type yvec[], real_type theta[], TargetType tt);
    /// @brief Number of points.
    [[nodiscard]] integer numPnts() const;
    /// @brief Number of angles.
    [[nodiscard]] integer numTheta() const;
    /// @brief Number of constraints: npts for P1 and P2, npts - 2 for the others.
    [[nodiscard]] integer numConstraints() const;
    /// @brief Value of the functional of the target (P4 to P9) for the angles theta at the points.
    /// @param theta numTheta() angles.
    /// @param[out] f The value.
    /// @return False for the targets P1, P2 and P3, or when a clothoid between two points does not exist.
    bool objective(const real_type theta[], real_type &f) const;
    /// @brief Guess of the angles of the points, with their bounds, see xy_to_guess_angle().
    /// @param[out] theta_guess Guessed angles.
    /// @param[out] theta_min Lower bounds.
    /// @param[out] theta_max Upper bounds.
    void guess(real_type theta_guess[], real_type theta_min[], real_type theta_max[]) const;
    /// @brief A description of the spline.
    [[nodiscard]] std::string info() const;
    /// @brief Writes a description of the spline.
    /// @param stream The stream.
    void info(std::ostream &stream) const;

   private:
    TargetType m_tt{ TargetType::P1 };
    std::vector<real_type> m_x;
    std::vector<real_type> m_y;
  };

  /// @}

}  // namespace clothoids::compat

#if defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic pop
#elif defined(_MSC_VER)
#pragma warning(pop)
#endif
