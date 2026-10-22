/// @file
/// @brief Fresnel integrals and their generalized moments.
#pragma once

#include <array>
#include <cstddef>

#include "clothoids/config.hpp"
#include "clothoids/fwd.hpp"

namespace clothoids {

  /// @defgroup fresnel Fresnel integrals
  /// @brief Fresnel integrals and their generalized moments.
  ///
  /// @verbatim
  ///   C(x) = int_0^x cos(pi/2 t^2) dt        S(x) = int_0^x sin(pi/2 t^2) dt
  /// @endverbatim
  ///
  /// and, for the evaluation of the clothoids,
  ///
  /// @verbatim
  ///   X_k(a,b,c) = int_0^1 t^k cos(a/2 t^2 + b t + c) dt
  ///   Y_k(a,b,c) = int_0^1 t^k sin(a/2 t^2 + b t + c) dt
  /// @endverbatim
  ///
  /// The number of moments is a template parameter, so there is no runtime check and no dynamic storage.
  /// @{

  /// @brief Value of a pair of Fresnel-like integrals.
  struct FresnelCS {
    real_type C{ 0 };  ///< Cosine integral.
    real_type S{ 0 };  ///< Sine integral.
  };

  /// @brief Moments k = 0..N-1 of a pair of Fresnel-like integrals.
  /// @tparam N Number of moments.
  template <std::size_t N>
  struct FresnelMoments {
    std::array<real_type, N> C{};  ///< Cosine moments, C[k] for k = 0..N-1.
    std::array<real_type, N> S{};  ///< Sine moments, S[k] for k = 0..N-1.
  };

  /// @brief Largest number of moments computed by fresnel_moments() and generalized_fresnel_moments().
  inline constexpr std::size_t max_fresnel_moments = 5;

  /// @name Fresnel integrals
  /// @{

  /// @brief Fresnel integrals C(x) and S(x).
  /// @param x Upper limit of integration.
  /// @return C(x) and S(x).
  [[nodiscard]] FresnelCS fresnel_cs(real_type x) noexcept;

  /// @brief Moments of the Fresnel integrals: int_0^x t^k cos(pi/2 t^2) dt and int_0^x t^k sin(pi/2 t^2) dt.
  /// @tparam N Number of moments, 1 <= N <= max_fresnel_moments.
  /// @param x Upper limit of integration.
  /// @return The moments k = 0..N-1; k = 0 gives C(x) and S(x).
  template <std::size_t N>
  [[nodiscard]] FresnelMoments<N> fresnel_moments(real_type x) noexcept;

  /// @}

  /// @name Generalized Fresnel integrals
  /// @{

  /// @brief Generalized Fresnel integrals X_0(a,b,c) and Y_0(a,b,c).
  /// @param a Coefficient of t^2 / 2 in the phase.
  /// @param b Coefficient of t in the phase.
  /// @param c Constant term of the phase.
  /// @return X_0(a,b,c) and Y_0(a,b,c).
  [[nodiscard]] FresnelCS generalized_fresnel_cs(real_type a, real_type b, real_type c) noexcept;

  /// @brief Moments X_k(a,b,c) and Y_k(a,b,c) of the generalized Fresnel integrals.
  /// @tparam N Number of moments, 1 <= N <= max_fresnel_moments.
  /// @param a Coefficient of t^2 / 2 in the phase.
  /// @param b Coefficient of t in the phase.
  /// @param c Constant term of the phase.
  /// @return The moments k = 0..N-1.
  template <std::size_t N>
  [[nodiscard]] FresnelMoments<N> generalized_fresnel_moments(real_type a, real_type b, real_type c) noexcept;

  /// @brief Moments X_k(a,b,c) and Y_k(a,b,c), with cos(c) and sin(c) given in place of c.
  ///
  /// Saves two trigonometric evaluations when c does not change between calls.
  /// @tparam N Number of moments, 1 <= N <= max_fresnel_moments.
  /// @param a Coefficient of t^2 / 2 in the phase.
  /// @param b Coefficient of t in the phase.
  /// @param cos_c Cosine of the constant term c of the phase.
  /// @param sin_c Sine of the constant term c of the phase.
  /// @return The moments k = 0..N-1.
  template <std::size_t N>
  [[nodiscard]] FresnelMoments<N> generalized_fresnel_moments(real_type a,
                                                              real_type b,
                                                              real_type cos_c,
                                                              real_type sin_c) noexcept;

  /// @}

  /// @}

  /// @cond INTERNAL
  // The templates are instantiated in fresnel.cpp for every supported N.
  extern template FresnelMoments<1> fresnel_moments<1>(real_type) noexcept;
  extern template FresnelMoments<2> fresnel_moments<2>(real_type) noexcept;
  extern template FresnelMoments<3> fresnel_moments<3>(real_type) noexcept;
  extern template FresnelMoments<4> fresnel_moments<4>(real_type) noexcept;
  extern template FresnelMoments<5> fresnel_moments<5>(real_type) noexcept;

  extern template FresnelMoments<1> generalized_fresnel_moments<1>(real_type, real_type, real_type) noexcept;
  extern template FresnelMoments<2> generalized_fresnel_moments<2>(real_type, real_type, real_type) noexcept;
  extern template FresnelMoments<3> generalized_fresnel_moments<3>(real_type, real_type, real_type) noexcept;
  extern template FresnelMoments<4> generalized_fresnel_moments<4>(real_type, real_type, real_type) noexcept;
  extern template FresnelMoments<5> generalized_fresnel_moments<5>(real_type, real_type, real_type) noexcept;

  extern template FresnelMoments<1> generalized_fresnel_moments<1>(real_type, real_type, real_type, real_type) noexcept;
  extern template FresnelMoments<2> generalized_fresnel_moments<2>(real_type, real_type, real_type, real_type) noexcept;
  extern template FresnelMoments<3> generalized_fresnel_moments<3>(real_type, real_type, real_type, real_type) noexcept;
  extern template FresnelMoments<4> generalized_fresnel_moments<4>(real_type, real_type, real_type, real_type) noexcept;
  extern template FresnelMoments<5> generalized_fresnel_moments<5>(real_type, real_type, real_type, real_type) noexcept;
  /// @endcond

}  // namespace clothoids
