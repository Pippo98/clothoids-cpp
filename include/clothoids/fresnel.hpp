// Fresnel integrals and their generalized moments.
//
//   C(x) = int_0^x cos(pi/2 t^2) dt        S(x) = int_0^x sin(pi/2 t^2) dt
//
// and, for the clothoid evaluation,
//
//   X_k(a,b,c) = int_0^1 t^k cos(a/2 t^2 + b t + c) dt
//   Y_k(a,b,c) = int_0^1 t^k sin(a/2 t^2 + b t + c) dt
//
// The number of moments is a template parameter, so there is no runtime check
// and no dynamic storage.
#pragma once

#include <array>
#include <cstddef>

#include "clothoids/config.hpp"

namespace clothoids {

  // Value of a pair of Fresnel-like integrals (cosine and sine part).
  struct FresnelCS {
    real_type C{ 0 };
    real_type S{ 0 };
  };

  // Moments k = 0..N-1 of a pair of Fresnel-like integrals.
  template <std::size_t N>
  struct FresnelMoments {
    std::array<real_type, N> C{};
    std::array<real_type, N> S{};
  };

  // Largest number of moments supported by generalized_fresnel_moments.
  inline constexpr std::size_t max_fresnel_moments = 5;

  // C(x) and S(x).
  [[nodiscard]] FresnelCS fresnel_cs(real_type x) noexcept;

  // Moments int_0^x t^k cos(pi/2 t^2) dt and int_0^x t^k sin(pi/2 t^2) dt for
  // k = 0..N-1 (k = 0 gives C(x) and S(x)).
  template <std::size_t N>
  [[nodiscard]] FresnelMoments<N> fresnel_moments(real_type x) noexcept;

  // X_0(a,b,c) and Y_0(a,b,c).
  [[nodiscard]] FresnelCS generalized_fresnel_cs(real_type a,
                                                 real_type b,
                                                 real_type c) noexcept;

  // X_k(a,b,c) and Y_k(a,b,c) for k = 0..N-1, 1 <= N <= 5.
  template <std::size_t N>
  [[nodiscard]] FresnelMoments<N>
  generalized_fresnel_moments(real_type a, real_type b, real_type c) noexcept;

  // As above, with cos(c) and sin(c) in place of c: saves two trigonometric
  // evaluations when c does not change between calls.
  template <std::size_t N>
  [[nodiscard]] FresnelMoments<N> generalized_fresnel_moments(
      real_type a,
      real_type b,
      real_type cos_c,
      real_type sin_c) noexcept;

  // The templates are instantiated in fresnel.cpp for every supported N.
  extern template FresnelMoments<1> fresnel_moments<1>(real_type) noexcept;
  extern template FresnelMoments<2> fresnel_moments<2>(real_type) noexcept;
  extern template FresnelMoments<3> fresnel_moments<3>(real_type) noexcept;
  extern template FresnelMoments<4> fresnel_moments<4>(real_type) noexcept;
  extern template FresnelMoments<5> fresnel_moments<5>(real_type) noexcept;
  extern template FresnelMoments<1>
      generalized_fresnel_moments<1>(real_type, real_type, real_type) noexcept;
  extern template FresnelMoments<2>
      generalized_fresnel_moments<2>(real_type, real_type, real_type) noexcept;
  extern template FresnelMoments<3>
      generalized_fresnel_moments<3>(real_type, real_type, real_type) noexcept;
  extern template FresnelMoments<4>
      generalized_fresnel_moments<4>(real_type, real_type, real_type) noexcept;
  extern template FresnelMoments<5>
      generalized_fresnel_moments<5>(real_type, real_type, real_type) noexcept;

  extern template FresnelMoments<1> generalized_fresnel_moments<1>(
      real_type,
      real_type,
      real_type,
      real_type) noexcept;
  extern template FresnelMoments<2> generalized_fresnel_moments<2>(
      real_type,
      real_type,
      real_type,
      real_type) noexcept;
  extern template FresnelMoments<3> generalized_fresnel_moments<3>(
      real_type,
      real_type,
      real_type,
      real_type) noexcept;
  extern template FresnelMoments<4> generalized_fresnel_moments<4>(
      real_type,
      real_type,
      real_type,
      real_type) noexcept;
  extern template FresnelMoments<5> generalized_fresnel_moments<5>(
      real_type,
      real_type,
      real_type,
      real_type) noexcept;

}  // namespace clothoids
