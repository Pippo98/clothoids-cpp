/// @file
/// @brief Forward declarations of the types of the library.
///
/// For headers that only name the types (references, pointers, return types of declarations): this header includes
/// only `<cstddef>`, `<cstdint>` and config.hpp, while the full headers pull in `<span>`, `<array>` and
/// `<string_view>`, about 50 thousand preprocessed lines. The headers that define the types include this one, so the
/// declarations are checked against the definitions.
#pragma once

#include <cstddef>
#include <cstdint>

#include "clothoids/config.hpp"  // IWYU pragma: export (real_type)

namespace clothoids {

  // types.hpp
  struct Vec2;
  struct Pose;
  struct EndCondition;
  struct CurveState;
  struct Interval;
  struct BoundingBox;
  struct ClosestPoint;
  struct Intersection;
  struct IntersectionResult;
  struct SampleResult;
  enum class [[nodiscard]] Status : std::uint8_t;

  // fresnel.hpp
  struct FresnelCS;
  template <std::size_t N>
  struct FresnelMoments;

  // clothoid_curve.hpp
  class ClothoidCurve;

  // g1.hpp
  struct G1Options;
  struct G1Result;
  struct AngleSensitivity;
  struct G1Derivatives;
  struct G1ResultD;
  struct AngleSensitivity2;
  struct G1SecondDerivatives;
  struct G1ResultDD;

  // g2_hermite.hpp
  struct G2Options;
  struct G2ThreeClothoidOptions;
  template <std::size_t N>
  struct G2Solution;

  // spline_g2.hpp
  enum class SplineTarget : std::uint8_t;
  struct SplineOptions;
  struct SplineResult;

  // arcs.hpp
  struct ArcResult;
  struct BiarcResult;

  // dubins.hpp
  enum class DubinsType : std::uint8_t;
  struct DubinsDerivatives;
  struct DubinsResult;
  enum class Dubins3pMethod : std::uint8_t;
  struct Dubins3pOptions;
  struct Dubins3pResult;

  // reeds_shepp.hpp
  enum class ReedsSheppMethod : std::uint8_t;
  struct ReedsSheppResult;

  // clothoid_list.hpp
  template <std::size_t N>
  struct ClothoidListBuffer;
  struct SegmentLocation;
  struct JointGap;
  class ClothoidListBase;
  class ClothoidList;
  class FixedClothoidList;
  struct ThreePointAngles;

  // io.hpp
  struct LoadOptions;
  struct LoadResult;

}  // namespace clothoids
