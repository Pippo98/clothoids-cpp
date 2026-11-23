// Intersections of two clothoid arcs, or of their offset curves (private header). Nothing here allocates.
#pragma once

#include <array>
#include <cstddef>
#include <span>

#include "clothoids/clothoid_curve.hpp"
#include "clothoids/config.hpp"
#include "clothoids/types.hpp"

namespace clothoids::detail {

  // A point common to two arcs, or a stretch they share, by its abscissae on each arc.
  struct ArcIntersection {
    real_type s1{ 0 };
    real_type s2{ 0 };
    real_type s1_end{ 0 };  // end of a shared stretch, s1 < s1_end; s1 for a point
    real_type s2_end{ 0 };  // s2 for a point
    bool overlap{ false };
  };

  // Receives the intersections found; returning false stops the search (a collision test needs one).
  class IntersectionSink {
   public:
    virtual bool add(const ArcIntersection &x) noexcept = 0;

   protected:
    IntersectionSink()                                    = default;
    IntersectionSink(const IntersectionSink &)            = default;
    IntersectionSink &operator=(const IntersectionSink &) = default;
    ~IntersectionSink()                                   = default;
  };

  // Tolerances for curves of size `scale` (their largest coordinate or length, at least 1).
  struct IntersectionTolerance {
    real_type distance;   // points closer than this are common to the two curves
    real_type length;     // near-parallel pieces are not split below this length
    real_type curvature;  // coincident stretches have the same curvature within this
    real_type abscissa;   // intersections closer than this in both abscissae are the same one
  };

  [[nodiscard]] IntersectionTolerance intersection_tolerance(real_type scale) noexcept;

  // Size of an offset arc for intersection_tolerance(): a bound on its coordinates, at least its length.
  [[nodiscard]] real_type intersection_scale(const ClothoidCurve &c, real_type offset) noexcept;

  // The parts of an arc where the angle is monotone and its offset curve has no cusp: their ends in [0, L], and the
  // points of the offset curve there. A list prepares them once for all the pairs of segments where one takes part.
  // Trivially constructible, so that a cache of them on the stack costs nothing until it is used.
  struct ArcParts {
    std::array<real_type, 4> s;
    std::array<real_type, 4> x;
    std::array<real_type, 4> y;
    std::size_t n;

    [[nodiscard]] Vec2 point(std::size_t i) const noexcept {
      return { x[i], y[i] };
    }
  };

  [[nodiscard]] ArcParts arc_parts(const ClothoidCurve &c, real_type offset) noexcept;

  // Calls sink.add() for each intersection of the offset curves c1.eval_ISO(s, o1), s in [0, c1.length()], and
  // c2.eval_ISO(t, o2), t in [0, c2.length()]: each crossing and tangent contact once (up to rounding), each shared
  // stretch in one or more consecutive pieces (normalize_intersections() joins them). Returns false when the sink
  // stopped the search.
  bool intersect_arcs(const ClothoidCurve &c1,
                      real_type o1,
                      const ClothoidCurve &c2,
                      real_type o2,
                      const IntersectionTolerance &tol,
                      IntersectionSink &sink) noexcept;

  // As above, with the parts of the arcs prepared by arc_parts(c1, o1) and arc_parts(c2, o2).
  bool intersect_arcs(const ClothoidCurve &c1,
                      real_type o1,
                      const ArcParts &parts1,
                      const ClothoidCurve &c2,
                      real_type o2,
                      const ArcParts &parts2,
                      const IntersectionTolerance &tol,
                      IntersectionSink &sink) noexcept;

  // Writes the intersections to out, and counts those that do not fit.
  class IntersectionCollector {
   public:
    // With stop_at_first, add() asks to stop the search at the first intersection (a collision test).
    IntersectionCollector(std::span<Intersection> out, bool stop_at_first) noexcept
        : m_out(out),
          m_stop(stop_at_first) {}

    bool add(const Intersection &x) noexcept {
      ++m_count;
      if (m_stored < m_out.size()) {
        m_out[m_stored++] = x;
      }
      return !m_stop;
    }

    [[nodiscard]] std::size_t count() const noexcept {
      return m_count;
    }

    // Normalizes the intersections written (see normalize_intersections()).
    [[nodiscard]] IntersectionResult finish(real_type abscissa_tolerance) noexcept;

    // The intersections written, after finish().
    [[nodiscard]] std::span<Intersection> written() const noexcept {
      return m_out.first(m_written);
    }

   private:
    std::span<Intersection> m_out;
    bool m_stop;
    std::size_t m_count{ 0 };
    std::size_t m_stored{ 0 };
    std::size_t m_written{ 0 };
  };

  // Sorts the intersections by (s1, s2), joins the shared stretches that continue each other, and removes the points
  // found twice and those on a shared stretch. Returns the number of intersections left at the front of x.
  [[nodiscard]] std::size_t normalize_intersections(std::span<Intersection> x, real_type abscissa_tolerance) noexcept;

}  // namespace clothoids::detail
