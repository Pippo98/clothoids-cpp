// A sequence of clothoids parametrized by the cumulated arc length.
//
// ClothoidListBase holds all the algorithms; the storage of the segments comes
// from the derived class:
//
//   ClothoidList       grows on the heap, copyable;
//   FixedClothoidList  fixed capacity on memory given by the caller (e.g.
//                      static arrays, see ClothoidListBuffer): never
//                      allocates, not copyable.
//
// The builders that solve for the spline angles need list_workspace_size(n)
// reals of scratch memory; ClothoidList also has overloads that allocate it.
//
// Evaluation at an abscissa s outside [0, length()] extends the first or the
// last segment, unless the list is closed: then s is wrapped.
#pragma once

#include <array>
#include <cstddef>
#include <span>
#include <vector>

#include "clothoids/clothoid_curve.hpp"
#include "clothoids/config.hpp"
#include "clothoids/g2_hermite.hpp"
#include "clothoids/spline_g2.hpp"
#include "clothoids/types.hpp"

namespace clothoids {

  // Reals of scratch memory needed by the list builders for npts points.
  [[nodiscard]] std::size_t list_workspace_size(std::size_t npts) noexcept;

  // list_workspace_size(NPTS) as a constant expression, to size static
  // storage: std::array<double, list_workspace_size_v<32>>.
  template <std::size_t NPTS>
  inline constexpr std::size_t
      list_workspace_size_v = NPTS + spline_workspace_size_v<NPTS>;

  // Storage for a FixedClothoidList of up to N segments, e.g. in static
  // memory: FixedClothoidList list(buffer.segments, buffer.abscissae).
  template <std::size_t N>
  struct ClothoidListBuffer {
    std::array<ClothoidCurve, N> segments{};
    std::array<real_type, N + 1> abscissae{};
  };

  // Angles at the three points of the biarc through them (used to guess the
  // tangents of a G1 list).
  struct ThreePointAngles {
    bool ok{ false };
    real_type theta_begin{ 0 };
    real_type theta_middle{ 0 };
    real_type theta_end{ 0 };
  };

  [[nodiscard]] ThreePointAngles three_point_angles(Vec2 p0,
                                                    Vec2 p1,
                                                    Vec2 p2) noexcept;

  // Segment index and local abscissa of a list abscissa.
  struct SegmentLocation {
    std::size_t index{ 0 };
    real_type s{ 0 };
  };

  class ClothoidListBase {
   public:
    ClothoidListBase(const ClothoidListBase &)            = delete;
    ClothoidListBase &operator=(const ClothoidListBase &) = delete;

    // -- building
    // ---------------------------------------------------------------

    // Remove the segments (the storage is kept) and open the list.
    void clear() noexcept;

    // Replace the content with a copy of `other`.
    Status assign(const ClothoidListBase &other);

    // Append a segment; it is not checked that it starts where the list ends.
    // Returns false if the capacity is exhausted.
    bool push_back(const ClothoidCurve &c);
    // Append a segment starting at the end of the (not empty) list.
    bool push_back(real_type kappa0, real_type dkappa, real_type length);
    // Append the segments of a G2 Hermite solution.
    bool push_back(const G2Solution<2> &sol);
    bool push_back(const G2Solution<3> &sol);
    // Append the G1 clothoid from the end of the (not empty) list to
    // (x1, y1, theta1).
    Status push_back_G1(real_type x1, real_type y1, real_type theta1);

    // G1 list through the points with the given angles.
    Status build_G1(std::span<const real_type> x,
                    std::span<const real_type> y,
                    std::span<const real_type> theta);

    // G1 list through the points; the angles are those of the biarcs through
    // each triple of consecutive points.
    Status build_G1(std::span<const real_type> x, std::span<const real_type> y);

    // G2 spline with assigned initial and final angle (target P1).
    Status build_G2(std::span<const real_type> x,
                    std::span<const real_type> y,
                    real_type theta_init,
                    real_type theta_end,
                    std::span<real_type> workspace,
                    const SplineOptions &options = {});

    // G2 spline with assigned angle and curvature at both ends: the spline
    // of target P1 whose first and last segments are replaced by the
    // three-arc G2 Hermite solution (n + 3 segments, 3 when n = 2).
    Status build_G2(std::span<const real_type> x,
                    std::span<const real_type> y,
                    real_type theta_init,
                    real_type kappa_init,
                    real_type theta_end,
                    real_type kappa_end,
                    std::span<real_type> workspace,
                    const SplineOptions &options = {});

    // Closed G2 spline (target P2); the last point must coincide with the
    // first one. The list is marked as closed.
    Status build_G2_cyclic(std::span<const real_type> x,
                           std::span<const real_type> y,
                           std::span<real_type> workspace,
                           const SplineOptions &options = {});

    // G2 spline whose free angles minimize `target` (targets P4 .. P9).
    Status build_G2_optimal(std::span<const real_type> x,
                            std::span<const real_type> y,
                            SplineTarget target,
                            std::span<real_type> workspace,
                            const SplineOptions &options = {});

    // -- queries
    // ----------------------------------------------------------------

    [[nodiscard]] std::size_t num_segments() const noexcept;
    [[nodiscard]] bool empty() const noexcept;
    // Largest number of segments the current storage can hold.
    [[nodiscard]] std::size_t capacity() const noexcept;
    [[nodiscard]] const ClothoidCurve &segment(std::size_t i) const noexcept;
    [[nodiscard]] std::span<const ClothoidCurve> segments() const noexcept;
    // Abscissa of the start of each segment followed by the total length
    // (num_segments() + 1 values, empty for an empty list).
    [[nodiscard]] std::span<const real_type> abscissae() const noexcept;
    [[nodiscard]] real_type length() const noexcept;

    void make_closed() noexcept;
    void make_open() noexcept;
    [[nodiscard]] bool is_closed() const noexcept;

    // Index of the segment containing s (binary search).
    [[nodiscard]] std::size_t find_segment(real_type s) const noexcept;
    // Segment index and local abscissa of s (binary search).
    [[nodiscard]] SegmentLocation locate(real_type s) const noexcept;
    // As locate(s), checking first segment `hint` and the next one: O(1)
    // when the list is sampled in order.
    [[nodiscard]] SegmentLocation locate(real_type s,
                                         std::size_t hint) const noexcept;

    // -- evaluation (the list must not be empty)
    // --------------------------------

    [[nodiscard]] Vec2 eval(real_type s) const noexcept;
    [[nodiscard]] Vec2 eval_D(real_type s) const noexcept;
    [[nodiscard]] Vec2 eval_DD(real_type s) const noexcept;
    [[nodiscard]] Vec2 eval_DDD(real_type s) const noexcept;
    [[nodiscard]] Vec2 eval_ISO(real_type s, real_type offset) const noexcept;
    [[nodiscard]] Vec2 eval_ISO_D(real_type s, real_type offset) const noexcept;
    [[nodiscard]] Vec2 eval_ISO_DD(real_type s,
                                   real_type offset) const noexcept;
    [[nodiscard]] Vec2 eval_ISO_DDD(real_type s,
                                    real_type offset) const noexcept;
    [[nodiscard]] real_type X(real_type s) const noexcept;
    [[nodiscard]] real_type Y(real_type s) const noexcept;
    [[nodiscard]] real_type theta(real_type s) const noexcept;
    [[nodiscard]] real_type kappa(real_type s) const noexcept;
    [[nodiscard]] real_type kappa_D(real_type s) const noexcept;
    [[nodiscard]] Vec2 tangent(real_type s) const noexcept;
    [[nodiscard]] Vec2 normal(real_type s) const noexcept;
    [[nodiscard]] CurveState state(real_type s) const noexcept;

    [[nodiscard]] CurveState state_begin() const noexcept;
    [[nodiscard]] CurveState state_end() const noexcept;
    [[nodiscard]] real_type x_begin() const noexcept;
    [[nodiscard]] real_type y_begin() const noexcept;
    [[nodiscard]] real_type theta_begin() const noexcept;
    [[nodiscard]] real_type kappa_begin() const noexcept;
    [[nodiscard]] real_type x_end() const noexcept;
    [[nodiscard]] real_type y_end() const noexcept;
    [[nodiscard]] real_type theta_end() const noexcept;
    [[nodiscard]] real_type kappa_end() const noexcept;

    // -- transformations ------------------------------------------------------

    void translate(real_type dx, real_type dy) noexcept;
    void rotate(real_type angle, real_type cx, real_type cy) noexcept;
    // Scale by factor > 0 around the initial point.
    void scale(real_type factor) noexcept;
    // Traverse the list in the opposite direction (theta(s) stays
    // continuous).
    void reverse() noexcept;

   protected:
    ClothoidListBase() noexcept = default;
    ~ClothoidListBase()         = default;

    // Storage for `capacity` segments: segments[0..capacity) and
    // abscissae[0..capacity]; the content is not touched.
    void set_storage(ClothoidCurve *segments,
                     real_type *abscissae,
                     std::size_t capacity) noexcept;
    // Number of segments and closure flag, for a list copied or moved into
    // new storage.
    void set_content(std::size_t num_segments, bool closed) noexcept;

   private:
    // Make room for nseg segments; false if it is not possible.
    virtual bool reserve_storage(std::size_t nseg) = 0;

    [[nodiscard]] real_type wrap(real_type s) const noexcept;
    [[nodiscard]] std::size_t last() const noexcept;
    void adjust_angles() noexcept;
    void update_abscissae() noexcept;

    ClothoidCurve *m_segments{ nullptr };
    real_type *m_s{ nullptr };  // m_s[i] = abscissa of the start of segment i
    std::size_t m_size{ 0 };
    std::size_t m_capacity{ 0 };
    bool m_closed{ false };
  };

  // List with storage on the heap.
  class ClothoidList final : public ClothoidListBase {
   public:
    ClothoidList() noexcept;
    ClothoidList(const ClothoidList &other);
    ClothoidList(ClothoidList &&other) noexcept;
    ClothoidList &operator=(const ClothoidList &other);
    ClothoidList &operator=(ClothoidList &&other) noexcept;
    ~ClothoidList();

    // Make room for nseg segments.
    void reserve(std::size_t nseg);

    // The builders taking a workspace, plus overloads that allocate it.
    using ClothoidListBase::build_G2;
    using ClothoidListBase::build_G2_cyclic;
    using ClothoidListBase::build_G2_optimal;

    Status build_G2(std::span<const real_type> x,
                    std::span<const real_type> y,
                    real_type theta_init,
                    real_type theta_end,
                    const SplineOptions &options = {});
    Status build_G2(std::span<const real_type> x,
                    std::span<const real_type> y,
                    real_type theta_init,
                    real_type kappa_init,
                    real_type theta_end,
                    real_type kappa_end,
                    const SplineOptions &options = {});
    Status build_G2_cyclic(std::span<const real_type> x,
                           std::span<const real_type> y,
                           const SplineOptions &options = {});
    Status build_G2_optimal(std::span<const real_type> x,
                            std::span<const real_type> y,
                            SplineTarget target,
                            const SplineOptions &options = {});

   private:
    bool reserve_storage(std::size_t nseg) override;
    void adopt_storage() noexcept;

    std::vector<ClothoidCurve> m_segment_storage;
    std::vector<real_type> m_abscissa_storage;
  };

  // List on caller-provided storage of fixed capacity; never allocates.
  class FixedClothoidList final : public ClothoidListBase {
   public:
    // Capacity: min(segments.size(), abscissae.size() - 1) segments. The
    // storage must outlive the list.
    FixedClothoidList(std::span<ClothoidCurve> segments,
                      std::span<real_type> abscissae) noexcept;

   private:
    bool reserve_storage(std::size_t nseg) noexcept override;
  };

}  // namespace clothoids
