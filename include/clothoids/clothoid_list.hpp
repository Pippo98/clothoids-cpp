/// @file
/// @brief A sequence of clothoids parametrized by the cumulated arc length.
#pragma once

#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <span>
#include <vector>

#include "clothoids/arcs.hpp"
#include "clothoids/clothoid_curve.hpp"
#include "clothoids/config.hpp"
#include "clothoids/dubins.hpp"
#include "clothoids/g2_hermite.hpp"
#include "clothoids/reeds_shepp.hpp"
#include "clothoids/spline_g2.hpp"
#include "clothoids/types.hpp"

namespace clothoids {

  /// @defgroup list Clothoid lists
  /// @brief A sequence of clothoids parametrized by the cumulated arc length.
  ///
  /// ClothoidListBase holds all the algorithms; the storage of the segments comes from the derived class:
  /// - ClothoidList grows on the heap and is copyable;
  /// - FixedClothoidList has a fixed capacity on memory given by the caller (e.g. static arrays, see
  ///   ClothoidListBuffer): it never allocates and is not copyable.
  ///
  /// The operations that can fail return a Status: Status::capacity_exceeded when a fixed storage is full,
  /// Status::out_of_memory when a heap allocation fails (ClothoidList allocates with the non-throwing operator new).
  /// Every function is noexcept but the copy constructor and the copy assignment of ClothoidList, which cannot return
  /// a Status: they throw std::bad_alloc (see ClothoidList).
  ///
  /// The builders that solve for the spline angles need list_workspace_size(n) reals of scratch memory; ClothoidList
  /// also has overloads that allocate it.
  ///
  /// Evaluation at an abscissa s outside [0, length()] extends the first or the last segment, unless the list is
  /// closed: then s is wrapped.
  ///
  /// The closest point queries use a spatial index: a complete binary tree of the bounding boxes of the segments,
  /// whose nodes cover runs of consecutive segments. The functions that change the list keep it up to date (push_back()
  /// in O(log n)), so the queries only read it and are thread safe. ClothoidList always has the index;
  /// FixedClothoidList has it when it is given list_index_size(capacity) boxes of storage, else the queries scan the
  /// segments.
  /// @{

  /// @name List workspace
  /// @{

  /// @brief Number of reals of the workspace of the list builders.
  /// @param npts Number of points.
  [[nodiscard]] std::size_t list_workspace_size(std::size_t npts) noexcept;

  /// @brief list_workspace_size(NPTS) as a constant expression, to size static storage.
  ///
  /// For example `std::array<double, list_workspace_size_v<32>> workspace;`.
  /// @tparam NPTS Number of points.
  template <std::size_t NPTS>
  inline constexpr std::size_t list_workspace_size_v = NPTS + spline_workspace_size_v<NPTS>;

  /// @}

  /// @name Spatial index size
  /// @{

  /// @brief Number of boxes of the spatial index of a list of a given capacity, 2 bit_ceil(nseg).
  /// @param nseg Capacity of the list, in segments.
  [[nodiscard]] std::size_t list_index_size(std::size_t nseg) noexcept;

  /// @brief list_index_size(N) as a constant expression, to size static storage.
  /// @tparam N Capacity of the list, in segments.
  template <std::size_t N>
  inline constexpr std::size_t list_index_size_v = N == 0 ? 0 : 2 * std::bit_ceil(N);

  /// @}

  /// @brief Storage for a FixedClothoidList of up to N segments, e.g. in static memory.
  ///
  /// For example `FixedClothoidList list(buffer.segments, buffer.abscissae, buffer.index);`; without `buffer.index`
  /// the list has no spatial index. A power of two N wastes no space in the index.
  /// @tparam N Number of segments.
  template <std::size_t N>
  struct ClothoidListBuffer {
    std::array<ClothoidCurve, N> segments{};                ///< Storage of the segments.
    std::array<real_type, N + 1> abscissae{};               ///< Storage of the abscissae of the breakpoints.
    std::array<BoundingBox, list_index_size_v<N>> index{};  ///< Storage of the spatial index.
  };

  /// @brief Segment index and local abscissa of a list abscissa, see ClothoidListBase::locate().
  struct SegmentLocation {
    std::size_t index{ 0 };  ///< Index of the segment.
    real_type s{ 0 };        ///< Abscissa on the segment.
  };

  /// @brief The pair of segments where a collision check of two lists, or of a list and an arc, last found a
  /// collision: see ClothoidListBase::collision(const ClothoidListBase &, CollisionHint &, real_type, real_type).
  ///
  /// Checks repeated on lists that move or change little mostly collide where they did before: a check with a hint
  /// solves that pair first, and stores in it the pair where it finds a collision. A hint is kept by the caller, one
  /// per pair of lists; a default one, or one with a segment past the end of its list, is ignored.
  struct CollisionHint {
    static constexpr std::size_t none = static_cast<std::size_t>(-1);  ///< No segment.
    std::size_t segment1{ none };                                      ///< Segment of the list checked.
    std::size_t segment2{ none };                                      ///< Segment of the other list, 0 for an arc.
  };

  /// @brief Jumps at a joint of a list: the start of a segment minus the end of the previous one, see
  /// ClothoidListBase::joint_gap().
  struct JointGap {
    real_type x{ 0 };      ///< Jump of the x coordinate.
    real_type y{ 0 };      ///< Jump of the y coordinate.
    real_type theta{ 0 };  ///< Jump of the angle, modulo 2 pi: in [-pi, pi].
    real_type kappa{ 0 };  ///< Jump of the curvature.
  };

  /// @brief Sequence of clothoids parametrized by the cumulated arc length: the algorithms of the lists.
  ///
  /// The storage of the segments comes from the derived classes ClothoidList and FixedClothoidList. The builders
  /// replace the content of the list; when they fail the list is left empty or unchanged.
  class ClothoidListBase {
   public:
    /// @brief Not copyable through the base class: see assign().
    ClothoidListBase(const ClothoidListBase &) = delete;
    /// @brief Not copyable through the base class: see assign().
    ClothoidListBase &operator=(const ClothoidListBase &) = delete;

    /// @name Building segment by segment
    /// @{

    /// @brief Removes the segments (the storage is kept) and opens the list.
    void clear() noexcept;

    /// @brief Replaces the content with a copy of another list.
    /// @param other The list to copy.
    /// @return Status::capacity_exceeded or Status::out_of_memory when the segments of @p other do not fit in the
    ///         storage; the list is unchanged then.
    Status assign(const ClothoidListBase &other) noexcept;

    /// @brief Appends a segment; it is not checked that it starts where the list ends.
    /// @param c The segment.
    /// @return Status::capacity_exceeded or Status::out_of_memory when the storage cannot hold one more segment; the
    ///         list is unchanged then.
    Status push_back(const ClothoidCurve &c) noexcept;

    /// @brief Appends a segment starting at the end of the list, with its final angle.
    /// @param kappa0 Initial curvature of the segment.
    /// @param dkappa Derivative of the curvature of the segment.
    /// @param length Length of the segment.
    /// @return As push_back(const ClothoidCurve &).
    /// @pre The list is not empty.
    Status push_back(real_type kappa0, real_type dkappa, real_type length) noexcept;

    /// @brief Appends the two segments of a G2 Hermite solution, or none of them.
    /// @param sol The solution, see build_G2_2clothoids().
    /// @return As push_back(const ClothoidCurve &).
    Status push_back(const G2Solution<2> &sol) noexcept;

    /// @brief Appends the three segments of a G2 Hermite solution, or none of them.
    /// @param sol The solution, see build_G2_3clothoids().
    /// @return As push_back(const ClothoidCurve &).
    Status push_back(const G2Solution<3> &sol) noexcept;

    /// @brief Appends the two arcs of a biarc, or none of them.
    /// @param biarc The biarc, see build_biarc().
    /// @return As push_back(const ClothoidCurve &).
    Status push_back(const BiarcResult &biarc) noexcept;

    /// @brief Appends the three segments of a Dubins path, or none of them; those of length 0 too.
    /// @param path The path, see build_dubins().
    /// @return As push_back(const ClothoidCurve &).
    Status push_back(const DubinsResult &path) noexcept;

    /// @brief Appends the six segments of a Dubins path through three points, or none of them.
    /// @param path The path, see build_dubins_3p().
    /// @return As push_back(const ClothoidCurve &).
    Status push_back(const Dubins3pResult &path) noexcept;

    /// @brief Appends the segments of a Reeds-Shepp path, or none of them: the angle of the list jumps by pi at each
    /// change of direction (see ReedsSheppResult).
    /// @param path The path, see build_reeds_shepp().
    /// @return As push_back(const ClothoidCurve &).
    Status push_back(const ReedsSheppResult &path) noexcept;

    /// @brief Appends the segments of another list, or of this one, or none of them; it is not checked that they
    /// start where the list ends, and the closure flag is not changed.
    /// @param other The list whose segments are appended.
    /// @return As push_back(const ClothoidCurve &).
    Status push_back(const ClothoidListBase &other) noexcept;

    /// @brief Appends the G1 clothoid from the end of the list to p1, see build_G1().
    /// @param p1 The final point and its tangent angle.
    /// @return The status of build_G1(), or that of push_back().
    /// @pre The list is not empty.
    Status push_back_G1(const Pose &p1) noexcept;

    /// @brief Appends the G1 clothoid from p0 to p1, see build_G1(); it is not checked that it starts where the list
    /// ends.
    /// @param p0 The initial point and its tangent angle.
    /// @param p1 The final point and its tangent angle.
    /// @return The status of build_G1(), or that of push_back().
    Status push_back_G1(const Pose &p0, const Pose &p1) noexcept;

    /// @brief Appends the segment from the end of the list to p1: a polyline grows by one vertex.
    /// @param p1 The new vertex.
    /// @return Status::invalid_input when the point is the end of the list, or the status of push_back().
    /// @pre The list is not empty.
    Status push_back_segment(const Vec2 &p1) noexcept;

    /// @brief Appends the biarc from the end of the list to p1, see build_biarc().
    /// @param p1 The final point and its tangent angle.
    /// @return The status of build_biarc(), or that of push_back().
    /// @pre The list is not empty.
    Status push_back_biarc(const Pose &p1) noexcept;

    /// @brief Appends the biarc from p0 to p1, see build_biarc(); it is not checked that it starts where the list ends.
    /// @param p0 The initial point and its tangent angle.
    /// @param p1 The final point and its tangent angle.
    /// @return The status of build_biarc(), or that of push_back().
    Status push_back_biarc(const Pose &p0, const Pose &p1) noexcept;

    /// @}

    /// @name Building through points
    /// @{

    /// @brief G1 list through the points with the given angles: n - 1 segments.
    /// @param x x coordinates of the n >= 2 points.
    /// @param y y coordinates of the points, same size as x.
    /// @param theta Angles at the points, same size as x.
    /// @return Status::invalid_input when there are less than 2 points or the sizes differ,
    ///         Status::capacity_exceeded or Status::out_of_memory when the storage cannot hold the segments, or the
    ///         status of a failed build_G1().
    Status build_G1(std::span<const real_type> x,
                    std::span<const real_type> y,
                    std::span<const real_type> theta) noexcept;

    /// @brief G1 list through the points: n - 1 segments, with the angles of the biarcs through each triple of
    /// consecutive points (see three_point_angles()).
    ///
    /// When the last point coincides with the first one the angle at the closing point is the same at both ends.
    /// @param x x coordinates of the n >= 2 points.
    /// @param y y coordinates of the points, same size as x.
    /// @return As the other build_G1(), and Status::invalid_input when a biarc does not exist.
    Status build_G1(std::span<const real_type> x, std::span<const real_type> y) noexcept;

    /// @brief List of biarcs through the points with the given angles: 2 (n - 1) circle arcs, see build_biarc().
    /// @param x x coordinates of the n >= 2 points.
    /// @param y y coordinates of the points, same size as x.
    /// @param theta Angles at the points, same size as x.
    /// @return Status::invalid_input when there are less than 2 points, the sizes differ or a biarc does not exist,
    ///         Status::capacity_exceeded or Status::out_of_memory when the storage cannot hold the arcs.
    Status build_biarc_G1(std::span<const real_type> x,
                          std::span<const real_type> y,
                          std::span<const real_type> theta) noexcept;

    /// @brief List of biarcs through the points: 2 (n - 1) circle arcs, with the angles of guess_spline_angles().
    ///
    /// The angle at each inner point is the mean of the directions of the two chords from it, weighted by the
    /// inverse of their lengths; at the ends it is the direction of the chord. When the last point coincides with the
    /// first one, the angle at the closing point is the weighted mean of the last and of the first chord at both ends.
    /// @param x x coordinates of the n >= 2 points.
    /// @param y y coordinates of the points, same size as x.
    /// @return As the other build_biarc_G1().
    Status build_biarc_G1(std::span<const real_type> x, std::span<const real_type> y) noexcept;

    /// @brief Route of Dubins paths through the points, with curvature at most k_max: 3 (n - 1) segments, some of
    /// length 0.
    ///
    /// A greedy search, not the shortest route: from the first point, build_dubins_3p() through the next point to the
    /// one after it finds the angle at the next point; the path to it is kept and the search starts again there. The
    /// angle at the far point of each search is the one of build_biarc_G1(), the given one at the last point. With two
    /// points the route is build_dubins().
    /// @param x x coordinates of the n >= 2 points.
    /// @param y y coordinates of the points, same size as x.
    /// @param theta_init Angle at the first point.
    /// @param theta_end Angle at the last point.
    /// @param k_max Largest curvature, > 0.
    /// @param options Method of the searches of build_dubins_3p().
    /// @return Status::invalid_input for fewer than 2 points or sizes that differ, the status of a failed
    ///         build_dubins() or build_dubins_3p(), or that of the reservation of the storage; the list is left empty
    ///         on failure.
    Status build_dubins_route(std::span<const real_type> x,
                              std::span<const real_type> y,
                              real_type theta_init,
                              real_type theta_end,
                              real_type k_max,
                              const Dubins3pOptions &options = {}) noexcept;

    /// @brief The polyline through the points: n - 1 segments (clothoids with zero curvature).
    ///
    /// The angle jumps at the inner points; an offset curve of the polyline is made of the offsets of its segments,
    /// with a gap at each corner.
    /// @param x x coordinates of the n >= 2 vertices.
    /// @param y y coordinates of the vertices, same size as x.
    /// @return Status::invalid_input when there are less than 2 points, the sizes differ or two consecutive points
    ///         coincide, Status::capacity_exceeded or Status::out_of_memory when the storage cannot hold the segments.
    Status build_polyline(std::span<const real_type> x, std::span<const real_type> y) noexcept;

    /// @brief A polyline approximating a list: its vertices are points of the list, its segments are within
    /// @p tolerance of it.
    ///
    /// Each segment of @p other is cut into pieces of the same length, as many as an arc with the largest curvature of
    /// the segment needs to stay within @p tolerance of its chords (as PolyLine::build of the original); the vertices
    /// include the breakpoints of @p other, and the polyline is closed when @p other is.
    /// @param other The list to approximate, not this one.
    /// @param tolerance Largest distance of the list from the polyline, > 0.
    /// @return Status::invalid_input when @p other is empty or this list, or the tolerance is not positive,
    ///         Status::capacity_exceeded or Status::out_of_memory when the storage cannot hold the segments.
    Status build_polyline(const ClothoidListBase &other, real_type tolerance) noexcept;

    /// @brief A polyline approximating a curve, as build_polyline(const ClothoidListBase &, real_type).
    /// @param curve The curve to approximate.
    /// @param tolerance Largest distance of the curve from the polyline, > 0.
    /// @return As build_polyline(const ClothoidListBase &, real_type).
    Status build_polyline(const ClothoidCurve &curve, real_type tolerance) noexcept;

    /// @brief G2 spline with assigned initial and final angle (target P1): n - 1 segments.
    /// @param x x coordinates of the n >= 2 points.
    /// @param y y coordinates of the points, same size as x.
    /// @param theta_init Angle at the first point.
    /// @param theta_end Angle at the last point.
    /// @param workspace At least list_workspace_size(n) reals of scratch memory.
    /// @param options Options of the spline solver.
    /// @return The status of spline_angles_G2() or of build_G1().
    Status build_G2(std::span<const real_type> x,
                    std::span<const real_type> y,
                    real_type theta_init,
                    real_type theta_end,
                    std::span<real_type> workspace,
                    const SplineOptions &options = {}) noexcept;

    /// @brief G2 spline with assigned angle and curvature at both ends: n + 3 segments, 3 when n = 2.
    ///
    /// The spline of target P1 whose first and last segments are replaced by the three-arc G2 Hermite solution (see
    /// build_G2_3clothoids()).
    /// @param x x coordinates of the n >= 2 points.
    /// @param y y coordinates of the points, same size as x.
    /// @param begin Angle and curvature at the first point.
    /// @param end Angle and curvature at the last point.
    /// @param workspace At least list_workspace_size(n) reals of scratch memory.
    /// @param options Options of the spline solver.
    /// @return The status of spline_angles_G2(), build_G1() or build_G2_3clothoids().
    Status build_G2(std::span<const real_type> x,
                    std::span<const real_type> y,
                    const EndCondition &begin,
                    const EndCondition &end,
                    std::span<real_type> workspace,
                    const SplineOptions &options = {}) noexcept;

    /// @brief Closed G2 spline (target P2): n - 1 segments; the list is marked as closed.
    /// @param x x coordinates of the n >= 3 points; the last point must coincide with the first one.
    /// @param y y coordinates of the points, same size as x.
    /// @param workspace At least list_workspace_size(n) reals of scratch memory.
    /// @param options Options of the spline solver.
    /// @return Status::invalid_input when the last point differs from the first one, or the status of
    ///         spline_angles_G2_cyclic() or of build_G1().
    Status build_G2_cyclic(std::span<const real_type> x,
                           std::span<const real_type> y,
                           std::span<real_type> workspace,
                           const SplineOptions &options = {}) noexcept;

    /// @brief G2 spline whose free end angles minimize a functional (targets P4 .. P9): n - 1 segments.
    /// @param x x coordinates of the n >= 2 points.
    /// @param y y coordinates of the points, same size as x.
    /// @param target Functional to minimize.
    /// @param workspace At least list_workspace_size(n) reals of scratch memory.
    /// @param options Options of the spline solver.
    /// @return The status of spline_angles_G2_optimal() or of build_G1().
    Status build_G2_optimal(std::span<const real_type> x,
                            std::span<const real_type> y,
                            SplineTarget target,
                            std::span<real_type> workspace,
                            const SplineOptions &options = {}) noexcept;

    /// @}

    /// @name Building from the data at the breakpoints
    /// @{

    /// @brief G2 list with a piecewise linear curvature: n - 1 segments, the curvature going linearly from kappa[k] to
    /// kappa[k + 1] on segment k, from abscissa s[k] to s[k + 1].
    /// @param start The initial point and its tangent angle.
    /// @param s Abscissae of the n >= 2 breakpoints, increasing; only their differences matter.
    /// @param kappa Curvatures at the breakpoints, same size as s.
    /// @return Status::invalid_input when there are less than 2 breakpoints, the sizes differ or the abscissae do not
    ///         increase, Status::capacity_exceeded or Status::out_of_memory when the storage cannot hold the segments;
    ///         the list is unchanged then.
    Status build_from_curvature(const Pose &start,
                                std::span<const real_type> s,
                                std::span<const real_type> kappa) noexcept;

    /// @brief List from the states at its breakpoints: n - 1 segments, segment k starting at (x[k], y[k]) with angle
    /// theta[k] and curvature kappa[k], of length s[k + 1] - s[k], its curvature going linearly to kappa[k + 1].
    ///
    /// The inverse of reading the breakpoints of a list (abscissae() and the initial states of the segments); it is not
    /// checked that each segment ends at the next breakpoint.
    /// @param x x coordinates of the n >= 2 breakpoints.
    /// @param y y coordinates of the breakpoints, same size as x.
    /// @param s Abscissae of the breakpoints, increasing, same size as x.
    /// @param theta Angles at the breakpoints, same size as x.
    /// @param kappa Curvatures at the breakpoints, same size as x.
    /// @return As build_from_curvature().
    Status build_from_nodes(std::span<const real_type> x,
                            std::span<const real_type> y,
                            std::span<const real_type> s,
                            std::span<const real_type> theta,
                            std::span<const real_type> kappa) noexcept;

    /// @}

    /// @name Size and segments
    /// @{

    /// @brief Number of segments.
    [[nodiscard]] std::size_t num_segments() const noexcept;

    /// @brief True when the list has no segments.
    [[nodiscard]] bool empty() const noexcept;

    /// @brief Largest number of segments the current storage can hold.
    [[nodiscard]] std::size_t capacity() const noexcept;

    /// @brief Total length, 0 for an empty list.
    [[nodiscard]] real_type length() const noexcept;

    /// @brief One segment.
    /// @param i Index of the segment.
    /// @pre i < num_segments().
    [[nodiscard]] const ClothoidCurve &segment(std::size_t i) const noexcept;

    /// @brief All the segments.
    [[nodiscard]] std::span<const ClothoidCurve> segments() const noexcept;

    /// @brief Abscissae of the breakpoints: the start of each segment followed by the total length.
    /// @return num_segments() + 1 values, none for an empty list.
    [[nodiscard]] std::span<const real_type> abscissae() const noexcept;

    /// @}

    /// @name Closure
    /// @{

    /// @brief True when the list is closed: the evaluation wraps the abscissa to [0, length()).
    [[nodiscard]] bool is_closed() const noexcept;

    /// @brief Marks the list as closed; the geometry is not checked.
    void make_closed() noexcept;

    /// @brief Marks the list as open.
    void make_open() noexcept;

    /// @brief Jumps at the joint after a segment: the start of the next segment minus the end of segment i.
    ///
    /// After the last segment the next one is the first: joint_gap(num_segments() - 1) is the gap between the end and
    /// the start of the list, zero for a list that closes with continuous angle and curvature.
    /// @param i Index of the segment.
    /// @pre i < num_segments().
    [[nodiscard]] JointGap joint_gap(std::size_t i) const noexcept;

    /// @brief Jumps where the end of the list meets its start, joint_gap(num_segments() - 1): zero for a curve that
    /// closes with continuous angle and curvature, e.g. before make_closed().
    /// @pre !empty().
    [[nodiscard]] JointGap closing_gap() const noexcept;

    /// @brief The largest absolute jump of each kind at the joints between consecutive segments, and where the list
    /// closes when it is closed: all zero for a list continuous in position, angle and curvature (G2).
    ///
    /// Each component is the maximum over the joints of its own absolute value, so they can come from different joints.
    [[nodiscard]] JointGap max_joint_gap() const noexcept;

    /// @}

    /// @name Segment lookup
    /// @{

    /// @brief Index of the segment containing an abscissa (binary search).
    /// @param s Arc length abscissa.
    /// @pre The list is not empty.
    [[nodiscard]] std::size_t find_segment(real_type s) const noexcept;

    /// @brief Segment index and local abscissa of an abscissa (binary search).
    /// @param s Arc length abscissa.
    /// @pre The list is not empty.
    [[nodiscard]] SegmentLocation locate(real_type s) const noexcept;

    /// @brief As locate(real_type), checking first segment @p hint and the next one.
    ///
    /// The lookup is O(1) when the list is sampled in order, passing the index found for the previous abscissa.
    /// @param s Arc length abscissa.
    /// @param hint Index of the first segment to check; a wrong hint is harmless.
    /// @pre The list is not empty.
    [[nodiscard]] SegmentLocation locate(real_type s, std::size_t hint) const noexcept;

    /// @brief An abscissa wrapped to [0, length()) on a closed list, unchanged on an open one.
    /// @param s Arc length abscissa.
    /// @pre The list is not empty.
    [[nodiscard]] real_type wrap(real_type s) const noexcept;

    /// @}

    /// @name Initial and final state
    /// The list must not be empty.
    /// @{

    /// @brief x coordinate of the initial point.
    [[nodiscard]] real_type x_begin() const noexcept;

    /// @brief y coordinate of the initial point.
    [[nodiscard]] real_type y_begin() const noexcept;

    /// @brief Initial tangent angle.
    [[nodiscard]] real_type theta_begin() const noexcept;

    /// @brief Initial curvature.
    [[nodiscard]] real_type kappa_begin() const noexcept;

    /// @brief Position, angle and curvature at the initial point.
    [[nodiscard]] CurveState state_begin() const noexcept;

    /// @brief x coordinate of the final point.
    [[nodiscard]] real_type x_end() const noexcept;

    /// @brief y coordinate of the final point.
    [[nodiscard]] real_type y_end() const noexcept;

    /// @brief Final tangent angle.
    [[nodiscard]] real_type theta_end() const noexcept;

    /// @brief Final curvature.
    [[nodiscard]] real_type kappa_end() const noexcept;

    /// @brief Position, angle and curvature at the final point.
    [[nodiscard]] CurveState state_end() const noexcept;

    /// @}

    /// @name Angle and curvature
    /// The list must not be empty.
    /// @{

    /// @brief Tangent angle; the builders make it continuous along the list, not only modulo 2 pi.
    /// @param s Arc length abscissa.
    [[nodiscard]] real_type theta(real_type s) const noexcept;

    /// @brief Curvature.
    /// @param s Arc length abscissa.
    [[nodiscard]] real_type kappa(real_type s) const noexcept;

    /// @brief Derivative of the curvature, the dkappa of the segment containing s.
    /// @param s Arc length abscissa.
    [[nodiscard]] real_type kappa_D(real_type s) const noexcept;

    /// @}

    /// @name Position and derivatives
    /// The list must not be empty.
    /// @{

    /// @brief Point at an abscissa.
    /// @param s Arc length abscissa.
    [[nodiscard]] Vec2 eval(real_type s) const noexcept;

    /// @brief x coordinate of the point at an abscissa.
    /// @param s Arc length abscissa.
    [[nodiscard]] real_type X(real_type s) const noexcept;

    /// @brief y coordinate of the point at an abscissa.
    /// @param s Arc length abscissa.
    [[nodiscard]] real_type Y(real_type s) const noexcept;

    /// @brief First derivative of the position: the unit tangent.
    /// @param s Arc length abscissa.
    [[nodiscard]] Vec2 eval_D(real_type s) const noexcept;

    /// @brief Second derivative of the position.
    /// @param s Arc length abscissa.
    [[nodiscard]] Vec2 eval_DD(real_type s) const noexcept;

    /// @brief Third derivative of the position.
    /// @param s Arc length abscissa.
    [[nodiscard]] Vec2 eval_DDD(real_type s) const noexcept;

    /// @brief Unit tangent, the same as eval_D().
    /// @param s Arc length abscissa.
    [[nodiscard]] Vec2 tangent(real_type s) const noexcept;

    /// @brief Left (ISO) unit normal.
    /// @param s Arc length abscissa.
    [[nodiscard]] Vec2 normal(real_type s) const noexcept;

    /// @brief Position, angle and curvature at once.
    /// @param s Arc length abscissa.
    [[nodiscard]] CurveState state(real_type s) const noexcept;

    /// @}

    /// @name Offset curve (ISO)
    /// The list must not be empty.
    /// @{

    /// @brief Point of the offset curve, eval(s) + offset normal(s).
    /// @param s Arc length abscissa of the list.
    /// @param offset Signed distance from the list, positive on the left.
    [[nodiscard]] Vec2 eval(real_type s, real_type offset) const noexcept;

    /// @brief First derivative of the offset curve with respect to s.
    /// @param s Arc length abscissa of the list.
    /// @param offset Signed distance from the list, positive on the left.
    [[nodiscard]] Vec2 eval_D(real_type s, real_type offset) const noexcept;

    /// @brief Second derivative of the offset curve with respect to s.
    /// @param s Arc length abscissa of the list.
    /// @param offset Signed distance from the list, positive on the left.
    [[nodiscard]] Vec2 eval_DD(real_type s, real_type offset) const noexcept;

    /// @brief Third derivative of the offset curve with respect to s.
    /// @param s Arc length abscissa of the list.
    /// @param offset Signed distance from the list, positive on the left.
    [[nodiscard]] Vec2 eval_DDD(real_type s, real_type offset) const noexcept;

    /// @brief Point, angle and curvature of the offset curve, see ClothoidCurve::state().
    /// @param s Arc length abscissa of the list.
    /// @param offset Signed distance from the list, positive on the left.
    [[nodiscard]] CurveState state(real_type s, real_type offset) const noexcept;

    /// @brief Length of the offset curve: the sum of the lengths of the offset curves of the segments, see
    /// ClothoidCurve::length(); the gaps at the joints where the angle jumps are not counted. 0 for an empty list.
    /// @param offset Signed distance from the list, positive on the left.
    [[nodiscard]] real_type length(real_type offset) const noexcept;

    /// @}

    /// @name Offset curve (SAE)
    /// The list must not be empty.
    /// @{

    /// @brief Point of the offset curve, eval(s) - offset normal(s).
    /// @param s Arc length abscissa of the list.
    /// @param offset Signed distance from the list, positive on the right.
    [[nodiscard]] Vec2 eval_SAE(real_type s, real_type offset) const noexcept;

    /// @brief First derivative of the offset curve with respect to s.
    /// @param s Arc length abscissa of the list.
    /// @param offset Signed distance from the list, positive on the right.
    [[nodiscard]] Vec2 eval_SAE_D(real_type s, real_type offset) const noexcept;

    /// @brief Second derivative of the offset curve with respect to s.
    /// @param s Arc length abscissa of the list.
    /// @param offset Signed distance from the list, positive on the right.
    [[nodiscard]] Vec2 eval_SAE_DD(real_type s, real_type offset) const noexcept;

    /// @brief Third derivative of the offset curve with respect to s.
    /// @param s Arc length abscissa of the list.
    /// @param offset Signed distance from the list, positive on the right.
    [[nodiscard]] Vec2 eval_SAE_DDD(real_type s, real_type offset) const noexcept;

    /// @brief Point, angle and curvature of the offset curve, see ClothoidCurve::state().
    /// @param s Arc length abscissa of the list.
    /// @param offset Signed distance from the list, positive on the right.
    [[nodiscard]] CurveState state_SAE(real_type s, real_type offset) const noexcept;

    /// @brief Length of the offset curve, see length().
    /// @param offset Signed distance from the list, positive on the right.
    [[nodiscard]] real_type length_SAE(real_type offset) const noexcept;

    /// @}

    /// @name Closest point
    /// The point of the list, or of an offset curve, at minimum distance from a query point q, see
    /// ClothoidCurve::closest_point(); s is the abscissa of the list and `segment` the index of the segment. The
    /// list must not be empty. The search visits the segments whose bounding box can hold a closer point, through the
    /// spatial index when the list has it.
    /// @{

    /// @brief Closest point of the offset curve eval(s, offset).
    /// @param qx x coordinate of the query point.
    /// @param qy y coordinate of the query point.
    /// @param offset Signed distance of the offset curve from the list, positive on the left.
    [[nodiscard]] ClosestPoint closest_point(real_type qx, real_type qy, real_type offset = 0) const noexcept;

    /// @brief Closest point of the offset curve eval_SAE(s, offset).
    /// @param qx x coordinate of the query point.
    /// @param qy y coordinate of the query point.
    /// @param offset Signed distance of the offset curve from the list, positive on the right.
    [[nodiscard]] ClosestPoint closest_point_SAE(real_type qx, real_type qy, real_type offset = 0) const noexcept;

    /// @brief As closest_point(), on the segments first_segment, ..., last_segment.
    ///
    /// On a closed list first_segment > last_segment selects the segments from first_segment to the last one and
    /// from the first one to last_segment.
    /// @param qx x coordinate of the query point.
    /// @param qy y coordinate of the query point.
    /// @param first_segment Index of the first segment of the range.
    /// @param last_segment Index of the last segment of the range.
    /// @param offset Signed distance of the offset curve from the list, positive on the left.
    /// @pre first_segment and last_segment are less than num_segments(); first_segment <= last_segment on an open list.
    [[nodiscard]] ClosestPoint closest_point_in_range(real_type qx,
                                                      real_type qy,
                                                      std::size_t first_segment,
                                                      std::size_t last_segment,
                                                      real_type offset = 0) const noexcept;

    /// @brief As closest_point_in_range(), with the SAE convention.
    /// @param qx x coordinate of the query point.
    /// @param qy y coordinate of the query point.
    /// @param first_segment Index of the first segment of the range.
    /// @param last_segment Index of the last segment of the range.
    /// @param offset Signed distance of the offset curve from the list, positive on the right.
    /// @pre As closest_point_in_range().
    [[nodiscard]] ClosestPoint closest_point_in_range_SAE(real_type qx,
                                                          real_type qy,
                                                          std::size_t first_segment,
                                                          std::size_t last_segment,
                                                          real_type offset = 0) const noexcept;

    /// @brief As closest_point(), with the abscissa in [s_begin, s_end].
    ///
    /// On an open list the range is clipped to [0, length()]. On a closed list it is the part of the list from s_begin
    /// forward to s_end, wrapping at the closing point, and the whole list when s_end - s_begin >= length().
    /// @param qx x coordinate of the query point.
    /// @param qy y coordinate of the query point.
    /// @param s_begin Abscissa of the start of the range.
    /// @param s_end Abscissa of the end of the range.
    /// @param offset Signed distance of the offset curve from the list, positive on the left.
    /// @pre s_begin <= s_end on an open list.
    [[nodiscard]] ClosestPoint closest_point_in_s_range(real_type qx,
                                                        real_type qy,
                                                        real_type s_begin,
                                                        real_type s_end,
                                                        real_type offset = 0) const noexcept;

    /// @brief As closest_point_in_s_range(), with the SAE convention.
    /// @param qx x coordinate of the query point.
    /// @param qy y coordinate of the query point.
    /// @param s_begin Abscissa of the start of the range.
    /// @param s_end Abscissa of the end of the range.
    /// @param offset Signed distance of the offset curve from the list, positive on the right.
    /// @pre As closest_point_in_s_range().
    [[nodiscard]] ClosestPoint closest_point_in_s_range_SAE(real_type qx,
                                                            real_type qy,
                                                            real_type s_begin,
                                                            real_type s_end,
                                                            real_type offset = 0) const noexcept;

    /// @}

    /// @name Intersections
    /// The points common to two lists, or to a list and an arc, or to their offset curves, as in
    /// ClothoidCurve::intersect(): s1 and segment1 refer to this list, s2 and segment2 to the other list (0 for an
    /// arc). Only the pairs of segments whose boxes, enlarged by the offsets, overlap are solved, found through the
    /// spatial indices when the lists have them (else all the pairs of boxes are compared). A point at a joint
    /// between two segments is reported once. Nothing is allocated.
    /// @{

    /// @brief Intersections of the offset curves eval(s, offset) and other.eval(t, other_offset).
    /// @param other The other list.
    /// @param out Where the intersections are written, sorted by s1 and then s2.
    /// @param offset Offset of this list, positive on the left.
    /// @param other_offset Offset of the other list, positive on the left.
    /// @return The number of intersections; Status::capacity_exceeded when they do not fit in @p out.
    [[nodiscard]] IntersectionResult intersect(const ClothoidListBase &other,
                                               std::span<Intersection> out,
                                               real_type offset       = 0,
                                               real_type other_offset = 0) const noexcept;

    /// @brief As intersect(), with the offsets positive on the right.
    /// @param other The other list.
    /// @param out Where the intersections are written.
    /// @param offset Offset of this list, positive on the right.
    /// @param other_offset Offset of the other list, positive on the right.
    /// @return As intersect().
    [[nodiscard]] IntersectionResult intersect_SAE(const ClothoidListBase &other,
                                                   std::span<Intersection> out,
                                                   real_type offset       = 0,
                                                   real_type other_offset = 0) const noexcept;

    /// @brief Intersections of the offset curves eval(s, offset) and other.eval(t, other_offset) of an arc.
    /// @param other The arc.
    /// @param out Where the intersections are written, sorted by s1 and then s2.
    /// @param offset Offset of this list, positive on the left.
    /// @param other_offset Offset of the arc, positive on the left.
    /// @return As intersect().
    [[nodiscard]] IntersectionResult intersect(const ClothoidCurve &other,
                                               std::span<Intersection> out,
                                               real_type offset       = 0,
                                               real_type other_offset = 0) const noexcept;

    /// @brief As intersect() with an arc, with the offsets positive on the right.
    /// @param other The arc.
    /// @param out Where the intersections are written.
    /// @param offset Offset of this list, positive on the right.
    /// @param other_offset Offset of the arc, positive on the right.
    /// @return As intersect().
    [[nodiscard]] IntersectionResult intersect_SAE(const ClothoidCurve &other,
                                                   std::span<Intersection> out,
                                                   real_type offset       = 0,
                                                   real_type other_offset = 0) const noexcept;

    /// @brief True when the offset curves of intersect() have a point in common; it stops at the first one.
    /// @param other The other list.
    /// @param offset Offset of this list, positive on the left.
    /// @param other_offset Offset of the other list, positive on the left.
    [[nodiscard]] bool collision(const ClothoidListBase &other,
                                 real_type offset       = 0,
                                 real_type other_offset = 0) const noexcept;

    /// @brief As collision(), with the offsets positive on the right.
    /// @param other The other list.
    /// @param offset Offset of this list, positive on the right.
    /// @param other_offset Offset of the other list, positive on the right.
    [[nodiscard]] bool collision_SAE(const ClothoidListBase &other,
                                     real_type offset       = 0,
                                     real_type other_offset = 0) const noexcept;

    /// @brief As collision() with a list, with an arc.
    /// @param other The arc.
    /// @param offset Offset of this list, positive on the left.
    /// @param other_offset Offset of the arc, positive on the left.
    [[nodiscard]] bool collision(const ClothoidCurve &other,
                                 real_type offset       = 0,
                                 real_type other_offset = 0) const noexcept;

    /// @brief As collision() with an arc, with the offsets positive on the right.
    /// @param other The arc.
    /// @param offset Offset of this list, positive on the right.
    /// @param other_offset Offset of the arc, positive on the right.
    [[nodiscard]] bool collision_SAE(const ClothoidCurve &other,
                                     real_type offset       = 0,
                                     real_type other_offset = 0) const noexcept;

    /// @brief As collision(), for checks repeated on lists that move or change little: the pair of segments of
    /// the hint is solved first, and a collision found is stored in the hint.
    ///
    /// The result is the same as without the hint; only the time to find a collision changes.
    /// @param other The other list.
    /// @param hint Where the last collision of these lists was found; updated when a collision is found.
    /// @param offset Offset of this list, positive on the left.
    /// @param other_offset Offset of the other list, positive on the left.
    [[nodiscard]] bool collision(const ClothoidListBase &other,
                                 CollisionHint &hint,
                                 real_type offset       = 0,
                                 real_type other_offset = 0) const noexcept;

    /// @brief As collision() with a hint, with the offsets positive on the right.
    /// @param other The other list.
    /// @param hint Where the last collision of these lists was found; updated when a collision is found.
    /// @param offset Offset of this list, positive on the right.
    /// @param other_offset Offset of the other list, positive on the right.
    [[nodiscard]] bool collision_SAE(const ClothoidListBase &other,
                                     CollisionHint &hint,
                                     real_type offset       = 0,
                                     real_type other_offset = 0) const noexcept;

    /// @brief As collision() with a list and a hint, with an arc: segment2 of the hint is 0.
    /// @param other The arc.
    /// @param hint Where the last collision with the arc was found; updated when a collision is found.
    /// @param offset Offset of this list, positive on the left.
    /// @param other_offset Offset of the arc, positive on the left.
    [[nodiscard]] bool collision(const ClothoidCurve &other,
                                 CollisionHint &hint,
                                 real_type offset       = 0,
                                 real_type other_offset = 0) const noexcept;

    /// @brief As collision() with an arc and a hint, with the offsets positive on the right.
    /// @param other The arc.
    /// @param hint Where the last collision with the arc was found; updated when a collision is found.
    /// @param offset Offset of this list, positive on the right.
    /// @param other_offset Offset of the arc, positive on the right.
    [[nodiscard]] bool collision_SAE(const ClothoidCurve &other,
                                     CollisionHint &hint,
                                     real_type offset       = 0,
                                     real_type other_offset = 0) const noexcept;

    /// @}

    /// @name Spatial index
    /// @{

    /// @brief True when the list has a spatial index: a ClothoidList once it has storage, a FixedClothoidList when it
    /// was given storage for the index.
    [[nodiscard]] bool has_index() const noexcept;

    /// @brief Smallest axis-aligned box containing the list; empty for an empty list.
    [[nodiscard]] BoundingBox bounding_box() const noexcept;

    /// @brief Smallest axis-aligned box containing the offset curves of the segments, see
    /// ClothoidCurve::bounding_box(); empty for an empty list.
    /// @param offset Signed distance of the offset curve from the list, positive on the left.
    [[nodiscard]] BoundingBox bounding_box(real_type offset) const noexcept;

    /// @brief As bounding_box(), with the offset positive on the right.
    /// @param offset Signed distance of the offset curve from the list, positive on the right.
    [[nodiscard]] BoundingBox bounding_box_SAE(real_type offset) const noexcept;

    /// @}

    /// @name Sampling
    /// Abscissae of the list for drawing it, or an offset curve, as a polyline, see ClothoidCurve::sample(): from 0
    /// to length(), with the breakpoints among them. The list must not be empty.
    /// @{

    /// @brief Abscissae of the offset curve eval(s, offset).
    /// @param max_angle Largest turn of the tangent between two consecutive abscissae, > 0.
    /// @param max_length Largest length of the (offset) curve between two consecutive abscissae, > 0.
    /// @param out Where the abscissae are written, increasing.
    /// @param offset Signed distance of the offset curve from the list, positive on the left.
    /// @return As ClothoidCurve::sample().
    [[nodiscard]] SampleResult sample(real_type max_angle,
                                      real_type max_length,
                                      std::span<real_type> out,
                                      real_type offset = 0) const noexcept;

    /// @brief As sample(), with the offset positive on the right.
    /// @param max_angle Largest turn of the tangent between two consecutive abscissae, > 0.
    /// @param max_length Largest length of the (offset) curve between two consecutive abscissae, > 0.
    /// @param out Where the abscissae are written, increasing.
    /// @param offset Signed distance of the offset curve from the list, positive on the right.
    /// @return As ClothoidCurve::sample().
    [[nodiscard]] SampleResult sample_SAE(real_type max_angle,
                                          real_type max_length,
                                          std::span<real_type> out,
                                          real_type offset = 0) const noexcept;

    /// @}

    /// @name Transformations
    /// @{

    /// @brief Translates the list by (dx, dy).
    /// @param dx Translation along x.
    /// @param dy Translation along y.
    void translate(real_type dx, real_type dy) noexcept;

    /// @brief Rotates the list around a point.
    /// @param angle Rotation angle, in radians, counterclockwise.
    /// @param cx x coordinate of the center of rotation.
    /// @param cy y coordinate of the center of rotation.
    void rotate(real_type angle, real_type cx, real_type cy) noexcept;

    /// @brief Scales the list around its initial point.
    /// @param factor Scale factor.
    /// @pre factor > 0.
    void scale(real_type factor) noexcept;

    /// @brief Traverses the list in the opposite direction; theta(s) stays continuous.
    void reverse() noexcept;

    /// @brief Translates the list so that it starts at (x0, y0).
    /// @param x0 New x coordinate of the initial point.
    /// @param y0 New y coordinate of the initial point.
    void change_origin(real_type x0, real_type y0) noexcept;

    /// @brief Keeps the part of the list between two abscissae; the result is an open list starting at abscissa 0.
    ///
    /// On an open list the range is clipped to [0, length()]. On a closed list it is the part from s_begin forward to
    /// s_end, across the closing point if needed, and the whole loop from s_begin when s_end - s_begin >= length():
    /// then the segment containing s_begin is cut in two, and the result can have one segment more than the list. The
    /// segments cut at the ends of the range are trimmed (see ClothoidCurve::trim()), the others are kept as they are;
    /// an empty range gives one segment of length 0.
    /// @param s_begin Abscissa of the new initial point.
    /// @param s_end Abscissa of the new final point.
    /// @return Status::invalid_input for an empty list or s_begin > s_end on an open list, Status::capacity_exceeded or
    ///         Status::out_of_memory when the storage cannot hold the segments; the list is unchanged then.
    Status trim(real_type s_begin, real_type s_end) noexcept;

    /// @brief As trim(real_type, real_type), writing the part into another list and leaving this one unchanged.
    /// @param s_begin Abscissa of the new initial point.
    /// @param s_end Abscissa of the new final point.
    /// @param out The list that receives the part, replacing its content; it can be this list.
    /// @return As trim(real_type, real_type); @p out is unchanged on failure.
    Status trim(real_type s_begin, real_type s_end, ClothoidListBase &out) const noexcept;

    /// @}

   protected:
    /// @brief Empty list without storage: the derived class provides it with set_storage().
    ClothoidListBase() noexcept = default;

    /// @brief Not virtual: a list is never destroyed through the base class.
    ~ClothoidListBase() = default;

    /// @brief Sets the storage of the segments; the content is not touched.
    /// @param segments Storage of @p capacity segments.
    /// @param abscissae Storage of @p capacity + 1 abscissae.
    /// @param index Storage of list_index_size(capacity) boxes of the spatial index, or null for no index.
    /// @param capacity Number of segments the storage can hold.
    void set_storage(ClothoidCurve *segments, real_type *abscissae, BoundingBox *index, std::size_t capacity) noexcept;

    /// @brief Recomputes the spatial index, e.g. after the segments were copied into new storage.
    /// @param leaves The boxes of the segments, e.g. index_leaves() of the old storage; null to compute them.
    void rebuild_index(const BoundingBox *leaves = nullptr) noexcept;

    /// @brief The boxes of the segments in the spatial index, null when there is no index.
    [[nodiscard]] const BoundingBox *index_leaves() const noexcept;

    /// @brief Sets the number of segments and the closure flag, for a list copied or moved into new storage.
    /// @param num_segments Number of segments.
    /// @param closed Closure flag.
    /// @pre num_segments <= capacity().
    void set_content(std::size_t num_segments, bool closed) noexcept;

   private:
    // Make room for nseg segments keeping the content: Status::ok, Status::capacity_exceeded or Status::out_of_memory.
    virtual Status reserve_storage(std::size_t nseg) noexcept = 0;

    // The segments of the part of the list between two abscissae, see trim().
    struct TrimRange {
      std::size_t first{ 0 };  // segment of the start
      std::size_t last{ 0 };   // segment of the end
      real_type s_first{ 0 };  // abscissa of the start on segment first
      real_type s_last{ 0 };   // abscissa of the end on segment last
      bool wrapped{ false };   // the part goes through the closing point: segments first, ..., n - 1, 0, ..., last
      std::size_t count{ 0 };  // number of segments of the part
    };

    [[nodiscard]] Status trim_range(real_type s_begin, real_type s_end, TrimRange &range) const noexcept;
    [[nodiscard]] SegmentLocation find(real_type s) const noexcept;
    [[nodiscard]] std::size_t last() const noexcept;
    void adjust_angles() noexcept;
    void update_abscissae() noexcept;
    void update_index(std::size_t k) noexcept;
    // Appends to storage already reserved: push_back() without the reservation, so it cannot fail.
    void append(const ClothoidCurve &c) noexcept;
    void append(std::span<const ClothoidCurve> cs) noexcept;
    // The segment from the end of the list with the given curvature, derivative and length.
    [[nodiscard]] ClothoidCurve from_end(real_type kappa0, real_type dkappa, real_type length) const noexcept;
    [[nodiscard]] ClosestPoint closest_point_in(real_type qx,
                                                real_type qy,
                                                real_type offset,
                                                SegmentLocation first,
                                                SegmentLocation last) const noexcept;
    // Intersections with other_list, or with other_curve when other_list is null; out is empty for a collision test,
    // which stops at the first intersection, and then can start from the pair of segments of a hint.
    [[nodiscard]] IntersectionResult intersect_impl(const ClothoidListBase *other_list,
                                                    const ClothoidCurve *other_curve,
                                                    std::span<Intersection> out,
                                                    real_type offset,
                                                    real_type other_offset,
                                                    bool stop_at_first,
                                                    CollisionHint *hint) const noexcept;

    ClothoidCurve *m_segments{ nullptr };
    real_type *m_s{ nullptr };  // m_s[i] = abscissa of the start of segment i
    // Spatial index, null when there is none: node i in [1, 2 m_leaves) has children 2i and 2i + 1, leaf k is node
    // m_leaves + k and holds the box of segment k (empty past the content), m_leaves = bit_ceil(m_capacity).
    BoundingBox *m_index{ nullptr };
    std::size_t m_leaves{ 0 };
    std::size_t m_size{ 0 };
    std::size_t m_capacity{ 0 };
    bool m_closed{ false };
  };

  /// @brief Clothoid list with storage on the heap.
  ///
  /// The storage is allocated with the non-throwing operator new, and a failed allocation is reported as
  /// Status::out_of_memory. The copy constructor and the copy assignment cannot return it: they are the only functions
  /// of the library that throw, std::bad_alloc, or call std::abort() when exceptions are disabled. assign() makes the
  /// same copy and returns the Status instead.
  class ClothoidList final : public ClothoidListBase {
   public:
    /// @name Construction and assignment
    /// @{

    /// @brief Empty list; nothing is allocated.
    ClothoidList() noexcept;

    /// @brief Copy of another list.
    /// @param other The list to copy.
    /// @throw std::bad_alloc when the allocation fails; std::abort() without exceptions. See assign().
    ClothoidList(const ClothoidList &other);

    /// @brief Takes the storage of another list, which is left empty.
    /// @param other The list to move from.
    ClothoidList(ClothoidList &&other) noexcept;

    /// @brief Replaces the content with a copy of another list.
    /// @param other The list to copy.
    /// @throw std::bad_alloc when the allocation fails, leaving the list unchanged; std::abort() without exceptions.
    ///        See assign().
    ClothoidList &operator=(const ClothoidList &other);

    /// @brief Releases the storage and takes that of another list, which is left empty.
    /// @param other The list to move from.
    ClothoidList &operator=(ClothoidList &&other) noexcept;

    /// @brief Releases the storage.
    ~ClothoidList();

    /// @brief Makes room for a number of segments.
    /// @param nseg Number of segments.
    /// @return Status::out_of_memory when the allocation fails; the list is unchanged then.
    Status reserve(std::size_t nseg) noexcept;

    /// @}

    /// @name Building through points with an allocated workspace
    /// The builders of ClothoidListBase, plus overloads that allocate the workspace.
    /// @{

    using ClothoidListBase::build_G2;
    using ClothoidListBase::build_G2_cyclic;
    using ClothoidListBase::build_G2_optimal;

    /// @brief As ClothoidListBase::build_G2(), allocating the workspace.
    ///
    /// The four builders below return Status::out_of_memory when the workspace cannot be allocated.
    /// @param x x coordinates of the n >= 2 points.
    /// @param y y coordinates of the points, same size as x.
    /// @param theta_init Angle at the first point.
    /// @param theta_end Angle at the last point.
    /// @param options Options of the spline solver.
    Status build_G2(std::span<const real_type> x,
                    std::span<const real_type> y,
                    real_type theta_init,
                    real_type theta_end,
                    const SplineOptions &options = {}) noexcept;

    /// @brief As ClothoidListBase::build_G2() with end curvatures, allocating the workspace.
    /// @param x x coordinates of the n >= 2 points.
    /// @param y y coordinates of the points, same size as x.
    /// @param begin Angle and curvature at the first point.
    /// @param end Angle and curvature at the last point.
    /// @param options Options of the spline solver.
    Status build_G2(std::span<const real_type> x,
                    std::span<const real_type> y,
                    const EndCondition &begin,
                    const EndCondition &end,
                    const SplineOptions &options = {}) noexcept;

    /// @brief As ClothoidListBase::build_G2_cyclic(), allocating the workspace.
    /// @param x x coordinates of the n >= 3 points; the last point must coincide with the first one.
    /// @param y y coordinates of the points, same size as x.
    /// @param options Options of the spline solver.
    Status build_G2_cyclic(std::span<const real_type> x,
                           std::span<const real_type> y,
                           const SplineOptions &options = {}) noexcept;

    /// @brief As ClothoidListBase::build_G2_optimal(), allocating the workspace.
    /// @param x x coordinates of the n >= 2 points.
    /// @param y y coordinates of the points, same size as x.
    /// @param target Functional to minimize.
    /// @param options Options of the spline solver.
    Status build_G2_optimal(std::span<const real_type> x,
                            std::span<const real_type> y,
                            SplineTarget target,
                            const SplineOptions &options = {}) noexcept;

    /// @}

    /// @name Results of variable size in vectors
    /// The queries of ClothoidListBase that write to caller-provided storage, plus overloads that return all their
    /// results in a std::vector.
    /// @{

    using ClothoidListBase::intersect;
    using ClothoidListBase::intersect_SAE;
    using ClothoidListBase::sample;
    using ClothoidListBase::sample_SAE;

    /// @brief All the intersections of the offset curves of this list and another list, see
    /// ClothoidListBase::intersect().
    /// @param other The other list.
    /// @param offset Offset of this list, positive on the left.
    /// @param other_offset Offset of the other list, positive on the left.
    /// @return The intersections, ordered as by ClothoidListBase::intersect().
    /// @throw std::bad_alloc when the vector cannot be allocated; std::abort() without exceptions.
    [[nodiscard]] std::vector<Intersection> intersect(const ClothoidListBase &other,
                                                      real_type offset       = 0,
                                                      real_type other_offset = 0) const;

    /// @brief As intersect() with a list, with the offsets positive on the right.
    /// @param other The other list.
    /// @param offset Offset of this list, positive on the right.
    /// @param other_offset Offset of the other list, positive on the right.
    /// @return As intersect().
    /// @throw std::bad_alloc As intersect().
    [[nodiscard]] std::vector<Intersection> intersect_SAE(const ClothoidListBase &other,
                                                          real_type offset       = 0,
                                                          real_type other_offset = 0) const;

    /// @brief All the intersections of the offset curves of this list and an arc, see ClothoidListBase::intersect().
    /// @param other The arc.
    /// @param offset Offset of this list, positive on the left.
    /// @param other_offset Offset of the arc, positive on the left.
    /// @return As intersect() with a list.
    /// @throw std::bad_alloc As intersect() with a list.
    [[nodiscard]] std::vector<Intersection> intersect(const ClothoidCurve &other,
                                                      real_type offset       = 0,
                                                      real_type other_offset = 0) const;

    /// @brief As intersect() with an arc, with the offsets positive on the right.
    /// @param other The arc.
    /// @param offset Offset of this list, positive on the right.
    /// @param other_offset Offset of the arc, positive on the right.
    /// @return As intersect() with a list.
    /// @throw std::bad_alloc As intersect() with a list.
    [[nodiscard]] std::vector<Intersection> intersect_SAE(const ClothoidCurve &other,
                                                          real_type offset       = 0,
                                                          real_type other_offset = 0) const;

    /// @brief The abscissae of all the sample points of ClothoidListBase::sample().
    /// @param max_angle Largest turn of the tangent between two points, > 0.
    /// @param max_length Largest distance along the curve between two points, > 0.
    /// @param offset Signed distance of the offset curve from the list, positive on the left.
    /// @return The abscissae; empty when a bound is not positive or the list is empty.
    /// @throw std::bad_alloc As intersect() with a list.
    [[nodiscard]] std::vector<real_type> sample(real_type max_angle, real_type max_length, real_type offset = 0) const;

    /// @brief As sample() with a vector, with the offset positive on the right.
    /// @param max_angle Largest turn of the tangent between two points, > 0.
    /// @param max_length Largest distance along the curve between two points, > 0.
    /// @param offset Signed distance of the offset curve from the list, positive on the right.
    /// @return As sample() with a vector.
    /// @throw std::bad_alloc As intersect() with a list.
    [[nodiscard]] std::vector<real_type> sample_SAE(real_type max_angle,
                                                    real_type max_length,
                                                    real_type offset = 0) const;

    /// @}

   private:
    Status reserve_storage(std::size_t nseg) noexcept override;
    void take_storage(ClothoidList &other) noexcept;
    void release_storage() noexcept;

    ClothoidCurve *m_segment_storage{ nullptr };  // owned, from operator new[]
    real_type *m_abscissa_storage{ nullptr };     // owned, from new[]
    BoundingBox *m_index_storage{ nullptr };      // owned, from new[]
  };

  /// @brief Clothoid list on caller-provided storage of fixed capacity; it never allocates.
  class FixedClothoidList : public ClothoidListBase {
   public:
    /// @brief Empty list on the given storage, which must outlive the list.
    ///
    /// The capacity is min(segments.size(), abscissae.size() - 1) segments; see ClothoidListBuffer.
    /// @param segments Storage of the segments.
    /// @param abscissae Storage of the abscissae of the breakpoints.
    /// @param index Storage of the spatial index, at least list_index_size(capacity) boxes; empty for no index, then
    ///        the closest point queries scan the segments.
    FixedClothoidList(std::span<ClothoidCurve> segments,
                      std::span<real_type> abscissae,
                      std::span<BoundingBox> index = {}) noexcept;

   private:
    Status reserve_storage(std::size_t nseg) noexcept override;
  };

  namespace detail {

    /// @brief The storage of a StaticClothoidList: a base class, so that it is built before the FixedClothoidList
    /// on it.
    /// @tparam MaxSegments Capacity of the list, in segments.
    /// @tparam MaxPoints Largest number of points of the G2 builders.
    template <std::size_t MaxSegments, std::size_t MaxPoints>
    struct StaticListStorage {
      ClothoidListBuffer<MaxSegments> buffer;                               ///< Segments, abscissae and index.
      std::array<real_type, list_workspace_size_v<MaxPoints>> workspace{};  ///< Workspace of the G2 builders.
    };

  }  // namespace detail

  /// @brief Clothoid list that holds its storage and the workspace of its builders: a FixedClothoidList ready to use,
  /// e.g. as a static variable on a microcontroller. It never allocates.
  ///
  /// The segments a builder makes from n points: n - 1 for build_G1(), build_G2() with end angles, build_G2_cyclic()
  /// and build_G2_optimal(); n + 3 for build_G2() with end angles and curvatures; 2 (n - 1) for build_biarc_G1().
  /// @tparam MaxSegments Capacity of the list, in segments; a power of two wastes no space in the spatial index.
  /// @tparam MaxPoints Largest number of points of the builders that need a workspace (the G2 splines).
  template <std::size_t MaxSegments, std::size_t MaxPoints = MaxSegments + 1>
  class StaticClothoidList final : private detail::StaticListStorage<MaxSegments, MaxPoints>, public FixedClothoidList {
   public:
    /// @brief Empty list, with a spatial index.
    StaticClothoidList() noexcept;

    /// @brief Not copyable: the list points to its own storage. See assign().
    StaticClothoidList(const StaticClothoidList &) = delete;
    /// @brief Not copyable: the list points to its own storage. See assign().
    StaticClothoidList &operator=(const StaticClothoidList &) = delete;

    /// @name Building through points with the workspace of the list
    /// The builders of ClothoidListBase, plus overloads that use the workspace held by the list.
    /// @{

    using ClothoidListBase::build_G2;
    using ClothoidListBase::build_G2_cyclic;
    using ClothoidListBase::build_G2_optimal;

    /// @brief As ClothoidListBase::build_G2(), with the workspace of the list.
    /// @param x x coordinates of the 2 <= n <= MaxPoints points.
    /// @param y y coordinates of the points, same size as x.
    /// @param theta_init Angle at the first point.
    /// @param theta_end Angle at the last point.
    /// @param options Options of the spline solver.
    /// @return As ClothoidListBase::build_G2(); Status::capacity_exceeded when n > MaxPoints.
    Status build_G2(std::span<const real_type> x,
                    std::span<const real_type> y,
                    real_type theta_init,
                    real_type theta_end,
                    const SplineOptions &options = {}) noexcept;

    /// @brief As ClothoidListBase::build_G2() with end curvatures, with the workspace of the list.
    /// @param x x coordinates of the 2 <= n <= MaxPoints points.
    /// @param y y coordinates of the points, same size as x.
    /// @param begin Angle and curvature at the first point.
    /// @param end Angle and curvature at the last point.
    /// @param options Options of the spline solver.
    /// @return As the other build_G2().
    Status build_G2(std::span<const real_type> x,
                    std::span<const real_type> y,
                    const EndCondition &begin,
                    const EndCondition &end,
                    const SplineOptions &options = {}) noexcept;

    /// @brief As ClothoidListBase::build_G2_cyclic(), with the workspace of the list.
    /// @param x x coordinates of the 3 <= n <= MaxPoints points; the last point must coincide with the first one.
    /// @param y y coordinates of the points, same size as x.
    /// @param options Options of the spline solver.
    /// @return As the other build_G2().
    Status build_G2_cyclic(std::span<const real_type> x,
                           std::span<const real_type> y,
                           const SplineOptions &options = {}) noexcept;

    /// @brief As ClothoidListBase::build_G2_optimal(), with the workspace of the list.
    /// @param x x coordinates of the 2 <= n <= MaxPoints points.
    /// @param y y coordinates of the points, same size as x.
    /// @param target Functional to minimize.
    /// @param options Options of the spline solver.
    /// @return As the other build_G2().
    Status build_G2_optimal(std::span<const real_type> x,
                            std::span<const real_type> y,
                            SplineTarget target,
                            const SplineOptions &options = {}) noexcept;

    /// @}
  };

  /// @brief Angles at the three points of the biarc through them, see three_point_angles().
  struct ThreePointAngles {
    bool ok{ false };             ///< False when the biarc does not exist (e.g. coincident points).
    real_type theta_begin{ 0 };   ///< Angle at the first point.
    real_type theta_middle{ 0 };  ///< Angle at the middle point.
    real_type theta_end{ 0 };     ///< Angle at the last point.
  };

  /// @brief Angles at three points of the biarc through them; used to guess the tangents of a G1 list.
  ///
  /// The biarc is made of two circle arcs meeting at @p p1 with a common tangent.
  /// @param p0 First point.
  /// @param p1 Middle point.
  /// @param p2 Last point.
  [[nodiscard]] ThreePointAngles three_point_angles(Vec2 p0, Vec2 p1, Vec2 p2) noexcept;

  /// @}

  // -- Inline definitions ---------------------------------------------------------------------------------------------

  inline std::size_t ClothoidListBase::num_segments() const noexcept {
    return m_size;
  }

  inline bool ClothoidListBase::empty() const noexcept {
    return m_size == 0;
  }

  inline std::size_t ClothoidListBase::capacity() const noexcept {
    return m_capacity;
  }

  inline real_type ClothoidListBase::length() const noexcept {
    return m_size == 0 ? 0 : m_s[m_size];
  }

  inline const ClothoidCurve &ClothoidListBase::segment(std::size_t i) const noexcept {
    CLOTHOIDS_ASSERT(i < m_size);
    return m_segments[i];
  }

  inline std::span<const ClothoidCurve> ClothoidListBase::segments() const noexcept {
    return { m_segments, m_size };
  }

  inline std::span<const real_type> ClothoidListBase::abscissae() const noexcept {
    if (m_size == 0) {
      return {};
    }
    return { m_s, m_size + 1 };
  }

  inline bool ClothoidListBase::is_closed() const noexcept {
    return m_closed;
  }

  inline void ClothoidListBase::make_closed() noexcept {
    m_closed = true;
  }

  inline void ClothoidListBase::make_open() noexcept {
    m_closed = false;
  }

  inline SegmentLocation ClothoidListBase::locate(real_type s, std::size_t hint) const noexcept {
    CLOTHOIDS_ASSERT(!empty());
    s = wrap(s);
    for (std::size_t i = hint; i < m_size && i <= hint + 1; ++i) {
      const bool after_begin = i == 0 || s >= m_s[i];
      const bool before_end  = i + 1 == m_size || s < m_s[i + 1];
      if (after_begin && before_end) {
        return { i, s - m_s[i] };
      }
    }
    return locate(s);
  }

  inline real_type ClothoidListBase::wrap(real_type s) const noexcept {
    if (!m_closed) {
      return s;
    }
    CLOTHOIDS_ASSERT(!empty());
    const real_type L = m_s[m_size];
    s                 = std::fmod(s, L);
    return s < 0 ? s + L : s;
  }

  inline real_type ClothoidListBase::x_begin() const noexcept {
    return segment(0).x_begin();
  }

  inline real_type ClothoidListBase::y_begin() const noexcept {
    return segment(0).y_begin();
  }

  inline real_type ClothoidListBase::theta_begin() const noexcept {
    return segment(0).theta_begin();
  }

  inline real_type ClothoidListBase::kappa_begin() const noexcept {
    return segment(0).kappa_begin();
  }

  inline CurveState ClothoidListBase::state_begin() const noexcept {
    return segment(0).state_begin();
  }

  inline real_type ClothoidListBase::theta_end() const noexcept {
    return m_segments[last()].theta_end();
  }

  inline real_type ClothoidListBase::kappa_end() const noexcept {
    return m_segments[last()].kappa_end();
  }

  inline std::size_t ClothoidListBase::last() const noexcept {
    CLOTHOIDS_ASSERT(!empty());
    return m_size - 1;
  }

  template <std::size_t MaxSegments, std::size_t MaxPoints>
  StaticClothoidList<MaxSegments, MaxPoints>::StaticClothoidList() noexcept
      : FixedClothoidList(this->buffer.segments, this->buffer.abscissae, this->buffer.index) {}

  template <std::size_t MaxSegments, std::size_t MaxPoints>
  Status StaticClothoidList<MaxSegments, MaxPoints>::build_G2(std::span<const real_type> x,
                                                              std::span<const real_type> y,
                                                              real_type theta_init,
                                                              real_type theta_end,
                                                              const SplineOptions &options) noexcept {
    return ClothoidListBase::build_G2(x, y, theta_init, theta_end, this->workspace, options);
  }

  template <std::size_t MaxSegments, std::size_t MaxPoints>
  Status StaticClothoidList<MaxSegments, MaxPoints>::build_G2(std::span<const real_type> x,
                                                              std::span<const real_type> y,
                                                              const EndCondition &begin,
                                                              const EndCondition &end,
                                                              const SplineOptions &options) noexcept {
    return ClothoidListBase::build_G2(x, y, begin, end, this->workspace, options);
  }

  template <std::size_t MaxSegments, std::size_t MaxPoints>
  Status StaticClothoidList<MaxSegments, MaxPoints>::build_G2_cyclic(std::span<const real_type> x,
                                                                     std::span<const real_type> y,
                                                                     const SplineOptions &options) noexcept {
    return ClothoidListBase::build_G2_cyclic(x, y, this->workspace, options);
  }

  template <std::size_t MaxSegments, std::size_t MaxPoints>
  Status StaticClothoidList<MaxSegments, MaxPoints>::build_G2_optimal(std::span<const real_type> x,
                                                                      std::span<const real_type> y,
                                                                      SplineTarget target,
                                                                      const SplineOptions &options) noexcept {
    return ClothoidListBase::build_G2_optimal(x, y, target, this->workspace, options);
  }

}  // namespace clothoids
