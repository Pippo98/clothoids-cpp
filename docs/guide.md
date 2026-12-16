# User guide

The C++ API by topic. The first example is in the [README](../README.md#quick-start), complete programs are in
[`examples/`](https://github.com/Pippo98/clothoids-cpp/tree/main/examples), and every function is documented in its header.

- [Headers](#headers)
- [Conventions](#conventions)
- [Hermite interpolation and splines](#hermite-interpolation-and-splines)
- [Segments, circle arcs and biarcs](#segments-circle-arcs-and-biarcs)
- [Spline targets](#spline-targets)
- [Parts, breakpoints and offset curves](#parts-breakpoints-and-offset-curves)
- [Closest point](#closest-point)
- [Intersections](#intersections)
- [Dubins paths](#dubins-paths)
- [Reeds-Shepp paths](#reeds-shepp-paths)
- [Files](#files)
- [Embedded use: no heap, no exceptions](#embedded-use-no-heap-no-exceptions)

## Headers

| Header | Content |
|--------|---------|
| `clothoids/config.hpp` | `real_type` (double), constants, `CLOTHOIDS_ASSERT` |
| `clothoids/types.hpp` | `Vec2`, `Pose`, `CurveState`, `EndCondition`, `Interval`, `BoundingBox`, `ClosestPoint`, `Intersection`, `IntersectionResult`, `SampleResult`, `Status` |
| `clothoids/angles.hpp` | `normalize_angle`, `unwrap_angle` and the other reductions of angles modulo 2π |
| `clothoids/fresnel.hpp` | `fresnel_cs`, `fresnel_moments<N>`, `generalized_fresnel_cs`, `generalized_fresnel_moments<N>` |
| `clothoids/clothoid_curve.hpp` | `ClothoidCurve`: evaluation, offset curves with their length and box, closest point, intersections, bounding box, sampling, integrals, transformations |
| `clothoids/g1.hpp` | `build_G1`, `build_G1_D`, `build_G1_DD` |
| `clothoids/g2_hermite.hpp` | `build_G2_3clothoids`, `build_G2_3clothoids_fixed_length`, `build_G2_2clothoids`, `build_G2_CLC` |
| `clothoids/spline_g2.hpp` | `spline_angles_G2` (P1), `spline_angles_G2_cyclic` (P2), `spline_angles_G2_optimal` (P4..P9), `spline_adjoint_G2`, `spline_adjoint_G2_cyclic` |
| `clothoids/arcs.hpp` | `build_segment`, `build_arc_G1`, `build_arc_3P`, `build_biarc`, `build_biarc_3P` |
| `clothoids/dubins.hpp` | `build_dubins`, `build_dubins_3p` |
| `clothoids/reeds_shepp.hpp` | `build_reeds_shepp`, `reeds_shepp_length`, `build_reeds_shepp_to_point`, `reeds_shepp_length_to_point` |
| `clothoids/clothoid_list.hpp` | `ClothoidList`, `FixedClothoidList`, `StaticClothoidList<N>`, `ClothoidListBuffer<N>`, builders, closest point queries, intersections, `trim`, `joint_gap`, sampling |
| `clothoids/io.hpp` | `save`, `load`, `export_table`, `import_table`: lists as text, on streams |
| `clothoids/version.hpp` | `CLOTHOIDS_VERSION_STRING`, `CLOTHOIDS_VERSION_MAJOR/MINOR/PATCH`, `version()` (generated from `project(VERSION)`) |
| `clothoids/clothoids.hpp` | all of the above but `io.hpp` |
| `clothoids/fwd.hpp` | forward declarations of all the types, for headers that only name them |

The classes in the headers contain declarations and documentation only. The
functions that cost about as much as a call (the parameters of a curve, its
angle and curvature, the derivatives of its position, the bounding box
distance, the size and the segments of a list, `locate(s, hint)`) are defined
`inline` at the end of their header, below an `Inline definitions` line, so
that the compiler inlines them into the calling code (see
[Inline functions](performance.md#inline-functions)). Every other function is defined in
`src/` (the templates `fresnel_moments<N>`, `generalized_fresnel_moments<N>`
and `G2Solution<N>` are instantiated there for the supported `N`). The only
other expressions in the headers are the constants of `config.hpp` and the
compile time sizes `spline_workspace_size_v<N>`, `list_workspace_size_v<N>`
and `list_index_size_v<N>`, needed to size static arrays.

## Conventions

- Every operation that can fail returns a named struct with a `Status`
  (`G1Result`, `G2Solution<N>`, `SplineResult`, with `ok()`) or a `Status`,
  tested with `ok(status)` (found by argument-dependent lookup:
  `if (!ok(path.build_G2(x, y, 0.0, 0.0)))`). `Status` is `[[nodiscard]]`, so
  a status left unchecked is a compiler warning. Nothing throws
  and every function is `noexcept`, except the copy constructor and copy
  assignment of `ClothoidList` and its `intersect` and `sample` overloads that
  return a `std::vector`. `ClothoidList` allocates with the
  non-throwing `operator new`: a failed allocation is `Status::out_of_memory`.
  Values come back in structs (`Vec2`, `CurveState`, `Interval`,
  `G1Derivatives`, ...) instead of output reference arguments.
- A point is a `Vec2 {x, y}`, a point with a tangent angle (or the heading of
  a vehicle) a `Pose {x, y, theta}`, with its curvature too a
  `CurveState {x, y, theta, kappa}`: `build_G1(p0, p1)`,
  `build_dubins(start, goal, k_max)`, `ClothoidCurve(start, dkappa, length)`.
  Braces or designated initializers name the components at the call:
  `build_reeds_shepp({ .x = 0, .y = 0, .theta = 0 }, goal, k_max)`. Sequences
  of points are `std::span<const double>` (a `std::vector`, `std::array` or C
  array converts implicitly), so their size travels with them.
- Offsets are positive on the left, along `(-sin θ, cos θ)` (the ISO
  convention): `closest_point(qx, qy, offset)`, `eval(s, offset)`,
  `intersect(other, out, offset, other_offset)`. The `_SAE` functions take the
  offsets positive on the right: they are the plain ones with the offsets
  negated (and, for the closest points, the normal coordinate `t` negated).
- Abscissae outside `[0, length]` extend the first or last segment; for a
  closed list (`build_G2_cyclic`, `make_closed`) they are wrapped.
- `locate(s, hint)` finds the segment in O(1) when a list is sampled in order
  (and in O(log n) otherwise); all the const functions are thread safe.
- `ClothoidList` and `FixedClothoidList` share every algorithm through
  `ClothoidListBase` (a function can take `const ClothoidListBase &`); they
  differ only in where the segments live. `ClothoidList` is copyable and
  movable; a copy cannot return a `Status`, so it throws `std::bad_alloc` when
  it fails to allocate (and aborts with `-fno-exceptions`), the only exception
  of the library with the vector overloads of `intersect` and `sample`.
  `FixedClothoidList` is neither (it does not own its memory), nor is
  `StaticClothoidList<N>`, a `FixedClothoidList` that holds its storage.
  `assign` copies a list into either of them and returns a `Status` instead.
- `clothoids/fwd.hpp` declares every type without the standard headers the
  full headers need (`<span>`, `<array>`, `<string_view>`: about 50 thousand
  preprocessed lines, 0.25 s per translation unit with clang and libc++), for
  headers that only pass the types by reference or pointer.

## Hermite interpolation and splines

```cpp
// G1: a clothoid between two poses
const clothoids::Pose from{ .x = 0, .y = 0, .theta = 0.3 };
const clothoids::Pose to{ .x = 4, .y = 1, .theta = -0.2 };
const clothoids::G1Result c   = clothoids::build_G1(from, to);    // c.curve, c.iterations, c.status
const clothoids::G1ResultD cd = clothoids::build_G1_D(from, to);  // and cd.derivatives, cd.point_derivatives

// G2: position, angle and curvature at both ends
const clothoids::CurveState start{ 0, 0, 0.5, 0.2 };  // x, y, theta, kappa
const clothoids::CurveState goal{ 6, 2, -1.0, -0.3 };
const clothoids::G2Solution<3> sol = clothoids::build_G2_3clothoids(start, goal);
if (!sol.ok()) { /* sol.status says why */ }

// G2 splines through points
const std::vector<double> x{ 0, 1, 2, 3, 4, 5 };
const std::vector<double> y{ 0, 1, 0, -1, 0, 1 };
clothoids::ClothoidList path;
clothoids::Status st = path.build_G2(x, y, /*theta_init*/ 0.0, /*theta_end*/ 0.8);
st = path.build_G2(x, y, { .theta = 0.0, .kappa = 0.0 }, { .theta = 0.8, .kappa = 0.1 });  // angle and curvature
st = path.build_G2_optimal(x, y, clothoids::SplineTarget::min_jerk2);
```

`build_G1_D` gives the derivatives with respect to the end angles and the end points, `build_G1_DD` also the second
derivatives with respect to the angles. `build_G2_cyclic` makes a periodic spline; its last point must equal the first.

The functions of `clothoids/spline_g2.hpp` work on the angles at the points alone. `spline_adjoint_G2` and
`spline_adjoint_G2_cyclic` give the gradient of a functional of the spline with respect to its points, and
`SplineOptions::warm_start` starts the solver from given angles.

## Segments, circle arcs and biarcs

```cpp
// p0, p1, p2: Vec2 points; pose0, pose1: Pose
clothoids::ArcResult a   = clothoids::build_segment(p0, p1);
a                        = clothoids::build_arc_G1(pose0, p1);     // circle arc with the initial tangent
a                        = clothoids::build_arc_3P(p0, p1, p2);    // circle arc through three points
clothoids::BiarcResult b = clothoids::build_biarc(pose0, pose1);
b                        = clothoids::build_biarc_3P(p0, p1, p2);  // meeting at the middle point
st = path.push_back(b);                                    // b.segments[0], b.segments[1]
st = path.push_back_biarc(pose1);                          // from the end of the list
st = path.build_biarc_G1(x, y, theta);                     // 2 (n - 1) circle arcs, or with guessed angles:
st = path.build_biarc_G1(x, y);

// polylines: lists of segments
st = poly.build_polyline(x, y);                            // n - 1 segments
st = poly.push_back_segment(p1);                           // one vertex more
st = poly.build_polyline(path, 0.01);                      // vertices on path, within 0.01 of it
```

The results are clothoids with `dkappa = 0` (`a.curve`, `b.segments`), so
they have every operation of the curves and the lists: offsets, closest
point, intersections, files. `build_biarc` takes the biarc whose arcs meet on
the bisector of the end tangents, as the original (E. Bertolazzi, M. Frego,
*A note on robust biarc computation*); `build_biarc_3P` the one that
minimizes the bending, also where the iterations of the original fail.

A polyline is a list whose segments have zero curvature: closest points,
intersections, parts and files are those of the lists, and its offset curve
is made of the offsets of the segments, with a gap at each corner (the
original `PolyLine` has no offset curves). `build_polyline(path, tol)` cuts
each segment of `path` into chords of the same length, as many as an arc with
its largest curvature needs to stay within `tol` of them, as the original.

## Spline targets

| `SplineTarget`    | Paper | Minimized functional |
|-------------------|-------|----------------------|
| `min_end_dkappa`  | P4 | `κ'(0)² + κ'(L)²` |
| `min_end_lengths` | P5 | length of the first and last segment |
| `min_length`      | P6 | total length |
| `min_kappa2`      | P7 | `∫ κ² ds` |
| `min_dkappa2`     | P8 | `∫ κ'² ds` |
| `min_jerk2`       | P9 | `∫ κ'² + κ⁴ ds` |

The n - 2 curvature continuity equations leave the two end angles free; the
library eliminates the interior angles with the P1 solver and minimizes the
functional over the two end angles (projected BFGS, gradient from an adjoint
tridiagonal solve). The functionals can have several local minima: the solver
starts from the same guess as the original library.

## Parts, breakpoints and offset curves

```cpp
clothoids::ClothoidList part;
st = path.trim(s_begin, s_end, part);           // or path.trim(s_begin, s_end) in place
st = path.push_back(other);                     // the segments of another list
const clothoids::JointGap g = path.joint_gap(i); // start of segment i + 1 minus end of segment i
const clothoids::JointGap m = path.max_joint_gap();  // the largest jumps: all 0 for a G2 list
st = path.build_from_curvature(start, s, kappa);   // from the pose start, curvature linear between the breakpoints
st = path.build_from_nodes(x, y, s, theta, kappa);         // from the states at the breakpoints

const double len               = path.length(0.5);    // length of the offset curve (also _SAE)
const clothoids::BoundingBox b = path.bounding_box(0.5);
const clothoids::CurveState o  = path.state(s, 0.5);  // point, angle, curvature kappa / (1 - offset kappa)
const std::vector<double> s_draw = path.sample(0.05, 0.2, 0.5);  // turn <= 0.05, step <= 0.2
```

`trim` keeps the part of a list between two abscissae as an open list from
abscissa 0: the segments cut at the ends are trimmed, the others are copied
as they are. On an open list the range is clipped to the list; on a closed
list it goes forward from `s_begin` to `s_end` across the closing point, and
a whole loop starting inside a segment cuts that segment in two (one segment
more than the list, `Status::capacity_exceeded` for a full fixed list).
`closing_gap()`, the `joint_gap(i)` of the last segment, is the gap from the end
of the list to its start, zero for a list that closes with continuous angle
and curvature.

The offset length is the integral of `|1 - offset kappa(s)|`, the two sides
of a cusp of the offset curve added; the box includes the cusps. `sample`
gives increasing abscissae from 0 to the length with the breakpoints, the
inflection points and the cusps among them, such that between two of them the
tangent turns by at most `max_angle` and the (offset) curve is at most
`max_length` long (either bound can be infinite): each step reaches a bound
or the end of a piece, so the count is close to the least possible.
`ClothoidList` returns them in a `std::vector`; every curve and list also
writes them into a buffer of the caller (`sample(max_angle, max_length, out,
offset)`) and returns the number of abscissae also when they do not fit, for a
second call.

## Closest point

```cpp
const clothoids::ClosestPoint p = path.closest_point(qx, qy);  // or (qx, qy, offset)
// p.point, p.s: the closest point and its abscissa; p.t: signed distance of q, positive on the left;
// p.distance; p.segment: index of the segment; p.orthogonal: false when p is an end or a cusp and q is off its normal
const auto near = path.closest_point_in_s_range(qx, qy, s_prev - 1, s_prev + 5);  // tracking along the path
```

On a single arc the projection is the algorithm of Bertolazzi and Frego
(see the references), which handles spirals of any number of turns; on an
offset curve an osculating circle iteration on pieces of the arc that turn by
at most 15 degrees, found by halving the arc and skipping the halves that
cannot hold a closer point (bounded by nested osculating circles), so that the
cost does not grow with the number of turns either. `t` is the signed distance
of the query point from the (offset) curve along the normal at `s`: when
`orthogonal` is true the query point is `eval(s, offset + t)`. Inside a
curve the closest point is orthogonal, except at a cusp of an offset curve
(`offset κ = 1`, where it stops and turns back): there, and at an end of the
curve or of the range of the search, `orthogonal` is true only if the query
point is on the normal.

A list keeps a spatial index: a complete binary tree of the bounding boxes of
its segments, whose nodes cover runs of consecutive segments
(`2 bit_ceil(capacity)` boxes of 32 bytes). The functions that change the list
keep it current (`push_back` in O(log n), the builders and the transformations
in O(n)), so a query only reads it: it is thread safe, does not allocate, and
one index serves every offset (the boxes are enlarged by the offset). The query
visits the segments whose box can hold a closer point and solves them nearest
box first. `closest_point_in_range` (segments `first..last`) and
`closest_point_in_s_range` (abscissae) restrict the search to a part of the
list; on a closed list the ranges can wrap around the closing point. A
`FixedClothoidList` has the index when it is given storage for it
(`ClothoidListBuffer<N>::index`), otherwise its queries scan the segments.

## Intersections

```cpp
for (const clothoids::Intersection &x : path.intersect(other_path)) {  // or (other_path, offset, other_offset)
  // x.s1, x.s2: abscissae on the two lists; x.point; x.segment1, x.segment2;
  // x.overlap: a stretch shared by them, from (s1, s2) to (s1_end, s2_end)
}
std::array<clothoids::Intersection, 64> out;                   // without heap: a buffer of the caller
const clothoids::IntersectionResult r = a.intersect(b, out);   // or (b, out, offset_a, offset_b)
const bool hit = path.collision(other_path, 0.5, 0.5);         // the borders 0.5 to the left touch
```

`intersect` and `collision` (and the `_SAE` forms) take two arcs, two
lists, or a list and an arc, each with an offset. Each arc is cut where its
offset curve has a cusp or an inflection point; the pieces are bounded by the
box around their chord (they turn by at most a right angle) or by a disk, and
the pairs of pieces whose bounds overlap are solved:

- when the tangent directions of the two pieces cannot be parallel they cross
  at most once, and the Newton method finds the crossing;
- else the pieces are halved down to 15 degrees, checked for a shared stretch
  (two offset curves of clothoids that coincide on a stretch coincide wherever
  both are defined), and halved further while their bounds overlap; short
  nearly parallel pieces are solved as graphs over each other, which finds the
  tangent points and the double crossings.

Points closer than 1e-10 times the size of the curves (their largest
coordinate or length, at least 1) are common to them; a tangent point is ill
conditioned and found to about 1e-8. A crossing at a joint of a list is
reported once; a stretch shared by two lists is one entry, also across their
joints. Between lists, only the pairs of segments whose boxes, enlarged by the
offsets, overlap are solved, found through the two spatial indices.

The results are sorted by `s1`. `ClothoidList` returns them in a
`std::vector`; every curve and list also writes them into a buffer of the
caller, and then nothing is allocated. When the buffer is too small the status is `Status::capacity_exceeded` and
`count` is the size of a buffer that holds them all (the pieces of a shared
stretch are joined only at the end, so it can be larger than the final
count). The results are checked against brute force on thousands of random
pairs of curves and lists (all the crossings, no others) and against the
original library, which misses some crossings and reports others more than
once (see [Fixed](original_library.md#fixed), rows 24-26).

Repeated collision checks of a path that moves a little at a time (a planner
trying nearby poses) can keep a `CollisionHint`, one per pair of lists:

```cpp
clothoids::CollisionHint hint;                       // kept by the caller between the checks
for (const clothoids::ClothoidList &pose : candidates) {
  const bool hit = path.collision(pose, hint, 0.5, 0.5);  // also with an arc, and _SAE
}
```

The check solves the pair of segments of the hint first, and stores in it the
pair where it finds a collision; the result is the same as without the hint.
It saves the pairs whose boxes overlap but do not meet, visited before the
colliding one: a path crossing a moved copy of itself at a small angle is
checked in about half the time (see [Fixed or dynamic list, static or shared library](performance.md#fixed-or-dynamic-list-static-or-shared-library)). A search also
evaluates the parts of each segment (their end points on the offset curve)
once, for all the segments of the other list it meets, without keeping
anything after it returns. Python has `cl.CollisionHint()` and the keyword
`hint=` of the collision methods of a list; C has
`clothoids_list_collision_hint`, with the hint as two ints (`{-1, -1}` at the
first call).

## Dubins paths

```cpp
clothoids::DubinsResult p = clothoids::build_dubins(start, goal, k_max);  // two Pose
// p.type: LSL, RSR, LSR, RSL, LRL or RLR; p.segments: three arcs of curvature +-k_max or segments
// p.length(), p.derivatives.length.d_theta0, p.derivatives.length.d_theta1
st = path.push_back(p);

// through the point middle, the angle there searched: two Dubins paths
clothoids::Dubins3pResult q = clothoids::build_dubins_3p(start, middle, goal, k_max);
// q.paths[0], q.paths[1], q.length(), q.theta_middle(), q.evaluations; options: Dubins3pOptions{method, tolerance, ...}
st = path.push_back(q);
// a route through the points x, y: the angle at each inner point found by a greedy sequence of build_dubins_3p
st = route.build_dubins_route(x, y, theta_init, theta_end, k_max);  // 3 (n - 1) segments
```

The paths of the six kinds are computed as in the original and the shortest
one is taken; the tests also compare its length with the closed forms of
Shkel and Lumelsky on 2000 random problems. The gradient is that of the
length of the same kind of path, as in the original.

`build_dubins_3p` has the search methods of `Dubins3p` of the original
(sampling, pattern search by halving or by thirds, either refined by the
roots of the derivative of the length, and a geometric construction with an
ellipse); they give the same paths, with the same number of evaluations, on
the reference problems. The length is not continuous in the middle angle, and
the shortest path is often at a jump: the default method, pattern search by
thirds with roots, refines down to an angle bracket of 1e-8 instead of the
original's one degree, and rejects a root longer than the samples around it
(see [Fixed](original_library.md#fixed), rows 34-35), so it is never longer than sampling
every degree. The ellipse method is fast but approximate.

## Reeds-Shepp paths

```cpp
clothoids::ReedsSheppResult p = clothoids::build_reeds_shepp(start, goal, k_max);  // two Pose
// p.count segments (3 to 5) in the direction of travel, p.reverse[i] for those driven backward, p.word ("LRSLR")
const clothoids::Pose car = p.pose(s);  // the vehicle after driving s: its heading, plus pi when backward
const bool back = p.backward(s);        // and p.gear_changes(), the number of cusps
double d = clothoids::reeds_shepp_length(start, goal, k_max);  // the length only: for planners
d = clothoids::reeds_shepp_length(start, goal, k_max, clothoids::ReedsSheppMethod::exhaustive);
// to a point (a Vec2), the final heading free: 2 or 3 segments
clothoids::ReedsSheppResult q = clothoids::build_reeds_shepp_to_point(start, point, k_max);
d = clothoids::reeds_shepp_length_to_point(start, point, k_max);  // e.g. a distance transform of a grid
```

The default method follows I. Ibrahim, W. Decré, J. Swevers, *Accelerated
Reeds-Shepp and Under-Specified Reeds-Shepp Algorithms for Mobile Robot Path
Planning* (IEEE Transactions on Robotics, 2025): a partition of the
configuration space selects one of 20 kinds of paths, whose formulas (those of
Reeds and Shepp) are the only ones evaluated. The exhaustive method evaluates
the 44 candidates of OMPL and takes the shortest. A segment driven backward is
a clothoid traced in the direction of travel: the heading of the vehicle is
its angle plus π, and the angle of the list jumps by π at each cusp.

Measured on 4 million random queries (an Apple M2 Max, clang -O3): the length
of either method agrees with OMPL within 2e-14 r (r the turning radius), the
paths reach the goal within 4e-14 r; the accelerated length takes 0.11 to
0.14 µs, the exhaustive one 1.3 µs (OMPL 1.35 µs, the code of the authors of
the paper 0.11 to 0.18 µs on the same queries). Within about 1e-9 r of a few
boundaries between the regions the partition can select a path longer than
the shortest by up to that distance, as the code of the authors does (5e-10 r
for the goal (1e-9 r, 2 r, π)). In the text of the paper the path of type P18
is written l⁻r⁺l⁻; the formulas of the paper and its code give r⁺l⁻r±.
`benchmarks/benchmark_reeds_shepp.cpp` times the two methods.

With the final heading free (section III of the paper) the plane around the
start splits into three regions with a shortest path of a fixed kind each: a
turn and a segment (r⁺s⁺), a turn back, a quarter turn and a segment
(l⁻r⁺s⁺), two turns with a cusp (l⁻r⁺), or their mirrors. The path follows in
closed form from the tangents to the turning circles of the start and from the
intersection of two circles (0.06 µs for the length). On 3000 random goals
its length equals the minimum over the final heading found by a brute force
search with the exhaustive method. The code of the authors for this problem
gets the third region wrong: on those 3000 goals its heading gives a longer
path for 440, all of them in that region (every goal of the region we tried),
up to 0.77 r longer in our tests.

## Files

```cpp
#include <clothoids/io.hpp>

std::ofstream out("path.txt");
clothoids::Status st = clothoids::save(out, path);          // the format of the original library
std::ifstream in("path.txt");
clothoids::LoadResult r = clothoids::load(in, path);        // r.status, r.line of the first error
clothoids::export_table(table_out, path);                   // x y theta0 kappa0 dkappa L, one segment per line
r = clothoids::import_table(table_in, path);                // exact
```

`save` and `load` use the format of `ClothoidList::save` and
`ClothoidList::load` of the original library (two lines `x y theta kappa`
per segment, at its start and at its end), so files go both ways between
the two libraries (checked by the tests). `load` rebuilds each segment with
`build_G1` and checks the curvatures of the file within a tolerance (1e-8 by
default); the file can start with the header `CLOTHOID_LIST` and the number
of segments. The table holds the parameters of the segments and reads back
exactly. The numbers are written in the shortest form that reads back to the
same double, whatever the locale. On an error the list is left empty and
`LoadResult::line` is the line of the file; a failed stream is
`Status::io_error`. The functions work on any `std::istream` or
`std::ostream`; they do not allocate or throw themselves, but they let an
exception enabled on the stream through.

## Embedded use: no heap, no exceptions

The core never allocates, never throws and does no I/O. The two exceptions are
`ClothoidList`, which uses the heap, and the file functions of
`clothoids/io.hpp`, which `clothoids.hpp` does not include. It builds with
`-fno-exceptions -fno-rtti` (checked by the `no_exceptions_no_rtti` test) and
the static API is checked not to call `operator new`.

```cpp
#include <clothoids/clothoids.hpp>

// static memory: up to 32 segments, their spatial index and the scratch space of the solvers
clothoids::StaticClothoidList<32> path;

clothoids::Status st = path.build_G2(x, y, theta0, theta1);  // up to 33 points: n - 1 segments
clothoids::ClosestPoint p = path.closest_point(qx, qy);
```

`StaticClothoidList<MaxSegments, MaxPoints = MaxSegments + 1>` holds a
`ClothoidListBuffer<MaxSegments>` and the workspace of the G2 builders for up
to `MaxPoints` points; a builder makes n - 1 segments from n points, n + 3
with the curvatures at the ends, 2 (n - 1) biarcs. The same storage can be
given to a `FixedClothoidList` by hand: `FixedClothoidList path(buffer.segments,
buffer.abscissae, buffer.index)` and a workspace span passed to the G2
builders. The spline functions take their scratch memory as a span:
`spline_workspace_size(n)` reals for `spline_angles_*` and `spline_adjoint_*`,
`list_workspace_size(n)` for the list builders (about 28 doubles per point);
the `_v<N>` forms are the same numbers as constant expressions. The spatial
index takes `list_index_size(n)` boxes (`2 bit_ceil(n)`, 64 bytes per segment
when `n` is a power of two); without it (`FixedClothoidList(segments,
abscissae)`) the closest point queries scan the segments. A closest point
query uses about 1.5 KB of stack, an intersection about 11 KB (13 KB between
lists). A `FixedClothoidList` returns
`Status::capacity_exceeded` instead of growing.
Precondition violations (e.g. an out of range segment index) are checked by
`CLOTHOIDS_ASSERT`, which defaults to `assert` and can be redefined.
