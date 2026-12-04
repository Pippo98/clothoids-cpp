# clothoids

[![CI](https://github.com/Pippo98/cloth/actions/workflows/ci.yml/badge.svg)](https://github.com/Pippo98/cloth/actions/workflows/ci.yml)

A small, fast C++20 library for G2 clothoid curves:

- Fresnel integrals and their generalized moments;
- `ClothoidCurve`, a clothoid arc (segments and circle arcs included);
- G1 Hermite interpolation (`build_G1`, with first and second derivatives with respect to the end angles and first
  derivatives with respect to the end points);
- G2 Hermite interpolation: three-arc, two-arc and clothoid-segment-clothoid
  solvers;
- G2 clothoid splines through points: assigned end angles (P1), periodic (P2)
  and optimal end angles for six functionals (P4..P9), and the adjoints of P1 and P2: the gradient of a functional of
  the spline with respect to its points (`spline_adjoint_G2`, `spline_adjoint_G2_cyclic`); a warm start from given
  angles (`SplineOptions::warm_start`);
- `ClothoidList`, a sequence of clothoids evaluated by arc length, and
  `FixedClothoidList`, the same on caller-provided (e.g. static) memory; lists
  built from their curvature or from the states at their breakpoints, joined,
  cut to a range of abscissae (also across the closing point), and the jumps
  at their joints;
- segments, circle arcs (from a point with a tangent to a point, through three
  points) and biarcs (two states joined by two circle arcs, three points), as
  clothoids with constant curvature, and lists of biarcs through points;
- Reeds-Shepp paths: the shortest path between two states for a vehicle that
  also drives backward, with the accelerated partition of Ibrahim, Decré and
  Swevers (2025), about ten times faster than an exhaustive search, and the
  shortest path from a state to a point (the final heading free) in closed
  form;
- polylines, as lists of segments: through points, or approximating a curve
  or a list within a tolerance;
- Dubins paths: the shortest path between two states with bounded curvature,
  and the gradient of its length with respect to the end angles, and the
  shortest path through three points with the middle angle free;
- offset curves of curves and lists: points, angle and curvature, length,
  bounding box, and abscissae for drawing them as polylines with bounded turn
  and step;
- closest point of a curve or of a list, or of their offset curves, to a
  point (ISO and SAE conventions), also on a range of a list, through a
  spatial index of the list;
- intersections and collisions of curves and lists, or of their offset
  curves: crossings, tangent points and the stretches they share;
- lists saved to and loaded from text files, in the format of the original
  library and as an exact table of the parameters;
- Python, MATLAB/Octave, C and Maple interfaces built on the same code.

It is a reimplementation of the G2 part of
[ebertolazzi/Clothoids](https://github.com/ebertolazzi/Clothoids) (branch
`Clothoids3.0`), whose algorithms are described in the papers listed at the
end. The results are checked against the original library on more than a
thousand problems; the bugs found on the way are listed in
[Fixed](#fixed).

## Build

Only CMake (>= 3.25) and a C++20 compiler are needed. The third-party code
(Catch2 for the tests, pybind11 for the Python module) are git submodules in
`external/`, needed only by the tests and the Python module.

```sh
git clone --recurse-submodules <url> clothoids   # or: git submodule update --init
cmake -S clothoids -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
# with the tests:
cmake -S clothoids -B build -DCLOTHOIDS_BUILD_TESTS=ON && cmake --build build && ctest --test-dir build
```

The sources are compiled once, as position independent code, and the same
object files make both libraries:

| Target | File |
|--------|------|
| `clothoids::clothoids_static` | `libclothoids.a` (`clothoids_static.lib` on Windows) |
| `clothoids::clothoids_shared` | `libclothoids.so` / `.dylib` / `clothoids.dll` |
| `clothoids::clothoids` | the shared one if `BUILD_SHARED_LIBS` is set (or it is the only one built), else the static one |

| Option                       | Default          | Meaning                                         |
|------------------------------|------------------|-------------------------------------------------|
| `CLOTHOIDS_BUILD_STATIC`     | ON               | static library                                  |
| `CLOTHOIDS_BUILD_SHARED`     | ON               | shared library                                  |
| `CLOTHOIDS_BUILD_TESTS`      | OFF              | Catch2 unit tests, run against both libraries   |
| `CLOTHOIDS_BUILD_EXAMPLES`   | ON at top level  | programs in `examples/`                         |
| `CLOTHOIDS_BUILD_BENCHMARKS` | OFF              | `benchmarks/`, linked with both libraries       |
| `CLOTHOIDS_BUILD_PYTHON`     | OFF              | Python module (needs the Python headers)        |
| `CLOTHOIDS_BUILD_MATLAB`     | OFF              | MEX file (needs MATLAB, found by `FindMatlab`)  |
| `CLOTHOIDS_BUILD_C_API`      | OFF              | C interface `libclothoids_c`, used by Maple     |
| `CLOTHOIDS_MAPLE_TOOLBOX_DIR` | `share/clothoids/maple/toolbox` | where `cmake --install` puts the Maple toolbox: relative to the prefix, or absolute (`$HOME/maple/toolbox`) |
| `CLOTHOIDS_BUILD_DOCS`       | OFF              | target `clothoids_docs`, API documentation (needs Doxygen) |
| `CLOTHOIDS_ENABLE_IPO`       | OFF              | link time optimization, see [Performance](#performance) |
| `CLOTHOIDS_INSTALL`          | ON at top level  | install rules and CMake package                 |

When the submodules are not checked out, installed Catch2 and pybind11 are
used through `find_package`.

The CI (`.github/workflows/ci.yml`) builds and runs the tests on Linux (GCC
and Clang), macOS and Windows (MSVC), and with AddressSanitizer and
UndefinedBehaviorSanitizer; it also installs the Python package with pip,
builds a program against the installed CMake package and through
FetchContent (`tests/package`), and checks the formatting with the pinned
clang-format.

### API documentation

Every public header is documented with Doxygen comments, grouped in topics
(Fresnel integrals, clothoid curve, G1 and G2 Hermite interpolation, splines,
lists, C interface) and, inside each header, in blocks of related functions.

```sh
cmake -S clothoids -B build -DCLOTHOIDS_BUILD_DOCS=ON
cmake --build build --target clothoids_docs   # writes build/docs/html/index.html
```

The Docs workflow (`.github/workflows/docs.yml`) builds them with a pinned
Doxygen and publishes them on GitHub Pages at every push to `main` that touches
the public headers, the README or the docs configuration, or when run by hand.

### Using the library from CMake

The project can be added with `add_subdirectory`, `FetchContent` or
`find_package`. As a subproject it builds only the libraries: tests,
examples, benchmarks and install rules are off, nothing global is changed and
every target and option has the `clothoids` prefix.

```cmake
include(FetchContent)
FetchContent_Declare(clothoids
  GIT_REPOSITORY <url>
  GIT_TAG        <tag or commit>
  GIT_SUBMODULES "")             # Catch2 and pybind11 are not needed
FetchContent_MakeAvailable(clothoids)
# or: add_subdirectory(clothoids), or find_package(clothoids REQUIRED) after
# cmake --install

target_link_libraries(my_target PRIVATE clothoids::clothoids)        # or
target_link_libraries(my_target PRIVATE clothoids::clothoids_static) # explicit
```

Set `CLOTHOIDS_BUILD_SHARED` (or `CLOTHOIDS_BUILD_STATIC`) to `OFF` before
`FetchContent_MakeAvailable` to build one library only.

## Quick start

```cpp
#include <clothoids/clothoids.hpp>

// G2 Hermite interpolation: position, angle and curvature at both ends
const clothoids::CurveState start{ 0, 0, 0.5, 0.2 };   // x, y, theta, kappa
const clothoids::CurveState goal{ 6, 2, -1.0, -0.3 };
const clothoids::G2Solution<3> sol = clothoids::build_G2_3clothoids(start, goal);
if (!sol.ok()) { /* sol.status says why */ }

// G2 spline through points
const std::vector<double> x{ 0, 1, 2, 3, 4, 5 };
const std::vector<double> y{ 0, 1, 0, -1, 0, 1 };
clothoids::ClothoidList path;
clothoids::Status st = path.build_G2(x, y, /*theta_init*/ 0.0, /*theta_end*/ 0.8);
st = path.build_G2(x, y, { .theta = 0.0, .kappa = 0.0 }, { .theta = 0.8, .kappa = 0.1 });  // angle and curvature
st = path.build_G2_optimal(x, y, clothoids::SplineTarget::min_jerk2);

// evaluation by arc length
const clothoids::Vec2 p       = path.eval(1.5);
const clothoids::CurveState q = path.state(1.5);   // x, y, theta, kappa

// a clothoid, a Dubins or a Reeds-Shepp path between two poses
const clothoids::Pose from{ .x = 0, .y = 0, .theta = 0.3 };
const clothoids::Pose to{ .x = 4, .y = 1, .theta = -0.2 };
const clothoids::G1Result c = clothoids::build_G1(from, to);
```

More in [`examples/`](examples).

## API overview

| Header | Content |
|--------|---------|
| `clothoids/config.hpp` | `real_type` (double), constants, `CLOTHOIDS_ASSERT` |
| `clothoids/types.hpp` | `Vec2`, `Pose`, `CurveState`, `EndCondition`, `Interval`, `BoundingBox`, `ClosestPoint`, `Intersection`, `IntersectionResult`, `SampleResult`, `Status` |
| `clothoids/fresnel.hpp` | `fresnel_cs`, `fresnel_moments<N>`, `generalized_fresnel_cs`, `generalized_fresnel_moments<N>` |
| `clothoids/clothoid_curve.hpp` | `ClothoidCurve`: evaluation, offset curves with their length and box, closest point, intersections, bounding box, sampling, integrals, transformations |
| `clothoids/g1.hpp` | `build_G1`, `build_G1_D`, `build_G1_DD` |
| `clothoids/g2_hermite.hpp` | `build_G2_3clothoids`, `build_G2_3clothoids_fixed_length`, `build_G2_2clothoids`, `build_G2_CLC` |
| `clothoids/spline_g2.hpp` | `spline_angles_G2` (P1), `spline_angles_G2_cyclic` (P2), `spline_angles_G2_optimal` (P4..P9), `spline_adjoint_G2`, `spline_adjoint_G2_cyclic` |
| `clothoids/clothoid_list.hpp` | `ClothoidList`, `FixedClothoidList`, `StaticClothoidList<N>`, `ClothoidListBuffer<N>`, builders, closest point queries, intersections, `trim`, `joint_gap`, sampling |
| `clothoids/io.hpp` | `save`, `load`, `export_table`, `import_table`: lists as text, on streams |
| `clothoids/clothoids.hpp` | all of the above but `io.hpp` |
| `clothoids/fwd.hpp` | forward declarations of all the types, for headers that only name them |

The classes in the headers contain declarations and documentation only. The
functions that cost about as much as a call (the parameters of a curve, its
angle and curvature, the derivatives of its position, the bounding box
distance, the size and the segments of a list, `locate(s, hint)`) are defined
`inline` at the end of their header, below an `Inline definitions` line, so
that the compiler inlines them into the calling code (see
[Inline functions](#inline-functions)). Every other function is defined in
`src/` (the templates `fresnel_moments<N>`, `generalized_fresnel_moments<N>`
and `G2Solution<N>` are instantiated there for the supported `N`). The only
other expressions in the headers are the constants of `config.hpp` and the
compile time sizes `spline_workspace_size_v<N>`, `list_workspace_size_v<N>`
and `list_index_size_v<N>`, needed to size static arrays.

Conventions:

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

### Closest point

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

### Intersections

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
once (see [Fixed](#fixed), rows 24-26).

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
checked in about half the time (see [Fixed or dynamic list, static or shared
library](#fixed-or-dynamic-list-static-or-shared-library)). A search also
evaluates the parts of each segment (their end points on the offset curve)
once, for all the segments of the other list it meets, without keeping
anything after it returns. Python has `cl.CollisionHint()` and the keyword
`hint=` of the collision methods of a list; C has
`clothoids_list_collision_hint`, with the hint as two ints (`{-1, -1}` at the
first call).

### Spline targets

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

### Parts, breakpoints and offset curves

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

### Segments, circle arcs and biarcs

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

### Dubins paths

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
(see [Fixed](#fixed), rows 34-35), so it is never longer than sampling
every degree. The ellipse method is fast but approximate.

### Reeds-Shepp paths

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

### Files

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

The core never allocates, never throws and does no I/O (`ClothoidList`
apart, and the file functions
of `clothoids/io.hpp` are separate, and `clothoids.hpp` does not include
them). It builds with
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

## Python

```sh
pip install git+https://github.com/Pippo98/cloth.git
```

pip runs the same CMake build through
[scikit-build-core](https://scikit-build-core.readthedocs.io) (`pyproject.toml`):
it needs CMake >= 3.25 and a C++20 compiler (pip installs CMake itself when a
recent enough one is not found) and gives a self-contained extension module
(the static library is linked in). `pip install .` does the same from a
checkout. For development, without pip:

```sh
cmake -S . -B build -DCLOTHOIDS_BUILD_PYTHON=ON && cmake --build build
PYTHONPATH=build/bindings/python python3
```

```python
import math

import clothoids as cl

sol = cl.build_G2_3clothoids((0, 0, 0.5, 0.2), (6, 2, -1.0, -0.3))  # CurveState or (x, y, theta, kappa)
path = cl.ClothoidList()
assert path.build_G2([0, 1, 2, 3], [0, 1, 0, 1], 0.0, 0.0) == cl.Status.ok
xs, ys = path.eval([path.length * k / 100 for k in range(101)])
p = path.closest_point(1.5, 0.2)  # p.point, p.s, p.t, p.distance, p.segment, p.orthogonal; closest_point_SAE
xs = path.intersect(cl.ClothoidCurve((1.5, -1, 1.57, 0), 0, 3))  # Intersection objects, also with offsets
s = path.sample(0.05, math.inf, 0.2)      # abscissae for drawing the offset curve; also offset_length, bounding_box
path.trim(0.5, 2.0)                       # also push_back(other), joint_gap(i), max_joint_gap(), closing_gap()
b = cl.build_biarc((0, 0, 0.3), (2, 1, -0.4))  # poses: cl.Pose or (x, y, theta); also build_segment, build_arc_G1, ...
p = cl.build_dubins((0, 0, 0.3), (4, 1, -0.5), 1.5)  # p.type, p.segments, p.derivatives.length
poly = cl.ClothoidList()
poly.build_polyline(path, 0.01)            # vertices on path; also build_polyline(x, y), push_back_segment((x, y))
hint = cl.CollisionHint()                  # kept across repeated checks of lists that move a little
hit = path.collision(poly, 0.1, 0.1, hint=hint)  # hint.segment1, hint.segment2: where it collided
q = cl.build_dubins_3p((0, 0, 0), (2, 1), (4, 0, -1), 1)  # q.paths, q.theta_middle; method=cl.Dubins3pMethod.ellipse
route = cl.ClothoidList()
route.build_dubins_route([0, 3, 6], [0, 2, 0], 0.0, 0.0, 0.5)  # Dubins paths through the points
rs = cl.build_reeds_shepp((0, 0, 0), (-1, 2, 1), 1.5)  # rs.segments, rs.reverse, rs.word, rs.pose(s), rs.gear_changes()
rp = cl.build_reeds_shepp_to_point((0, 0, 0), (3, 1), 1)  # the final heading free; also cl.reeds_shepp_length_to_point
path.save("path.txt")                 # also load, export_table, import_table: a Status or a LoadResult
```

Points are `(x, y)` tuples and sequences of abscissae give `(xs, ys)` lists, so
NumPy is not needed; any sequence of numbers is accepted as input. A `Pose`,
`CurveState` or `EndCondition` argument also takes a tuple, `(x, y, theta)`,
`(x, y, theta, kappa)` or `(theta, kappa)`. The names are those of C++, with
the offsets positive on the left and `_SAE` twins; the length of an offset
curve is `offset_length(offset)`, since `length` is a property.
`cmake --install` puts the module in `CLOTHOIDS_PYTHON_INSTALL_DIR` (install
component `python`; the C++ headers and libraries are the component
`development`, the C interface `c_api`, the MEX file `matlab`).

## MATLAB and Octave

The MATLAB interface follows the original Clothoids toolbox: the classes
`ClothoidCurve` and `ClothoidList` (with the shared methods in `CurveBase`) hold
a handle to a C++ object living in the MEX file of their class,
`ClothoidCurveMexWrapper` or `ClothoidListMexWrapper`. Each MEX file exports its
functions by name, `ClothoidListMexWrapper('build_G2', handle, ...)`, through a
table of commands; `FresnelCS` is a plain MEX function. The method names are
those of C++; points are vectors `[x y]`, poses `[x y theta]` and curve states
`[x y theta kappa]`.

```matlab
L = ClothoidList();
L.build_G2([0 1 2 3], [0 1 0 1], 0, 0);
[x, y] = L.eval(linspace(0, L.length(), 100));
L.plot();
[x, y, s, t, iflag, dst, segment] = L.closest_point(1.5, 0.2);   % also (qx, qy, offset, 'SAE')
L.save('path.txt'); L.load('path.txt');                         % also export_table, import_table
s = L.sample(0.05, Inf, 0.2);                                   % abscissae for drawing; also length(offset), bounding_box(offset)
L.trim(0.5, 2.0);                                               % also push_back(other), joint_gaps, get_STK, get_XY
L.build_biarc_G1([0 1 2 3], [0 1 0 1]);                         % biarcs; also C.build_segment, C.build_arc_G1, C.build_arc_3P
[type, grad] = L.build_dubins([0 0 0.3], [4 1 -0.5], 1.5);      % Dubins path between poses [x y theta]: 'LSL', ...
types = L.build_dubins_3p([0 0 0], [2 1], [4 0 -1], 1);          % through the point [2 1]; optional method and tolerance
L.build_dubins_route([0 3 6], [0 2 0], 0, 0, 0.5);               % Dubins paths through the points
[word, rev] = L.build_reeds_shepp([0 0 0], [-1 2 1], 1.5);       % forward and backward; ClothoidList.reeds_shepp_length
[x, y, heading, back] = L.reeds_shepp_pose(rev, L.length() / 2); % the vehicle along the path
L.build_reeds_shepp_to_point([0 0 0], [3 1], 1);                 % free final heading
P = ClothoidList(); P.build_polyline(L, 0.01);                   % also P.build_polyline(x, y), P.push_back_segment([x y])
[s1, s2, overlap] = L.intersect(ClothoidCurve([1.5 -1 pi/2 0], 0, 3));   % also (other, offs, offs_other, 'SAE')
H = ClothoidList(); H.build_G2_3clothoids([0 0 0.5 0.2], [6 2 -1 -0.3]);  % states [x y theta kappa]
```

The closest point methods keep the signatures of the original toolbox
(`closest_point`, `distance`, `closest_point_in_range`,
`closest_point_in_s_range`, with an optional offset and `'ISO'` or `'SAE'`),
take arrays of query points and return the same outputs for all of them,
`[x, y, s, t, iflag, dst]` plus the 1-based `segment` for a list (`iflag` is 1
for an orthogonal projection, -1 otherwise); segment indices are 1-based.

Objects are handles (`B = A` shares the curve, `B = A.copy()` duplicates it)
and `save`/`load` rebuild them. Failures raise MATLAB errors:
`clothoids:argument` for a wrong call, `clothoids:invalid_input` for data that
break a precondition, `clothoids:<status>` when the library fails (e.g.
`clothoids:not_converged`).

With `-DCLOTHOIDS_BUILD_MATLAB=ON` CMake builds the MEX files with
`matlab_add_mex` into `<build>/bindings/matlab/toolbox`, next to the classes:
that is the folder to add to the MATLAB path (`cmake --install` puts the same
files in `lib/matlab`). For Octave, build each MEX file in the folder of the
classes:

```sh
for f in ClothoidCurveMexWrapper ClothoidListMexWrapper FresnelCS; do
  CXXFLAGS="-std=c++20 -O2" mkoctfile --mex -Iinclude -o bindings/matlab/$f bindings/matlab/$f.cpp src/*.cpp
done
```

See `bindings/matlab/clothoids_example.m`. With the tests enabled and MATLAB
installed, the `matlab_bindings` test runs `bindings/matlab/tests` in MATLAB
(checked with R2026b on macOS); without MATLAB, the `matlab_gateway_emulated`
test runs the MEX files on an emulation of the C MEX API. Octave is untested.

## C and Maple

`bindings/c/include/clothoids_c.h` is a plain C interface (arrays of doubles,
status codes, no handles) in the shared library `libclothoids_c`, built with
`-DCLOTHOIDS_BUILD_C_API=ON`. Its functions have the names of C++
(`clothoids_build_dubins`, `clothoids_list_build_G2`, ...); a point is
`double[2]`, a pose `double[3]`, a curve state `double[4]`. The library is self-contained (the static
library is linked in) and exports only its `clothoids_*` functions, so it can
be loaded by any foreign function interface.

`bindings/maple/Clothoids.mpl` is a Maple package on top of it, through
`define_external`. The build makes it a Maple toolbox,
`build/bindings/maple/toolbox/Clothoids`: the package saved to an archive
(`lib/Clothoids.mla`) with its help pages (`lib/Clothoids.help`), when
command-line Maple is found (see `CLOTHOIDS_MAPLE_EXECUTABLE`), next to a copy
of the C library, which the package finds by itself. Maple loads the toolboxes in `~/maple/toolbox` at
startup: copy the folder there, or let the install do it:

```sh
cmake -B build -DCLOTHOIDS_BUILD_C_API=ON -DCLOTHOIDS_MAPLE_TOOLBOX_DIR=$HOME/maple/toolbox
cmake --build build
cmake --install build --component maple
```

Then, in any worksheet (`?Clothoids` opens the help of the package and
`?Clothoids[ListG2]` that of a command, made from `bindings/maple/help`;
`Describe(Clothoids)` lists the commands with their arguments):

```maple
with(Clothoids):
P := G2_3Clothoids([0, 0, 0.5, 0.2], [6, 2, -1.0, -0.3]):   # 3 clothoids [x0, y0, theta0, kappa0, dkappa, L]
S := ListG2([0, 1, 2, 3], [0, 1, 0, 1], 0.0, 0.0):
ListEval(S, [0.5, 1.0, 1.5]);                         # [xs, ys, thetas, kappas]
ListSave(S, "path.txt"): ListLoad("path.txt"):        # also ListExportTable, ListImportTable
ListTrim(S, 0.5, 2.0);                                 # also ListJointGaps, ListFromCurvature, ListFromNodes
Biarc([0, 0, 0.3], [2, 1, -0.4]);                      # poses [x, y, theta]; also Segment, ArcG1, Arc3P, Biarc3P
Dubins([0, 0, 0.3], [4, 1, -0.5], 1.5);                # [path, kind, gradient]
Dubins3P([0, 0, 0], [2, 1], [4, 0, -1], 1);            # [path, kinds, evaluations]; method = "ellipse", ...
DubinsRoute([0, 3, 6], [0, 2, 0], 0, 0, 0.5);          # Dubins paths through the points
RS := ReedsShepp([0, 0, 0], [-1, 2, 1], 1.5);          # [path, word, reverse]; also ReedsSheppLength
ReedsSheppPose(RS, 1.0);                               # [x, y, heading, backward] after driving 1.0
ReedsSheppToPoint([0, 0, 0], [3, 1], 1);               # free final heading; also ReedsSheppLengthToPoint
ListPolylineApprox(S, 0.01);                           # also ListPolyline(x, y)
ListSample(S, 0.05, infinity, offset = 0.2);           # also ListLength and ListBoundingBox with an offset
ListIntersect(S, [[1.5, -1, Pi/2, 0, 0, 3]]);          # also Intersect, Collision, ListCollision
```

Without the toolbox the source can be read as it is, with the path of the
library: `read "bindings/maple/Clothoids.mpl":` and
`Clothoids:-SetLibrary("build/bindings/c/libclothoids_c.so"):` (`.dylib` on
macOS, `.dll` on Windows). See `bindings/maple/example.mpl`.

The C interface is tested by loading the library with `dlopen` and calling it
through function pointers as `define_external` does (`c_api_dlopen` test).
When command-line Maple is found, `bindings/maple/tests/test_clothoids.mpl`
checks every procedure of the package against Maple's own quadrature and
Fresnel integrals and against the geometry of the results, that every command
has a help page and that the examples of the pages run, on the toolbox of the
build (`maple_toolbox` test) and on the source (`maple_source`); tested with
Maple 2025.2.

## Performance

Time per operation in microseconds, same inputs, both libraries built in
Release with Apple clang 21 on an Apple M2 Max (the original with LTO).
Produced by `tools/reference_generator/compare_performance`.

| Operation | original | this | speedup |
|-----------|---------:|-----:|--------:|
| `fresnel_cs` | 0.025 | 0.017 | 1.5x |
| generalized Fresnel, 3 moments, `|a| < 0.01` | 2.54 | 0.281 | 9.1x |
| generalized Fresnel, 3 moments, `|a| < 10` | 0.076 | 0.059 | 1.3x |
| `ClothoidCurve::eval` | 0.108 | 0.051 | 2.1x |
| `build_G1` | 0.434 | 0.348 | 1.2x |
| `build_G1_D` | 0.707 | 0.358 | 2.0x |
| G2 three-arc Hermite | 3.43 | 2.13 | 1.6x |
| G2 spline P1, 27 points | 153 | 67.0 | 2.3x |
| G2 spline P1, 200 points | 10322 | 1541 | 6.7x |
| G2 cyclic spline, 27 points | 145 | 76.4 | 1.9x |
| G2 cyclic spline, 200 points | 6797 | 1013 | 6.7x |
| optimal spline P6, 12 points | 437 | 263 | 1.7x |
| optimal spline P7, 12 points | 575 | 295 | 1.9x |
| `ClothoidList::eval`, 199 segments | 1.09 | 0.174 | 6.3x |
| `ClothoidCurve` closest point (6 curves, 1600 points each) | 7.55 | 0.699 | 10.8x |
| same, offset 0.3 | 9.54 | 1.04 | 9.1x |
| `ClothoidCurve` closest point, spiral of 256 turns (1600 points) | 6.89 | 1.73 | 4.0x |
| same, offset -0.3 | 24.1 | 1.81 | 13.3x |
| `ClothoidList` closest point, 199 segments (2500 points) | 48.8 | 3.75 | 13.0x |
| same, in a range of 5 segments | 9.31 | 1.33 | 7.0x |
| `ClothoidList` closest point, 9999 segments (2500 points) | 12.5 | 3.88 | 3.2x |
| same, in a range of 5 segments | 7.27 | 1.41 | 5.2x |
| `ClothoidCurve` intersect, 200 pairs, first query | 23.3 | 4.13 | 5.6x |
| same, again on the same curves | 1.85 | 4.13 | 0.45x |
| same, offsets 0.2 and -0.2, again | 8.03 | 4.62 | 1.7x |
| `ClothoidList` intersect, 199 x 199 segments | 142 | 28.9 | 4.9x |
| same, offsets 0.1 and -0.1 | 549 | 116 | 4.7x |
| `ClothoidList` intersect, spiral of 199 segments and a rotated copy | 13360 | 3763 | 3.6x |

The optimal targets compare PIPAL, which prints its iterations (redirected to
`/dev/null` during the measure), with the reduced BFGS of this library. The
closest points of the original lists, and of the original spiral with an
offset, are measured after the first query, which builds and caches its AABB
tree. The same holds for its intersections: on the same curves again, its
cached triangles of the arcs make the original faster than this library,
which keeps nothing; on new curves it builds them (the first query). The
rotated spiral is nearly parallel to the original one along its whole
length, 0.12 apart.

Where the time went: sparse LU with symbolic analysis at every Newton
iteration of the spline solvers (here an O(n) tridiagonal LU), a mutex and a
`std::map` lookup on every list evaluation (here a binary search), a fixed
47-moment series with Lommel functions iterated to 1e-50 for small `|a|`
(here adaptive), allocations in every curve copy (here a 48 byte value type).

### Fixed or dynamic list, static or shared library

`benchmarks/benchmark_lists.cpp` (`-DCLOTHOIDS_BUILD_BENCHMARKS=ON`), compiled
once and linked with each library; nanoseconds per operation. `ClothoidList`
always keeps the spatial index of the closest point queries up to date, a
`FixedClothoidList` only when it is given storage for it: the last column is
one without.

| Operation | `ClothoidList` | `FixedClothoidList` | `FixedClothoidList`, no index |
|-----------|---------------:|--------------------:|------------------------------:|
| `build_G2`, 8 points, new list and workspace allocated at each call | 22195 | 22603 | 20569 |
| `build_G2`, 27 points, same | 69951 | 70059 | 65584 |
| `build_G2`, 200 points, same | 1562258 | 1564284 | 1492474 |
| `eval` at random abscissae, 199 segments | 277.2 | 274.4 | 276.2 |
| `theta` at sorted abscissae, 199 segments | 9.7 | 9.7 | 9.7 |
| `push_back` of 256 segments into an empty list, per segment | 84.1 | 86.9 | 3.4 |

The storage makes no difference: a spline solve costs tens of microseconds or
more, its two or three allocations (the workspace and the segments, about 28
doubles per point) well under one, the reallocations of a growing
`ClothoidList` are cheap (and `reserve` removes them), and the evaluation runs
the same code on the same arrays. The index is what costs when a list is
built: the bounding box of each segment, about 80 ns, which is most of a
`push_back` and 5-10% of a spline; without it the closest point queries scan
the segments. The reason to use `FixedClothoidList` is a bounded, heap-free
memory use, not speed.

Collision checks of a path of 50 segments with 64 moved copies of itself,
nanoseconds per check, without and with a `CollisionHint` kept across the
checks:

| Copies | no hint | hint |
|--------|--------:|-----:|
| far apart | 10.1 | 10.1 |
| parallel, 1 apart: no collision | 11127 | 11140 |
| crossing at 3 to 9 degrees, offsets 0.3 | 13000 | 7199 |
| crossing at 34 to 41 degrees, offsets 0.3 | 1897 | 1526 |

Most of the time goes to the Fresnel integrals of the points on the arcs,
about 90 ns each: a check solves each pair of segments whose boxes overlap,
and the parallel copy has 55 of them. Near the crossing at a small angle the
pieces are halved many times, so even the pair of the hint costs a few
microseconds.

The static and the shared library give the same times (within 3%) on all
the rows above. The calls that do almost nothing are inline (next section), so
they do not go through the dynamic linker indirection of the shared library:
`ClothoidCurve::theta(s) + kappa(s)` takes 0.86 ns with both.

### Inline functions

A function defined in `src/` is a real call, unless link time optimization
inlines it, and for a function that does almost nothing the call costs as much
as the work. Those functions are defined `inline` at the end of their header
(see [API overview](#api-overview)); nanoseconds per call, with each function
defined in `src/`, inline in the header, and inline with ThinLTO:

| Operation | in `src/` | inline | inline, ThinLTO |
|-----------|----------:|-------:|----------------:|
| `theta(s) + kappa(s)` of a `ClothoidCurve` | 1.43 | 0.86 | 0.86 |
| `eval_D(s)` of a `ClothoidCurve` | 4.83 | 2.63 | 2.59 |
| `locate(s, hint)`, then `theta` and `kappa` of the segment, 199 segments | 5.66 | 1.63 | 1.72 |
| `theta(s)` of a list of 9 segments, no hint | 3.58 | 3.65 | 2.69 |
| `eval(s)` of a `ClothoidCurve` | 51.0 | 50.8 | 48.7 |
| `ClothoidCurve` closest point, offset 0.3 (6 curves, 1600 points each) | 1097 | 1040 | 1032 |
| `ClothoidCurve` closest point, spiral of 256 turns, offset -0.3 | 2005 | 1820 | 1758 |

The library gains too: the projection on an offset curve calls the accessors
of the curve in its inner loop. The functions that search a list or evaluate a
Fresnel integral stay in `src/`, where the call is a small part of their cost;
link time optimization inlines them too, for a few percent more. To get it
configure with `-DCLOTHOIDS_ENABLE_IPO=ON` and build the program with link time
optimization too (`CMAKE_INTERPROCEDURAL_OPTIMIZATION=ON`, same compiler): the
static library then contains compiler intermediate code instead of machine
code, which is why it is off by default.

## Validation

`tests/data/reference_data.hpp` holds the results of the original library on
Fresnel integrals, curve evaluations, 147 G1 problems, 1088 G2 Hermite problems,
40 splines, 22 list constructions, 180 circle arcs and biarcs, 8 lists of biarcs, 120 Dubins paths, 60 Dubins paths through three points (with each of the six methods), 9
polylines approximating lists, 10 pairs of intersecting polylines, 275 closest points of curves and 734 of
lists (offset 0: with an offset the original is wrong, see [Fixed](#fixed), rows 19-21);
`tools/reference_generator` regenerates
it from a build of the original. Besides the comparison, the tests check the
results independently: quadrature for the Fresnel integrals and the curve
integrals, finite differences for every derivative, G2 continuity of every
solution, stationarity of the optimal splines.

## Migration from the original library

`clothoids/compat.hpp` (the library `clothoids::compat`, built by default,
`-DCLOTHOIDS_BUILD_COMPAT=OFF` to skip it) has the interface of the original
library in the namespace `clothoids::compat`, on top of this one, so that old
code builds first and is ported one call at a time:

```cpp
#include <clothoids/compat.hpp>   // instead of "Clothoids.hh"
namespace G2lib = clothoids::compat;

G2lib::ClothoidCurve C{ "C" };
C.build_G1(0, 0, 0.3, 4, 1, -0.2);   // warning: 'ClothoidCurve' is deprecated: use clothoids::ClothoidCurve
```

Every class and function is deprecated and names its replacement, so each use
is a compiler warning until it is replaced. It covers the Fresnel integrals,
`BaseCurve`, `ClothoidCurve` and `ClothoidList` (pointers to `BaseCurve` work,
with the global `intersect` and `collision`), `G2solve2arc`, `G2solve3arc`,
`G2solveCLC`, `ClothoidSplineG2`, `G2derivative`, `xy_to_guess_angle` and the
settings `lib_use_ISO`/`lib_use_SAE`; the return codes, out parameters and
exceptions are those of the original (`ClothoidList::load` reads files as the
original does). The results are those of this library, also where the original
is wrong (see [Fixed](#fixed)). The original test program
`src_tests/testG2.cc` builds against it unchanged (with a two-line
`Clothoids.hh` that includes `compat.hpp` and defines the alias) and passes.
Not provided: the line, circle, biarc, polyline and Dubins classes, triangles
and AABB trees, `GenericContainer` setup, autodiff, and the original's own
deprecated names.

The table below maps the original interface to the new one.

| Original (`G2lib`) | Here (`clothoids`) |
|--------------------|--------------------|
| `FresnelCS(x, C, S)` | `fresnel_cs(x)` → `FresnelCS{C, S}` |
| `FresnelCS(nk, x, C[], S[])` | `fresnel_moments<N>(x)` |
| `GeneralizedFresnelCS(nk, a, b, c, C[], S[])` | `generalized_fresnel_moments<N>(a, b, c)` |
| `ClothoidCurve c{"name"}; c.build(x0, y0, th0, k, dk, L)` | `ClothoidCurve c({ x0, y0, theta0, kappa0 }, dkappa, length)` (a `CurveState`) |
| `c.eval(s, x, y)`, `c.eval_D(s, x, y)`, ... | `c.eval(s)`, `c.eval_D(s)`, ... → `Vec2` |
| `c.evaluate(s, theta, kappa, x, y)` | `c.state(s)` → `CurveState{x, y, theta, kappa}` |
| `c.tg(s, tx, ty)`, `c.nor_ISO(s, nx, ny)` | `c.tangent(s)`, `c.normal(s)` |
| `c.tg_D`, `c.tg_DD`, ... | `c.eval_DD`, `c.eval_DDD` (the originals had wrong signs) |
| `c.theta_min_max(thMin, thMax)` | `c.theta_range()` → `Interval` (absolute angles) |
| `c.curvature_min_max`, `c.curvature_total_variation` | `c.kappa_range`, `c.kappa_total_variation` |
| `c.build_G1(x0, y0, th0, x1, y1, th1)` → iterations | `build_G1({ x0, y0, th0 }, { x1, y1, th1 })` (two `Pose`) → `G1Result{status, iterations, curve}` |
| `c.build_G1_D(..., G2derivative &G)`, `G.L__L`, `G.k__R`, ... | `build_G1_D(...).derivatives.length.d_theta0`, `.kappa0.d_theta1`, ... |
| `c.build_G1_DD(..., G2derivative &G)`, `G.L__LL`, `G.k__LR`, ... | `build_G1_DD(...).second_derivatives.length.d_theta0_theta0`, `.kappa0.d_theta0_theta1`, ... |
| `G2solve3arc s; int it = s.build(x0, ..., k1, Dmax, dmax); s.S0()` | `build_G2_3clothoids(p0, p1, G2ThreeClothoidOptions{...}).segments[0]` (`Dmax`, `dmax` are `max_angle_variation`, `max_angle_divergence`) |
| `G2solve2arc`, `G2solveCLC` | `build_G2_2clothoids`, `build_G2_CLC` |
| `ClothoidSplineG2::build_P1(n, x, y, theta, th0, th1)` | `spline_angles_G2(x, y, theta_init, theta_end, theta, workspace)` |
| `ClothoidSplineG2::build_P2(n, x, y, theta)` | `spline_angles_G2_cyclic(x, y, theta, workspace)` |
| `ClothoidSplineG2::build_PN(n, x, y, theta, TargetType::P7)` | `spline_angles_G2_optimal(x, y, SplineTarget::min_kappa2, theta, workspace)` |
| `ClothoidSplineG2::m_dump_min` | `SplineOptions::min_damping` |
| `xy_to_guess_angle(n, x, y, theta, theta_min, theta_max, omega, len)` | `guess_spline_angles(x, y, theta)` |
| `ClothoidList::build_G1(n, x, y [, theta])`, `build_G2(n, x, y, ...)`, `build_G2_cyclic(n, x, y)` | same names, spans instead of `(n, pointer)` pairs, `Status` result |
| `ClothoidList::push_back(x0, y0, theta0, kappa0, dkappa, L)` | `push_back(ClothoidCurve(...))` |
| `L.save(stream)`, `L.load(stream, epsi, has_header)` (throws on errors) | `save(stream, L)`, `load(stream, L, LoadOptions{tolerance})` → `LoadResult{status, line}` (the header is detected) |
| `L.export_table(stream)` | `export_table(stream, L)`, read back by `import_table(stream, L)` |
| `ClothoidList::get(i)`, `find_at_s(s)` | `segment(i)`, `find_segment(s)`, `locate(s [, hint])` |
| `ClothoidList::eval(s, x, y)` | `eval(s)` → `Vec2` |
| `c.closest_point_ISO(qx, qy, [offs,] x, y, s, t, dst)` → ±1 | `c.closest_point(qx, qy [, offset])` → `ClosestPoint{status, point, s, t, distance, segment, orthogonal}` (`t` from the offset curve) |
| `c.closest_point_SAE(...)`, `c.distance(qx, qy)`, `c.distance_ISO(qx, qy, offs)` | `c.closest_point_SAE(...)`, `.distance` of the result |
| `c.findST_ISO(x, y, s, t)`, `ClothoidList::findST1(...)` | `.s` and `.t` of `closest_point` |
| `ClothoidList::closest_point_ISO(...)` → `icurve` or `-(icurve + 1)`, `closest_segment(qx, qy)` | `.segment` and `.orthogonal` of the result |
| `closest_point_in_range_ISO(qx, qy, ib, ie, x, y, s, t, dst, icurve)`, `closest_point_in_s_range_ISO(...)` | `closest_point_in_range(qx, qy, first, last [, offset])`, `closest_point_in_s_range(qx, qy, s_begin, s_end [, offset])` |
| `G2lib::lib_use_ISO()`, `lib_use_SAE()` (global) | the plain function (ISO, positive on the left) or the `_SAE` one; every `f_ISO` of the original is `f` |
| `c.bbox(xmin, ymin, xmax, ymax)` | `c.bounding_box()` → `BoundingBox` |
| `c.intersect_ISO(offs, C, offs_C, ilist)` → `vector<pair<s1, s2>>` | `c.intersect(C, out, offset, offset_C)` → `IntersectionResult{status, count}`, `out[i].s1`, `.s2`, ...; for a `ClothoidList` also `L.intersect(C, offset, offset_C)` → `std::vector<Intersection>` |
| `c.collision_ISO(offs, C, offs_C)`, `L.collision(CL)` | `c.collision(C, offset, offset_C)`, `L.collision(CL)` |
| `G2lib::noAABBtree()`, `yesAABBtree()` (global) | nothing: the lists always use their spatial index |
| `LineSegment::build_2P(x0, y0, x1, y1)` | `build_segment({ x0, y0 }, { x1, y1 })` → `ArcResult{status, curve}` |
| `CircleArc::build_G1(x0, y0, theta0, x1, y1)`, `build_3P(...)` | `build_arc_G1(pose0, p1)`, `build_arc_3P(p0, p1, p2)` → `ArcResult` |
| `Biarc::build(x0, y0, theta0, x1, y1, theta1)`, `build_3P(...)`, `C0()`, `C1()` | `build_biarc(pose0, pose1)`, `build_biarc_3P(p0, p1, p2)` → `BiarcResult{status, segments}` |
| `BiarcList::build_G1(n, x, y [, theta])`, `push_back_G1(...)` | `ClothoidList::build_biarc_G1(x, y [, theta])`, `push_back_biarc(...)` |
| `PolyLine::build(n, x, y)`, `push_back(x, y)`, `polygon(x, y)` | `ClothoidList::build_polyline(x, y)`, `push_back_segment({ x, y })`, the starts of `segments()` |
| `PolyLine::build(C, tol)`, `build(CL, tol)` (also arcs and biarcs) | `build_polyline(C, tol)`, `build_polyline(CL, tol)` |
| OMPL `ReedsSheppStateSpace::reedsShepp(s1, s2)`, `distance(s1, s2)` | `build_reeds_shepp(start, goal, k_max)`, `reeds_shepp_length(start, goal, k_max)` (two `Pose`; the original library has no Reeds-Shepp paths) |
| `Dubins::build(x0, y0, theta0, x1, y1, theta1, k_max)`, `solution_type()`, `length_grad(g)`, `get_solution(CL)` | `build_dubins({ x0, y0, theta0 }, { x1, y1, theta1 }, k_max)` → `DubinsResult{status, type, segments, derivatives}`, `CL.push_back(p)` |
| `Dubins3p::build(..., k_max, method)`, `set_tolerance`, `set_sample_angle`, `set_max_evaluation`, `num_evaluation()` | `build_dubins_3p(start, middle, goal, k_max, Dubins3pOptions{method, tolerance, sample_angle, sample_points, max_evaluations})` → `Dubins3pResult{status, paths, evaluations}` |
| iterations `< 0` on failure | `Status` |

Not reimplemented (outside the G2 scope): line segments, circle arcs and
biarcs as separate classes (they are built as clothoids with `dkappa = 0`,
see above) and polylines (lists of segments), triangle covers (`bbTriangle`, `bb_triangles`),
`closest_point_by_sample`, `export_ruby` (its output is not Ruby), the
Asymptote library, target P3 (`build_forward`, documented as unstable),
`smooth_quasi_G2`,
`build_G2_with_target` (a no-op, see [Dropped](#dropped)).

## Fixed

The defects of the original library
([ebertolazzi/Clothoids](https://github.com/ebertolazzi/Clothoids), branch
`Clothoids3.0`, commit `dd220fa`) found while reimplementing it, and how this
library handles them; the file names refer to the original repository. Every
bug but row 22 was reproduced by running the original library (see
`tools/reference_generator`); row 22 was found reading the MEX source (the
MATLAB toolbox of the original was not built). What is still open here, and
the differences from the original that are not bugs, are in
[docs/TOFIX.md](docs/TOFIX.md).

### Bugs

| # | Where (original) | Problem | Here |
|---|------------------|---------|------|
| 1 | `Fresnel.cc`, `ClothoidData::tg_D`, `tg_DD` | The vector forms return the negated derivative of the tangent: `tg_D` gives `(sin θ κ, -cos θ κ)` instead of `(-sin θ κ, cos θ κ)` (`nor_ISO_D`, `nor_SAE_D`, ... inherit the error). | Derivatives of the tangent are `eval_DD`, `eval_DDD`, checked against finite differences. |
| 2 | `Fresnel.cc`, `tg_DDD`, `tg_x_DDD`, `tg_y_DDD` | Wrong formula, not even dimensionally consistent: `κ (cos θ κ' (2κ - 1) - sin θ κ²)` instead of `sin θ κ³ - 3 cos θ κ κ'`. | Same as above. |
| 3 | `Clothoid.cc`, `integral_jerk2` | Uses `(1 + 2L²) κ₀² κ'²` in place of `κ'² + 2 L² κ₀² κ'²`: for κ₀ = 0.5, κ' = 0.3, L = 2 it returns 1.0978 instead of 1.2328. | Fixed, checked against quadrature of `κ'² + κ⁴`. |
| 4 | `Clothoid.cc`, `integral_snap2` | The three terms of `9 κ² κ'²` miss a factor κ' each. | Fixed, checked against quadrature of `κ⁶ + 9 κ² κ'²`. |
| 5 | `Clothoid.cc`, `theta_min_max` | Returns the range of `θ(s) - θ₀`, not of `θ(s)` (e.g. `[0, 1.6]` for a curve going from 0.4 to 2.0). `G2solve3arc::theta_min_max` then merges three ranges measured from three different origins. | `theta_range()` returns absolute angles. |
| 6 | `ClothoidList_G2solve3arc.hxx`, `G2solve3arc::reverse` | `tmp = S0; S1 = S0; S0 = tmp;` does not swap: after the call both ends are the old `S0`. | The solution is a plain `std::array` of segments; `ClothoidList::reverse` covers the use case. |
| 7 | `Fresnel.cc`, `evalXYazero` | The switch between the stable recurrence and the Lommel series uses `floor(2 b)` instead of `floor(2 |b|)`: for `|a| < 0.01` and `b < 0` the moments lose up to 7 digits (absolute error 1.2e-9 at `a = 0`, `b = -25`). Long, nearly circular arcs with negative curvature are affected. | Fixed; the tests check that no moment is less accurate than in the original. |
| 8 | `ClothoidListG2.cc`, `ClothoidSplineG2::build_PN` | Reports success for infeasible PIPAL results. Target P9 on the points `(0,0) (1,1) (2,0.5) (3,2) (4,1)` returns angles with a curvature jump of 0.83: the solver stopped with an angle exactly at the discontinuity of the G1 problem (π from the chord). | The status of the optimizer is returned; every result is G2 (checked by the tests). |
| 9 | `ClothoidList.cc`, `build_G2`, `build_G2_cyclic` | The return value of `ClothoidSplineG2::build_P1` / `build_P2` is ignored: the functions return `true` with whatever angles the failed Newton method left. | `Status` propagated. |
| 10 | `ClothoidList.cc`, `build_G2` with curvatures | With 2 points it appends a second three-arc solution between coincident points: 6 segments, the last three with length `~1e-16` and `dκ ~ 3e32`, and returns `true`. | 2 points give one three-arc solution (3 segments). |
| 11 | `ClothoidList.cc`, `build_G2_cyclic` | Does not check that the polygon is closed but marks the list as closed: the open polygon `(0,0) (1,1) (2,0.5) (3,2) (4,1)` gives a "closed" curve with a gap of 4.12. | `Status::invalid_input` unless the last point equals the first one. |
| 12 | `ClothoidList.cc`, `reverse` | Each reversed segment has its angle normalized to `[-π, π]`, so `θ(s)` of the list jumps by 2π (3.2328 → -3.0504 for the G2 spline through the five points above with end angles 0.3 and -0.2). | Angles made continuous after the reversal. |
| 13 | `Clothoid.cc`, `ClothoidCurve::build_G1` | Declared to return `int` (the iterations, as `ClothoidData::build_G1`) but stores the count in a `bool`: returns 1 instead of e.g. 3. | `G1Result{status, iterations, curve}`. |
| 14 | `Fresnel.cc`, `build_G1` | The Newton loop `do {...} while (++niter <= 10 && ...)` runs up to 11 iterations. | `max_iterations` is the exact cap (G1 never needs more than 4 on a 401x401 grid of angles). |
| 15 | `ClothoidList_ClothoidSplineG2.hxx` | `numConstraints()` returns `npts` for P1/P2 while `constraints()` always returns `npts - 2` values. | No NLP interface (see [Dropped](#dropped)). |
| 16 | `Fresnel.hxx` | `FresnelCS(nk, x, C, S)` is documented as "Fresnel integrals and their derivatives" but computes the moments `∫ t^k cos(π t²/2)`. | `fresnel_moments<N>`, documented as moments. |
| 17 | `Fresnel.hxx` | `eval_DAE_DD`: typo for `eval_SAE_DD`. | `eval_SAE_DD`; the SAE functions are the ISO ones with the offset negated. |
| 18 | `Fresnel.cc`, `build_forward` | The bounds `thmin`, `thmax` use the absolute `theta0` instead of the angle relative to the chord `th0`. | Dropped with target P3 (see [Dropped](#dropped)). |
| 19 | `Clothoid.cc`, `ClothoidCurve::closest_point_ISO` with an offset (and `ClothoidList`) | Returns `t = (q - P)·N - offs`, where `P` is already the point of the offset curve: neither the distance from the offset curve nor the coordinate from the arc. For the curve `(0, 0, 0, 0.1, 0.02, 10)`, `q = (4, 3)` and offset 0.5 it gives `t = 0.409`, while the distance from the offset curve is 0.909 and the coordinate from the arc 1.409. | `t` is the signed distance from the offset curve: `q = eval(s, offset + t)`. |
| 20 | `Clothoid.cc`, `closest_point_internal`; `BaseCurve::evaluate_ISO` | The curvature of the ISO offset curve is computed as `κ / (1 + offs κ)` instead of `κ / (1 - offs κ)` (a positive offset is on the left, towards the center of a left turn). The osculating circle iteration still has the right fixed point but converges linearly, and stops after 10 iterations: in the case above `s` is wrong by 6e-8 and the projection, orthogonal, is reported as not orthogonal (-1). | Scale `1 - offset κ`; the iteration stops when `s` does not move. |
| 21 | `ClothoidList.cc`, `closest_point_in_s_range_ISO` | The segments between the first and the last are searched with `closest_point_in_range_ISO(..., i_begin + 1, i_end, ...)`, which includes the last segment untrimmed: on five straight segments of length 2, the range [1, 5] and `q = (5.8, 1)` give `s = 5.8`. When both ends of the range are on one segment the output `icurve` is not written. The range is wrapped by the length also on open lists. | The end segments are trimmed once, `segment` is always set, open lists clip the range to [0, L]. |
| 22 | `mex_ClothoidListMexWrapper.cc`, `closest_point_in_s_range` | `s_begin` and `s_end` are stored in `int64_t` variables: the abscissae are truncated to integers. | Real abscissae. |
| 23 | `BaseCurve.hxx`, `ClothoidList.hxx`, closest points | Three return conventions: `1`/`-1` for a curve, `icurve`/`-(icurve + 1)` for a list, `1`/`-1` plus an output `icurve` for the ranges; the documented value `0` ("more than one projection") is never returned. | One `ClosestPoint` struct with `segment` and `orthogonal`. |
| 24 | `ClothoidList.cc`, `intersect_ISO` (with the AABB tree, the default) | Misses crossings that it finds without the tree: on the lists `intersect_list_a2`, `intersect_list_b2` of the reference data, with offsets 0.153 and 0, the transversal crossing at s1 = 3.3387, s2 = 2.3546 (segments 1 and 1, angle 13 degrees) is not reported; `noAABBtree()` reports it. | One spatial index of the segments, valid for every offset; every crossing is found (checked against brute force). |
| 25 | `Clothoid.cc`, `ClothoidList.cc`, `intersect_ISO` (without the AABB tree) | Each crossing is reported once per pair of covering triangles that contains it: the crossing of row 24 comes 3 times from the lists and 4 times from the two segments alone. | Each crossing once; a crossing at a joint of a list once. |
| 26 | `Clothoid.cc`, `aabb_intersect_ISO` | One Newton iteration per pair of triangles, from their midpoints: two crossings in the same pair of triangles give one point, and curves that touch or share a stretch give whatever the iteration reaches. The arc of radius 100 around (0, -99.9) from polar angle pi/2 + 0.05 to pi/2 - 0.05 crosses the line y = 0 at s = 0.5275 and s = 9.4725; the original reports only the first one, with or without the AABB tree. | Pairs of pieces that can be parallel are halved until they cross at most once; tangent points and shared stretches are reported as such (`Intersection::overlap`). |
| 27 | `ClothoidList.cc`, `build_raw` | The derivative of the curvature of each segment is the jump `kappa[i+1] - kappa[i]`, not divided by the length: rebuilt from the states at its breakpoints (`get_XY`, `get_STK`), the G2 spline through `(0,0) (1,1) (2,0.5) (3,2) (4,1)` with end angles 0.3 and -0.2 ends at (4.159, 1.774) instead of (4, 1). | `build_from_nodes` divides by the length and gives the list back. |
| 28 | `Clothoid.cc`, `optimized_sample_internal_ISO` | The step is scaled by `1 / (1 + kappa offs)`, the sign of row 20: on the arc of curvature 0.5 offset by 1 towards its center (an offset curve half as long) the first step is 0.333 instead of 1, by -1 it is 1 instead of 0.333. The step is also capped by `max_angle / kappa` at its start only. | `sample` bounds the turn and the length of the offset curve exactly on each step, between the inflection point and the cusp. |
| 29 | `Clothoid.cc`, `ClothoidCurve::length_ISO` | When `1 - offs kappa(s)` does not change sign it returns `L (1 - offs kappa(L/2))` without the absolute value: negative when the whole offset curve is past its cusp. The circle arc of radius 1 and length 3 offset by 2 has length -3 (7 of the 60 golden rows). | The absolute value; the golden test compares with it. |
| 30 | `Circle.cc`, `CircleArc::build_G1` | The angle `atan2(dy, dx) - theta0` from the tangent to the chord is not reduced to [-π, π]: from the origin with tangent 3 to the point at angle -3 on the unit circle it builds an arc of length -21.47 (it ends at the point, run backwards around the circle) instead of 1.0135. | `build_arc_G1` reduces the angle. |
| 31 | `Circle.cc`, `CircleArc::build_3P` | Three aligned points out of order, `(0,0) (3,3) (1,1)`, give an arc of length 7.8e15 that ends at (1.78, 1.78), with no error. | `build_arc_3P` returns `Status::invalid_input`. |
| 32 | `Biarc.cc`, `Biarc::build` | Only arcs shorter than 100 machine epsilons times the chord are rejected: with both tangents pointing back along the chord (`theta0 = theta1 = omega + π`) it returns true with two arcs of length 1.3e16. | `build_biarc` also rejects arcs longer than the chord divided by 100 machine epsilons. |
| 33 | `Biarc.cc`, `Biarc::build_3P`; `build_guess_theta` (the angles of `ClothoidList::build_G1(n, x, y)`) | 10 Halley steps from the even split of the turn, without a safeguard: they can wander off and fail on points where the biarc exists, e.g. `(0.149, -0.989) (0.774, 1.403) (3.690, -1.662)`, whose root is 1.169 (1 of the 40 golden rows). | The same 10 steps, then, if they fail, Halley steps safeguarded by bisection on the splits where both arcs turn the same way, where the equation changes sign. |
| 34 | `Dubins3p_pattern.cc`, `build_pattern_search` with `ALGO_BRACKET` | The root of the derivative of the length replaces the bracket of a local minimum even when it is longer than the samples: the length of the shortest Dubins path jumps with the middle angle, and next to a jump the root is a worse stationary point. For `(-1.788, -0.269, -3.701) (-1.613, 0.864) (1.174, -0.977, -1.600)`, `k_max = 0.546`, it returns 17.2885 where the samples reach 16.8090 and the minimum, at a jump, is 16.7915. | A root longer than the middle of the bracket is rejected, and that bracket is reduced without roots. The 60 golden problems give the same paths and evaluations. |
| 35 | `Dubins3p.cc`, `build` | The pattern search stops at the tolerance `m_tolerance`, one degree (its own default argument is 1e-8): a minimum at a jump or a corner of the length is located only to one degree. On 29 of 2000 random problems the method with trichotomy and roots returns a path longer than sampling every degree. | `Dubins3pOptions::tolerance` is 1e-8 by default: never longer than the samples, a local minimum to rounding, 33% more evaluations. The golden test passes one degree. |
| 36 | `Dubins3p.cc`, `solution_type_string` | Returns the kind of the first path twice: `LSRLSR` where `solution_type_string_short` gives `LSRRSR`. | No strings: the kinds are `paths[0].type`, `paths[1].type`. |
| 37 | `PolyLine.cc`, `PolyLine::trim(s_begin, s_end)` | The first and the last segment are trimmed with the abscissae of the polyline instead of their own (`trim(s_begin - s0[i], s0[i + 1])` and `trim(s0[i], s_end - s0[i])`): the polyline `(0,0) (1,0) (2,0) (3,0)` trimmed to [1.5, 2.5] is left with segments of length 1.5 and -1.5, total length 3 instead of 1, and evaluating it can abort ("pure virtual function called"). | A polyline is a list: `trim` of the lists. |

### Build system and packaging

- The documented configuration fails out of the box: with
  `CLOTHOIDS_ALLOW_NETWORK_FETCH=ON` the nested GenericContainer project still
  refuses to fetch fkYAML unless `GENERIC_CONTAINER_ALLOW_NETWORK_FETCH=ON` is
  also given.
- A build writes into the source tree: executables in `bin/`, libraries and
  headers in `lib/` and `lib3rd/`, also with `CLOTHOIDS_INSTALL=OFF`.
- The headers copied to `lib3rd/include` are incomplete (`Utils/3rd/Eigen/ThreadPool`
  is missing), so a program cannot be compiled against them.
- `toolbox/src` is a committed copy of `src`, `include` and of the third-party
  sources; `src_py/dependencies` vendors the pybind11 headers; `src_asy` is a
  separate Asymptote implementation.
- `Clothoids.hh` pulls in Utils, GenericContainer, Pipal, Eigen, threads and
  autodiff for every user, disables `-Wsign-compare` globally with a pragma and
  defines macros such as `CLOTHOIDS_USE_THREADS` and `AUTODIFF_SUPPORT`.

### Dropped

Stubs, dead code and functions that do not do what they promise.

| Where (original) | What |
|------------------|------|
| `ClothoidList_LBFGS.cc`, `build_G2_with_target` | The active branch (`#if 1`) ignores `target`, `w_min`, `w_max` and `theta`, sets all the offsets to zero and calls `build_G2`: a wrapper that does nothing of what it promises. The alternative branch is disabled. |
| `ClothoidListG2.cc`, `objective`, `gradient`, `lagrangian_hessian` | Call `Utils::Error("target not supported")` for P1, P2, P3. P1 and P2 are separate solvers here; there is no NLP interface (the optimal targets are solved internally, see [Spline targets](#spline-targets)). |
| `ClothoidList_ClothoidSplineG2.hxx`, `build(xvec, yvec, npts)`, `allocate` | Marked "vecchio da rimuovere" (old, to be removed). |
| `ClothoidSplineG2.m`, target P3 / `build_forward` | Documented as "not recommended (it's unstable), used only for debugging". |
| `ClothoidList.cc`, `smooth_quasi_G2` | Heuristic smoothing of a G1 spline, outside the G2 scope. |
| `ClothoidList.cc`, `export_ruby` | Writes `data = {`, the six parameters of each segment separated by tabs and `}`: not a Ruby expression. `export_table` writes the same numbers. |
| `ClothoidG2.cc`, `G2solve3arc::build` | `catch (...) { return -1; }` around the whole function and `std::cerr` output in `solve`: replaced by `Status`. |
| `Fresnel.cc`, asymptotic expansion of `FresnelCS` | `Utils::Check(oldterm >= absterm)` cannot fail for `x >= 6`: replaced by a bounded loop. |
| `Dubins3p.cc`, `Dubins3pBuildType::POLYNOMIAL_SYSTEM` | Listed among the methods, but `build` returns false for it (`build_poly_system` is declared and never defined). `Dubins3pMethod` has no such value. |

### Performance problems removed

- `ClothoidList::find_at_s` locks a mutex and looks up a per-thread
  `std::map` on every evaluation; `ClothoidList::get` calls `vector::at` inside
  `try`/`catch`. Here the segment is found by a stateless binary search
  (thread safe), optionally starting from a hint (O(1) when sampling in
  order).
- `ClothoidCurve` carries a name string, a mutex, an AABB tree and a vector of
  triangles, so every copy allocates. Here it is a trivially copyable value of
  six doubles.
- The spline Newton methods assemble an Eigen sparse matrix and run a sparse LU
  (with symbolic analysis) at every iteration; the Jacobian is tridiagonal
  (cyclic for P2), solved here in O(n) without allocation.
- The series of the generalized Fresnel integrals for small `|a|` always uses
  10 terms (47 moments of the `a = 0` case, each with a Lommel series iterated
  to a relative tolerance of 1e-50). Here the number of terms follows `|a|`
  and the Lommel series stops at the double precision.
- `fresnel_moments` and `fresnel_cs` computed the same `sin`/`cos` twice, and
  the Newton loops recomputed `cos`/`sin` of angles that do not change.
- The closest point of a list builds an AABB tree of triangles covering the
  curve on the first query, for one offset: a query with another offset
  rebuilds it, a copy or a change of the list drops it, and the tree lives in a
  `mutable` member guarded by a mutex. Every query allocates a `std::set` of
  candidates. Here the index holds the boxes of the segments, valid for every
  offset, is kept current by the functions that change the list, and the query
  allocates nothing.
- The closest point of a curve with an offset also builds and caches an AABB
  tree of the offset curve on the first query for each offset (2.3 ms for a
  spiral of 256 turns). Here the query halves the arc and skips the halves
  bounded away by nested osculating circles: about 2 µs at any number of turns,
  with nothing cached.

## Layout

```
include/clothoids/   public headers (documented classes, inline definitions at the end)
src/                 implementation (linear_algebra.hpp and projection.hpp are private)
tests/               Catch2 tests and reference data
tests/package/       program using the installed or fetched library (CI)
examples/            example programs
benchmarks/          fixed against dynamic lists, static against shared library
bindings/python/     pybind11 module and its tests
bindings/matlab/     MEX files, MATLAB classes, example, MEX API emulation for the tests
bindings/c/          C interface (libclothoids_c) and its dlopen test
bindings/maple/      Maple package on the C interface, help pages, example, tests
tools/reference_generator/  tools that need the original library
external/            git submodules: Catch2, pybind11
cmake/               install and package configuration
docs/                TOFIX.md (open points), Doxygen configuration (CMakeLists.txt)
.github/workflows/   CI, documentation on GitHub Pages
```

The code is formatted with the `.clang-format` at the root.

## References

- E. Bertolazzi, M. Frego, *G1 fitting with clothoids*, Mathematical Methods in
  the Applied Sciences, 2015. https://doi.org/10.1002/mma.3114
- E. Bertolazzi, M. Frego, *Interpolating clothoid splines with curvature
  continuity*, Mathematical Methods in the Applied Sciences, 2018.
  https://doi.org/10.1002/mma.4700
- E. Bertolazzi, M. Frego, *On the G2 Hermite interpolation problem with
  clothoids*, Journal of Computational and Applied Mathematics, 2018.
  https://doi.org/10.1016/j.cam.2018.03.029
- E. Bertolazzi, M. Frego, *A note on robust biarc computation*, Computer-Aided
  Design and Applications, 2019. https://doi.org/10.14733/cadaps.2019.822-835
- E. Bertolazzi, M. Frego, *Point-clothoid distance and projection
  computation*, SIAM Journal on Scientific Computing, 2019.
  https://doi.org/10.1137/18M1200439

## License

BSD 2-Clause, see [LICENSE](LICENSE). The algorithms and their constants come
from the original library by Enrico Bertolazzi and Marco Frego.
