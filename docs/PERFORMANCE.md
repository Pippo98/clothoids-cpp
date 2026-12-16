# Performance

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

## Fixed or dynamic list, static or shared library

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

## Inline functions

A function defined in `src/` is a real call, unless link time optimization
inlines it, and for a function that does almost nothing the call costs as much
as the work. Those functions are defined `inline` at the end of their header
(see [Headers](GUIDE.md#headers)); nanoseconds per call, with each function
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
