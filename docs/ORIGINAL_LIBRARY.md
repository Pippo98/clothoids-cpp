# Relation to the original library

This library is a reimplementation of the G2 part of
[ebertolazzi/Clothoids](https://github.com/ebertolazzi/Clothoids) (branch `Clothoids3.0`, commit `dd220fa`). This page
describes how the results are checked against it, how to port code from it, and the defects found on the way.

- [Validation](#validation)
- [Migration from the original library](#migration-from-the-original-library)
- [Fixed](#fixed)
- [Known limits](#known-limits)
- [Differences that are not bugs](#differences-that-are-not-bugs)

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
see the [guide](GUIDE.md#segments-circle-arcs-and-biarcs)) and polylines (lists of segments), triangle covers (`bbTriangle`, `bb_triangles`),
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
MATLAB toolbox of the original was not built). See also the
[known limits](#known-limits) and the [differences that are not bugs](#differences-that-are-not-bugs).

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
| `ClothoidListG2.cc`, `objective`, `gradient`, `lagrangian_hessian` | Call `Utils::Error("target not supported")` for P1, P2, P3. P1 and P2 are separate solvers here; there is no NLP interface (the optimal targets are solved internally, see [Spline targets](GUIDE.md#spline-targets)). |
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

## Known limits

Behaviors of the original kept here.

| Where (here) | What |
|--------------|------|
| `src/g2_hermite.cpp`, `TwoArc::solve` and `ThreeArc::newton` | The result of `Solve2x2::solve` is ignored (it is `false` when the Jacobian is singular and the right-hand side is not in its range: the pseudo-inverse step is taken anyway). The three-arc Newton step is not damped. Kept to reproduce the solutions of the original. |
| `src/spline_g2.cpp`, `damped_newton` | Once the damping factor reaches `min_damping`, the last trial step is taken even if it reduces neither the residual nor the Newton correction. |
| `src/fresnel.cpp`, `eval_xy_a_large` | Accuracy of the moments just above `|a| = 0.01`: absolute errors up to 1e-12 for `k = 0, 1`, 2e-8 for `k = 2`, 1e-4 for `k = 3` and 0.3 for `k = 4` (measured at `|b| = 40`). Positions use `k = 0` only; `k = 2` enters only Jacobians and the G1 derivatives (the spline gradients are accurate to about 1e-10 near this regime, which is why the optimizer accepts convergence at the noise floor). Moving the threshold of the series to `|a| < 1` for `N > 1` would fix it, at the cost of a slower Newton step. |
| `src/dubins3p.cpp`, `search_ellipse` (`Dubins3p_ellipse.cc`, `build_ellipse` of the original) | The candidates of the ellipse construction miss the shortest path often: on 28 of the 60 golden problems the path is more than 1% longer than that of the pattern search (6.213 against 5.681). Ported as it is and documented as approximate; the default method is the pattern search. |

## Differences that are not bugs

- The optimal targets P4..P9 are solved with a different method (reduced
  space projected BFGS instead of PIPAL on the full KKT system). For a
  non-convex functional the two methods can stop at different local minima:
  the tests require the same angles (to 1e-6) and a functional not larger than
  the original one on every reference problem with a G2 reference solution.
  The reduced method also escapes saddle points: on the symmetric problem
  `(0,0) (2,3) (4,1) (6,4)` with target P9 a plain BFGS stops at a saddle
  (reduced Hessian eigenvalue -0.079), as PIPAL would on the symmetric line.
- The interior angles of the optimal targets are not bounded (the original
  bounds them through PIPAL); the end angles are kept within 0.99π of the first
  and last chord as in the original.
- `build_from_curvature` (`ClothoidList::build(x0, y0, theta0, s, kappa)` in
  the original) returns `Status::invalid_input` when the abscissae do not
  increase; the original accepts decreasing ones (segments of negative length)
  and skips, printing a message, those closer than 10 machine epsilons times
  the total length.
- `trim` of an open list clips the range to the list; the original wraps the
  abscissae of every list by its length (`while (s > L) s -= L`) and, for
  `s_begin > s_end`, returns the part across the end and the start even of an
  open list.
- `build_biarc_G1(x, y)` (`BiarcList::build_G1(n, x, y)`) takes the same
  angle at both ends when the last point coincides with the first one: the
  mean of the last and of the first chord, weighted as at the other points.
  The original takes the direction of the first chord at the start and that
  of the last chord at the end, so the closed curve has a corner there.
- `build_polyline(x, y)` returns `Status::invalid_input` when two
  consecutive points coincide; `PolyLine::build` makes a segment of length 0
  with angle 0 there. Polylines have offset curves (with a gap at each corner);
  `PolyLine::length_ISO` and `bbox_ISO` of the original raise "not available".
- For P1 the returned `theta[0]` and `theta[n-1]` are exactly the assigned
  values (the original may return them shifted by a multiple of 2π).
- In the G2 spline Newton method (`damped_newton`) the iteration that finds the
  residual below the tolerance takes the full Newton step without a line
  search. The original runs the line search there too, and at round-off level
  neither of its acceptance tests can hold: it backtracks down to
  `min_damping` (up to 9 trial evaluations of the whole spline) and takes that
  short step. The full step is taken only when the clothoids at the new angles
  exist. The golden tests pass with their tolerances unchanged.
