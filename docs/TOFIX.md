# Issues of the original library and open points

This file records what was found while reimplementing the G2 part of
[ebertolazzi/Clothoids](https://github.com/ebertolazzi/Clothoids) (branch
`Clothoids3.0`, commit `dd220fa`), and what is still marked `TOFIX` in this
code base. Every bug listed in section 1 but row 22 was reproduced by running
the original library (see `tools/reference_generator`); the file names refer to
the original repository.

## 1. Bugs of the original, fixed here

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
| 15 | `ClothoidList_ClothoidSplineG2.hxx` | `numConstraints()` returns `npts` for P1/P2 while `constraints()` always returns `npts - 2` values. | No NLP interface (see 2.2). |
| 16 | `Fresnel.hxx` | `FresnelCS(nk, x, C, S)` is documented as "Fresnel integrals and their derivatives" but computes the moments `∫ t^k cos(π t²/2)`. | `fresnel_moments<N>`, documented as moments. |
| 17 | `Fresnel.hxx` | `eval_DAE_DD`: typo for `eval_SAE_DD`. | `eval_SAE_DD`; the SAE functions are the ISO ones with the offset negated. |
| 18 | `Fresnel.cc`, `build_forward` | The bounds `thmin`, `thmax` use the absolute `theta0` instead of the angle relative to the chord `th0`. | Dropped with target P3 (see 2.2). |
| 19 | `Clothoid.cc`, `ClothoidCurve::closest_point_ISO` with an offset (and `ClothoidList`) | Returns `t = (q - P)·N - offs`, where `P` is already the point of the offset curve: neither the distance from the offset curve nor the coordinate from the arc. For the curve `(0, 0, 0, 0.1, 0.02, 10)`, `q = (4, 3)` and offset 0.5 it gives `t = 0.409`, while the distance from the offset curve is 0.909 and the coordinate from the arc 1.409. | `t` is the signed distance from the offset curve: `q = eval_ISO(s, offset + t)`. |
| 20 | `Clothoid.cc`, `closest_point_internal`; `BaseCurve::evaluate_ISO` | The curvature of the ISO offset curve is computed as `κ / (1 + offs κ)` instead of `κ / (1 - offs κ)` (a positive offset is on the left, towards the center of a left turn). The osculating circle iteration still has the right fixed point but converges linearly, and stops after 10 iterations: in the case above `s` is wrong by 6e-8 and the projection, orthogonal, is reported as not orthogonal (-1). | Scale `1 - offset κ`; the iteration stops when `s` does not move. |
| 21 | `ClothoidList.cc`, `closest_point_in_s_range_ISO` | The segments between the first and the last are searched with `closest_point_in_range_ISO(..., i_begin + 1, i_end, ...)`, which includes the last segment untrimmed: on five straight segments of length 2, the range [1, 5] and `q = (5.8, 1)` give `s = 5.8`. When both ends of the range are on one segment the output `icurve` is not written. The range is wrapped by the length also on open lists. | The end segments are trimmed once, `segment` is always set, open lists clip the range to [0, L]. |
| 22 | `mex_ClothoidListMexWrapper.cc`, `closest_point_in_s_range` | `s_begin` and `s_end` are stored in `int64_t` variables: the abscissae are truncated to integers. | Real abscissae. |
| 23 | `BaseCurve.hxx`, `ClothoidList.hxx`, closest points | Three return conventions: `1`/`-1` for a curve, `icurve`/`-(icurve + 1)` for a list, `1`/`-1` plus an output `icurve` for the ranges; the documented value `0` ("more than one projection") is never returned. | One `ClosestPoint` struct with `segment` and `orthogonal`. |

Row 22 was found reading the MEX source (the MATLAB toolbox of the original was
not built); the others were reproduced with the original library.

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

## 2. Stubs and skipped checks of the original

### 2.1 Kept, marked `TOFIX` in this code

| Where (here) | What |
|--------------|------|
| `src/g2_hermite.cpp`, `TwoArc::solve` and `ThreeArc::newton` | The result of `Solve2x2::solve` is ignored (it is `false` when the Jacobian is singular and the right-hand side is not in its range: the pseudo-inverse step is taken anyway). The three-arc Newton step is not damped. Kept to reproduce the solutions of the original. |
| `src/spline_g2.cpp`, `damped_newton` | Once the damping factor reaches `min_damping`, the last trial step is taken even if it reduces neither the residual nor the Newton correction. |
| `src/fresnel.cpp`, `eval_xy_a_large` | Accuracy of the moments just above `|a| = 0.01`: absolute errors up to 1e-12 for `k = 0, 1`, 2e-8 for `k = 2`, 1e-4 for `k = 3` and 0.3 for `k = 4` (measured at `|b| = 40`). Positions use `k = 0` only; `k = 2` enters only Jacobians and the G1 derivatives (the spline gradients are accurate to about 1e-10 near this regime, which is why the optimizer accepts convergence at the noise floor). Moving the threshold of the series to `|a| < 1` for `N > 1` would fix it, at the cost of a slower Newton step. |

### 2.2 Dropped

| Where (original) | What |
|------------------|------|
| `ClothoidList_LBFGS.cc`, `build_G2_with_target` | The active branch (`#if 1`) ignores `target`, `w_min`, `w_max` and `theta`, sets all the offsets to zero and calls `build_G2`: a wrapper that does nothing of what it promises. The alternative branch is disabled. |
| `ClothoidListG2.cc`, `objective`, `gradient`, `lagrangian_hessian` | Call `Utils::Error("target not supported")` for P1, P2, P3. P1 and P2 are separate solvers here; there is no NLP interface (the optimal targets are solved internally, see the README). |
| `ClothoidList_ClothoidSplineG2.hxx`, `build(xvec, yvec, npts)`, `allocate` | Marked "vecchio da rimuovere" (old, to be removed). |
| `ClothoidSplineG2.m`, target P3 / `build_forward` | Documented as "not recommended (it's unstable), used only for debugging". |
| `ClothoidList.cc`, `smooth_quasi_G2` | Heuristic smoothing of a G1 spline, outside the G2 scope. |
| `ClothoidG2.cc`, `G2solve3arc::build` | `catch (...) { return -1; }` around the whole function and `std::cerr` output in `solve`: replaced by `Status`. |
| `Fresnel.cc`, asymptotic expansion of `FresnelCS` | `Utils::Check(oldterm >= absterm)` cannot fail for `x >= 6`: replaced by a bounded loop. |

### 2.3 Performance problems removed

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

## 3. Differences that are not bugs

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
- For P1 the returned `theta[0]` and `theta[n-1]` are exactly the assigned
  values (the original may return them shifted by a multiple of 2π).
