# clothoids

A small, fast C++20 library for G2 clothoid curves:

- Fresnel integrals and their generalized moments;
- `ClothoidCurve`, a clothoid arc (segments and circle arcs included);
- G1 Hermite interpolation (`build_G1`, with derivatives);
- G2 Hermite interpolation: three-arc, two-arc and clothoid-segment-clothoid
  solvers;
- G2 clothoid splines through points: assigned end angles (P1), periodic (P2)
  and optimal end angles for six functionals (P4..P9);
- `ClothoidList`, a sequence of clothoids evaluated by arc length, with
  dynamic (`std::vector`) or static (fixed capacity, no heap) storage;
- Python and MATLAB/Octave interfaces built on the same code.

It is a reimplementation of the G2 part of
[ebertolazzi/Clothoids](https://github.com/ebertolazzi/Clothoids) (branch
`Clothoids3.0`), whose algorithms are described in the papers listed at the
end. The results are checked against the original library on more than a
thousand problems; the bugs found on the way are listed in
[docs/TOFIX.md](docs/TOFIX.md).

## Build

Only CMake (>= 3.25) and a C++20 compiler are needed. The third-party code
(Catch2 for the tests, pybind11 for the Python module) are git submodules in
`external/`.

```sh
git clone --recurse-submodules <url> clothoids   # or: git submodule update --init
cmake -S clothoids -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build
```

| Option                     | Default          | Meaning                                         |
|----------------------------|------------------|-------------------------------------------------|
| `CLOTHOIDS_BUILD_TESTS`    | ON at top level  | Catch2 unit tests                               |
| `CLOTHOIDS_BUILD_EXAMPLES` | ON at top level  | programs in `examples/`                         |
| `CLOTHOIDS_BUILD_PYTHON`   | OFF              | Python module (needs the Python headers)        |
| `CLOTHOIDS_BUILD_MATLAB`   | OFF              | MEX file (needs MATLAB, found by `FindMatlab`)  |
| `CLOTHOIDS_INSTALL`        | ON at top level  | install rules and CMake package                 |
| `BUILD_SHARED_LIBS`        | OFF              | standard CMake switch                           |

When the submodules are not checked out, installed Catch2 and pybind11 are
used through `find_package`.

### Using the library from CMake

```cmake
add_subdirectory(clothoids)            # or FetchContent, or:
find_package(clothoids REQUIRED)       # after cmake --install
target_link_libraries(my_target PRIVATE clothoids::clothoids)
```

## Quick start

```cpp
#include <clothoids/clothoids.hpp>

// G2 Hermite interpolation: position, angle and curvature at both ends
const clothoids::CurveState start{ 0, 0, 0.5, 0.2 };   // x, y, theta, kappa
const clothoids::CurveState goal{ 6, 2, -1.0, -0.3 };
const clothoids::G2Solution<3> sol = clothoids::solve_G2_3arc(start, goal);
if (!sol.ok()) { /* sol.status says why */ }

// G2 spline through points
const std::vector<double> x{ 0, 1, 2, 3, 4, 5 };
const std::vector<double> y{ 0, 1, 0, -1, 0, 1 };
clothoids::ClothoidList path;
clothoids::Status st = path.build_G2(x, y, /*theta_init*/ 0.0, /*theta_end*/ 0.8);
st = path.build_G2_optimal(x, y, clothoids::SplineTarget::min_jerk2);

// evaluation by arc length
const clothoids::Vec2 p       = path.eval(1.5);
const clothoids::CurveState q = path.state(1.5);   // x, y, theta, kappa
```

More in [`examples/`](examples).

## API overview

| Header | Content |
|--------|---------|
| `clothoids/config.hpp` | `real_type` (double), constants, `CLOTHOIDS_ASSERT` |
| `clothoids/types.hpp` | `Vec2`, `CurveState`, `Interval`, `Status` |
| `clothoids/fresnel.hpp` | `fresnel_cs`, `fresnel_moments<N>`, `generalized_fresnel_cs`, `generalized_fresnel_moments<N>` |
| `clothoids/clothoid_curve.hpp` | `ClothoidCurve`: evaluation, offset curves (ISO), integrals, transformations |
| `clothoids/g1.hpp` | `build_G1`, `build_G1_D` |
| `clothoids/g2_hermite.hpp` | `solve_G2_3arc`, `solve_G2_3arc_fixed_length`, `solve_G2_2arc`, `solve_G2_CLC` |
| `clothoids/spline_g2.hpp` | `spline_angles_G2` (P1), `spline_angles_G2_cyclic` (P2), `spline_angles_G2_optimal` (P4..P9) |
| `clothoids/clothoid_list.hpp` | `ClothoidList`, `StaticClothoidList<N>` |
| `clothoids/clothoids.hpp` | all of the above |

Conventions:

- Every operation that can fail returns a named struct with a `Status`
  (`G1Result`, `G2Solution<N>`, `SplineResult`) or a `Status`; nothing throws.
  Values come back in structs (`Vec2`, `CurveState`, `Interval`,
  `G1Derivatives`, ...) instead of output reference arguments.
- Arguments always come in the order `x, y, theta, kappa`; sequences of points
  are `std::span<const double>` (a `std::vector`, `std::array` or C array
  converts implicitly), so their size travels with them.
- Offsets follow the ISO convention: positive on the left, along
  `(-sin θ, cos θ)`. The SAE convention is the same with the offset negated.
- Abscissae outside `[0, length]` extend the first or last segment; for a
  closed list (`build_G2_cyclic`, `make_closed`) they are wrapped.
- `ClothoidList::locate(s, hint)` finds the segment in O(1) when the list is
  sampled in order (and in O(log n) otherwise); all the const functions are
  thread safe.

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

## Embedded use: no heap, no exceptions

The core never allocates, never throws and does no I/O. It builds with
`-fno-exceptions -fno-rtti` (checked by the `no_exceptions_no_rtti` test) and
the static API is checked not to call `operator new`.

```cpp
#include <clothoids/clothoids.hpp>

constexpr std::size_t max_points = 32;
clothoids::StaticClothoidList<max_points + 3> path;   // inline storage
std::array<double, clothoids::list_workspace_size(max_points)> workspace;

clothoids::Status st = path.build_G2(x, y, theta0, theta1, workspace);
```

The spline functions take their scratch memory as a span:
`spline_workspace_size(n)` reals for `spline_angles_*`,
`list_workspace_size(n)` for the list builders (about 28 doubles per point).
Precondition violations (e.g. an out of range segment index) are checked by
`CLOTHOIDS_ASSERT`, which defaults to `assert` and can be redefined.

## Python

```sh
cmake -S . -B build -DCLOTHOIDS_BUILD_PYTHON=ON && cmake --build build
PYTHONPATH=build/bindings/python python3
```

```python
import clothoids as cl

sol = cl.solve_G2_3arc(cl.CurveState(0, 0, 0.5, 0.2), cl.CurveState(6, 2, -1.0, -0.3))
path = cl.ClothoidList()
assert path.build_G2([0, 1, 2, 3], [0, 1, 0, 1], 0.0, 0.0) == cl.Status.ok
xs, ys = path.eval([path.length * k / 100 for k in range(101)])
```

Points are `(x, y)` tuples and sequences of abscissae give `(xs, ys)` lists, so
NumPy is not needed; any sequence of numbers is accepted as input.
`cmake --install` puts the module in `CLOTHOIDS_PYTHON_INSTALL_DIR`.

## MATLAB and Octave

`bindings/matlab/clothoids_mex.cpp` is a stateless gateway on the C MEX API:
clothoids travel as rows `[x0 y0 theta0 kappa0 dkappa length]` (a list is a
matrix of rows), so there are no object handles to manage. With
`-DCLOTHOIDS_BUILD_MATLAB=ON` CMake builds it with `matlab_add_mex`; for
Octave:

```sh
CXXFLAGS="-std=c++20 -O2" mkoctfile --mex -Iinclude bindings/matlab/clothoids_mex.cpp src/*.cpp
```

See `bindings/matlab/clothoids_example.m`. MATLAB and Octave were not available
while writing the gateway: it is tested on an emulation of the C MEX API
(`matlab_gateway_emulated` test), not on MATLAB itself.

## Performance

Time per operation in microseconds, same inputs, both libraries built in
Release with Apple clang 21 on an Apple M2 Max (the original with LTO).
Produced by `tools/reference_generator/compare_performance`.

| Operation | original | this | speedup |
|-----------|---------:|-----:|--------:|
| `fresnel_cs` | 0.045 | 0.024 | 1.8x |
| generalized Fresnel, 3 moments, `|a| < 0.01` | 2.52 | 0.28 | 9.0x |
| generalized Fresnel, 3 moments, `|a| < 10` | 0.077 | 0.059 | 1.3x |
| `ClothoidCurve::eval` | 0.108 | 0.051 | 2.1x |
| `build_G1` | 0.42 | 0.35 | 1.2x |
| `build_G1_D` | 0.71 | 0.36 | 2.0x |
| G2 three-arc Hermite | 3.44 | 2.11 | 1.6x |
| G2 spline P1, 27 points | 153 | 64 | 2.4x |
| G2 spline P1, 200 points | 10262 | 1490 | 6.9x |
| G2 cyclic spline, 27 points | 144 | 76 | 1.9x |
| G2 cyclic spline, 200 points | 6678 | 969 | 6.9x |
| optimal spline P6, 12 points | 424 | 262 | 1.6x |
| optimal spline P7, 12 points | 578 | 298 | 1.9x |
| `ClothoidList::eval`, 199 segments | 1.08 | 0.17 | 6.2x |

The optimal targets compare PIPAL, which prints its iterations (redirected to
`/dev/null` during the measure), with the reduced BFGS of this library.

Where the time went: sparse LU with symbolic analysis at every Newton
iteration of the spline solvers (here an O(n) tridiagonal LU), a mutex and a
`std::map` lookup on every list evaluation (here a binary search), a fixed
47-moment series with Lommel functions iterated to 1e-50 for small `|a|`
(here adaptive), allocations in every curve copy (here a 48 byte value type).

## Validation

`tests/data/reference_data.hpp` holds the results of the original library on
Fresnel integrals, curve evaluations, 147 G1 problems, 1088 G2 Hermite problems,
40 splines and 22 list constructions; `tools/reference_generator` regenerates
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
| `ClothoidCurve c{"name"}; c.build(x0, y0, th0, k, dk, L)` | `ClothoidCurve c(x0, y0, theta0, kappa0, dkappa, length)` |
| `c.eval(s, x, y)`, `c.eval_D(s, x, y)`, ... | `c.eval(s)`, `c.eval_D(s)`, ... → `Vec2` |
| `c.evaluate(s, theta, kappa, x, y)` | `c.state(s)` → `CurveState{x, y, theta, kappa}` |
| `c.tg(s, tx, ty)`, `c.nor_ISO(s, nx, ny)` | `c.tangent(s)`, `c.normal(s)` |
| `c.tg_D`, `c.tg_DD`, ... | `c.eval_DD`, `c.eval_DDD` (the originals had wrong signs) |
| `c.theta_min_max(thMin, thMax)` | `c.theta_range()` → `Interval` (absolute angles) |
| `c.curvature_min_max`, `c.curvature_total_variation` | `c.kappa_range`, `c.kappa_total_variation` |
| `c.build_G1(x0, y0, th0, x1, y1, th1)` → iterations | `build_G1(...)` → `G1Result{status, iterations, curve}` |
| `c.build_G1_D(..., G2derivative &G)`, `G.L__L`, `G.k__R`, ... | `build_G1_D(...).derivatives.length.d_theta0`, `.kappa0.d_theta1`, ... |
| `G2solve3arc s; int it = s.build(x0, ..., k1, Dmax, dmax); s.S0()` | `solve_G2_3arc(p0, p1, G2ThreeArcOptions{...}).segments[0]` (`Dmax`, `dmax` are `max_angle_variation`, `max_angle_divergence`) |
| `G2solve2arc`, `G2solveCLC` | `solve_G2_2arc`, `solve_G2_CLC` |
| `ClothoidSplineG2::build_P1(n, x, y, theta, th0, th1)` | `spline_angles_G2(x, y, theta_init, theta_end, theta, workspace)` |
| `ClothoidSplineG2::build_P2(n, x, y, theta)` | `spline_angles_G2_cyclic(x, y, theta, workspace)` |
| `ClothoidSplineG2::build_PN(n, x, y, theta, TargetType::P7)` | `spline_angles_G2_optimal(x, y, SplineTarget::min_kappa2, theta, workspace)` |
| `ClothoidSplineG2::m_dump_min` | `SplineOptions::min_damping` |
| `xy_to_guess_angle(n, x, y, theta, theta_min, theta_max, omega, len)` | `guess_spline_angles(x, y, theta)` |
| `ClothoidList::build_G1(n, x, y [, theta])`, `build_G2(n, x, y, ...)`, `build_G2_cyclic(n, x, y)` | same names, spans instead of `(n, pointer)` pairs, `Status` result |
| `ClothoidList::push_back(x0, y0, theta0, kappa0, dkappa, L)` | `push_back(ClothoidCurve(...))` |
| `ClothoidList::get(i)`, `find_at_s(s)` | `segment(i)`, `find_segment(s)`, `locate(s [, hint])` |
| `ClothoidList::eval(s, x, y)` | `eval(s)` → `Vec2` |
| iterations `< 0` on failure | `Status` |

Not reimplemented (outside the G2 scope): line segments, circle arcs and
biarcs as separate classes (a clothoid with `dkappa = 0` is a circle arc),
polylines, Dubins paths, bounding boxes, AABB trees, intersections, distances
and projections, I/O of curves, the Asymptote library, target P3
(`build_forward`, documented as unstable), `smooth_quasi_G2`,
`build_G2_with_target` (a no-op, see [docs/TOFIX.md](docs/TOFIX.md)).

## Layout

```
include/clothoids/   public headers
src/                 implementation (linear_algebra.hpp is private)
tests/               Catch2 tests and reference data
examples/            example programs
bindings/python/     pybind11 module and its tests
bindings/matlab/     MEX gateway, example, MEX API emulation for the tests
tools/reference_generator/  tools that need the original library
external/            git submodules: Catch2, pybind11
cmake/               install and package configuration
docs/                TOFIX.md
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

## License

BSD 2-Clause, see [LICENSE](LICENSE). The algorithms and their constants come
from the original library by Enrico Bertolazzi and Marco Frego.
