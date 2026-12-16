# clothoids

[![CI](https://github.com/Pippo98/clothoids-cpp/actions/workflows/ci.yml/badge.svg)](https://github.com/Pippo98/clothoids-cpp/actions/workflows/ci.yml)
![C++20](https://img.shields.io/badge/C%2B%2B-20-blue)
[![License](https://img.shields.io/badge/license-BSD--2--Clause-green)](https://github.com/Pippo98/clothoids-cpp/blob/main/LICENSE)

A small, fast C++20 library for clothoids (Euler spirals), the curves whose curvature varies linearly with the arc
length: interpolation, splines, shortest paths and geometric queries, for roads, race tracks and vehicle paths. It has
no dependencies, can run without heap and exceptions, and has Python, MATLAB, C and Maple interfaces.

It is an independent reimplementation of the G2 part of
[ebertolazzi/Clothoids](https://github.com/ebertolazzi/Clothoids) by Enrico Bertolazzi and Marco Frego.

- [Features](#features)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Documentation](#documentation)
- [Performance](#performance)
- [Relation to the original library](#relation-to-the-original-library)
- [Versioning](#versioning)
- [References](#references)
- [License](#license)

## Features

**Building curves**

- G1 Hermite interpolation, with first and second derivatives
- G2 Hermite interpolation with two clothoids, three clothoids, or clothoid-segment-clothoid
- G2 splines through points: given end angles, periodic, or optimal for six functionals, with the gradient with respect
  to the points
- Segments, circle arcs, biarcs and polylines
- Dubins paths between two poses, through three points, or along a route
- Reeds-Shepp paths to a pose, or to a point with free final heading

**Working with them**

- Evaluation by arc length of points, angles, curvatures and derivatives, also on offset curves
- Closest point, intersections and collisions of curves and lists, through a spatial index
- Trimming, joining, sampling, bounding boxes and lengths
- Saving and loading, in the text format of the original library or as an exact table

**Using it in a project**

- Failures are reported by a `Status`, not by exceptions
- Fixed-capacity lists on static memory, for embedded use
- Static and shared libraries, with a CMake package

## Installation

### C++

CMake 3.25 and a C++20 compiler are needed. With `FetchContent`:

```cmake
include(FetchContent)
FetchContent_Declare(clothoids
  GIT_REPOSITORY https://github.com/Pippo98/clothoids-cpp.git
  GIT_TAG        v0.3.1
  GIT_SUBMODULES "")  # only the tests and the Python module need them
FetchContent_MakeAvailable(clothoids)

target_link_libraries(my_target PRIVATE clothoids::clothoids)
```

Or install it, and use `find_package(clothoids REQUIRED)` with the same target:

```sh
git clone https://github.com/Pippo98/clothoids-cpp.git
cd clothoids-cpp
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
cmake --install build --prefix <prefix>
```

[Building](docs/building.md) lists the options, the targets and how to run the tests.

### Python

```sh
pip install git+https://github.com/Pippo98/clothoids-cpp.git
```

### MATLAB, C and Maple

They are built from source, with one CMake option each: see [Language bindings](docs/bindings.md).

## Quick start

### C++

```cpp
#include <clothoids/clothoids.hpp>

#include <cstdio>
#include <vector>

int main() {
  // a G2 spline through points, with the angles at its ends
  const std::vector<double> x{ 0, 1, 2, 3, 4, 5 };
  const std::vector<double> y{ 0, 1, 0, -1, 0, 1 };
  clothoids::ClothoidList path;
  if (!ok(path.build_G2(x, y, 0.0, 0.8))) {
    return 1;
  }

  // its state at an abscissa, and its closest point to (2.5, 0.5)
  const clothoids::CurveState q   = path.state(1.5);  // x, y, theta, kappa
  const clothoids::ClosestPoint p = path.closest_point(2.5, 0.5);
  std::printf("(%g, %g), curvature %g\n", q.x, q.y, q.kappa);
  std::printf("closest point at s = %g, distance %g\n", p.s, p.distance);

  // one clothoid between two poses (x, y, theta)
  const clothoids::Pose start{ 0, 0, 0.3 };
  const clothoids::Pose goal{ 4, 1, -0.2 };
  const clothoids::G1Result g1 = clothoids::build_G1(start, goal);

  // the shortest path between them with curvature at most 1.5
  const clothoids::DubinsResult dubins = clothoids::build_dubins(start, goal, 1.5);
  if (g1.ok() && dubins.ok()) {
    std::printf("clothoid %g, Dubins path %g\n", g1.curve.length(), dubins.length());
  }
}
```

### Python

```python
import clothoids as cl

path = cl.ClothoidList()
assert path.build_G2([0, 1, 2, 3, 4, 5], [0, 1, 0, -1, 0, 1], 0.0, 0.8) == cl.Status.ok

xs, ys = path.eval([path.length * k / 100 for k in range(101)])
p = path.closest_point(2.5, 0.5)
print(p.s, p.distance)
```

More programs are in [`examples/`](https://github.com/Pippo98/clothoids-cpp/tree/main/examples).

## Documentation

| Document | Content |
|----------|---------|
| [User guide](docs/guide.md) | headers, conventions, every topic of the C++ API, embedded use |
| [Building](docs/building.md) | options, targets, install components, tests, API documentation, source layout |
| [Language bindings](docs/bindings.md) | Python, MATLAB and Octave, C, Maple |
| [Performance](docs/performance.md) | benchmarks, fixed and dynamic lists, inline functions |
| [Relation to the original library](docs/original_library.md) | validation, migration table, defects fixed, known limits |
| [Changelog](CHANGELOG.md) | changes of each version |

The public headers have Doxygen comments: [API documentation](docs/building.md#api-documentation) tells how to build the
reference.

## Performance

Microseconds per operation, against the original library on the same inputs (Apple M2 Max, clang, Release):

| Operation | original | this | speedup |
|-----------|---------:|-----:|--------:|
| `build_G1` | 0.434 | 0.348 | 1.2x |
| G2 Hermite, three clothoids | 3.43 | 2.13 | 1.6x |
| G2 spline, 200 points | 10322 | 1541 | 6.7x |
| Evaluation of a list of 199 segments | 1.09 | 0.174 | 6.3x |
| Closest point of a list of 199 segments | 48.8 | 3.75 | 13.0x |
| Intersection of two lists of 199 segments | 142 | 28.9 | 4.9x |

The original is faster in one case measured, intersecting the same two curves again, because it caches their bounding
triangles. [Performance](docs/performance.md) has the full table and the method.

## Relation to the original library

The algorithms come from the original library and its papers. The tests compare the results with it on more than a
thousand problems, and check them independently with quadrature, finite differences and brute force.
[Relation to the original library](docs/original_library.md) has the table for porting code, and the defects of the
original found and fixed on the way.

It covers the G2 part only, with a different API. Both projects name their library after clothoids, so be careful when
installing them under the same prefix.

## Versioning

The library follows [semantic versioning](https://semver.org). Before 1.0 a new minor version can break the API: pin a
tag, and read the [changelog](CHANGELOG.md) before updating.

## References

- E. Bertolazzi, M. Frego, *G1 fitting with clothoids*, Mathematical Methods in the Applied Sciences, 2015.
  https://doi.org/10.1002/mma.3114
- E. Bertolazzi, M. Frego, *Interpolating clothoid splines with curvature continuity*, Mathematical Methods in the
  Applied Sciences, 2018. https://doi.org/10.1002/mma.4700
- E. Bertolazzi, M. Frego, *On the G2 Hermite interpolation problem with clothoids*, Journal of Computational and
  Applied Mathematics, 2018. https://doi.org/10.1016/j.cam.2018.03.029
- E. Bertolazzi, M. Frego, *A note on robust biarc computation*, Computer-Aided Design and Applications, 2019.
  https://doi.org/10.14733/cadaps.2019.822-835
- E. Bertolazzi, M. Frego, *Point-clothoid distance and projection computation*, SIAM Journal on Scientific Computing,
  2019. https://doi.org/10.1137/18M1200439
- I. Ibrahim, W. Decré, J. Swevers, *Accelerated Reeds-Shepp and Under-Specified Reeds-Shepp Algorithms for Mobile Robot
  Path Planning*, IEEE Transactions on Robotics, 2025.

## License

BSD 2-Clause, see [LICENSE](https://github.com/Pippo98/clothoids-cpp/blob/main/LICENSE). The algorithms and their constants come from the original library by Enrico
Bertolazzi and Marco Frego.
