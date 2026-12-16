# Language bindings

The bindings are built on the same C++ code and keep its names. They are off by default: see the options in
[Building](BUILDING.md#options).

- [Python](#python)
- [MATLAB and Octave](#matlab-and-octave)
- [C](#c)
- [Maple](#maple)

## Python

```sh
pip install git+https://github.com/Pippo98/clothoids-cpp.git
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
component `python`, see [Install components](BUILDING.md#install-components)).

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

## C

`bindings/c/include/clothoids_c.h` is a plain C interface (arrays of doubles,
status codes, no handles) in the shared library `libclothoids_c`, built with
`-DCLOTHOIDS_BUILD_C_API=ON`. Its functions have the names of C++
(`clothoids_build_dubins`, `clothoids_list_build_G2`, ...); a point is
`double[2]`, a pose `double[3]`, a curve state `double[4]`. The library is self-contained (the static
library is linked in) and exports only its `clothoids_*` functions, so it can
be loaded by any foreign function interface.

The C interface is tested by loading the library with `dlopen` and calling it
through function pointers as `define_external` does (`c_api_dlopen` test).

## Maple

`bindings/maple/Clothoids.mpl` is a Maple package on top of the [C interface](#c), through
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

When command-line Maple is found, `bindings/maple/tests/test_clothoids.mpl`
checks every procedure of the package against Maple's own quadrature and
Fresnel integrals and against the geometry of the results, that every command
has a help page and that the examples of the pages run, on the toolbox of the
build (`maple_toolbox` test) and on the source (`maple_source`); tested with
Maple 2025.2.
