# Changelog

The version is the one of `project()` in `CMakeLists.txt`, and each release is tagged `vMAJOR.MINOR.PATCH`. The
library follows [semantic versioning](https://semver.org): before 1.0 a new minor version can break the API.

## 0.3.1 — 2026-12-04

### Fixed

- MATLAB: installed MEX files failed to load `libMatlabEngine`, the install dropping the paths of the MATLAB
  libraries; they keep them now.

## 0.3.0 — 2026-12-04

### Changed (breaking)

- The functions with the suffix `_ISO` lose it: `closest_point`, `eval`, `state`, `length`, `bounding_box`,
  `sample`, `intersect`, `collision`, `closest_point_in_range`, `closest_point_in_s_range` take the offsets positive
  on the left; the `_SAE` twins are unchanged.
- Points and poses as values: `Pose {x, y, theta}` and `Vec2` instead of loose coordinates in `build_G1`,
  `build_G1_D`, `build_G1_DD`, the arcs and biarcs, `build_dubins`, `build_dubins_3p(start, middle, goal, k_max)`,
  the Reeds-Shepp builders and lengths, and the list functions `push_back_G1`, `push_back_biarc`,
  `push_back_segment`, `build_from_curvature`.
- `ClothoidCurve(CurveState start, dkappa, length)`.
- `ClothoidList::build_G2` with end curvatures takes two `EndCondition {theta, kappa}`.
- The G2 Hermite builders are `build_G2_3clothoids`, `build_G2_3clothoids_fixed_length`, `build_G2_2clothoids`,
  `build_G2_CLC`, with `G2ThreeClothoidOptions`.
- `DubinsResult::derivatives.length` replaces `length_gradient`.
- `Status` is `[[nodiscard]]`: an unchecked status is a compiler warning.
- The bindings follow the C++ names. Python: `cl.Pose`, `cl.EndCondition`, tuples for poses and states,
  `offset_length(offset)`. C: functions named as in C++ (`clothoids_build_dubins`, `clothoids_list_build_G2`, ...),
  poses as `double[3]`, points as `double[2]`. MATLAB: poses, points and states as vectors. Maple: `G2_3Clothoids`,
  `G2_2Clothoids`, poses and points as lists.

### Added

- `ok(Status)`.
- `StaticClothoidList<MaxSegments, MaxPoints>`: a list that holds its storage and workspace.
- `ClothoidList::intersect` and `sample` returning a `std::vector`.
- `closing_gap()` and `max_joint_gap()` on lists.
- `ReedsSheppResult::pose(s)`, `backward(s)` and `gear_changes()`.
- `ClothoidListBase::build_dubins_route`: Dubins paths through points.
- Faster collision checks of lists, and `CollisionHint` for repeated checks (C++, Python, C).
- `clothoids/version.hpp`, `clothoids::version()` and `clothoids_version()`.
- Examples: G1 Hermite, arcs, Dubins, Reeds-Shepp, tracking, collision, track, files.

## 0.2.0 — 2026-10-21

Static and shared library from one compilation, declaration-only headers, the C and Maple interfaces; then, without
a version change, the Python and MATLAB interfaces, closest points, intersections, parts and offset curves of lists,
arcs, biarcs, polylines, Dubins and Reeds-Shepp paths (see the git history).

## 0.1.0

Core library: Fresnel integrals, clothoids, G1 and G2 Hermite interpolation, G2 splines.
