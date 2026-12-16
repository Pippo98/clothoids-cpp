# Building

Only CMake (>= 3.25) and a C++20 compiler are needed. The third-party code is git submodules in `external/`: Catch2
for the tests, pybind11 for the Python module and the Doxygen Awesome theme for the API documentation. The library itself
does not need them.

- [From source](#from-source)
- [As a subproject](#as-a-subproject)
- [Targets](#targets)
- [Options](#options)
- [Install components](#install-components)
- [Tests](#tests)
- [API documentation](#api-documentation)
- [Layout](#layout)

## From source

```sh
git clone --recurse-submodules https://github.com/Pippo98/clothoids-cpp.git   # or later: git submodule update --init
cd clothoids-cpp
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
cmake --install build --prefix <prefix>
```

## As a subproject

The project can be added with `add_subdirectory`, `FetchContent` (see the [README](../README.md#installation)) or
`find_package`. As a subproject it builds only the libraries: tests, examples, benchmarks and install rules are off,
nothing global is changed and every target and option has the `clothoids` prefix. Set `CLOTHOIDS_BUILD_SHARED` (or
`CLOTHOIDS_BUILD_STATIC`) to `OFF` before `FetchContent_MakeAvailable` to build one library only.

## Targets

The sources are compiled once, as position independent code, and the same
object files make both libraries:

| Target | File |
|--------|------|
| `clothoids::clothoids_static` | `libclothoids.a` (`clothoids_static.lib` on Windows) |
| `clothoids::clothoids_shared` | `libclothoids.so` / `.dylib` / `clothoids.dll` |
| `clothoids::clothoids` | the shared one if `BUILD_SHARED_LIBS` is set (or it is the only one built), else the static one |

## Options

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
| `CLOTHOIDS_PYTHON_INSTALL_DIR` | see `bindings/python` | where `cmake --install` puts the Python module |
| `CLOTHOIDS_MAPLE_EXECUTABLE` | searched         | command-line Maple, to build the archive and the help of the toolbox |
| `CLOTHOIDS_MAPLE_TOOLBOX_DIR` | `share/clothoids/maple/toolbox` | where `cmake --install` puts the Maple toolbox: relative to the prefix, or absolute (`$HOME/maple/toolbox`) |
| `CLOTHOIDS_BUILD_DOCS`       | OFF              | target `clothoids_docs`, API documentation (needs Doxygen) |
| `CLOTHOIDS_ENABLE_IPO`       | OFF              | link time optimization, see [Performance](performance.md#inline-functions) |
| `CLOTHOIDS_INSTALL`          | ON at top level  | install rules and CMake package                 |

When the submodules are not checked out, installed Catch2 and pybind11 are
used through `find_package`.

## Install components

`cmake --install build --component <name>` installs one part only:

| Component | Content |
|-----------|---------|
| `development` | C++ headers, libraries and CMake package |
| `python` | Python module |
| `c_api` | C header and `libclothoids_c` |
| `matlab` | MEX files and MATLAB classes |
| `maple` | Maple toolbox |

## Tests

```sh
cmake -S . -B build -DCLOTHOIDS_BUILD_TESTS=ON
cmake --build build
ctest --test-dir build
```

The unit tests run against both libraries, and each binding that is enabled adds its own.

The CI (`.github/workflows/ci.yml`) runs on pull requests and by hand. It builds and tests on Linux (GCC and Clang),
macOS and Windows (MSVC), and with AddressSanitizer and UndefinedBehaviorSanitizer; it also installs the Python package
with pip, builds a program against the installed CMake package and through FetchContent (`tests/package`), and checks the
formatting with the pinned clang-format.

## API documentation

Every public header is documented with Doxygen comments, grouped in topics
(Fresnel integrals, clothoid curve, G1 and G2 Hermite interpolation, splines,
lists, C interface) and, inside each header, in blocks of related functions.

```sh
cmake -S . -B build -DCLOTHOIDS_BUILD_DOCS=ON
cmake --build build --target clothoids_docs   # writes build/docs/html/index.html
```

The Docs workflow (`.github/workflows/docs.yml`) builds them with a pinned
Doxygen at every push to `main` that touches the public headers, the README or
`docs/`, or when run by hand, and publishes them on GitHub Pages, which must be
enabled in the settings of the repository.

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
external/            git submodules: Catch2, pybind11, doxygen-awesome-css
cmake/               install and package configuration
docs/                guides, Doxygen configuration (CMakeLists.txt)
.github/workflows/   CI, documentation on GitHub Pages
```

The code is formatted with the `.clang-format` at the root.
