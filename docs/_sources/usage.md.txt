# Getting started

`Clothoids` is a set of C++20 classes for curves made of segments, circle
arcs, biarcs, clothoids and Dubins paths, with a MATLAB toolbox and Python
bindings.

- [GitHub repository](https://github.com/ebertolazzi/Clothoids)
- [Releases](https://github.com/ebertolazzi/Clothoids/releases)
- [MATLAB File Exchange](https://it.mathworks.com/matlabcentral/fileexchange/64849-ebertolazzi-clothoids)

## Build and install

Requires **CMake ≥ 3.28** and a **C++20** compiler (Clang, GCC or MSVC).
The dependencies (UtilsLite, GenericContainer, quarticRootsFlocke, ...) are
taken from sibling checkouts or, with `-DCLOTHOIDS_ALLOW_NETWORK_FETCH=ON`
(the default), downloaded by `FetchContent`.

::::{tab-set}

:::{tab-item} CMake
```bash
cmake -S . -B build                             # configure (Release by default)
cmake --build build                             # build
ctest --test-dir build                          # run the test suite
cmake --install build --prefix /path/to/prefix  # install
```
:::

:::{tab-item} rake
```bash
rake build   # configure, build and install the library (CMake)
rake run     # build and run the tests
rake debug   # same, with AddressSanitizer + UndefinedBehaviorSanitizer
```
:::

::::

Useful CMake options: `BUILD_SHARED_LIBS`, `BUILD_TESTING`,
`CLOTHOIDS_INSTALL`, `CLOTHOIDS_BUILD_BENCHMARKS`,
`CLOTHOIDS_ALLOW_NETWORK_FETCH`, `CLOTHOIDS_ENABLE_LTO`.

To use the library from another CMake project, fetch it and link the target
`Clothoids::Clothoids`:

```cmake
include( FetchContent )
FetchContent_Declare(
  Clothoids
  GIT_REPOSITORY https://github.com/ebertolazzi/Clothoids.git
  GIT_TAG        master   # pin to a commit or tag for reproducible builds
)
set( BUILD_TESTING OFF )
FetchContent_MakeAvailable( Clothoids )

add_executable( my_app main.cc )
target_link_libraries( my_app PRIVATE Clothoids::Clothoids )
```

## C++ usage

Include the single header `Clothoids.hh`. A clothoid arc can be built from
its parameters (initial point and angle, curvature, curvature rate, length):

```cpp
#include "Clothoids.hh"
#include <iostream>

using G2lib::real_type;
using Utils::m_pi;

int main() {
  G2lib::ClothoidCurve C( "my_clothoid" );
  C.build( 0.0, 0.0, m_pi/4, 0.0, 0.1, 10.0 );  // x0, y0, theta0, kappa0, dk, L

  real_type L = C.length();
  std::cout << C.X( L/2 ) << ' ' << C.Y( L/2 ) << ' ' << C.theta( L/2 ) << '\n';
}
```

or by solving the $G^1$ Hermite problem between two oriented points:

```cpp
G2lib::ClothoidCurve C( "G1" );
C.build_G1( 0.0, 0.0, m_pi/6,      // x0, y0, theta0
            10.0, 4.0, -m_pi/6 );  // x1, y1, theta1
```

A $G^2$ spline of clothoids through a sequence of points:

```cpp
real_type x[] = { 0, 2, 4, 6 };
real_type y[] = { 0, 1, 0, 1 };
G2lib::ClothoidList S( "spline" );
S.build_G2( 4, x, y, 0.0, 0.0 );   // n, x, y, theta_init, theta_end
```

The {doc}`tutorial <doxygen/html/index>` describes the curve hierarchy and
the main classes.

## MATLAB toolbox

From the repository root, configure the main project with
`-DCLOTHOIDS_POPULATE_TOOLBOX=ON` (this populates `toolbox/src`) and then
build the MEX files:

```bash
cmake -S . -B build -DCLOTHOIDS_POPULATE_TOOLBOX=ON
cmake --build build
cmake -S toolbox -B toolbox/build
cmake --build toolbox/build --parallel
```

Then, in MATLAB, run `setup` in the `toolbox` folder once before using the
classes; see the {doc}`MATLAB reference <index_MATLAB>`.

## Python bindings

The `pybind11` module is described in {doc}`Python bindings <python>`.

## References

- **E. Bertolazzi, M. Frego**, *$G^1$ fitting with clothoids*,
  Mathematical Methods in the Applied Sciences, 2015,
  <https://doi.org/10.1002/mma.3114>
- **E. Bertolazzi, M. Frego**, *Interpolating clothoid splines with curvature continuity*,
  Mathematical Methods in the Applied Sciences, 2018,
  <https://doi.org/10.1002/mma.4700>
- **E. Bertolazzi, M. Frego**, *On the $G^2$ Hermite interpolation problem with clothoids*,
  Journal of Computational and Applied Mathematics, 2018,
  <https://doi.org/10.1016/j.cam.2018.03.029>
- **E. Bertolazzi, M. Frego**, *A Note on Robust Biarc Computation*,
  Computer-Aided Design and Applications, 2019,
  <https://doi.org/10.14733/cadaps.2019.822-835>
- **E. Bertolazzi, M. Frego**, *Point-Clothoid Distance and Projection Computation*,
  SIAM Journal on Scientific Computing, 2019,
  <https://doi.org/10.1137/18M1200439>
- **E. Bertolazzi, M. Frego, F. Biral**, *Interpolating splines of biarcs from a sequence of planar points*,
  Computer-Aided Design and Applications, 2020,
  <https://doi.org/10.14733/cadaps.2021.66-85>
- **E. Bertolazzi, P. Bevilacqua, M. Frego**, *Efficient intersection between splines of clothoids*,
  Mathematics and Computers in Simulation, 2020,
  <https://doi.org/10.1016/j.matcom.2019.10.001>
- **M. Frego**, *Closed form parametrisation of 3D clothoids by arclength with both linear varying curvature and torsion*,
  Applied Mathematics and Computation, 2022,
  <https://doi.org/10.1016/j.amc.2021.126907>
