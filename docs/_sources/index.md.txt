# Clothoids

```{image} ../logo.png
:alt: Clothoids
:class: spl-logo dark-light
:align: center
:width: 420px
```

<p class="spl-tagline">
A C++20 library for G<sup>1</sup> and G<sup>2</sup> fitting with clothoids,
clothoid splines, circle arcs, biarcs and Dubins paths, with MATLAB and Python
interfaces.
</p>

A **clothoid** (Euler spiral) is the curve whose curvature varies linearly with
the arc length:

$$
  x(s)=\int_0^s \cos\left(\tfrac{1}{2}\kappa'\tau^2+\kappa_0\tau+\vartheta_0\right)\,\mathrm{d}\tau,
  \qquad
  y(s)=\int_0^s \sin\left(\tfrac{1}{2}\kappa'\tau^2+\kappa_0\tau+\vartheta_0\right)\,\mathrm{d}\tau .
$$

With $\kappa'=0$ it reduces to a circle arc, with $\kappa'=\kappa_0=0$ to a
straight segment. **Clothoids** builds and evaluates segments, arcs, biarcs,
clothoids, polylines, lists (splines) of them and Dubins paths; it solves the
$G^1$ and $G^2$ Hermite interpolation problems, and computes intersections,
point–curve distances, offsets and bounding boxes.

```cpp
#include "Clothoids.hh"

using Utils::m_pi;

G2lib::ClothoidCurve C( "G1" );
C.build_G1( 0.0, 0.0, m_pi/6,      // x0, y0, theta0
            10.0, 4.0, -m_pi/6 );  // x1, y1, theta1

double L = C.length();
double x = C.X( L/2 ), y = C.Y( L/2 ), k = C.kappa( L/2 );
```

## Explore the documentation

::::{grid} 1 2 3 3
:gutter: 3

:::{grid-item-card} {octicon}`rocket;1.5em;sd-mr-1` Getting started
:link: usage
:link-type: doc

Build and install the library, run the tests, first examples in C++ and
MATLAB.
:::

:::{grid-item-card} {octicon}`mortar-board;1.5em;sd-mr-1` Tutorial
:link: doxygen/html/index
:link-type: doc

The curve hierarchy, building a clothoid, the $G^1$ Hermite problem and
clothoid splines.
:::

:::{grid-item-card} {octicon}`code;1.5em;sd-mr-1` C++ API reference
:link: index_CPP
:link-type: doc

Every class, method and function of namespace `G2lib`, generated from the
header comments.
:::

:::{grid-item-card} {octicon}`graph;1.5em;sd-mr-1` MATLAB toolbox
:link: index_MATLAB
:link-type: doc

The MATLAB classes `ClothoidCurve`, `ClothoidList`, `ClothoidSplineG2`,
`Biarc`, `Dubins`, ...
:::

:::{grid-item-card} {octicon}`terminal;1.5em;sd-mr-1` Python bindings
:link: python
:link-type: doc

The `pybind11` module `G2lib`: build it with CMake and use the curves from
Python.
:::

:::{grid-item-card} {octicon}`law;1.5em;sd-mr-1` License & author
:link: LICENSE
:link-type: doc

BSD 2-clause license. Written by Enrico Bertolazzi and Marco Frego.
:::

::::

## Build in one minute

::::{tab-set}

:::{tab-item} CMake
```bash
cmake -S . -B build              # configure (Release by default)
cmake --build build              # build
ctest --test-dir build           # run the test suite
cmake --install build --prefix /path/to/prefix
```
:::

:::{tab-item} rake
```bash
rake build   # configure, build and install the library
rake run     # build and run the tests
rake doc     # build this documentation
```
:::

:::{tab-item} FetchContent
```cmake
include( FetchContent )
FetchContent_Declare(
  Clothoids
  GIT_REPOSITORY https://github.com/ebertolazzi/Clothoids.git
  GIT_TAG        master   # pin to a commit or tag for reproducible builds
)
set( BUILD_TESTING OFF )
FetchContent_MakeAvailable( Clothoids )

target_link_libraries( my_app PRIVATE Clothoids::Clothoids )
```
:::

::::

Requires CMake ≥ 3.28 and a C++20 compiler (Clang, GCC or MSVC). The source
code is on [GitHub](https://github.com/ebertolazzi/Clothoids); see the
[README](https://github.com/ebertolazzi/Clothoids#readme) for more details.

```{toctree}
:hidden:
:maxdepth: 2

Getting started <usage>
C++ API <index_CPP>
MATLAB <index_MATLAB>
Python <python>
Author <author>
License <LICENSE>
```
