# Python bindings

The directory `src_py` contains a [pybind11](https://pybind11.readthedocs.io)
wrapper that exposes the library as the Python module **`G2lib`**. The
wrapper follows the C++ API one to one: method names, arguments and semantics
are those of the classes documented in the {doc}`C++ API <index_CPP>`.

Wrapped classes: `BaseCurve`, `LineSegment`, `CircleArc`, `Biarc`,
`BiarcList`, `ClothoidCurve`, `ClothoidList`, `ClothoidSplineG2`,
`PolyLine`, `Triangle2D`, `BBox`, `AABBtree`.

## Build

The CMake project builds the Clothoids library from the parent directory
(`add_subdirectory(..)`), so no prebuilt library is needed. It needs a
CMake-enabled `pybind11` installation. From `src_py`:

```bash
cmake -S . -B build -DPython_EXECUTABLE:FILEPATH="$(which python3)"
cmake --build build --parallel
cmake --install build            # installs ../lib/lib/G2lib.<ext>
```

If Eigen3 (or IPOPT) is found, the module also provides the clothoid spline
interpolators; see `src_py/README.md`.

## Usage

```python
import sys, math
sys.path.insert(0, "<clothoids_dir>/lib/lib")

import G2lib

C = G2lib.ClothoidCurve()
C.build_G1(0.0, 0.0, math.pi/6, 10.0, 4.0, -math.pi/6)
L = C.length()
print(C.X(L/2), C.Y(L/2), C.theta(L/2))

help(G2lib.ClothoidCurve)   # signatures and docstrings
```

The tests in `src_py/test` show more examples
(`python -m test` from `src_py`).
