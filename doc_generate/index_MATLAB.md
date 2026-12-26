# MATLAB toolbox

```{title} MATLAB toolbox
```

The MATLAB toolbox wraps the C++ library in handle classes (`LineSegment`,
`CircleArc`, `Biarc`, `BiarcList`, `ClothoidCurve`, `ClothoidList`,
`ClothoidSplineG2`, `PolyLine`, `Dubins`, `Dubins3p`, `Triangle2D`), compiled
as MEX files. Build it from the repository root as described in
{doc}`Getting started <usage>` (or install the toolbox from
[MATLAB File Exchange](https://it.mathworks.com/matlabcentral/fileexchange/64849-ebertolazzi-clothoids)
or the [releases](https://github.com/ebertolazzi/Clothoids/releases)), then
run `setup` in the `toolbox` folder.

::::{grid} 1 2 3 3
:gutter: 3

:::{grid-item-card} {octicon}`book;1.5em;sd-mr-1` Overview
:link: doxygen2/html/index
:link-type: doc

The classes at a glance and a first example.
:::

:::{grid-item-card} {octicon}`list-unordered;1.5em;sd-mr-1` Classes
:link: doxygen2/html/annotated_classes
:link-type: doc

Class list, class index and hierarchy.
:::

:::{grid-item-card} {octicon}`list-ordered;1.5em;sd-mr-1` Methods
:link: doxygen2/html/functions_class_members
:link-type: doc

All the methods of all the classes, alphabetically.
:::

::::

```{toctree}
:hidden:
:maxdepth: 2

Overview <doxygen2/html/index>
```
