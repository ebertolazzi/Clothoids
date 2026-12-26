# Clothoids MATLAB toolbox {#mainpage}

The toolbox wraps the C++ library in MATLAB handle classes; each method
calls a compiled MEX function. Run `setup` in the `toolbox` folder once
before using them.

| Class            | Purpose                                                        |
|------------------|----------------------------------------------------------------|
| CurveBase        | common base: evaluation, offsets, intersections, distances     |
| LineSegment      | straight line segment                                          |
| CircleArc        | circular arc                                                   |
| Biarc            | \f$ G^1 \f$ biarc between two oriented points                  |
| BiarcList        | spline of biarcs                                               |
| ClothoidCurve    | clothoid arc, \f$ G^1 \f$ Hermite interpolation               |
| ClothoidList     | spline of clothoids, \f$ G^1 \f$ / \f$ G^2 \f$ interpolation   |
| ClothoidSplineG2 | \f$ G^2 \f$ clothoid spline through a list of points           |
| PolyLine         | polyline                                                       |
| Dubins, Dubins3p | Dubins paths through two and three points                      |
| Triangle2D       | triangles, used for fast intersections                         |

```{matlab}
C = ClothoidCurve();
C.build_G1( 0, 0, pi/6, 10, 4, -pi/6 );   % x0, y0, theta0, x1, y1, theta1
C.plot();
L = C.length();
[ x, y ] = C.evaluate( linspace( 0, L, 5 ) );
```
