/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  Copyright (C) 2017                                                      |
 |                                                                          |
 |         , __                 , __                                        |
 |        /|/  \               /|/  \                                       |
 |         | __/ _   ,_         | __/ _   ,_                                |
 |         |   \|/  /  |  |   | |   \|/  /  |  |   |                        |
 |         |(__/|__/   |_/ \_/|/|(__/|__/   |_/ \_/|/                       |
 |                           /|                   /|                        |
 |                           \|                   \|                        |
 |                                                                          |
 |      Enrico Bertolazzi                                                   |
 |      Dipartimento di Ingegneria Industriale                              |
 |      Università degli Studi di Trento                                    |
 |      email: enrico.bertolazzi@unitn.it                                   |
 |                                                                          |
\*--------------------------------------------------------------------------*/

#include "Clothoids.hh"
#include "Clothoids_fmt.hh"
#include "PolynomialRoots.hh"

#include <algorithm>

#ifdef __clang__
#pragma clang diagnostic ignored "-Wglobal-constructors"
#endif

namespace G2lib
{

  using std::abs;
  using std::acos;
  using std::asin;
  using std::atan;
  using std::cos;
  using std::fpclassify;
  using std::lower_bound;
  using std::sin;
  using std::sqrt;
  using std::tan;

  real_type const m_1_sqrt_pi{ 0.564189583547756286948079451561 };  // 1/sqrt(pi)
  real_type const machepsi{ Utils::machine_eps<real_type>() };
  real_type const machepsi10{ 10 * machepsi };
  real_type const machepsi100{ 100 * machepsi };
  real_type const machepsi1000{ 1000 * machepsi };
  real_type const sqrtMachepsi{ sqrt( machepsi ) };
  bool            intersect_with_AABBtree{ true };
  integer const   G2LIB_AABB_CUT{ 8 };
  integer const   G2LIB_AABB_MIN_NODES{ 3 };

  // for CLOTHOIDS_BACK_COMPATIBILITY
  bool use_ISO = true;

  void rangeSymm( real_type & ang )
  {
    ang = fmod( ang, Utils::m_2pi );
    while ( ang < -Utils::m_pi ) ang += Utils::m_2pi;
    while ( ang > Utils::m_pi ) ang -= Utils::m_2pi;
  }

  static real_type power2( real_type const a )
  { return a * a; }
  static real_type power3( real_type const a )
  { return a * a * a; }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  /*
  // sin(x)/x
  */
  real_type Sinc( real_type const x )
  {
    if ( abs( x ) < 0.02 )
    {
      real_type const x2{ x * x };
      return 1 - ( x2 / 6 ) * ( 1 - ( x2 / 20 ) * ( 1 - x2 / 42 ) );
    }
    return sin( x ) / x;
  }

  real_type Sinc_D( real_type const x )
  {
    real_type const x2{ x * x };
    if ( abs( x ) < 0.04 ) return -( x / 3 ) * ( 1 - ( x2 / 10 ) * ( 1 - ( x2 / 28 ) * ( 1 - ( x2 / 54 ) ) ) );
    return ( cos( x ) - sin( x ) / x ) / x;
  }

  real_type Sinc_DD( real_type const x )
  {
    real_type const x2{ x * x };
    if ( abs( x ) < 0.02 ) return -1. / 3. + x2 * ( 0.1 - x2 * ( ( 1.0 / 168.0 ) - ( x2 / 6480 ) ) );
    return ( ( 2 / x2 - 1 ) * sin( x ) - 2 * cos( x ) / x ) / x;
  }

  real_type Sinc_DDD( real_type const x )
  {
    real_type const x2{ x * x };
    if ( abs( x ) < 0.009 ) return ( 1.0 / 5.0 + ( -1.0 / 42.0 + ( 1.0 / 1080.0 ) * x2 ) * x2 ) * x;
    return ( ( 6 / x2 - 1 ) * cos( x ) + ( 3 - 6 / x2 ) * sin( x ) / x ) / x;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  /*
  // (1-cos(x))/x
  */
  real_type Cosc( real_type const x )
  {
    if ( abs( x ) < 0.04 )
    {
      real_type const x2{ x * x };
      return ( x / 2 ) * ( 1 - ( x2 / 12 ) * ( 1 - ( x2 / 30 ) * ( 1 - x2 / 56 ) ) );
    }
    return ( 1 - cos( x ) ) / x;
  }

  real_type Cosc_D( real_type const x )
  {
    if ( abs( x ) < 0.02 )
    {
      real_type const x2{ x * x };
      return 0.5 * ( 1 - ( x2 / 4 ) * ( 1 - ( x2 / 18 ) * ( 1 - ( x2 / 40 ) ) ) );
    }
    return ( sin( x ) + ( cos( x ) - 1 ) / x ) / x;
  }

  real_type Cosc_DD( real_type const x )
  {
    real_type const x2{ x * x };
    if ( abs( x ) < 0.04 )
      return -( x / 4 ) * ( 1 - ( x2 / 9 ) * ( 1 - ( ( 3.0 / 80.0 ) * x2 ) * ( 1 - ( ( 2.0 / 105.0 ) * x2 ) ) ) );
    return ( ( 1 - 2 / x2 ) * cos( x ) + ( 2 / x - sin( x ) ) / x ) / x;
  }

  real_type Cosc_DDD( real_type const x )
  {
    real_type const x2{ x * x };
    if ( abs( x ) < 0.02 ) return -( 1 - ( x2 / 3 ) * ( 1 - ( x2 / 16 ) * ( 1 - ( 2.0 / 75.0 ) * x2 ) ) ) / 4.0;
    return ( ( 6 / x2 - 1 ) * sin( x ) + ( ( 6 / x2 - 3 ) * cos( x ) - 6 / x2 ) / x ) / x;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  /*
  // atan(x)/x
  */
  real_type Atanc( real_type const x )
  {
    if ( abs( x ) < 0.03 )
    {
      real_type const x2{ x * x };
      return 1 -
             x2 * ( ( 1. / 3. ) - x2 * ( ( 1. / 5. ) - x2 * ( ( 1. / 7. ) - x2 * ( ( 1. / 9. ) - ( x2 / 11 ) ) ) ) );
    }
    return atan( x ) / x;
  }

  /*
  // The closed forms of the derivatives of atan(x)/x suffer from cancellation (absolute error ~ eps/x^2 for
  // Atanc_D/Atanc_DD, ~ eps/x^3 for Atanc_DDD), so that near the origin the Taylor series
  //
  //   atan(x)/x = sum_{n>=0} (-1)^n x^(2n)/(2n+1)
  //
  // differentiated term by term is used: the terms decrease like x^(2n) and the sum is stopped when
  // the next terms are below the rounding level.
  */
  real_type Atanc_D( real_type const x )
  {
    if ( abs( x ) < 0.5 )
    {
      // x * sum_{n>=1} (-1)^n 2n/(2n+1) x^(2n-2)
      real_type const x2{ x * x };
      real_type       sum{ 0 };
      real_type       p{ 1 };  // x^(2n-2)
      real_type       sg{ -1 };
      for ( int n = 1; n < 200; ++n )
      {
        real_type const t{ sg * ( ( 2.0 * n ) / ( 2.0 * n + 1 ) ) * p };
        sum += t;
        if ( abs( t ) <= 1e-18 * abs( sum ) ) break;
        p *= x2;
        sg = -sg;
      }
      return x * sum;
    }
    real_type const x2{ x * x };
    return ( 1 / ( 1 + x2 ) - atan( x ) / x ) / x;
  }

  real_type Atanc_DD( real_type const x )
  {
    if ( abs( x ) < 0.6 )
    {
      // sum_{n>=1} (-1)^n 2n(2n-1)/(2n+1) x^(2n-2)
      real_type const x2{ x * x };
      real_type       sum{ 0 };
      real_type       p{ 1 };  // x^(2n-2)
      real_type       sg{ -1 };
      for ( int n = 1; n < 200; ++n )
      {
        real_type const t{ sg * ( ( 2.0 * n * ( 2.0 * n - 1 ) ) / ( 2.0 * n + 1 ) ) * p };
        sum += t;
        if ( abs( t ) <= 1e-18 * abs( sum ) ) break;
        p *= x2;
        sg = -sg;
      }
      return sum;
    }
    real_type const x2{ x * x };
    return ( 2 * atan( x ) / x - ( 4 * x2 + 2 ) / power2( 1 + x2 ) ) / x2;
  }

  real_type Atanc_DDD( real_type const x )
  {
    if ( abs( x ) < 0.7 )
    {
      // x * sum_{n>=2} (-1)^n 2n(2n-1)(2n-2)/(2n+1) x^(2n-4)
      real_type const x2{ x * x };
      real_type       sum{ 0 };
      real_type       p{ 1 };  // x^(2n-4)
      real_type       sg{ 1 };
      for ( int n = 2; n < 200; ++n )
      {
        real_type const t{ sg * ( ( 2.0 * n * ( 2.0 * n - 1 ) * ( 2.0 * n - 2 ) ) / ( 2.0 * n + 1 ) ) * p };
        sum += t;
        if ( abs( t ) <= 1e-18 * abs( sum ) ) break;
        p *= x2;
        sg = -sg;
      }
      return x * sum;
    }
    real_type const x2{ x * x };
    return ( ( ( 18 * x2 + 16 ) * x2 + 6 ) / power3( x2 + 1 ) - 6 * atan( x ) / x ) / ( x2 * x );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  static real_type maxabs3( real_type const A, real_type const B, real_type const C )
  {
    real_type res{ abs( A ) };
    real_type absB{ abs( B ) };
    if ( res < absB ) res = absB;
    real_type absC = abs( C );
    if ( res < absC ) res = absC;
    return res;
  }

  //!
  //! Solve the nonlinear system
  //!
  //! \f[
  //!    A x + B y = C
  //! \f]
  //! \f[
  //!   a x^2 + b y^2 = c
  //! \f]
  //!
  //! \param[in]  A first parameter of the linear equation
  //! \param[in]  B second parameter of the linear equation
  //! \param[in]  C third parameter of the linear equation
  //! \param[in]  a first parameter of the quadratic equation
  //! \param[in]  b second parameter of the quadratic equation
  //! \param[in]  c third parameter of the quadratic equation
  //! \param[out] x \f$x\f$-coordinates of the solutions
  //! \param[out] y \f$y\f$-coordinates of the solutions
  //! \return the number of solution 0, 1 or 2
  //!
  integer solveLinearQuadratic(
    real_type A,
    real_type B,
    real_type C,
    real_type a,
    real_type b,
    real_type c,
    real_type x[],
    real_type y[] )
  {
    real_type const m1{ maxabs3( A, B, C ) };
    real_type const m2{ maxabs3( a, b, c ) };
    A /= m1;
    B /= m1;
    C /= m1;
    a /= m2;
    b /= m2;
    c /= m2;
    real_type const Ab{ A * b };
    real_type const Ba{ B * a };
    real_type const tmp{ A * Ab + B * Ba };
    real_type       disc{ tmp - ( C * C ) * a * b };
    real_type const ACb{ Ab * C };
    real_type const BCa{ Ba * C };
    if ( disc > machepsi100 )
    {
      // two solution
      disc = sqrt( disc );
      real_type const Bdisc{ B * disc };
      real_type const Adisc{ A * disc };
      x[0] = ( ACb - Bdisc ) / tmp;
      x[1] = ( ACb + Bdisc ) / tmp;
      y[0] = ( BCa + Adisc ) / tmp;
      y[1] = ( BCa - Adisc ) / tmp;
      return 2;
    }
    if ( disc > -machepsi100 )
    {
      // one solution
      x[0] = ACb / tmp;
      y[0] = BCa / tmp;
      return 1;
    }
    return 0;  // no solution
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  //!
  //! Solve the nonlinear system
  //!
  //! \f[
  //!   A x + B y = C
  //! \f]
  //! \f[
  //!   x^2 + y^2 = 1
  //! \f]
  //!
  //! \param[in]  A first parameter of the linear equation
  //! \param[in]  B second parameter of the linear equation
  //! \param[in]  C third parameter of the linear equation
  //! \param[out] x \f$ x \f$-coordinates of the solutions
  //! \param[out] y \f$ y \f$-coordinates of the solutions
  //! \return the number of solution 0, 1 or 2
  //!
  integer solveLinearQuadratic2( real_type A, real_type B, real_type C, real_type x[], real_type y[] )
  {
    real_type const m{ maxabs3( A, B, C ) };
    A /= m;
    B /= m;
    C /= m;
    real_type const tmp{ A * A + B * B };
    real_type       disc{ tmp - ( C * C ) };
    real_type const AC{ A * C };
    real_type const BC{ B * C };
    if ( disc > machepsi100 )
    {
      // two solution
      disc = sqrt( disc );
      real_type const Bdisc{ B * disc };
      real_type const Adisc{ A * disc };
      x[0] = ( AC - Bdisc ) / tmp;
      x[1] = ( AC + Bdisc ) / tmp;
      y[0] = ( BC + Adisc ) / tmp;
      y[1] = ( BC - Adisc ) / tmp;
      return 2;
    }
    if ( disc > -machepsi100 )
    {
      // one solution
      x[0] = AC / tmp;
      y[0] = BC / tmp;
      return 1;
    }
    return 0;  // no solution
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  static integer solveNLsysCircleCircle(
    real_type const kA,
    real_type const T,
    real_type const Tx,
    real_type const Ty,
    real_type const kB,
    real_type       x[2],
    real_type       y[2] )
  {
    real_type const                  Tx2{ Tx * Tx };
    real_type const                  Ty2{ Ty * Ty };
    real_type const                  kB2{ kB * kB };
    real_type const                  kA2{ kA * kA };
    real_type const                  a{ ( Tx2 + Ty2 ) * kB2 / 4 + Tx * kA * kB + kA2 };
    real_type const                  b{ ( Tx * kB + 2 * kA ) * T - Ty2 };
    real_type const                  c{ T * T };
    PolynomialRoots::Quadratic const qsolve( a, b, c );
    if ( qsolve.complex_root() ) return 0;
    real_type const z[2]{ qsolve.real_root0(), qsolve.real_root1() };
    integer         nint{ 0 };
    for ( integer i{ 0 }; i < qsolve.num_roots(); ++i )
    {
      real_type tmp{ z[i] * ( 4 - kB2 * z[i] ) };
      if ( tmp < 0 ) continue;
      real_type const xx{ kB * z[i] / 2 };
      real_type       yy{ sqrt( tmp ) / 2 };
      tmp = Tx * xx + kA * z[i] + T;
      if ( abs( tmp - Ty * yy ) < abs( tmp + Ty * yy ) ) yy = -yy;
      x[nint] = xx;
      y[nint] = yy;
      ++nint;
    }
    return nint;
  }

  //!
  //! Solve the problem
  //!
  //! \f[
  //!   \frac{\sin(kx)}{k} = y, \qquad \frac{1-\cos(kx)}{k} = x
  //! \f]
  //!
  //! smoothly for any k (zero too)
  //!
  static real_type invCoscSinc( real_type const k, real_type const x, real_type const y )
  {
    real_type s{ y }, ds;
    if ( abs( k ) > sqrtMachepsi ) s = atan2( y * k, 1 - k * x ) / k;
    integer iter{ 0 };
    do
    {
      real_type const sk{ s * k };
      ds = ( y - Sinc( sk ) * s ) * cos( sk ) / ( 1 - sin( sk ) * k * y );
      s += ds;
    } while ( abs( ds ) > machepsi100 && ++iter < 5 );
    return s;
  }

  //!
  //! Intersect the parametric arc
  //!
  //! \f[ x = x_1+\frac{\sin(\kappa_1 s+\theta_1)-sin(\theta_1)}{\kappa_1} \f]
  //! \f[ y = y_1+\frac{\cos(\theta_1)-\cos(\kappa_1 s+\theta_1)}{\kappa_1} \f]
  //!
  //! with the parametric arc
  //! \f[ x = x_2+\frac{\sin(\kappa_2 s+\theta_2)-sin(\theta_2)}{\kappa_2} \f]
  //! \f[ y = y_2+\frac{\cos(\theta_2)-\cos(\kappa_2 s+\theta_2)}{\kappa_2} \f]
  //!
  //! \param[in]  x1     x-origin of the first arc
  //! \param[in]  y1     y-origin of the first arc
  //! \param[in]  theta1 initial angle of the first arc
  //! \param[in]  kappa1 curvature of the first arc
  //! \param[in]  x2     x-origin of the second arc
  //! \param[in]  y2     y-origin of the second arc
  //! \param[in]  theta2 initial angle of the second arc
  //! \param[in]  kappa2 curvature of the second arc
  //! \param[out] s1     parameter2 of intersection for the first circle arc
  //! \param[out] s2     parameter2 of intersection for the second circle arc
  //!
  //! \return the number of solution 0, 1 or 2
  //!
  integer intersectCircleCircle_unreduced(
    real_type const x1,
    real_type const y1,
    real_type const theta1,
    real_type const kappa1,
    real_type const x2,
    real_type const y2,
    real_type const theta2,
    real_type const kappa2,
    real_type       s1[],
    real_type       s2[] )
  {
    real_type const dx{ x2 - x1 };
    real_type const dy{ y2 - y1 };
    real_type const L2{ dx * dx + dy * dy };
    real_type const L{ sqrt( L2 ) };
    real_type const alpha{ atan2( dy, dx ) };
    real_type const a1{ alpha - theta1 };
    real_type const a2{ alpha - theta2 };
    real_type const t12{ theta1 - theta2 };
    real_type const Sa1{ L * sin( a1 ) };
    real_type const Ca1{ L * cos( a1 ) };
    real_type const Sa2{ L * sin( a2 ) };
    real_type const Ca2{ L * cos( a2 ) };
    real_type const S12{ sin( t12 ) };
    real_type const C12{ cos( t12 ) };
    real_type const T1{ L2 * kappa2 + 2 * Sa2 };
    real_type const T2{ L2 * kappa1 - 2 * Sa1 };
    real_type       xx1[2], yy1[2], xx2[2], yy2[3];
    integer         nsol;
    if ( abs( T1 ) > abs( T2 ) )
    {
      real_type const Tx1{ -2 * ( Sa1 * kappa2 + C12 ) };
      real_type const Ty1{ -2 * ( Ca1 * kappa2 + S12 ) };
      nsol = solveNLsysCircleCircle( kappa2, T1, Tx1, Ty1, kappa1, xx1, yy1 );
      for ( integer i{ 0 }; i < nsol; ++i )
      {
        xx2[i] = C12 * xx1[i] + S12 * yy1[i] - Sa2;
        yy2[i] = C12 * yy1[i] - S12 * xx1[i] - Ca2;
      }
    }
    else
    {
      real_type const Tx2{ 2 * ( Sa2 * kappa1 - C12 ) };
      real_type const Ty2{ 2 * ( Ca2 * kappa1 + S12 ) };
      nsol = solveNLsysCircleCircle( kappa1, T2, Tx2, Ty2, kappa2, xx2, yy2 );
      for ( integer i{ 0 }; i < nsol; ++i )
      {
        xx1[i] = C12 * xx2[i] - S12 * yy2[i] + Sa1;
        yy1[i] = C12 * yy2[i] + S12 * xx2[i] + Ca1;
      }
    }
    for ( integer i{ 0 }; i < nsol; ++i )
    {
      s1[i] = invCoscSinc( kappa1, xx1[i], yy1[i] );
      s2[i] = invCoscSinc( kappa2, xx2[i], yy2[i] );
    }
    return nsol;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  integer intersectCircleCircle(
    real_type const x1,
    real_type const y1,
    real_type const theta1,
    real_type const kappa1,
    real_type const x2,
    real_type const y2,
    real_type const theta2,
    real_type const kappa2,
    real_type       s1[],
    real_type       s2[] )
  {
    integer const   nsol{ intersectCircleCircle_unreduced( x1, y1, theta1, kappa1, x2, y2, theta2, kappa2, s1, s2 ) };
    real_type const len1{ Utils::m_2pi / ( machepsi + abs( kappa1 ) ) };
    real_type const len2{ Utils::m_2pi / ( machepsi + abs( kappa2 ) ) };
    for ( integer i{ 0 }; i < nsol; ++i )
    {
      real_type ss1 = s1[i];
      real_type ss2 = s2[i];
      while ( ss1 < 0 ) ss1 += len1;
      while ( ss2 < 0 ) ss2 += len2;
      while ( ss1 > len1 ) ss1 -= len1;
      while ( ss2 > len2 ) ss2 -= len2;
      s1[i] = ss1;
      s2[i] = ss2;
    }
    return nsol;
  }

  /*\
   |  __  ____   __  _          _____ _          _
   |  \ \/ /\ \ / / | |_ ___   |_   _| |__   ___| |_ __ _
   |   \  /  \ V /  | __/ _ \    | | | '_ \ / _ \ __/ _` |
   |   /  \   | |   | || (_) |   | | | | | |  __/ || (_| |
   |  /_/\_\  |_|    \__\___/    |_| |_| |_|\___|\__\__,_|
  \*/

  //!
  //! Given a list of \f$ n \f$ points \f$ (x_i,y_i) \f$ compute
  //! the guess angles for the \f$ G^2 \f$ curve construction.
  //!
  //! \param[in]  npts      \f$n\f$
  //! \param[in]  x         \f$x\f$-coordinates of the points
  //! \param[in]  y         \f$y\f$-coordinates of the points
  //! \param[out] theta     guess angles
  //! \param[out] theta_min minimum angles at each nodes
  //! \param[out] theta_max maximum angles at each nodes
  //! \param[out] omega     angles of two consecutive points, with accumulated \f$ 2\pi \f$ angle rotation
  //! \param[out] len       distance between two consecutive poijts
  //!
  //! @html_image{node_angles.png,width=60%}
  //!
  void xy_to_guess_angle(
    integer const   npts,
    real_type const x[],
    real_type const y[],
    real_type       theta[],
    real_type       theta_min[],
    real_type       theta_max[],
    real_type       omega[],
    real_type       len[] )
  {
    //
    // Compute guess angles
    //
    integer const ne{ npts - 1 };
    integer const ne1{ npts - 2 };

    real_type dx{ x[1] - x[0] };
    real_type dy = y[1] - y[0];
    omega[0]     = atan2( dy, dx );
    len[0]       = hypot( dy, dx );
    for ( integer j{ 1 }; j < ne; ++j )
    {
      dx               = x[j + 1] - x[j];
      dy               = y[j + 1] - y[j];
      omega[j]         = atan2( dy, dx );
      len[j]           = hypot( dy, dx );
      real_type domega = omega[j] - omega[j - 1];
      domega -= round( domega / Utils::m_2pi ) * Utils::m_2pi;
      omega[j] = omega[j - 1] + domega;
    }

    real_type const dangle = 0.99 * Utils::m_pi;

    theta[0]     = omega[0];
    theta_min[0] = omega[0] - dangle;
    theta_max[0] = omega[0] + dangle;

    theta[ne]     = omega[ne1];
    theta_min[ne] = omega[ne1] - dangle;
    theta_max[ne] = omega[ne1] + dangle;

    real_type omega_L = omega[0];
    real_type len_L   = len[0];
    for ( integer j{ 1 }; j < ne; ++j )
    {
      real_type const omega_R{ omega[j] };
      real_type const len_R{ len[j] };
      theta[j] = ( omega_L / len_L + omega_R / len_R ) / ( 1 / len_L + 1 / len_R );
      if ( omega_R > omega_L )
      {
        theta_min[j] = omega_L;
        theta_max[j] = omega_R;
      }
      else
      {
        theta_min[j] = omega_R;
        theta_max[j] = omega_L;
      }
      theta_min[j] -= dangle;
      theta_max[j] += dangle;
      omega_L = omega_R;
      len_L   = len_R;
    }
  }

  /*\
   |   ____        _           ____       ____
   |  / ___|  ___ | |_   _____|___ \__  _|___ \
   |  \___ \ / _ \| \ \ / / _ \ __) \ \/ / __) |
   |   ___) | (_) | |\ V /  __// __/ >  < / __/
   |  |____/ \___/|_| \_/ \___|_____/_/\_\_____|
  \*/

  //!
  //! factorize matrix \f$ A \f$
  //!
  //! \param A 2 by 2 matrix \f$ A \f$ to be factorized
  //! \return `false` if factorization fails
  //!
  bool Solve2x2::factorize( real_type A[2][2] )
  {
    // full pivoting
    real_type Amax = abs( A[0][0] );
    real_type tmp  = abs( A[0][1] );
    integer   ij{ 0 };
    if ( tmp > Amax )
    {
      ij   = 1;
      Amax = tmp;
    }
    tmp = abs( A[1][0] );
    if ( tmp > Amax )
    {
      ij   = 2;
      Amax = tmp;
    }
    tmp = abs( A[1][1] );
    if ( tmp > Amax )
    {
      ij   = 3;
      Amax = tmp;
    }
    if ( Utils::is_zero( Amax ) ) return false;
    if ( ( ij & 0x01 ) == 0x01 )
    {
      j[0] = 1;
      j[1] = 0;
    }
    else
    {
      j[0] = 0;
      j[1] = 1;
    }
    if ( ( ij & 0x02 ) == 0x02 )
    {
      i[0] = 1;
      i[1] = 0;
    }
    else
    {
      i[0] = 0;
      i[1] = 1;
    }
    // apply factorization
    LU[0][0] = A[i[0]][j[0]];
    LU[0][1] = A[i[0]][j[1]];
    LU[1][0] = A[i[1]][j[0]];
    LU[1][1] = A[i[1]][j[1]];

    LU[1][0] /= LU[0][0];
    LU[1][1] -= LU[1][0] * LU[0][1];
    // check for singularity
    singular = abs( LU[1][1] ) < epsi;
    return true;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Solve the linear system \f$ Ax=b \f$ with
  //! \f$ A \f$ stored amd facted with a previous call
  //! of method ``factorize``.
  //!
  //! \param[in]  b the r.h.s. of \f$ Ax=b \f$
  //! \param[out] x the solution of \f$ Ax=b \f$
  //! \return `true` if solution is found
  //!
  bool Solve2x2::solve( real_type const b[2], real_type x[2] ) const
  {
    if ( singular )
    {
      // L^+ Pb
      real_type tmp = ( b[i[0]] + LU[1][0] * b[i[1]] ) /
                      ( ( 1 + power2( LU[1][0] ) ) * ( power2( LU[0][0] ) + power2( LU[0][1] ) ) );
      x[j[0]]       = tmp * LU[0][0];
      x[j[1]]       = tmp * LU[0][1];
      // check consistency
      tmp = ( LU[0][0] * x[j[0]] + LU[0][1] * x[j[1]] );
      return hypot( b[i[0]] - tmp, b[i[1]] + tmp * LU[1][0] ) < hypot( b[0], b[1] ) * epsi;
    }
    // non singular
    // L^(-1) Pb
    x[j[0]] = b[i[0]];
    x[j[1]] = b[i[1]] - LU[1][0] * x[j[0]];
    // U^(-1) x
    x[j[1]] /= LU[1][1];
    x[j[0]] = ( x[j[0]] - LU[0][1] * x[j[1]] ) / LU[0][0];
    return FP_INFINITE != fpclassify( x[0] ) && FP_NAN != fpclassify( x[0] ) && FP_INFINITE != fpclassify( x[1] ) &&
           FP_NAN != fpclassify( x[1] );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  integer is_counter_clockwise( real_type const P1[], real_type const P2[], real_type const P3[] )
  {
    real_type const dx1{ P2[0] - P1[0] };
    real_type const dy1{ P2[1] - P1[1] };
    real_type const dx2{ P3[0] - P1[0] };
    real_type const dy2{ P3[1] - P1[1] };
    real_type const tol{ machepsi10 * ( hypot( dx1, dy1 ) * hypot( dx2, dy2 ) ) };
    real_type const det{ dx1 * dy2 - dy1 * dx2 };
    if ( det > tol ) return 1;
    if ( det < -tol ) return -1;
    return 0;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type projectPointOnCircleArc(
    real_type const x0,
    real_type const y0,
    real_type const c0,
    real_type const s0,
    real_type const k,
    real_type const L,
    real_type const qx,
    real_type const qy )
  {
    real_type const dx  = x0 - qx;
    real_type const dy  = y0 - qy;
    real_type const a0  = c0 * dy - s0 * dx;
    real_type const b0  = s0 * dy + c0 * dx;
    real_type       tmp = a0 * k;

    if ( 1 + 2 * tmp > 0 )
    {
      tmp = b0 / ( 1 + tmp );
      tmp *= -Atanc( tmp * k );  // lunghezza

      if ( tmp < 0 )
      {
        real_type absk = abs( k );
        // if 2*pi*R + tmp <= L add 2*pi*R  to the solution
        if ( Utils::m_2pi <= absk * ( L - tmp ) ) tmp += Utils::m_2pi / absk;
      }

      return tmp;
    }
    real_type om = atan2( b0, a0 + 1 / k );
    if ( k < 0 ) om += Utils::m_pi;
    real_type       ss{ -om / k };
    real_type const t{ Utils::m_2pi / abs( k ) };
    if ( ss < 0 )
      ss += t;
    else if ( ss > t )
      ss -= t;
    return ss;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -


  real_type projectPointOnCircle(
    real_type const x0,
    real_type const y0,
    real_type const theta0,
    real_type const k,
    real_type const qx,
    real_type const qy )
  {
    real_type const dx{ x0 - qx };
    real_type const dy{ y0 - qy };
    real_type const c0{ cos( theta0 ) };
    real_type const s0{ sin( theta0 ) };
    real_type const a0{ c0 * dy - s0 * dx };
    real_type const b0{ s0 * dy + c0 * dx };
    real_type       tmp{ a0 * k };

    if ( 1 + 2 * tmp > 0 )
    {
      tmp = b0 / ( 1 + tmp );
      tmp *= -Atanc( tmp * k );  // lunghezza
      return tmp;
    }
    real_type om = atan2( b0, a0 + 1 / k );
    if ( k < 0 )
    {
      if ( om < 0 )
        om += Utils::m_pi;
      else
        om -= Utils::m_pi;
    }
    return -om / k;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  integer is_point_in_triangle(
    real_type const point[],
    real_type const P1[],
    real_type const P2[],
    real_type const P3[] )
  {
    integer const d{ is_counter_clockwise( P1, P2, P3 ) };
    integer       a{ is_counter_clockwise( P1, P2, point ) };
    integer       b{ is_counter_clockwise( P2, P3, point ) };
    integer       c = is_counter_clockwise( P3, P1, point );
    if ( d < 0 )
    {
      a = -a;
      b = -b;
      c = -c;
    }
    if ( a < 0 ) return -1;
    if ( b < 0 ) return -1;
    if ( c < 0 ) return -1;
    if ( a + b + c == 3 ) return 1;
    return 0;
  }

  /*\
   |  ____                  ____
   | | __ )  __ _ ___  ___ / ___|   _ _ ____   _____
   | |  _ \ / _` / __|/ _ \ |  | | | | '__\ \ / / _ \
   | | |_) | (_| \__ \  __/ |__| |_| | |   \ V /  __/
   | |____/ \__,_|___/\___|\____\__,_|_|    \_/ \___|
  \*/

  /*\
   |  _____                   _   _   _
   | |_   _|   __ _ _ __   __| | | \ | |
   |   | |    / _` | '_ \ / _` | |  \| |
   |   | |   | (_| | | | | (_| | | |\  |
   |   |_|    \__,_|_| |_|\__,_| |_| \_|
  \*/

  real_type BaseCurve::tx( real_type const s ) const
  { return cos( theta( s ) ); }

  real_type BaseCurve::tx_D( real_type const s ) const
  { return -sin( theta( s ) ) * theta_D( s ); }

  real_type BaseCurve::tx_DD( real_type const s ) const
  {
    real_type const th{ theta( s ) };
    real_type const th_D{ theta_D( s ) };
    real_type const th_DD{ theta_DD( s ) };
    real_type const C{ cos( th ) };
    real_type const S{ sin( th ) };
    return -( th_DD * S + ( th_D * th_D ) * C );
  }

  real_type BaseCurve::tx_DDD( real_type const s ) const
  {
    real_type const th{ theta( s ) };
    real_type const th_D{ theta_D( s ) };
    real_type const th_DD{ theta_DD( s ) };
    real_type const th_DDD{ theta_DDD( s ) };
    real_type const C{ cos( th ) };
    real_type const S{ sin( th ) };
    return ( th_D * th_D * th_D - th_DDD ) * S - 3 * th_DD * th_D * C;
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  real_type BaseCurve::ty( real_type const s ) const
  { return sin( theta( s ) ); }

  real_type BaseCurve::ty_D( real_type const s ) const
  { return cos( theta( s ) ) * theta_D( s ); }

  real_type BaseCurve::ty_DD( real_type const s ) const
  {
    real_type const th{ theta( s ) };
    real_type const th_D{ theta_D( s ) };
    real_type const th_DD{ theta_DD( s ) };
    real_type const C{ cos( th ) };
    real_type const S{ sin( th ) };
    return th_DD * C - ( th_D * th_D ) * S;
  }

  real_type BaseCurve::ty_DDD( real_type const s ) const
  {
    real_type const th{ theta( s ) };
    real_type const th_D{ theta_D( s ) };
    real_type const th_DD{ theta_DD( s ) };
    real_type const th_DDD{ theta_DDD( s ) };
    real_type const C{ cos( th ) };
    real_type const S{ sin( th ) };
    return ( th_DDD - th_D * th_D * th_D ) * C - 3 * ( th_DD * th_D ) * S;
  }

  /*\
   |         __  __          _
   |   ___  / _|/ _|___  ___| |_
   |  / _ \| |_| |_/ __|/ _ \ __|
   | | (_) |  _|  _\__ \  __/ |_
   |  \___/|_| |_| |___/\___|\__|
  \*/

  real_type BaseCurve::X_ISO( real_type const s, real_type const offs ) const
  { return X( s ) + offs * nx_ISO( s ); }

  real_type BaseCurve::Y_ISO( real_type const s, real_type const offs ) const
  { return Y( s ) + offs * ny_ISO( s ); }

  real_type BaseCurve::X_ISO_D( real_type const s, real_type const offs ) const
  { return X_D( s ) + offs * nx_ISO_D( s ); }

  real_type BaseCurve::Y_ISO_D( real_type const s, real_type const offs ) const
  { return Y_D( s ) + offs * ny_ISO_D( s ); }

  real_type BaseCurve::X_ISO_DD( real_type const s, real_type const offs ) const
  { return X_DD( s ) + offs * nx_ISO_DD( s ); }

  real_type BaseCurve::Y_ISO_DD( real_type const s, real_type const offs ) const
  { return Y_DD( s ) + offs * ny_ISO_DD( s ); }

  real_type BaseCurve::X_ISO_DDD( real_type const s, real_type const offs ) const
  { return X_DDD( s ) + offs * nx_ISO_DDD( s ); }

  real_type BaseCurve::Y_ISO_DDD( real_type const s, real_type const offs ) const
  { return Y_DDD( s ) + offs * ny_ISO_DDD( s ); }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  void BaseCurve::eval_ISO( real_type const s, real_type const offs, real_type & x, real_type & y ) const
  {
    real_type nx, ny;
    nor_ISO( s, nx, ny );
    eval( s, x, y );
    x += offs * nx;
    y += offs * ny;
  }

  void BaseCurve::eval_ISO_D( real_type const s, real_type const offs, real_type & x_D, real_type & y_D ) const
  {
    real_type nx_D, ny_D;
    nor_ISO_D( s, nx_D, ny_D );
    eval_D( s, x_D, y_D );
    x_D += offs * nx_D;
    y_D += offs * ny_D;
  }

  void BaseCurve::eval_ISO_DD( real_type const s, real_type const offs, real_type & x_DD, real_type & y_DD ) const
  {
    real_type nx_DD, ny_DD;
    nor_ISO_DD( s, nx_DD, ny_DD );
    eval_DD( s, x_DD, y_DD );
    x_DD += offs * nx_DD;
    y_DD += offs * ny_DD;
  }

  void BaseCurve::eval_ISO_DDD( real_type const s, real_type const offs, real_type & x_DDD, real_type & y_DDD ) const
  {
    real_type nx_DDD, ny_DDD;
    nor_ISO_DDD( s, nx_DDD, ny_DDD );
    eval_DDD( s, x_DDD, y_DDD );
    x_DDD += offs * nx_DDD;
    y_DDD += offs * ny_DDD;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

}  // namespace G2lib

// EOF: G2lib.cc
