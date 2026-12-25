/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  Copyright (C) 2026                                                      |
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

//
// Regression tests for the primitives (Fresnel, ClothoidCurve, CircleArc, LineSegment,
// G2lib helpers, curve promotion).  Every check is compared with an INDEPENDENT reference:
// composite Gauss-Legendre quadrature in long double, analytic formulas, finite differences
// or brute force sampling.  Where long double is only double (e.g. arm64 macOS, MSVC) the
// quadrature is good to ~1e-14 only: the tight checks of the Fresnel moments use instead the
// 45-digit table in fresnel_moments_ref.hxx.  The program prints what is checked and returns a non-zero exit
// status if any check fails (so that ctest catches it).
//

#include "Clothoids.hh"
#include "Clothoids_fmt.hh"
#include "Utils.hh"

#include "fresnel_moments_ref.hxx"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <functional>
#include <string>
#include <string_view>
#include <vector>

using namespace std;
using namespace G2lib;

// ============================================================================
// check machinery
// ============================================================================

static int g_checks{ 0 };
static int g_failed{ 0 };

static void check( bool const ok, string const & what )
{
  ++g_checks;
  if ( !ok ) ++g_failed;
  fmt::print( "  [{}] {}\n", ok ? "PASS" : "FAIL", what );
}

// compare with absolute tolerance tol (NaN never passes)
static void check_close( double const val, double const ref, double const tol, string const & what )
{
  bool const ok{ std::abs( val - ref ) <= tol };  // false if NaN
  ++g_checks;
  if ( !ok ) ++g_failed;
  fmt::print( "  [{}] {}: value = {:.15g} reference = {:.15g} |err| = {:.2e} (tol {:.1e})\n",
              ok ? "PASS" : "FAIL", what, val, ref, std::abs( val - ref ), tol );
}

static void section( string const & title )
{ fmt::print( "\n=== {} ===\n", title ); }

// ============================================================================
// long double reference quadrature (composite 5 points Gauss-Legendre)
// ============================================================================

template <class F>
static long double gauss_legendre( F && f, long double const a, long double const b, int const N )
{
  static long double const g[5]{
    -0.906179845938663992797626878299L,
    -0.538469310105683091036314420700L,
    0.0L,
    0.538469310105683091036314420700L,
    0.906179845938663992797626878299L };
  static long double const w[5]{
    0.236926885056189087514264040720L,
    0.478628670499366468041291514836L,
    0.568888888888888888888888888889L,
    0.478628670499366468041291514836L,
    0.236926885056189087514264040720L };
  long double const h{ ( b - a ) / N };
  long double       sum{ 0 };
  for ( int i = 0; i < N; ++i )
  {
    long double const lo{ a + i * h };
    for ( int j = 0; j < 5; ++j ) sum += w[j] * f( lo + h / 2 * ( 1 + g[j] ) );
  }
  return sum * h / 2;
}

// clothoid position: x0 + int_0^s cos(th0 + k0 t + dk t^2/2) dt, same for y
static void clothoid_ref( double const th0, double const k0, double const dk, double const s, long double & X, long double & Y )
{
  int const N{ 200 + static_cast<int>( 4 * ( std::abs( k0 * s ) + std::abs( dk ) * s * s ) ) };
  auto      th = [&]( long double t ) { return th0 + k0 * t + dk * t * t / 2; };
  X            = gauss_legendre( [&]( long double t ) { return cosl( th( t ) ); }, 0, s, N );
  Y            = gauss_legendre( [&]( long double t ) { return sinl( th( t ) ); }, 0, s, N );
}

// moments int_0^1 t^k cos/sin( a t^2/2 + b t + c ) dt
static void moments_ref( long double const a, long double const b, long double const c, int const nk, long double X[], long double Y[] )
{
  int const N{ 40 + static_cast<int>( 4 * ( fabsl( a ) + fabsl( b ) ) ) };
  for ( int k = 0; k < nk; ++k )
  {
    X[k] = gauss_legendre( [&]( long double t ) { return powl( t, k ) * cosl( a * t * t / 2 + b * t + c ); }, 0, 1, N );
    Y[k] = gauss_legendre( [&]( long double t ) { return powl( t, k ) * sinl( a * t * t / 2 + b * t + c ); }, 0, 1, N );
  }
}

// ============================================================================
// 1. Fresnel moments for negative b, a ~ 0, series branch
// ============================================================================

static void test_fresnel()
{
  section( "1. Fresnel: generalized integrals (negative b, a ~ 0, series branch)" );

  // the repro: k0 = -1, dk = 5e-7, L = 100  (b = k0*s = -100, a = dk*s^2 = 5e-3 < 0.01)
  for ( double sgn : { -1.0, 1.0 } )
  {
    ClothoidCurve C( 0, 0, 0, sgn * 1.0, -sgn * 5e-7, 100, "c" );
    long double   X, Y;
    clothoid_ref( 0, sgn * 1.0, -sgn * 5e-7, 100, X, Y );
    check_close( C.X( 100 ), static_cast<double>( X ), 1e-11, fmt::format( "X(100) k0={:+g} dk={:+g}", sgn, -sgn * 5e-7 ) );
    check_close( C.Y( 100 ), static_cast<double>( Y ), 1e-11, fmt::format( "Y(100) k0={:+g} dk={:+g}", sgn, -sgn * 5e-7 ) );
  }

  // all moments k = 0..4 (the ones used for derivatives/offsets), |a| < 0.01 (series branch)
  double       worst{ 0 };
  int          ncase{ 0 };
  double const as[]{ 0, 1e-12, 1e-6, 1e-3, 0.005, -0.0099, 0.0099 };
  double const bs[]{ 0, 1e-8, 1e-3, 0.3, 1, 2.5, 5, 10, 20, 30, 42.5, 44, 50, 100, 150, 300, 1000, 1e5 };
  for ( double a : as )
    for ( double sgn : { 1.0, -1.0 } )
      for ( double b0 : bs )
      {
        double const b{ sgn * b0 };
        double const c{ 0.7 };
        real_type    X[5], Y[5];
        GeneralizedFresnelCS( 5, a, b, c, X, Y );
        long double RX[5], RY[5];
        moments_ref( a, b, c, 5, RX, RY );
        for ( int k = 0; k < 5; ++k )
        {
          double e{ std::max( std::abs( static_cast<double>( X[k] - RX[k] ) ), std::abs( static_cast<double>( Y[k] - RY[k] ) ) ) };
          if ( !std::isfinite( X[k] ) || !std::isfinite( Y[k] ) ) e = 1e300;
          worst = std::max( worst, e );
        }
        ++ncase;
      }
  check( worst < 1e-12, fmt::format( "GeneralizedFresnelCS(nk=5): {} cases (|a|<0.01, b in +-[0,1e5]) max error {:.2e} < 1e-12", ncase, worst ) );

  // scalar version
  worst = 0;
  for ( double a : as )
    for ( double sgn : { 1.0, -1.0 } )
      for ( double b0 : { 0.3, 5.0, 20.0, 100.0 } )
      {
        double const b{ sgn * b0 };
        real_type    C, S;
        GeneralizedFresnelCS( a, b, 0.7, C, S );
        long double RX[1], RY[1];
        moments_ref( a, b, 0.7, 1, RX, RY );
        worst = std::max( worst, std::max( std::abs( static_cast<double>( C - RX[0] ) ), std::abs( static_cast<double>( S - RY[0] ) ) ) );
      }
  check( worst < 1e-12, fmt::format( "GeneralizedFresnelCS(scalar) max error {:.2e} < 1e-12", worst ) );

  // moments k = 1..4 for |a| >= 0.01: the |a| >= 0.01 branch lost accuracy like eps*(|b|/|a|)^k
  // (k=4, a=0.01, b=3: ~1e-5; a=1, b=100: ~1e-8; a=10, b=1000: ~3e-9)
  worst = 0;
  ncase = 0;
  for ( double const a0 : { 0.01, 0.0178, 0.1, 0.5, 1.0, 3.0, 5.0, 9.99, 10.0, 20.0, 50.0, 100.0 } )
    for ( double const sa : { 1.0, -1.0 } )
      for ( double const b0 : { 0.0, 0.5, 3.0, 10.0, 30.0, 100.0, 1000.0 } )
        for ( double const sb : { 1.0, -1.0 } )
        {
          double const a{ sa * a0 };
          double const b{ sb * b0 };
          real_type X[5], Y[5];
          GeneralizedFresnelCS( 5, a, b, 0.7, X, Y );
          long double RX[5], RY[5];
          moments_ref( a, b, 0.7, 5, RX, RY );
          for ( int k = 0; k < 5; ++k )
          {
            double e{ std::max( std::abs( static_cast<double>( X[k] - RX[k] ) ), std::abs( static_cast<double>( Y[k] - RY[k] ) ) ) };
            if ( !std::isfinite( X[k] ) || !std::isfinite( Y[k] ) ) e = 1e300;
            worst = std::max( worst, e );
          }
          ++ncase;
        }
  check( worst < 1e-13, fmt::format( "GeneralizedFresnelCS(nk=5): {} cases (|a| in [0.01,100]) max error {:.2e} < 1e-13", ncase, worst ) );
}

// ============================================================================
// 1b. Fresnel moments against the 45-digit table (one group per correction)
// ============================================================================

static void test_fresnel_table()
{
  section( "1b. Fresnel: generalized moments against a 45-digit reference" );

  constexpr double tol{ 4e-15 };  // absolute; the moments are bounded by 1/(k+1)
  // nk = 1 and scalar use evalXYaLarge from |a| >= 1 (faster): there X_0, Y_0 lose ~eps*|b|
  auto tol_x0 = [&]( FresnelMomentRef const & r ) { return std::abs( r.a ) < 1 ? tol : tol + 4e-16 * std::abs( r.b ); };

  struct Group
  {
    char const * id;
    char const * what;
  };
  Group const groups[]{
    { "T1", "evalXYazero, forward/backward recurrence switch at |b| (a = 0, and nkk up to 87)" },
    { "T2", "series in a with order chosen from |a|, |a| in [0.01,10)" },
    { "T3", "scalar and nk = 1, |a| in [0.01,10) (old error up to 1e-11 for |a| < 1)" },
    { "T4", "|a| >= 10, |b| > |a|: interval splitting (old error up to 3e-9)" },
    { "T5", "|a| >= 10, |b| <= |a|: evalXYaLarge" },
    { "T6", "points across the switches |a| = 10 and |b| = |a|" },
    { "T7", "small |b|: Y_0 = 2 sin(b/2)^2/b instead of (1-cos b)/b" },
    { "T8", "|a| > 16384, |b| > |a|: splitting beyond 64 pieces (formerly evalXYaLarge, X_4 off by 1e4 times its size)" } };

  // error of nk = 5, nk = 1 and scalar against the table (nk = 1 and scalar measured in units of
  // their tolerance), and spread of X_0, Y_0 among the three
  double spread_1s{ 0 };  // scalar against nk = 1: same algorithm
  double spread_15{ 0 };  // nk = 1 against nk = 5, in units of tol_x0
  for ( Group const & g : groups )
  {
    double e5{ 0 }, e1{ 0 }, es{ 0 };
    int    n{ 0 };
    for ( FresnelMomentRef const & r : fresnel_moment_ref )
    {
      if ( std::string_view( r.group ) != g.id ) continue;
      real_type X[5], Y[5], X1, Y1, Xs, Ys;
      GeneralizedFresnelCS( 5, r.a, r.b, 0, X, Y );
      GeneralizedFresnelCS( 1, r.a, r.b, 0, &X1, &Y1 );
      GeneralizedFresnelCS( r.a, r.b, 0, Xs, Ys );
      auto err = []( double v, double ref ) { return std::isfinite( v ) ? std::abs( v - ref ) : 1e300; };
      for ( int k = 0; k < 5; ++k ) e5 = std::max( { e5, err( X[k], r.X[k] ), err( Y[k], r.Y[k] ) } );
      double const tx{ tol_x0( r ) };
      e1        = std::max( { e1, err( X1, r.X[0] ) / tx, err( Y1, r.Y[0] ) / tx } );
      es        = std::max( { es, err( Xs, r.X[0] ) / tx, err( Ys, r.Y[0] ) / tx } );
      spread_1s = std::max( { spread_1s, err( Xs, X1 ), err( Ys, Y1 ) } );
      spread_15 = std::max( { spread_15, err( X1, X[0] ) / ( 2 * tx ), err( Y1, Y[0] ) / ( 2 * tx ) } );
      ++n;
    }
    check( n > 0 && e5 <= tol, fmt::format( "{} {}: {} cases, nk=5 max error {:.2e} <= {:.0e}", g.id, g.what, n, e5, tol ) );
    check( n > 0 && e1 <= 1 && es <= 1,
           fmt::format( "{} same cases, nk=1 and scalar max error {:.2f}, {:.2f} times their tolerance (<= 1)", g.id, e1, es ) );
  }

  // scalar and nk = 1 are the same algorithm; nk = 1 and nk = 5 may differ (by their errors) only
  // for |a| in [1,10) (build_G1 and G2solve3arc mix them inside the same Newton iteration)
  check( spread_1s == 0, fmt::format( "X_0,Y_0 scalar == nk=1: max difference {:.2e}", spread_1s ) );
  check( spread_15 <= 1, fmt::format( "X_0,Y_0 nk=1 against nk=5: max difference {:.2f} times the sum of their tolerances (<= 1)", spread_15 ) );

  // continuity across the switches: between adjacent doubles the moments may change only by
  // |da|/(2(k+3)) + |db|/(k+2) (bounds of their derivatives); what exceeds it must be rounding
  {
    double jump{ 0 };
    auto   J = [&]( double a0, double b0, double a1, double b1 ) {
      real_type X0[5], Y0[5], X1[5], Y1[5];
      GeneralizedFresnelCS( 5, a0, b0, 0.3, X0, Y0 );
      GeneralizedFresnelCS( 5, a1, b1, 0.3, X1, Y1 );
      for ( int k = 0; k < 5; ++k )
      {
        double const allowed{ std::abs( a1 - a0 ) / ( 2 * ( k + 3 ) ) + std::abs( b1 - b0 ) / ( k + 2 ) };
        jump = std::max( { jump, std::abs( X0[k] - X1[k] ) - allowed, std::abs( Y0[k] - Y1[k] ) - allowed } );
      }
    };
    for ( double const s : { 1.0, -1.0 } )
      for ( double const b : { 0.0, 3.0, 9.99, 50.0, 1000.0 } )
      {
        J( s * std::nextafter( 10.0, 0.0 ), b, s * 10.0, b );  // series <-> evalXYaLarge or splitting
        J( s * std::nextafter( 10.0, 0.0 ), -b, s * 10.0, -b );
      }
    for ( double const a : { 10.0, 20.0, 300.0, -40.0 } )
      for ( double const s : { 1.0, -1.0 } )
        J( a, s * std::abs( a ), a, s * std::nextafter( std::abs( a ), 1e9 ) );  // evalXYaLarge <-> splitting
    check( jump <= 4e-15,
           fmt::format( "jump across |a| = 10 and |b| = |a| (adjacent doubles, beyond the change of the moments): {:.2e} <= 4e-15", jump ) );
  }

  // Y_0 for a = 0 and small |b|: (1-cos b)/b had a relative error ~eps/|b| (1.6e-11 at b = 1e-3).
  // Reference: the series sum_{n>=1} (-1)^(n+1) b^(2n-1)/(2n)!, X_0 likewise with b^(2n)/(2n+1)!
  {
    double worst{ 0 };
    for ( double const b : { 1e-3, -1e-3, 2e-3, 5e-3, 1e-2, -3e-2, 0.05, 0.1 } )
    {
      double ry{ 0 }, rx{ 0 }, ty{ b / 2 }, tx{ 1 };
      for ( int n = 1; n < 15; ++n )
      {
        ry += ty;
        rx += tx;
        ty *= -b * b / ( ( 2 * n + 1 ) * ( 2 * n + 2 ) );
        tx *= -b * b / ( ( 2 * n ) * ( 2 * n + 1 ) );
      }
      real_type X[5], Y[5], C, S;
      GeneralizedFresnelCS( 5, 0, b, 0, X, Y );
      GeneralizedFresnelCS( 0, b, 0, C, S );
      worst = std::max( { worst, std::abs( X[0] - rx ) / std::abs( rx ), std::abs( Y[0] - ry ) / std::abs( ry ),
                          std::abs( C - rx ) / std::abs( rx ), std::abs( S - ry ) / std::abs( ry ) } );
    }
    check( worst <= 4e-16, fmt::format( "a = 0, |b| in [1e-3,0.1]: X_0, Y_0 max relative error {:.2e} <= 4e-16", worst ) );
  }

  // overflow: b*b in evalXYaLarge and x*x in FresnelCS
  {
    // X_0, Y_0 only: the moments k >= 1 use t^k with t ~ sqrt(|a|) in FresnelCS(nk,t), which
    // overflows for |a| >~ 1e200 (not handled)
    real_type X0, Y0, Cs, Ss;
    GeneralizedFresnelCS( 1, 1e300, 1e200, 0, &X0, &Y0 );
    GeneralizedFresnelCS( 1e300, 1e200, 0, Cs, Ss );
    // |X_0 + i Y_0| = O(1/sqrt(|a|)): tiny here
    check( std::isfinite( X0 ) && std::isfinite( Y0 ) && std::abs( X0 ) < 1e-140 && std::abs( Y0 ) < 1e-140 && Cs == X0 && Ss == Y0,
           fmt::format( "GeneralizedFresnelCS(a=1e300, b=1e200), nk=1 and scalar: finite and tiny, X_0 = {:.3e}, Y_0 = {:.3e}", X0, Y0 ) );
    real_type C, S, Cm, Sm, C1, S1;
    FresnelCS( 1e160, C, S );
    FresnelCS( -1e160, Cm, Sm );
    FresnelCS( 1e149, C1, S1 );
    check( C == 0.5 && S == 0.5 && Cm == -0.5 && Sm == -0.5 && std::abs( C1 - 0.5 ) < 1e-15 && std::abs( S1 - 0.5 ) < 1e-15,
           fmt::format( "FresnelCS(+-1e160) = +-(1/2, 1/2), FresnelCS(1e149) = ({}, {})", C1, S1 ) );
  }

  // nk = 1 and scalar switch from the series to evalXYaLarge at |a| = 1
  {
    double jump{ 0 };
    for ( double const s : { 1.0, -1.0 } )
      for ( double const b : { 0.0, 0.5, 3.0, -3.0, 30.0, -100.0 } )
      {
        double const a0{ s * std::nextafter( 1.0, 0.0 ) }, a1{ s * 1.0 };
        real_type    C0, S0, C1, S1;
        GeneralizedFresnelCS( a0, b, 0.3, C0, S0 );
        GeneralizedFresnelCS( a1, b, 0.3, C1, S1 );
        double const allowed{ std::abs( a1 - a0 ) / 6 };
        jump = std::max( { jump, ( std::abs( C0 - C1 ) - allowed ) / ( 4e-15 + 4e-16 * std::abs( b ) ),
                           ( std::abs( S0 - S1 ) - allowed ) / ( 4e-15 + 4e-16 * std::abs( b ) ) } );
      }
    check( jump <= 1, fmt::format( "scalar: jump across |a| = 1 {:.2f} times the tolerance (<= 1)", jump ) );
  }

  // the series branch used to cost up to ~20 times evalXYaLarge (one Lommel series per moment);
  // printed for information only, timings depend on the machine and on the build type
  {
    real_type      X[5], Y[5], acc{ 0 };
    int const      N{ 20000 };
    auto           t0{ std::chrono::steady_clock::now() };
    for ( int i = 0; i < N; ++i )
    {
      double const a{ 0.01 + 9.98 * ( i % 997 ) / 997.0 };    // build_G1 regime: a = 2A,
      double const b{ -6.0 + 12.0 * ( i % 101 ) / 101.0 };   // b = delta - A
      GeneralizedFresnelCS( 3, ( i & 1 ) ? a : -a, b, 0.1, X, Y );
      acc += X[2];
    }
    double const ns{ std::chrono::duration<double, std::nano>( std::chrono::steady_clock::now() - t0 ).count() / N };
    fmt::print( "  [INFO] GeneralizedFresnelCS(nk=3), |a| in [0.01,10), |b| <= 6: {:.0f} ns/call (checksum {:.3f})\n", ns, acc );
    acc = 0;
    t0  = std::chrono::steady_clock::now();
    for ( int i = 0; i < N; ++i )
    {
      double const a{ 0.01 + 9.98 * ( i % 997 ) / 997.0 };
      double const b{ -6.0 + 12.0 * ( i % 101 ) / 101.0 };
      real_type    C, S;
      GeneralizedFresnelCS( ( i & 1 ) ? a : -a, b, 0.1, C, S );
      acc += C;
    }
    double const ns1{ std::chrono::duration<double, std::nano>( std::chrono::steady_clock::now() - t0 ).count() / N };
    fmt::print( "  [INFO] GeneralizedFresnelCS(scalar), |a| in [0.01,10), |b| <= 6: {:.0f} ns/call (checksum {:.3f})\n", ns1, acc );
  }
}

// ============================================================================
// 2. tangent / normal derivatives against finite differences (+ closed forms)
// ============================================================================

using Vec2 = array<double, 2>;
using Fun  = function<Vec2( double )>;

// central finite difference of a vector function
static Vec2 fd( Fun const & f, double const s, double const h )
{
  Vec2 const p{ f( s + h ) };
  Vec2 const m{ f( s - h ) };
  return { ( p[0] - m[0] ) / ( 2 * h ), ( p[1] - m[1] ) / ( 2 * h ) };
}

// check that g1 is the derivative of g0 (finite differences)
static void check_derivative( string const & what, Fun const & g0, Fun const & g1, double const s )
{
  double const h{ 1e-5 };
  Vec2 const   d{ fd( g0, s, h ) };
  Vec2 const   v{ g1( s ) };
  double const scale{ 1 + std::max( std::abs( v[0] ), std::abs( v[1] ) ) };
  double const err{ std::max( std::abs( d[0] - v[0] ), std::abs( d[1] - v[1] ) ) };
  bool const   ok{ err <= 2e-6 * scale };
  ++g_checks;
  if ( !ok ) ++g_failed;
  if ( !ok )
    fmt::print( "  [FAIL] {} s={:.3f}: accessor=({:.10g},{:.10g}) finite-difference=({:.10g},{:.10g}) err={:.2e}\n",
                what, s, v[0], v[1], d[0], d[1], err );
}

static void check_curve_derivatives( BaseCurve const & C, string const & name )
{
  int const checks_before{ g_checks };
  int const failed_before{ g_failed };
  double const L{ C.length() };
  for ( double frac : { 0.15, 0.5, 0.85 } )
  {
    double const s{ frac * L };
    // clang-format off
    Fun const P  { [&]( double t ) { real_type x, y; C.eval( t, x, y );     return Vec2{ x, y }; } };
    Fun const P1 { [&]( double t ) { real_type x, y; C.eval_D( t, x, y );   return Vec2{ x, y }; } };
    Fun const P2 { [&]( double t ) { real_type x, y; C.eval_DD( t, x, y );  return Vec2{ x, y }; } };
    Fun const P3 { [&]( double t ) { real_type x, y; C.eval_DDD( t, x, y ); return Vec2{ x, y }; } };
    Fun const T  { [&]( double t ) { real_type x, y; C.tg( t, x, y );       return Vec2{ x, y }; } };
    Fun const T1 { [&]( double t ) { real_type x, y; C.tg_D( t, x, y );     return Vec2{ x, y }; } };
    Fun const T2 { [&]( double t ) { real_type x, y; C.tg_DD( t, x, y );    return Vec2{ x, y }; } };
    Fun const T3 { [&]( double t ) { real_type x, y; C.tg_DDD( t, x, y );   return Vec2{ x, y }; } };
    Fun const Tx { [&]( double t ) { return Vec2{ C.tx( t ),     C.ty( t ) }; } };
    Fun const Tx1{ [&]( double t ) { return Vec2{ C.tx_D( t ),   C.ty_D( t ) }; } };
    Fun const Tx2{ [&]( double t ) { return Vec2{ C.tx_DD( t ),  C.ty_DD( t ) }; } };
    Fun const Tx3{ [&]( double t ) { return Vec2{ C.tx_DDD( t ), C.ty_DDD( t ) }; } };
    Fun const N  { [&]( double t ) { real_type x, y; C.nor_ISO( t, x, y );     return Vec2{ x, y }; } };
    Fun const N1 { [&]( double t ) { real_type x, y; C.nor_ISO_D( t, x, y );   return Vec2{ x, y }; } };
    Fun const N2 { [&]( double t ) { real_type x, y; C.nor_ISO_DD( t, x, y );  return Vec2{ x, y }; } };
    Fun const N3 { [&]( double t ) { real_type x, y; C.nor_ISO_DDD( t, x, y ); return Vec2{ x, y }; } };
    Fun const M  { [&]( double t ) { real_type x, y; C.nor_SAE( t, x, y );     return Vec2{ x, y }; } };
    Fun const M1 { [&]( double t ) { real_type x, y; C.nor_SAE_D( t, x, y );   return Vec2{ x, y }; } };
    Fun const M2 { [&]( double t ) { real_type x, y; C.nor_SAE_DD( t, x, y );  return Vec2{ x, y }; } };
    Fun const M3 { [&]( double t ) { real_type x, y; C.nor_SAE_DDD( t, x, y ); return Vec2{ x, y }; } };
    Fun const Nn { [&]( double t ) { return Vec2{ C.nx_ISO( t ),     C.ny_ISO( t ) }; } };
    Fun const Nn1{ [&]( double t ) { return Vec2{ C.nx_ISO_D( t ),   C.ny_ISO_D( t ) }; } };
    Fun const Nn2{ [&]( double t ) { return Vec2{ C.nx_ISO_DD( t ),  C.ny_ISO_DD( t ) }; } };
    Fun const Nn3{ [&]( double t ) { return Vec2{ C.nx_ISO_DDD( t ), C.ny_ISO_DDD( t ) }; } };
    // clang-format on

    // position derivatives chain, tangent chain, normals
    check_derivative( name + " eval -> eval_D", P, P1, s );
    check_derivative( name + " eval_D -> eval_DD", P1, P2, s );
    check_derivative( name + " eval_DD -> eval_DDD", P2, P3, s );
    check_derivative( name + " eval_D = tg", P, T, s );  // P' = t
    check_derivative( name + " tg -> tg_D", T, T1, s );
    check_derivative( name + " tg_D -> tg_DD", T1, T2, s );
    check_derivative( name + " tg_DD -> tg_DDD", T2, T3, s );
    check_derivative( name + " tx,ty -> tx_D,ty_D", Tx, Tx1, s );
    check_derivative( name + " tx_D -> tx_DD", Tx1, Tx2, s );
    check_derivative( name + " tx_DD -> tx_DDD", Tx2, Tx3, s );
    check_derivative( name + " nor_ISO -> nor_ISO_D", N, N1, s );
    check_derivative( name + " nor_ISO_D -> nor_ISO_DD", N1, N2, s );
    check_derivative( name + " nor_ISO_DD -> nor_ISO_DDD", N2, N3, s );
    check_derivative( name + " nor_SAE -> nor_SAE_D", M, M1, s );
    check_derivative( name + " nor_SAE_D -> nor_SAE_DD", M1, M2, s );
    check_derivative( name + " nor_SAE_DD -> nor_SAE_DDD", M2, M3, s );
    check_derivative( name + " nx_ISO,ny_ISO -> _D", Nn, Nn1, s );
    check_derivative( name + " nx_ISO_D -> _DD", Nn1, Nn2, s );
    check_derivative( name + " nx_ISO_DD -> _DDD", Nn2, Nn3, s );
    // the three ways of getting the same quantity must agree
    Vec2 const a{ T1( s ) }, b{ Tx1( s ) };
    check_close( a[0], b[0], 1e-14, name + " tg_D.x == tx_D" );
    check_close( a[1], b[1], 1e-14, name + " tg_D.y == ty_D" );
    Vec2 const a2{ T3( s ) }, b2{ Tx3( s ) };
    check_close( a2[0], b2[0], 1e-12, name + " tg_DDD.x == tx_DDD" );
    check_close( a2[1], b2[1], 1e-12, name + " tg_DDD.y == ty_DDD" );
    for ( double offs : { 0.0, 0.5, -0.8 } )
    {
      Fun const Q  { [&]( double t ) { real_type x, y; C.eval_ISO( t, offs, x, y );     return Vec2{ x, y }; } };
      Fun const Q1 { [&]( double t ) { real_type x, y; C.eval_ISO_D( t, offs, x, y );   return Vec2{ x, y }; } };
      Fun const Q2 { [&]( double t ) { real_type x, y; C.eval_ISO_DD( t, offs, x, y );  return Vec2{ x, y }; } };
      Fun const Q3 { [&]( double t ) { real_type x, y; C.eval_ISO_DDD( t, offs, x, y ); return Vec2{ x, y }; } };
      string const w{ fmt::format( "{} offs={:+g}", name, offs ) };
      check_derivative( w + " eval_ISO -> eval_ISO_D", Q, Q1, s );
      check_derivative( w + " eval_ISO_D -> eval_ISO_DD", Q1, Q2, s );
      check_derivative( w + " eval_ISO_DD -> eval_ISO_DDD", Q2, Q3, s );
    }
  }
  int const nchk{ g_checks - checks_before };
  int const nfail{ g_failed - failed_before };
  fmt::print( "  {} : {} derivative checks (finite differences), {} failed\n", name, nchk, nfail );
}

static void test_derivatives()
{
  section( "2/5. tangent, normal and ISO-offset derivatives vs finite differences" );

  // closed forms (hand derivation: t = (cos th, sin th), th''' = 0)
  {
    ClothoidCurve C( 0, 0, 0, 1, 0, 2, "c" );  // circle of radius 1 seen as a clothoid
    real_type     a, b;
    C.tg_D( 0, a, b );
    check_close( a, 0, 1e-15, "tg_D(0).x, k0=1" );
    check_close( b, 1, 1e-15, "tg_D(0).y, k0=1 (expected +1)" );
    ClothoidCurve D( 0, 0, 0, 0, 1, 2, "d" );  // th = s^2/2, th' = s, th'' = 1
    check_close( D.tx_DDD( 1 ), std::sin( 0.5 ) - 3 * std::cos( 0.5 ), 1e-14, "tx_DDD(1) k0=0 dk=1" );
    check_close( D.ty_DDD( 1 ), -std::cos( 0.5 ) - 3 * std::sin( 0.5 ), 1e-14, "ty_DDD(1) k0=0 dk=1" );
    D.tg_DD( 1, a, b );
    check_close( a, -std::cos( 0.5 ) - std::sin( 0.5 ), 1e-14, "tg_DD(1).x k0=0 dk=1 (== tx_DD)" );
    check_close( b, -std::sin( 0.5 ) + std::cos( 0.5 ), 1e-14, "tg_DD(1).y k0=0 dk=1 (== ty_DD)" );
    D.tg_DDD( 1, a, b );
    check_close( a, std::sin( 0.5 ) - 3 * std::cos( 0.5 ), 1e-14, "tg_DDD(1).x k0=0 dk=1" );
    check_close( b, -std::cos( 0.5 ) - 3 * std::sin( 0.5 ), 1e-14, "tg_DDD(1).y k0=0 dk=1" );
  }

  check_curve_derivatives( ClothoidCurve( 0, 0, 0.3, 0.4, 0.7, 3, "c" ), "Clothoid(0.4,0.7)" );
  check_curve_derivatives( ClothoidCurve( 0.5, -0.5, -1.0, -1.2, 0.5, 2, "c" ), "Clothoid(-1.2,0.5)" );
  check_curve_derivatives( ClothoidCurve( 0, 0, 0, 1, 0, 2, "c" ), "Clothoid(1,0)" );
  check_curve_derivatives( ClothoidCurve( 0, 0, 0, 0, 1, 2, "c" ), "Clothoid(0,1)" );
  check_curve_derivatives( CircleArc( 0.3, -0.2, 0.5, -1.3, 2.0, "a" ), "Circle(k=-1.3)" );
  check_curve_derivatives( CircleArc( 0, 0, 0, 1, 2, "a" ), "Circle(k=1)" );
  {
    LineSegment L( "l" );
    L.build_2P( 0.2, 0.1, 1.5, 2.0 );
    check_curve_derivatives( L, "Line" );
  }

  // eval_ISO_DD / eval_ISO_DDD closed form for CircleArc(0,0,0,1,L): P = (sin s, 1 - cos s), offs-curve (1-offs)(sin s, -cos s) + (0,1)
  {
    CircleArc A( 0, 0, 0, 1, 2, "a" );
    real_type x, y;
    A.eval_ISO_DD( 0, 0.5, x, y );
    check_close( x, 0.0, 1e-14, "CircleArc(k=1).eval_ISO_DD(0,0.5).x (finite differences gave 0)" );
    check_close( y, 0.5, 1e-14, "CircleArc(k=1).eval_ISO_DD(0,0.5).y (finite differences gave 0.5)" );
    double const s{ 0.8 }, offs{ 0.3 };
    A.eval_ISO_DD( s, offs, x, y );
    check_close( x, -( 1 - offs ) * std::sin( s ), 1e-14, "CircleArc(k=1).eval_ISO_DD x closed form" );
    check_close( y, ( 1 - offs ) * std::cos( s ), 1e-14, "CircleArc(k=1).eval_ISO_DD y closed form" );
    A.eval_ISO_DDD( s, offs, x, y );
    check_close( x, -( 1 - offs ) * std::cos( s ), 1e-14, "CircleArc(k=1).eval_ISO_DDD x closed form" );
    check_close( y, -( 1 - offs ) * std::sin( s ), 1e-14, "CircleArc(k=1).eval_ISO_DDD y closed form" );
  }
}

// ============================================================================
// 3. integral_jerk2 / integral_snap2
// ============================================================================

static void test_jerk_snap()
{
  section( "3. ClothoidCurve::integral_jerk2 / integral_snap2 vs quadrature of |P'''|^2 and |P''''|^2" );

  {
    ClothoidCurve C( 0, 0, 0, 0, 2, 1, "c" );
    check_close( C.integral_jerk2(), 7.2, 1e-13, "jerk2 k0=0 dk=2 L=1 (expected 3.2+4)" );
    check_close( C.integral_snap2(), 64.0 / 7 + 48, 1e-12, "snap2 k0=0 dk=2 L=1 (expected 64/7+48)" );
  }
  struct Case
  {
    double k0, dk, L;
  };
  for ( Case const & c : vector<Case>{ { 0, 2, 1 }, { 1, 0, 2 }, { -0.7, 0.3, 3 }, { 1.3, -0.9, 2.5 }, { 0.5, 1.1, 0.4 }, { -2, 0, 1 }, { 0, 0, 5 } } )
  {
    ClothoidCurve C( 0.1, -0.2, 0.3, c.k0, c.dk, c.L, "c" );
    // reference 1: integrand written from the definition of the curve, th' = k0 + dk s:
    //   P''' = th'' n - th'^2 t,  P'''' = (th''' - th'^3) n - 3 th' th'' t
    long double const j{ gauss_legendre( [&]( long double s ) { long double k = c.k0 + c.dk * s; return k * k * k * k + c.dk * c.dk; }, 0, c.L, 50 ) };
    long double const q{ gauss_legendre( [&]( long double s ) { long double k = c.k0 + c.dk * s; return powl( k, 6 ) + 9 * k * k * c.dk * c.dk; }, 0, c.L, 50 ) };
    // reference 2: from the library third/fourth derivatives of the position (independent code path)
    long double const j2{ gauss_legendre( [&]( long double s ) { real_type x, y; C.eval_DDD( static_cast<double>( s ), x, y ); return static_cast<long double>( x * x + y * y ); }, 0, c.L, 50 ) };
    // fourth derivative of the position: derivative of eval_DDD by finite differences
    long double const q2{ gauss_legendre( [&]( long double s ) {
      double const h{ 1e-5 };
      double const ss{ static_cast<double>( s ) };
      real_type    xp, yp, xm, ym;
      C.eval_DDD( ss + h, xp, yp );
      C.eval_DDD( ss - h, xm, ym );
      double const dx{ ( xp - xm ) / ( 2 * h ) };
      double const dy{ ( yp - ym ) / ( 2 * h ) };
      return static_cast<long double>( dx * dx + dy * dy ); }, 0, c.L, 50 ) };
    string const w{ fmt::format( "k0={:g} dk={:g} L={:g}", c.k0, c.dk, c.L ) };
    check_close( C.integral_jerk2(), static_cast<double>( j ), 1e-12 * ( 1 + static_cast<double>( j ) ), "jerk2 vs quadrature(k^4+dk^2) " + w );
    check_close( C.integral_jerk2(), static_cast<double>( j2 ), 1e-9 * ( 1 + static_cast<double>( j ) ), "jerk2 vs quadrature(|X_DDD|^2) " + w );
    check_close( C.integral_snap2(), static_cast<double>( q ), 1e-12 * ( 1 + static_cast<double>( q ) ), "snap2 vs quadrature(k^6+9k^2dk^2) " + w );
    check_close( C.integral_snap2(), static_cast<double>( q2 ), 1e-6 * ( 1 + static_cast<double>( q ) ), "snap2 vs quadrature(|d/ds X_DDD|^2) " + w );
  }
}

// ============================================================================
// 4. ISO offset: speed 1 - offs*k
// ============================================================================

// length of the polyline through N+1 samples of the offset curve
static double polyline_length( BaseCurve const & C, double const offs, int const N )
{
  double    len{ 0 };
  real_type xo, yo;
  C.eval_ISO( 0, offs, xo, yo );
  for ( int i = 1; i <= N; ++i )
  {
    real_type x, y;
    C.eval_ISO( C.length() * i / N, offs, x, y );
    len += hypot( x - xo, y - yo );
    xo = x;
    yo = y;
  }
  return len;
}

// brute force closest point on the offset curve (dense sampling + golden section)
static void brute_closest( BaseCurve const & C, double const offs, double const qx, double const qy, double & s_best, double & d_best )
{
  int const N{ 20000 };
  auto      dist = [&]( double s ) { real_type x, y; C.eval_ISO( s, offs, x, y ); return hypot( x - qx, y - qy ); };
  int       ib{ 0 };
  double    db{ dist( 0 ) };
  for ( int i = 1; i <= N; ++i )
  {
    double const d{ dist( C.length() * i / N ) };
    if ( d < db )
    {
      db = d;
      ib = i;
    }
  }
  double a{ C.length() * std::max( ib - 1, 0 ) / N };
  double b{ C.length() * std::min( ib + 1, N ) / N };
  for ( int it = 0; it < 80; ++it )
  {
    double const m1{ a + ( b - a ) * 0.381966011250105 };
    double const m2{ a + ( b - a ) * 0.618033988749895 };
    if ( dist( m1 ) < dist( m2 ) )
      b = m2;
    else
      a = m1;
  }
  s_best = ( a + b ) / 2;
  d_best = dist( s_best );
}

static void test_offset_scale()
{
  section( "4. ISO offset curve P + offs*n has speed |1 - offs*k|" );

  // -- length_ISO against the integral of |1 - offs*k| (very fine midpoint rule in long double)
  {
    struct Case
    {
      double k0, dk, offs, L;
    };
    for ( Case const & c : vector<Case>{
            { 2, 0, 1, 1 }, { 1, 0, 1, 1 }, { 0, 0, 1, 1 }, { -2, 0, 1, 1 }, { 0.5, 1, 1, 3 }, { 0.5, -1, 1, 3 },
            { -0.5, 1, -1, 3 }, { 3, 0.5, 0.2, 2 }, { 3, -2, 0.7, 2 }, { 0.3, 0.2, 0.5, 1.5 }, { 1, 1, 1, 1 } } )
    {
      ClothoidCurve   C( 0, 0, 0, c.k0, c.dk, c.L, "c" );
      int const       N{ 2000000 };
      long double     sum{ 0 };
      long double     h{ static_cast<long double>( c.L ) / N };
      for ( int i = 0; i < N; ++i )
      {
        long double const s{ ( i + 0.5L ) * h };
        sum += fabsl( 1 - c.offs * ( c.k0 + c.dk * s ) );
      }
      sum *= h;
      double const len{ C.length_ISO( c.offs ) };
      check( std::isfinite( len ) && len >= 0, fmt::format( "length_ISO finite and >= 0 (k0={:g} dk={:g} offs={:g} L={:g}): {:.12g}", c.k0, c.dk, c.offs, c.L, len ) );
      check_close( len, static_cast<double>( sum ), 1e-9, fmt::format( "length_ISO k0={:g} dk={:g} offs={:g} L={:g}", c.k0, c.dk, c.offs, c.L ) );
    }
  }

  // -- CircleArc::length_ISO against the length of the polyline through offset points, and vs the clothoid
  for ( double k : { 1.0, -1.0, 0.5, -0.5 } )
    for ( double offs : { 0.3, -0.4, 0.8 } )
    {
      CircleArc     A( 0.2, 0.1, 0.4, k, 1.5, "a" );
      ClothoidCurve C( 0.2, 0.1, 0.4, k, 0, 1.5, "c" );
      double const  poly{ polyline_length( A, offs, 20000 ) };
      double const  ref{ 1.5 * std::abs( 1 - k * offs ) };  // radius R - offs seen under the same angle
      string const  w{ fmt::format( "k={:+g} offs={:+g}", k, offs ) };
      check_close( A.length_ISO( offs ), poly, 1e-6, "CircleArc::length_ISO vs polyline through offset points " + w );
      check_close( A.length_ISO( offs ), ref, 1e-14, "CircleArc::length_ISO = L |1-k offs| " + w );
      check_close( A.length_ISO( offs ), C.length_ISO( offs ), 1e-14, "CircleArc::length_ISO == ClothoidCurve(dk=0)::length_ISO " + w );
    }
  {
    // offset beyond the center of the circle: the offset arc is the antipodal arc of radius offs - R
    CircleArc A( 0, 0, 0, 1, 1.0, "a" );
    check_close( A.length_ISO( 1.5 ), polyline_length( A, 1.5, 20000 ), 1e-6, "CircleArc::length_ISO beyond the center (offs=1.5, k=1)" );
  }

  // -- closest_point_ISO: repro of the NaN failure (k0 = -1, offs = 1)
  {
    ClothoidCurve C( 0, 0, 0, -1, 0, 1, "c" );
    real_type     x{ -7 }, y{ -7 }, s{ -7 }, t{ -7 }, d{ -7 };
    bool          threw{ false };
    try
    {
      (void) C.closest_point_ISO( 0.5, 0.5, 1.0, x, y, s, t, d );
    }
    catch ( std::exception const & e )
    {
      threw = true;
      fmt::print( "    exception: {}\n", e.what() );
    }
    check( !threw, "ClothoidCurve(k0=-1).closest_point_ISO(0.5,0.5,offs=1) does not throw" );
    double sb, db;
    brute_closest( C, 1.0, 0.5, 0.5, sb, db );
    check_close( d, db, 1e-9, "  distance vs brute force sampling" );
    check_close( s, sb, 1e-6, "  parameter vs brute force sampling" );
    real_type xe, ye;
    C.eval_ISO( s, 1.0, xe, ye );
    check_close( hypot( xe - x, ye - y ), 0, 1e-9, "  returned point is eval_ISO(s)" );
  }

  // -- points on / near the offset curve are projected back: s, t = offs (+ d), dst
  {
    struct Curve
    {
      string                  name;
      unique_ptr<BaseCurve>   C;
    };
    vector<Curve> curves;
    curves.push_back( { "Clothoid(1,0)", make_unique<ClothoidCurve>( 0, 0, 0, 1, 0, 1, "c" ) } );
    curves.push_back( { "Clothoid(-1,0)", make_unique<ClothoidCurve>( 0, 0, 0, -1, 0, 1, "c" ) } );
    curves.push_back( { "Clothoid(0.3,0.8)", make_unique<ClothoidCurve>( 0.2, -0.1, 0.5, 0.3, 0.8, 1.5, "c" ) } );
    curves.push_back( { "Clothoid(-0.4,-0.6)", make_unique<ClothoidCurve>( 0.2, -0.1, 0.5, -0.4, -0.6, 1.5, "c" ) } );
    curves.push_back( { "Circle(0.7)", make_unique<CircleArc>( 0.2, -0.1, 0.5, 0.7, 1.5, "a" ) } );
    curves.push_back( { "Circle(-0.7)", make_unique<CircleArc>( 0.2, -0.1, 0.5, -0.7, 1.5, "a" ) } );
    {
      auto L = make_unique<LineSegment>( "l" );
      L->build_2P( 0.2, -0.1, 1.9, 1.0 );
      curves.push_back( { "Line", std::move( L ) } );
    }
    for ( auto const & cv : curves )
      for ( double offs : { 0.0, 0.5, -0.7 } )
      {
        BaseCurve const & C{ *cv.C };
        double const      s0{ 0.6 * C.length() };
        for ( double dn : { 0.0, 0.08, -0.08 } )
        {
          real_type qx, qy, nx, ny;
          C.eval_ISO( s0, offs, qx, qy );
          C.nor_ISO( s0, nx, ny );
          qx += dn * nx;
          qy += dn * ny;
          real_type x, y, s, t, dst;
          integer const ret{ C.closest_point_ISO( qx, qy, offs, x, y, s, t, dst ) };
          string const w{ fmt::format( "{} offs={:+g} dn={:+g}", cv.name, offs, dn ) };
          // for dn = 0 the point is on the curve (dst ~ 1e-16): the orthogonality test is meaningless
          bool const ok{ ( ret == 1 || dn == 0 ) && std::abs( s - s0 ) < 1e-8 && std::abs( dst - std::abs( dn ) ) < 1e-9 && std::abs( t - ( offs + dn ) ) < 1e-9 };
          ++g_checks;
          if ( !ok ) ++g_failed;
          if ( !ok )
            fmt::print( "  [FAIL] closest_point_ISO {}: ret={} s={:.12g} (expected {:.12g}) t={:.12g} (expected {:.12g}) dst={:.3e} (expected {:.3e})\n",
                        w, ret, s, s0, t, offs + dn, dst, std::abs( dn ) );
        }
      }
    fmt::print( "  closest_point_ISO: s, t = offs+dn, dst, return value 1 for {} curves x 3 offsets x 3 query points\n", curves.size() );
  }

  // -- offset larger than the radius of curvature (speed 1 - offs*k < 0 everywhere)
  {
    CircleArc     A( 0, 0, 0, 1, 1.0, "a" );
    ClothoidCurve C( 0, 0, 0, 1, 0, 1.0, "c" );
    for ( BaseCurve const * P : { static_cast<BaseCurve const *>( &A ), static_cast<BaseCurve const *>( &C ) } )
    {
      double const offs{ 1.5 };
      real_type    qx, qy, x, y, s, t, dst;
      P->eval_ISO( 0.6, offs, qx, qy );
      integer const ret{ P->closest_point_ISO( qx, qy, offs, x, y, s, t, dst ) };
      string const  w{ string( P->type_name() ) + " k=1 offs=1.5 (reversed offset arc)" };
      check( ret == 1, "closest_point_ISO returns 1 " + w );
      check_close( s, 0.6, 1e-9, "closest_point_ISO s " + w );
      check_close( t, offs, 1e-9, "closest_point_ISO t " + w );
    }
  }

  // -- closest_point_ISO always sets its outputs (NaN query: previously s was left uninitialised)
  {
    ClothoidCurve C( 0, 0, 0, 1, 0, 1, "c" );
    real_type     x{ 1e300 }, y{ 1e300 }, s{ 1e300 }, t{ 1e300 }, d{ 1e300 };
    real_type const nan{ std::numeric_limits<real_type>::quiet_NaN() };
    try
    {
      (void) C.closest_point_ISO( nan, nan, 0.5, x, y, s, t, d );
    }
    catch ( ... )
    {
    }
    check( std::abs( s ) <= 1 && std::abs( x ) < 10 && std::abs( y ) < 10, fmt::format( "closest_point_ISO with NaN query leaves outputs initialised (s={:g} x={:g} y={:g})", s, x, y ) );
  }

  // -- optimized_sample_ISO for negative curvature and positive offset
  {
    ClothoidCurve     C( 0, 0, 0, -2, 0, 1, "c" );
    vector<real_type> ss;
    bool              threw{ false };
    try
    {
      C.optimized_sample_ISO( 1.0, 100, Utils::m_pi / 18, ss );
    }
    catch ( std::exception const & e )
    {
      threw = true;
      fmt::print( "    exception: {}\n", e.what() );
    }
    check( !threw, "optimized_sample_ISO(offs=1,npts=100) on k0=-2 does not throw" );
    bool sorted{ !ss.empty() && ss.front() == 0 && ss.back() == 1 };
    for ( size_t i = 1; i < ss.size(); ++i ) sorted = sorted && ss[i] > ss[i - 1];
    check( sorted, "  samples start at 0, end at L, strictly increasing" );
    // the offset curve has speed 3: ~ length 3 / ds(=0.01) ~ 300 points
    check( ss.size() > 250 && ss.size() < 400, fmt::format( "  number of samples {} ~ 300 (offset length 3, ds = L/npts = 0.01)", ss.size() ) );
    // and for a positive-curvature clothoid with an offset passing through a cusp
    ClothoidCurve     D( 0, 0, 0, 0.5, 1, 3, "d" );
    vector<real_type> sd;
    D.optimized_sample_ISO( 1.0, 100, Utils::m_pi / 18, sd );
    bool sorted2{ !sd.empty() && sd.back() == 3 };
    for ( size_t i = 1; i < sd.size(); ++i ) sorted2 = sorted2 && sd[i] > sd[i - 1];
    check( sorted2 && sd.size() < 5000, fmt::format( "  optimized_sample_ISO across a cusp (1 - k = 0): {} increasing samples", sd.size() ) );
  }
}

// ============================================================================
// 6. Atanc derivatives
// ============================================================================

// Taylor series of atan(x)/x and of its first two derivatives (|x| < 0.2, 30 terms, long double)
static void atanc_series( long double const x, long double & f0, long double & f1, long double & f2 )
{
  f0 = f1 = f2 = 0;
  long double p{ 1 };  // x^(2n)
  for ( int n = 0; n < 30; ++n )
  {
    long double const sg{ ( n % 2 == 0 ) ? 1.0L : -1.0L };
    f0 += sg * p / ( 2 * n + 1 );
    if ( n >= 1 ) f1 += sg * ( 2 * n ) * p / x / ( 2 * n + 1 );
    if ( n >= 1 ) f2 += sg * ( 2 * n ) * ( 2 * n - 1 ) * p / ( x * x ) / ( 2 * n + 1 );
    p *= x * x;
  }
}
// closed forms (used for |x| >= 0.2)
static long double atanc_ref( long double x )
{ return atanl( x ) / x; }
static long double atanc_D_ref( long double x )
{ return ( 1 / ( 1 + x * x ) - atanl( x ) / x ) / x; }
static long double atanc_DD_ref( long double x )
{ return 2 * atanl( x ) / ( x * x * x ) - ( 2 + 4 * x * x ) / ( x * x * powl( 1 + x * x, 2 ) ); }

static void test_atanc()
{
  section( "6. Atanc, Atanc_D, Atanc_DD (series / closed form switch)" );

  check_close( Atanc_DD( 0.01 ), -0.666427, 1e-6, "Atanc_DD(0.01) (finite differences gave -0.666426)" );
  double worst0{ 0 }, worst1{ 0 }, worst2{ 0 };
  for ( double x : { 1e-6, 1e-4, 1e-3, 0.005, 0.01, 0.0199, 0.02, 0.0201, 0.029, 0.03, 0.031, 0.04, 0.1, 0.5, 1.0, 3.0, 20.0, 1e3 } )
    for ( double sgn : { 1.0, -1.0 } )
    {
      double const xx{ sgn * x };
      // reference: Taylor series (30 terms) for |x| < 0.2, closed forms in long double otherwise
      long double r0, r1, r2;
      if ( x < 0.2 )
        atanc_series( static_cast<long double>( xx ), r0, r1, r2 );
      else
      {
        r0 = atanc_ref( xx );
        r1 = atanc_D_ref( xx );
        r2 = atanc_DD_ref( xx );
      }
      worst0 = std::max( worst0, std::abs( static_cast<double>( Atanc( xx ) - r0 ) ) );
      worst1 = std::max( worst1, std::abs( static_cast<double>( Atanc_D( xx ) - r1 ) ) );
      worst2 = std::max( worst2, std::abs( static_cast<double>( Atanc_DD( xx ) - r2 ) ) );
    }
  check( worst0 < 1e-13, fmt::format( "Atanc max abs error vs long double reference {:.2e} < 1e-13", worst0 ) );
  check( worst1 < 1e-12, fmt::format( "Atanc_D max abs error vs long double reference {:.2e} < 1e-12", worst1 ) );
  check( worst2 < 1e-11, fmt::format( "Atanc_DD max abs error vs long double reference {:.2e} < 1e-11", worst2 ) );

  // continuity across the switch of each function (jump must be at rounding level)
  for ( double x0 : { 0.02, 0.03 } )
  {
    double const lo{ std::nextafter( x0, 0.0 ) };
    double const hi{ std::nextafter( x0, 1.0 ) };
    check( std::abs( Atanc( lo ) - Atanc( hi ) ) < 1e-13, fmt::format( "Atanc continuous at {:g} (jump {:.2e})", x0, std::abs( Atanc( lo ) - Atanc( hi ) ) ) );
    check( std::abs( Atanc_D( lo ) - Atanc_D( hi ) ) < 1e-12, fmt::format( "Atanc_D continuous at {:g} (jump {:.2e})", x0, std::abs( Atanc_D( lo ) - Atanc_D( hi ) ) ) );
    check( std::abs( Atanc_DD( lo ) - Atanc_DD( hi ) ) < 1e-10, fmt::format( "Atanc_DD continuous at {:g} (jump {:.2e})", x0, std::abs( Atanc_DD( lo ) - Atanc_DD( hi ) ) ) );
  }

  // finite differences of the lower order function
  for ( double x : { 0.01, 0.019, 0.021, 0.5 } )
  {
    double const h{ 1e-4 };
    check_close( Atanc_D( x ), ( Atanc( x + h ) - Atanc( x - h ) ) / ( 2 * h ), 1e-7, fmt::format( "Atanc_D({:g}) vs finite differences of Atanc", x ) );
    check_close( Atanc_DD( x ), ( Atanc_D( x + h ) - Atanc_D( x - h ) ) / ( 2 * h ), 1e-6, fmt::format( "Atanc_DD({:g}) vs finite differences of Atanc_D", x ) );
  }
}

// ============================================================================
// 7. CircleArc::build_G1
// ============================================================================

static void test_circle_build_G1()
{
  section( "7. CircleArc::build_G1 (angle reduced to [-pi,pi])" );

  {
    CircleArc A( "a" );
    bool const ok{ A.build_G1( 0, 0, -3, std::cos( 3.0 ), std::sin( 3.0 ) ) };
    check( ok, "build_G1(0,0,-3,cos3,sin3) succeeds" );
    check_close( A.length(), 1.0 / Sinc( 6 - Utils::m_2pi ), 1e-13, "  length (expected ~1.0135)" );
    check( A.length() > 0, "  length is positive" );
    check_close( A.x_end(), std::cos( 3.0 ), 1e-13, "  arc ends at x1" );
    check_close( A.y_end(), std::sin( 3.0 ), 1e-13, "  arc ends at y1" );
  }

  // sweep: initial angle, end point direction and distance; the arc must start with the given
  // tangent, end at the given point, and never have a negative length
  int    n_true{ 0 }, n_false{ 0 };
  double worst_end{ 0 }, worst_tg{ 0 };
  bool   all_positive{ true };
  for ( int it = -40; it <= 40; ++it )
  {
    double const theta0{ 0.37 * it };  // up to +-15 rad: several turns
    for ( int ia = 0; ia < 24; ++ia )
    {
      double const ang{ -Utils::m_pi + ( ia + 0.5 ) * Utils::m_2pi / 24 };
      for ( double d : { 0.01, 1.0, 37.0 } )
      {
        double const x1{ 2 + d * std::cos( ang ) }, y1{ -1 + d * std::sin( ang ) };
        CircleArc    A( "a" );
        if ( A.build_G1( 2, -1, theta0, x1, y1 ) )
        {
          ++n_true;
          all_positive = all_positive && A.length() > 0 && std::isfinite( A.length() );
          real_type xe, ye;
          A.eval( A.length(), xe, ye );
          worst_end = std::max( worst_end, hypot( xe - x1, ye - y1 ) / d );
          worst_tg  = std::max( worst_tg, std::abs( A.tx_begin() - std::cos( theta0 ) ) + std::abs( A.ty_begin() - std::sin( theta0 ) ) );
        }
        else
          ++n_false;
      }
    }
  }
  check( all_positive, fmt::format( "build_G1 sweep: {} arcs built, all lengths positive and finite ({} refused)", n_true, n_false ) );
  check( worst_end < 1e-11, fmt::format( "build_G1 sweep: arc ends at the requested point, max relative error {:.2e} < 1e-11", worst_end ) );
  check( worst_tg < 1e-14, fmt::format( "build_G1 sweep: tx_begin/ty_begin match theta0, max error {:.2e}", worst_tg ) );
  // end point exactly behind the start point: no circle tangent to the direction passes through it
  {
    CircleArc A( "a" );
    check( !A.build_G1( 0, 0, 0, -1, 0 ), "build_G1 refuses an end point on the tangent line behind the start point" );
  }
}

// ============================================================================
// 8. closest_point_ISO(offset): convention of t, Line / Circle / Clothoid agree
// ============================================================================

static void test_closest_point_offset()
{
  section( "8. closest_point_ISO with offset: Line, CircleArc and ClothoidCurve use the same convention for t" );

  // documented convention (findST_ISO): q = C(s) + N(s) t, with C the base curve and N the normal.
  {
    LineSegment L( "l" );
    L.build_2P( 0, 0, 1, 0 );
    CircleArc     A( 0, 0, 0, 0, 1, "a" );
    ClothoidCurve C( 0, 0, 0, 0, 0, 1, "c" );
    double const  offs{ 1 };
    for ( BaseCurve const * P : { static_cast<BaseCurve const *>( &L ), static_cast<BaseCurve const *>( &A ), static_cast<BaseCurve const *>( &C ) } )
    {
      real_type x, y, s, t, dst;
      integer const ret{ P->closest_point_ISO( 0.5, 3, offs, x, y, s, t, dst ) };
      string const  w{ string( P->type_name() ) + " (x-axis segment, offs=1, q=(0.5,3))" };
      check( ret == 1, "return value 1 (orthogonal projection) " + w );
      check_close( s, 0.5, 1e-12, "s " + w );
      check_close( t, 3.0, 1e-12, "t = normal coordinate of q w.r.t. the base curve " + w );
      check_close( dst, 2.0, 1e-12, "dst " + w );
      check_close( x, 0.5, 1e-12, "x " + w );
      check_close( y, 1.0, 1e-12, "y (point on the offset curve) " + w );
      // SAE: P - offs n_ISO, t_SAE = -t_ISO(-offs)
      integer const ret2{ P->closest_point_SAE( 0.5, -3, offs, x, y, s, t, dst ) };
      check( ret2 == 1, "closest_point_SAE return value 1 " + w );
      check_close( t, 3.0, 1e-12, "closest_point_SAE t (q = P + n_SAE t) " + w );
      check_close( y, -1.0, 1e-12, "closest_point_SAE y " + w );
      // a point beyond the end of the segment: not an orthogonal projection
      integer const ret3{ P->closest_point_ISO( 2.0, 3, offs, x, y, s, t, dst ) };
      check( ret3 == -1, "return value -1 for a projection outside the segment " + w );
      check_close( s, 1.0, 1e-12, "  s clamped to L " + w );
    }
  }

  // curved geometry: the three types give the same results where they describe the same curve
  {
    double const  k{ 0.6 }, L{ 2.0 };
    CircleArc     A( 0.1, 0.2, 0.3, k, L, "a" );
    ClothoidCurve C( 0.1, 0.2, 0.3, k, 0, L, "c" );
    for ( double offs : { 0.4, -0.5, 1.2 } )
      for ( Vec2 const & q : vector<Vec2>{ { 0.9, 1.8 }, { 1.0, -0.4 }, { 2.0, 1.0 } } )
      {
        real_type xa, ya, sa, ta, da, xc, yc, sc, tc, dc;
        integer const ra{ A.closest_point_ISO( q[0], q[1], offs, xa, ya, sa, ta, da ) };
        integer const rc{ C.closest_point_ISO( q[0], q[1], offs, xc, yc, sc, tc, dc ) };
        double sb, db;
        brute_closest( C, offs, q[0], q[1], sb, db );
        string const w{ fmt::format( "k={:g} offs={:+g} q=({:g},{:g})", k, offs, q[0], q[1] ) };
        check( ra == rc, fmt::format( "Circle/Clothoid return values agree ({}) {}", ra, w ) );
        check_close( da, dc, 1e-9, "Circle/Clothoid dst agree " + w );
        check_close( dc, db, 1e-9, "Clothoid dst vs brute force " + w );
        check_close( sa, sc, 1e-7, "Circle/Clothoid s agree " + w );
        check_close( ta, tc, 1e-7, "Circle/Clothoid t agree " + w );
        if ( ra == 1 )
        {
          // q = P(s) + n(s) t
          real_type px, py, nx, ny;
          C.eval( sc, px, py );
          C.nor_ISO( sc, nx, ny );
          check_close( hypot( q[0] - px - nx * tc, q[1] - py - ny * tc ), 0, 1e-9, "q = P(s) + n(s) t (Clothoid) " + w );
          A.eval( sa, px, py );
          A.nor_ISO( sa, nx, ny );
          check_close( hypot( q[0] - px - nx * ta, q[1] - py - ny * ta ), 0, 1e-9, "q = P(s) + n(s) t (Circle) " + w );
        }
      }
  }
}

// ============================================================================
// 9. collision symmetry for every pair of curve types
// ============================================================================

struct CurveSet
{
  vector<pair<string, unique_ptr<BaseCurve>>> curves;
};

// a family of nearly "horizontal" (kind = 0) or nearly "vertical" (kind = 1) curves of length ~2
// shifted by (dx,dy): every horizontal curve crosses every vertical one when dx = dy = 0.
static CurveSet make_curves( int const kind, double const dx, double const dy )
{
  CurveSet cs;
  // start/end points and tangent angles
  double x0, y0, x1, y1, th0, th1, xm, ym;
  if ( kind == 0 )
  {
    x0  = -1 + dx;
    y0  = dy;
    x1  = 1 + dx;
    y1  = dy;
    th0 = 0.1;
    th1 = -0.1;
    xm  = dx;
    ym  = dy + 0.03;
  }
  else
  {
    x0  = dx;
    y0  = -1 + dy;
    x1  = dx;
    y1  = 1 + dy;
    th0 = Utils::m_pi_2 + 0.1;
    th1 = Utils::m_pi_2 - 0.1;
    xm  = dx - 0.03;
    ym  = dy;
  }
  auto add = [&]( string const & name, BaseCurve * p ) { cs.curves.emplace_back( name, unique_ptr<BaseCurve>( p ) ); };
  {
    auto * p = new LineSegment( "line" );
    p->build_2P( x0, y0, x1, y1 );
    add( "LINE", p );
  }
  {
    auto * p = new PolyLine( "polyline" );
    real_type const xx[3]{ x0, xm, x1 }, yy[3]{ y0, ym, y1 };
    p->build( 3, xx, yy );
    add( "POLYLINE", p );
  }
  {
    auto * p = new CircleArc( "circle" );
    if ( !p->build_G1( x0, y0, th0, x1, y1 ) ) Utils::Error( "test: cannot build circle" );
    add( "CIRCLE", p );
  }
  {
    auto * p = new Biarc( "biarc" );
    if ( !p->build( x0, y0, th0, x1, y1, th1 ) ) Utils::Error( "test: cannot build biarc" );
    add( "BIARC", p );
  }
  {
    auto * q = new Biarc( "biarc" );
    if ( !q->build( x0, y0, th0, x1, y1, th1 ) ) Utils::Error( "test: cannot build biarc" );
    auto * p = new BiarcList( "biarclist" );
    p->push_back( *q );
    delete q;
    add( "BIARC_LIST", p );
  }
  {
    real_type const P0[2]{ x0, y0 }, P1[2]{ x1, y1 };
    add( "CLOTHOID", new ClothoidCurve( P0, th0, P1, th1, "clothoid" ) );
  }
  {
    real_type const P0[2]{ x0, y0 }, P1[2]{ x1, y1 };
    ClothoidCurve   c( P0, th0, P1, th1, "clothoid" );
    auto *          p = new ClothoidList( "clothoidlist" );
    p->push_back( c );
    add( "CLOTHOID_LIST", p );
  }
  {
    auto * p = new Dubins( "dubins" );
    if ( !p->build( x0, y0, th0, x1, y1, th1, 3.0 ) ) Utils::Error( "test: cannot build Dubins" );
    add( "DUBINS", p );
  }
  try
  {
    auto * p = new Dubins3p( "dubins3p" );
    (void) p->build( x0, y0, th0, xm, ym, x1, y1, th1, 3.0, Dubins3pBuildType::SAMPLE_ONE_DEGREE );
    add( "DUBINS3P", p );
  }
  catch ( std::exception const & e )
  {
    fmt::print( "  (Dubins3p could not be built: {}; pairs with DUBINS3P are skipped)\n", e.what() );
  }
  return cs;
}

static void test_collision_symmetry()
{
  section( "9. collision(): every ordered pair of curve types, both orders, intersecting and disjoint" );

  CurveSet const H{ make_curves( 0, 0, 0 ) };
  CurveSet const V{ make_curves( 1, 0, 0 ) };
  CurveSet const Vfar{ make_curves( 1, 5, 0 ) };

  // the promotion table must contain every pair
  {
    bool all_pairs{ true };
    for ( CurveType a : { CurveType::LINE, CurveType::POLYLINE, CurveType::CIRCLE, CurveType::BIARC, CurveType::BIARC_LIST, CurveType::CLOTHOID,
                          CurveType::CLOTHOID_LIST, CurveType::DUBINS, CurveType::DUBINS3P } )
      for ( CurveType b : { CurveType::LINE, CurveType::POLYLINE, CurveType::CIRCLE, CurveType::BIARC, CurveType::BIARC_LIST, CurveType::CLOTHOID,
                            CurveType::CLOTHOID_LIST, CurveType::DUBINS, CurveType::DUBINS3P } )
      {
        try
        {
          (void) curve_promote( a, b );
        }
        catch ( ... )
        {
          all_pairs = false;
          fmt::print( "    curve_promote({},{}) throws\n", to_string( a ), to_string( b ) );
        }
      }
    check( all_pairs, "curve_promote is defined for all 81 ordered pairs of curve types" );
  }

  int npairs{ 0 }, nbad{ 0 };
  for ( auto const & [na, ca] : H.curves )
    for ( auto const & [nb, cb] : V.curves )
    {
      for ( auto const & [nf, cf] : Vfar.curves )
        if ( nf == nb )
        {
          // H x V (crossing) and V x H, the same through the free function and through the virtual method
          bool r_ab{ false }, r_ba{ false }, m_ab{ false }, m_ba{ false }, f_ab{ true }, f_ba{ true };
          bool i_ok{ false }, o_ok{ false };
          string err;
          try
          {
            r_ab = G2lib::collision( ca.get(), cb.get() );
            r_ba = G2lib::collision( cb.get(), ca.get() );
            m_ab = ca->collision( cb.get() );
            m_ba = cb->collision( ca.get() );
            f_ab = G2lib::collision( ca.get(), cf.get() );
            f_ba = G2lib::collision( cf.get(), ca.get() );
            // intersections (free function and virtual method, both orders): >= 1 for crossing, 0 for disjoint curves
            IntersectList i1, i2, i3, i4, i5, i6;
            G2lib::intersect( ca.get(), cb.get(), i1 );
            G2lib::intersect( cb.get(), ca.get(), i2 );
            ca->intersect( cb.get(), i3 );
            cb->intersect( ca.get(), i4 );
            G2lib::intersect( ca.get(), cf.get(), i5 );
            cf->intersect( ca.get(), i6 );
            i_ok = !i1.empty() && !i2.empty() && !i3.empty() && !i4.empty() && i5.empty() && i6.empty();
            // small offsets do not change the topology of the crossing
            // (PolyLine has no offset collision: pairs promoted to PolyLine are skipped)
            o_ok = curve_promote( ca->type(), cb->type() ) == CurveType::POLYLINE ||
                   ( G2lib::collision_ISO( ca.get(), 0.02, cb.get(), -0.02 ) && G2lib::collision_ISO( cb.get(), -0.02, ca.get(), 0.02 ) &&
                   ca->collision_ISO( 0.02, cb.get(), -0.02 ) && cb->collision_ISO( -0.02, ca.get(), 0.02 ) &&
                     !G2lib::collision_ISO( ca.get(), 0.02, cf.get(), -0.02 ) && !G2lib::collision_ISO( cf.get(), -0.02, ca.get(), 0.02 ) );
          }
          catch ( std::exception const & e )
          {
            err = e.what();
          }
          bool const ok{ err.empty() && r_ab && r_ba && m_ab && m_ba && !f_ab && !f_ba && i_ok && o_ok };
          ++npairs;
          ++g_checks;
          if ( !ok )
          {
            ++g_failed;
            ++nbad;
            fmt::print( "  [FAIL] {} vs {}: collision free {}/{} method {}/{} (expected all true); disjoint {}/{} (expected false); intersect ok {}; offset collision ok {}; exception: {}\n",
                        na, nb, r_ab, r_ba, m_ab, m_ba, f_ab, f_ba, i_ok, o_ok, err );
          }
        }
    }
  fmt::print( "  {} ordered pairs ({} x {} curves) checked: crossing curves collide/intersect, disjoint curves do not (also with small ISO offsets), in both orders; {} wrong\n",
              npairs, H.curves.size(), V.curves.size(), nbad );

  // the reported failure: collision(&biarclist,&line) used to throw map::at
  {
    BiarcList B( "b" );
    LineSegment L( "l" );
    L.build_2P( 0, 0, 2, 0 );
    B.push_back( L );
    LineSegment M( "m" );
    M.build_2P( 1, -1, 1, 1 );
    bool r1{ false }, r2{ false };
    try
    {
      r1 = collision( &M, &B );
      r2 = collision( &B, &M );
    }
    catch ( std::exception const & e )
    {
      fmt::print( "    exception: {}\n", e.what() );
    }
    check( r1 && r2, "collision(line,biarclist) and collision(biarclist,line) both true" );
  }
}

// ============================================================================
// AABB: triangles are rebuilt (not appended) when the offset changes
// ============================================================================

static void sort_ilist( IntersectList & l )
{ std::sort( l.begin(), l.end() ); }

static void test_aabb_rebuild()
{
  section( "AABB triangles: rebuilding for another offset / repeating intersect_ISO does not duplicate" );

  ClothoidCurve const A0( -1, 0, 0.1, 0.2, 0.1, 2.5, "a" );
  ClothoidCurve const B0( 0.2, -1.2, 1.5, 0.3, -0.1, 2.5, "b" );
  double const        oa{ 0.1 }, ob{ -0.2 };

  bool const saved{ intersect_with_AABBtree };
  for ( bool use_tree : { true, false } )
  {
    intersect_with_AABBtree = use_tree;
    ClothoidCurve A1( A0 ), B1( B0 );  // fresh
    IntersectList fresh;
    A1.intersect_ISO( oa, B1, ob, fresh );

    ClothoidCurve A2( A0 ), B2( B0 );  // history: other offsets first
    IntersectList tmp, again, rebuilt;
    A2.intersect_ISO( 0.5, B2, -0.4, tmp );
    A2.intersect_ISO( oa, B2, ob, rebuilt );  // rebuild for the new offsets
    A2.intersect_ISO( oa, B2, ob, again );    // repeated call
    sort_ilist( fresh );
    sort_ilist( rebuilt );
    sort_ilist( again );
    string const w{ use_tree ? "(AABB tree)" : "(no tree)" };
    check( !fresh.empty(), fmt::format( "{} fresh objects find {} intersection(s)", w, fresh.size() ) );
    check( rebuilt.size() == fresh.size(), fmt::format( "{} after another offset: {} intersections (fresh: {})", w, rebuilt.size(), fresh.size() ) );
    check( again.size() == fresh.size(), fmt::format( "{} repeated call: {} intersections (fresh: {})", w, again.size(), fresh.size() ) );
    // every reported pair is a true common point of the two offset curves
    double worst{ 0 };
    for ( auto const & [s1, s2] : rebuilt )
    {
      real_type x1, y1, x2, y2;
      A2.eval_ISO( s1, oa, x1, y1 );
      B2.eval_ISO( s2, ob, x2, y2 );
      worst = std::max( worst, hypot( x1 - x2, y1 - y2 ) );
    }
    check( worst < 1e-8, fmt::format( "{} reported pairs are common points of the offset curves (max gap {:.2e})", w, worst ) );

    // closest point after changing the offset == fresh object
    ClothoidCurve A3( A0 );
    real_type     x, y, s, t, d, xf, yf, sf, tf, df;
    (void) A3.closest_point_ISO( 0.3, 0.4, 0.7, x, y, s, t, d );
    (void) A3.closest_point_ISO( 0.3, 0.4, oa, x, y, s, t, d );
    ClothoidCurve A4( A0 );
    (void) A4.closest_point_ISO( 0.3, 0.4, oa, xf, yf, sf, tf, df );
    check_close( d, df, 1e-12, w + " closest_point_ISO distance independent of the history of offsets" );
    check_close( s, sf, 1e-10, w + " closest_point_ISO s independent of the history of offsets" );
  }
  intersect_with_AABBtree = saved;

  // mixed use: non-tree intersect followed by tree based queries must still be consistent
  {
    intersect_with_AABBtree = true;
    ClothoidCurve A( A0 ), B( B0 );
    IntersectList l1, l2, l3;
    A.intersect_ISO( oa, B, ob, l1 );
    intersect_with_AABBtree = false;
    A.intersect_ISO( oa, B, ob, l2 );
    intersect_with_AABBtree = true;
    A.intersect_ISO( oa, B, ob, l3 );
    sort_ilist( l1 );
    sort_ilist( l2 );
    sort_ilist( l3 );
    check( l1.size() == l2.size() && l1.size() == l3.size(), fmt::format( "tree / no tree / tree: {} / {} / {} intersections", l1.size(), l2.size(), l3.size() ) );
    intersect_with_AABBtree = saved;
  }
}

// ============================================================================
// ClothoidCurve mutators invalidate the cached AABB tree
// ============================================================================

static void test_clothoid_mutators()
{
  section( "ClothoidCurve mutators (translate, rotate, scale, reverse, change_origin, trim, change_curvilinear_origin) reset the AABB cache" );

  struct Mut
  {
    string                          name;
    function<void( ClothoidCurve & )> f;
  };
  vector<Mut> muts{
    { "translate", []( ClothoidCurve & C ) { C.translate( 3, 2 ); } },
    { "rotate", []( ClothoidCurve & C ) { C.rotate( 0.9, 0.5, -0.3 ); } },
    { "scale", []( ClothoidCurve & C ) { C.scale( 1.7 ); } },
    { "reverse", []( ClothoidCurve & C ) { C.reverse(); } },
    { "change_origin", []( ClothoidCurve & C ) { C.change_origin( -2, 1.5 ); } },
    { "trim", []( ClothoidCurve & C ) { C.trim( 0.4, 1.6 ); } },
    { "change_curvilinear_origin", []( ClothoidCurve & C ) { C.change_curvilinear_origin( 0.5, 1.0 ); } } };

  ClothoidCurve const B0( 0.0, -2.0, 1.5, 0.2, -0.1, 4.0, "b" );
  for ( auto const & m : muts )
  {
    ClothoidCurve A( 0.1, 0.2, 0.3, 0.4, 0.3, 2.5, "a" );
    ClothoidCurve B( B0 );
    // build the caches (offset 0.2) with a closest point query and an intersection
    real_type x, y, s, t, d;
    IntersectList il0;
    (void) A.closest_point_ISO( 0.7, 0.9, 0.2, x, y, s, t, d );
    A.intersect_ISO( 0.2, B, 0.1, il0 );
    m.f( A );
    ClothoidCurve fresh( A );  // copy: same geometry, empty cache
    real_type     xf, yf, sf, tf, df;
    bool          ok{ true };
    for ( Vec2 const & q : vector<Vec2>{ { 0.7, 0.9 }, { 4.0, 3.0 }, { -2.0, 0.5 } } )
    {
      (void) A.closest_point_ISO( q[0], q[1], 0.2, x, y, s, t, d );
      (void) fresh.closest_point_ISO( q[0], q[1], 0.2, xf, yf, sf, tf, df );
      ok = ok && std::abs( d - df ) < 1e-12 && std::abs( s - sf ) < 1e-9;
    }
    IntersectList ia, ifr;
    A.intersect_ISO( 0.2, B, 0.1, ia );
    fresh.intersect_ISO( 0.2, B, 0.1, ifr );
    sort_ilist( ia );
    sort_ilist( ifr );
    ok = ok && ia.size() == ifr.size();
    for ( size_t i = 0; ok && i < ia.size(); ++i ) ok = std::abs( ia[i].first - ifr[i].first ) < 1e-9 && std::abs( ia[i].second - ifr[i].second ) < 1e-9;
    ok = ok && A.collision_ISO( 0.2, &B, 0.1 ) == fresh.collision_ISO( 0.2, &B, 0.1 );
    check( ok, fmt::format( "{}: closest_point_ISO / intersect_ISO / collision_ISO equal those of a fresh copy (d={:.6g} fresh d={:.6g}, {} intersections)",
                            m.name, d, df, ia.size() ) );
  }
}

// ============================================================================
// CircleArc bounding triangles contain the offset arc
// ============================================================================

static bool in_triangle( Triangle2D const & T, double const x, double const y, double const tol )
{
  double const ax{ T.x1() }, ay{ T.y1() }, bx{ T.x2() }, by{ T.y2() }, cx{ T.x3() }, cy{ T.y3() };
  double const d1{ ( bx - ax ) * ( y - ay ) - ( by - ay ) * ( x - ax ) };
  double const d2{ ( cx - bx ) * ( y - by ) - ( cy - by ) * ( x - bx ) };
  double const d3{ ( ax - cx ) * ( y - cy ) - ( ay - cy ) * ( x - cx ) };
  double const sz{ std::max( { std::abs( bx - ax ), std::abs( by - ay ), std::abs( cx - bx ), std::abs( cy - by ), 1e-3 } ) };
  double const e{ tol * sz };
  bool const   neg{ d1 < -e || d2 < -e || d3 < -e };
  bool const   pos{ d1 > e || d2 > e || d3 > e };
  return !( neg && pos );
}

static void test_circle_triangles()
{
  section( "CircleArc::bb_triangles_ISO: each triangle contains its offset arc" );

  for ( double k : { 0.7, -0.7, 1.9, -1.9 } )
    for ( double offs : { 0.0, 0.4, -0.4, 1.2, -1.2, 0.8 / std::abs( k ) * 1.5 } )
      for ( double max_angle : { Utils::m_pi / 8, Utils::m_pi / 4, 10.0 } )
      {
        double const L{ std::min( 2.5, 2.3 / std::abs( k ) ) };  // sweep angle <= 2.3 rad (< pi)
        CircleArc    A( 0.3, -0.2, 0.9, k, L, "a" );
        if ( max_angle > 5 && std::abs( k * L ) > 1.0 ) continue;  // single triangle only for a short arc
        vector<Triangle2D> tvec;
        A.bb_triangles_ISO( offs, tvec, max_angle, 1e100, 0 );
        int const n{ static_cast<int>( tvec.size() ) };
        bool      ok{ n > 0 };
        int       miss{ 0 };
        for ( int i = 0; i < n && ok; ++i )
          for ( int j = 0; j <= 50; ++j )
          {
            double const s{ L * ( i + j / 50.0 ) / n };
            real_type    x, y;
            A.eval_ISO( s, offs, x, y );
            if ( !in_triangle( tvec[static_cast<size_t>( i )], x, y, 1e-10 ) ) ++miss;
          }
        string const w{ fmt::format( "k={:+g} offs={:+.3f} max_angle={:.3f}: {} triangle(s)", k, offs, max_angle, n ) };
        ++g_checks;
        if ( !ok || miss > 0 )
        {
          ++g_failed;
          fmt::print( "  [FAIL] {} {} sample points outside their triangle\n", w, miss );
        }
      }
  fmt::print( "  checked 4 curvatures x 6 offsets x 3 angle limits (positive/negative curvature, offsets on both sides, beyond the center)\n" );

  // CircleArc offset intersections: reported pairs are common points, and match brute force
  {
    int  nchecks{ 0 };
    int  nbad{ 0 };
    for ( double k1 : { 0.8, -0.8 } )
      for ( double o1 : { 0.3, -0.5, 1.5 } )
        for ( double k2 : { 0.6, -1.1 } )
          for ( double o2 : { 0.2, -0.4, 1.3 } )
          {
            CircleArc A( 0, 0, 0.2, k1, 2.2, "a" );
            CircleArc B( 1.0, -1.0, 1.3, k2, 2.0, "b" );
            IntersectList il;
            A.intersect_ISO( o1, B, o2, il );
            bool const coll{ A.collision_ISO( o1, B, o2 ) };
            // brute force on polylines of the two offset arcs
            int const N{ 1500 };
            vector<Vec2> pa, pb;
            for ( int i = 0; i <= N; ++i )
            {
              real_type x, y;
              A.eval_ISO( A.length() * i / N, o1, x, y );
              pa.push_back( { x, y } );
              B.eval_ISO( B.length() * i / N, o2, x, y );
              pb.push_back( { x, y } );
            }
            // count segments pairs that cross; cluster them (adjacent indices are one crossing)
            vector<pair<int, int>> hits;
            for ( int i = 0; i < N; ++i )
            {
              double const minx{ std::min( pa[i][0], pa[i + 1][0] ) - 1e-9 }, maxx{ std::max( pa[i][0], pa[i + 1][0] ) + 1e-9 };
              double const miny{ std::min( pa[i][1], pa[i + 1][1] ) - 1e-9 }, maxy{ std::max( pa[i][1], pa[i + 1][1] ) + 1e-9 };
              for ( int j = 0; j < N; ++j )
              {
                if ( std::max( pb[j][0], pb[j + 1][0] ) < minx || std::min( pb[j][0], pb[j + 1][0] ) > maxx ) continue;
                if ( std::max( pb[j][1], pb[j + 1][1] ) < miny || std::min( pb[j][1], pb[j + 1][1] ) > maxy ) continue;
                auto cross = []( Vec2 const & o, Vec2 const & a, Vec2 const & b ) { return ( a[0] - o[0] ) * ( b[1] - o[1] ) - ( a[1] - o[1] ) * ( b[0] - o[0] ); };
                double const c1{ cross( pa[i], pa[i + 1], pb[j] ) }, c2{ cross( pa[i], pa[i + 1], pb[j + 1] ) };
                double const c3{ cross( pb[j], pb[j + 1], pa[i] ) }, c4{ cross( pb[j], pb[j + 1], pa[i + 1] ) };
                if ( c1 * c2 <= 0 && c3 * c4 <= 0 ) hits.emplace_back( i, j );
              }
            }
            int nbrute{ 0 };
            for ( size_t h = 0; h < hits.size(); ++h )
            {
              bool joined{ false };
              for ( size_t g = 0; g < h && !joined; ++g )
                joined = std::abs( hits[h].first - hits[g].first ) <= 2 && std::abs( hits[h].second - hits[g].second ) <= 2;
              if ( !joined ) ++nbrute;
            }
            double gap{ 0 };
            for ( auto const & [s1, s2] : il )
            {
              real_type x1, y1, x2, y2;
              A.eval_ISO( s1, o1, x1, y1 );
              B.eval_ISO( s2, o2, x2, y2 );
              gap = std::max( gap, hypot( x1 - x2, y1 - y2 ) );
            }
            bool const ok{ gap < 1e-8 && static_cast<int>( il.size() ) == nbrute && coll == ( nbrute > 0 ) };
            ++nchecks;
            ++g_checks;
            if ( !ok )
            {
              ++g_failed;
              ++nbad;
              fmt::print( "  [FAIL] Circle offset intersect k1={:+g} o1={:+g} k2={:+g} o2={:+g}: found {} (brute force {}), collision={} gap={:.2e}\n",
                          k1, o1, k2, o2, il.size(), nbrute, coll, gap );
            }
          }
    fmt::print( "  CircleArc::intersect_ISO / collision_ISO: {} offset configurations vs polyline brute force, {} wrong\n", nchecks, nbad );
  }
}

// ============================================================================
// CircleArc::build(x0,y0,theta0,k,L) did not update the cached cos/sin of theta0:
// the second arc of a Biarc kept (1,0), so its offset closest point (and
// tx/ty/nx/ny_begin) was wrong.

static void test_biarc_offset_closest_point()
{
  section( "Biarc offset closest point (cached cos/sin of CircleArc::build)" );
  Biarc B( "B" );
  B.build( 0, 0, 0, 2, 0.5, 0.6 );
  CircleArc const & A1{ B.C1() };
  check_close( A1.tx_begin(), std::cos( A1.theta_begin() ), 1e-15, "C1 tx_begin == cos(theta0)" );
  check_close( A1.ty_begin(), std::sin( A1.theta_begin() ), 1e-15, "C1 ty_begin == sin(theta0)" );
  check_close( A1.nx_begin_ISO(), -std::sin( A1.theta_begin() ), 1e-15, "C1 nx_begin_ISO == -sin(theta0)" );
  double const qx{ 1 }, qy{ 1.5 };
  for ( double const offs : { 0.0, 0.4, -0.4 } )
  {
    // brute force on the offset curve
    double  best{ 1e300 }, bs{ 0 };
    int const N{ 400000 };
    for ( int i{ 0 }; i <= N; ++i )
    {
      double const ss{ B.length() * i / N };
      real_type    ox, oy;
      B.eval_ISO( ss, offs, ox, oy );
      double const dd{ std::hypot( qx - ox, qy - oy ) };
      if ( dd < best ) { best = dd; bs = ss; }
    }
    real_type x, y, s, t, d;
    B.closest_point_ISO( qx, qy, offs, x, y, s, t, d );
    check_close( d, best, 1e-9, fmt::format( "Biarc::closest_point_ISO offs={:+} distance vs brute force", offs ) );
    check_close( s, bs, 1e-4, fmt::format( "Biarc::closest_point_ISO offs={:+} s vs brute force", offs ) );
    BiarcList BL( "BL" );
    BL.push_back( B );
    BL.closest_point_ISO( qx, qy, offs, x, y, s, t, d );
    check_close( d, best, 1e-9, fmt::format( "BiarcList::closest_point_ISO offs={:+} distance vs brute force", offs ) );
  }
}

// ============================================================================
// Fixes of the evaluate_ISO/SAE curvature, CircleArc triangles/mutators, Atanc derivatives
// ============================================================================

// signed curvature of the offset curve P(s) + offs*n(s) from its first and second derivatives
static double offset_curvature_from_derivatives( BaseCurve const & C, double const s, double const offs )
{
  real_type x1, y1, x2, y2;
  C.eval_ISO_D( s, offs, x1, y1 );
  C.eval_ISO_DD( s, offs, x2, y2 );
  double const v{ std::hypot( x1, y1 ) };
  return ( x1 * y2 - y1 * x2 ) / ( v * v * v );
}

static void test_evaluate_offset_curvature()
{
  section( "evaluate_ISO / evaluate_SAE: curvature of the offset curve is k/(1-offs*k) (ISO), k/(1+offs*k) (SAE)" );

  {
    CircleArc A( 0, 0, 0, 1, 1, "a" );
    real_type th, k, x, y;
    A.evaluate_ISO( 0.5, 0.5, th, k, x, y );
    check_close( k, 2.0, 1e-14, "CircleArc(k=1) evaluate_ISO(offs=0.5): offset circle has radius 0.5, curvature 2" );
    A.evaluate_SAE( 0.5, 0.5, th, k, x, y );
    check_close( k, 1.0 / 1.5, 1e-14, "CircleArc(k=1) evaluate_SAE(offs=0.5): offset circle has radius 1.5" );
  }

  struct Case
  {
    string        name;
    BaseCurve *   C;
    vector<double> offs;
  };
  CircleArc     A1( 0.2, -0.1, 0.4, 1.0, 1.5, "a1" );
  CircleArc     A2( -1, 2, 2.0, -0.7, 2.0, "a2" );
  ClothoidCurve C0( 0.1, 0.2, 0.3, 0.8, 0.0, 1.5, "c0" );  // dk = 0
  ClothoidCurve C1( -0.5, 0.3, -0.4, 0.5, 0.6, 1.8, "c1" );  // dk != 0
  ClothoidCurve C2( 0.0, 0.0, 1.0, -0.4, -0.5, 1.5, "c2" );
  vector<Case> cases{
    { "CircleArc(k=1)", &A1, { 0.3, -0.5, 0.6 } },
    { "CircleArc(k=-0.7)", &A2, { 0.4, -0.6, 1.0 } },
    { "Clothoid(dk=0)", &C0, { 0.3, -0.5, 0.9 } },
    { "Clothoid(dk=0.6)", &C1, { 0.3, -0.4, 0.5 } },
    { "Clothoid(dk=-0.5)", &C2, { 0.3, -0.4, 0.8 } } };
  for ( auto const & c : cases )
  {
    double worst_iso{ 0 }, worst_sae{ 0 }, worst_pos{ 0 };
    for ( double const offs : c.offs )
      for ( int i = 0; i <= 10; ++i )
      {
        double const s{ c.C->length() * i / 10.0 };
        real_type    th, k, x, y, xe, ye;
        // ISO
        c.C->evaluate_ISO( s, offs, th, k, x, y );
        c.C->eval_ISO( s, offs, xe, ye );
        worst_iso = std::max( worst_iso, std::abs( k - offset_curvature_from_derivatives( *c.C, s, offs ) ) );
        worst_pos = std::max( { worst_pos, std::abs( x - xe ), std::abs( y - ye ), std::abs( th - c.C->theta( s ) ) } );
        // SAE = ISO with -offs
        c.C->evaluate_SAE( s, offs, th, k, x, y );
        c.C->eval_SAE( s, offs, xe, ye );
        worst_sae = std::max( worst_sae, std::abs( k - offset_curvature_from_derivatives( *c.C, s, -offs ) ) );
        worst_pos = std::max( { worst_pos, std::abs( x - xe ), std::abs( y - ye ) } );
      }
    check( worst_iso < 1e-12, fmt::format( "{}: evaluate_ISO curvature vs (x'y''-y'x'')/|v|^3, max err {:.2e}", c.name, worst_iso ) );
    check( worst_sae < 1e-12, fmt::format( "{}: evaluate_SAE curvature vs (x'y''-y'x'')/|v|^3, max err {:.2e}", c.name, worst_sae ) );
    check( worst_pos == 0, fmt::format( "{}: evaluate_ISO/SAE position and angle agree with eval_ISO/eval_SAE/theta", c.name ) );
  }

  // ClothoidData::eval_SAE_DD (was misspelled eval_DAE_DD) is eval_ISO_DD with -offs
  {
    ClothoidData cd;
    cd.m_x0     = 0.3;
    cd.m_y0     = -0.2;
    cd.m_theta0 = 0.5;
    cd.m_kappa0 = 0.4;
    cd.m_dk     = 0.3;
    ClothoidCurve const C( 0.3, -0.2, 0.5, 0.4, 0.3, 2.0, "c" );
    real_type           a, b, c, d, e, f;
    cd.eval_SAE_DD( 0.9, 0.35, a, b );
    cd.eval_ISO_DD( 0.9, -0.35, c, d );
    C.eval_SAE_DD( 0.9, 0.35, e, f );
    check( a == c && b == d, "ClothoidData::eval_SAE_DD(s,offs) == eval_ISO_DD(s,-offs)" );
    check_close( a, e, 1e-13, "ClothoidData::eval_SAE_DD x agrees with ClothoidCurve::eval_SAE_DD" );
    check_close( b, f, 1e-13, "ClothoidData::eval_SAE_DD y agrees with ClothoidCurve::eval_SAE_DD" );
  }
}

// ----------------------------------------------------------------------------

static void test_circle_triangles_max_size()
{
  section( "CircleArc::bb_triangles/_ISO/_SAE: finite max_size adds triangles (does not lower their angle)" );

  {
    CircleArc          A( 0, 0, 0, 1, Utils::m_pi / 2, "a" );
    vector<Triangle2D> tv;
    A.bb_triangles_ISO( 0, tv, Utils::m_pi / 18, 0.1, 0 );
    int const n{ static_cast<int>( tv.size() ) };
    int       inside{ 0 };
    for ( int j = 0; j <= 200; ++j )
    {
      real_type x, y;
      A.eval( A.length() * j / 200.0, x, y );
      bool in_any{ false };
      for ( auto const & T : tv ) in_any = in_any || in_triangle( T, x, y, 1e-10 );
      if ( in_any ) ++inside;
    }
    check( n == 16, fmt::format( "quarter circle, max_size 0.1: {} triangles (expected ceil(pi/2/0.1) = 16)", n ) );
    check( inside == 201, fmt::format( "quarter circle, max_size 0.1: {}/201 sampled arc points inside the triangles", inside ) );
  }

  int    n_fail{ 0 }, n_tot{ 0 }, n_count_fail{ 0 };
  double worst_len{ 0 };
  for ( double k : { 1.0, -1.0, 0.5, 2.0, -2.5 } )
    for ( double sweep : { 0.4, 1.5, 3.0, 5.5 } )
      for ( double offs : { 0.0, 0.3, -0.4, 0.45 / std::abs( k ), 1.4 / std::abs( k ), -1.2 / std::abs( k ) } )
        for ( double max_size : { 0.05, 0.3, 1.0, 1e100 } )
          for ( double max_angle : { Utils::m_pi / 18, Utils::m_pi / 4, 2.9, 10.0 } )
          {
            double const L{ sweep / std::abs( k ) };
            CircleArc    A( 0.3, -0.2, 0.9, k, L, "a" );
            for ( int mode = 0; mode < 3; ++mode )  // ISO, SAE (offs -> -offs), no offset
            {
              vector<Triangle2D> tvec;
              double             eoffs{ offs };
              if ( mode == 0 )
                A.bb_triangles_ISO( offs, tvec, max_angle, max_size, 0 );
              else if ( mode == 1 )
              {
                A.bb_triangles_SAE( -offs, tvec, max_angle, max_size, 0 );
              }
              else
              {
                eoffs = 0;
                A.bb_triangles( tvec, max_angle, max_size, 0 );
              }
              if ( mode == 2 && offs != 0.0 ) continue;
              ++n_tot;
              int const    n{ static_cast<int>( tvec.size() ) };
              double const angle_cap{ std::min( max_angle, 0.9 * Utils::m_pi ) };
              double const leff{ L * std::abs( 1 - k * eoffs ) };
              int const    n_expected{ std::max( { 1, static_cast<int>( std::ceil( sweep / angle_cap ) ), static_cast<int>( std::ceil( leff / max_size ) ) } ) };
              if ( n != n_expected ) ++n_count_fail;
              bool ok{ n > 0 };
              for ( int i = 0; i < n && ok; ++i )
              {
                for ( int j = 0; j <= 40; ++j )
                {
                  double const s{ L * ( i + j / 40.0 ) / n };
                  real_type    x, y;
                  A.eval_ISO( s, eoffs, x, y );
                  if ( !in_triangle( tvec[static_cast<size_t>( i )], x, y, 1e-10 ) ) ok = false;
                }
                // arc length of the piece of the offset curve and angle swept by it
                worst_len = std::max( worst_len, ( leff / n ) / max_size );
              }
              if ( !ok ) ++n_fail;
            }
          }
  check( n_fail == 0, fmt::format( "{} configurations (k, sweep, offs, max_size, max_angle; ISO/SAE/no offset): offset arc points inside the triangle of their piece, {} failures", n_tot, n_fail ) );
  check( n_count_fail == 0, fmt::format( "number of triangles == max(ceil(sweep/max_angle), ceil(offset arc length/max_size)), {} mismatches", n_count_fail ) );
  check( worst_len <= 1.0 + 1e-12, fmt::format( "length of the offset arc covered by each triangle <= max_size (worst ratio {:.6f})", worst_len ) );
}

// ----------------------------------------------------------------------------

static void test_circle_mutators_cache()
{
  section( "CircleArc mutators keep the cached cos/sin of theta0 in sync" );

  {
    CircleArc A( 0, 0, 0, 1, Utils::m_pi, "a" );
    A.change_curvilinear_origin( Utils::m_pi / 2, Utils::m_pi / 2 );
    check_close( A.tx_begin(), std::cos( Utils::m_pi / 2 ), 1e-15, "change_curvilinear_origin(pi/2): tx_begin = cos(pi/2)" );
    check_close( A.ty_begin(), 1.0, 1e-15, "change_curvilinear_origin(pi/2): ty_begin = 1" );
    check_close( A.nx_begin_ISO(), -1.0, 1e-15, "change_curvilinear_origin(pi/2): nx_begin_ISO = -1" );
    check_close( A.ny_begin_ISO(), 0.0, 1e-15, "change_curvilinear_origin(pi/2): ny_begin_ISO = 0" );
  }

  struct Mut
  {
    string                       name;
    function<void( CircleArc & )> f;
  };
  vector<Mut> muts{
    { "translate", []( CircleArc & C ) { C.translate( 3, 2 ); } },
    { "rotate", []( CircleArc & C ) { C.rotate( 0.9, 0.5, -0.3 ); } },
    { "scale", []( CircleArc & C ) { C.scale( 1.7 ); } },
    { "reverse", []( CircleArc & C ) { C.reverse(); } },
    { "change_origin", []( CircleArc & C ) { C.change_origin( -2, 1.5 ); } },
    { "trim", []( CircleArc & C ) { C.trim( 0.4, 1.6 ); } },
    { "change_curvilinear_origin", []( CircleArc & C ) { C.change_curvilinear_origin( 0.5, 1.0 ); } },
    { "change_curvilinear_origin(k<0)", []( CircleArc & C ) { C.scale( 1.0 ); C.reverse(); C.change_curvilinear_origin( 0.7, 0.9 ); } },
    { "build", []( CircleArc & C ) { C.build( 1, -1, 2.2, -0.6, 1.3 ); } },
    { "build_G1", []( CircleArc & C ) { C.build_G1( 0.5, 0.5, 1.1, 2.0, 1.2 ); } },
    { "build_3P", []( CircleArc & C ) { C.build_3P( 0.0, 0.0, 1.0, 0.5, 2.0, 0.0 ); } },
    { "build(LineSegment)", []( CircleArc & C ) { LineSegment const LS( 0.1, 0.2, 1.3, 2.0, "l" ); C.build( LS ); } },
    { "operator=", []( CircleArc & C ) { CircleArc const D( 1, 2, 2.5, 0.3, 2.0, "d" ); C = D; } } };

  for ( auto const & m : muts )
  {
    CircleArc A( 0.3, -0.2, 0.7, 0.8, 2.0, "a" );
    m.f( A );
    // an equivalent arc built from scratch from the geometric data of A
    CircleArc const B( A.x_begin(), A.y_begin(), A.theta_begin(), A.kappa_begin(), A.length(), "b" );
    check_close( A.tx_begin(), std::cos( A.theta_begin() ), 1e-15, m.name + ": tx_begin = cos(theta_begin)" );
    check_close( A.ty_begin(), std::sin( A.theta_begin() ), 1e-15, m.name + ": ty_begin = sin(theta_begin)" );
    check_close( A.nx_begin_ISO(), -std::sin( A.theta_begin() ), 1e-15, m.name + ": nx_begin_ISO = -sin(theta_begin)" );
    check_close( A.ny_begin_ISO(), std::cos( A.theta_begin() ), 1e-15, m.name + ": ny_begin_ISO = cos(theta_begin)" );
    double worst{ 0 };
    int    bad_idx{ 0 };
    for ( auto const & q : vector<array<double, 2>>{ { 2, 1.5 }, { -0.5, 0.4 }, { 0.3, -1 } } )
      for ( double const offs : { 0.0, 0.3, -0.2 } )
      {
        real_type xa, ya, sa, ta, da, xb, yb, sb, tb, db;
        integer const ia{ A.closest_point_ISO( q[0], q[1], offs, xa, ya, sa, ta, da ) };
        integer const ib{ B.closest_point_ISO( q[0], q[1], offs, xb, yb, sb, tb, db ) };
        if ( ia != ib ) ++bad_idx;
        worst = std::max( { worst, std::abs( xa - xb ), std::abs( ya - yb ), std::abs( sa - sb ), std::abs( da - db ) } );
      }
    check( bad_idx == 0 && worst < 1e-12, fmt::format( "{}: closest_point_ISO with offset equals that of a freshly built arc (max diff {:.2e})", m.name, worst ) );
  }
}

// ----------------------------------------------------------------------------

// reference values of Atanc_D, Atanc_DD, Atanc_DDD computed in 70 digit decimal arithmetic
// from the closed forms (exact rational arithmetic of the Taylor series gives the same digits)
static void test_atanc_derivatives()
{
  section( "Atanc_D, Atanc_DD, Atanc_DDD vs 70 digit reference (series near the origin, closed form far from it)" );

  struct Ref
  {
    double x, d, dd, ddd;
  };
  static Ref const table[]{
    { 1e-08, -6.66666666666666597897e-09, -6.66666666666666407615e-01, 4.79999999999999864459e-08 },
    { 1e-06, -6.66666666665866684466e-07, -6.66666666664266660547e-01, 4.79999999998285668297e-06 },
    { 0.0001, -6.66666658666666839001e-05, -6.66666642666667086381e-01, 4.79999982857143270808e-04 },
    { 0.001, -6.66665866667523867098e-04, -6.66664266670952354588e-01, 4.79998285718019092327e-03 },
    { 0.01, -6.66586675237206428141e-03, -6.66426709517588089504e-01, 4.79828608755360347393e-02 },
    { 0.03, -1.99784208091493067916e-02, -6.64510133564600202760e-01, 1.43538048627647935040e-01 },
    { 0.05, -3.32336004978028218271e-02, -6.60693355477343757798e-01, 2.37868758585054684840e-01 },
    { 0.1, -6.58751501063017524951e-02, -6.43089096687806782704e-01, 4.63224030837902533975e-01 },
    { 0.2, -1.27196688554711279107e-01, -5.77145540488390285105e-01, 8.34015151021803347042e-01 },
    { 0.3, -1.80304851996688386695e-01, -4.81327639888530889323e-01, 1.05531679592146288016e+00 },
    { 0.4, -2.22992443159177100576e-01, -3.71363586820047941739e-01, 1.11951694994284811635e+00 },
    { 0.49, -2.51920983610400939234e-01, -2.72269725684100627472e-01, 1.06833056140597837391e+00 },
    { 0.5, -2.54590436003224451778e-01, -2.61638255987102164024e-01, 1.05782953592261286246e+00 },
    { 0.51, -2.57154111925412987016e-01, -2.51115728173813779200e-01, 1.04655053284088483956e+00 },
    { 0.55, -2.66374663431198699381e-01, -2.10258247763495137450e-01, 9.94641723665505295138e-01 },
    { 0.59, -2.74004932709244641842e-01, -1.71658903028793330403e-01, 9.34135515702488539169e-01 },
    { 0.6, -2.75675082450969055614e-01, -1.62397937389503393968e-01, 9.18000949584059422470e-01 },
    { 0.61, -2.77253434762909423128e-01, -1.53299950183901134704e-01, 9.01546493194313347530e-01 },
    { 0.65, -2.82682170594663162433e-01, -1.18592112140662675479e-01, 8.33293929690054335779e-01 },
    { 0.69, -2.86777931895147220054e-01, -8.66660964356554680554e-02, 7.62804078992467604614e-01 },
    { 0.7, -2.87606748308342485831e-01, -7.91267550118706364248e-02, 7.45063227285153506507e-01 },
    { 0.71, -2.88361058341004672378e-01, -7.17648088486158852728e-02, 7.27329239693498275088e-01 },
    { 0.75, -2.90668637854727796022e-01, -4.40836323873925392536e-02, 6.56931862882903505607e-01 },
    { 0.8, -2.92087600273081504643e-01, -1.33859963428761760684e-02, 5.71627819565918016131e-01 },
    { 0.9, -2.90836460155226073088e-01, 3.58212692697184795221e-02, 4.16500756819251527485e-01 },
    { 1.0, -2.85398163397448334511e-01, 7.07963267948966135101e-02, 2.87611019615310159470e-01 },
    { 1.2, -2.66843591603936669543e-01, 1.08808118049918661763e-01, 1.08885301966296144105e-01 },
    { 1.5, -2.31669005203941125171e-01, 1.19542894512552663744e-01, -1.57509384713198606620e-02 },
    { 2.0, -1.76787179448522624448e-01, 9.67871794485226227822e-02, -5.71807691727839392803e-02 },
    { 3.0, -1.05449530266472718543e-01, 5.02996868443151418093e-02, -3.29663535109818092717e-02 },
    { 5.0, -4.72437229854929391371e-02, 1.59389093125403731588e-02, -7.87923088565804265182e-03 },
    { 10.0, -1.37211777331363565108e-02, 2.54817633674588690448e-03, -7.06411610177692982429e-04 }
  };
  // series are used for |x| < 0.5 (D), 0.6 (DD), 0.7 (DDD)
  double const sw[3]{ 0.5, 0.6, 0.7 };
  double       worst_series[3]{ 0, 0, 0 }, worst_closed[3]{ 0, 0, 0 };
  for ( Ref const & r : table )
    for ( double const sgn : { 1.0, -1.0 } )
    {
      double const x{ sgn * r.x };
      double const val[3]{ Atanc_D( x ), Atanc_DD( x ), Atanc_DDD( x ) };
      // parity: D and DDD are odd, DD is even
      double const ref[3]{ sgn * r.d, r.dd, sgn * r.ddd };
      for ( int i = 0; i < 3; ++i )
      {
        double const err{ std::abs( val[i] - ref[i] ) };
        if ( r.x < sw[i] )
          worst_series[i] = std::max( worst_series[i], err / std::abs( ref[i] ) );
        else
          worst_closed[i] = std::max( worst_closed[i], err / std::max( std::abs( ref[i] ), 0.05 ) );
      }
    }
  static char const * const names[3]{ "Atanc_D", "Atanc_DD", "Atanc_DDD" };
  for ( int i = 0; i < 3; ++i )
  {
    check( worst_series[i] <= 4e-15, fmt::format( "{} series region (|x| < {}): max relative error {:.2e} <= 4e-15", names[i], sw[i], worst_series[i] ) );
    check( worst_closed[i] <= 2e-14, fmt::format( "{} closed form region: max error / max(|ref|,0.05) {:.2e} <= 2e-14", names[i], worst_closed[i] ) );
  }

  // x = 0 and the symmetry of the functions
  check( Atanc_D( 0.0 ) == 0.0 && Atanc_DDD( 0.0 ) == 0.0, "Atanc_D(0) = Atanc_DDD(0) = 0" );
  check_close( Atanc_DD( 0.0 ), -2.0 / 3.0, 1e-16, "Atanc_DD(0) = -2/3" );
  bool sym{ true };
  for ( double x : { 1e-9, 0.01, 0.2, 0.49, 0.55, 0.65, 0.9, 4.0 } )
    sym = sym && Atanc_D( -x ) == -Atanc_D( x ) && Atanc_DD( -x ) == Atanc_DD( x ) && Atanc_DDD( -x ) == -Atanc_DDD( x );
  check( sym, "Atanc_D/DDD odd and Atanc_DD even (bitwise)" );

  // continuity at the switches: the jump is the rounding error of the closed form
  for ( int i = 0; i < 3; ++i )
  {
    double const lo{ std::nextafter( sw[i], 0.0 ) };
    double const hi{ std::nextafter( sw[i], 1.0 ) };
    double const f_lo{ i == 0 ? Atanc_D( lo ) : i == 1 ? Atanc_DD( lo ) : Atanc_DDD( lo ) };
    double const f_hi{ i == 0 ? Atanc_D( hi ) : i == 1 ? Atanc_DD( hi ) : Atanc_DDD( hi ) };
    double const jump{ std::abs( f_hi - f_lo ) };
    check( jump <= 2e-14 * std::max( std::abs( f_lo ), 0.05 ), fmt::format( "{} continuous at {:g} (jump {:.2e})", names[i], sw[i], jump ) );
  }

  // Atanc_D, Atanc_DD, Atanc_DDD are derivatives of Atanc, Atanc_D, Atanc_DD (central differences, h = 1e-4)
  for ( double x : { 0.01, 0.3, 0.55, 0.65, 0.75, 2.0 } )
  {
    double const h{ 1e-4 };
    check_close( Atanc_D( x ), ( Atanc( x + h ) - Atanc( x - h ) ) / ( 2 * h ), 1e-8, fmt::format( "Atanc_D({:g}) vs central difference of Atanc", x ) );
    check_close( Atanc_DD( x ), ( Atanc_D( x + h ) - Atanc_D( x - h ) ) / ( 2 * h ), 1e-8, fmt::format( "Atanc_DD({:g}) vs central difference of Atanc_D", x ) );
    check_close( Atanc_DDD( x ), ( Atanc_DD( x + h ) - Atanc_DD( x - h ) ) / ( 2 * h ), 1e-7, fmt::format( "Atanc_DDD({:g}) vs central difference of Atanc_DD", x ) );
  }
}

// ============================================================================
// CircleArc intersect/collision (plain and ISO offset) with the crossing exactly at an end of the arc:
// intersectCircleCircle reduces the abscissa to [0,period], so a crossing at s = 0 may come back as
// s ~ period (rejected before the fix in about 40% of the cases).  At s = L the root of
// intersectCircleCircle has an error of up to ~1e-13, above the tolerance 100*eps*L: a few crossings
// exactly at s = L are still missed (as before the fix); they are only counted, not checked.
// ============================================================================

static void test_circle_intersect_at_ends()
{
  section( "CircleArc intersect/collision(_ISO): crossing exactly at s = 0 and s = L of the arc" );
  int n_tot = 0, n_miss = 0, n_col = 0, n_wrong_s = 0, n_tot_L = 0, n_miss_L = 0;
  for ( double const delta : { 0.0, 1.0 } )
    for ( double const kA : { 1.0, -1.0, 0.5, -2.0 } )
      for ( double phi = 0.3; phi < 2.85; phi += 0.05 )
        for ( double const kB : { 0.3, -0.7 } )
          for ( double const offs : { 0.0, 0.2, -0.15 } )
          {
            CircleArc A( 0, 0, 0.3, kA, 1.0, "A" );
            double    px, py;
            A.eval_ISO( delta, offs, px, py );
            double const th{ A.theta( delta ) + phi };
            CircleArc    B( "B" );
            B.build_3P(
              px - 0.5 * std::cos( th ), py - 0.5 * std::sin( th ), px, py,
              px + 0.5 * std::cos( th + 0.5 * kB ), py + 0.5 * std::sin( th + 0.5 * kB ) );
            IntersectList il;
            bool          col;
            if ( offs == 0 ) { A.intersect( B, il ); col = A.collision( B ); }
            else { A.intersect_ISO( offs, B, 0, il ); col = A.collision_ISO( offs, B, 0 ); }
            bool found{ false };
            for ( auto const & p : il )
            {
              if ( std::abs( p.first - delta ) < 1e-9 ) found = true;
              if ( p.first < -1e-12 || p.first > 1 + 1e-12 ) ++n_wrong_s;  // never outside the arc
            }
            if ( delta == 0 )
            {
              ++n_tot;
              if ( !found ) ++n_miss;
              if ( !col ) ++n_col;
            }
            else
            {
              ++n_tot_L;
              if ( !found ) ++n_miss_L;
            }
          }
  check( n_miss == 0, fmt::format( "{} configurations: intersection at s = 0 of the arc found, {} missed", n_tot, n_miss ) );
  check( n_col == 0, fmt::format( "{} configurations: collision at s = 0 detected, {} missed", n_tot, n_col ) );
  fmt::print( "  [info] crossing at s = L: {}/{} missed (root error ~1e-13 > tolerance 100*eps*L)\n", n_miss_L, n_tot_L );
  check( n_wrong_s == 0, fmt::format( "abscissae returned outside [0,L]: {}", n_wrong_s ) );

  // a crossing just outside the arc (s = -1e-9) is not reported at s ~ 0
  CircleArc A( 0, 0, 0.3, 1.0, 1.0, "A" );
  double    px, py;
  A.eval( -1e-9, px, py );
  double const th{ A.theta( -1e-9 ) + 1.2 };
  CircleArc    B( "B" );
  B.build_3P( px - 0.1 * std::cos( th ), py - 0.1 * std::sin( th ), px, py, px + 0.1 * std::cos( th ), py + 0.1 * std::sin( th ) + 1e-6 );
  IntersectList il;
  A.intersect( B, il );
  check( il.empty(), fmt::format( "crossing at s = -1e-9 (outside the arc): {} intersections (expected 0)", il.size() ) );

  // nearly straight arc (period 2pi/|k| ~ 6e12): the reduction to [0,period] rounded s = -0.5 to the
  // period and s = -tiny to it as well; both must be handled with the unreduced abscissa
  for ( double const k : { 1e-12, -1e-12, 0.0 } )
  {
    CircleArc S( 0.1, 0.2, 0.7, k, 1.0, "S" );
    for ( double const s0 : { 0.0, -0.5, 1.0, 1.5 } )
    {
      double qx, qy;
      S.eval( s0, qx, qy );
      double const tt{ S.theta( s0 ) + 1.1 };
      CircleArc    T( "T" );
      T.build_3P( qx - 0.3 * std::cos( tt ), qy - 0.3 * std::sin( tt ), qx, qy, qx + 0.3 * std::cos( tt + 0.05 ), qy + 0.3 * std::sin( tt + 0.05 ) );
      IntersectList il2;
      S.intersect( T, il2 );
      bool const inside{ s0 >= 0 && s0 <= 1 };
      bool       ok{ il2.size() == ( inside ? 1u : 0u ) };
      if ( inside && ok ) ok = std::abs( il2[0].first - s0 ) < 1e-12;
      check( ok && S.collision( T ) == inside,
             fmt::format( "k = {:g}, crossing at s = {:g}: {} intersections (expected {})", k, s0, il2.size(), inside ? 1 : 0 ) );
    }
  }
}

// ============================================================================

int main()
{
  try
  {
    test_fresnel();
    test_fresnel_table();
    test_derivatives();
    test_jerk_snap();
    test_offset_scale();
    test_atanc();
    test_circle_build_G1();
    test_closest_point_offset();
    test_collision_symmetry();
    test_aabb_rebuild();
    test_clothoid_mutators();
    test_circle_triangles();
    test_biarc_offset_closest_point();
    test_evaluate_offset_curvature();
    test_circle_triangles_max_size();
    test_circle_mutators_cache();
    test_atanc_derivatives();
    test_circle_intersect_at_ends();
  }
  catch ( std::exception const & e )
  {
    fmt::print( "\nUNEXPECTED EXCEPTION: {}\n", e.what() );
    return 2;
  }
  fmt::print( "\n{} checks, {} failed\n", g_checks, g_failed );
  return g_failed == 0 ? 0 : 1;
}
