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
// Regression checks for ClothoidList, BiarcList, PolyLine, Dubins, Dubins3p.
//
// Every check prints what is verified and the values involved; the program
// returns non-zero if at least one check fails (or an unexpected exception is
// thrown). The expected values are computed independently of the code under
// test (closed forms, other classes, or values derived by hand).
//

#include "Clothoids.hh"
#include "Clothoids_fmt.hh"

#include <cmath>
#include <functional>
#include <limits>
#include <random>
#include <string>
#include <vector>

using namespace G2lib;
using std::string;
using std::vector;

namespace
{

  int g_nchecks{ 0 };
  int g_nfail{ 0 };

  // optional command line argument: run only the sections whose title starts with it ("6.", "smooth")
  string g_only;

  void check( bool const ok, string const & what )
  {
    ++g_nchecks;
    if ( !ok ) ++g_nfail;
    fmt::print( "    [{}] {}\n", ok ? "PASS" : "FAIL", what );
  }

  void check_near( string const & what, real_type const got, real_type const expected, real_type const tol )
  {
    bool const ok = std::abs( got - expected ) <= tol;
    ++g_nchecks;
    if ( !ok ) ++g_nfail;
    fmt::print(
      "    [{}] {}: got {:.12g}, expected {:.12g} (tol {:.1e})\n",
      ok ? "PASS" : "FAIL",
      what,
      got,
      expected,
      tol );
  }

  // run a block of checks, an escaping exception is a failure
  void section( string const & title, std::function<void()> const & fun )
  {
    if ( !g_only.empty() && title.rfind( g_only, 0 ) != 0 ) return;
    fmt::print( "\n== {}\n", title );
    try
    {
      fun();
    }
    catch ( std::exception const & e )
    {
      check( false, fmt::format( "unexpected exception: {}", e.what() ) );
    }
    catch ( ... )
    {
      check( false, "unexpected unknown exception" );
    }
  }

  LineSegment make_line( real_type const x0, real_type const y0, real_type const x1, real_type const y1 )
  {
    LineSegment L( "l" );
    L.build_2P( x0, y0, x1, y1 );
    return L;
  }

  // three unit segments on the x axis
  void line3( ClothoidList & CL )
  {
    CL.push_back( make_line( 0, 0, 1, 0 ) );
    CL.push_back( make_line( 1, 0, 2, 0 ) );
    CL.push_back( make_line( 2, 0, 3, 0 ) );
  }

  // OR of the 'collision' of every couple of arcs (independent of the container class)
  bool any_arc_collision( vector<CircleArc> const & A, vector<CircleArc> const & B )
  {
    for ( auto const & a : A )
      for ( auto const & b : B )
        if ( a.collision( b ) ) return true;
    return false;
  }

  // ---------------------------------------------------------------------------
  // 1. ClothoidList::push_back( BiarcList )
  // ---------------------------------------------------------------------------
  void test_clothoidlist_from_biarclist()
  {
    BiarcList  BL( "bl" );
    real_type  x[3]{ 0, 2, 4 };
    real_type  y[3]{ 0, 1, 0 };
    bool const ok = BL.build_G1( 3, x, y );
    check( ok, "BiarcList::build_G1 through (0,0),(2,1),(4,0)" );
    ClothoidList CL( BL );
    check_near( "length CL(BL) == BL", CL.length(), BL.length(), 1e-12 );
    check_near( "x_end", CL.x_end(), BL.x_end(), 1e-12 );
    check_near( "y_end", CL.y_end(), BL.y_end(), 1e-12 );
    check( CL.num_segments() == 2 * BL.num_segments(), "two clothoids per biarc" );
    real_type const L = BL.length();
    check_near( "X(0.9 L) of the BiarcList (value found by hand reproduction)", BL.X( 0.9 * L ), 3.602845, 1e-6 );
    real_type maxerr{ 0 };
    for ( int i = 0; i <= 100; ++i )
    {
      real_type const s = L * i / 100;
      maxerr            = std::max( maxerr, std::abs( CL.X( s ) - BL.X( s ) ) );
      maxerr            = std::max( maxerr, std::abs( CL.Y( s ) - BL.Y( s ) ) );
    }
    check_near( "max |CL(s)-BL(s)| over 101 samples", maxerr, 0, 1e-9 );

    // appending to a non empty list keeps the nodes consistent
    ClothoidList CL2( "cl2" );
    CL2.push_back( make_line( -1, 0, 0, 0 ) );
    CL2.push_back( BL );
    check_near( "length after appending a BiarcList", CL2.length(), 1 + BL.length(), 1e-12 );
    check_near( "X(1+0.9L)", CL2.X( 1 + 0.9 * L ), BL.X( 0.9 * L ), 1e-9 );
  }

  // ---------------------------------------------------------------------------
  // 2. PolyLine in place trim
  // ---------------------------------------------------------------------------
  void test_polyline_trim()
  {
    {
      PolyLine  P( "p" );
      real_type x[4]{ 0, 1, 2, 3 };
      real_type y[4]{ 0, 0, 0, 0 };
      P.build( 4, x, y );
      P.trim( 1.25, 1.75 );
      check_near( "length after trim(1.25,1.75)", P.length(), 0.5, 1e-14 );
      check_near( "x_begin", P.x_begin(), 1.25, 1e-14 );
      check_near( "x_end", P.x_end(), 1.75, 1e-14 );
      check( P.num_segments() == 1, "one segment left" );
      check_near( "theta(0.25) (no out of bound read)", P.theta( 0.25 ), 0, 1e-14 );
      check_near( "theta(1e3) (beyond the end)", P.theta( 1e3 ), 0, 1e-14 );
      check_near( "X(0.25)", P.X( 0.25 ), 1.5, 1e-14 );
      // after the trim a push_back must start from the new end point
      P.push_back( 2.75, 0 );
      check_near( "length after push_back", P.length(), 1.5, 1e-14 );
      check_near( "x_end after push_back", P.x_end(), 2.75, 1e-14 );
    }
    {
      // L shaped polyline, unit segments: (0,0)-(1,0)-(1,1)-(2,1)
      PolyLine  P( "p" );
      real_type x[4]{ 0, 1, 1, 2 };
      real_type y[4]{ 0, 0, 1, 1 };
      P.build( 4, x, y );
      P.trim( 0.5, 2.5 );
      check_near( "length after trim(0.5,2.5)", P.length(), 2, 1e-14 );
      check_near( "x_begin", P.x_begin(), 0.5, 1e-14 );
      check_near( "y_begin", P.y_begin(), 0, 1e-14 );
      check_near( "x_end", P.x_end(), 1.5, 1e-14 );
      check_near( "y_end", P.y_end(), 1, 1e-14 );
      check_near( "theta(0.2)", P.theta( 0.2 ), 0, 1e-14 );
      check_near( "theta(0.7)", P.theta( 0.7 ), Utils::m_pi / 2, 1e-14 );
      check_near( "theta(1.9)", P.theta( 1.9 ), 0, 1e-14 );
      check_near( "X(1.0) (corner (1,0)->(1,1) at s=0.5, s=1 is (1,0.5))", P.X( 1.0 ), 1, 1e-14 );
      check_near( "Y(1.0)", P.Y( 1.0 ), 0.5, 1e-14 );
    }
    {
      // trim into a new polyline: origin must be the trimmed begin
      PolyLine  P( "p" );
      real_type x[4]{ 0, 1, 2, 3 };
      real_type y[4]{ 0, 0, 0, 0 };
      P.build( 4, x, y );
      PolyLine N( "n" );
      P.trim( 1, 2.5, N );
      check_near( "trim(1,2.5,N): length", N.length(), 1.5, 1e-14 );
      check_near( "trim(1,2.5,N): x_begin", N.x_begin(), 1, 1e-14 );
      check_near( "trim(1,2.5,N): x_end", N.x_end(), 2.5, 1e-14 );
      check_near( "original untouched", P.length(), 3, 1e-14 );
    }
  }

  // ---------------------------------------------------------------------------
  // 3. BiarcList::trim
  // ---------------------------------------------------------------------------
  void test_biarclist_trim()
  {
    BiarcList BL( "bl" );
    BL.push_back( make_line( 0, 0, 1, 0 ) );
    BL.push_back( make_line( 1, 0, 3, 0 ) );
    check_near( "length before trim", BL.length(), 3, 1e-14 );
    BL.trim( 0.5, 2.5 );
    check_near( "length after trim(0.5,2.5)", BL.length(), 2, 1e-14 );
    check_near( "x_begin", BL.x_begin(), 0.5, 1e-14 );
    check_near( "x_end", BL.x_end(), 2.5, 1e-14 );
    check_near( "X(0.5): node between the two biarcs", BL.X( 0.5 ), 1, 1e-14 );
    check_near( "X(1.25)", BL.X( 1.25 ), 1.75, 1e-14 );
  }

  // ---------------------------------------------------------------------------
  // 4. stale caches (AABB tree, PolyLine end point)
  // ---------------------------------------------------------------------------
  void test_stale_caches()
  {
    real_type X, Y, s, t, d;
    {
      ClothoidList CL( "c" );
      CL.push_back( make_line( 0, 0, 1, 0 ) );
      CL.closest_point_ISO( 5, 0, X, Y, s, t, d );
      check_near( "ClothoidList: dist from (5,0)", d, 4, 1e-12 );
      CL.push_back_G1( 5, 0, 0 );
      CL.closest_point_ISO( 5, 0, X, Y, s, t, d );
      check_near( "ClothoidList: dist from (5,0) after push_back_G1", d, 0, 1e-9 );

      CL.translate( 0, 10 );
      CL.closest_point_ISO( 3, 10, X, Y, s, t, d );
      check_near( "ClothoidList: dist from (3,10) after translate(0,10)", d, 0, 1e-9 );
      CL.rotate( Utils::m_pi / 2, 0, 10 );  // the segment now goes along y, from (0,10)
      CL.closest_point_ISO( 0, 13, X, Y, s, t, d );
      check_near( "ClothoidList: dist from (0,13) after rotate", d, 0, 1e-9 );
      CL.scale( 2 );
      CL.closest_point_ISO( 0, 18, X, Y, s, t, d );
      check_near( "ClothoidList: dist from (0,18) after scale(2)", d, 0, 1e-9 );
    }
    {
      ClothoidList CL( "c" );
      CL.push_back( make_line( 0, 0, 1, 0 ) );
      CL.push_back( make_line( 1, 0, 1, 1 ) );
      CL.closest_point_ISO( 1, 1, X, Y, s, t, d );
      check_near( "ClothoidList: s of (1,1) before reverse", s, 2, 1e-9 );
      CL.reverse();
      CL.closest_point_ISO( 1, 1, X, Y, s, t, d );
      check_near( "ClothoidList: s of (1,1) after reverse", s, 0, 1e-9 );
      CL.change_origin( 5, 5 );
      CL.closest_point_ISO( 5, 5, X, Y, s, t, d );
      check_near( "ClothoidList: dist from (5,5) after change_origin", d, 0, 1e-9 );
      CL.trim( 0.5, 1.5 );
      CL.closest_point_ISO( 5, 5, X, Y, s, t, d );
      check( d > 0.4, fmt::format( "ClothoidList: (5,5) is no more on the trimmed curve (dist {:.6g})", d ) );
    }
    {
      BiarcList BL( "b" );
      BL.push_back( make_line( 0, 0, 1, 0 ) );
      BL.closest_point_ISO( 5, 0, X, Y, s, t, d );
      check_near( "BiarcList: dist from (5,0)", d, 4, 1e-12 );
      BL.push_back( make_line( 1, 0, 5, 0 ) );
      BL.closest_point_ISO( 5, 0, X, Y, s, t, d );
      check_near( "BiarcList: dist from (5,0) after push_back", d, 0, 1e-9 );
      BL.translate( 0, 10 );
      BL.closest_point_ISO( 3, 10, X, Y, s, t, d );
      check_near( "BiarcList: dist from (3,10) after translate(0,10)", d, 0, 1e-9 );
      BL.reverse();
      BL.closest_point_ISO( 5, 10, X, Y, s, t, d );
      check_near( "BiarcList: s of (5,10) after reverse", s, 0, 1e-9 );
    }
    {
      PolyLine P( "p" );
      P.build( 2, vector<real_type>{ 0, 1 }.data(), vector<real_type>{ 0, 0 }.data() );
      P.closest_point_ISO( 5, 0, X, Y, s, t, d );
      check_near( "PolyLine: dist from (5,0)", d, 4, 1e-12 );
      P.push_back( 5, 0 );
      P.closest_point_ISO( 5, 0, X, Y, s, t, d );
      check_near( "PolyLine: dist from (5,0) after push_back", d, 0, 1e-12 );
      real_type xmin, ymin, xmax, ymax;
      P.translate( 0, 10 );
      P.bbox( xmin, ymin, xmax, ymax );
      check_near( "PolyLine: bbox ymin after translate", ymin, 10, 1e-12 );
      check_near( "PolyLine: bbox ymax after translate", ymax, 10, 1e-12 );
      P.closest_point_ISO( 3, 10, X, Y, s, t, d );
      check_near( "PolyLine: dist from (3,10) after translate", d, 0, 1e-12 );
      check_near( "PolyLine: x_end after translate", P.x_end(), 5, 1e-12 );
      check_near( "PolyLine: y_end after translate", P.y_end(), 10, 1e-12 );
      // push_back must continue from the TRANSLATED end point
      P.push_back( 6, 10 );
      check_near( "PolyLine: length after translate+push_back", P.length(), 6, 1e-12 );
      check_near( "PolyLine: last segment starts at the translated end", P.getSegment( 2 ).x_begin(), 5, 1e-12 );
      check_near( "PolyLine: last segment starts at the translated end (y)", P.getSegment( 2 ).y_begin(), 10, 1e-12 );
      // rotate by 90 degrees around (5,10): the end point (6,10) goes to (5,11)
      P.rotate( Utils::m_pi / 2, 5, 10 );
      check_near( "PolyLine: x_end after rotate", P.x_end(), 5, 1e-12 );
      check_near( "PolyLine: y_end after rotate", P.y_end(), 11, 1e-12 );
      P.push_back( 5, 12 );
      check_near( "PolyLine: push_back after rotate starts from the rotated end", P.getSegment( 3 ).y_begin(), 11, 1e-12 );
      // reverse: the end point is the old begin point
      P.reverse();
      check_near( "PolyLine: end after reverse (x)", P.x_end(), P.getSegment( P.num_segments() - 1 ).x_end(), 1e-12 );
      P.push_back( 100, 100 );
      check_near(
        "PolyLine: push_back after reverse starts from the new end",
        P.getSegment( P.num_segments() - 1 ).x_begin(),
        P.getSegment( P.num_segments() - 2 ).x_end(),
        1e-12 );
    }
  }

  // ---------------------------------------------------------------------------
  // 5. triangle vectors only appended (noAABBtree)
  // ---------------------------------------------------------------------------
  void test_intersect_twice_no_aabb()
  {
    noAABBtree();
    try
    {
      {
        ClothoidList A( "a" ), B( "b" );
        A.push_back( make_line( 0, 0, 2, 0 ) );
        B.push_back( make_line( 1, -1, 1, 1 ) );
        IntersectList il;
        A.intersect( &B, il );
        size_t const n1 = il.size();
        il.clear();
        A.intersect( &B, il );
        size_t const n2 = il.size();
        check( n1 == 1 && n2 == 1, fmt::format( "ClothoidList noAABB: #intersections first={} second={} (expected 1,1)", n1, n2 ) );
        if ( !il.empty() )
        {
          check_near( "ClothoidList noAABB: s on A", il.front().first, 1, 1e-9 );
          check_near( "ClothoidList noAABB: s on B", il.front().second, 1, 1e-9 );
        }
        // the cached tree must stay consistent after a noAABB intersection
        yesAABBtree();
        real_type X, Y, s, t, d;
        A.closest_point_ISO( 1, 3, X, Y, s, t, d );
        check_near( "ClothoidList: closest point after noAABB intersect", d, 3, 1e-12 );
        noAABBtree();
      }
      {
        BiarcList A( "a" ), B( "b" );
        A.push_back( make_line( 0, 0, 2, 0 ) );
        B.push_back( make_line( 0.5, -1, 0.5, 3 )  /* crossing away from the biarc junctions */ );
        IntersectList il;
        A.intersect( &B, il );
        size_t const n1 = il.size();
        il.clear();
        A.intersect( &B, il );
        size_t const n2 = il.size();
        check( n1 == 1 && n2 == 1, fmt::format( "BiarcList noAABB: #intersections first={} second={} (expected 1,1)", n1, n2 ) );
      }
      {
        PolyLine  A( "a" ), B( "b" );
        real_type xa[2]{ 0, 2 }, ya[2]{ 0, 0 }, xb[2]{ 1, 1 }, yb[2]{ -1, 1 };
        A.build( 2, xa, ya );
        B.build( 2, xb, yb );
        vector<real_type> s0, s1;
        A.intersect( B, s0, s1 );
        A.intersect( B, s0, s1 );
        check( s0.size() == 1, fmt::format( "PolyLine noAABB: intersect called twice with the same vectors gives {} (expected 1)", s0.size() ) );
        yesAABBtree();
        A.intersect( B, s0, s1 );
        check( s0.size() == 1, fmt::format( "PolyLine AABB: same vectors reused gives {} (expected 1)", s0.size() ) );
      }
    }
    catch ( ... )
    {
      yesAABBtree();
      throw;
    }
    yesAABBtree();
  }

  // ---------------------------------------------------------------------------
  // 6. ClothoidList::closest_point_in_s_range_ISO
  // ---------------------------------------------------------------------------
  void test_closest_in_s_range()
  {
    ClothoidList CL( "c" );
    line3( CL );
    real_type X, Y, s, t, d;
    integer   ic{ -999 };
    CL.closest_point_in_s_range_ISO( 2.9, 0.1, 0.5, 2.2, X, Y, s, t, d, ic );
    check_near( "s in [0.5,2.2] for q=(2.9,0.1)", s, 2.2, 1e-9 );
    check_near( "dist", d, std::hypot( 0.7, 0.1 ), 1e-9 );
    check( ic == 2, fmt::format( "icurve = {} (expected 2)", ic ) );

    ic = -999;
    CL.closest_point_in_s_range_ISO( 0.7, 0.1, 0.5, 0.9, X, Y, s, t, d, ic );
    check_near( "same segment: s", s, 0.7, 1e-9 );
    check( ic == 0, fmt::format( "same segment: icurve = {} (expected 0)", ic ) );

    ic = -999;
    CL.closest_point_in_s_range_ISO( 1.5, 0.2, 0.5, 2.5, X, Y, s, t, d, ic );
    check_near( "full middle segment: s", s, 1.5, 1e-9 );
    check_near( "full middle segment: dist", d, 0.2, 1e-9 );
    check( ic == 1, fmt::format( "full middle segment: icurve = {} (expected 1)", ic ) );

    ic = -999;
    CL.closest_point_in_s_range_ISO( 0.1, 0.3, 0.5, 2.5, X, Y, s, t, d, ic );
    check_near( "q before the range: s clipped to s_begin", s, 0.5, 1e-9 );
    check( ic == 0, fmt::format( "q before the range: icurve = {} (expected 0)", ic ) );

    // range wrapping around the end of the list: [2.5,3] U [0,0.5]
    ic = -999;
    CL.closest_point_in_s_range_ISO( 2.7, 0.1, 2.5, 0.5, X, Y, s, t, d, ic );
    check_near( "wrapping range, q on the first part: s", s, 2.7, 1e-9 );
    check( ic == 2, fmt::format( "wrapping range, q on the first part: icurve = {} (expected 2)", ic ) );
    ic = -999;
    CL.closest_point_in_s_range_ISO( 0.3, 0.1, 2.5, 0.5, X, Y, s, t, d, ic );
    check_near( "wrapping range, q on the second part: s", s, 0.3, 1e-9 );
    check( ic == 0, fmt::format( "wrapping range, q on the second part: icurve = {} (expected 0)", ic ) );
    ic = -999;
    CL.closest_point_in_s_range_ISO( 1.2, 0.1, 2.5, 0.5, X, Y, s, t, d, ic );
    check_near( "wrapping range, q in the excluded part: s", s, 0.5, 1e-9 );
  }

  // ---------------------------------------------------------------------------
  // 7. PolyLine closest point (no AABB tree path)
  // ---------------------------------------------------------------------------
  void test_polyline_closest()
  {
    PolyLine  P( "p" );
    real_type x[3]{ 0, 1, 2 };
    real_type y[3]{ 0, 0, 0 };
    P.build( 3, x, y );
    for ( int pass = 0; pass < 2; ++pass )
    {
      if ( pass == 0 )
        noAABBtree();
      else
        yesAABBtree();
      real_type    X, Y, s, t, d;
      integer const ret = P.closest_point_ISO( 1.5, 1, X, Y, s, t, d );
      string const  tag = pass == 0 ? "no AABB" : "AABB";
      check_near( fmt::format( "PolyLine closest ({}): s", tag ), s, 1.5, 1e-12 );
      check_near( fmt::format( "PolyLine closest ({}): X", tag ), X, 1.5, 1e-12 );
      check_near( fmt::format( "PolyLine closest ({}): dist", tag ), d, 1, 1e-12 );
      check( ret >= 0, fmt::format( "PolyLine closest ({}): return value {} is the (non negative) segment index", tag, ret ) );
    }
    yesAABBtree();
  }

  // ---------------------------------------------------------------------------
  // 8. Dubins
  // ---------------------------------------------------------------------------
  string expected_type_string( Dubins const & D )
  {
    string res;
    for ( CircleArc const * C : { &D.C0(), &D.C1(), &D.C2() } )
    {
      real_type const k = C->kappa_begin();
      res += k > 0 ? 'L' : ( k < 0 ? 'R' : 'S' );
    }
    return res;
  }

  void test_dubins()
  {
    Dubins D( "d" );
    check( D.build( 0, 0, 0, 4, 4, 1, 1 ), "Dubins::build(0,0,0,4,4,1,1)" );
    real_type const L = D.length();
    check_near( "length", L, 5.744475, 1e-6 );
    check_near( "length == sum of the arcs", L, D.C0().length() + D.C1().length() + D.C2().length(), 1e-12 );

    // copy through build( Dubins )
    Dubins E( "e" );
    E.build( D );
    check_near( "build(Dubins): length", E.length(), L, 0 );
    check_near( "build(Dubins): length_Dalpha", E.length_Dalpha(), D.length_Dalpha(), 0 );
    check_near( "build(Dubins): length_Dbeta", E.length_Dbeta(), D.length_Dbeta(), 0 );
    check( E.solution_type() == D.solution_type(), "build(Dubins): solution type" );

    // scale
    Dubins F( "f" );
    F.build( D );
    F.scale( 2 );
    check_near( "scale(2): length", F.length(), 2 * L, 1e-12 );
    check_near( "scale(2): x_end", F.x_end(), 8, 1e-12 );
    check_near( "scale(2): y_end", F.y_end(), 8, 1e-12 );
    check_near( "scale(2): C0.end -> C1.begin (x)", F.C0().x_end(), F.C1().x_begin(), 1e-13 );
    check_near( "scale(2): C0.end -> C1.begin (y)", F.C0().y_end(), F.C1().y_begin(), 1e-13 );
    check_near( "scale(2): C1.end -> C2.begin (x)", F.C1().x_end(), F.C2().x_begin(), 1e-13 );
    check_near( "scale(2): C1.end -> C2.begin (y)", F.C1().y_end(), F.C2().y_begin(), 1e-13 );
    {
      // independent reference: the Dubins problem scaled by 2 with k_max/2
      Dubins G( "g" );
      check( G.build( 0, 0, 0, 8, 8, 1, 0.5 ), "reference Dubins(0,0,0,8,8,1,kmax=0.5)" );
      check_near( "scale(2): length vs reference", F.length(), G.length(), 1e-12 );
      check_near( "scale(2): length_Dalpha vs reference", F.length_Dalpha(), G.length_Dalpha(), 1e-12 );
      check_near( "scale(2): length_Dbeta vs reference", F.length_Dbeta(), G.length_Dbeta(), 1e-12 );
      check_near( "scale(2): length1 vs reference", F.length1(), G.length1(), 1e-12 );
      check_near( "scale(2): length2 vs reference", F.length2(), G.length2(), 1e-12 );
    }

    // closest point: sweep along the curve, including the third arc (C1 and C2 of different lengths)
    {
      check(
        std::abs( D.length1() - D.length2() ) > 1e-3,
        fmt::format( "closest point setup: |length1-length2| = {:.6g} > 0", std::abs( D.length1() - D.length2() ) ) );
      real_type maxd{ 0 }, maxs{ 0 };
      for ( int i = 0; i <= 40; ++i )
      {
        real_type const s0 = L * i / 40;
        real_type const qx = D.X( s0 );
        real_type const qy = D.Y( s0 );
        real_type X, Y, s, t, d;
        static_cast<void>( D.closest_point_ISO( qx, qy, X, Y, s, t, d ) );
        maxd = std::max( maxd, d );
        // the returned abscissa must map back to the returned point
        maxs = std::max( maxs, std::hypot( D.X( s ) - X, D.Y( s ) - Y ) );
      }
      check_near( "closest point sweep: max distance", maxd, 0, 1e-9 );
      check_near( "closest point sweep: max |P(s)-closest|", maxs, 0, 1e-9 );
      real_type X, Y, s, t, d;
      static_cast<void>( D.closest_point_ISO( D.X( 0.95 * L ), D.Y( 0.95 * L ), X, Y, s, t, d ) );
      check_near( "closest point on the third arc: s", s, 0.95 * L, 1e-7 );
      static_cast<void>( D.closest_point_ISO( D.X( 0.95 * L ), D.Y( 0.95 * L ), 0, X, Y, s, t, d ) );
      check_near( "closest point (offs=0) on the third arc: s", s, 0.95 * L, 1e-7 );
    }

    // reverse: compare with the Dubins problem solved from scratch on the reversed data
    {
      std::mt19937                           gen( 12345 );
      std::uniform_real_distribution<double> U( -1, 1 );
      int                                    n_tested{ 0 }, n_bad_type{ 0 }, n_bad_string{ 0 };
      real_type                              max_len_err{ 0 }, max_grad_err{ 0 }, max_geo_err{ 0 };
      for ( int k = 0; k < 300; ++k )
      {
        real_type const x0 = 3 * U( gen ), y0 = 3 * U( gen ), th0 = Utils::m_pi * U( gen );
        real_type const x1 = 3 * U( gen ), y1 = 3 * U( gen ), th1 = Utils::m_pi * U( gen );
        real_type const km = 0.5 + std::abs( U( gen ) );
        Dubins          A( "a" );
        if ( !A.build( x0, y0, th0, x1, y1, th1, km ) ) continue;
        if ( expected_type_string( A ) != string( to_string( A.solution_type() ) ) ) ++n_bad_string;
        Dubins R( A );  // copy constructor (does not depend on build( Dubins ))
        R.reverse();
        Dubins Ref( "ref" );
        if ( !Ref.build( x1, y1, th1 + Utils::m_pi, x0, y0, th0 + Utils::m_pi, km ) ) continue;
        ++n_tested;
        if ( R.solution_type() != Ref.solution_type() ) ++n_bad_type;
        if ( expected_type_string( R ) != string( to_string( R.solution_type() ) ) ) ++n_bad_string;
        max_len_err  = std::max( max_len_err, std::abs( R.length() - Ref.length() ) );
        max_grad_err = std::max( max_grad_err, std::abs( R.length_Dalpha() - Ref.length_Dalpha() ) );
        max_grad_err = std::max( max_grad_err, std::abs( R.length_Dbeta() - Ref.length_Dbeta() ) );
        real_type const s = 0.37 * Ref.length();
        max_geo_err       = std::max( max_geo_err, std::hypot( R.X( s ) - Ref.X( s ), R.Y( s ) - Ref.Y( s ) ) );
      }
      fmt::print( "    reverse() tested on {} random Dubins problems\n", n_tested );
      check( n_tested > 250, "reverse(): enough random problems were solved" );
      check( n_bad_type == 0, fmt::format( "reverse(): solution type == type of the reversed problem ({} mismatches)", n_bad_type ) );
      check( n_bad_string == 0, fmt::format( "solution type agrees with the sign of the curvature of the arcs ({} mismatches)", n_bad_string ) );
      check_near( "reverse(): max length difference", max_len_err, 0, 1e-9 );
      check_near( "reverse(): max gradient difference", max_grad_err, 0, 1e-8 );
      check_near( "reverse(): max geometric difference at 0.37 L", max_geo_err, 0, 1e-8 );
    }

    // collision_ISO: the arc C1 of A against the arc C2 of B must be tested
    {
      // search a configuration where ONLY the couple (A.C1, B.C2) collides; the
      // expected value is the OR over the 9 couples of CircleArc::collision
      std::mt19937                           gen( 777 );
      std::uniform_real_distribution<double> U( -1, 1 );
      int                                    n_total{ 0 }, n_mismatch{ 0 }, n_only12{ 0 }, n_only12_missed{ 0 };
      for ( int k = 0; k < 4000; ++k )
      {
        Dubins A( "a" ), B( "b" );
        real_type const km = 1;
        if ( !A.build( 2 * U( gen ), 2 * U( gen ), 4 * U( gen ), 2 * U( gen ), 2 * U( gen ), 4 * U( gen ), km ) ) continue;
        if ( !B.build( 2 * U( gen ), 2 * U( gen ), 4 * U( gen ), 2 * U( gen ), 2 * U( gen ), 4 * U( gen ), km ) ) continue;
        vector<CircleArc> const arcA{ A.C0(), A.C1(), A.C2() };
        vector<CircleArc> const arcB{ B.C0(), B.C1(), B.C2() };
        bool const              expected = any_arc_collision( arcA, arcB );
        bool const              got      = A.collision_ISO( 0, B, 0 );
        ++n_total;
        if ( expected != got ) ++n_mismatch;
        if ( expected )
        {
          // is the (1,2) couple the only one?
          int count{ 0 };
          for ( int i = 0; i < 3; ++i )
            for ( int j = 0; j < 3; ++j )
              if ( arcA[i].collision( arcB[j] ) ) ++count;
          if ( count == 1 && arcA[1].collision( arcB[2] ) )
          {
            ++n_only12;
            if ( !got ) ++n_only12_missed;
          }
        }
      }
      check( n_only12 > 0, fmt::format( "collision_ISO setup: {} random cases where only (A.C1,B.C2) collide", n_only12 ) );
      check( n_only12_missed == 0, fmt::format( "collision_ISO: cases only (A.C1,B.C2) missed = {}", n_only12_missed ) );
      check( n_mismatch == 0, fmt::format( "collision_ISO == OR of the 9 arc/arc collisions on {} random cases ({} mismatches)", n_total, n_mismatch ) );
    }
  }

  // ---------------------------------------------------------------------------
  // 8b. Dubins3p::solution_type_string and 9. collision with a Dubins
  // ---------------------------------------------------------------------------
  void test_dubins3p()
  {
    Dubins3p P( "p" );
    check( P.build( 0, 0, 0, 2, 2, 4, 0, 0, 1.0, Dubins3pBuildType::PATTERN_SEARCH ), "Dubins3p::build (pattern search)" );
    {
      string expected;
      for ( CircleArc const * C : { &P.C0(), &P.C1(), &P.C2(), &P.C3(), &P.C4(), &P.C5() } )
      {
        real_type const k = C->kappa_begin();
        expected += k > 0 ? 'L' : ( k < 0 ? 'R' : 'S' );
      }
      string const got = P.solution_type_string();
      check( got == expected, fmt::format( "solution_type_string() = {} (from the curvatures of the 6 arcs: {})", got, expected ) );
    }

    // collision against a Dubins: no null dereference, value == OR of arc/arc collisions
    Dubins D( "d" );
    check( D.build( 0, 0, 0, 4, 4, 1, 1 ), "Dubins D(0,0,0,4,4,1,1)" );
    vector<CircleArc> const arcP{ P.C0(), P.C1(), P.C2(), P.C3(), P.C4(), P.C5() };
    vector<CircleArc> const arcD{ D.C0(), D.C1(), D.C2() };
    bool const              expected = any_arc_collision( arcP, arcD );
    bool const              c1       = P.collision( &D );
    bool const              c2       = D.collision( &P );
    check( c1 == expected, fmt::format( "Dubins3p::collision(&Dubins) = {} (expected {})", c1, expected ) );
    check( c2 == expected, fmt::format( "Dubins::collision(&Dubins3p) = {} (expected {})", c2, expected ) );
    bool const c3 = P.collision_ISO( 0, &D, 0 );
    check( c3 == expected, fmt::format( "Dubins3p::collision_ISO(0,&Dubins,0) = {} (expected {})", c3, expected ) );

    // a Dubins far away from P: must report false
    Dubins F( "f" );
    check( F.build( 100, 100, 0, 104, 104, 1, 1 ), "far Dubins" );
    check( !P.collision( &F ), "Dubins3p::collision(&far Dubins) == false" );
    check( !P.collision_ISO( 0, &F, 0 ), "Dubins3p::collision_ISO(0,&far Dubins,0) == false" );
  }

  // ---------------------------------------------------------------------------
  // 10. bbox with +-Inf initialisation
  // ---------------------------------------------------------------------------
  void test_bbox()
  {
    real_type xmin, ymin, xmax, ymax;
    {
      ClothoidList CL( "c" );
      CL.push_back( make_line( 1, 0, 0, 0 ) );
      CL.bbox( xmin, ymin, xmax, ymax );
      check( xmin == 0 && xmax == 1 && std::abs( ymin ) < 1e-12 && std::abs( ymax ) < 1e-12, fmt::format( "ClothoidList bbox of (1,0)->(0,0) = x[{},{}] y[{},{}]", xmin, xmax, ymin, ymax ) );
    }
    {
      BiarcList BL( "b" );
      BL.push_back( make_line( 1, 0, 0, 0 ) );
      BL.bbox( xmin, ymin, xmax, ymax );
      check( xmin == 0 && xmax == 1 && std::abs( ymin ) < 1e-12 && std::abs( ymax ) < 1e-12, fmt::format( "BiarcList bbox of (1,0)->(0,0) = x[{},{}] y[{},{}]", xmin, xmax, ymin, ymax ) );
    }
    {
      ClothoidList CL( "c" );
      CL.push_back( make_line( 3, 2, 1, 5 ) );
      CL.push_back( make_line( 1, 5, -2, 4 ) );
      CL.bbox( xmin, ymin, xmax, ymax );
      check( xmin == -2 && xmax == 3 && ymin == 2 && ymax == 5, fmt::format( "ClothoidList bbox polyline = x[{},{}] y[{},{}] (expected [-2,3],[2,5])", xmin, xmax, ymin, ymax ) );
    }
  }

  // ---------------------------------------------------------------------------
  // 11. self assignment, copy of the closed flag, build(empty list)
  // ---------------------------------------------------------------------------
  void test_copy_semantics()
  {
    {
      ClothoidList  CL( "c" );
      line3( CL );
      ClothoidList & R = CL;
      CL               = R;
      check_near( "ClothoidList self assignment: length", CL.length(), 3, 1e-14 );
      check( CL.num_segments() == 3, "ClothoidList self assignment: 3 segments" );
      CL.copy( R );
      check( CL.num_segments() == 3, "ClothoidList::copy(self): 3 segments" );
      CL.build( R );
      check( CL.num_segments() == 3, "ClothoidList::build(self): 3 segments" );
      CL.push_back( R );
      check_near( "ClothoidList::push_back(self): length", CL.length(), 6, 1e-14 );
      check_near( "ClothoidList::push_back(self): X(4.5)", CL.X( 4.5 ), 1.5, 1e-14 );
    }
    {
      ClothoidList CL( "c" );
      line3( CL );
      CL.make_closed();
      ClothoidList C2( CL );
      check( C2.is_closed(), "ClothoidList copy constructor keeps the closed flag" );
      ClothoidList C3( "c3" );
      C3 = CL;
      check( C3.is_closed(), "ClothoidList operator= keeps the closed flag" );
      C3.make_open();
      C3.copy( CL );
      check( C3.is_closed(), "ClothoidList::copy sets the closed flag of the source" );
      ClothoidList C4( "c4" );
      C3.copy( C4 );
      check( !C3.is_closed(), "ClothoidList::copy of an open list clears the flag" );
    }
    {
      BiarcList  BL( "b" );
      BL.push_back( make_line( 0, 0, 1, 0 ) );
      BL.push_back( make_line( 1, 0, 3, 0 ) );
      BiarcList & R = BL;
      BL            = R;
      check_near( "BiarcList self assignment: length", BL.length(), 3, 1e-14 );
      check( BL.num_segments() == 2, "BiarcList self assignment: 2 segments" );
    }
    {
      PolyLine  P( "p" );
      real_type x[3]{ 0, 1, 3 }, y[3]{ 0, 0, 0 };
      P.build( 3, x, y );
      PolyLine & R = P;
      P            = R;
      check_near( "PolyLine self assignment: length", P.length(), 3, 1e-14 );
      check( P.num_segments() == 2, "PolyLine self assignment: 2 segments" );
      // a copy must be able to continue the polyline from the right end point
      PolyLine Q( P );
      Q.push_back( 3, 1 );
      check_near( "PolyLine copy then push_back: length", Q.length(), 4, 1e-14 );
      check_near( "PolyLine copy then push_back: last segment x_begin", Q.getSegment( 2 ).x_begin(), 3, 1e-14 );
    }
    {
      // build(empty list) then push_back(LineSegment): the nodes must be {0,L}
      BiarcList emptyBL( "e" );
      ClothoidList CL( "c" );
      CL.build( emptyBL );
      CL.push_back( make_line( 0, 0, 2, 0 ) );
      check( CL.num_segments() == 1, "build(empty BiarcList)+push_back(LineSegment): 1 segment" );
      check_near( "build(empty BiarcList)+push_back(LineSegment): length", CL.length(), 2, 1e-14 );
      check_near( "build(empty BiarcList)+push_back(LineSegment): X(1.5)", CL.X( 1.5 ), 1.5, 1e-14 );
      ClothoidList emptyCL( "e2" );
      ClothoidList CL2( "c2" );
      CL2.build( emptyCL );
      CL2.push_back( make_line( 0, 0, 2, 0 ) );
      check_near( "build(empty ClothoidList)+push_back(LineSegment): X(1.5)", CL2.X( 1.5 ), 1.5, 1e-14 );
      PolyLine emptyPL( "e3" );
      ClothoidList CL3( "c3" );
      CL3.build( emptyPL );
      CL3.push_back( make_line( 0, 0, 2, 0 ) );
      check_near( "build(empty PolyLine)+push_back(LineSegment): X(1.5)", CL3.X( 1.5 ), 1.5, 1e-14 );
    }
  }

  // ---------------------------------------------------------------------------
  // 12. range reduction for huge s
  // ---------------------------------------------------------------------------
  void test_huge_s()
  {
    // 1e17 = 1 (mod 3) and 1e17+16 = 2 (mod 3) exactly in double precision
    {
      ClothoidList CL( "c" );
      line3( CL );
      ClothoidList N( "n" );
      CL.trim( 1e17, 1e17 + 16, N );
      check_near( "ClothoidList::trim(1e17,1e17+16): length", N.length(), 1, 1e-12 );
      check_near( "ClothoidList::trim(1e17,1e17+16): x_begin", N.x_begin(), 1, 1e-12 );
      check_near( "ClothoidList::trim(1e17,1e17+16): x_end", N.x_end(), 2, 1e-12 );
      CL.trim( -1e17, -1e17 + 16, N );  // -1e17 = 2 (mod 3)  -> [2, 0]: wraps
      check( N.length() > 0, fmt::format( "ClothoidList::trim(-1e17,..) terminates (length {:.6g})", N.length() ) );
      // s == L must not be reduced to 0
      CL.trim( 0, 3, N );
      check_near( "ClothoidList::trim(0,L): length", N.length(), 3, 1e-14 );
      real_type X, Y, s, t, d;
      integer   ic;
      CL.closest_point_in_s_range_ISO( 1.5, 0.1, 1e17, 1e17 + 16, X, Y, s, t, d, ic );
      check_near( "ClothoidList::closest_point_in_s_range_ISO(1e17,1e17+16): s of q=(1.5,0.1)", s, 1.5, 1e-9 );
    }
    {
      PolyLine  P( "p" );
      real_type x[4]{ 0, 1, 2, 3 }, y[4]{ 0, 0, 0, 0 };
      P.build( 4, x, y );
      PolyLine N( "n" );
      P.trim( 1e17, 1e17 + 16, N );
      check_near( "PolyLine::trim(1e17,1e17+16): length", N.length(), 1, 1e-12 );
      check_near( "PolyLine::trim(1e17,1e17+16): x_begin", N.x_begin(), 1, 1e-12 );
    }
    {
      bool thrown = false;
      try
      {
        ClothoidList CL( "c" );
        line3( CL );
        ClothoidList N( "n" );
        CL.trim( std::numeric_limits<real_type>::infinity(), 1, N );
      }
      catch ( ... )
      {
        thrown = true;
      }
      check( thrown, "ClothoidList::trim with non finite s throws instead of looping" );
    }
  }

  // ---------------------------------------------------------------------------
  // 13. Dubins3p ellipse, concentric circles
  // ---------------------------------------------------------------------------
  void test_dubins3p_ellipse_concentric()
  {
    // initial and final circles (radius 1, curvature +1) have the same centre (0,0)
    Dubins3p E( "ellipse" ), S( "pattern" );
    bool     okE{ false };
    try
    {
      okE = E.build( -1, 0, -Utils::m_pi / 2, 0, 1, 1, 0, Utils::m_pi / 2, 1.0, Dubins3pBuildType::ELLIPSE );
    }
    catch ( std::exception const & e )
    {
      fmt::print( "    ellipse threw: {}\n", e.what() );
    }
    check( okE, "Dubins3p::build ELLIPSE on concentric circles returns true (no exception)" );
    bool const okS = S.build( -1, 0, -Utils::m_pi / 2, 0, 1, 1, 0, Utils::m_pi / 2, 1.0, Dubins3pBuildType::PATTERN_SEARCH );
    check( okS, "Dubins3p::build PATTERN_SEARCH on the same data" );
    if ( okE && okS )
    {
      fmt::print( "    length ELLIPSE = {:.12g}   length PATTERN_SEARCH = {:.12g}\n", E.length(), S.length() );
      check( E.length() >= S.length() - 1e-6, "ellipse length is not shorter than the pattern search length (it would be inadmissible)" );
      check_near( "ellipse length vs pattern search length", E.length(), S.length(), 1e-2 );
      check_near( "ellipse solution ends at the final point (x)", E.x_end(), 1, 1e-9 );
      check_near( "ellipse solution ends at the final point (y)", E.y_end(), 0, 1e-9 );
      check_near( "ellipse solution passes through the middle point", std::hypot( E.C2().x_end() - 0, E.C2().y_end() - 1 ), 0, 1e-9 );
    }
  }

  // ---------------------------------------------------------------------------
  // smooth_quasi_G2
  // ---------------------------------------------------------------------------
  void test_smooth_quasi_G2()
  {
    for ( int closed = 0; closed < 2; ++closed )
    {
      // points on an ellipse, the closed case repeats the first point
      int const n = closed != 0 ? 13 : 9;
      vector<real_type> x( n ), y( n );
      for ( int i = 0; i < n; ++i )
      {
        real_type const a = ( closed != 0 ? 2 * Utils::m_pi * i / ( n - 1 ) : 1.5 * Utils::m_pi * i / ( n - 1 ) );
        x[i]              = 2 * std::cos( a );
        y[i]              = std::sin( a ) + 0.1 * std::cos( 3 * a );
      }
      ClothoidList CL( "c" );
      CL.build_G1( n, x.data(), y.data() );
      if ( closed != 0 ) CL.make_closed();
      real_type max_dK{ -1 };
      bool const ok = CL.smooth_quasi_G2( 200, 1e-8, max_dK );
      string const tag = closed != 0 ? "closed" : "open";
      fmt::print( "    smooth_quasi_G2 ({}): ok={} max_dK={:.3e}\n", tag, ok, max_dK );
      // independent measure of the curvature jumps AFTER smoothing
      real_type jump{ 0 };
      integer const ns = CL.num_segments();
      for ( integer i = 1; i < ns; ++i )
        jump = std::max( jump, std::abs( CL.get( i - 1 ).kappa_end() - CL.get( i ).kappa_begin() ) );
      if ( closed != 0 ) jump = std::max( jump, std::abs( CL.get( ns - 1 ).kappa_end() - CL.get( 0 ).kappa_begin() ) );
      check_near( fmt::format( "smooth_quasi_G2 ({}): reported max_dK == curvature jump after the pass", tag ), max_dK, jump, 1e-12 );
      // nodes m_s0 consistent with the lengths
      real_type sum{ 0 };
      for ( integer i = 0; i < ns; ++i ) sum += CL.get( i ).length();
      check_near( fmt::format( "smooth_quasi_G2 ({}): length() == sum of the segment lengths", tag ), CL.length(), sum, 1e-12 );
      real_type acc{ 0 };
      real_type maxerr{ 0 };
      for ( integer i = 0; i < ns; ++i )
      {
        real_type const smid = acc + 0.5 * CL.get( i ).length();
        maxerr               = std::max( maxerr, std::hypot( CL.X( smid ) - CL.get( i ).X( 0.5 * CL.get( i ).length() ), CL.Y( smid ) - CL.get( i ).Y( 0.5 * CL.get( i ).length() ) ) );
        acc += CL.get( i ).length();
      }
      check_near( fmt::format( "smooth_quasi_G2 ({}): X(s) at the middle of every segment", tag ), maxerr, 0, 1e-10 );
      check( max_dK < 1e-3, fmt::format( "smooth_quasi_G2 ({}): curvature jump reduced ({:.3e})", tag, max_dK ) );
    }
  }

  // ---------------------------------------------------------------------------
  // empty lists: no dereference of begin()
  // ---------------------------------------------------------------------------
  void test_empty_lists()
  {
    {
      ClothoidList E( "e" );
      E.reverse();
      E.scale( 2 );
      E.translate( 1, 1 );
      real_type s[1]{ 0 }, k[1]{ 0 }, th[1]{ 0 }, x[1]{ 0 }, y[1]{ 0 }, dth[1]{ 0 };
      E.get_SK( s, k );
      E.get_STK( s, th, k );
      E.get_XY( x, y );
      E.get_delta_theta( dth );
      E.get_delta_kappa( dth );
      check( E.num_segments() == 0 && E.length() == 0, "empty ClothoidList: reverse/scale/get_* are no-ops" );
    }
    {
      BiarcList E( "e" );
      E.reverse();
      E.scale( 2 );
      real_type s[1]{ 0 }, k[1]{ 0 }, th[1]{ 0 }, x[1]{ 0 }, y[1]{ 0 };
      E.get_STK( s, th, k );
      E.get_XY( x, y );
      check( E.num_segments() == 0, "empty BiarcList: reverse/scale/get_* are no-ops" );
    }
    {
      PolyLine E( "e" );
      E.reverse();
      E.scale( 2 );
      E.translate( 1, 1 );
      check( E.num_segments() == 0, "empty PolyLine: reverse/scale/translate are no-ops" );
    }
  }


  // ---------------------------------------------------------------------------
  // helpers for the trim checks
  // ---------------------------------------------------------------------------

  // zig-zag through (0,0),(1,1),(2,0),(3,1): 3 pieces, every node is an interior node of the list
  const real_type g_zx[4]{ 0, 1, 2, 3 };
  const real_type g_zy[4]{ 0, 1, 0, 1 };

  // expected data of a trim( s_begin, s_end ) of the zig-zag
  struct trim_case
  {
    string    name;
    real_type s_begin, s_end;  // in units of the length of the first piece
    int       nseg;            // expected number of pieces after the trim
    real_type xb, yb, xe, ye;  // expected end points
  };

  // 3 pieces of the same length L0 (zig-zag): begin/end at nodes and inside the pieces
  vector<trim_case> zigzag_cases()
  {
    return {
      { "trim(0,L0): end on the first interior node", 0, 1, 1, 0, 0, 1, 1 },
      { "trim(0,2L0): end on the second interior node", 0, 2, 2, 0, 0, 2, 0 },
      { "trim(L0,2L0): begin and end on nodes", 1, 2, 1, 1, 1, 2, 0 },
      { "trim(L0,3L0): begin on a node, end on the last node", 1, 3, 2, 1, 1, 3, 1 },
      { "trim(2L0,3L0): last piece", 2, 3, 1, 2, 0, 3, 1 },
      { "trim(0,3L0): whole curve", 0, 3, 3, 0, 0, 3, 1 },
      { "trim(L0/2,2L0): begin inside, end on a node", 0.5, 2, 2, 0.5, 0.5, 2, 0 },
      { "trim(L0,2.5L0): begin on a node, end inside", 1, 2.5, 2, 1, 1, 2.5, 0.5 },
    };
  }

  // ---------------------------------------------------------------------------
  // 14. trim with s_begin / s_end exactly on an interior node (a: BiarcList, b: PolyLine, c: ClothoidList)
  // ---------------------------------------------------------------------------
  void test_trim_on_nodes_biarclist()
  {
    {
      BiarcList BL0( "bl" );
      check( BL0.build_G1( 4, g_zx, g_zy ), "BiarcList::build_G1 zig-zag" );
      check( BL0.num_segments() == 3, "BiarcList: 3 biarcs" );
      real_type const Lp[3]{ BL0.get( 0 ).length(), BL0.get( 1 ).length(), BL0.get( 2 ).length() };
      // abscissa of the node k (sum of the lengths of the pieces before it)
      real_type const node[4]{ 0, Lp[0], Lp[0] + Lp[1], Lp[0] + Lp[1] + Lp[2] };
      check_near( "BiarcList: total length == sum of the biarcs", BL0.length(), node[3], 1e-13 );
      // (begin node, end node, expected pieces), pieces are whole biarcs
      int const nodes[][3]{ { 0, 1, 1 }, { 0, 2, 2 }, { 1, 2, 1 }, { 1, 3, 2 }, { 2, 3, 1 }, { 0, 3, 3 } };
      for ( auto const & c : nodes )
      {
        BiarcList BL( "bl" );
        BL.build_G1( 4, g_zx, g_zy );
        string const what = fmt::format( "BiarcList::trim(node {}, node {})", c[0], c[1] );
        try
        {
          BL.trim( node[c[0]], node[c[1]] );
          check( BL.num_segments() == c[2], fmt::format( "{}: {} biarcs (got {})", what, c[2], BL.num_segments() ) );
          check_near( what + ": length", BL.length(), node[c[1]] - node[c[0]], 1e-12 );
          check_near( what + ": x_begin", BL.x_begin(), g_zx[c[0]], 1e-12 );
          check_near( what + ": y_begin", BL.y_begin(), g_zy[c[0]], 1e-12 );
          check_near( what + ": x_end", BL.x_end(), g_zx[c[1]], 1e-12 );
          check_near( what + ": y_end", BL.y_end(), g_zy[c[1]], 1e-12 );
          bool positive{ true };
          for ( integer i = 0; i < BL.num_segments(); ++i ) positive = positive && BL.get( i ).length() > 1e-6;
          check( positive, what + ": no zero-length biarc" );
        }
        catch ( std::exception const & e )
        {
          check( false, what + fmt::format( ": exception {}", e.what() ) );
        }
      }
      {
        // begin inside a biarc, end on a node
        BiarcList BL( "bl" );
        BL.build_G1( 4, g_zx, g_zy );
        BL.trim( 0.5 * Lp[0], node[2] );
        check( BL.num_segments() == 2, "BiarcList::trim(L0/2, node 2): 2 biarcs" );
        check_near( "BiarcList::trim(L0/2, node 2): length", BL.length(), node[2] - 0.5 * Lp[0], 1e-12 );
        check_near( "BiarcList::trim(L0/2, node 2): x_end", BL.x_end(), 2, 1e-12 );
        check_near( "BiarcList::trim(L0/2, node 2): y_end", BL.y_end(), 0, 1e-12 );
      }
    }
  }

  void test_trim_on_nodes_polyline()
  {
    // the pieces of the zig-zag have the same length
    {
      PolyLine P1( "p1" );
      P1.build( 2, g_zx, g_zy );
      real_type const L0 = P1.length();
      check_near( "PolyLine zig-zag: piece length", L0, std::sqrt( 2.0 ), 1e-14 );

      for ( auto const & c : zigzag_cases() )
      {
        string const what = "PolyLine::" + c.name;
        try
        {
          PolyLine P( "p" );
          P.build( 4, g_zx, g_zy );
          P.trim( c.s_begin * L0, c.s_end * L0 );
          check( P.num_segments() == c.nseg, fmt::format( "{}: {} segments (got {})", what, c.nseg, P.num_segments() ) );
          check_near( what + ": length", P.length(), ( c.s_end - c.s_begin ) * L0, 1e-13 );
          check_near( what + ": x_begin", P.x_begin(), c.xb, 1e-13 );
          check_near( what + ": y_begin", P.y_begin(), c.yb, 1e-13 );
          check_near( what + ": x_end", P.x_end(), c.xe, 1e-13 );
          check_near( what + ": y_end", P.y_end(), c.ye, 1e-13 );
          bool positive{ true };
          for ( integer i = 0; i < P.num_segments(); ++i ) positive = positive && P.getSegment( i ).length() > 1e-6;
          check( positive, what + ": no zero-length segment" );

          // trim into another object
          PolyLine P0( "p0" );
          P0.build( 4, g_zx, g_zy );
          PolyLine N( "n" );
          P0.trim( c.s_begin * L0, c.s_end * L0, N );
          string const what2 = "PolyLine::trim(.,.,new) " + c.name;
          check( N.num_segments() == c.nseg, fmt::format( "{}: {} segments (got {})", what2, c.nseg, N.num_segments() ) );
          check_near( what2 + ": length", N.length(), ( c.s_end - c.s_begin ) * L0, 1e-13 );
          check_near( what2 + ": x_begin", N.x_begin(), c.xb, 1e-13 );
          check_near( what2 + ": y_end", N.y_end(), c.ye, 1e-13 );
          bool positive2{ true };
          for ( integer i = 0; i < N.num_segments(); ++i ) positive2 = positive2 && N.getSegment( i ).length() > 1e-6;
          check( positive2, what2 + ": no zero-length segment" );
        }
        catch ( std::exception const & e )
        {
          check( false, what + fmt::format( ": exception {}", e.what() ) );
        }
      }
    }
  }

  void test_trim_on_nodes_clothoidlist()
  {
    {
      // G1 clothoids through the zig-zag: the pieces have different lengths, use the true nodes
      ClothoidList CL0( "cl" );
      check( CL0.build_G1( 4, g_zx, g_zy ), "ClothoidList::build_G1 zig-zag" );
      check( CL0.num_segments() == 3, "ClothoidList: 3 clothoids" );
      real_type const Lp[3]{ CL0.get( 0 ).length(), CL0.get( 1 ).length(), CL0.get( 2 ).length() };
      real_type const node[4]{ 0, Lp[0], Lp[0] + Lp[1], Lp[0] + Lp[1] + Lp[2] };
      int const       nodes[][3]{ { 0, 1, 1 }, { 0, 2, 2 }, { 1, 2, 1 }, { 1, 3, 2 }, { 2, 3, 1 }, { 0, 3, 3 } };
      for ( auto const & c : nodes )
      {
        string const what = fmt::format( "ClothoidList::trim(node {}, node {})", c[0], c[1] );
        try
        {
          ClothoidList CL( "cl" );
          CL.build_G1( 4, g_zx, g_zy );
          CL.trim( node[c[0]], node[c[1]] );
          check( CL.num_segments() == c[2], fmt::format( "{}: {} clothoids (got {})", what, c[2], CL.num_segments() ) );
          check_near( what + ": length", CL.length(), node[c[1]] - node[c[0]], 1e-12 );
          check_near( what + ": x_begin", CL.x_begin(), g_zx[c[0]], 1e-12 );
          check_near( what + ": y_begin", CL.y_begin(), g_zy[c[0]], 1e-12 );
          check_near( what + ": x_end", CL.x_end(), g_zx[c[1]], 1e-12 );
          check_near( what + ": y_end", CL.y_end(), g_zy[c[1]], 1e-12 );

          ClothoidList CL1( "cl1" );
          CL1.build_G1( 4, g_zx, g_zy );
          ClothoidList N( "n" );
          CL1.trim( node[c[0]], node[c[1]], N );
          string const what2 = fmt::format( "ClothoidList::trim(node {}, node {}, new)", c[0], c[1] );
          check( N.num_segments() == c[2], fmt::format( "{}: {} clothoids (got {})", what2, c[2], N.num_segments() ) );
          check_near( what2 + ": length", N.length(), node[c[1]] - node[c[0]], 1e-12 );
          check_near( what2 + ": x_end", N.x_end(), g_zx[c[1]], 1e-12 );
          check_near( what2 + ": y_end", N.y_end(), g_zy[c[1]], 1e-12 );
          bool positive{ true };
          for ( integer i = 0; i < N.num_segments(); ++i ) positive = positive && N.get( i ).length() > 1e-6;
          check( positive, what2 + ": no zero-length clothoid" );
        }
        catch ( std::exception const & e )
        {
          check( false, what + fmt::format( ": exception {}", e.what() ) );
        }
      }
      {
        ClothoidList CL( "cl" );
        CL.build_G1( 4, g_zx, g_zy );
        ClothoidList N( "n" );
        CL.trim( 0.5 * Lp[0], node[2], N );
        check( N.num_segments() == 2, "ClothoidList::trim(L0/2, node 2, new): 2 clothoids" );
        check_near( "ClothoidList::trim(L0/2, node 2, new): length", N.length(), node[2] - 0.5 * Lp[0], 1e-12 );
        check_near( "ClothoidList::trim(L0/2, node 2, new): x_end", N.x_end(), 2, 1e-12 );
      }
    }
  }

  // ---------------------------------------------------------------------------
  // 15. closed ClothoidList: range functions must not wrap s_end = L to 0
  // ---------------------------------------------------------------------------
  void test_closed_list_ranges()
  {
    real_type const x[5]{ 1, 0, -1, 0, 1 };
    real_type const y[5]{ 0, 1, 0, -1, 0 };
    ClothoidList    CL( "closed" );
    check( CL.build_G2_cyclic( 5, x, y ), "build_G2_cyclic on the 4 points of the unit circle" );
    check( CL.is_closed() && CL.num_segments() == 4, "closed list with 4 clothoids" );
    real_type const L = CL.length();

    real_type const qx = -1.5, qy = 0.1;
    real_type       x0, y0, s0, t0, d0;
    CL.closest_point_ISO( qx, qy, x0, y0, s0, t0, d0 );
    real_type xr, yr, sr, tr, dr;
    integer   ic;
    CL.closest_point_in_s_range_ISO( qx, qy, 0, L, xr, yr, sr, tr, dr, ic );
    fmt::print( "    closest_point_ISO: ({:.6f},{:.6f}) d={:.6f}; in_s_range(0,L): ({:.6f},{:.6f}) d={:.6f}\n", x0, y0, d0, xr, yr, dr );
    check( d0 < 0.6, fmt::format( "closest_point_ISO distance {:.4f} < 0.6 (true value 0.503)", d0 ) );
    check_near( "closest_point_in_s_range_ISO(0,L) distance == closest_point_ISO", dr, d0, 1e-9 );
    check_near( "closest_point_in_s_range_ISO(0,L) x", xr, x0, 1e-8 );
    check_near( "closest_point_in_s_range_ISO(0,L) y", yr, y0, 1e-8 );
    // the same range given as [-L, L] or [L, 2L] reduces to the same full turn only for begin/end inside [0,L]
    // s_end on an interior node: no zero-length piece
    real_type const sn = CL.get( 0 ).length() + CL.get( 1 ).length();
    CL.closest_point_in_s_range_ISO( -1.0, 0.0, 0, sn, xr, yr, sr, tr, dr, ic );
    check_near( "closest_point_in_s_range_ISO(0,node 2): query (-1,0) is the node 2, distance", dr, 0, 1e-6 );
    check_near( "closest_point_in_s_range_ISO(0,node 2): s", sr, sn, 1e-5 );

    // trim of the whole closed curve: 4 clothoids, same length (no extra zero-length piece)
    ClothoidList N( "n" );
    CL.trim( 0, L, N );
    check( N.num_segments() == 4, fmt::format( "closed list trim(0,L,new): 4 clothoids (got {})", N.num_segments() ) );
    check_near( "closed list trim(0,L,new): length", N.length(), L, 1e-12 );
    check_near( "closed list trim(0,L,new): x_end", N.x_end(), 1, 1e-10 );
    check_near( "closed list trim(0,L,new): y_end", N.y_end(), 0, 1e-10 );
    check( !N.is_closed(), "closed list trim(0,L,new): the result is open" );
    ClothoidList C2( CL );
    C2.trim( 0, L );
    check( C2.num_segments() == 4, fmt::format( "closed list trim(0,L): 4 clothoids (got {})", C2.num_segments() ) );
    check_near( "closed list trim(0,L): length", C2.length(), L, 1e-12 );
    // begin and end on interior nodes of the closed list
    ClothoidList M( "m" );
    CL.trim( CL.get( 0 ).length(), sn, M );
    check( M.num_segments() == 1, fmt::format( "closed list trim(node 1,node 2,new): 1 clothoid (got {})", M.num_segments() ) );
    check_near( "closed list trim(node 1,node 2,new): x_begin", M.x_begin(), 0, 1e-10 );
    check_near( "closed list trim(node 1,node 2,new): x_end", M.x_end(), -1, 1e-10 );
  }

  // ---------------------------------------------------------------------------
  // 16. Dubins / Dubins3p closest_point_ISO with offset: s is the base abscissa
  // ---------------------------------------------------------------------------
  template <typename Curve> void check_closest_with_offset( string const & tag, Curve const & D, vector<std::pair<real_type, real_type>> const & Q )
  {
    real_type const L = D.length();
    for ( real_type const offs : { 0.5, -0.5 } )
    {
      // dense sampling of the offset curve, independent of closest_point_ISO
      int const         N = 40000;
      vector<real_type> sx( N + 1 ), sy( N + 1 );
      for ( int i = 0; i <= N; ++i ) D.eval_ISO( L * i / N, offs, sx[i], sy[i] );
      for ( auto const & q : Q )
      {
        real_type x, y, s, t, dst;
        integer const res = D.closest_point_ISO( q.first, q.second, offs, x, y, s, t, dst );
        (void) res;
        real_type xe, ye;
        D.eval_ISO( s, offs, xe, ye );
        real_type best{ 1e300 };
        for ( int i = 0; i <= N; ++i ) best = std::min( best, std::hypot( sx[i] - q.first, sy[i] - q.second ) );
        string const what = fmt::format( "{} closest_point_ISO(({},{}), offs={})", tag, q.first, q.second, offs );
        check_near( what + ": |eval_ISO(s,offs)-(x,y)|", std::hypot( xe - x, ye - y ), 0, 1e-9 );
        check_near( what + ": dst == |q-(x,y)|", dst, std::hypot( q.first - x, q.second - y ), 1e-9 );
        check_near( what + ": dst vs brute force sampling", dst, best, 1e-5 );
        check( s >= -1e-12 && s <= L + 1e-12, fmt::format( "{}: s={:.6f} in [0,L={:.6f}]", what, s, L ) );

        // SAE: offset with the opposite sign
        integer const res_sae = D.closest_point_SAE( q.first, q.second, -offs, x, y, s, t, dst );
        (void) res_sae;
        D.eval_SAE( s, -offs, xe, ye );
        check_near( what + " (SAE): |eval_SAE(s,-offs)-(x,y)|", std::hypot( xe - x, ye - y ), 0, 1e-9 );
      }
    }
  }

  void test_dubins_closest_offset()
  {
    Dubins D( "d" );
    check( D.build( 0, 0, 0, 10, 5, 0, 1 ), "Dubins::build(0,0,0,10,5,0,kmax=1)" );
    check_closest_with_offset( "Dubins", D, { { 5, 3 }, { 1, 1 }, { 9, 4.5 }, { 5, -3 }, { 11, 6 } } );
  }

  void test_dubins3p_closest_offset()
  {
    Dubins3p P( "p" );
    check( P.build( 0, 0, 0, 2, 2, 4, 0, 0, 1.0, Dubins3pBuildType::PATTERN_SEARCH ), "Dubins3p::build (pattern search)" );
    check_closest_with_offset( "Dubins3p", P, { { 1, 3 }, { 3, 1 }, { 0.5, -1 }, { 4, 1.5 }, { 2, 2.5 }, { 5, 0 } } );
  }

  // ---------------------------------------------------------------------------
  // 17. init() resets the closed flag, build( ClothoidList ) copies it
  // ---------------------------------------------------------------------------
  void test_closed_flag_reset()
  {
    real_type const cx[5]{ 1, 0, -1, 0, 1 };
    real_type const cy[5]{ 0, 1, 0, -1, 0 };
    real_type const ox[4]{ 0, 1, 2, 3 };
    real_type const oy[4]{ 0, 1, 0, 1 };

    ClothoidList CL( "c" );
    check( CL.build_G2_cyclic( 5, cx, cy ), "build_G2_cyclic" );
    check( CL.is_closed(), "closed after build_G2_cyclic" );
    CL.build_G1( 4, ox, oy );
    check( !CL.is_closed(), "build_G1 after build_G2_cyclic: is_closed() == false" );

    CL.build_G2_cyclic( 5, cx, cy );
    CL.build_G2( 4, ox, oy, 0.0, 0.0 );  // fixed initial/final angle
    check( !CL.is_closed(), "build_G2 after build_G2_cyclic: is_closed() == false" );

    CL.build_G2_cyclic( 5, cx, cy );
    CL.init();
    check( !CL.is_closed(), "init() resets the closed flag" );

    CL.build_G2_cyclic( 5, cx, cy );
    CL.build( make_line( 0, 0, 1, 0 ) );
    check( !CL.is_closed(), "build(LineSegment) after build_G2_cyclic: is_closed() == false" );

    // build( ClothoidList ) and operator= behave like copy()
    ClothoidList Closed( "closed" );
    Closed.build_G2_cyclic( 5, cx, cy );
    ClothoidList A( "a" );
    A.build( Closed );
    check( A.is_closed(), "build(ClothoidList closed): is_closed() == true" );
    ClothoidList B( "b" );
    B.copy( Closed );
    check( B.is_closed() == A.is_closed(), "build(ClothoidList) and copy() agree on the closed flag" );
    ClothoidList Open( "open" );
    Open.build_G1( 4, ox, oy );
    A.build( Open );
    check( !A.is_closed(), "build(ClothoidList open) on a closed list: is_closed() == false" );
    ClothoidList C( "c" );
    C = Closed;
    check( C.is_closed(), "operator= copies the closed flag" );
    C = Open;
    check( !C.is_closed(), "operator= (open source) clears the closed flag" );
  }

  // ---------------------------------------------------------------------------
  // 18. trim( a, b, out ) with out == *this
  // ---------------------------------------------------------------------------
  void test_trim_into_this()
  {
    real_type const ox[5]{ 0, 1, 2, 3, 4 };
    real_type const oy[5]{ 0, 1, 0, 1, 0 };
    {
      PolyLine P( "p" ), R( "r" ), N( "n" );
      P.build( 5, ox, oy );
      R.build( 5, ox, oy );
      R.trim( 0.7, 2.9, N );
      P.trim( 0.7, 2.9, P );
      check( P.num_segments() == N.num_segments(), fmt::format( "PolyLine trim into *this: {} segments (separate: {})", P.num_segments(), N.num_segments() ) );
      check_near( "PolyLine trim into *this: length", P.length(), N.length(), 1e-14 );
      check_near( "PolyLine trim into *this: x_begin", P.x_begin(), N.x_begin(), 1e-14 );
      check_near( "PolyLine trim into *this: y_begin", P.y_begin(), N.y_begin(), 1e-14 );
      check_near( "PolyLine trim into *this: x_end", P.x_end(), N.x_end(), 1e-14 );
      check_near( "PolyLine trim into *this: y_end", P.y_end(), N.y_end(), 1e-14 );
      check_near( "PolyLine trim into *this: X at the middle", P.X( 0.5 * P.length() ), N.X( 0.5 * N.length() ), 1e-14 );
      // a further push_back must start from the new end point
      P.push_back( 10, 10 );
      check_near( "PolyLine trim into *this: push_back continues from the end", P.length(), N.length() + std::hypot( 10 - N.x_end(), 10 - N.y_end() ), 1e-12 );
    }
    {
      ClothoidList CL( "c" ), R( "r" ), N( "n" );
      CL.build_G1( 5, ox, oy );
      R.build_G1( 5, ox, oy );
      real_type const L = R.length();
      R.trim( 0.3 * L, 0.8 * L, N );
      CL.trim( 0.3 * L, 0.8 * L, CL );
      check( CL.num_segments() == N.num_segments(), fmt::format( "ClothoidList trim into *this: {} clothoids (separate: {})", CL.num_segments(), N.num_segments() ) );
      check_near( "ClothoidList trim into *this: length", CL.length(), N.length(), 1e-13 );
      check_near( "ClothoidList trim into *this: length value", CL.length(), 0.5 * L, 1e-12 );
      check_near( "ClothoidList trim into *this: x_begin", CL.x_begin(), N.x_begin(), 1e-13 );
      check_near( "ClothoidList trim into *this: x_end", CL.x_end(), N.x_end(), 1e-13 );
      check_near( "ClothoidList trim into *this: y_end", CL.y_end(), N.y_end(), 1e-13 );
      check_near( "ClothoidList trim into *this: X at the middle", CL.X( 0.5 * CL.length() ), N.X( 0.5 * N.length() ), 1e-13 );
    }
    {
      // closed list: the result is open, as when trimming into a separate object
      real_type const x[5]{ 1, 0, -1, 0, 1 };
      real_type const y[5]{ 0, 1, 0, -1, 0 };
      ClothoidList    CL( "c" ), N( "n" );
      CL.build_G2_cyclic( 5, x, y );
      CL.trim( 0.1, 3.0, N );
      CL.trim( 0.1, 3.0, CL );
      check( CL.num_segments() == N.num_segments(), "closed ClothoidList trim into *this: same segments as trim into another object" );
      check_near( "closed ClothoidList trim into *this: length", CL.length(), N.length(), 1e-13 );
      check( CL.is_closed() == N.is_closed(), "closed ClothoidList trim into *this: same closed flag" );
    }
  }

  // ---------------------------------------------------------------------------
  // 19. closest point with a NaN query: outputs are always initialised
  // ---------------------------------------------------------------------------
  void test_closest_nan_query()
  {
    real_type const nan = std::numeric_limits<real_type>::quiet_NaN();
    for ( int n : { 4, 200 } )  // few segments: no AABB candidates, many: AABB tree
    {
      vector<real_type> x( n ), y( n );
      for ( int i = 0; i < n; ++i )
      {
        x[i] = i;
        y[i] = ( i % 2 ) != 0 ? 1 : 0;
      }
      {
        ClothoidList CL( "c" );
        CL.build_G1( n, x.data(), y.data() );
        real_type xx{ 1e300 }, yy{ 1e300 }, ss{ 1e300 }, tt{ 1e300 }, dd{ 1e300 };
        try
        {
          CL.closest_point_ISO( nan, nan, xx, yy, ss, tt, dd );
          check( Utils::is_finite( xx ) && Utils::is_finite( yy ) && Utils::is_finite( ss ), fmt::format( "ClothoidList({} pts) closest_point_ISO(NaN): x, y, s are initialised (s={})", n, ss ) );
          check( ss >= 0 && ss <= CL.length(), "ClothoidList closest_point_ISO(NaN): s in [0,L]" );
        }
        catch ( std::exception const & e )
        {
          // a clear exception is acceptable, undefined values are not
          check( true, fmt::format( "ClothoidList({} pts) closest_point_ISO(NaN) throws: {}", n, e.what() ) );
        }
      }
      {
        BiarcList BL( "b" );
        BL.build_G1( n, x.data(), y.data() );
        real_type xx{ 1e300 }, yy{ 1e300 }, ss{ 1e300 }, tt{ 1e300 }, dd{ 1e300 };
        try
        {
          BL.closest_point_ISO( nan, nan, xx, yy, ss, tt, dd );
          check( Utils::is_finite( xx ) && Utils::is_finite( yy ) && Utils::is_finite( ss ), fmt::format( "BiarcList({} pts) closest_point_ISO(NaN): x, y, s are initialised (s={})", n, ss ) );
          check( ss >= 0 && ss <= BL.length(), "BiarcList closest_point_ISO(NaN): s in [0,L]" );
        }
        catch ( std::exception const & e )
        {
          check( true, fmt::format( "BiarcList({} pts) closest_point_ISO(NaN) throws: {}", n, e.what() ) );
        }
      }
    }
  }

  // ---------------------------------------------------------------------------
  // 20. smooth_quasi_G2 on a curve whose angles are outside [-pi/2,pi/2]
  // ---------------------------------------------------------------------------
  // ClothoidList::build( Dubins3p const & ) was declared but never defined (the MATLAB wrapper,
  // that calls it, failed to load): it must give the same list as push_back on an empty list
  void test_build_from_dubins3p()
  {
    Dubins3p P( "p" );
    check( P.build( 0, 0, 0, 2, 2, 4, 0, 0, 1.0, Dubins3pBuildType::PATTERN_SEARCH ), "Dubins3p::build (pattern search)" );
    ClothoidList A( "a" ), B( "b" );
    A.build( P );
    B.push_back( P );
    check( A.num_segments() == B.num_segments() && A.num_segments() == 6,
           fmt::format( "ClothoidList::build(Dubins3p): {} segments (push_back: {}, expected 6)", A.num_segments(), B.num_segments() ) );
    real_type err{ std::abs( A.length() - P.length() ) };
    for ( int i = 0; i <= 50; ++i )
    {
      real_type const s{ P.length() * i / 50 };
      err = std::max( { err, std::abs( A.X( s ) - P.X( s ) ), std::abs( A.Y( s ) - P.Y( s ) ) } );
    }
    check( err < 1e-12, fmt::format( "ClothoidList::build(Dubins3p) matches the Dubins3p: max difference {:.2e} < 1e-12", err ) );
    // build() must replace, not append
    A.build( P );
    check( A.num_segments() == 6, fmt::format( "ClothoidList::build(Dubins3p) twice: {} segments (expected 6)", A.num_segments() ) );
    // Dubins3p::build( Dubins3p const & ), also declared but never defined
    Dubins3p Q( "q" );
    Q.build( P );
    real_type eq{ std::abs( Q.length() - P.length() ) };
    for ( int i = 0; i <= 50; ++i )
    {
      real_type const s{ P.length() * i / 50 };
      eq = std::max( { eq, std::abs( Q.X( s ) - P.X( s ) ), std::abs( Q.Y( s ) - P.Y( s ) ), std::abs( Q.theta( s ) - P.theta( s ) ) } );
    }
    check( eq == 0 && Q.solution_type0() == P.solution_type0() && Q.solution_type1() == P.solution_type1(),
           fmt::format( "Dubins3p::build(Dubins3p) copies the path: max difference {:.2e}", eq ) );
  }

  // intersect_ISO / collision_ISO of two offsets of the SAME object (this == &C): the AABB tree of the
  // second offset was built over the tree of the first one, giving no intersections
  template <class T> void check_self_offset( T const & A, string const & name )
  {
    T const B( A );  // a copy gives the reference result
    for ( double const o1 : { 0.3, 0.0 } )
      for ( double const o2 : { -0.3, 0.15 } )
      {
        IntersectList i_self, i_copy;
        A.intersect_ISO( o1, A, o2, i_self );
        A.intersect_ISO( o1, B, o2, i_copy );
        bool same{ i_self.size() == i_copy.size() };
        for ( size_t i{ 0 }; same && i < i_self.size(); ++i ) same = i_self[i] == i_copy[i];
        check( same && !i_copy.empty(),
               fmt::format( "{} offs {}/{}: intersect_ISO with itself {} pairs == with a copy {} pairs", name, o1, o2, i_self.size(), i_copy.size() ) );
        check( A.collision_ISO( o1, A, o2 ) == A.collision_ISO( o1, B, o2 ),
               fmt::format( "{} offs {}/{}: collision_ISO with itself == with a copy", name, o1, o2 ) );
      }
  }

  void test_self_offset_intersection()
  {
    ClothoidCurve const C( 0, 0, 0, 0.2, 1.5, 12, "C" );  // a curve with loops: its offsets cross
    check_self_offset( C, "ClothoidCurve" );
    check( C.approximate_collision_ISO( 0.3, C, -0.3, Utils::m_pi / 18, 1e100 ) ==
             C.approximate_collision_ISO( 0.3, ClothoidCurve( C ), -0.3, Utils::m_pi / 18, 1e100 ),
           "ClothoidCurve: approximate_collision_ISO with itself == with a copy" );
    ClothoidList L( "L" );
    L.push_back( C );
    L.push_back_G1( 3, 3, 1 );
    check_self_offset( L, "ClothoidList" );
    BiarcList  BL( "BL" );
    double const x[]{ 0, 1, 1, 0, 1.2 }, y[]{ 0, 0, 1, 0.5, 0.2 }, th[]{ 0, 1.5, 3, -1.5, 0 };
    BL.build_G1( 5, x, y, th );
    // offsets 0.3/-0.3 of this biarc list do not cross: only the pairs with an intersection are checked
    for ( double const o2 : { 0.15 } )
    {
      IntersectList i_self, i_copy;
      BiarcList const B( BL );
      BL.intersect_ISO( 0.3, BL, o2, i_self );
      BL.intersect_ISO( 0.3, B, o2, i_copy );
      check( i_self == i_copy && !i_copy.empty(),
             fmt::format( "BiarcList offs 0.3/{}: intersect_ISO with itself {} pairs == with a copy {} pairs", o2, i_self.size(), i_copy.size() ) );
      check( BL.collision_ISO( 0.3, BL, o2 ) && BL.collision_ISO( 0.3, B, o2 ), "BiarcList: collision_ISO with itself detected" );
    }
  }

  void test_smooth_quasi_G2_large_angles()
  {
    // open curves (8 points) whose angles leave [-pi/2,pi/2]: the bracket of the angle solver
    // must be relative to the current angle, the solver result must be checked and the angles
    // of the list must be continuous after the smoothing
    struct curve_data
    {
      string    name;
      real_type x[8], y[8];
    };
    vector<curve_data> const curves{
      { "A", { 0.0000, -0.1561, 0.4713, 1.4672, 2.4228, 2.8405, 3.4828, 4.4766 }, { 0.0000, -0.9877, -1.7665, -1.6762, -1.3817, -0.4731, 0.2933, 0.1824 } },
      { "B", { 0.0000, 0.9525, 1.7925, 2.0435, 1.4037, 1.1757, 0.5287, 0.2517 }, { 0.0000, -0.3046, -0.8471, -1.8151, -2.5836, -3.5573, -4.3198, -5.2807 } },
      { "C", { 0.0000, 0.9449, 1.9363, 2.8652, 3.4251, 3.9940, 4.9932, 5.8808 }, { 0.0000, 0.3275, 0.4577, 0.8283, 1.6568, 2.4792, 2.5195, 2.9802 } },
      { "D", { 0.0, -0.9, -1.7, -2.2, -2.4, -2.1, -1.5, -0.6 }, { 0.0, 0.5, 1.2, 2.0, 3.0, 3.9, 4.6, 5.0 } },  // heading ~ 2.6 rad
    };
    for ( auto const & cd : curves )
    {
      int const n = 8;
      ClothoidList CL( "c" );
      CL.build_G1( n, cd.x, cd.y );
      real_type max_dK0{ 0 }, theta_max{ 0 };
      for ( integer i = 0; i < CL.num_segments(); ++i )
      {
        theta_max = std::max( theta_max, std::abs( CL.get( i ).theta_begin() ) );
        if ( i > 0 ) max_dK0 = std::max( max_dK0, std::abs( CL.get( i - 1 ).kappa_end() - CL.get( i ).kappa_begin() ) );
      }
      real_type max_dK{ -1 };
      bool const   ok = CL.smooth_quasi_G2( 200, 1e-8, max_dK );
      string const tag = "smooth_quasi_G2 (curve " + cd.name + ")";
      fmt::print( "    {}: max |theta|={:.3f} ok={} jump before={:.3e} after={:.3e}\n", tag, theta_max, ok, max_dK0, max_dK );
      check( ok, tag + ": converged" );
      check( max_dK < 1e-6, fmt::format( "{}: curvature jump {:.3e} < 1e-6", tag, max_dK ) );
      // the nodes are not moved and the angles stay continuous
      real_type maxpos{ 0 }, maxang{ 0 };
      for ( int i = 0; i < n - 1; ++i ) maxpos = std::max( maxpos, std::hypot( CL.get( i ).x_begin() - cd.x[i], CL.get( i ).y_begin() - cd.y[i] ) );
      maxpos = std::max( maxpos, std::hypot( CL.x_end() - cd.x[n - 1], CL.y_end() - cd.y[n - 1] ) );
      for ( integer i = 1; i < CL.num_segments(); ++i )
        maxang = std::max( maxang, std::abs( CL.get( i - 1 ).theta_end() - CL.get( i ).theta_begin() ) );
      check_near( tag + ": the nodes do not move", maxpos, 0, 1e-9 );
      check_near( tag + ": theta_end(i-1) == theta_begin(i) (adjust_angles)", maxang, 0, 1e-9 );
    }
  }

}  // namespace

int main( int argc, char ** argv )
{
  if ( argc > 1 ) g_only = argv[1];
  fmt::print( "Regression tests for ClothoidList / BiarcList / PolyLine / Dubins / Dubins3p\n" );

  section( "1. ClothoidList::push_back(BiarcList): one node per clothoid", test_clothoidlist_from_biarclist );
  section( "2. PolyLine in place trim", test_polyline_trim );
  section( "3. BiarcList::trim", test_biarclist_trim );
  section( "4. stale caches after mutators", test_stale_caches );
  section( "5. triangle vectors cleared before refill (noAABBtree)", test_intersect_twice_no_aabb );
  section( "6. ClothoidList::closest_point_in_s_range_ISO", test_closest_in_s_range );
  section( "7. PolyLine::closest_point_ISO", test_polyline_closest );
  section( "8. Dubins copy / scale / closest point / reverse / collision", test_dubins );
  section( "8b/9. Dubins3p solution_type_string and collision with Dubins", test_dubins3p );
  section( "10. bbox of a segment drawn right to left", test_bbox );
  section( "11. self assignment, closed flag, build(empty list)", test_copy_semantics );
  section( "12. range reduction with huge abscissa", test_huge_s );
  section( "13. Dubins3p ELLIPSE with concentric circles", test_dubins3p_ellipse_concentric );
  section( "smooth_quasi_G2", test_smooth_quasi_G2 );
  section( "empty lists", test_empty_lists );
  section( "14a. BiarcList::trim with s_begin / s_end on interior nodes", test_trim_on_nodes_biarclist );
  section( "14b. PolyLine::trim with s_begin / s_end on interior nodes", test_trim_on_nodes_polyline );
  section( "14c. ClothoidList::trim with s_begin / s_end on interior nodes", test_trim_on_nodes_clothoidlist );
  section( "15. closed ClothoidList: ranges with s_end = L", test_closed_list_ranges );
  section( "16a. Dubins closest_point_ISO with offset", test_dubins_closest_offset );
  section( "16b. Dubins3p closest_point_ISO with offset", test_dubins3p_closest_offset );
  section( "17. closed flag reset by init() / build", test_closed_flag_reset );
  section( "18. trim( a, b, *this )", test_trim_into_this );
  section( "19. closest point with NaN query", test_closest_nan_query );
  section( "20. smooth_quasi_G2 with angles > pi/2", test_smooth_quasi_G2_large_angles );
  section( "21. ClothoidList::build( Dubins3p ), Dubins3p::build( Dubins3p )", test_build_from_dubins3p );
  section( "22. intersect_ISO / collision_ISO of two offsets of the same object (this == &C)", test_self_offset_intersection );

  fmt::print( "\n{} checks, {} failed\n", g_nchecks, g_nfail );
  return g_nfail == 0 ? 0 : 1;
}
