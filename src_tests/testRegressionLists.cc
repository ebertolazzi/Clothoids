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

  fmt::print( "\n{} checks, {} failed\n", g_nchecks, g_nfail );
  return g_nfail == 0 ? 0 : 1;
}
