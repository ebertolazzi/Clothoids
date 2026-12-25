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

// workaround for windows that defines max and min as macros!
#ifdef max
#undef max
#endif
#ifdef min
#undef min
#endif

#include <cmath>
#include <cfloat>
#include <algorithm>

namespace G2lib
{

#ifdef G2LIB_DEBUG
#define G2LIB_DEBUG_TICTOC Utils::TicToc tictoc
#define G2LIB_DEBUG_TIC tictoc.tic()
#define G2LIB_DEBUG_TOC tictoc.toc()
#else
#define G2LIB_DEBUG_TICTOC
#define G2LIB_DEBUG_TIC
#define G2LIB_DEBUG_TOC
#endif

  using std::abs;
  using std::ceil;
  using std::floor;
  using std::isfinite;
  using std::max;
  using std::min;
  using std::swap;
  using std::vector;

  integer   ClothoidCurve::m_max_iter  = 10;
  real_type ClothoidCurve::m_tolerance = 1e-10;  // 1 degree

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidCurve::setup( GenericContainer const & gc )
  {
    string const    where{ fmt::format( "ClothoidCurve[{}]::setup( gc ):", this->name() ) };
    real_type const x0{ gc.get_map_number( "x0", where ) };
    real_type const y0{ gc.get_map_number( "y0", where ) };
    real_type const theta0{ gc.get_map_number( "theta0", where ) };
    real_type const x1{ gc.get_map_number( "x1", where ) };
    real_type const y1{ gc.get_map_number( "y1", where ) };
    real_type const theta1{ gc.get_map_number( "theta1", where ) };
    bool const      ok = this->build_G1( x0, y0, theta0, x1, y1, theta1 );
    Utils::Check( ok, "ClothoidCurve[{}]::setup( gc ) failed\n", this->name() );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  ClothoidCurve::ClothoidCurve( string_view const name ) : BaseCurve( name )
  {
    m_CD.m_x0     = 0;
    m_CD.m_y0     = 0;
    m_CD.m_theta0 = 0;
    m_CD.m_kappa0 = 0;
    m_CD.m_dk     = 0;
    m_L           = 0;
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  ClothoidCurve::ClothoidCurve( ClothoidCurve const & s ) : BaseCurve( s.name() )
  { this->copy( s ); }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  ClothoidCurve::ClothoidCurve(
    real_type const   x0,
    real_type const   y0,
    real_type const   theta0,
    real_type const   k,
    real_type const   dk,
    real_type const   L,
    string_view const name )
    : BaseCurve( name )
  {
    m_CD.m_x0     = x0;
    m_CD.m_y0     = y0;
    m_CD.m_theta0 = theta0;
    m_CD.m_kappa0 = k;
    m_CD.m_dk     = dk;
    m_L           = L;
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  ClothoidCurve::ClothoidCurve(
    real_type const P0[],
    real_type const theta0,
    real_type const P1[],
    real_type const theta1,
    string const &  name )
    : BaseCurve( name )
  { build_G1( P0[0], P0[1], theta0, P1[0], P1[1], theta1 ); }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  void ClothoidCurve::copy( ClothoidCurve const & c )
  {
    m_CD        = c.m_CD;
    m_L         = c.m_L;
    m_aabb_done = false;
    m_aabb_triangles.clear();
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  void ClothoidCurve::build( LineSegment const & LS )
  {
    m_CD.m_x0     = LS.m_x0;
    m_CD.m_y0     = LS.m_y0;
    m_CD.m_theta0 = LS.m_theta0;
    m_CD.m_kappa0 = 0;
    m_CD.m_dk     = 0;
    m_L           = LS.m_L;
    m_aabb_done   = false;
    m_aabb_triangles.clear();
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  void ClothoidCurve::build( CircleArc const & C )
  {
    m_CD.m_x0     = C.m_x0;
    m_CD.m_y0     = C.m_y0;
    m_CD.m_theta0 = C.m_theta0;
    m_CD.m_kappa0 = C.m_k;
    m_CD.m_dk     = 0;
    m_L           = C.m_L;
    m_aabb_done   = false;
    m_aabb_triangles.clear();
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  void ClothoidCurve::build( Biarc const & )
  { Utils::Error( "cannot convert from Biarc to ClothoidCurve\n" ); }
  void ClothoidCurve::build( PolyLine const & )
  { Utils::Error( "cannot convert from PolyLine to ClothoidCurve\n" ); }
  void ClothoidCurve::build( BiarcList const & )
  { Utils::Error( "cannot convert from BiarcList to ClothoidCurve\n" ); }
  void ClothoidCurve::build( ClothoidList const & )
  { Utils::Error( "cannot convert from ClothoidList to ClothoidCurve\n" ); }
  void ClothoidCurve::build( Dubins const & )
  { Utils::Error( "cannot convert from Dubins to ClothoidCurve\n" ); }
  void ClothoidCurve::build( Dubins3p const & )
  { Utils::Error( "cannot convert from Dubins3p to ClothoidCurve\n" ); }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  void ClothoidCurve::build( real_type x0, real_type y0, real_type theta0, real_type k, real_type dk, real_type L )
  {
    Utils::Check(
      L > 0,
      "ClothoidCurve::build( x₀={}, y₀={}, θ₀={}, k={}, Δk={}, L={} )\n"
      "L must be positive!\n",
      x0,
      y0,
      theta0,
      k,
      dk,
      L );
    m_CD.m_x0     = x0;
    m_CD.m_y0     = y0;
    m_CD.m_theta0 = theta0;
    m_CD.m_kappa0 = k;
    m_CD.m_dk     = dk;
    m_L           = L;
    m_aabb_done   = false;
    m_aabb_triangles.clear();
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  int ClothoidCurve::build_G1(
    real_type const x0,
    real_type const y0,
    real_type const theta0,
    real_type const x1,
    real_type const y1,
    real_type const theta1,
    real_type const tol )
  {
    m_aabb_done = false;
    m_aabb_triangles.clear();
    G2derivative G;
    bool         ok = m_CD.build_G1( x0, y0, theta0, x1, y1, theta1, G, tol );
    m_L             = G.L;
    return ok;
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  int ClothoidCurve::build_G1_D(
    real_type const x0,
    real_type const y0,
    real_type const theta0,
    real_type const x1,
    real_type const y1,
    real_type const theta1,
    G2derivative &  G,
    real_type const tol )
  {
    m_aabb_done = false;
    m_aabb_triangles.clear();
    bool ok = m_CD.build_G1_D( x0, y0, theta0, x1, y1, theta1, G, tol );
    m_L     = G.L;
    return ok;
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  int ClothoidCurve::build_G1_DD(
    real_type const x0,
    real_type const y0,
    real_type const theta0,
    real_type const x1,
    real_type const y1,
    real_type const theta1,
    G2derivative &  G,
    real_type const tol )
  {
    m_aabb_done = false;
    m_aabb_triangles.clear();
    bool ok = m_CD.build_G1_DD( x0, y0, theta0, x1, y1, theta1, G, tol );
    m_L     = G.L;
    return ok;
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  bool ClothoidCurve::build_forward(
    real_type const x0,
    real_type const y0,
    real_type const theta0,
    real_type const kappa0,
    real_type const x1,
    real_type const y1,
    real_type const tol )
  {
    m_aabb_done = false;
    m_aabb_triangles.clear();
    return m_CD.build_forward( x0, y0, theta0, kappa0, x1, y1, tol, m_L );
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  ClothoidCurve::ClothoidCurve( LineSegment const & LS ) : BaseCurve( LS.name() )
  {
    m_CD.m_x0     = LS.m_x0;
    m_CD.m_y0     = LS.m_y0;
    m_CD.m_theta0 = LS.m_theta0;
    m_CD.m_kappa0 = 0;
    m_CD.m_dk     = 0;
    m_L           = LS.m_L;
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  ClothoidCurve::ClothoidCurve( CircleArc const & C ) : BaseCurve( C.name() )
  {
    m_CD.m_x0     = C.m_x0;
    m_CD.m_y0     = C.m_y0;
    m_CD.m_theta0 = C.m_theta0;
    m_CD.m_kappa0 = C.m_k;
    m_CD.m_dk     = 0;
    m_L           = C.m_L;
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .


  ClothoidCurve::ClothoidCurve( BaseCurve const * pC ) : ClothoidCurve( pC->name() )
  {
    G2LIB_DEBUG_MESSAGE( "ClothoidCurve convert: {}\n", pC->type_name() );

    switch ( pC->type() )
    {
      case CurveType::LINE:
        G2LIB_DEBUG_MESSAGE( "LineSegment -> ClothoidCurve\n" );
        this->build( *dynamic_cast<LineSegment const *>( pC ) );
        break;
      case CurveType::CIRCLE:
        G2LIB_DEBUG_MESSAGE( "CircleArc -> ClothoidCurve\n" );
        this->build( *dynamic_cast<CircleArc const *>( pC ) );
        break;
      case CurveType::CLOTHOID:
        G2LIB_DEBUG_MESSAGE( "ClothoidCurve -> ClothoidCurve\n" );
        this->copy( *dynamic_cast<ClothoidCurve const *>( pC ) );
        break;
      default: Utils::Error( "ClothoidList constructor cannot convert from: {}\n", pC->type_name() );
    }
  }

  real_type ClothoidCurve::length_ISO( real_type offs ) const
  {
    real_type const & k0 = m_CD.m_kappa0;
    real_type const & dk = m_CD.m_dk;

    // f(s) = 1 - offs * k(s)
    auto f = [&]( real_type s ) -> real_type { return 1 - offs * ( k0 + dk * s ); };

    // se non cambia segno (f lineare) → formula chiusa: int |f| = L |f(L/2)|
    // (the test is written with signs to avoid products that under/overflow, and to
    //  include the cases f(0) = 0 or f(L) = 0 where there is no interior zero)
    real_type const f0 = f( 0 );
    real_type const fL = f( m_L );
    if ( ( f0 >= 0 && fL >= 0 ) || ( f0 <= 0 && fL <= 0 ) ) return m_L * std::abs( f( m_L / 2 ) );

    // punto di annullamento (cuspide)
    real_type s0 = f( 0 ) / ( offs * dk );

    // integrazione a tratti con valore assoluto
    auto integral = [&]( real_type s1, real_type s2 ) -> real_type
    {
      real_type ds = s2 - s1;
      return ds - offs * ( k0 * ds + 0.5 * dk * ( s2 * s2 - s1 * s1 ) );
    };

    real_type L1 = std::abs( integral( 0, s0 ) );
    real_type L2 = std::abs( integral( s0, m_L ) );

    return L1 + L2;
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  void ClothoidCurve::optimized_sample_internal_ISO(
    real_type const     s_begin,
    real_type const     s_end,
    real_type const     offs,
    real_type const     ds,
    real_type const     max_angle,
    vector<real_type> & s ) const
  {
    real_type ss  = s_begin;
    real_type thh = theta( s_begin );
    for ( integer npts = 0; ss < s_end; ++npts )
    {
      Utils::Check(
        npts < 100000000,
        "ClothoidCurve::optimized_sample_internal "
        "is generating too much points (>100000000)\n"
        "something is going wrong or parameters are not well set\n" );
      // estimate angle variation and compute step accodingly
      real_type k   = m_CD.kappa( ss );
      // the speed of the offset curve P + offs*n is |1 - offs*k|
      real_type const speed = abs( 1 - k * offs );
      // scale length with offset: dss = min( ds / speed, s_end - ss ), without dividing by a null speed
      real_type dss = speed * ( s_end - ss ) > ds ? ds / speed : s_end - ss;
      real_type sss = ss + dss;
      if ( sss > s_end )
      {
        sss = s_end;
        dss = s_end - ss;
      }
      if ( abs( k * dss ) > max_angle )
      {
        dss = abs( max_angle / k );
        sss = ss + dss;
      }
      // check and recompute if necessary
      real_type thhh = theta( sss );
      if ( abs( thh - thhh ) > max_angle )
      {
        k    = m_CD.kappa( sss );
        dss  = abs( max_angle / k );
        sss  = ss + dss;
        thhh = theta( sss );
      }
      ss  = sss;
      thh = thhh;
      s.emplace_back( ss );
    }
    s.back() = s_end;
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  void ClothoidCurve::optimized_sample_ISO(
    real_type const     offs,
    integer const       npts,
    real_type const     max_angle,
    vector<real_type> & s ) const
  {
    s.clear();
    s.reserve( static_cast<size_t>( npts ) );
    s.emplace_back( 0 );

    real_type const ds = m_L / npts;
    if ( m_CD.m_kappa0 * m_CD.m_dk >= 0 || m_CD.kappa( m_L ) * m_CD.m_dk <= 0 )
    {
      optimized_sample_internal_ISO( 0, m_L, offs, ds, max_angle, s );
    }
    else
    {
      // flex inside, split clothoid
      real_type const sflex = -m_CD.m_kappa0 / m_CD.m_dk;
      optimized_sample_internal_ISO( 0, sflex, offs, ds, max_angle, s );
      optimized_sample_internal_ISO( sflex, m_L, offs, ds, max_angle, s );
    }
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  /*\
   |  _    _   _____    _                _
   | | |__| |_|_   _| _(_)__ _ _ _  __ _| |___
   | | '_ \ '_ \| || '_| / _` | ' \/ _` | / -_)
   | |_.__/_.__/|_||_| |_\__,_|_||_\__, |_\___|
   |                               |___/
  \*/

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  void ClothoidCurve::bb_triangles_internal_ISO(
    real_type const      offs,
    vector<Triangle2D> & tvec,
    real_type const      s_begin,
    real_type const      s_end,
    real_type const      max_angle,
    real_type const      max_size,
    integer const        icurve ) const
  {
    static real_type const one_degree = Utils::m_pi / 180;

    real_type       ss  = s_begin;
    real_type       thh = m_CD.theta( ss );
    real_type const MX  = min( m_L, max_size );
    for ( integer npts = 0; ss < s_end; ++npts )
    {
      Utils::Check(
        npts < 100000000,
        "ClothoidCurve::bb_triangles_internal "
        "is generating too much triangles (>100000000)\n"
        "something is going wrong or parameters are not well set\n" );

      // estimate angle variation and compute step accodingly
      real_type k   = m_CD.kappa( ss );
      real_type dss = MX / ( 1 + abs( k * offs ) );  // scale length with offset
      real_type sss = ss + dss;
      if ( sss > s_end )
      {
        sss = s_end;
        dss = s_end - ss;
      }
      if ( abs( k * dss ) > max_angle )
      {
        dss = abs( max_angle / k );
        sss = ss + dss;
      }
      // check and recompute if necessary
      real_type thhh = theta( sss );
      if ( abs( thh - thhh ) > max_angle )
      {
        k    = m_CD.kappa( sss );
        dss  = abs( max_angle / k );
        sss  = ss + dss;
        thhh = theta( sss );
      }

      real_type x0, y0, x1, y1;
      m_CD.eval_ISO( ss, offs, x0, y0 );
      m_CD.eval_ISO( sss, offs, x1, y1 );

      real_type const tx0   = cos( thh );
      real_type const ty0   = sin( thh );
      real_type       alpha = sss - ss;  // se angolo troppo piccolo uso approx piu rozza
      if ( abs( thh - thhh ) > one_degree )
      {
        real_type const tx1 = cos( thhh );
        real_type const ty1 = sin( thhh );
        real_type const det = tx1 * ty0 - tx0 * ty1;
        real_type const dx  = x1 - x0;
        real_type const dy  = y1 - y0;
        alpha               = ( dy * tx1 - dx * ty1 ) / det;
      }

      real_type const x2 = x0 + alpha * tx0;
      real_type const y2 = y0 + alpha * ty0;
      Triangle2D      t( x0, y0, x2, y2, x1, y1, ss, sss, icurve );

      tvec.emplace_back( t );

      ss  = sss;
      thh = thhh;
    }
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  void ClothoidCurve::bb_triangles_ISO(
    real_type const      offs,
    vector<Triangle2D> & tvec,
    real_type const      max_angle,
    real_type const      max_size,
    integer const        icurve ) const
  {
    if ( m_CD.m_kappa0 * m_CD.m_dk >= 0 || m_CD.kappa( m_L ) * m_CD.m_dk <= 0 )
    {
      bb_triangles_internal_ISO( offs, tvec, 0, m_L, max_angle, max_size, icurve );
    }
    else
    {
      // flex inside, split clothoid
      real_type const sflex = -m_CD.m_kappa0 / m_CD.m_dk;
      bb_triangles_internal_ISO( offs, tvec, 0, sflex, max_angle, max_size, icurve );
      bb_triangles_internal_ISO( offs, tvec, sflex, m_L, max_angle, max_size, icurve );
    }
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
  /*\
   |  ___ ___
   | | _ ) _ ) _____ __
   | | _ \ _ \/ _ \ \ /
   | |___/___/\___/_\_\
  \*/

  void ClothoidCurve::bbox_ISO(
    real_type const offs,
    real_type &     xmin,
    real_type &     ymin,
    real_type &     xmax,
    real_type &     ymax ) const
  {
    vector<Triangle2D> tvec;
    bb_triangles_ISO( offs, tvec, Utils::m_pi / 18, 1e100, 0 );
    xmin = ymin = Utils::Inf<real_type>();
    xmax = ymax = -xmin;
    for ( auto const & T : tvec )
    {
      // - - - - - - - - - - - - - - - - - - - -
      if ( T.x1() < xmin ) xmin = T.x1();
      if ( T.x1() > xmax ) xmax = T.x1();
      if ( T.x2() < xmin ) xmin = T.x2();
      if ( T.x2() > xmax ) xmax = T.x2();
      if ( T.x3() < xmin ) xmin = T.x3();
      if ( T.x3() > xmax ) xmax = T.x3();
      // - - - - - - - - - - - - - - - - - - - -
      if ( T.y1() < ymin ) ymin = T.y1();
      if ( T.y1() > ymax ) ymax = T.y1();
      if ( T.y2() < ymin ) ymin = T.y2();
      if ( T.y2() > ymax ) ymax = T.y2();
      if ( T.y3() < ymin ) ymin = T.y3();
      if ( T.y3() > ymax ) ymax = T.y3();
    }
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
  /*\
   |     _        _    ____  ____  _
   |    / \      / \  | __ )| __ )| |_ _ __ ___  ___
   |   / _ \    / _ \ |  _ \|  _ \| __| '__/ _ \/ _ \
   |  / ___ \  / ___ \| |_) | |_) | |_| | |  __/  __/
   | /_/   \_\/_/   \_\____/|____/ \__|_|  \___|\___|
  \*/

  void ClothoidCurve::build_AABBtree_ISO( real_type const offs, real_type const max_angle, real_type const max_size )
    const
  {
#ifdef CLOTHOIDS_USE_THREADS
    std::lock_guard lock( m_aabb_mutex );
#endif

    if (
      m_aabb_done && Utils::is_zero( offs - m_aabb_offs ) && Utils::is_zero( max_angle - m_aabb_max_angle ) &&
      Utils::is_zero( max_size - m_aabb_max_size ) )
      return;

    m_aabb_triangles.clear();  // bb_triangles_ISO only appends
    bb_triangles_ISO( offs, m_aabb_triangles, max_angle, max_size, 0 );

    integer       ipos{ 0 };
    integer const nobj{ static_cast<integer>( m_aabb_triangles.size() ) };
    m_aabb_tree.set_max_num_objects_per_node( G2LIB_AABB_CUT );
    m_aabb_tree.allocate( nobj, 2 );  // nbox, space dimension
    real_type bbox_min[2], bbox_max[2];
    for ( auto const & clot : m_aabb_triangles )
    {
      clot.bbox( bbox_min[0], bbox_min[1], bbox_max[0], bbox_max[1] );
      m_aabb_tree.replace_bbox( bbox_min, bbox_max, ipos );
      ++ipos;
    }
    m_aabb_tree.build();
    m_aabb_done      = true;
    m_aabb_offs      = offs;
    m_aabb_max_angle = max_angle;
    m_aabb_max_size  = max_size;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  /*\
   |            _ _ _     _
   |   ___ ___ | | (_)___(_) ___  _ __
   |  / __/ _ \| | | / __| |/ _ \| '_ \
   | | (_| (_) | | | \__ \ | (_) | | | |
   |  \___\___/|_|_|_|___/_|\___/|_| |_|
  \*/

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  bool ClothoidCurve::collision_ISO( real_type offs, ClothoidCurve const & C, real_type offs_C ) const
  {
    if ( this == &C )
    {
      // same object: building the tree of the second offset would overwrite the first one
      ClothoidCurve const tmp( C );
      return this->collision_ISO( offs, tmp, offs_C );
    }
    G2LIB_DEBUG_MESSAGE( "ClothoidCurve::collision_ISO( offs={}, C, offs_C={}\n", offs, offs_C );

    G2LIB_DEBUG_TICTOC;

    G2LIB_DEBUG_TIC;
    this->build_AABBtree_ISO( offs );
    C.build_AABBtree_ISO( offs_C );
    G2LIB_DEBUG_TOC;

    G2LIB_DEBUG_MESSAGE(
      "ClothoidCurve::collision_ISO( offs={}, C, offs_C={} ) build_AABBtree_ISO elapsed {}ms\n",
      offs,
      offs_C,
      tictoc.elapsed_ms() );

    G2LIB_DEBUG_TIC;
    AABB_MAP intersectList;
    m_aabb_tree.intersect_and_refine( C.m_aabb_tree, intersectList );
    G2LIB_DEBUG_TOC;

    G2LIB_DEBUG_MESSAGE(
      "ClothoidCurve::collision_ISO intersect_and_refine elapsed {}ms candidated #{}\n",
      tictoc.elapsed_ms(),
      intersectList.size() );

    G2LIB_DEBUG_TIC;
    bool collide = false;
    for ( const auto & [fst, snd] : intersectList )
    {
      integer i{ fst };
      Utils::Check(
        i >= 0 && i < static_cast<integer>( m_aabb_triangles.size() ),
        "ClothoidCurve::collision_ISO( offs={}, C, offs_C={} ) i={} out of range [0,{})\n",
        offs,
        offs_C,
        i,
        m_aabb_triangles.size() );
      Triangle2D const & T1 = m_aabb_triangles.at( i );
      for ( integer j : snd )
      {
        Utils::Check(
          j >= 0 && j < static_cast<integer>( C.m_aabb_triangles.size() ),
          "ClothoidCurve::collision_ISO( offs={}, C, offs_C={} ) j={} out of range [0,{})\n",
          offs,
          offs_C,
          j,
          C.m_aabb_triangles.size() );
        Triangle2D const & T2 = C.m_aabb_triangles.at( j );
        real_type          ss1, ss2;
        collide = this->aabb_intersect_ISO( T1, offs, &C, T2, offs_C, ss1, ss2 );
        if ( collide ) break;
      }
      if ( collide ) break;
    }

    G2LIB_DEBUG_TOC;
    G2LIB_DEBUG_MESSAGE( "ClothoidCurve collision_ISO: collisions elapsed {}ms\n", tictoc.elapsed_ms() );

    return collide;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  //!
  //! Collision detection
  //!
  //! \param[in] offs      curve offset
  //! \param[in] C         curve to compare for collision detection
  //! \param[in] offs_C    curve offset
  //! \param[in] max_angle maximum angle variation
  //! \param[in] max_size  if the segment is larger then this parameter is split
  //!
  bool ClothoidCurve::approximate_collision_ISO(
    real_type             offs,
    ClothoidCurve const & C,
    real_type const       offs_C,
    real_type const       max_angle,
    real_type const       max_size ) const
  {
    if ( this == &C )
    {
      // same object: building the tree of the second offset would overwrite the first one
      ClothoidCurve const tmp( C );
      return this->approximate_collision_ISO( offs, tmp, offs_C, max_angle, max_size );
    }
    this->build_AABBtree_ISO( offs, max_angle, max_size );
    C.build_AABBtree_ISO( offs_C, max_angle, max_size );

    AABB_MAP intersectList;
    m_aabb_tree.intersect_and_refine( C.m_aabb_tree, intersectList );

    for ( const auto & [fst, snd] : intersectList )
    {
      integer i{ fst };
      Utils::Check(
        i >= 0 && i < static_cast<integer>( m_aabb_triangles.size() ),
        "ClothoidCurve::collision_ISO( offs={}, C, offs_C={} ) i={} out of range [0,{})\n",
        offs,
        offs_C,
        i,
        m_aabb_triangles.size() );
      Triangle2D const & T1 = m_aabb_triangles.at( i );
      for ( integer j : snd )
      {
        Utils::Check(
          j >= 0 && j < static_cast<integer>( C.m_aabb_triangles.size() ),
          "ClothoidCurve::collision_ISO( offs={}, C, offs_C={} ) j={} out of range [0,{})\n",
          offs,
          offs_C,
          j,
          C.m_aabb_triangles.size() );
        Triangle2D const & T2{ C.m_aabb_triangles.at( j ) };
        if ( T1.overlap( T2 ) ) return true;
      }
    }
    return false;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  bool ClothoidCurve::collision( BaseCurve const * pC ) const
  {
    if ( pC->type() == CurveType::CLOTHOID )
    {
      ClothoidCurve const & C = *dynamic_cast<ClothoidCurve const *>( pC );
      return this->collision( C );
    }
    // ClothoidCurve can be built only from LINE, CIRCLE and CLOTHOID: promote the other types
    CurveType const CT{ curve_promote( this->type(), pC->type() ) };
    if ( CT == CurveType::CLOTHOID )
    {
      ClothoidCurve const C( pC );
      return this->collision( C );
    }
    return G2lib::collision( this, pC );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  bool ClothoidCurve::collision_ISO( real_type const offs, BaseCurve const * pC, real_type const offs_C ) const
  {
    if ( pC->type() == CurveType::CLOTHOID )
    {
      ClothoidCurve const & C = *dynamic_cast<ClothoidCurve const *>( pC );
      return this->collision_ISO( offs, C, offs_C );
    }
    CurveType const CT{ curve_promote( this->type(), pC->type() ) };
    if ( CT == CurveType::CLOTHOID )
    {
      ClothoidCurve const C( pC );
      return this->collision_ISO( offs, C, offs_C );
    }
    return G2lib::collision_ISO( this, offs, pC, offs_C );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  /*\
   |  _       _                          _
   | (_)_ __ | |_ ___ _ __ ___  ___  ___| |_
   | | | '_ \| __/ _ \ '__/ __|/ _ \/ __| __|
   | | | | | | ||  __/ |  \__ \  __/ (__| |_
   | |_|_| |_|\__\___|_|  |___/\___|\___|\__|
  \*/

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  bool ClothoidCurve::aabb_intersect_ISO(
    Triangle2D const &    T1,
    real_type const       offs,
    ClothoidCurve const * pC,
    Triangle2D const &    T2,
    real_type             offs_C,
    real_type &           ss1,
    real_type &           ss2 ) const
  {
    // Pre-calcolo valori costanti
    real_type const eps1   = machepsi1000 * m_L;
    real_type const eps2   = machepsi1000 * pC->m_L;
    real_type const s1_min = T1.S0() - eps1;
    real_type const s1_max = T1.S1() + eps1;
    real_type const s2_min = T2.S0() - eps2;
    real_type const s2_max = T2.S1() + eps2;

    // Valori iniziali al centro degli intervalli
    ss1 = ( s1_min + s1_max ) * 0.5;
    ss2 = ( s2_min + s2_max ) * 0.5;

    // Variabili locali per ridurre accessi a memoria
    real_type p1[2], p2[2], t1[2], t2[2];
    real_type px, py, det;
    integer   nout = 0;

    // Pre-calcolo tolleranza al quadrato per confronto più efficiente
    real_type const tol = m_tolerance * std::max<real_type>( 1, m_L );

    // Newton iteration con condizioni di uscita ottimizzate
    for ( integer i = 0; i < m_max_iter; ++i )
    {
      // Valutazione punti e tangenti
      m_CD.eval_ISO( ss1, offs, p1[0], p1[1] );
      m_CD.eval_ISO_D( ss1, offs, t1[0], t1[1] );
      pC->m_CD.eval_ISO( ss2, offs_C, p2[0], p2[1] );
      pC->m_CD.eval_ISO_D( ss2, offs_C, t2[0], t2[1] );

      // Calcolo vettore differenza
      px = p2[0] - p1[0];
      py = p2[1] - p1[1];

      // Verifica convergenza (uso norma² per evitare sqrt)
      if ( hypot( px, py ) <= tol )
      {
        // Clamp finale ai limiti esatti (senza epsilon)
        ss1 = std::clamp( ss1, T1.S0(), T1.S1() );
        ss2 = std::clamp( ss2, T2.S0(), T2.S1() );
        return true;
      }

      /*
      // risolvo il sistema
      // p1 + alpha * t1 = p2 + beta * t2
      // alpha * t1 - beta * t2 = p2 - p1
      //
      //  / t1[0] -t2[0] \ / alpha \ = / p2[0] - p1[0] \
      //  \ t1[1] -t2[1] / \ beta  /   \ p2[1] - p1[1] /
      */

      // Calcolo determinante
      det = t2[0] * t1[1] - t1[0] * t2[1];

      // Controllo determinante quasi zero
      if ( std::abs( det ) < std::numeric_limits<real_type>::min() ) break;

      // Update dei parametri
      ss1 += ( py * t2[0] - px * t2[1] ) / det;
      ss2 += ( t1[0] * py - t1[1] * px ) / det;

      // Verifica finitezza
      if ( !( std::isfinite( ss1 ) && std::isfinite( ss2 ) ) ) break;

      // Clamping e controllo uscita dai bounds
      bool out_of_bounds = false;

      if ( ss1 < s1_min )
      {
        ss1           = s1_min;
        out_of_bounds = true;
      }
      else if ( ss1 > s1_max )
      {
        ss1           = s1_max;
        out_of_bounds = true;
      }

      if ( ss2 < s2_min )
      {
        ss2           = s2_min;
        out_of_bounds = true;
      }
      else if ( ss2 > s2_max )
      {
        ss2           = s2_max;
        out_of_bounds = true;
      }

      // Controllo troppe uscite dai bounds
      if ( out_of_bounds && ( ++nout > 3 ) ) break;
    }

    return false;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidCurve::intersect_ISO( real_type offs, ClothoidCurve const & C, real_type offs_C, IntersectList & ilist )
    const
  {
    real_type ss1, ss2;
    G2LIB_DEBUG_TICTOC;

    if ( intersect_with_AABBtree && this == &C )
    {
      // same object: building the tree of the second offset would overwrite the first one
      ClothoidCurve const tmp( C );
      this->intersect_ISO( offs, tmp, offs_C, ilist );
    }
    else if ( intersect_with_AABBtree )
    {
      G2LIB_DEBUG_TIC;

      this->build_AABBtree_ISO( offs );
      C.build_AABBtree_ISO( offs_C );

      G2LIB_DEBUG_TOC;
      G2LIB_DEBUG_MESSAGE( "ClothoidCurve intersect_ISO: build_AABBtree_ISO elapsed {}ms\n", tictoc.elapsed_ms() );

      G2LIB_DEBUG_TIC;
      AABB_MAP intersectList;
      m_aabb_tree.intersect_and_refine( C.m_aabb_tree, intersectList );
      G2LIB_DEBUG_TOC;

      G2LIB_DEBUG_MESSAGE(
        "ClothoidCurve intersect_ISO: intersect_and_refine elapsed {}ms candidated #{}\n",
        tictoc.elapsed_ms(),
        intersectList.size() );

      G2LIB_DEBUG_TIC;
      for ( const auto & [fst, snd] : intersectList )
      {
        integer i = fst;
        Utils::Check(
          i >= 0 && i < static_cast<integer>( m_aabb_triangles.size() ),
          "ClothoidCurve::intersect_ISO( offs={}, C, offs_C={}, ilist ) i={} out of range [0,{})\n",
          offs,
          offs_C,
          i,
          m_aabb_triangles.size() );
        Triangle2D const & T1 = m_aabb_triangles.at( i );
        for ( integer j : snd )
        {
          Utils::Check(
            j >= 0 && j < static_cast<integer>( C.m_aabb_triangles.size() ),
            "ClothoidCurve::intersect_ISO( offs={}, C, offs_C={}, ilist ) j={} out of range [0,{})\n",
            offs,
            offs_C,
            j,
            C.m_aabb_triangles.size() );
          Triangle2D const & T2{ C.m_aabb_triangles.at( j ) };
          bool const         converged{ aabb_intersect_ISO( T1, offs, &C, T2, offs_C, ss1, ss2 ) };
          if ( converged ) ilist.emplace_back( ss1, ss2 );
        }
      }

      G2LIB_DEBUG_TOC;
      G2LIB_DEBUG_MESSAGE(
        "ClothoidCurve intersect_ISO: intersections elapsed {}ms candidated #{}\n",
        tictoc.elapsed_ms(),
        intersectList.size() );
    }
    else
    {
      G2LIB_DEBUG_TIC;
      // local lists: the cached m_aabb_triangles must stay consistent with m_aabb_tree
      vector<Triangle2D> tvec1, tvec2;
      bb_triangles_ISO( offs, tvec1, Utils::m_pi / 18, 1e100, 0 );
      C.bb_triangles_ISO( offs_C, tvec2, Utils::m_pi / 18, 1e100, 0 );

      for ( Triangle2D const & T1 : tvec1 )
      {
        for ( Triangle2D const & T2 : tvec2 )
        {
          bool const converged{ aabb_intersect_ISO( T1, offs, &C, T2, offs_C, ss1, ss2 ) };
          if ( converged ) ilist.emplace_back( ss1, ss2 );
        }
      }

      G2LIB_DEBUG_TOC;
      G2LIB_DEBUG_MESSAGE(
        "ClothoidCurve intersect_ISO: intersections elapsed {}ms noAABB tree\n",
        tictoc.elapsed_ms() );
    }
  }

  void ClothoidCurve::intersect( BaseCurve const * pC, IntersectList & ilist ) const
  {
    if ( pC->type() == CurveType::CLOTHOID )
    {
      ClothoidCurve const & C = *dynamic_cast<ClothoidCurve const *>( pC );
      this->intersect( C, ilist );
    }
    else
    {
      // ClothoidCurve can be built only from LINE, CIRCLE and CLOTHOID: promote the other types
      CurveType const CT{ curve_promote( this->type(), pC->type() ) };
      if ( CT == CurveType::CLOTHOID )
      {
        ClothoidCurve const C( pC );
        this->intersect( C, ilist );
      }
      else
      {
        G2lib::intersect( this, pC, ilist );
      }
    }
  }

  void ClothoidCurve::intersect_ISO(
    real_type const   offs,
    BaseCurve const * pC,
    real_type const   offs_C,
    IntersectList &   ilist ) const
  {
    if ( pC->type() == CurveType::CLOTHOID )
    {
      ClothoidCurve const & C = *dynamic_cast<ClothoidCurve const *>( pC );
      this->intersect_ISO( offs, C, offs_C, ilist );
    }
    else
    {
      // ClothoidCurve can be built only from LINE, CIRCLE and CLOTHOID: promote the other types
      CurveType const CT{ curve_promote( this->type(), pC->type() ) };
      if ( CT == CurveType::CLOTHOID )
      {
        ClothoidCurve const C( pC );
        this->intersect_ISO( offs, C, offs_C, ilist );
      }
      else
      {
        G2lib::intersect_ISO( this, offs, pC, offs_C, ilist );
      }
    }
  }

  /*\
   |        _                     _   ____       _       _
   |    ___| | ___  ___  ___  ___| |_|  _ \ ___ (_)_ __ | |_
   |   / __| |/ _ \/ __|/ _ \/ __| __| |_) / _ \| | '_ \| __|
   |  | (__| | (_) \__ \  __/\__ \ |_|  __/ (_) | | | | | |_
   |   \___|_|\___/|___/\___||___/\__|_|   \___/|_|_| |_|\__|
  \*/

  void ClothoidCurve::closest_point_internal(
    real_type   s_begin,
    real_type   s_end,
    real_type   qx,
    real_type   qy,
    real_type   offs,
    real_type & x,
    real_type & y,
    real_type & s,
    real_type & dst ) const
  {
#if 1
    // minimize using circle approximation
    s = ( s_begin + s_end ) / 2;
    if ( m_max_iter <= 0 ) m_CD.eval_ISO( s, offs, x, y );  // outputs are always set
    integer nout{ 0 };
    integer n_ok{ 0 };
    for ( integer iter{ 0 }; iter < m_max_iter; ++iter )
    {
      // osculating circle
      m_CD.eval_ISO( s, offs, x, y );
      real_type const th = m_CD.theta( s );
      real_type const kk = m_CD.kappa( s );
      // the speed of the offset curve P + offs*n is sc = 1 - offs*kk (signed)
      real_type const sc = 1 - kk * offs;
      // at a singular point of the offset curve (sc = 0) the osculating circle is undefined
      if ( !( abs( sc ) > machepsi100 ) ) break;
      real_type ds = projectPointOnCircle( x, y, th, kk / sc, qx, qy ) / sc;

      s += ds;

      bool out = false;
      if ( s <= s_begin )
      {
        out = true;
        s   = s_begin;
      }
      else if ( s >= s_end )
      {
        out = true;
        s   = s_end;
      }

      if ( out )
      {
        if ( ++nout > 3 ) break;
      }
      else
      {
        // force one more iteration to improve accuracy
        if ( abs( ds ) <= m_tolerance && ++n_ok >= 2 ) break;
      }
    }
    dst = hypot( qx - x, qy - y );
#else
    real_type ds = ( s_end - s_begin ) / 10;
    for ( integer iter = 0; iter <= 10; ++iter )
    {
      real_type ss = s_begin + iter * ds;
      real_type xx, yy;
      CD.eval( ss, offs, xx, yy );
      real_type dx   = xx - qx;
      real_type dy   = yy - qy;
      real_type dst1 = hypot( dx, dy );
      if ( dst1 < dst )
      {
        s   = ss;
        x   = xx;
        y   = yy;
        dst = dst1;
      }
    }
#endif
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidCurve::closest_point_internal(
    real_type   qx,
    real_type   qy,
    real_type   offs,
    real_type & x,
    real_type & y,
    real_type & s,
    real_type & DST ) const
  {
    G2LIB_DEBUG_TICTOC;

    G2LIB_DEBUG_TIC;
    real_type xx, yy, ss;
    this->build_AABBtree_ISO( offs );
    DST = Utils::Inf<real_type>();
    // outputs are always set (start of the curve), also if no triangle improves DST (e.g. NaN input)
    s = 0;
    m_CD.eval_ISO( s, offs, x, y );
    G2LIB_DEBUG_TOC;

    G2LIB_DEBUG_MESSAGE(
      "ClothoidCurve::closest_point_internal: build_AABBtree_ISO elapsed {}ms\n",
      tictoc.elapsed_ms() );

    if ( m_aabb_tree.num_tree_nodes() > G2LIB_AABB_MIN_NODES && intersect_with_AABBtree )
    {
      G2LIB_DEBUG_TIC;
      AABB_SET        candidateList;
      real_type const xy[2]{ qx, qy };
      m_aabb_tree.min_distance_candidates( xy, candidateList );
      G2LIB_DEBUG_TOC;

      G2LIB_DEBUG_MESSAGE(
        "ClothoidCurve::closest_point_internal min_distance_candidates elapsed {}ms candidated #{}\n",
        tictoc.elapsed_ms(),
        candidateList.size() );

      Utils::Check( !candidateList.empty(), "ClothoidCurve::closest_point_internal no candidate\n" );

      G2LIB_DEBUG_TIC;
      for ( integer ipos : candidateList )
      {
        Utils::Check(
          ipos >= 0 && ipos < static_cast<integer>( m_aabb_triangles.size() ),
          "ClothoidCurve::closest_point_internal( qx={}, qy={}, offs={}, x, y, s, DST ) ipos={} out of range [0,{})\n",
          qx,
          qy,
          offs,
          ipos,
          m_aabb_triangles.size() );
        Triangle2D const & T = m_aabb_triangles.at( ipos );
        real_type          dst{ T.dist_min( qx, qy ) };
        if ( dst < DST )
        {
          // refine distance
          closest_point_internal( T.S0(), T.S1(), qx, qy, offs, xx, yy, ss, dst );
          if ( dst < DST )
          {
            DST = dst;
            s   = ss;
            x   = xx;
            y   = yy;
          }
        }
      }
      G2LIB_DEBUG_TOC;

      G2LIB_DEBUG_MESSAGE( "ClothoidCurve::closest_point_internal minimize elapsed {}ms\n", tictoc.elapsed_ms() );
    }
    else
    {
      G2LIB_DEBUG_TIC;
      for ( Triangle2D const & T : m_aabb_triangles )
      {
        real_type dst{ T.dist_min( qx, qy ) };
        if ( dst < DST )
        {
          // refine distance
          closest_point_internal( T.S0(), T.S1(), qx, qy, offs, xx, yy, ss, dst );
          if ( dst < DST )
          {
            DST = dst;
            s   = ss;
            x   = xx;
            y   = yy;
          }
        }
      }
      G2LIB_DEBUG_TOC;
      G2LIB_DEBUG_MESSAGE(
        "ClothoidCurve::closest_point_internal minimize elapsed {}ms (no AABB tree)\n",
        tictoc.elapsed_ms() );
    }
    if ( !( DST < Utils::Inf<real_type>() ) ) DST = hypot( qx - x, qy - y );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  integer ClothoidCurve::closest_point_ISO(
    real_type const qx,
    real_type const qy,
    real_type const offs,
    real_type &     x,
    real_type &     y,
    real_type &     s,
    real_type &     t,
    real_type &     DST ) const
  {
    this->closest_point_internal( qx, qy, offs, x, y, s, DST );

    // check if projection is orthogonal
    real_type nx, ny;
    nor_ISO( s, nx, ny );
    real_type const qxx = qx - x;
    real_type const qyy = qy - y;
    // (x,y) is on the offset curve P(s) + offs*n(s): t is the normal coordinate of q with
    // respect to the base curve, q = P(s) + n(s) * t, i.e. t = (q - (x,y)) . n + offs
    t                   = qxx * nx + qyy * ny + offs;
    real_type const pt  = abs( qxx * ny - qyy * nx );
    G2LIB_DEBUG_MESSAGE(
      "Clothoid::closest_point_ISO\n"
      "‖P-P₀ = {} and {}, |(P-P₀)•T| = {}\n",
      DST,
      hypot( qxx, qyy ),
      pt );
    return pt > TOL_ANGLE * hypot( qxx, qyy ) ? -1 : 1;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidCurve::theta_total_variation() const
  {
    // cerco punto minimo parabola
    // root = -k/dk;
    real_type const     kL{ m_CD.m_kappa0 };
    real_type const     kR{ m_CD.kappa( m_L ) };
    constexpr real_type thL{ 0 };
    real_type const     thR{ m_CD.delta_theta( m_L ) };
    if ( kL * kR < 0 )
    {
      real_type root{ -m_CD.m_kappa0 / m_CD.m_dk };
      if ( root > 0 && root < m_L )
      {
        real_type const thM = m_CD.delta_theta( root );
        return abs( thR - thM ) + abs( thM - thL );
      }
    }
    return abs( thR - thL );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidCurve::theta_min_max( real_type & thMin, real_type & thMax ) const
  {
    // cerco punto minimo parabola
    // root = -k/dk;
    real_type const kL{ m_CD.m_kappa0 };
    real_type const kR{ m_CD.kappa( m_L ) };
    real_type const thL{ 0 };
    real_type       thR{ m_CD.delta_theta( m_L ) };
    if ( thL < thR )
    {
      thMin = thL;
      thMax = thR;
    }
    else
    {
      thMin = thR;
      thMax = thL;
    }
    if ( kL * kR < 0 )
    {
      real_type const root{ -m_CD.m_kappa0 / m_CD.m_dk };
      if ( root > 0 && root < m_L )
      {
        real_type thM{ m_CD.delta_theta( root ) };
        if ( thM < thMin )
          thMin = thM;
        else if ( thM > thMax )
          thMax = thM;
      }
    }
    return thMax - thMin;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidCurve::curvature_min_max( real_type & kMin, real_type & kMax ) const
  {
    // cerco punto minimo parabola
    // root = -k/dk;
    kMin = m_CD.m_kappa0;
    kMax = m_CD.kappa( m_L );
    if ( kMax < kMin ) swap( kMax, kMin );
    return kMax - kMin;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidCurve::curvature_total_variation() const
  {
    // cerco punto minimo parabola
    // root = -k/dk;
    real_type const km = m_CD.m_kappa0;
    real_type const kp = m_CD.kappa( m_L );
    return abs( kp - km );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidCurve::integral_curvature2() const
  { return m_L * ( m_CD.m_kappa0 * ( m_CD.m_kappa0 + m_L * m_CD.m_dk ) + ( m_L * m_L ) * m_CD.m_dk * m_CD.m_dk / 3 ); }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidCurve::integral_jerk2() const
  {
    // P''' = th'' n - th'^2 t   =>   |P'''|^2 = k^4 + dk^2,   k(s) = k0 + dk s
    // int_0^L k^4 ds = L ( k0^4 + 2 k0^3 dk L + 2 k0^2 dk^2 L^2 + k0 dk^3 L^3 + dk^4 L^4 / 5 )
    real_type const k0  = m_CD.m_kappa0;
    real_type const dk  = m_CD.m_dk;
    real_type const k02 = k0 * k0;
    real_type const k03 = k0 * k02;
    real_type const k04 = k02 * k02;
    real_type const dk2 = dk * dk;
    return m_L * ( ( k04 + dk2 ) +
                   m_L * ( 2 * k03 * dk + m_L * ( 2 * k02 * dk2 + m_L * ( k0 * dk2 * dk + m_L * ( dk2 * dk2 / 5 ) ) ) ) );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidCurve::integral_snap2() const
  {
    // P'''' = (th''' - th'^3) n - 3 th' th'' t, th''' = 0   =>   |P''''|^2 = k^6 + 9 k^2 dk^2
    // int_0^L k^6 ds = L ( k0^6 + 3 k0^5 dk L + 5 k0^4 dk^2 L^2 + 5 k0^3 dk^3 L^3
    //                      + 3 k0^2 dk^4 L^4 + k0 dk^5 L^5 + dk^6 L^6 / 7 )
    // int_0^L k^2 ds = L ( k0^2 + k0 dk L + dk^2 L^2 / 3 )
    real_type const k0  = m_CD.m_kappa0;
    real_type const dk  = m_CD.m_dk;
    real_type const k02 = k0 * k0;
    real_type const k03 = k0 * k02;
    real_type const k04 = k02 * k02;
    real_type const k05 = k04 * k0;
    real_type const k06 = k04 * k02;
    real_type const dk2 = dk * dk;
    real_type const dk3 = dk * dk2;
    real_type const dk4 = dk2 * dk2;
    real_type const dk5 = dk4 * dk;
    real_type const dk6 = dk4 * dk2;
    real_type const I6  = k06 + m_L * ( 3 * k05 * dk +
                                       m_L * ( 5 * k04 * dk2 +
                                               m_L * ( 5 * k03 * dk3 +
                                                       m_L * ( 3 * k02 * dk4 + m_L * ( k0 * dk5 + m_L * dk6 / 7 ) ) ) ) );
    real_type const I2  = k02 + m_L * ( k0 * dk + m_L * dk2 / 3 );
    return m_L * ( I6 + 9 * dk2 * I2 );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  string ClothoidCurve::info() const
  { return fmt::format( "Clothoid\n{}\n", *this ); }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  //!
  //!  Print on strem the `ClothoidCurve` object
  //!
  //!  \param stream the output stream
  //!  \param c      an instance of `ClothoidCurve` object
  //!  \return the output stream
  //!
  ostream_type & operator<<( ostream_type & stream, ClothoidCurve const & c )
  {
    fmt::print(
      stream,
      "x₀ = {:<12} x₁ = {:<12}\n"
      "y₀ = {:<12} y₁ = {:<12}\n"
      "θ₀ = {:<12} θ₁ = {:<12}\n"
      "κ₀ = {:<12} κ₁ = {:<12}\n"
      "∆κ = {:<12} L  = {:<12}\n",
      fmt::format( "{:.6}", c.x_begin() ),
      fmt::format( "{:.6}", c.x_end() ),
      fmt::format( "{:.6}", c.y_begin() ),
      fmt::format( "{:.6}", c.y_end() ),
      fmt::format( "{:.6}", c.theta_begin() ),
      fmt::format( "{:.6}", c.theta_end() ),
      fmt::format( "{:.6}", c.kappa_begin() ),
      fmt::format( "{:.6}", c.kappa_end() ),
      fmt::format( "{:.6}", c.m_CD.m_dk ),
      fmt::format( "{:.6}", c.m_L ) );
    return stream;
  }

}  // namespace G2lib

// EOF: Clothoid.cc
