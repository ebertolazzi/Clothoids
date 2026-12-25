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

// Workaround for Visual Studio
#ifdef min
#undef min
#endif

#ifdef max
#undef max
#endif

#include <algorithm>

namespace G2lib
{

  using std::abs;
  using std::ceil;
  using std::cout;
  using std::max;
  using std::min;
  using std::vector;

  using LS_dist_type = vector<LineSegment>::difference_type;

  //
  // Put the abscissa s in [0,L] using fmod (a subtraction loop never ends for
  // huge s). A value already in [0,L] is left untouched, so that s == L is kept.
  //
  static void reduce_abscissa( real_type & s, real_type const L )
  {
    Utils::Check( Utils::is_finite( s ), "PolyLine: non finite abscissa s = {}\n", s );
    if ( s >= 0 && s <= L ) return;
    s = L > 0 ? fmod( s, L ) : real_type( 0 );
    if ( s < 0 ) s += L;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::setup( GenericContainer const & gc )
  {
    string const where = fmt::format( "PolyLine[{}]::setup( gc ):", this->name() );
    auto const & x     = gc.get_map_vec_real( "x", where );
    auto const & y     = gc.get_map_vec_real( "y", where );
    auto const   n     = static_cast<integer>( x.size() );
    Utils::Check(
      n == static_cast<integer>( y.size() ),
      "PolyLine[{}]::setup( gc ) (size(x)={}) != (size(y)={})\n",
      this->name(),
      x.size(),
      y.size() );
    this->build( n, x.data(), y.data() );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::build( CircleArc const & )
  { Utils::Error( "cannot convert from CircleArc to PolyLine\n" ); }
  void PolyLine::build( ClothoidCurve const & )
  { Utils::Error( "cannot convert from Clothoid to PolyLine\n" ); }
  void PolyLine::build( Biarc const & )
  { Utils::Error( "cannot convert from Biarc to PolyLine\n" ); }
  void PolyLine::build( BiarcList const & )
  { Utils::Error( "cannot convert from BiarcList to PolyLine\n" ); }
  void PolyLine::build( ClothoidList const & )
  { Utils::Error( "cannot convert from ClothoidList to PolyLine\n" ); }
  void PolyLine::build( Dubins const & )
  { Utils::Error( "cannot convert from Dubins to PolyLine\n" ); }
  void PolyLine::build( Dubins3p const & )
  { Utils::Error( "cannot convert from Dubins3p to PolyLine\n" ); }

  /*\
   |  ____       _       _     _
   | |  _ \ ___ | |_   _| |   (_)_ __   ___
   | | |_) / _ \| | | | | |   | | '_ \ / _ \
   | |  __/ (_) | | |_| | |___| | | | |  __/
   | |_|   \___/|_|\__, |_____|_|_| |_|\___|
   |               |___/
  \*/

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  PolyLine::PolyLine( BaseCurve const * pC ) : BaseCurve( pC->name() )
  {
    G2LIB_DEBUG_MESSAGE( "PolyLine convert: {}\n", pC->type_name() );

    this->reset_last_interval();
    switch ( pC->type() )
    {
      case CurveType::LINE:
        G2LIB_DEBUG_MESSAGE( "to -> LineSegment\n" );
        this->build( *dynamic_cast<LineSegment const *>( pC ) );
        break;
      case CurveType::POLYLINE:
        G2LIB_DEBUG_MESSAGE( "to -> PolyLine\n" );
        this->copy( *dynamic_cast<PolyLine const *>( pC ) );
        break;
      default: Utils::Error( "PolyLine constructor cannot convert from: {}\n", pC->type_name() );
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  PolyLine::PolyLine( LineSegment const & LS ) : BaseCurve( LS.name() )
  {
    this->reset_last_interval();
    this->init( LS.x_begin(), LS.y_begin() );
    this->push_back( LS );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  PolyLine::PolyLine( CircleArc const & C, real_type const tol ) : BaseCurve( C.name() )
  {
    this->reset_last_interval();
    this->init( C.x_begin(), C.y_begin() );
    this->push_back( C, tol );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  PolyLine::PolyLine( Biarc const & B, real_type const tol ) : BaseCurve( B.name() )
  {
    this->reset_last_interval();
    this->init( B.x_begin(), B.y_begin() );
    this->push_back( B, tol );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  PolyLine::PolyLine( ClothoidCurve const & C, real_type const tol ) : BaseCurve( C.name() )
  {
    this->reset_last_interval();
    this->init( C.x_begin(), C.y_begin() );
    this->push_back( C, tol );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  PolyLine::PolyLine( ClothoidList const & PL, real_type const tol ) : BaseCurve( PL.name() )
  {
    this->reset_last_interval();
    this->init( PL.x_begin(), PL.y_begin() );
    this->push_back( PL, tol );
  }

  real_type PolyLine::length_ISO( real_type ) const
  {
    Utils::Error( "PolyLine::length( offs ) not available!\n" );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  integer PolyLine::find_at_s( real_type & s ) const
  {
#ifdef CLOTHOIDS_USE_THREADS
    std::unique_lock lock( m_last_interval_mutex );
    auto             id = std::this_thread::get_id();
    auto             it = m_last_interval.find( id );
    if ( it == m_last_interval.end() )
    {
      it          = m_last_interval.insert( { id, std::make_shared<integer>() } ).first;
      *it->second = 0;
    }
    integer & last_interval{ *it->second };
    lock.unlock();
#else
    integer & last_interval = m_last_interval;
#endif
    Utils::search_interval<integer, real_type>(
      static_cast<integer>( m_s0.size() ),
      m_s0.data(),
      s,
      last_interval,
      false,
      true );
    return last_interval;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::init()
  {
    m_s0.clear();
    m_polyline_list.clear();
    m_aabb_done = false;
    this->reset_last_interval();
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::copy( PolyLine const & PL )
  {
    if ( &PL == this ) return;  // self copy: init() would destroy the data
    this->init();
    m_xe = PL.m_xe;
    m_ye = PL.m_ye;
    m_polyline_list.reserve( PL.m_polyline_list.size() );
    std::copy( PL.m_polyline_list.begin(), PL.m_polyline_list.end(), back_inserter( m_polyline_list ) );
    m_s0.reserve( PL.m_s0.size() );
    std::copy( PL.m_s0.begin(), PL.m_s0.end(), back_inserter( m_s0 ) );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  LineSegment const & PolyLine::getSegment( integer const n ) const
  {
    Utils::Check( !m_polyline_list.empty(), "PolyLine::getSegment(...) empty PolyLine\n" );
    Utils::Check(
      n >= 0 && n < static_cast<integer>( m_polyline_list.size() ),
      "PolyLine::getSegment( {} ) out of range [0,{}]\n",
      n,
      m_polyline_list.size() - 1 );
    return m_polyline_list[n];
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::polygon( real_type x[], real_type y[] ) const
  {
    integer const n = static_cast<integer>( m_polyline_list.size() );
    for ( integer k = 0; k < n; ++k )
    {
      x[k] = m_polyline_list[k].x_begin();
      y[k] = m_polyline_list[k].y_begin();
    }
    x[n] = m_polyline_list[n - 1].x_end();
    y[n] = m_polyline_list[n - 1].y_end();
  }

  /*\
   |   _     _
   |  | |__ | |__   _____  __
   |  | '_ \| '_ \ / _ \ \/ /
   |  | |_) | |_) | (_) >  <
   |  |_.__/|_.__/ \___/_/\_\
  \*/

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::bbox( real_type & xmin, real_type & ymin, real_type & xmax, real_type & ymax ) const
  {
    Utils::Check( !m_polyline_list.empty(), "PolyLine::bbox, empty list\n" );

    if ( m_aabb_done )
    {
      real_type bb_min[2]{}, bb_max[2]{};
      m_aabb_tree.get_root_bbox( bb_min, bb_max );
      xmin = bb_min[0];
      ymin = bb_min[1];
      xmax = bb_max[0];
      ymax = bb_max[1];
    }
    else
    {
      auto ic = m_polyline_list.begin();
      xmin = xmax = ic->x_begin();
      ymin = ymax = ic->y_begin();
      for ( ++ic; ic != m_polyline_list.end(); ++ic )
      {
        real_type const x = ic->x_begin();
        real_type const y = ic->y_begin();
        if ( x < xmin )
          xmin = x;
        else if ( x > xmax )
          xmax = x;
        if ( y < ymin )
          ymin = y;
        else if ( y > ymax )
          ymax = y;
      }
      --ic;
      real_type const x = ic->x_end();
      real_type const y = ic->y_end();
      if ( x < xmin )
        xmin = x;
      else if ( x > xmax )
        xmax = x;
      if ( y < ymin )
        ymin = y;
      else if ( y > ymax )
        ymax = y;
    }
  }

  void PolyLine::bbox_ISO(
    real_type /* offs */,
    real_type & /* xmin */,
    real_type & /* ymin */,
    real_type & /* xmax */,
    real_type & /* ymax */
  ) const
  { Utils::Error( "PolyLine::bbox( offs ... ) not available!\n" ); }

  /*\
   |  _    _   _____    _                _
   | | |__| |_|_   _| _(_)__ _ _ _  __ _| |___
   | | '_ \ '_ \| || '_| / _` | ' \/ _` | / -_)
   | |_.__/_.__/|_||_| |_\__,_|_||_\__, |_\___|
   |                               |___/
  \*/

  void PolyLine::bb_triangles(
    vector<Triangle2D> & tvec,
    real_type const      max_angle,
    real_type const      max_size,
    integer const        icurve ) const
  {
    auto ic = m_polyline_list.begin();
    for ( integer ipos = icurve; ic != m_polyline_list.end(); ++ic, ++ipos )
      ic->bb_triangles( tvec, max_angle, max_size, ipos );
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  void PolyLine::bb_triangles_ISO(
    real_type const      offs,
    vector<Triangle2D> & tvec,
    real_type const      max_angle,
    real_type const      max_size,
    integer const        icurve ) const
  {
    auto ic = m_polyline_list.begin();
    for ( integer ipos = icurve; ic != m_polyline_list.end(); ++ic, ++ipos )
      ic->bb_triangles_ISO( offs, tvec, max_angle, max_size, ipos );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type PolyLine::theta( real_type s ) const
  {
    integer const idx = this->find_at_s( s );
    return m_polyline_list[idx].m_theta0;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type PolyLine::theta_D( real_type ) const
  { return 0; }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type PolyLine::theta_DD( real_type ) const
  { return 0; }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type PolyLine::theta_DDD( real_type ) const
  { return 0; }

  /*\
   |  _                        __
   | | |_ _ __ __ _ _ __  ___ / _| ___  _ __ _ __ ___
   | | __| '__/ _` | '_ \/ __| |_ / _ \| '__| '_ ` _ \
   | | |_| | | (_| | | | \__ \  _| (_) | |  | | | | | |
   |  \__|_|  \__,_|_| |_|___/_|  \___/|_|  |_| |_| |_|
  \*/

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::scale( real_type sfactor )
  {
    m_aabb_done = false;
    if ( m_polyline_list.empty() ) return;
    auto      ic    = m_polyline_list.begin();
    real_type newx0 = ic->x_begin();
    real_type newy0 = ic->y_begin();
    m_s0[0]         = 0;
    for ( size_t k = 0; ic != m_polyline_list.end(); ++ic, ++k )
    {
      ic->scale( sfactor );
      ic->change_origin( newx0, newy0 );
      newx0       = ic->x_end();
      newy0       = ic->y_end();
      m_s0[k + 1] = m_s0[k] + ic->length();
    }
    this->sync_end();
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::reverse()
  {
    m_aabb_done = false;
    if ( m_polyline_list.empty() ) return;
    std::reverse( m_polyline_list.begin(), m_polyline_list.end() );
    auto ic = m_polyline_list.begin();
    ic->reverse();
    real_type newx0 = ic->x_end();
    real_type newy0 = ic->y_end();
    m_s0[0]         = 0;
    m_s0[1]         = ic->length();
    size_t k        = 1;
    for ( ++ic; ic != m_polyline_list.end(); ++ic, ++k )
    {
      ic->reverse();
      ic->change_origin( newx0, newy0 );
      newx0       = ic->x_end();
      newy0       = ic->y_end();
      m_s0[k + 1] = m_s0[k] + ic->length();
    }
    this->sync_end();
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::change_origin( real_type newx0, real_type newy0 )
  {
    m_aabb_done = false;
    if ( m_polyline_list.empty() )
    {
      m_xe = newx0;
      m_ye = newy0;
      return;
    }
    for ( auto & L : m_polyline_list )
    {
      L.change_origin( newx0, newy0 );
      newx0 = L.x_end();
      newy0 = L.y_end();
    }
    this->sync_end();
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::trim( real_type s_begin, real_type s_end )
  {
    Utils::Check( !m_polyline_list.empty(), "PolyLine::trim, empty list\n" );
    Utils::Check(
      s_begin >= m_s0.front() && s_end <= m_s0.back() && s_end > s_begin,
      "void::trim( s_begin={}, s_end={} ) bad range, must be in [{},{}]\n",
      s_begin,
      s_end,
      m_s0.front(),
      m_s0.back() );

    auto const i_begin = find_at_s( s_begin );
    auto       i_end   = find_at_s( s_end );
    // s_end exactly on an interior node k: find_at_s returns the segment k that starts there,
    // the last segment to keep is k-1 (taken whole, no zero-length segment at the end)
    if ( i_end > i_begin && s_end <= m_s0[i_end] ) --i_end;
    // LineSegment::trim( a, b ) wants abscissa LOCAL to the segment
    if ( i_begin == i_end )
    {
      m_polyline_list[i_begin].trim( s_begin - m_s0[i_begin], s_end - m_s0[i_begin] );
    }
    else
    {
      m_polyline_list[i_begin].trim( s_begin - m_s0[i_begin], m_polyline_list[i_begin].length() );
      if ( s_end < m_s0[i_end + 1] ) m_polyline_list[i_end].trim( 0, s_end - m_s0[i_end] );
    }
    m_polyline_list.erase( m_polyline_list.begin() + static_cast<LS_dist_type>( i_end + 1 ), m_polyline_list.end() );
    m_polyline_list.erase( m_polyline_list.begin(), m_polyline_list.begin() + static_cast<LS_dist_type>( i_begin ) );
    // recompute all the nodes (the number of segments changed)
    m_s0.assign( m_polyline_list.size() + 1, real_type( 0 ) );
    for ( size_t k{ 0 }; k < m_polyline_list.size(); ++k ) m_s0[k + 1] = m_s0[k] + m_polyline_list[k].length();
    this->sync_end();
    m_aabb_done = false;
    this->reset_last_interval();
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::trim( real_type s_begin, real_type s_end, PolyLine & newPL ) const
  {
    if ( &newPL == this )
    {
      // newPL.init() would destroy the source before it is read: work on a temporary
      PolyLine tmp{ "PolyLine::trim temporary tmp" };
      this->trim( s_begin, s_end, tmp );
      newPL.copy( tmp );
      return;
    }

    newPL.init();

    if ( m_polyline_list.empty() ) return;

    // put in range
    real_type const L = this->length();
    reduce_abscissa( s_begin, L );
    reduce_abscissa( s_end, L );

    integer const n_seg{ static_cast<integer>( m_polyline_list.size() ) };
    integer       i_begin{ find_at_s( s_begin ) };
    integer       i_end{ find_at_s( s_end ) };

    // append the part [a,b] (abscissa local to the segment) of the segment idx,
    // an empty or zero-length part (s on a node) is not appended
    auto push_piece = [&]( integer const idx, real_type a, real_type b )
    {
      LineSegment S{ m_polyline_list[idx] };
      real_type const len{ S.length() };
      if ( a < 0 ) a = 0;
      if ( b > len ) b = len;
      if ( !( b > a ) ) return;
      if ( a > 0 || b < len ) S.trim( a, b );
      // push_back( LineSegment ) moves the segment to the end point
      if ( newPL.m_polyline_list.empty() ) newPL.init( S.x_begin(), S.y_begin() );
      newPL.push_back( S );
    };
    real_type const inf{ Utils::Inf<real_type>() };

    if ( s_begin < s_end )
    {
      // get initial and final segment
      if ( i_begin == i_end )
      {  // stesso segmento
        push_piece( i_begin, s_begin - m_s0[i_begin], s_end - m_s0[i_begin] );
      }
      else
      {
        push_piece( i_begin, s_begin - m_s0[i_begin], inf );
        for ( ++i_begin; i_begin < i_end; ++i_begin ) push_piece( i_begin, 0, inf );
        push_piece( i_end, 0, s_end - m_s0[i_end] );
      }
    }
    else
    {
      push_piece( i_begin, s_begin - m_s0[i_begin], inf );
      for ( ++i_begin; i_begin < n_seg; ++i_begin ) push_piece( i_begin, 0, inf );
      for ( i_begin = 0; i_begin < i_end; ++i_begin ) push_piece( i_begin, 0, inf );
      push_piece( i_end, 0, s_end - m_s0[i_end] );
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::build_AABBtree() const
  {
#ifdef CLOTHOIDS_USE_THREADS
    std::lock_guard lock( m_aabb_mutex );
#endif

    if ( m_aabb_done ) return;

    integer       ipos{ 0 };
    integer const nobj{ static_cast<integer>( m_polyline_list.size() ) };
    m_aabb_tree.set_max_num_objects_per_node( G2LIB_AABB_CUT );
    m_aabb_tree.allocate( nobj, 2 );  // nbox, space dimension
    real_type bbox_min[2], bbox_max[2];
    for ( auto const & line : m_polyline_list )
    {
      line.bbox( bbox_min[0], bbox_min[1], bbox_max[0], bbox_max[1] );
      m_aabb_tree.replace_bbox( bbox_min, bbox_max, ipos );
      ++ipos;
    }
    m_aabb_tree.build();
    m_aabb_done = true;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::init( real_type const x0, real_type const y0 )
  {
    m_xe = x0;
    m_ye = y0;
    m_polyline_list.clear();
    m_s0.clear();
    m_s0.emplace_back( 0 );
    m_aabb_done = false;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::push_back( real_type const x, real_type const y )
  {
    LineSegment s( "PolyLine::push_back temporary s" );
    s.build_2P( m_xe, m_ye, x, y );
    m_polyline_list.emplace_back( s );
    if ( m_s0.empty() ) m_s0.emplace_back( 0 );
    real_type slast = m_s0.back() + s.length();
    m_s0.emplace_back( slast );
    m_xe        = x;
    m_ye        = y;
    m_aabb_done = false;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::push_back( LineSegment const & C )
  {
    m_polyline_list.emplace_back( C );
    LineSegment & S = m_polyline_list.back();
    S.change_origin( m_xe, m_ye );
    if ( m_s0.empty() ) m_s0.emplace_back( 0 );
    real_type slast = m_s0.back() + S.length();
    m_s0.emplace_back( slast );
    m_xe        = S.x_end();
    m_ye        = S.y_end();
    m_aabb_done = false;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::push_back( CircleArc const & C, real_type const tol )
  {
    real_type const L  = C.length();
    integer const   ns = static_cast<integer>( ceil( L / C.len_tolerance( tol ) ) );
    real_type const tx = m_xe - C.x_begin();
    real_type const ty = m_ye - C.y_begin();
    for ( integer i = 1; i < ns; ++i )
    {
      real_type const s{ ( i * L ) / ns };
      this->push_back( tx + C.X( s ), ty + C.Y( s ) );
    }
    this->push_back( tx + C.x_end(), ty + C.y_end() );
    m_xe        = tx + C.x_end();
    m_ye        = ty + C.y_end();
    m_aabb_done = false;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::push_back( Biarc const & B, real_type const tol )
  {
    CircleArc const & C0  = B.C0();
    CircleArc const & C1  = B.C1();
    real_type const   L0  = C0.length();
    real_type const   L1  = C1.length();
    integer const     ns0 = static_cast<integer>( ceil( L0 / C0.len_tolerance( tol ) ) );
    integer const     ns1 = static_cast<integer>( ceil( L1 / C1.len_tolerance( tol ) ) );

    real_type const tx = m_xe - C0.x_begin();
    real_type const ty = m_ye - C0.y_begin();

    for ( integer i = 1; i < ns0; ++i )
    {
      real_type const s = ( i * L0 ) / ns0;
      this->push_back( tx + C0.X( s ), ty + C0.Y( s ) );
    }
    this->push_back( tx + C1.x_begin(), ty + C1.y_begin() );
    for ( integer i = 1; i < ns1; ++i )
    {
      real_type const s = ( i * L1 ) / ns1;
      this->push_back( tx + C1.X( s ), ty + C1.Y( s ) );
    }
    this->push_back( tx + C1.x_end(), ty + C1.y_end() );
    m_xe        = tx + C1.x_end();
    m_ye        = ty + C1.y_end();
    m_aabb_done = false;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::push_back( ClothoidCurve const & C, real_type const tol )
  {
    real_type const L    = C.length();
    real_type const absk = max( abs( C.kappa_begin() ), abs( C.kappa_end() ) );
    real_type const tmp  = absk * tol - 1;
    integer         ns   = 1;
    if ( tmp > -1 ) ns = static_cast<integer>( ceil( L * absk / ( 2 * ( Utils::m_pi - acos( tmp ) ) ) ) );

    real_type const tx = m_xe - C.x_begin();
    real_type const ty = m_ye - C.y_begin();
    for ( integer i = 1; i < ns; ++i )
    {
      real_type const s = ( i * L ) / ns;
      this->push_back( tx + C.X( s ), ty + C.Y( s ) );
    }

    this->push_back( tx + C.x_end(), ty + C.y_end() );
    m_xe        = tx + C.x_end();
    m_ye        = ty + C.y_end();
    m_aabb_done = false;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::push_back( ClothoidList const & L, real_type const tol )
  {
    integer const ns = L.num_segments();
    for ( integer idx = 0; idx < ns; ++idx )
    {
      ClothoidCurve const & C = L.get( idx );
      this->push_back( C, tol );
    }
    // aabb_done = false;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::build( integer const npts, real_type const x[], real_type const y[] )
  {
    init( x[0], y[0] );
    for ( integer k = 1; k < npts; ++k ) this->push_back( x[k], y[k] );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::build( LineSegment const & C )
  {
    init( C.x_begin(), C.y_begin() );
    this->push_back( C.x_end(), C.y_end() );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::build( CircleArc const & C, real_type const tol )
  {
    init( C.x_begin(), C.y_begin() );
    this->push_back( C, tol );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::build( Biarc const & B, real_type const tol )
  {
    init( B.x_begin(), B.y_begin() );
    this->push_back( B, tol );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::build( ClothoidCurve const & C, real_type const tol )
  {
    init( C.x_begin(), C.y_begin() );
    this->push_back( C, tol );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void PolyLine::build( ClothoidList const & L, real_type const tol )
  {
    init( L.x_begin(), L.y_begin() );
    this->push_back( L, tol );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  bool PolyLine::collision( BaseCurve const * pC ) const
  {
    if ( pC->type() == CurveType::POLYLINE )
    {
      PolyLine const & C = *dynamic_cast<PolyLine const *>( pC );
      return this->collision( C );
    }
    if ( CurveType const CT = curve_promote( this->type(), pC->type() ); CT == CurveType::POLYLINE )
    {
      PolyLine const C( pC );
      return this->collision( C );
    }
    return G2lib::collision( this, pC );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  bool PolyLine::collision_ISO( real_type const offs, BaseCurve const * pC, real_type const offs_C ) const
  {
    if ( pC->type() == CurveType::POLYLINE )
    {
      PolyLine const & C = *dynamic_cast<PolyLine const *>( pC );
      return this->collision_ISO( offs, C, offs_C );
    }
    if ( CurveType const CT = curve_promote( this->type(), pC->type() ); CT == CurveType::POLYLINE )
    {
      PolyLine const C( pC );
      return this->collision_ISO( offs, C, offs_C );
    }
    return G2lib::collision_ISO( this, offs, pC, offs_C );
  }

  void PolyLine::intersect( BaseCurve const * pC, IntersectList & ilist ) const
  {
    if ( pC->type() == CurveType::POLYLINE )
    {
      PolyLine const & C = *dynamic_cast<PolyLine const *>( pC );
      this->intersect( C, ilist );
    }
    else
    {
      if ( CurveType const CT = curve_promote( this->type(), pC->type() ); CT == CurveType::POLYLINE )
      {
        PolyLine const C( pC );
        this->intersect( C, ilist );
      }
      else
      {
        G2lib::intersect( this, pC, ilist );
      }
    }
  }

  void PolyLine::intersect_ISO(
    real_type const   offs,
    BaseCurve const * pC,
    real_type const   offs_C,
    IntersectList &   ilist ) const
  {
    if ( pC->type() == CurveType::POLYLINE )
    {
      PolyLine const & C = *dynamic_cast<PolyLine const *>( pC );
      this->intersect_ISO( offs, C, offs_C, ilist );
    }
    else
    {
      if ( CurveType const CT{ curve_promote( this->type(), pC->type() ) }; CT == CurveType::POLYLINE )
      {
        PolyLine const C( pC );
        this->intersect_ISO( offs, C, offs_C, ilist );
      }
      else
      {
        G2lib::intersect_ISO( this, offs, pC, offs_C, ilist );
      }
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  integer PolyLine::closest_point_ISO(
    real_type const x,
    real_type const y,
    real_type &     X,
    real_type &     Y,
    real_type &     S,
    real_type &     T,
    real_type &     DST ) const
  {
    Utils::Check( !m_polyline_list.empty(), "PolyLine::closest_point_ISO, empty list\n" );
    integer   ipos = 0;
    real_type X1, Y1, S1, T1, DST1;

    this->build_AABBtree();
    DST = Utils::Inf<real_type>();

    if ( m_aabb_tree.num_tree_nodes() > G2LIB_AABB_MIN_NODES && intersect_with_AABBtree )
    {
      AABB_SET        candidateList;
      real_type const xy[2]{ x, y };
      m_aabb_tree.min_distance_candidates( xy, candidateList );
      Utils::Check(
        !candidateList.empty(),
        "PolyLine::closest_point_ISO, empty candidate list, #{}\n{}\n",
        candidateList.size(),
        m_aabb_tree.info() );
      for ( auto const i : candidateList )
      {
        LineSegment const & LS{ m_polyline_list[i] };
        LS.closest_point_ISO( x, y, X1, Y1, S1, T1, DST1 );
        if ( DST1 < DST )
        {
          DST  = DST1;
          X    = X1;
          Y    = Y1;
          S    = m_s0[i] + S1;
          T    = T1;
          ipos = i;
        }
      }
    }
    else
    {
      integer i = 0;
      for ( LineSegment const & LS : m_polyline_list )
      {
        LS.closest_point_ISO( x, y, X1, Y1, S1, T1, DST1 );
        if ( DST1 < DST )
        {
          DST  = DST1;
          X    = X1;
          Y    = Y1;
          S    = m_s0[i] + S1;
          T    = T1;
          ipos = i;
        }
        ++i;
      }
    }
    m_polyline_list[ipos].eval_ISO( S - m_s0[ipos], T, X1, Y1 );
    real_type const err{ hypot( x - X1, y - Y1 ) };
    real_type const tol{ ( DST > 1 ? DST * machepsi1000 : machepsi1000 ) };
    if ( err > tol ) return -( ipos + 1 );
    return ipos;
  }

  integer PolyLine::closest_point_ISO(
    real_type /* x    */,
    real_type /* y    */,
    real_type /* offs */,
    real_type & /* X    */,
    real_type & /* Y    */,
    real_type & /* S    */,
    real_type & /* T    */,
    real_type & /* DST  */
  ) const
  {
    Utils::Error( "PolyLine::closest_point_ISO( ... offs ... ) not available!\n" );
  }

  /*\
   |             _ _ _     _
   |    ___ ___ | | (_)___(_) ___  _ __
   |   / __/ _ \| | | / __| |/ _ \| '_ \
   |  | (_| (_) | | | \__ \ | (_) | | | |
   |   \___\___/|_|_|_|___/_|\___/|_| |_|
  \*/

  bool PolyLine::collision( PolyLine const & PL ) const
  {
    this->build_AABBtree();
    PL.build_AABBtree();

    AABB_MAP intersectList;
    m_aabb_tree.intersect_and_refine( PL.m_aabb_tree, intersectList );
    for ( const auto & [fst, snd] : intersectList )
    {
      integer i{ fst };
      Utils::Check(
        i >= 0 && i < static_cast<integer>( m_polyline_list.size() ),
        "PolyLine::collision( PL ) i={} out of range [0,{})\n",
        i,
        m_polyline_list.size() );
      LineSegment const & LS1{ m_polyline_list[i] };
      for ( auto const & j : snd )
      {
        Utils::Check(
          j >= 0 && j < static_cast<integer>( PL.m_polyline_list.size() ),
          "PolyLine::collision( PL ) j={} out of range [0,{})\n",
          j,
          PL.m_polyline_list.size() );
        LineSegment const & LS2{ PL.m_polyline_list[j] };
        bool const          collide{ LS1.collision( LS2 ) };
        if ( collide ) return true;
      }
    }
    return false;
  }

  bool PolyLine::collision_ISO( real_type const offs, PolyLine const & CL, real_type const offs_CL ) const
  {
    Utils::Check(
      Utils::is_zero( offs ) && Utils::is_zero( offs_CL ),
      "PolyLine::collision( offs ... ) not available!\n" );
    return this->collision( CL );
  }

  /*\
   |   _       _                          _
   |  (_)_ __ | |_ ___ _ __ ___  ___  ___| |_
   |  | | '_ \| __/ _ \ '__/ __|/ _ \/ __| __|
   |  | | | | | ||  __/ |  \__ \  __/ (__| |_
   |  |_|_| |_|\__\___|_|  |___/\___|\___|\__|
  \*/

  void PolyLine::intersect( PolyLine const & PL, vector<real_type> & ss0, vector<real_type> & ss1 ) const
  {
    Utils::Check( !m_polyline_list.empty(), "PolyLine::intersect, empty list\n" );
    Utils::Check( !PL.m_polyline_list.empty(), "PolyLine::intersect, empty secondary list\n" );
    ss0.clear();
    ss1.clear();
    if ( intersect_with_AABBtree )
    {
      build_AABBtree();
      PL.build_AABBtree();
      AABB_MAP intersectList;
      m_aabb_tree.intersect_and_refine( PL.m_aabb_tree, intersectList );
      for ( const auto & [fst, snd] : intersectList )
      {
        integer ipos0{ fst };
        Utils::Check(
          ipos0 < static_cast<integer>( m_polyline_list.size() ),
          "PolyLine::intersect, bad ipos0 = {}\n",
          ipos0 );
        LineSegment const & LS0 = m_polyline_list[ipos0];
        for ( auto const & ipos1 : snd )
        {
          Utils::Check(
            ipos1 < static_cast<integer>( PL.m_polyline_list.size() ),
            "PolyLine::intersect, bad ipos1 = {}\n",
            ipos1 );
          LineSegment const & LS1{ PL.m_polyline_list[ipos1] };
          real_type           sss0, sss1;
          bool const          ok{ LS0.intersect( LS1, sss0, sss1 ) };
          if ( ok )
          {
            ss0.emplace_back( sss0 + m_s0[ipos0] );
            ss1.emplace_back( sss1 + PL.m_s0[ipos1] );
          }
        }
      }
    }
    else
    {
      integer ipos0{ 0 };
      for ( auto const & LS0 : m_polyline_list )
      {
        integer ipos1{ 0 };
        for ( auto const & LS1 : PL.m_polyline_list )
        {
          real_type sss0, sss1;
          bool      ok{ LS0.intersect( LS1, sss0, sss1 ) };
          if ( ok )
          {
            ss0.emplace_back( sss0 + m_s0[ipos0] );
            ss1.emplace_back( sss1 + PL.m_s0[ipos1] );
          }
          ++ipos1;
        }
        ++ipos0;
      }
    }
  }

  void PolyLine::intersect( PolyLine const & pl, IntersectList & ilist ) const
  {
    vector<real_type> s1, s2;
    this->intersect( pl, s1, s2 );
    ilist.reserve( ilist.size() + s1.size() );
    for ( size_t i = 0; i < s1.size(); ++i ) ilist.emplace_back( s1[i], s2[i] );
  }

  void PolyLine::intersect_ISO(
    real_type const  offs,
    PolyLine const & pl,
    real_type const  offs_pl,
    IntersectList &  ilist ) const
  {
    Utils::Check(
      Utils::is_zero( offs ) && Utils::is_zero( offs_pl ),
      "PolyLine::intersect( offs ... ) not available!\n" );
    this->intersect( pl, ilist );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  string PolyLine::info() const
  { return fmt::format( "PolyLine\n{}\n", *this ); }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  //!
  //!  Print on strem the `PolyLine` object
  //!
  //!  \param stream the output stream
  //!  \param P      an instance of `PolyLine` object
  //!  \return the output stream
  //!
  ostream_type & operator<<( ostream_type & stream, PolyLine const & P )
  {
    fmt::print(
      stream,
      "nseg    = {}\n"
      "x_begin = {}\n"
      "y_begin = {}\n"
      "x_end   = {}\n"
      "y_end   = {}\n"
      "length  = {}\n",
      P.num_segments(),
      P.x_begin(),
      P.y_begin(),
      P.x_end(),
      P.y_end(),
      P.length() );
    return stream;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

}  // namespace G2lib

// EOF: PolyLine.cc
