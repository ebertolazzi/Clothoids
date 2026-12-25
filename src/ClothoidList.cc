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
#include "Utils_AlgoBracket.hh"

#include <cfloat>
#include <limits>
#include <array>
#include <charconv>
#include <optional>
#include <string>
#include <string_view>

#ifdef __GNUC__
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wsign-conversion"
#endif
#ifdef __clang__
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wsign-conversion"
#endif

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
  using std::lower_bound;
  using std::swap;
  using std::vector;

  //
  // Put the abscissa s in [0,L] using fmod (a subtraction loop never ends for
  // huge s). A value already in [0,L] is left untouched, so that s == L is kept.
  //
  static void reduce_abscissa( real_type & s, real_type const L )
  {
    Utils::Check( Utils::is_finite( s ), "ClothoidList: non finite abscissa s = {}\n", s );
    if ( s >= 0 && s <= L ) return;
    s = L > 0 ? fmod( s, L ) : real_type( 0 );
    if ( s < 0 ) s += L;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::setup( GenericContainer const & gc )
  {
    string const where = fmt::format( "ClothoidList[{}]::setup( gc ):", this->name() );
    auto const & x     = gc.get_map_vec_real( "x", where );
    auto const & y     = gc.get_map_vec_real( "y", where );
    auto const   n     = static_cast<integer>( x.size() );
    Utils::Check(
      n == static_cast<integer>( y.size() ),
      "ClothoidList[{}]::setup( gc ) (size(x)={}) != (size(y)={})\n",
      this->name(),
      x.size(),
      y.size() );
    bool ok = true;
    if ( gc.exists( "theta" ) )
    {
      GenericContainer::vec_real_type const & theta = gc.get_map_vec_real( "theta", where );
      Utils::Check(
        n == static_cast<integer>( theta.size() ),
        "ClothoidList[{}]::setup( gc ) (size(x)={}) != (size(theta)={})\n",
        this->name(),
        x.size(),
        theta.size() );
      ok = this->build_G1( n, x.data(), y.data(), theta.data() );
    }
    else
    {
      ok = this->build_G1( n, x.data(), y.data() );
    }
    Utils::Check( ok, "ClothoidList[{}]::setup( gc ) failed\n", this->name() );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::build( LineSegment const & LS )
  {
    this->reset_last_interval();
    this->init();
    this->push_back( LS );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::build( CircleArc const & C )
  {
    this->reset_last_interval();
    this->init();
    this->push_back( C );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::build( Biarc const & C )
  {
    this->reset_last_interval();
    this->init();
    this->push_back( C.C0() );
    this->push_back( C.C1() );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::build( BiarcList const & c )
  {
    this->reset_last_interval();
    this->init();
    this->push_back( c );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::build( ClothoidCurve const & c )
  {
    this->reset_last_interval();
    this->init();
    this->push_back( c );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::build( PolyLine const & pl )
  {
    this->reset_last_interval();
    this->init();
    this->push_back( pl );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::build( ClothoidList const & pl )
  {
    if ( &pl == this ) return;  // init() would destroy the source
    this->reset_last_interval();
    this->init();
    this->push_back( pl );
    m_curve_is_closed = pl.m_curve_is_closed;  // consistent with copy()
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::build( G2solve2arc const & C )
  {
    this->reset_last_interval();
    this->init();
    this->push_back( C );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::build( G2solve3arc const & C )
  {
    this->reset_last_interval();
    this->init();
    this->push_back( C );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::build( G2solveCLC const & C )
  {
    this->reset_last_interval();
    this->init();
    this->push_back( C );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::build( Dubins const & C )
  {
    this->reset_last_interval();
    this->init();
    this->push_back( C );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::build( Dubins3p const & C )
  {
    this->reset_last_interval();
    this->init();
    this->push_back( C );
  }

  /*\
   |   ____ _       _   _           _     _ _     _     _
   |  / ___| | ___ | |_| |__   ___ (_) __| | |   (_)___| |_
   | | |   | |/ _ \| __| '_ \ / _ \| |/ _` | |   | / __| __|
   | | |___| | (_) | |_| | | | (_) | | (_| | |___| \__ \ |_
   |  \____|_|\___/ \__|_| |_|\___/|_|\__,_|_____|_|___/\__|
   |
  \*/

  ClothoidList::ClothoidList( LineSegment const & LS ) : BaseCurve( LS.name() )
  { this->build( LS ); }
  ClothoidList::ClothoidList( CircleArc const & C ) : BaseCurve( C.name() )
  { this->build( C ); }
  ClothoidList::ClothoidList( Biarc const & B ) : BaseCurve( B.name() )
  { this->build( B ); }
  ClothoidList::ClothoidList( BiarcList const & BL ) : BaseCurve( BL.name() )
  { this->build( BL ); }
  ClothoidList::ClothoidList( ClothoidCurve const & CL ) : BaseCurve( CL.name() )
  { this->build( CL ); }
  ClothoidList::ClothoidList( PolyLine const & PL ) : BaseCurve( PL.name() )
  { this->build( PL ); }

  ClothoidList::ClothoidList( G2solve2arc const & C, string_view const name ) : BaseCurve( name )
  { this->build( C ); }
  ClothoidList::ClothoidList( G2solve3arc const & C, string_view const name ) : BaseCurve( name )
  { this->build( C ); }
  ClothoidList::ClothoidList( G2solveCLC const & C, string_view const name ) : BaseCurve( name )
  { this->build( C ); }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  ClothoidList::ClothoidList( BaseCurve const * pC ) : BaseCurve( pC->name() )
  {
    G2LIB_DEBUG_MESSAGE( "ClothoidList convert: {}\n", pC->type_name() );

    this->reset_last_interval();
    this->init();
    switch ( pC->type() )
    {
      case CurveType::LINE:
        G2LIB_DEBUG_MESSAGE( "LineSegment -> ClothoidList\n" );
        this->push_back( *dynamic_cast<LineSegment const *>( pC ) );
        break;
      case CurveType::CIRCLE:
        G2LIB_DEBUG_MESSAGE( "CircleArc -> ClothoidList\n" );
        this->push_back( *dynamic_cast<CircleArc const *>( pC ) );
        break;
      case CurveType::BIARC:
        G2LIB_DEBUG_MESSAGE( "Biarc -> ClothoidList\n" );
        this->push_back( *dynamic_cast<Biarc const *>( pC ) );
        break;
      case CurveType::CLOTHOID:
        G2LIB_DEBUG_MESSAGE( "ClothoidCurve -> ClothoidList\n" );
        this->push_back( *dynamic_cast<ClothoidCurve const *>( pC ) );
        break;
      case CurveType::POLYLINE:
        G2LIB_DEBUG_MESSAGE( "PolyLine -> ClothoidList\n" );
        this->push_back( *dynamic_cast<PolyLine const *>( pC ) );
        break;
      case CurveType::BIARC_LIST:
        G2LIB_DEBUG_MESSAGE( "BiarcList -> ClothoidList\n" );
        this->push_back( *dynamic_cast<BiarcList const *>( pC ) );
        break;
      case CurveType::CLOTHOID_LIST: this->copy( *dynamic_cast<ClothoidList const *>( pC ) ); break;
      case CurveType::DUBINS: this->push_back( *dynamic_cast<Dubins const *>( pC ) ); break;
      case CurveType::DUBINS3P:
        this->push_back( *dynamic_cast<Dubins3p const *>( pC ) );
        break;
        // default:
        //   Utils::Error(
        //     "ClothoidList::ClothoidList, missing conversion for type {}",
        //     pC->type_name()
        //   );
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  integer ClothoidList::find_at_s( real_type & s ) const
  { return this->find_at_s_impl( s, m_curve_is_closed ); }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  integer ClothoidList::find_at_s_no_wrap( real_type s ) const
  { return this->find_at_s_impl( s, false ); }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  integer ClothoidList::find_at_s_impl( real_type & s, bool const closed ) const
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
    integer & last_interval = *it->second;
    lock.unlock();
#else
    integer & last_interval = m_last_interval;
#endif
    Utils::search_interval<integer, real_type>(
      static_cast<integer>( m_s0.size() ),
      m_s0.data(),
      s,
      last_interval,
      closed,
      true );
    return last_interval;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::wrap_in_range( real_type & s ) const
  {
    real_type const a = m_s0.front();
    real_type const b = m_s0.back();
    real_type const L = b - a;
    s -= a;
    s = fmod( s, L );
    if ( s < 0 ) s += L;
    // while ( s < 0 ) s += L;
    // while ( s > L ) s -= L;
    s += a;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::init()
  {
    m_curve_is_closed = false;  // a new build starts as an open curve
    m_s0.clear();
    m_clothoid_list.clear();
    m_aabb_done = false;
    m_aabb_triangles.clear();
    this->reset_last_interval();
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::copy( ClothoidList const & L )
  {
    if ( &L == this ) return;  // self copy: init() would destroy the data
    this->init();
    m_curve_is_closed = L.m_curve_is_closed;
    m_clothoid_list.reserve( L.m_clothoid_list.size() );
    std::copy( L.m_clothoid_list.begin(), L.m_clothoid_list.end(), back_inserter( m_clothoid_list ) );
    m_s0.reserve( L.m_s0.size() );
    std::copy( L.m_s0.begin(), L.m_s0.end(), back_inserter( m_s0 ) );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::reserve( integer const n )
  {
    m_s0.reserve( n + 1 );
    m_clothoid_list.reserve( static_cast<size_t>( n ) );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::push_back( LineSegment const & LS )
  {
    this->reset_aabb();
    if ( m_s0.empty() ) m_s0.emplace_back( 0 );
    m_s0.emplace_back( m_s0.back() + LS.length() );
    m_clothoid_list.emplace_back( LS );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::adjust_angles()
  {
    if ( !m_clothoid_list.empty() )
    {
      integer const N = num_segments();
      for ( integer k = 1; k < N; ++k )
      {
        real_type const theta_end = m_clothoid_list[k - 1].theta_end();
        m_clothoid_list[k].theta_adjust( theta_end );
      }
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::push_back( CircleArc const & c )
  {
    this->reset_aabb();
    if ( m_s0.empty() ) m_s0.emplace_back( 0 );
    m_s0.emplace_back( m_s0.back() + c.length() );
    m_clothoid_list.emplace_back( c );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::push_back( Biarc const & c )
  {
    this->reset_aabb();
    if ( m_s0.empty() ) m_s0.emplace_back( 0 );
    CircleArc const & C0 = c.C0();
    CircleArc const & C1 = c.C1();
    m_s0.emplace_back( m_s0.back() + C0.length() );
    m_s0.emplace_back( m_s0.back() + C1.length() );
    m_clothoid_list.emplace_back( C0 );
    m_clothoid_list.emplace_back( C1 );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::push_back( ClothoidCurve const & c )
  {
    this->reset_aabb();
    if ( m_s0.empty() ) m_s0.emplace_back( 0 );
    m_s0.emplace_back( m_s0.back() + c.length() );
    m_clothoid_list.emplace_back( c );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::push_back( BiarcList const & c )
  {
    this->reset_aabb();
    if ( c.m_biarc_list.empty() ) return;

    m_s0.reserve( m_s0.size() + 2 * c.m_biarc_list.size() + 1 );
    m_clothoid_list.reserve( m_clothoid_list.size() + 2 * c.m_biarc_list.size() );

    if ( m_s0.empty() ) m_s0.emplace_back( 0 );

    // each biarc contributes TWO clothoids, hence two abscissa nodes
    for ( auto const & b : c.m_biarc_list )
    {
      m_s0.emplace_back( m_s0.back() + b.C0().length() );
      m_clothoid_list.emplace_back( b.C0() );
      m_s0.emplace_back( m_s0.back() + b.C1().length() );
      m_clothoid_list.emplace_back( b.C1() );
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::push_back( PolyLine const & c )
  {
    this->reset_aabb();
    if ( c.m_polyline_list.empty() ) return;
    m_s0.reserve( m_s0.size() + c.m_polyline_list.size() + 1 );
    m_clothoid_list.reserve( m_clothoid_list.size() + c.m_polyline_list.size() );

    if ( m_s0.empty() ) m_s0.emplace_back( 0 );

    for ( auto const & L : c.m_polyline_list )
    {
      m_s0.emplace_back( m_s0.back() + L.length() );
      ClothoidCurve C( &L );
      m_clothoid_list.emplace_back( C );
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::push_back( ClothoidList const & c )
  {
    if ( &c == this )
    {
      // appending a list to itself: work on a copy (iterators would be invalidated)
      ClothoidList const tmp( c );
      this->push_back( tmp );
      return;
    }
    this->reset_aabb();
    if ( c.m_clothoid_list.empty() ) return;
    m_s0.reserve( m_s0.size() + c.m_clothoid_list.size() + 1 );
    m_clothoid_list.reserve( m_clothoid_list.size() + c.m_clothoid_list.size() );

    if ( m_s0.empty() ) m_s0.emplace_back( 0 );

    for ( auto const & C : c.m_clothoid_list )
    {
      m_s0.emplace_back( m_s0.back() + C.length() );
      m_clothoid_list.emplace_back( C );
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::push_back( G2solve2arc const & c )
  {
    this->reset_aabb();
    m_s0.reserve( m_s0.size() + 2 );
    m_clothoid_list.reserve( m_clothoid_list.size() + 2 );

    if ( m_s0.empty() ) m_s0.emplace_back( 0 );

    m_s0.emplace_back( m_s0.back() + c.S0().length() );
    m_clothoid_list.emplace_back( c.S0() );

    m_s0.emplace_back( m_s0.back() + c.S1().length() );
    m_clothoid_list.emplace_back( c.S1() );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::push_back( G2solve3arc const & c )
  {
    this->reset_aabb();
    m_s0.reserve( m_s0.size() + 3 );
    m_clothoid_list.reserve( m_clothoid_list.size() + 3 );

    if ( m_s0.empty() ) m_s0.emplace_back( 0 );

    m_s0.emplace_back( m_s0.back() + c.S0().length() );
    m_clothoid_list.emplace_back( c.S0() );

    m_s0.emplace_back( m_s0.back() + c.SM().length() );
    m_clothoid_list.emplace_back( c.SM() );

    m_s0.emplace_back( m_s0.back() + c.S1().length() );
    m_clothoid_list.emplace_back( c.S1() );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::push_back( G2solveCLC const & c )
  {
    this->reset_aabb();
    m_s0.reserve( m_s0.size() + 3 );
    m_clothoid_list.reserve( m_clothoid_list.size() + 3 );

    if ( m_s0.empty() ) m_s0.emplace_back( 0 );

    m_s0.emplace_back( m_s0.back() + c.S0().length() );
    m_clothoid_list.emplace_back( c.S0() );

    m_s0.emplace_back( m_s0.back() + c.SM().length() );
    m_clothoid_list.emplace_back( c.SM() );

    m_s0.emplace_back( m_s0.back() + c.S1().length() );
    m_clothoid_list.emplace_back( c.S1() );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::push_back( Dubins const & c )
  {
    this->reset_aabb();
    if ( m_s0.empty() ) m_s0.emplace_back( 0 );
    CircleArc const & C0 = c.C0();
    CircleArc const & C1 = c.C1();
    CircleArc const & C2 = c.C2();
    m_s0.emplace_back( m_s0.back() + C0.length() );
    m_s0.emplace_back( m_s0.back() + C1.length() );
    m_s0.emplace_back( m_s0.back() + C2.length() );
    m_clothoid_list.emplace_back( C0 );
    m_clothoid_list.emplace_back( C1 );
    m_clothoid_list.emplace_back( C2 );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::push_back( Dubins3p const & c )
  {
    this->reset_aabb();
    if ( m_s0.empty() ) m_s0.emplace_back( 0 );
    CircleArc const & C0 = c.C0();
    CircleArc const & C1 = c.C1();
    CircleArc const & C2 = c.C2();
    CircleArc const & C3 = c.C3();
    CircleArc const & C4 = c.C4();
    CircleArc const & C5 = c.C5();
    m_s0.emplace_back( m_s0.back() + C0.length() );
    m_s0.emplace_back( m_s0.back() + C1.length() );
    m_s0.emplace_back( m_s0.back() + C2.length() );
    m_s0.emplace_back( m_s0.back() + C3.length() );
    m_s0.emplace_back( m_s0.back() + C4.length() );
    m_s0.emplace_back( m_s0.back() + C5.length() );
    m_clothoid_list.emplace_back( C0 );
    m_clothoid_list.emplace_back( C1 );
    m_clothoid_list.emplace_back( C2 );
    m_clothoid_list.emplace_back( C3 );
    m_clothoid_list.emplace_back( C4 );
    m_clothoid_list.emplace_back( C5 );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::push_back( real_type const kappa0, real_type const dkappa, real_type const L )
  {
    this->reset_aabb();
    Utils::Check( !m_clothoid_list.empty(), "ClothoidList::push_back_G1(...) empty list!\n" );
    ClothoidCurve   c{ "ClothoidList::push_back temporary c" };
    real_type const x0     = m_clothoid_list.back().x_end();
    real_type const y0     = m_clothoid_list.back().y_end();
    real_type const theta0 = m_clothoid_list.back().theta_end();
    c.build( x0, y0, theta0, kappa0, dkappa, L );
    this->push_back( c );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::push_back(
    real_type const x0,
    real_type const y0,
    real_type const theta0,
    real_type const kappa0,
    real_type const dkappa,
    real_type const L )
  {
    this->reset_aabb();
    ClothoidCurve c{ "ClothoidList::push_back temporary c" };
    c.build( x0, y0, theta0, kappa0, dkappa, L );
    push_back( c );
  }
  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::push_back_G1( real_type const x1, real_type const y1, real_type const theta1 )
  {
    Utils::Check( !m_clothoid_list.empty(), "ClothoidList::push_back_G1(...) empty list!\n" );
    ClothoidCurve   c{ "ClothoidList::push_back_G1 temporary c" };
    real_type const x0     = m_clothoid_list.back().x_end();
    real_type const y0     = m_clothoid_list.back().y_end();
    real_type const theta0 = m_clothoid_list.back().theta_end();
    c.build_G1( x0, y0, theta0, x1, y1, theta1 );
    this->push_back( c );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::push_back_G1(
    real_type const x0,
    real_type const y0,
    real_type const theta0,
    real_type const x1,
    real_type const y1,
    real_type const theta1 )
  {
    ClothoidCurve c{ "ClothoidList::push_back_G1 temporary c" };
    c.build_G1( x0, y0, theta0, x1, y1, theta1 );
    this->push_back( c );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  bool ClothoidList::build_G1( integer const n, real_type const x[], real_type const y[] )
  {
    Utils::Check( n > 1, "ClothoidList::build_G1, at least 2 points are necessary\n" );

    ClothoidCurve c{ "ClothoidList::build_G1 temporary c" };

    init();
    reserve( n - 1 );

    if ( n == 2 )
    {
      real_type const theta = atan2( y[1] - y[0], x[1] - x[0] );
      c.build_G1( x[0], y[0], theta, x[1], y[1], theta );
      this->push_back( c );
    }
    else
    {
      Biarc      b( "build_guess_theta temporary b" );
      bool const ciclic = hypot( x[0] - x[n - 1], y[0] - y[n - 1] ) < 1e-10;
      real_type  thetaC( 0 );
      if ( ciclic )
      {
        bool const ok = b.build_3P( x[n - 2], y[n - 2], x[0], y[0], x[1], y[1] );
        Utils::Check( ok, "ClothoidList::build_G1, failed\n" );
        thetaC = b.theta_middle();
      }
      bool ok = b.build_3P( x[0], y[0], x[1], y[1], x[2], y[2] );
      Utils::Check( ok, "ClothoidList::build_G1, failed\n" );
      real_type theta0 = ciclic ? thetaC : b.theta_begin();
      real_type theta1 = b.theta_middle();
      c.build_G1( x[0], y[0], theta0, x[1], y[1], theta1 );
      this->push_back( c );
      for ( integer k = 2; k < n - 1; ++k )
      {
        theta0 = theta1;
        ok     = b.build_3P( x[k - 1], y[k - 1], x[k], y[k], x[k + 1], y[k + 1] );
        Utils::Check( ok, "ClothoidList::build_G1, failed\n" );
        theta1 = b.theta_middle();
        c.build_G1( x[k - 1], y[k - 1], theta0, x[k], y[k], theta1 );
        this->push_back( c );
      }
      theta0 = theta1;
      theta1 = ciclic ? thetaC : b.theta_end();
      c.build_G1( x[n - 2], y[n - 2], theta0, x[n - 1], y[n - 1], theta1 );
      this->push_back( c );
    }
    this->adjust_angles();
    return true;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  bool ClothoidList::build_G1( integer const n, real_type const x[], real_type const y[], real_type const theta[] )
  {
    Utils::Check( n > 1, "ClothoidList::build_G1, at least 2 points are necessary\n" );

    ClothoidCurve c{ "ClothoidList::build_G1 temporary c" };

    init();
    reserve( n - 1 );

    for ( integer k = 1; k < n; ++k )
    {
      c.build_G1( x[k - 1], y[k - 1], theta[k - 1], x[k], y[k], theta[k] );
      this->push_back( c );
    }

    this->adjust_angles();

    return true;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  bool ClothoidList::build_G2(
    integer const   n,
    real_type const x[],
    real_type const y[],
    real_type const theta_init,
    real_type const kappa_init,
    real_type const theta_end,
    real_type const kappa_end )
  {
    using Vector = Eigen::Matrix<real_type, Eigen::Dynamic, 1>;

    Utils::Check( n > 1, "ClothoidList::build_G2, at least 2 points are necessary\n" );

    integer iter, nm1 = n - 1;

    // fit G2 without curvature continuty
    ClothoidSplineG2 G2_list;
    G2solve3arc      G2_3arc;

    Vector theta( n );
    // the list is built anyway (callers that ignore the result keep a valid list),
    // but the failure of the angle solver is reported in the returned value
    bool const ok_theta = G2_list.build_P1( n, x, y, theta.data(), theta_init, theta_end );

    ClothoidCurve c{ "ClothoidList::build_G2 temporary c" };

    init();
    reserve( n + 3 );

    // calcolo primi tre archi
    c.build_G1( x[0], y[0], theta[0], x[1], y[1], theta[1] );
    iter = G2_3arc.build( x[0], y[0], theta_init, kappa_init, x[1], y[1], c.theta_end(), c.kappa_end() );

    if ( iter < 0 ) return false;

    push_back( G2_3arc.S0() );
    push_back( G2_3arc.SM() );
    push_back( G2_3arc.S1() );

    for ( integer k = 2; k < nm1; ++k )
    {
      c.build_G1( x[k - 1], y[k - 1], theta[k - 1], x[k], y[k], theta[k] );
      push_back( c );
    }

    auto const & ce = m_clothoid_list.back();

    iter =
      G2_3arc.build( ce.x_end(), ce.y_end(), ce.theta_end(), ce.kappa_end(), x[nm1], y[nm1], theta_end, kappa_end );

    if ( iter < 0 ) return false;

    push_back( G2_3arc.S0() );
    push_back( G2_3arc.SM() );
    push_back( G2_3arc.S1() );

    this->adjust_angles();

    return ok_theta;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  bool ClothoidList::build_G2(
    integer const   n,
    real_type const x[],
    real_type const y[],
    real_type const theta_init,
    real_type const theta_end )
  {
    using Vector = Eigen::Matrix<real_type, Eigen::Dynamic, 1>;

    Utils::Check( n > 1, "ClothoidList::build_G2, at least 2 points are necessary\n" );

    // fit G2 without curvature continuty
    ClothoidSplineG2 G2_list;

    Vector theta( n );
    // the list is built anyway (callers that ignore the result keep a valid list),
    // but the failure of the angle solver is reported in the returned value
    bool const ok_theta = G2_list.build_P1( n, x, y, theta.data(), theta_init, theta_end );

    ClothoidCurve c{ "ClothoidList::build_G2 temporary c" };

    init();
    reserve( n );

    for ( integer k = 1; k < n; ++k )
    {
      c.build_G1( x[k - 1], y[k - 1], theta[k - 1], x[k], y[k], theta[k] );
      push_back( c );
    }

    this->adjust_angles();

    return ok_theta;
  }


  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  bool ClothoidList::build_G2_cyclic( integer const n, real_type const x[], real_type const y[] )
  {
    using Vector = Eigen::Matrix<real_type, Eigen::Dynamic, 1>;

    Utils::Check( n > 1, "ClothoidList::build_G2_cyclic, at least 2 points are necessary\n" );

    // fit G2 without curvature continuty
    ClothoidSplineG2 G2_list;
    G2solve3arc      G2_3arc;

    Vector theta( n );
    // the list is built anyway (callers that ignore the result keep a valid list),
    // but the failure of the angle solver is reported in the returned value
    bool const ok_theta = G2_list.build_P2( n, x, y, theta.data() );

    ClothoidCurve c{ "ClothoidList::build_G2_cyclic temporary c" };

    init();
    reserve( n );

    for ( integer k = 1; k < n; ++k )
    {
      c.build_G1( x[k - 1], y[k - 1], theta[k - 1], x[k], y[k], theta[k] );
      push_back( c );
    }

    this->adjust_angles();

    make_closed();

    return ok_theta;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  bool ClothoidList::smooth_quasi_G2( integer const max_iter, real_type const epsi, real_type & max_dK )
  {
    integer const n = static_cast<integer>( m_clothoid_list.size() );

    ClothoidCurve CL{ "smooth_quasi_G2-left" };
    ClothoidCurve CR{ "smooth_quasi_G2-right" };

    auto do_smooth = []( ClothoidCurve * left_curve, ClothoidCurve * right_curve ) -> real_type
    {
      real_type const theta0 = left_curve->theta_begin();
      real_type const x0     = left_curve->x_begin();
      real_type const y0     = left_curve->y_begin();
      real_type const theta1 = left_curve->theta_end();
      real_type const x1     = left_curve->x_end();
      real_type const y1     = left_curve->y_end();
      real_type const theta2 = right_curve->theta_end();
      real_type const x2     = right_curve->x_end();
      real_type const y2     = right_curve->y_end();
      real_type const dK     = left_curve->kappa_end() - right_curve->kappa_begin();
      auto            fun    = [left_curve, right_curve, x0, y0, theta0, x1, y1, x2, y2, theta2]( real_type const theta )
      {
        left_curve->build_G1( x0, y0, theta0, x1, y1, theta );
        right_curve->build_G1( x1, y1, theta, x2, y2, theta2 );
        return left_curve->kappa_end() - right_curve->kappa_begin();
      };
      // the bracket is relative to the current angle theta1 (the angles of the list are
      // continuous and may be outside [-pi/2,pi/2])
      Utils::AlgoBracket<real_type> solver;
      real_type                     theta{
        solver.eval2( theta1 - Utils::m_pi / 20, theta1 + Utils::m_pi / 20, theta1 - Utils::m_pi / 2, theta1 + Utils::m_pi / 2, fun )
      };
      // if the solver does not converge keep the original angle
      if ( !solver.converged() || !Utils::is_finite( theta ) ) theta = theta1;
      fun( theta );
      return std::abs( dK );
    };

    max_dK = 0;
    if ( n < 2 ) return true;  // nothing to smooth

    for ( integer iter = 0; iter < max_iter; ++iter )
    {
      real_type dK_before = 0;
      for ( integer i = 1; i < n; i += 2 )
      {
        real_type const dK = do_smooth( &m_clothoid_list[i - 1], &m_clothoid_list[i] );
        if ( dK > dK_before ) dK_before = dK;
      }
      for ( integer i = 2; i < n; i += 2 )
      {
        real_type const dK = do_smooth( &m_clothoid_list[i - 1], &m_clothoid_list[i] );
        if ( dK > dK_before ) dK_before = dK;
      }
      if ( m_curve_is_closed )
      {
        // the junction is (last curve) -> (first curve)
        real_type const dK = do_smooth( &m_clothoid_list.back(), &m_clothoid_list.front() );
        if ( dK > dK_before ) dK_before = dK;
      }
      if ( dK_before < epsi ) break;
    }

    // the angles at the nodes changed: keep them continuous
    this->adjust_angles();

    // the lengths of the curves changed: recompute the abscissa of the nodes
    {
      real_type s0 = m_s0.empty() ? real_type( 0 ) : m_s0.front();
      m_s0.assign( 1, s0 );
      for ( auto const & C : m_clothoid_list ) m_s0.emplace_back( m_s0.back() + C.length() );
    }
    this->reset_aabb();

    // report the curvature jump measured AFTER the smoothing
    for ( integer i = 1; i < n; ++i )
    {
      real_type const dK = std::abs( m_clothoid_list[i - 1].kappa_end() - m_clothoid_list[i].kappa_begin() );
      if ( dK > max_dK ) max_dK = dK;
    }
    if ( m_curve_is_closed )
    {
      real_type const dK = std::abs( m_clothoid_list.back().kappa_end() - m_clothoid_list.front().kappa_begin() );
      if ( dK > max_dK ) max_dK = dK;
    }
    return max_dK < epsi;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  bool ClothoidList::build(
    real_type const x0,
    real_type const y0,
    real_type const theta0,
    integer const   n,
    real_type const s[],
    real_type const kappa[] )
  {
    if ( n < 2 ) return false;
    real_type const tol = abs( s[n - 1] - s[0] ) * machepsi10;  // minimum admissible length

    init();
    real_type k  = kappa[0];
    real_type L  = s[1] - s[0];
    real_type dk = ( kappa[1] - k ) / L;
    Utils::Check(
      Utils::is_finite( k ) && Utils::is_finite( L ) && Utils::is_finite( dk ),
      "ClothoidList::build, failed first segment found\n"
      "L = {} k = {} dk = {}\n",
      L,
      k,
      dk );
    this->push_back( x0, y0, theta0, k, dk, L );
    for ( integer i = 2; i < n; ++i )
    {
      k = kappa[i - 1];
      L = s[i] - s[i - 1];
      if ( abs( L ) < tol )
      {
        fmt::print( "ClothoidList::build, skipping segment N.{}\n", i );
        continue;  // skip too small segment
      }
      dk = ( kappa[i] - k ) / L;
      Utils::Check(
        Utils::is_finite( k ) && Utils::is_finite( L ) && Utils::is_finite( dk ),
        "ClothoidList::build, failed at segment N.{} found\n"
        "L = {} k = {} dk = {}\n",
        i,
        L,
        k,
        dk );
      this->push_back( k, dk, L );
    }
    return true;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  bool ClothoidList::build_raw(
    integer const   n,
    real_type const x[],
    real_type const y[],
    real_type const abscissa[],
    real_type const theta[],
    real_type const kappa[] )
  {
    if ( n < 2 ) return false;
    init();
    m_clothoid_list.reserve( static_cast<size_t>( n - 1 ) );
    real_type const * px = x;
    real_type const * py = y;
    real_type const * pa = abscissa;
    real_type const * pt = theta;
    real_type const * pk = kappa;
    for ( integer i = 1; i < n; ++i, ++px, ++py, ++pa, ++pt, ++pk )
    {
      real_type const dk = pk[1] - pk[0];
      real_type const L  = pa[1] - pa[0];
      this->push_back( *px, *py, *pt, *pk, dk, L );
    }

    return true;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  ClothoidCurve const & ClothoidList::get( integer idx ) const
  {
    Utils::Check( !m_clothoid_list.empty(), "ClothoidList::get( {} ) empty list\n", idx );
    try
    {
      return m_clothoid_list.at( idx );
    }
    catch ( std::exception & exc )
    {
      Utils::Error( "ClothoidList::get( {} ): {}\n", idx, exc.what() );
    }
    catch ( ... )
    {
      Utils::Error( "ClothoidList::get( {} ): unknown error\n", idx );
    }
    return m_clothoid_list.front();
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  ClothoidCurve const & ClothoidList::get_at_s( real_type s ) const
  {
    integer const idx = this->find_at_s( s );
    return get( idx );
  }

  /*\
   |   _                  _   _
   |  | | ___ _ __   __ _| |_| |__
   |  | |/ _ \ '_ \ / _` | __| '_ \
   |  | |  __/ | | | (_| | |_| | | |
   |  |_|\___|_| |_|\__, |\__|_| |_|
   |                |___/
  \*/

  real_type ClothoidList::length() const
  {
    if ( m_clothoid_list.empty() ) return static_cast<real_type>( 0 );
    return m_s0.back() - m_s0.front();
  }

  real_type ClothoidList::length_ISO( real_type const offs ) const
  {
    real_type L = 0;
    for ( ClothoidCurve const & C : m_clothoid_list ) L += C.length_ISO( offs );
    return L;
  }

  real_type ClothoidList::segment_length( integer const nseg ) const
  {
    ClothoidCurve const & c = get( nseg );
    return c.length();
  }

  real_type ClothoidList::segment_length_ISO( integer const nseg, real_type const offs ) const
  {
    ClothoidCurve const & c = get( nseg );
    return c.length_ISO( offs );
  }

  /*\
   |  _    _   _____    _                _
   | | |__| |_|_   _| _(_)__ _ _ _  __ _| |___
   | | '_ \ '_ \| || '_| / _` | ' \/ _` | / -_)
   | |_.__/_.__/|_||_| |_\__,_|_||_\__, |_\___|
   |                               |___/
  \*/

  void ClothoidList::bb_triangles(
    vector<Triangle2D> & tvec,
    real_type const      max_angle,
    real_type const      max_size,
    integer const        icurve ) const
  {
    auto ic = m_clothoid_list.begin();
    for ( integer ipos = icurve; ic != m_clothoid_list.end(); ++ic, ++ipos )
      ic->bb_triangles( tvec, max_angle, max_size, ipos );
  }

  // . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .

  void ClothoidList::bb_triangles_ISO(
    real_type const      offs,
    vector<Triangle2D> & tvec,
    real_type const      max_angle,
    real_type const      max_size,
    integer const        icurve ) const
  {
    auto ic = m_clothoid_list.begin();
    for ( integer ipos = icurve; ic != m_clothoid_list.end(); ++ic, ++ipos )
      ic->bb_triangles_ISO( offs, tvec, max_angle, max_size, ipos );
  }

  /*\
   |   _     _
   |  | |__ | |__   _____  __
   |  | '_ \| '_ \ / _ \ \/ /
   |  | |_) | |_) | (_) >  <
   |  |_.__/|_.__/ \___/_/\_\
  \*/

  void ClothoidList::bbox_ISO(
    real_type const offs,
    real_type &     xmin,
    real_type &     ymin,
    real_type &     xmax,
    real_type &     ymax ) const
  {
    vector<Triangle2D> tvec;
    bb_triangles_ISO( offs, tvec, Utils::m_pi / 18, 1e100 );
    xmin = ymin = Utils::Inf<real_type>();
    xmax = ymax = -xmin;
    for ( auto const & T : tvec )
    {
      xmin = std::min( { xmin, T.x1(), T.x2(), T.x3() } );
      xmax = std::max( { xmax, T.x1(), T.x2(), T.x3() } );
      ymin = std::min( { ymin, T.y1(), T.y2(), T.y3() } );
      ymax = std::max( { ymax, T.y1(), T.y2(), T.y3() } );
    }
  }

  /*\
   |  _   _          _
   | | |_| |__   ___| |_ __ _
   | | __| '_ \ / _ \ __/ _` |
   | | |_| | | |  __/ || (_| |
   |  \__|_| |_|\___|\__\__,_|
  \*/

  real_type ClothoidList::theta( real_type s ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.theta( s - m_s0[idx] );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::theta_D( real_type s ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.theta_D( s - m_s0[idx] );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::theta_DD( real_type s ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.theta_DD( s - m_s0[idx] );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::theta_DDD( real_type s ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.theta_DDD( s - m_s0[idx] );
  }

  /*\
   |  _____                   _    _   _
   | |_   _|   __ _ _ __   __| |  | \ | |
   |   | |    / _` | '_ \ / _` |  |  \| |
   |   | |   | (_| | | | | (_| |  | |\  |
   |   |_|    \__,_|_| |_|\__,_|  |_| \_|
  \*/

  real_type ClothoidList::tx( real_type s ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.tx( s - m_s0[idx] );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::ty( real_type s ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.ty( s - m_s0[idx] );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::tx_D( real_type s ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.tx_D( s - m_s0[idx] );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::ty_D( real_type s ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.ty_D( s - m_s0[idx] );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::tx_DD( real_type s ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.tx_DD( s - m_s0[idx] );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::ty_DD( real_type s ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.ty_DD( s - m_s0[idx] );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::tx_DDD( real_type s ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.tx_DDD( s - m_s0[idx] );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::ty_DDD( real_type s ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.ty_DDD( s - m_s0[idx] );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::tg( real_type s, real_type & tg_x, real_type & tg_y ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.tg( s - m_s0[idx], tg_x, tg_y );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::tg_D( real_type s, real_type & tg_x_D, real_type & tg_y_D ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.tg_D( s - m_s0[idx], tg_x_D, tg_y_D );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::tg_DD( real_type s, real_type & tg_x_DD, real_type & tg_y_DD ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.tg_DD( s - m_s0[idx], tg_x_DD, tg_y_DD );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::tg_DDD( real_type s, real_type & tg_x_DDD, real_type & tg_y_DDD ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.tg_DDD( s - m_s0[idx], tg_x_DDD, tg_y_DDD );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::evaluate( real_type s, real_type & th, real_type & k, real_type & x, real_type & y ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    c.evaluate( s - m_s0[idx], th, k, x, y );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::evaluate_ISO(
    real_type       s,
    real_type const offs,
    real_type &     th,
    real_type &     k,
    real_type &     x,
    real_type &     y ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    c.evaluate_ISO( s - m_s0[idx], offs, th, k, x, y );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::X( real_type s ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.X( s - m_s0[idx] );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::Y( real_type s ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.Y( s - m_s0[idx] );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::X_D( real_type s ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.X_D( s - m_s0[idx] );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::Y_D( real_type s ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.Y_D( s - m_s0[idx] );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::X_DD( real_type s ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.X_DD( s - m_s0[idx] );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::Y_DD( real_type s ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.Y_DD( s - m_s0[idx] );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::X_DDD( real_type s ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.X_DDD( s - m_s0[idx] );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::Y_DDD( real_type s ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.Y_DDD( s - m_s0[idx] );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::eval( real_type s, real_type & x, real_type & y ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.eval( s - m_s0[idx], x, y );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::eval_D( real_type s, real_type & x_D, real_type & y_D ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.eval_D( s - m_s0[idx], x_D, y_D );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::eval_DD( real_type s, real_type & x_DD, real_type & y_DD ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.eval_DD( s - m_s0[idx], x_DD, y_DD );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::eval_DDD( real_type s, real_type & x_DDD, real_type & y_DDD ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.eval_DDD( s - m_s0[idx], x_DDD, y_DDD );
  }

  /*\
   |         __  __          _
   |   ___  / _|/ _|___  ___| |_
   |  / _ \| |_| |_/ __|/ _ \ __|
   | | (_) |  _|  _\__ \  __/ |_
   |  \___/|_| |_| |___/\___|\__|
  \*/

  real_type ClothoidList::X_ISO( real_type s, real_type const offs ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.X_ISO( s - m_s0[idx], offs );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::Y_ISO( real_type s, real_type const offs ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.Y_ISO( s - m_s0[idx], offs );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::X_ISO_D( real_type s, real_type const offs ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.X_ISO_D( s - m_s0[idx], offs );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::Y_ISO_D( real_type s, real_type const offs ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.Y_ISO_D( s - m_s0[idx], offs );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::X_ISO_DD( real_type s, real_type const offs ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.X_ISO_DD( s - m_s0[idx], offs );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::Y_ISO_DD( real_type s, real_type const offs ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.Y_ISO_DD( s - m_s0[idx], offs );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::X_ISO_DDD( real_type s, real_type const offs ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.X_ISO_DDD( s - m_s0[idx], offs );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::Y_ISO_DDD( real_type s, real_type const offs ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.Y_ISO_DDD( s - m_s0[idx], offs );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::eval_ISO( real_type s, real_type const offs, real_type & x, real_type & y ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.eval_ISO( s - m_s0[idx], offs, x, y );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::eval_ISO_D( real_type s, real_type const offs, real_type & x_D, real_type & y_D ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.eval_ISO_D( s - m_s0[idx], offs, x_D, y_D );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::eval_ISO_DD( real_type s, real_type const offs, real_type & x_DD, real_type & y_DD ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.eval_ISO_DD( s - m_s0[idx], offs, x_DD, y_DD );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::eval_ISO_DDD( real_type s, real_type const offs, real_type & x_DDD, real_type & y_DDD ) const
  {
    integer const         idx = find_at_s( s );
    ClothoidCurve const & c   = get( idx );
    return c.eval_ISO_DDD( s - m_s0[idx], offs, x_DDD, y_DDD );
  }

  /*\
   |  _                        __
   | | |_ _ __ __ _ _ __  ___ / _| ___  _ __ _ __ ___
   | | __| '__/ _` | '_ \/ __| |_ / _ \| '__| '_ ` _ \
   | | |_| | | (_| | | | \__ \  _| (_) | |  | | | | | |
   |  \__|_|  \__,_|_| |_|___/_|  \___/|_|  |_| |_| |_|
  \*/

  void ClothoidList::translate( real_type const tx, real_type const ty )
  {
    this->reset_aabb();
    for ( ClothoidCurve & C : m_clothoid_list )
    {
      C.translate( tx, ty );
      C.m_aabb_done = false;  // the curve keeps its own AABB cache (ClothoidList is a friend)
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::rotate( real_type const angle, real_type const cx, real_type const cy )
  {
    this->reset_aabb();
    for ( ClothoidCurve & C : m_clothoid_list )
    {
      C.rotate( angle, cx, cy );
      C.m_aabb_done = false;  // the curve keeps its own AABB cache (ClothoidList is a friend)
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::scale( real_type const sfactor )
  {
    this->reset_aabb();
    if ( m_clothoid_list.empty() ) return;
    auto      ic    = m_clothoid_list.begin();
    real_type newx0 = ic->x_begin();
    real_type newy0 = ic->y_begin();
    m_s0[0]         = 0;
    for ( size_t k = 0; ic != m_clothoid_list.end(); ++ic, ++k )
    {
      ic->scale( sfactor );
      ic->change_origin( newx0, newy0 );
      ic->m_aabb_done = false;  // the curve keeps its own AABB cache (ClothoidList is a friend)
      newx0           = ic->x_end();
      newy0           = ic->y_end();
      m_s0[k + 1]     = m_s0[k] + ic->length();
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::reverse()
  {
    this->reset_aabb();
    if ( m_clothoid_list.empty() ) return;
    std::reverse( m_clothoid_list.begin(), m_clothoid_list.end() );
    auto ic = m_clothoid_list.begin();
    ic->reverse();
    ic->m_aabb_done = false;  // the curve keeps its own AABB cache (ClothoidList is a friend)
    real_type newx0 = ic->x_end();
    real_type newy0 = ic->y_end();
    m_s0[0]         = 0;
    m_s0[1]         = ic->length();
    size_t k        = 1;
    for ( ++ic; ic != m_clothoid_list.end(); ++ic, ++k )
    {
      ic->reverse();
      ic->change_origin( newx0, newy0 );
      ic->m_aabb_done = false;  // the curve keeps its own AABB cache (ClothoidList is a friend)
      newx0       = ic->x_end();
      newy0       = ic->y_end();
      m_s0[k + 1] = m_s0[k] + ic->length();
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::change_origin( real_type newx0, real_type newy0 )
  {
    this->reset_aabb();
    for ( ClothoidCurve & C : m_clothoid_list )
    {
      C.change_origin( newx0, newy0 );
      C.m_aabb_done = false;  // the curve keeps its own AABB cache (ClothoidList is a friend)
      newx0         = C.x_end();
      newy0         = C.y_end();
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::trim( real_type s_begin, real_type s_end )
  {
    ClothoidList newCL{ "ClothoidList::trim temporary newCL" };
    this->trim( s_begin, s_end, newCL );
    this->copy( newCL );

#if 0
    Utils::Check(
      s_begin >= m_s0.front() && s_end <= m_s0.back() && s_end > s_begin,
      "ClothoidList::trim( s_begin={}, s_end={} ) bad range, must be in [{},{}]\n",
      s_begin, s_end, m_s0.front(), m_s0.back()
    );

    size_t i_begin = size_t( find_at_s( s_begin ) );
    size_t i_end   = size_t( find_at_s( s_end   ) );
    if ( i_begin == i_end ) {
      m_clothoid_list[i_begin].trim( s_begin-m_s0[i_begin], s_end-m_s0[i_begin] );
    } else {
      m_clothoid_list[i_begin].trim( s_begin-m_s0[i_begin], m_s0[i_begin+1]-m_s0[i_begin] );
      m_clothoid_list[i_end].trim( 0, s_end-m_s0[i_end] );
    }
    m_clothoid_list.erase( m_clothoid_list.begin()+i_end+1, m_clothoid_list.end() );
    m_clothoid_list.erase( m_clothoid_list.begin(), m_clothoid_list.begin()+i_begin );
    if ( m_clothoid_list.back().m_L <= machepsi100 ) m_clothoid_list.pop_back();
    vector<ClothoidCurve>::iterator ic = m_clothoid_list.begin();
    m_s0.resize( m_clothoid_list.size() + 1 );
    m_s0[0] = 0;
    size_t k = 0;
    for (; ic != m_clothoid_list.end(); ++ic, ++k )
      m_s0[k+1] = m_s0[k] + ic->length();
    this->reset_last_interval();
#endif
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::trim( real_type s_begin, real_type s_end, ClothoidList & newCL ) const
  {
    if ( &newCL == this )
    {
      // newCL.init() would destroy the source before it is read: work on a temporary
      ClothoidList tmp{ "ClothoidList::trim temporary tmp" };
      this->trim( s_begin, s_end, tmp );
      newCL.copy( tmp );
      return;
    }

    newCL.init();

    if ( m_clothoid_list.empty() ) return;

    // put in range [0,L] (fmod, as in wrap_in_range: a loop never ends for huge s)
    real_type const L = this->length();
    reduce_abscissa( s_begin, L );
    reduce_abscissa( s_end, L );

    integer const n_seg = static_cast<integer>( m_clothoid_list.size() );
    // the search must NOT wrap s on a closed curve: s_end = L must stay L (not 0)
    integer       i_begin = find_at_s_no_wrap( s_begin );
    integer const i_end   = find_at_s_no_wrap( s_end );

    // append the part [a,b] (abscissa local to the segment) of the segment idx,
    // an empty or zero-length part (s on a node) is not appended
    auto push_piece = [&]( integer const idx, real_type a, real_type b )
    {
      ClothoidCurve C   = m_clothoid_list[idx];
      real_type const len = C.length();
      if ( a < 0 ) a = 0;
      if ( b > len ) b = len;
      if ( !( b > a ) ) return;
      if ( a > 0 || b < len ) C.trim( a, b );
      newCL.push_back( C );
    };
    real_type const inf = Utils::Inf<real_type>();

    if ( s_begin < s_end )
    {
      // get initial and final segment
      if ( i_begin == i_end ) { push_piece( i_begin, s_begin - m_s0[i_begin], s_end - m_s0[i_begin] ); }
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

  /*\
   |     _        _    ____  ____  _
   |    / \      / \  | __ )| __ )| |_ _ __ ___  ___
   |   / _ \    / _ \ |  _ \|  _ \| __| '__/ _ \/ _ \
   |  / ___ \  / ___ \| |_) | |_) | |_| | |  __/  __/
   | /_/   \_\/_/   \_\____/|____/ \__|_|  \___|\___|
  \*/

  void ClothoidList::build_AABBtree_ISO( real_type const offs, real_type const max_angle, real_type const max_size )
    const
  {
#ifdef CLOTHOIDS_USE_THREADS
    std::lock_guard lock( m_aabb_mutex );
#endif

    if (
      m_aabb_done && Utils::is_zero( offs - m_aabb_offs ) && Utils::is_zero( max_angle - m_aabb_max_angle ) &&
      Utils::is_zero( max_size - m_aabb_max_size ) )
      return;

    m_aabb_done = false;
    m_aabb_triangles.clear();  // bb_triangles_ISO only appends
    bb_triangles_ISO( offs, m_aabb_triangles, max_angle, max_size );

    integer       ipos = 0;
    integer const nobj = static_cast<integer>( m_aabb_triangles.size() );
    m_aabb_tree.set_max_num_objects_per_node( G2LIB_AABB_CUT );
    m_aabb_tree.allocate( nobj, 2 );  // nbox, space dimension
    real_type bbox_min[2], bbox_max[2];
    for ( Triangle2D const & T : m_aabb_triangles )
    {
      T.bbox( bbox_min[0], bbox_min[1], bbox_max[0], bbox_max[1] );
      m_aabb_tree.replace_bbox( bbox_min, bbox_max, ipos );
      ++ipos;
    }

    m_aabb_tree.build();
    m_aabb_done      = true;
    m_aabb_offs      = offs;
    m_aabb_max_angle = max_angle;
    m_aabb_max_size  = max_size;
  }

  /*\
   |   _       _                          _
   |  (_)_ __ | |_ ___ _ __ ___  ___  ___| |_
   |  | | '_ \| __/ _ \ '__/ __|/ _ \/ __| __|
   |  | | | | | ||  __/ |  \__ \  __/ (__| |_
   |  |_|_| |_|\__\___|_|  |___/\___|\___|\__|
  \*/

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  bool ClothoidList::collision( BaseCurve const * pC ) const
  {
    if ( pC->type() == CurveType::CLOTHOID_LIST )
    {
      ClothoidList const & C = *dynamic_cast<ClothoidList const *>( pC );
      return this->collision( C );
    }
    ClothoidList const C( pC );
    return this->collision( C );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  bool ClothoidList::collision_ISO( real_type const offs, BaseCurve const * pC, real_type const offs_C ) const
  {
    if ( pC->type() == CurveType::CLOTHOID_LIST )
    {
      ClothoidList const & C = *dynamic_cast<ClothoidList const *>( pC );
      return this->collision_ISO( offs, C, offs_C );
    }
    ClothoidList const C( pC );
    return this->collision_ISO( offs, C, offs_C );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  bool ClothoidList::collision_ISO( real_type const offs, ClothoidList const & CL, real_type const offs_CL ) const
  {
    if ( this == &CL )
    {
      // same object: building the tree of the second offset would overwrite the first one
      ClothoidList const tmp( CL );
      return this->collision_ISO( offs, tmp, offs_CL );
    }
    G2LIB_DEBUG_TICTOC;

    G2LIB_DEBUG_TIC;
    this->build_AABBtree_ISO( offs );
    CL.build_AABBtree_ISO( offs_CL );
    G2LIB_DEBUG_TOC;

    G2LIB_DEBUG_MESSAGE(
      "ClothoidList::collision_ISO( offs={}, CL, offs_L={} ) build_AABBtree_ISO elapsed {}ms\n",
      offs,
      offs_CL,
      tictoc.elapsed_ms() );

    G2LIB_DEBUG_TIC;
    AABB_MAP intersectList;
    m_aabb_tree.intersect_and_refine( CL.m_aabb_tree, intersectList );
    G2LIB_DEBUG_TOC;
    G2LIB_DEBUG_MESSAGE(
      "ClothoidList::collision_ISO intersect_and_refine elapsed {}ms candidated #{}\n",
      tictoc.elapsed_ms(),
      intersectList.size() );

    G2LIB_DEBUG_TIC;
    bool collide = false;
    for ( const auto & [fst, snd] : intersectList )
    {
      integer i = fst;
      Utils::Check(
        i >= 0 && i < static_cast<integer>( m_aabb_triangles.size() ),
        "ClothoidList::collision_ISO( offs={}, C, offs_CL={} ) i={} out of range [0,{})\n",
        offs,
        offs_CL,
        i,
        m_aabb_triangles.size() );
      Triangle2D const &    T1 = m_aabb_triangles.at( i );
      ClothoidCurve const & C1 = m_clothoid_list.at( T1.Icurve() );
      for ( integer j : snd )
      {
        Utils::Check(
          j >= 0 && j < static_cast<integer>( CL.m_aabb_triangles.size() ),
          "ClothoidList::collision_ISO( offs={}, CL, offs_CL={} ) j={} out of range [0,{})\n",
          offs,
          offs_CL,
          j,
          CL.m_aabb_triangles.size() );
        Triangle2D const &    T2 = CL.m_aabb_triangles.at( j );
        ClothoidCurve const & C2 = CL.m_clothoid_list.at( T2.Icurve() );
        collide                  = C1.collision_ISO( offs, C2, offs_CL );
        if ( collide ) break;
      }
      if ( collide ) break;
    }

    G2LIB_DEBUG_TOC;
    G2LIB_DEBUG_MESSAGE( "ClothoidList collision_ISO: collisions elapsed {}ms\n", tictoc.elapsed_ms() );

    return collide;
  }

  /*\
   |   _       _                          _
   |  (_)_ __ | |_ ___ _ __ ___  ___  ___| |_
   |  | | '_ \| __/ _ \ '__/ __|/ _ \/ __| __|
   |  | | | | | ||  __/ |  \__ \  __/ (__| |_
   |  |_|_| |_|\__\___|_|  |___/\___|\___|\__|
   |
  \*/


  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::intersect_ISO( real_type offs, ClothoidList const & CL, real_type offs_CL, IntersectList & ilist )
    const
  {
    G2LIB_DEBUG_TICTOC;

    if ( intersect_with_AABBtree && this == &CL )
    {
      // same object: building the tree of the second offset would overwrite the first one
      ClothoidList const tmp( CL );
      this->intersect_ISO( offs, tmp, offs_CL, ilist );
    }
    else if ( intersect_with_AABBtree )
    {
      G2LIB_DEBUG_TIC;
      this->build_AABBtree_ISO( offs );
      CL.build_AABBtree_ISO( offs_CL );
      G2LIB_DEBUG_TOC;

      G2LIB_DEBUG_MESSAGE(
        "ClothoidList::intersect_ISO( offs={}, CL, offs_CL={}, ilist ) build_AABBtree_ISO elapsed {}ms\n",
        offs,
        offs_CL,
        tictoc.elapsed_ms() );

      G2LIB_DEBUG_TIC;
      AABB_MAP intersectList;
      m_aabb_tree.intersect_and_refine( CL.m_aabb_tree, intersectList );
      G2LIB_DEBUG_TOC;

      G2LIB_DEBUG_MESSAGE(
        "ClothoidList::intersect_ISO intersect_and_refine elapsed {}ms candidated #{}\n",
        tictoc.elapsed_ms(),
        intersectList.size() );

      G2LIB_DEBUG_TIC;
      for ( const auto & [fst, snd] : intersectList )
      {
        integer i = fst;
        Utils::Check(
          i >= 0 && i < static_cast<integer>( m_aabb_triangles.size() ),
          "ClothoidList::intersect_ISO( offs={}, CL, offs_CL={}, ilist ) i={} out of range [0,{})\n",
          offs,
          offs_CL,
          i,
          m_aabb_triangles.size() );
        Triangle2D const &    T1 = m_aabb_triangles.at( i );
        ClothoidCurve const & C1 = m_clothoid_list.at( T1.Icurve() );

        for ( integer j : snd )
        {
          Utils::Check(
            j >= 0 && j < static_cast<integer>( CL.m_aabb_triangles.size() ),
            "ClothoidList::intersect_ISO( offs={}, CL, offs_CL={}, ilist ) j={} out of range [0,{})\n",
            offs,
            offs_CL,
            j,
            CL.m_aabb_triangles.size() );
          Triangle2D const &    T2 = CL.m_aabb_triangles.at( j );
          ClothoidCurve const & C2 = CL.m_clothoid_list.at( T2.Icurve() );

          real_type  ss1, ss2;
          bool const converged = C1.aabb_intersect_ISO( T1, offs, &C2, T2, offs_CL, ss1, ss2 );

          if ( converged )
          {
            ss1 += m_s0.at( T1.Icurve() );
            ss2 += CL.m_s0.at( T2.Icurve() );
            ilist.emplace_back( ss1, ss2 );
          }
        }
      }

      G2LIB_DEBUG_TOC;
      G2LIB_DEBUG_MESSAGE( "ClothoidList::intersect_ISO: intersect elapsed {}ms\n", tictoc.elapsed_ms() );
    }
    else
    {
      G2LIB_DEBUG_TIC;
      // local triangle vectors: bb_triangles_ISO only appends, and the cached
      // m_aabb_triangles must stay consistent with m_aabb_tree
      vector<Triangle2D> tvec1, tvec2;
      bb_triangles_ISO( offs, tvec1, Utils::m_pi / 18, 1e100 );
      CL.bb_triangles_ISO( offs_CL, tvec2, Utils::m_pi / 18, 1e100 );

      for ( Triangle2D const & T1 : tvec1 )
      {
        for ( Triangle2D const & T2 : tvec2 )
        {
          ClothoidCurve const & C1 = m_clothoid_list.at( T1.Icurve() );
          ClothoidCurve const & C2 = CL.m_clothoid_list.at( T2.Icurve() );

          real_type  ss1, ss2;
          bool const converged = C1.aabb_intersect_ISO( T1, offs, &C2, T2, offs_CL, ss1, ss2 );

          if ( converged )
          {
            ss1 += m_s0.at( T1.Icurve() );
            ss2 += CL.m_s0.at( T2.Icurve() );
            ilist.emplace_back( ss1, ss2 );
          }
        }
      }

      G2LIB_DEBUG_TOC;
      G2LIB_DEBUG_MESSAGE( "ClothoidCurve::intersect_ISO: collisions elapsed {}ms noAABB\n", tictoc.elapsed_ms() );
    }
  }

  void ClothoidList::intersect( BaseCurve const * pC, IntersectList & ilist ) const
  {
    if ( pC->type() == CurveType::CLOTHOID_LIST )
    {
      ClothoidList const & C = *dynamic_cast<ClothoidList const *>( pC );
      this->intersect( C, ilist );
    }
    else
    {
      ClothoidList const C( pC );
      this->intersect( C, ilist );
    }
  }

  void ClothoidList::intersect_ISO(
    real_type const   offs,
    BaseCurve const * pC,
    real_type const   offs_C,
    IntersectList &   ilist ) const
  {
    if ( pC->type() == CurveType::CLOTHOID_LIST )
    {
      ClothoidList const & C = *dynamic_cast<ClothoidList const *>( pC );
      this->intersect_ISO( offs, C, offs_C, ilist );
    }
    else
    {
      ClothoidList const C( pC );
      this->intersect_ISO( offs, C, offs_C, ilist );
    }
  }

  /*\
   |      _ _     _
   |   __| (_)___| |_ __ _ _ __   ___ ___
   |  / _` | / __| __/ _` | '_ \ / __/ _ \
   | | (_| | \__ \ || (_| | | | | (_|  __/
   |  \__,_|_|___/\__\__,_|_| |_|\___\___|
  \*/

  integer ClothoidList::closest_point_internal(
    real_type const qx,
    real_type const qy,
    real_type const offs,
    real_type &     x,
    real_type &     y,
    real_type &     s,
    real_type &     DST ) const
  {
    G2LIB_DEBUG_TICTOC;

    G2LIB_DEBUG_TIC;
    this->build_AABBtree_ISO( offs );
    G2LIB_DEBUG_TOC;

    G2LIB_DEBUG_MESSAGE(
      "ClothoidList::closest_point_internal build_AABBtree_ISO elapsed {}ms\n",
      tictoc.elapsed_ms() );

    integer icurve = 0;
    DST            = Utils::Inf<real_type>();
    Utils::Check( !m_clothoid_list.empty(), "ClothoidList::closest_point_internal, empty list\n" );
    // outputs are always set (start of the curve), also if no triangle improves DST (e.g. NaN input)
    s = m_s0.front();
    m_clothoid_list.front().eval_ISO( 0, offs, x, y );

    if ( m_aabb_tree.num_tree_nodes() > G2LIB_AABB_MIN_NODES && intersect_with_AABBtree )
    {
      G2LIB_DEBUG_TIC;
      AABB_SET        candidateList;
      real_type const xy[2]{ qx, qy };
      m_aabb_tree.min_distance_candidates( xy, candidateList );
      G2LIB_DEBUG_TOC;

      G2LIB_DEBUG_MESSAGE(
        "ClothoidList::closest_point_internal min_distance_candidates elapsed {}ms candidated #{}\n",
        tictoc.elapsed_ms(),
        candidateList.size() );

      Utils::Check( !candidateList.empty(), "ClothoidList::closest_point_internal no candidate\n" );

      G2LIB_DEBUG_TIC;
      for ( integer const ipos : candidateList )
      {
        Triangle2D const & T   = m_aabb_triangles.at( ipos );
        real_type          dst = T.dist_min( qx, qy );  // distanza approssimata con triangolo
        if ( dst < DST )
        {
          // refine distance
          real_type             xx, yy, ss;
          ClothoidCurve const & C = m_clothoid_list.at( T.Icurve() );
          C.closest_point_internal( T.S0(), T.S1(), qx, qy, offs, xx, yy, ss, dst );
          if ( dst < DST )
          {
            DST    = dst;
            s      = ss + m_s0.at( T.Icurve() );
            x      = xx;
            y      = yy;
            icurve = T.Icurve();
          }
        }
      }
      G2LIB_DEBUG_TOC;
      G2LIB_DEBUG_MESSAGE( "ClothoidList::closest_point_internal minimize elapsed {}ms\n", tictoc.elapsed_ms() );
    }
    else
    {
      G2LIB_DEBUG_TIC;
      for ( Triangle2D const & T : m_aabb_triangles )
      {
        real_type dst = T.dist_min( qx, qy );  // distanza approssimata con triangolo
        if ( dst < DST )
        {
          // refine distance
          real_type xx, yy, ss, tt;
          m_clothoid_list.at( T.Icurve() ).closest_point_ISO( qx, qy, offs, xx, yy, ss, tt, dst );
          if ( dst < DST )
          {
            DST    = dst;
            s      = ss + m_s0.at( T.Icurve() );
            x      = xx;
            y      = yy;
            icurve = T.Icurve();
          }
        }
      }
      G2LIB_DEBUG_TOC;
      G2LIB_DEBUG_MESSAGE( "ClothoidList::closest_point_internal minimize elapsed {}ms noAABB\n", tictoc.elapsed_ms() );
    }
    return icurve;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  integer ClothoidList::closest_point_ISO(
    real_type const qx,
    real_type const qy,
    real_type const offs,
    real_type &     x,
    real_type &     y,
    real_type &     s,
    real_type &     t,
    real_type &     DST ) const
  {
    integer icurve = this->closest_point_internal( qx, qy, offs, x, y, s, DST );
    Utils::Check(
      icurve >= 0 && icurve < static_cast<integer>( m_clothoid_list.size() ),
      "ClothoidList::closest_point_ISO\n"
      "call to closest_point_internal return icurve = {}\n"
      "icurve must be in [0,{})\n",
      icurve,
      m_clothoid_list.size() );

    // check if projection is orthogonal
    real_type nx, ny;
    m_clothoid_list.at( icurve ).nor_ISO( s - m_s0.at( icurve ), nx, ny );
    real_type const qxx = qx - x;
    real_type const qyy = qy - y;
    t                   = qxx * nx + qyy * ny + offs;  // signed distance from the base curve (P = C(s)+N(s)t)
    real_type const pt  = abs( qxx * ny - qyy * nx );
    G2LIB_DEBUG_MESSAGE(
      "ClothoidList::closest_point_ISO\n"
      "‖P-P₀‖ = {} and {}, |(P-P₀)•T| = {}\n",
      DST,
      hypot( qxx, qyy ),
      pt );
    return pt > TOL_ANGLE * hypot( qxx, qyy ) ? -( icurve + 1 ) : icurve;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  integer ClothoidList::closest_point_ISO(
    real_type const qx,
    real_type const qy,
    real_type &     x,
    real_type &     y,
    real_type &     s,
    real_type &     t,
    real_type &     dst ) const
  { return closest_point_ISO( qx, qy, 0, x, y, s, t, dst ); }

  /*\
   |      _ _     _
   |   __| (_)___| |_ __ _ _ __   ___ ___
   |  / _` | / __| __/ _` | '_ \ / __/ _ \
   | | (_| | \__ \ || (_| | | | | (_|  __/
   |  \__,_|_|___/\__\__,_|_| |_|\___\___|
  \*/

  integer ClothoidList::closest_segment( real_type const qx, real_type const qy ) const
  {
    G2LIB_DEBUG_TICTOC;

    G2LIB_DEBUG_TIC;
    this->build_AABBtree_ISO( 0 );
    G2LIB_DEBUG_TOC;

    G2LIB_DEBUG_MESSAGE( "ClothoidList::closest_segment build_AABBtree_ISO elapsed {}ms\n", tictoc.elapsed_ms() );

    integer   icurve = 0;
    real_type DST    = Utils::Inf<real_type>();

    if ( m_aabb_tree.num_tree_nodes() > G2LIB_AABB_MIN_NODES && intersect_with_AABBtree )
    {
      G2LIB_DEBUG_TIC;
      AABB_SET        candidateList;
      real_type const xy[2]{ qx, qy };
      m_aabb_tree.min_distance_candidates( xy, candidateList );
      G2LIB_DEBUG_TOC;

      G2LIB_DEBUG_MESSAGE(
        "ClothoidList::closest_segment min_distance_candidates elapsed {}ms candidated #{}\n",
        tictoc.elapsed_ms(),
        candidateList.size() );

      Utils::Check( !candidateList.empty(), "ClothoidList::closest_segment no candidate\n" );

      G2LIB_DEBUG_TIC;
      for ( integer const ipos : candidateList )
      {
        Triangle2D const & T   = m_aabb_triangles.at( ipos );
        real_type          dst = T.dist_min( qx, qy );  // distanza approssimata con triangolo
        if ( dst < DST )
        {
          // refine distance
          real_type xx, yy, ss, tt;
          m_clothoid_list.at( T.Icurve() ).closest_point_ISO( qx, qy, 0, xx, yy, ss, tt, dst );
          if ( dst < DST )
          {
            DST    = dst;
            icurve = T.Icurve();
          }
        }
      }
      G2LIB_DEBUG_TOC;
      G2LIB_DEBUG_MESSAGE( "ClothoidList::closest_segment elapsed {}ms\n", tictoc.elapsed_ms() );
    }
    else
    {
      G2LIB_DEBUG_TIC;
      for ( Triangle2D const & T : m_aabb_triangles )
      {
        real_type dst = T.dist_min( qx, qy );  // distanza approssimata con triangolo
        if ( dst < DST )
        {
          // refine distance
          real_type xx, yy, ss, tt;
          m_clothoid_list.at( T.Icurve() ).closest_point_ISO( qx, qy, 0, xx, yy, ss, tt, dst );
          if ( dst < DST )
          {
            DST    = dst;
            icurve = T.Icurve();
          }
        }
      }
      G2LIB_DEBUG_TOC;
      G2LIB_DEBUG_MESSAGE( "ClothoidList::closest_segment elapsed {}ms noAABB\n", tictoc.elapsed_ms() );
    }
    return icurve;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  integer ClothoidList::closest_point_in_range_ISO(
    real_type const qx,
    real_type const qy,
    integer const   icurve_begin,
    integer const   icurve_end,
    real_type &     x,
    real_type &     y,
    real_type &     s,
    real_type &     t,
    real_type &     dst,
    integer &       icurve ) const
  {
    Utils::Check( !m_clothoid_list.empty(), "ClothoidList::closest_point_in_range_ISO, empty list\n" );
    integer const nsegs = this->num_segments();
    if ( nsegs == 1 )
    {  // only 1 segment to check
      icurve            = 0;
      integer const res = m_clothoid_list.front().closest_point_ISO( qx, qy, x, y, s, t, dst );
      s += m_s0[0];
      return res;
    }

    integer ib = icurve_begin % nsegs;  // to avoid infinite loop in case of bad input
    integer ie = icurve_end % nsegs;    // to avoid infinite loop in case of bad input
    if ( ib < 0 ) ib += nsegs;
    if ( ie < 0 ) ie += nsegs;
    Utils::Check( ib >= 0 && ie >= 0, "ClothoidList::closest_point_in_range_ISO, ib = {} ie = {}\n", ib, ie );

    icurve      = ib;
    integer res = m_clothoid_list.at( icurve ).closest_point_ISO( qx, qy, x, y, s, t, dst );
    s += m_s0.at( icurve );

    G2LIB_DEBUG_MESSAGE(
      "ClothoidList::closest_point_in_range_ISO\n"
      "first segment #{} dst = {} res = {}\n",
      icurve,
      dst,
      res );

    if ( ib == ie ) return res;  // only one segment to check

    integer iseg = ib;
    do
    {
      if ( ++iseg >= nsegs ) iseg -= nsegs;  // next segment
      real_type     C_x, C_y, C_s, C_t, C_dst;
      integer const C_res = m_clothoid_list.at( iseg ).closest_point_ISO( qx, qy, C_x, C_y, C_s, C_t, C_dst );
      G2LIB_DEBUG_MESSAGE(
        "ClothoidList::closest_point_in_range_ISO: segment #{} dst = {} res = {}\n",
        iseg,
        C_dst,
        C_res );
      if ( C_dst < dst )
      {
        dst    = C_dst;
        x      = C_x;
        y      = C_y;
        s      = C_s + m_s0[iseg];
        t      = C_t;
        icurve = iseg;
        res    = C_res;
        G2LIB_DEBUG_MESSAGE( "ClothoidList::closest_point_in_range_ISO, new min at s = {}, res = {}\n", s, res );
      }
    } while ( iseg != ie );
    return res;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  integer ClothoidList::closest_point_in_s_range_ISO(
    real_type const qx,
    real_type const qy,
    real_type       s_begin,
    real_type       s_end,
    real_type &     x,
    real_type &     y,
    real_type &     s,
    real_type &     t,
    real_type &     dst,
    integer &       icurve ) const
  {
    Utils::Check( !m_clothoid_list.empty(), "ClothoidList::closest_point_in_s_range_ISO, empty list\n" );
    // put in range
    reduce_abscissa( s_begin, this->length() );
    reduce_abscissa( s_end, this->length() );

    // get initial and final segment (no wrap: on a closed curve s_end = L must stay L, not 0)
    integer       i_begin = find_at_s_no_wrap( s_begin );
    integer       i_end   = find_at_s_no_wrap( s_end );
    integer const nsegs   = static_cast<integer>( m_clothoid_list.size() );
    integer       res     = 0;
    if ( i_begin == i_end && s_begin <= s_end )
    {
      // stesso segmento
      real_type const ss0 = m_s0[i_begin];
      ClothoidCurve   C   = m_clothoid_list[i_begin];  // crea copia
      C.trim( s_begin - ss0, s_end - ss0 );
      res = C.closest_point_ISO( qx, qy, x, y, s, t, dst );
      s += s_begin;
      icurve = i_begin;
    }
    else
    {
      // first segment (trimmed), last segment (trimmed) and, in between, the full segments
      // (when s_end < s_begin the range wraps around the end of the list)
      real_type x1, y1, s1, t1, dst1;

      real_type const ss0 = m_s0[i_begin];
      real_type const ss1 = m_s0[i_end];
      ClothoidCurve   C0  = m_clothoid_list[i_begin];  // crea copia
      ClothoidCurve   C1  = m_clothoid_list[i_end];    // crea copia

      // taglia il segmento (a zero-length part, s on a node, is skipped)
      dst    = Utils::Inf<real_type>();
      icurve = i_begin;
      if ( s_begin - ss0 < C0.length() )
      {
        C0.trim( s_begin - ss0, C0.length() );

        // calcolo closest point
        res = C0.closest_point_ISO( qx, qy, x, y, s, t, dst );
        s += s_begin;
      }

      G2LIB_DEBUG_MESSAGE(
        "ClothoidList::closest_point_in_s_range_ISO: first segment {} dst = {} res = {}\n",
        i_begin,
        dst,
        res );

      if ( s_end - ss1 > 0 )
      {
        C1.trim( 0, s_end - ss1 );
        integer res1 = C1.closest_point_ISO( qx, qy, x1, y1, s1, t1, dst1 );
        s1 += ss1;

        G2LIB_DEBUG_MESSAGE(
          "ClothoidList::closest_point_in_s_range_ISO: last segment {} dst = {} res = {}\n",
          i_end,
          dst1,
          res1 );

        if ( dst1 < dst )
        {
          x      = x1;
          y      = y1;
          s      = s1;
          t      = t1;
          dst    = dst1;
          res    = res1;
          icurve = i_end;
        }
      }

      // ci sono altri segmenti completi? (strictly between first and last one)
      if ( i_end <= i_begin ) i_end += nsegs;
      integer const i_first = i_begin + 1;
      integer const i_last  = i_end - 1;
      if ( i_first <= i_last )
      {
        integer icurve1;
        integer const res1 = this->closest_point_in_range_ISO( qx, qy, i_first, i_last, x1, y1, s1, t1, dst1, icurve1 );
        G2LIB_DEBUG_MESSAGE(
          "ClothoidList::closest_point_in_s_range_ISO: range [{},{}] dst = {} res = {}\n",
          i_first,
          i_last,
          dst1,
          res1 );
        if ( dst1 < dst )
        {
          x      = x1;
          y      = y1;
          s      = s1;
          t      = t1;
          dst    = dst1;
          res    = res1;
          icurve = icurve1;
          G2LIB_DEBUG_MESSAGE( "ClothoidList::closest_point_in_s_range_ISO: new min at s = {}, res = {}\n", s, res );
        }
      }
    }
    return res;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidList::closest_point_by_sample(
    real_type const ds,
    real_type const qx,
    real_type const qy,
    real_type &     X,
    real_type &     Y,
    real_type &     S ) const
  {
    real_type dst = Utils::Inf<real_type>();
    integer   i   = 0;
    for ( ClothoidCurve const & C : m_clothoid_list )
    {
      real_type       xx, yy, ss;
      real_type const dd = C.closest_point_by_sample( ds, qx, qy, xx, yy, ss );
      if ( dd < dst )
      {
        dst = dd;
        X   = xx;
        Y   = yy;
        S   = ss + m_s0[i];
      }
      ++i;
    }
    return dst;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::get_SK( real_type s[], real_type kappa[] ) const
  {
    if ( m_clothoid_list.empty() ) return;  // nothing to export
    auto      ic = m_clothoid_list.begin();
    integer   k  = 0;
    real_type ss = 0;
    while ( ic != m_clothoid_list.end() )
    {
      s[k]     = ss;
      kappa[k] = ic->kappa_begin();
      ss += ic->length();
      ++k;
      ++ic;
    }
    --ic;  // last element
    s[k]     = ss;
    kappa[k] = ic->kappa_end();
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::get_STK( real_type s[], real_type theta[], real_type kappa[] ) const
  {
    if ( m_clothoid_list.empty() ) return;  // nothing to export
    auto      ic = m_clothoid_list.begin();
    integer   k  = 0;
    real_type ss = 0;
    while ( ic != m_clothoid_list.end() )
    {
      s[k]     = ss;
      theta[k] = ic->theta_begin();
      kappa[k] = ic->kappa_begin();
      ss += ic->length();
      ++k;
      ++ic;
    }
    --ic;  // last element
    s[k]     = ss;
    theta[k] = ic->theta_end();
    kappa[k] = ic->kappa_end();
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::get_XY( real_type x[], real_type y[] ) const
  {
    if ( m_clothoid_list.empty() ) return;  // nothing to export
    auto    ic = m_clothoid_list.begin();
    integer k  = 0;
    while ( ic != m_clothoid_list.end() )
    {
      x[k] = ic->x_begin();
      y[k] = ic->y_begin();
      ++k;
      ++ic;
    }
    --ic;
    x[k] = ic->x_end();
    y[k] = ic->y_end();
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::get_delta_theta( real_type delta_theta[] ) const
  {
    if ( m_clothoid_list.empty() ) return;  // nothing to export
    auto    ic = m_clothoid_list.begin();
    integer k  = 0;
    for ( ++ic; ic != m_clothoid_list.end(); ++ic, ++k )
    {
      real_type tmp = ic->theta_begin() - ic[-1].theta_end();
      if ( tmp > Utils::m_pi )
        tmp -= Utils::m_2pi;
      else if ( tmp < -Utils::m_pi )
        tmp += Utils::m_2pi;
      delta_theta[k] = tmp;
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::get_delta_kappa( real_type deltaKappa[] ) const
  {
    if ( m_clothoid_list.empty() ) return;  // nothing to export
    auto    ic = m_clothoid_list.begin();
    integer k  = 0;
    for ( ++ic; ic != m_clothoid_list.end(); ++ic, ++k ) deltaKappa[k] = ic->kappa_begin() - ic[-1].kappa_end();
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  integer ClothoidList::findST1( real_type const x, real_type const y, real_type & s, real_type & t ) const
  {
    Utils::Check( !m_clothoid_list.empty(), "ClothoidList::findST, empty list\n" );
    auto ic = m_clothoid_list.begin();
    auto is = m_s0.begin();

    s = t          = 0;
    integer   ipos = 0;
    integer   iseg = 0;
    real_type S, T;
    bool      ok = ic->findST_ISO( x, y, S, T );
    if ( ok )
    {
      s    = *is + S;
      t    = T;
      iseg = 0;
    }

    for ( ++ic, ++is, ++ipos; ic != m_clothoid_list.end(); ++ic, ++is, ++ipos )
    {
      bool ok1 = ic->findST_ISO( x, y, S, T );
      if ( ok && ok1 ) ok1 = abs( T ) < abs( t );
      if ( ok1 )
      {
        ok   = true;
        s    = *is + S;
        t    = T;
        iseg = ipos;
      }
    }

    return ok ? iseg : -( 1 + iseg );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  integer ClothoidList::findST1(
    integer const   ibegin,
    integer const   iend,
    real_type const x,
    real_type const y,
    real_type &     s,
    real_type &     t ) const
  {
    Utils::Check( !m_clothoid_list.empty(), "ClothoidList::findST, empty list\n" );
    Utils::Check(
      ibegin >= 0 && ibegin <= iend && iend < static_cast<integer>( m_clothoid_list.size() ),
      "ClothoidList::findST( ibegin={}, iend={}, x, y, s, t ) bad range not in [0,{}]\n",
      ibegin,
      iend,
      m_clothoid_list.size() - 1 );
    s = t        = 0;
    integer iseg = 0;
    bool    ok   = false;
    for ( integer k = ibegin; k <= iend; ++k )
    {
      ClothoidCurve const & ck = m_clothoid_list[k];
      real_type             S, T;
      bool                  ok1 = ck.findST_ISO( x, y, S, T );
      if ( ok && ok1 ) ok1 = abs( T ) < abs( t );
      if ( ok1 )
      {
        ok   = true;
        s    = m_s0[k] + S;
        t    = T;
        iseg = k;
      }
    }
    return ok ? iseg : -( 1 + iseg );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::export_table( ostream_type & stream ) const
  {
    stream << "x\ty\ttheta0\tkappa0\tdkappa\tL\n";
    for ( auto const & C : m_clothoid_list )
      fmt::print(
        stream,
        "{}\t{}\t{}\t{}\t{}\t{}\n",
        C.x_begin(),
        C.y_begin(),
        C.theta_begin(),
        C.kappa_begin(),
        C.dkappa(),
        C.length() );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::export_ruby( ostream_type & stream ) const
  {
    stream << "data = {\n";
    for ( auto const & C : m_clothoid_list )
      fmt::print(
        stream,
        "{}\t{}\t{}\t{}\t{}\t{}\n",
        C.x_begin(),
        C.y_begin(),
        C.theta_begin(),
        C.kappa_begin(),
        C.dkappa(),
        C.length() );
    stream << "}\n";
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  //!
  //!  Print on strem the `ClothoidList` object
  //!
  //!  \param stream the output stream
  //!  \param CL     an instance of `ClothoidList` object
  //!  \return the output stream
  //!
  ostream_type & operator<<( ostream_type & stream, ClothoidList const & CL )
  {
    for ( auto const & C : CL.m_clothoid_list ) stream << C << '\n';
    return stream;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  static void save_segment( ostream_type & stream, ClothoidCurve const & c )
  {
    fmt::print(
      stream,
      "{:<24}\t{:<24}\t{:<24}\t{:<24}\n"
      "{:<24}\t{:<24}\t{:<24}\t{:<24}\n",
      //------------------
      fmt::format( "{:.20}", c.x_begin() ),
      fmt::format( "{:.20}", c.y_begin() ),
      fmt::format( "{:.20}", c.theta_begin() ),
      fmt::format( "{:.20}", c.kappa_begin() ),
      //------------------
      fmt::format( "{:.20}", c.x_end() ),
      fmt::format( "{:.20}", c.y_end() ),
      fmt::format( "{:.20}", c.theta_end() ),
      fmt::format( "{:.20}", c.kappa_end() ) );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::save( ostream_type & stream ) const
  {
    auto ic = m_clothoid_list.begin();
    stream << "# x y theta kappa\n";
    for ( integer nseg = 1; ic != m_clothoid_list.end(); ++ic, ++nseg )
    {
      stream << "# segment n." << nseg << '\n';
      save_segment( stream, *ic );
    }
    stream << "# EOF\n";
  }

  static std::optional<std::string> read_data_line( istream_type & stream )
  {
    for ( std::string line; std::getline( stream, line ); )
    {
      auto const first = line.find_first_not_of( " \t\r\n" );
      if ( first == std::string::npos ) continue;

      if ( line[first] == '#' ) continue;

      auto const last = line.find_last_not_of( " \t\r\n" );

      return line.substr( first, last - first + 1 );
    }

    return std::nullopt;
  }

  static std::optional<std::array<real_type, 4>> parse_clothoid_params( std::string_view line )
  {
    std::istringstream iss{ std::string{ line } };

    std::array<real_type, 4> v{};

    if ( !( iss >> v[0] >> v[1] >> v[2] >> v[3] ) ) return std::nullopt;

    iss >> std::ws;

    if ( !iss.eof() ) return std::nullopt;

    return v;
  }

  static std::optional<std::size_t> parse_segment_count( std::string_view line )
  {
    std::size_t count{};

    auto const * first = line.data();
    auto const * last  = first + line.size();

    auto const [ptr, ec] = std::from_chars( first, last, count );

    if ( ec != std::errc{} || ptr != last ) return std::nullopt;

    return count;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  static bool load_segment( istream_type & stream, ClothoidCurve & c, real_type const epsi )
  {
    auto const line0 = read_data_line( stream );
    auto const line1 = read_data_line( stream );

    if ( !line0 || !line1 ) return false;

    auto const p0 = parse_clothoid_params( *line0 );
    auto const p1 = parse_clothoid_params( *line1 );

    if ( !p0 || !p1 ) return false;

    auto const [x0, y0, theta0, kappa0] = *p0;
    auto const [x1, y1, theta1, kappa1] = *p1;

    c.build_G1( x0, y0, theta0, x1, y1, theta1 );

    real_type const err_begin = std::abs( kappa0 - c.kappa_begin() );
    real_type const err_end   = std::abs( kappa1 - c.kappa_end() );
    real_type const max_err   = std::max( err_begin, err_end ) * c.length();

    Utils::Check(
      max_err < epsi,
      "load_segment: curvature tolerance exceeded\n"
      "  tolerance: {}\n"
      "  max error: {}\n"
      "  start: expected {}, got {} (diff: {})\n"
      "  end:   expected {}, got {} (diff: {})",
      epsi,
      max_err,
      kappa0,
      c.kappa_begin(),
      err_begin,
      kappa1,
      c.kappa_end(),
      err_end );

    return true;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidList::load( istream_type & stream, real_type const epsi, bool has_header )
  {
    this->init();

    Utils::Check( stream.good(), "ClothoidList::load: input stream is not valid" );

    std::size_t expected_segment_count = 0;

    if ( has_header )
    {
      auto const type_line = read_data_line( stream );

      Utils::Check( type_line.has_value(), "ClothoidList::load: unexpected end of file while reading file type" );

      std::string_view constexpr expected_type = "CLOTHOID_LIST";

      Utils::Check(
        *type_line == expected_type,
        "ClothoidList::load: invalid file type\n"
        "  expected: '{}'\n"
        "  found:    '{}'",
        expected_type,
        *type_line );

      auto const count_line = read_data_line( stream );

      Utils::Check( count_line.has_value(), "ClothoidList::load: unexpected end of file while reading segment count" );

      auto const count = parse_segment_count( *count_line );

      Utils::Check(
        count.has_value() && *count > 0,
        "ClothoidList::load: invalid segment count\n"
        "  line: '{}'\n"
        "  expected: positive integer",
        *count_line );

      expected_segment_count = *count;
    }

    std::size_t loaded_segment_count = 0;

    while ( !has_header || loaded_segment_count < expected_segment_count )
    {
      ClothoidCurve c{ "ClothoidList::load temporary c" };

      if ( !load_segment( stream, c, epsi ) ) break;

      this->push_back( c );
      ++loaded_segment_count;
    }

    if ( has_header )
    {
      Utils::Check(
        loaded_segment_count == expected_segment_count,
        "ClothoidList::load: segment count mismatch\n"
        "  expected: {}\n"
        "  loaded:   {}\n"
        "  check file integrity",
        expected_segment_count,
        loaded_segment_count );
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  string ClothoidList::info() const
  { return fmt::format( "ClothoidList\n{}\n", *this ); }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void G2solveCLC::save( ostream_type & stream ) const
  {
    stream << "# x y theta kappa\n";
    save_segment( stream, m_S0 );
    save_segment( stream, m_SM );
    save_segment( stream, m_S1 );
    stream << "# EOF\n";
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void G2solve3arc::save( ostream_type & stream ) const
  {
    stream << "# x y theta kappa\n";
    save_segment( stream, m_S0 );
    save_segment( stream, m_SM );
    save_segment( stream, m_S1 );
    stream << "# EOF\n";
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  string ClothoidSplineG2::info() const
  { return fmt::format( "ClothoidSplineG2\n{}\n", *this ); }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

}  // namespace G2lib

// EOF: ClothoidList.cc
