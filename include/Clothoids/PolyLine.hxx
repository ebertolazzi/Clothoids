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
 |      Università  degli Studi di Trento                                   |
 |      email: enrico.bertolazzi@unitn.it                                   |
 |                                                                          |
\*--------------------------------------------------------------------------*/

///
/// file: PolyLine.hxx
///

namespace G2lib
{

  /*\
   |  ____       _       _     _
   | |  _ \ ___ | |_   _| |   (_)_ __   ___
   | | |_) / _ \| | | | | |   | | '_ \ / _ \
   | |  __/ (_) | | |_| | |___| | | | |  __/
   | |_|   \___/|_|\__, |_____|_|_| |_|\___|
   |               |___/
  \*/

  class CircleArc;
  class Biarc;
  class BiarcList;
  class ClothoidCurve;
  class ClothoidList;

  //! Class to manage a collection of straight segment
  class PolyLine : public BaseCurve
  {
    friend class ClothoidList;
    friend class BiarcList;

  private:
    vector<LineSegment> m_polyline_list;
    vector<real_type>   m_s0{ 0 };
    real_type           m_xe{ 0 };
    real_type           m_ye{ 0 };

#ifdef CLOTHOIDS_USE_THREADS
    mutable std::mutex                                          m_last_interval_mutex;
    mutable std::map<std::thread::id, std::shared_ptr<integer>> m_last_interval;
#else
    mutable integer m_last_interval{ 0 };
#endif

    mutable bool      m_aabb_done{ false };
    mutable AABB_TREE m_aabb_tree;

#ifdef CLOTHOIDS_USE_THREADS
    mutable std::mutex m_aabb_mutex;
#endif

    void reset_last_interval()
    {
#ifdef CLOTHOIDS_USE_THREADS
      std::unique_lock<std::mutex> lock( m_last_interval_mutex );
      auto                         id{ std::this_thread::get_id() };
      auto                         it{ m_last_interval.find( id ) };
      if ( it == m_last_interval.end() ) it = m_last_interval.insert( { id, std::make_shared<integer>() } ).first;
      integer & last_interval{ *it->second.get() };
#else
      integer & last_interval = m_last_interval;
#endif
      last_interval = 0;
    }

    //! the end point m_xe, m_ye is the origin used by push_back: keep it in sync
    void sync_end()
    {
      if ( !m_polyline_list.empty() )
      {
        m_xe = m_polyline_list.back().x_end();
        m_ye = m_polyline_list.back().y_end();
      }
    }

  public:
    PolyLine() = delete;

    explicit PolyLine( string_view const name ) : BaseCurve( name ) { this->reset_last_interval(); }

    void setup( GenericContainer const & gc ) override;

    void init();

    void copy( PolyLine const & l );

    PolyLine( PolyLine const & PL ) : BaseCurve( PL.name() )
    {
      this->reset_last_interval();
      this->copy( PL );
    }

    integer find_at_s( real_type & s ) const;

    explicit PolyLine( LineSegment const & LS );
    explicit PolyLine( CircleArc const & C, real_type tol );
    explicit PolyLine( Biarc const & B, real_type tol );
    explicit PolyLine( ClothoidCurve const & B, real_type tol );
    explicit PolyLine( ClothoidList const & B, real_type tol );
    explicit PolyLine( BaseCurve const * pC );

    CurveType type() const override { return CurveType::POLYLINE; }

    PolyLine & operator=( PolyLine const & C )
    {
      this->copy( C );
      return *this;
    }

    LineSegment const & getSegment( integer const n ) const;

    integer num_segments() const { return static_cast<integer>( m_polyline_list.size() ); }

    integer numPoints() const { return static_cast<integer>( m_s0.size() ); }

    void polygon( real_type x[], real_type y[] ) const;
    void init( real_type const x0, real_type const y0 );
    void push_back( real_type const x, real_type const y );
    void push_back( LineSegment const & C );
    void push_back( CircleArc const & C, real_type const tol );
    void push_back( Biarc const & C, real_type const tol );
    void push_back( ClothoidCurve const & C, real_type const tol );
    void push_back( ClothoidList const & L, real_type const tol );

    void build( integer const npts, real_type const x[], real_type const y[] );

    void build( LineSegment const & L );
    void build( CircleArc const & C, real_type tol );
    void build( Biarc const & B, real_type tol );
    void build( ClothoidCurve const & C, real_type tol );
    void build( ClothoidList const & CL, real_type tol );

    void build( PolyLine const & PL ) { *this = PL; }

    static void build( CircleArc const & );
    static void build( ClothoidCurve const & );
    static void build( Biarc const & );
    static void build( BiarcList const & );
    static void build( ClothoidList const & );
    static void build( Dubins const & );
    static void build( Dubins3p const & );

    void bbox( real_type & xmin, real_type & ymin, real_type & xmax, real_type & ymax ) const override;

    void bbox_ISO(
      real_type const /* offs */,
      real_type & /* xmin */,
      real_type & /* ymin */,
      real_type & /* xmax */,
      real_type & /* ymax */
    ) const override;

    /*\
     |  _    _   _____    _                _
     | | |__| |_|_   _| _(_)__ _ _ _  __ _| |___
     | | '_ \ '_ \| || '_| / _` | ' \/ _` | / -_)
     | |_.__/_.__/|_||_| |_\__,_|_||_\__, |_\___|
     |                               |___/
    \*/

    void bb_triangles(
      vector<Triangle2D> & tvec,
      real_type const      max_angle,  // = Utils::m_pi/6, // 30 degree
      real_type const      max_size,   // = 1e100,
      integer const        icurve      // = 0
    ) const override;

    void bb_triangles_ISO(
      real_type const      offs,
      vector<Triangle2D> & tvec,
      real_type const      max_angle,  // = Utils::m_pi/6, // 30 degree
      real_type const      max_size,   // = 1e100,
      integer const        icurve      // = 0
    ) const override;

    void bb_triangles_SAE(
      real_type const      offs,
      vector<Triangle2D> & tvec,
      real_type const      max_angle,  // = Utils::m_pi/6, // 30 degree
      real_type const      max_size,   // = 1e100,
      integer const        icurve      // = 0
    ) const override
    { this->bb_triangles_ISO( -offs, tvec, max_angle, max_size, icurve ); }

    real_type length() const override { return m_s0.back(); }
    real_type length_ISO( real_type const ) const override;

    real_type x_begin() const override { return m_polyline_list.front().x_begin(); }
    real_type y_begin() const override { return m_polyline_list.front().y_begin(); }
    real_type x_end() const override { return m_polyline_list.back().x_end(); }
    real_type y_end() const override { return m_polyline_list.back().y_end(); }

    real_type X( real_type s ) const override
    {
      integer   idx = this->find_at_s( s );
      real_type ss  = m_s0[idx];
      return m_polyline_list[size_t( idx )].X( s - ss );
    }

    real_type X_D( real_type s ) const override
    {
      integer idx = this->find_at_s( s );
      return m_polyline_list.at( size_t( idx ) ).m_c0;
    }

    real_type X_DD( real_type const ) const override { return 0; }
    real_type X_DDD( real_type const ) const override { return 0; }

    real_type Y( real_type s ) const override
    {
      integer   idx = this->find_at_s( s );
      real_type ss  = m_s0[idx];
      return m_polyline_list[size_t( idx )].Y( s - ss );
    }

    real_type Y_D( real_type s ) const override
    {
      integer idx = this->find_at_s( s );
      return m_polyline_list[size_t( idx )].m_s0;
    }

    real_type Y_DD( real_type const ) const override { return 0; }
    real_type Y_DDD( real_type const ) const override { return 0; }

    real_type theta( real_type const s ) const override;
    real_type theta_D( real_type const s ) const override;
    real_type theta_DD( real_type const s ) const override;
    real_type theta_DDD( real_type const s ) const override;

    void eval( real_type s, real_type & x, real_type & y ) const override
    {
      integer   idx = this->find_at_s( s );
      real_type ss  = m_s0[idx];
      m_polyline_list[size_t( idx )].eval( s - ss, x, y );
    }

    void eval_D( real_type s, real_type & x_D, real_type & y_D ) const override
    {
      integer   idx = this->find_at_s( s );
      real_type ss  = m_s0[idx];
      m_polyline_list[size_t( idx )].eval_D( s - ss, x_D, y_D );
    }

    void eval_DD( real_type const, real_type & x_DD, real_type & y_DD ) const override { x_DD = y_DD = 0; }

    void eval_DDD( real_type const, real_type & x_DDD, real_type & y_DDD ) const override { x_DDD = y_DDD = 0; }

    // ---

    void eval_ISO( real_type s, real_type const offs, real_type & x, real_type & y ) const override
    {
      integer   idx{ this->find_at_s( s ) };
      real_type ss{ m_s0[idx] };
      m_polyline_list[size_t( idx )].eval_ISO( s - ss, offs, x, y );
    }

    void eval_ISO_D( real_type s, real_type const offs, real_type & x_D, real_type & y_D ) const override
    {
      integer   idx{ this->find_at_s( s ) };
      real_type ss{ m_s0[idx] };
      m_polyline_list[size_t( idx )].eval_ISO_D( s - ss, offs, x_D, y_D );
    }

    void eval_ISO_DD( real_type const, real_type const, real_type & x_DD, real_type & y_DD ) const override
    { x_DD = y_DD = 0; }

    void eval_ISO_DDD( real_type const, real_type const, real_type & x_DDD, real_type & y_DDD ) const override
    { x_DDD = y_DDD = 0; }

    /*\
     |  _                        __
     | | |_ _ __ __ _ _ __  ___ / _| ___  _ __ _ __ ___
     | | __| '__/ _` | '_ \/ __| |_ / _ \| '__| '_ ` _ \
     | | |_| | | (_| | | | \__ \  _| (_) | |  | | | | | |
     |  \__|_|  \__,_|_| |_|___/_|  \___/|_|  |_| |_| |_|
    \*/

    void translate( real_type const tx, real_type const ty ) override
    {
      m_aabb_done = false;
      for ( auto & il : m_polyline_list ) il.translate( tx, ty );
      if ( m_polyline_list.empty() )
      {
        m_xe += tx;
        m_ye += ty;
      }
      else
      {
        this->sync_end();
      }
    }

    void rotate( real_type const angle, real_type const cx, real_type const cy ) override
    {
      m_aabb_done = false;
      for ( auto & il : m_polyline_list ) il.rotate( angle, cx, cy );
      if ( m_polyline_list.empty() )
      {
        real_type const ca = std::cos( angle );
        real_type const sa = std::sin( angle );
        real_type const dx = m_xe - cx;
        real_type const dy = m_ye - cy;
        m_xe               = cx + ca * dx - sa * dy;
        m_ye               = cy + sa * dx + ca * dy;
      }
      else
      {
        this->sync_end();
      }
    }

    void reverse() override;

    void scale( real_type const sc ) override;

    void change_origin( real_type const newx0, real_type const newy0 ) override;

    void trim( real_type const s_begin, real_type const s_end ) override;

    void trim( real_type const s_begin, real_type const s_end, PolyLine & newPL ) const;

    //!
    //! Compute the point at minimum distance from a point `[x,y]` and the line segment
    //!
    //! \param[in]  x   \f$x\f$-coordinate
    //! \param[in]  y   \f$y\f$-coordinate
    //! \param[out] X   \f$x\f$-coordinate of the closest point
    //! \param[out] Y   \f$y\f$-coordinate of the closest point
    //! \param[out] S   s-param of the closest point
    //! \param[out] T   t-param of the closest point
    //! \param[out] DST the distance point-segment
    //! \return the distance point-segment
    //!
    integer closest_point_ISO(
      real_type const x,
      real_type const y,
      real_type &     X,
      real_type &     Y,
      real_type &     S,
      real_type &     T,
      real_type &     DST ) const override;

    integer closest_point_ISO(
      real_type const /* x    */,
      real_type const /* y    */,
      real_type const /* offs */,
      real_type & /* X    */,
      real_type & /* Y    */,
      real_type & /* S    */,
      real_type & /* T    */,
      real_type & /* DST  */
    ) const override;

    /*\
     |             _ _ _     _
     |    ___ ___ | | (_)___(_) ___  _ __
     |   / __/ _ \| | | / __| |/ _ \| '_ \
     |  | (_| (_) | | | \__ \ | (_) | | | |
     |   \___\___/|_|_|_|___/_|\___/|_| |_|
    \*/

    bool collision( PolyLine const & C ) const;

    bool collision_ISO( real_type const offs, PolyLine const & CL, real_type const offs_CL ) const;

    bool collision( BaseCurve const * pC ) const override;

    bool collision_ISO( real_type const offs, BaseCurve const * pC, real_type const offs_C ) const override;

    /*\
     |   _       _                          _
     |  (_)_ __ | |_ ___ _ __ ___  ___  ___| |_
     |  | | '_ \| __/ _ \ '__/ __|/ _ \/ __| __|
     |  | | | | | ||  __/ |  \__ \  __/ (__| |_
     |  |_|_| |_|\__\___|_|  |___/\___|\___|\__|
    \*/

    //!
    //! Intersect PolyLine with another PolyLine
    //!
    //! \param[in]  pl  other PolyLine
    //! \param[out] ss0 list of the paramter of intersection
    //! \param[out] ss1 list of the paramter of intersection of the other PolyLine
    //!
    void intersect( PolyLine const & pl, vector<real_type> & ss0, vector<real_type> & ss1 ) const;

    //!
    //! Intersect PolyLine with another PolyLine
    //!
    //! \param[in]  pl    other PolyLine
    //! \param[out] ilist list of the intersection (as parameter on the curves)
    //!
    void intersect( PolyLine const & pl, IntersectList & ilist ) const;

    //!
    //! Intersect PolyLine with another PolyLine (not yet available)
    //!
    //! \param[in]  offs    PolyLine offset
    //! \param[in]  pl      other PolyLine
    //! \param[in]  offs_pl Other Poliline offset
    //! \param[out] ilist   list of the intersection (as parameter on the curves)
    //!
    void intersect_ISO( real_type const offs, PolyLine const & pl, real_type const offs_pl, IntersectList & ilist )
      const;

    void intersect( BaseCurve const * pC, IntersectList & ilist ) const override;

    void intersect_ISO( real_type const offs, BaseCurve const * pC, real_type const offs_LS, IntersectList & ilist )
      const override;

    string info() const;

    void info( ostream_type & stream ) const override { stream << info(); }

    friend ostream_type & operator<<( ostream_type & stream, PolyLine const & P );

    void build_AABBtree() const;

#ifdef AUTODIFF_SUPPORT
    [[nodiscard]] autodiff::dual1st X( autodiff::dual1st const & s ) const;
    [[nodiscard]] autodiff::dual1st Y( autodiff::dual1st const & s ) const;
    [[nodiscard]] autodiff::dual1st theta( autodiff::dual1st const & s ) const;

    [[nodiscard]] autodiff::dual2nd X( autodiff::dual2nd const & s ) const;
    [[nodiscard]] autodiff::dual2nd Y( autodiff::dual2nd const & s ) const;
    [[nodiscard]] autodiff::dual2nd theta( autodiff::dual2nd const & s ) const;
#endif

#ifdef CLOTHOIDS_BACK_COMPATIBILITY
#include "PolyLine_compatibility.hxx"
#endif
  };

}  // namespace G2lib

///
/// eof: PolyLine.hxx
///
