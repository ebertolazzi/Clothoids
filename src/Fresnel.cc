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

namespace {
  // File-local tuning constants of the generalized Fresnel moments
  //   X_k(a,b) = int_0^1 t^k cos(a t^2/2 + b t) dt,   Y_k(a,b) = int_0^1 t^k sin(a t^2/2 + b t) dt
  // (see evalXY).
  //
  // |a| <  A_SERIES:  series in a (evalXYaSmall) with its order chosen from |a| (series_order).
  //                   Its terms are of size up to cosh(|a|/2), which bounds the cancellation: a few
  //                   ulps up to |a| ~ 10.
  // |a| >= A_SERIES:  evalXYaLarge, differences of Fresnel integrals expanded around
  //                   ell = b/sqrt(pi*|a|).  Its absolute error grows like eps*max(1,|b|/|a|)^k, so
  //                   for |b| > |a| the interval [0,1] is split instead in N pieces with
  //                   |a|/N^2 <= A_PIECE and the series is used on each piece (evalXYaSplit),
  //                   unless more than N_PIECE_MAX pieces would be needed.
  constexpr double A_SERIES         = 10;
  // Only X_0, Y_0 (nk = 1 and the scalar version, i.e. the clothoid positions): evalXYaLarge is
  // used from |a| >= A_SERIES_X0, faster than the series there (~60-90 ns against ~200-260 ns).  Its error
  // on X_0, Y_0 is a few ulps for |b| <= 40, ~2e-13 for |b| = 1000; X_0, Y_0 then differ from
  // those of nk > 1 by that much for |a| in [A_SERIES_X0, A_SERIES).
  constexpr double A_SERIES_X0      = 1;
  constexpr double A_PIECE          = 4;
  constexpr int    N_PIECE_MAX      = 1024;  // |a| <= 4*1024^2 ~ 4.2e6 (beyond, |b| > |a| is not accurate)
  constexpr int    A_SERIE_SIZE_MAX = 20;                        // max order of the series in a
  constexpr int    NKK_MAX          = 5 + 4 * A_SERIE_SIZE_MAX + 2;  // moments of a = 0 it needs: 87

}

#ifdef __GNUC__
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wshadow"
#endif
#ifdef __clang__
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wshadow"
#pragma clang diagnostic ignored "-Wglobal-constructors"
#endif

// Workaround for Visual Studio
#ifdef min
#undef min
#endif

#ifdef max
#undef max
#endif

#include <cmath>
#include <cfloat>
#include <algorithm>

namespace G2lib
{

  using std::abs;
  using std::max;
  using std::min;

  /*
  // This function calculates the fresnel cosine and sine integrals.
  // Input:
  // y = values for which fresnel integrals have to be evaluated
  //
  // Output:
  // FresnelC = fresnel cosine integral of y
  // FresnelS = fresnel sine integral of y
  //
  // Adapted from:
  // Atlas for computing mathematical functions : an illustrated guide for
  // practitioners, with programs in C and Mathematica / William J. Thompson.
  // New York : Wiley, c1997.
  //
  // Author: Venkata Sivakanth Telasula
  // email: sivakanth.telasula@gmail.com
  // date: August 11, 2005
  */
  static constexpr real_type fn[] = { 0.49999988085884732562,   1.3511177791210715095,   1.3175407836168659241,
                                      1.1861149300293854992,    0.7709627298888346769,   0.4173874338787963957,
                                      0.19044202705272903923,   0.06655998896627697537,  0.022789258616785717418,
                                      0.0040116689358507943804, 0.0012192036851249883877 };

  static constexpr real_type fd[] = { 1.0,
                                      2.7022305772400260215,
                                      4.2059268151438492767,
                                      4.5221882840107715516,
                                      3.7240352281630359588,
                                      2.4589286254678152943,
                                      1.3125491629443702962,
                                      0.5997685720120932908,
                                      0.20907680750378849485,
                                      0.07159621634657901433,
                                      0.012602969513793714191,
                                      0.0038302423512931250065 };

  static constexpr real_type gn[] = { 0.50000014392706344801,    0.032346434925349128728,   0.17619325157863254363,
                                      0.038606273170706486252,   0.023693692309257725361,   0.007092018516845033662,
                                      0.0012492123212412087428,  0.00044023040894778468486, -8.80266827476172521e-6,
                                      -1.4033554916580018648e-8, 2.3509221782155474353e-10 };

  static constexpr real_type gd[] = { 1.0,
                                      2.0646987497019598937,
                                      2.9109311766948031235,
                                      2.6561936751333032911,
                                      2.0195563983177268073,
                                      1.1167891129189363902,
                                      0.57267874755973172715,
                                      0.19408481169593070798,
                                      0.07634808341431248904,
                                      0.011573247407207865977,
                                      0.0044099273693067311209,
                                      -0.00009070958410429993314 };

  /*
  //  #######
  //  #       #####  ######  ####  #    # ###### #
  //  #       #    # #      #      ##   # #      #
  //  #####   #    # #####   ####  # #  # #####  #
  //  #       #####  #           # #  # # #      #
  //  #       #   #  #      #    # #   ## #      #
  //  #       #    # ######  ####  #    # ###### ######
  */

  //!
  //! **Purpose:**
  //!
  //! Compute Fresnel integrals C(x) and S(x)
  //!
  //! \f[
  //!   S(x) = \int_0^x \sin t^2 \,\mathrm{d} t, \qquad
  //!   C(x) = \int_0^x \cos t^2 \,\mathrm{d} t
  //! \f]
  //!
  //! **Example:**
  //!
  //! | \f$ x \f$ | \f$ C(x) \f$  |  \f$ S(x) \f$ |
  //! | :-------: | :-----------: | :-----------: |
  //! | 0.0       | 0.00000000    |  0.00000000   |
  //! | 0.5       | 0.49234423    |  0.06473243   |
  //! | 1.0       | 0.77989340    |  0.43825915   |
  //! | 1.5       | 0.44526118    |  0.69750496   |
  //! | 2.0       | 0.48825341    |  0.34341568   |
  //! | 2.5       | 0.45741301    |  0.61918176   |
  //!
  //! **Adapted from:**
  //!
  //! - *William J. Thompson*, Atlas for computing mathematical functions :
  //!   an illustrated guide for practitioners, with programs in C and Mathematica,
  //!   Wiley, 1997.
  //!
  //! **Author:**
  //!
  //! - *Venkata Sivakanth Telasula*,
  //!   email: sivakanth.telasula@gmail.com,
  //!   date: August 11, 2005
  //!
  //! \param[in]  y Argument of \f$C(y)\f$ and \f$S(y)\f$
  //! \param[out] C \f$C(x)\f$
  //! \param[out] S \f$S(x)\f$
  //!
  void FresnelCS( real_type y, real_type & C, real_type & S )
  {
    constexpr real_type eps = 1E-15;
    real_type const     x   = y > 0 ? y : -y;

    // f, g < 1/(pi x) < 1e-150: C = S = 1/2 to working precision (x*x would overflow beyond 1e154)
    if ( x > 1e150 )
    {
      C = S = y > 0 ? 0.5 : -0.5;
      return;
    }

    if ( x < 1.0 )
    {
      real_type term;

      real_type const s = Utils::m_pi_2 * ( x * x );
      real_type const t = -s * s;

      // Cosine integral series
      real_type twofn   = 0;
      real_type fact    = 1;
      real_type denterm = 1;
      real_type numterm = 1;
      real_type sum     = 1;
      do
      {
        twofn += 2.0;
        fact *= twofn * ( twofn - 1.0 );
        denterm += 4.0;
        numterm *= t;
        term = numterm / ( fact * denterm );
        sum += term;
      } while ( abs( term ) > eps * abs( sum ) );

      C = x * sum;

      // Sine integral series
      twofn   = 1.0;
      fact    = 1.0;
      denterm = 3.0;
      numterm = 1.0;
      sum     = 1.0 / 3.0;
      do
      {
        twofn += 2.0;
        fact *= twofn * ( twofn - 1.0 );
        denterm += 4.0;
        numterm *= t;
        term = numterm / ( fact * denterm );
        sum += term;
      } while ( abs( term ) > eps * abs( sum ) );

      S = Utils::m_pi_2 * sum * ( x * x * x );
    }
    else if ( x < 6.0 )
    {
      // Rational approximation for f
      real_type sumn = 0.0;
      real_type sumd = fd[11];
      for ( integer k = 10; k >= 0; --k )
      {
        sumn = fn[k] + x * sumn;
        sumd = fd[k] + x * sumd;
      }
      real_type const f = sumn / sumd;

      // Rational approximation for g
      sumn = 0.0;
      sumd = gd[11];
      for ( integer k = 10; k >= 0; --k )
      {
        sumn = gn[k] + x * sumn;
        sumd = gd[k] + x * sumd;
      }
      real_type const g    = sumn / sumd;
      real_type const U    = Utils::m_pi_2 * ( x * x );
      real_type const SinU = sin( U );
      real_type const CosU = cos( U );
      C                    = 0.5 + f * SinU - g * CosU;
      S                    = 0.5 - f * CosU - g * SinU;
    }
    else
    {
      real_type absterm;

      // x >= 6; asymptotic expansions for  f  and  g

      real_type const s = Utils::m_pi * ( x * x );
      real_type const t = -1 / ( s * s );

      // Expansion for f
      real_type       numterm = -1;
      real_type       term    = 1;
      real_type       sum     = 1;
      real_type       oldterm = 1;
      real_type const eps10   = 0.1 * eps;

      do
      {
        numterm += 4.0;
        term *= numterm * ( numterm - 2.0 ) * t;
        sum += term;
        absterm = abs( term );
        Utils::Check(
          oldterm >= absterm,
          "In FresnelCS f not converged to eps, x = {} oldterm = {} absterm = {}\n",
          x,
          oldterm,
          absterm );
        oldterm = absterm;
      } while ( absterm > eps10 * abs( sum ) );

      real_type const f = sum / ( Utils::m_pi * x );

      //  Expansion for  g
      numterm = -1;
      term    = 1;
      sum     = 1;
      oldterm = 1;

      do
      {
        numterm += 4.0;
        term *= numterm * ( numterm + 2.0 ) * t;
        sum += term;
        absterm = abs( term );
        Utils::Check(
          oldterm >= absterm,
          "In FresnelCS g not converged to eps, x = {} oldterm = {} absterm = {}\n",
          x,
          oldterm,
          absterm );
        oldterm = absterm;
      } while ( absterm > eps10 * abs( sum ) );

      real_type g          = Utils::m_pi * x;
      g                    = sum / ( g * g * x );
      real_type const U    = Utils::m_pi_2 * ( x * x );
      real_type const SinU = sin( U );
      real_type const CosU = cos( U );
      C                    = 0.5 + f * SinU - g * CosU;
      S                    = 0.5 - f * CosU - g * SinU;
    }
    if ( y < 0 )
    {
      C = -C;
      S = -S;
    }
  }

  // -------------------------------------------------------------------------
  // -------------------------------------------------------------------------

  void FresnelCS( integer const nk, real_type const t, real_type C[], real_type S[] )
  {
    // livello base: C[0], S[0]
    FresnelCS( t, C[0], S[0] );
    if ( nk == 1 ) return;

    // precompute fattori trigonometrici e potenze di t
    real_type const tt = Utils::m_pi_2 * ( t * t );
    real_type const ss = sin( tt );
    real_type const cc = cos( tt );

    // livello 1
    C[1] = ss * Utils::m_1_pi;
    S[1] = ( 1 - cc ) * Utils::m_1_pi;
    if ( nk == 2 ) return;

    // livelli successivi (ricorrenza generale)
    real_type tk1 = 1;
    for ( integer k = 2; k < nk; ++k )
    {
      tk1 *= t;
      C[k] = Utils::m_1_pi * ( ( tk1 * ss ) - ( k - 1 ) * S[k - 2] );
      S[k] = Utils::m_1_pi * ( ( k - 1 ) * C[k - 2] - ( tk1 * cc ) );
    }
  }

  // -------------------------------------------------------------------------
  // -------------------------------------------------------------------------

  // -------------------------------------------------------------------------
  // nk max 5

  static void evalXYaLarge( integer const nk, real_type const a, real_type const b, real_type X[], real_type Y[] )
  {
    Utils::Check( nk <= 5 && nk > 0, "In evalXYaLarge first argument nk must be in 1..5, nk {}\n", nk );

    real_type const s    = static_cast<real_type>( a > 0 ? +1 : -1 );
    real_type const absa = abs( a );
    real_type const z    = m_1_sqrt_pi * sqrt( absa );
    real_type const ell  = s * b * m_1_sqrt_pi / sqrt( absa );
    real_type const g    = -0.5 * s * b * ( b / absa );  // not (b*b)/absa: b*b may overflow
    real_type       cg   = cos( g ) / z;
    real_type       sg   = sin( g ) / z;

    real_type Cl[5], Sl[5], Cz[5], Sz[5];

    FresnelCS( nk, ell, Cl, Sl );
    FresnelCS( nk, ell + z, Cz, Sz );

    real_type const dC0 = Cz[0] - Cl[0];
    real_type const dS0 = Sz[0] - Sl[0];
    X[0]                = cg * dC0 - s * sg * dS0;
    Y[0]                = sg * dC0 + s * cg * dS0;

    if ( nk <= 1 ) return;
    cg /= z;
    sg /= z;
    real_type const dC1 = Cz[1] - Cl[1];
    real_type const dS1 = Sz[1] - Sl[1];
    real_type       DC  = dC1 - ell * dC0;
    real_type       DS  = dS1 - ell * dS0;
    X[1]                = cg * DC - s * sg * DS;
    Y[1]                = sg * DC + s * cg * DS;

    if ( nk <= 2 ) return;
    real_type const dC2 = Cz[2] - Cl[2];
    real_type const dS2 = Sz[2] - Sl[2];
    DC                  = dC2 + ell * ( ell * dC0 - 2 * dC1 );
    DS                  = dS2 + ell * ( ell * dS0 - 2 * dS1 );
    cg /= z;
    sg /= z;
    X[2] = cg * DC - s * sg * DS;
    Y[2] = sg * DC + s * cg * DS;

    if ( nk <= 3 ) return;
    real_type const dC3 = Cz[3] - Cl[3];
    real_type const dS3 = Sz[3] - Sl[3];
    DC                  = dC3 + ell * ( -3 * dC2 + ell * ( 3 * dC1 - ell * dC0 ) );
    DS                  = dS3 + ell * ( -3 * dS2 + ell * ( 3 * dS1 - ell * dS0 ) );

    cg /= z;
    sg /= z;
    X[3] = cg * DC - s * sg * DS;
    Y[3] = sg * DC + s * cg * DS;

    if ( nk <= 4 ) return;
    real_type const dC4 = Cz[4] - Cl[4];
    real_type const dS4 = Sz[4] - Sl[4];
    DC                  = dC4 + ell * ( -4 * dC3 + ell * ( 6 * dC2 + ell * ( -4 * dC1 + ell * dC0 ) ) );
    DS                  = dS4 + ell * ( -4 * dS3 + ell * ( 6 * dS2 + ell * ( -4 * dS1 + ell * dS0 ) ) );

    cg /= z;
    sg /= z;
    X[4] = cg * DC - s * sg * DS;
    Y[4] = sg * DC + s * cg * DS;
  }

  // -------------------------------------------------------------------------
  // -------------------------------------------------------------------------

  static real_type LommelReduced( real_type const mu, real_type const nu, real_type const b )
  {
    real_type tmp = 1 / ( ( mu + nu + 1 ) * ( mu - nu + 1 ) );
    real_type res = tmp;
    for ( integer n = 1; n <= 100; ++n )
    {
      tmp *= ( -b / ( 2 * n + mu - nu + 1 ) ) * ( b / ( 2 * n + mu + nu + 1 ) );
      res += tmp;
      // evalXYazero calls this only with mu >= nk-1/2 > |b|: the terms decrease in modulus and
      // alternate in sign, so the neglected tail is below |tmp|
      if ( abs( tmp ) < abs( res ) * 1e-17 ) break;
    }
    return res;
  }

  // -------------------------------------------------------------------------
  // -------------------------------------------------------------------------

  // 1/j, j = 0..NKK_MAX-1 (entry 0 unused)
  struct InvIntTable
  {
    real_type v[NKK_MAX];
    constexpr InvIntTable() : v{}
    {
      for ( integer j = 1; j < NKK_MAX; ++j ) v[j] = 1 / static_cast<real_type>( j );
    }
    constexpr real_type operator[]( integer j ) const { return v[j]; }
  };
  static constexpr InvIntTable inv_int{};

  // -------------------------------------------------------------------------

  static void evalXYazero( integer const nk, real_type const b, real_type X[], real_type Y[] )
  {
    real_type const sb = sin( b );
    real_type const cb = cos( b );
    real_type const b2 = b * b;
    if ( abs( b ) < 1e-3 )
    {
      X[0] = 1 - ( b2 / 6 ) * ( 1 - ( b2 / 20 ) * ( 1 - ( b2 / 42 ) ) );
      Y[0] = ( b / 2 ) * ( 1 - ( b2 / 12 ) * ( 1 - ( b2 / 30 ) ) );
    }
    else
    {
      // (1-cos b)/b = 2 sin(b/2)^2/b: 1-cb would carry the rounding error of cb, ~eps/|b| relative
      real_type const s2 = sin( b / 2 );
      X[0]               = sb / b;
      Y[0]               = 2 * s2 * s2 / b;
    }
    // Forward recurrence  X_k = (sin b - k Y_{k-1})/b,  Y_k = (k X_{k-1} - cos b)/b:
    //   the error is multiplied by k/|b| at each step, stable for k <= |b|.
    // Backward recurrence X_{k-1} = (b Y_k + cos b)/k,  Y_{k-1} = (sin b - b X_k)/k:
    //   the error is multiplied by |b|/k, stable for k > |b|.  It starts from X_{nk-1}, Y_{nk-1}
    //   given by the Lommel series, which converges fast because mu = nk-1/2 > |b|.
    // The switch depends on |b|, not on b (for b < 0 the Lommel series was used for every k).
    real_type const ab = abs( b );
    integer         m;  // forward for 1 <= k < m, backward for m <= k < nk
    if ( !( ab < static_cast<real_type>( nk - 1 ) ) )
      m = nk;  // forward recurrence stable for every k < nk (also catches NaN)
    else
      m = static_cast<integer>( floor( ab ) ) + 1;  // 1 <= m <= nk-1 and k < m implies k <= |b|
    // reciprocals instead of divisions: the recurrences are a chain of dependent operations
    real_type const ib{ 1 / b };
    for ( integer k = 1; k < m; ++k )
    {
      X[k] = ( sb - k * Y[k - 1] ) * ib;
      Y[k] = ( k * X[k - 1] - cb ) * ib;
    }
    if ( m < nk )
    {
      integer const   k   = nk - 1;
      real_type const A   = b * sb;
      real_type const D   = sb - b * cb;
      real_type const B   = b * D;
      real_type const C   = -b2 * sb;
      real_type const rLa = LommelReduced( k + 0.5, 1.5, b );
      real_type const rLb = LommelReduced( k + 1.5, 0.5, b );
      real_type const rLc = LommelReduced( k + 1.5, 1.5, b );
      real_type const rLd = LommelReduced( k + 0.5, 0.5, b );
      X[k]                = ( k * A * rLa + B * rLb + cb ) / ( 1 + k );
      Y[k]                = ( C * rLc + sb ) / ( 2 + k ) + D * rLd;
      for ( integer j = k; j > m; --j )
      {
        X[j - 1] = ( b * Y[j] + cb ) * inv_int[j];
        Y[j - 1] = ( sb - b * X[j] ) * inv_int[j];
      }
    }
  }

  // -------------------------------------------------------------------------
  // -------------------------------------------------------------------------

  static void evalXYaSmall(
    integer const   nk,
    real_type const a,
    real_type const b,
    integer const   p,
    real_type       X[],
    real_type       Y[] )
  {
    integer const nkk = nk + 4 * p + 2;
    real_type     X0[NKK_MAX], Y0[NKK_MAX];

    Utils::Check(
      nk > 0 && nk <= 5 && p > 0 && nkk <= NKK_MAX,
      "In evalXYaSmall (nk,p) = ({},{})\n"
      "nk + 4*p + 2 = {} must be at most {}\n",
      nk,
      p,
      nkk,
      NKK_MAX );

    evalXYazero( nkk, b, X0, Y0 );

    for ( integer j = 0; j < nk; ++j )
    {
      X[j] = X0[j] - ( a / 2 ) * Y0[j + 2];
      Y[j] = Y0[j] + ( a / 2 ) * X0[j + 2];
    }

    real_type       t  = 1;
    // cos/sin(a t^2/2 + b t) expanded in a: the term n carries (-1)^n (a/2)^(2n)/(2n)! with the
    // moments of index 4n+j, and (-1)^n (a/2)^(2n+1)/(2n+1)! = t * a/(4n+2) with those of index 4n+j+2
    real_type const aa = -a * a / 4;
    for ( integer n = 1; n <= p; ++n )
    {
      t *= aa / ( 2 * n * ( 2 * n - 1 ) );
      real_type const bf = a / ( 4 * n + 2 );
      for ( integer j = 0; j < nk; ++j )
      {
        integer const jj = 4 * n + j;
        X[j] += t * ( X0[jj] - bf * Y0[jj + 2] );
        Y[j] += t * ( Y0[jj] + bf * X0[jj + 2] );
      }
    }
  }

  // -------------------------------------------------------------------------
  // -------------------------------------------------------------------------

  //
  // Order p of the series in a: the first neglected term is bounded by (|a|/2)^(2p+2)/(2p+2)! times
  // a moment of index >= 4p+4, which is at most 1/(4p+5); stop when it is below 1e-17.
  //
  static integer series_order( real_type const absa )
  {
    real_type const h2{ absa * absa / 4 };
    real_type       term{ h2 * h2 / 24 };  // (|a|/2)^4/4!, p = 1
    integer         p{ 1 };
    while ( term > 1e-17 * ( 4 * p + 5 ) && p < A_SERIE_SIZE_MAX )
    {
      ++p;
      term *= h2 / ( ( 2 * p + 1 ) * ( 2 * p + 2 ) );
    }
    return p;
  }

  // -------------------------------------------------------------------------
  //
  // [0,1] split in N pieces [j h, (j+1) h], h = 1/N.  With t = j h + h u:
  //   a t^2/2 + b t = c_j + b_j u + a_j u^2/2,   a_j = a h^2,  b_j = (a t_j + b) h,  c_j = t_j (a t_j/2 + b)
  //   t^k dt = h sum_m binom(k,m) t_j^(k-m) h^m u^m du
  // so every piece needs the moments of (a_j, b_j), |a_j| <= A_PIECE, from the series in a.
  // The weights t_j^(k-m) h^m are positive and sum to at most 2^k: no cancellation is introduced.
  //
  static void evalXYaSplit(
    integer const   nk,
    real_type const a,
    real_type const b,
    integer const   N,
    real_type       X[],
    real_type       Y[] )
  {
    static constexpr real_type binom[5][5]{
      { 1, 0, 0, 0, 0 }, { 1, 1, 0, 0, 0 }, { 1, 2, 1, 0, 0 }, { 1, 3, 3, 1, 0 }, { 1, 4, 6, 4, 1 } };

    real_type const h{ 1 / static_cast<real_type>( N ) };
    real_type const aj{ a * h * h };
    integer const   p{ series_order( abs( aj ) ) };

    std::fill_n( X, nk, real_type( 0 ) );
    std::fill_n( Y, nk, real_type( 0 ) );

    for ( integer j = 0; j < N; ++j )
    {
      real_type const tj{ j * h };
      real_type const bj{ ( a * tj + b ) * h };
      real_type const cj{ tj * ( a * tj / 2 + b ) };
      real_type       Xj[5], Yj[5];
      evalXYaSmall( nk, aj, bj, p, Xj, Yj );

      real_type const cc{ cos( cj ) };
      real_type const sc{ sin( cj ) };
      real_type       Zr[5], Zi[5], tp[5];
      real_type       hm{ h };  // h^(m+1)
      tp[0] = 1;
      for ( integer m = 0; m < nk; ++m )
      {
        Zr[m] = ( Xj[m] * cc - Yj[m] * sc ) * hm;
        Zi[m] = ( Xj[m] * sc + Yj[m] * cc ) * hm;
        hm *= h;
        if ( m > 0 ) tp[m] = tp[m - 1] * tj;
      }
      for ( integer k = 0; k < nk; ++k )
      {
        real_type sx{ 0 }, sy{ 0 };
        for ( integer m = 0; m <= k; ++m )
        {
          real_type const w{ binom[k][m] * tp[k - m] };
          sx += w * Zr[m];
          sy += w * Zi[m];
        }
        X[k] += sx;
        Y[k] += sy;
      }
    }
  }

  // -------------------------------------------------------------------------
  //
  // X_k(a,b), Y_k(a,b), k = 0..nk-1.  The same choice for every nk except the series threshold,
  // A_SERIES_X0 for nk = 1 (scalar version included) and A_SERIES for nk > 1.
  //
  static void evalXY( integer const nk, real_type const a, real_type const b, real_type X[], real_type Y[] )
  {
    Utils::Check( nk > 0 && nk <= 5, "nk = {} must be in 1..5\n", nk );
    real_type const absa{ abs( a ) };
    if ( absa < ( nk == 1 ? A_SERIES_X0 : A_SERIES ) )
      evalXYaSmall( nk, a, b, series_order( absa ), X, Y );
    else if ( absa >= A_SERIES && abs( b ) > absa && absa <= A_PIECE * N_PIECE_MAX * N_PIECE_MAX )
      evalXYaSplit( nk, a, b, static_cast<integer>( ceil( sqrt( absa / A_PIECE ) ) ), X, Y );
    else
      evalXYaLarge( nk, a, b, X, Y );  // also for NaN
  }

  // -------------------------------------------------------------------------
  // -------------------------------------------------------------------------

  void GeneralizedFresnelCS(
    real_type const a,
    real_type const b,
    real_type const c,
    real_type &     intC,
    real_type &     intS )
  {
    real_type xx, yy;
    evalXY( 1, a, b, &xx, &yy );

    real_type const cosc = cos( c );
    real_type const sinc = sin( c );

    intC = xx * cosc - yy * sinc;
    intS = xx * sinc + yy * cosc;
  }

  // -------------------------------------------------------------------------
  // -------------------------------------------------------------------------

  void GeneralizedFresnelCS(
    integer const   nk,
    real_type const a,
    real_type const b,
    real_type const c,
    real_type       intC[],
    real_type       intS[] )
  {
    evalXY( nk, a, b, intC, intS );

    real_type const cosc = cos( c );
    real_type const sinc = sin( c );

    for ( integer k = 0; k < nk; ++k )
    {
      real_type const xx = intC[k];
      real_type const yy = intS[k];
      intC[k]            = xx * cosc - yy * sinc;
      intS[k]            = xx * sinc + yy * cosc;
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidData::tg_x_DD( real_type const s ) const
  {
    real_type const th    = theta( s );
    real_type const th_D  = theta_D( s );
    real_type const th_DD = theta_DD( s );
    real_type const S     = sin( th );
    real_type const C     = cos( th );
    return -C * th_D * th_D - S * th_DD;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidData::tg_y_DD( real_type const s ) const
  {
    real_type const th    = theta( s );
    real_type const th_D  = theta_D( s );
    real_type const th_DD = theta_DD( s );
    real_type const S     = sin( th );
    real_type const C     = cos( th );
    return -S * th_D * th_D + C * th_DD;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidData::tg_x_DDD( real_type const s ) const
  {
    real_type const th    = theta( s );
    real_type const th_D  = theta_D( s );
    real_type const th_DD = theta_DD( s );
    real_type const S     = sin( th );
    real_type const C     = cos( th );
    real_type const th_D2 = th_D * th_D;
    // d^3/ds^3 cos(th) = S th'^3 - 3 C th' th'' - S th'''   (th''' = 0 for a clothoid)
    return th_D * ( S * th_D2 - 3 * C * th_DD );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidData::tg_y_DDD( real_type const s ) const
  {
    real_type const th    = theta( s );
    real_type const th_D  = theta_D( s );
    real_type const th_DD = theta_DD( s );
    real_type const S     = sin( th );
    real_type const C     = cos( th );
    real_type const th_D2 = th_D * th_D;
    // d^3/ds^3 sin(th) = -C th'^3 - 3 S th' th'' + C th'''   (th''' = 0 for a clothoid)
    return -th_D * ( C * th_D2 + 3 * S * th_DD );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidData::tg_D( real_type const s, real_type & tx_D, real_type & ty_D ) const
  {
    real_type const th   = theta( s );
    real_type const th_D = theta_D( s );
    tx_D                 = -sin( th ) * th_D;
    ty_D                 = cos( th ) * th_D;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidData::tg_DD( real_type const s, real_type & tx_DD, real_type & ty_DD ) const
  {
    real_type const th    = theta( s );
    real_type const th_D  = theta_D( s );
    real_type const th_DD = theta_DD( s );
    real_type const S     = sin( th );
    real_type const C     = cos( th );
    tx_DD                 = -C * th_D * th_D - S * th_DD;
    ty_DD                 = -S * th_D * th_D + C * th_DD;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidData::tg_DDD( real_type const s, real_type & tx_DDD, real_type & ty_DDD ) const
  {
    real_type const th    = theta( s );
    real_type const th_D  = theta_D( s );
    real_type const th_DD = theta_DD( s );
    real_type const S     = sin( th );
    real_type const C     = cos( th );
    real_type const th_D2 = th_D * th_D;
    tx_DDD                = th_D * ( S * th_D2 - 3 * C * th_DD );
    ty_DDD                = -th_D * ( C * th_D2 + 3 * S * th_DD );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidData::X( real_type const s ) const
  {
    real_type C, S;
    GeneralizedFresnelCS( m_dk * s * s, m_kappa0 * s, m_theta0, C, S );
    return m_x0 + s * C;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidData::Y( real_type const s ) const
  {
    real_type C, S;
    GeneralizedFresnelCS( m_dk * s * s, m_kappa0 * s, m_theta0, C, S );
    return m_y0 + s * S;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidData::X_DD( real_type const s ) const
  {
    real_type const sdk     = s * m_dk;
    real_type const theta   = m_theta0 + s * ( m_kappa0 + 0.5 * sdk );
    real_type const theta_D = m_kappa0 + sdk;
    return -sin( theta ) * theta_D;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidData::Y_DD( real_type const s ) const
  {
    real_type const sdk     = s * m_dk;
    real_type const theta   = m_theta0 + s * ( m_kappa0 + 0.5 * sdk );
    real_type const theta_D = m_kappa0 + sdk;
    return cos( theta ) * theta_D;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidData::X_DDD( real_type const s ) const
  {
    real_type const sdk     = s * m_dk;
    real_type const theta   = m_theta0 + s * ( m_kappa0 + 0.5 * sdk );
    real_type const theta_D = m_kappa0 + sdk;
    return -cos( theta ) * theta_D * theta_D - sin( theta ) * m_dk;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidData::Y_DDD( real_type const s ) const
  {
    real_type const sdk     = s * m_dk;
    real_type const theta   = m_theta0 + s * ( m_kappa0 + 0.5 * sdk );
    real_type const theta_D = m_kappa0 + sdk;
    return -sin( theta ) * theta_D * theta_D + cos( theta ) * m_dk;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidData::evaluate( real_type const s, real_type & theta, real_type & kappa, real_type & x, real_type & y )
    const
  {
    real_type       C, S;
    real_type const sdk = s * m_dk;
    GeneralizedFresnelCS( sdk * s, m_kappa0 * s, m_theta0, C, S );
    x     = m_x0 + s * C;
    y     = m_y0 + s * S;
    theta = m_theta0 + s * ( m_kappa0 + 0.5 * sdk );
    kappa = m_kappa0 + sdk;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidData::eval( real_type const s, real_type & x, real_type & y ) const
  {
    real_type       C, S;
    real_type const sdk = s * m_dk;
    GeneralizedFresnelCS( sdk * s, m_kappa0 * s, m_theta0, C, S );
    x = m_x0 + s * C;
    y = m_y0 + s * S;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidData::eval_D( real_type const s, real_type & x_D, real_type & y_D ) const
  {
    real_type const sdk   = s * m_dk;
    real_type const theta = m_theta0 + s * ( m_kappa0 + 0.5 * sdk );
    x_D                   = cos( theta );
    y_D                   = sin( theta );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidData::eval_DD( real_type const s, real_type & x_DD, real_type & y_DD ) const
  {
    real_type const sdk     = s * m_dk;
    real_type const theta   = m_theta0 + s * ( m_kappa0 + 0.5 * sdk );
    real_type const theta_D = m_kappa0 + sdk;
    x_DD                    = -sin( theta ) * theta_D;
    y_DD                    = cos( theta ) * theta_D;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidData::eval_DDD( real_type const s, real_type & x_DDD, real_type & y_DDD ) const
  {
    real_type const sdk     = s * m_dk;
    real_type const theta   = m_theta0 + s * ( m_kappa0 + 0.5 * sdk );
    real_type const theta_D = m_kappa0 + sdk;
    real_type const C       = cos( theta );
    real_type const S       = sin( theta );
    real_type const th2     = theta_D * theta_D;
    x_DDD                   = -C * th2 - S * m_dk;
    y_DDD                   = -S * th2 + C * m_dk;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidData::eval_ISO( real_type const s, real_type const offs, real_type & x, real_type & y ) const
  {
    real_type       C, S;
    real_type const sdk = s * m_dk;
    GeneralizedFresnelCS( sdk * s, m_kappa0 * s, m_theta0, C, S );
    real_type const theta = m_theta0 + s * ( m_kappa0 + 0.5 * sdk );
    real_type const tx    = cos( theta );
    real_type const ty    = sin( theta );
    real_type const nx    = -ty;
    real_type const ny    = tx;
    x                     = m_x0 + s * C + offs * nx;
    y                     = m_y0 + s * S + offs * ny;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidData::eval_ISO_D( real_type const s, real_type const offs, real_type & x_D, real_type & y_D ) const
  {
    real_type const sdk     = s * m_dk;
    real_type const theta   = m_theta0 + s * ( m_kappa0 + 0.5 * sdk );
    real_type const theta_D = m_kappa0 + sdk;
    real_type const scale   = 1 - offs * theta_D;
    x_D                     = cos( theta ) * scale;
    y_D                     = sin( theta ) * scale;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidData::eval_ISO_DD( real_type const s, real_type const offs, real_type & x_DD, real_type & y_DD ) const
  {
    real_type const sdk     = s * m_dk;
    real_type const theta   = m_theta0 + s * ( m_kappa0 + 0.5 * sdk );
    real_type const theta_D = m_kappa0 + sdk;
    real_type const C       = cos( theta );
    real_type const S       = sin( theta );
    real_type const tmp1    = theta_D * ( 1 - theta_D * offs );
    real_type const tmp2    = -offs * m_dk;
    x_DD                    = -tmp1 * S + C * tmp2;
    y_DD                    = tmp1 * C + S * tmp2;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidData::eval_ISO_DDD( real_type const s, real_type const offs, real_type & x_DDD, real_type & y_DDD ) const
  {
    real_type const sdk     = s * m_dk;
    real_type const theta   = m_theta0 + s * ( m_kappa0 + 0.5 * sdk );
    real_type const theta_D = m_kappa0 + sdk;
    real_type const C       = cos( theta );
    real_type const S       = sin( theta );
    real_type const tmp0    = -theta_D * offs;
    real_type const tmp1    = -theta_D * theta_D * ( 1 + tmp0 );
    real_type const tmp2    = m_dk * ( 1 + 3 * tmp0 );
    x_DDD                   = tmp1 * C - tmp2 * S;
    y_DDD                   = tmp1 * S + tmp2 * C;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidData::Pinfinity( real_type & x, real_type & y, bool const plus ) const
  {
    real_type theta, tmp;
    this->evaluate( -m_kappa0 / m_dk, theta, tmp, x, y );
    real_type const Ct = cos( theta );
    real_type const St = sin( theta );
    tmp                = 0.5 * sqrt( Utils::m_pi / abs( m_dk ) );
    if ( !plus ) tmp = -tmp;
    if ( m_dk > 0 )
    {
      x += tmp * ( Ct - St );
      y += tmp * ( St + Ct );
    }
    else
    {
      x += tmp * ( Ct + St );
      y += tmp * ( St - Ct );
    }
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidData::reverse( real_type const L )
  {
    real_type C, S;
    GeneralizedFresnelCS( m_dk * L * L, m_kappa0 * L, m_theta0, C, S );
    m_x0 += L * C;
    m_y0 += L * S;
    m_theta0 += L * ( m_kappa0 + 0.5 * L * m_dk );
    m_kappa0 += L * m_dk;
    m_theta0 += Utils::m_pi;
    while ( m_theta0 > Utils::m_pi ) m_theta0 -= Utils::m_2pi;
    while ( m_theta0 < -Utils::m_pi ) m_theta0 += Utils::m_2pi;
    m_kappa0 = -m_kappa0;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidData::reverse( real_type const L, ClothoidData & out ) const
  {
    this->evaluate( L, out.m_theta0, out.m_kappa0, out.m_x0, out.m_y0 );
    out.m_theta0 += Utils::m_pi;
    out.m_kappa0 = -( out.m_kappa0 );
    out.m_dk     = m_dk;
    while ( out.m_theta0 > Utils::m_pi ) out.m_theta0 -= Utils::m_2pi;
    while ( out.m_theta0 < -Utils::m_pi ) out.m_theta0 += Utils::m_2pi;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidData::rotate( real_type const angle, real_type const cx, real_type const cy )
  {
    real_type const dx  = m_x0 - cx;
    real_type const dy  = m_y0 - cy;
    real_type const C   = cos( angle );
    real_type const S   = sin( angle );
    real_type const ndx = C * dx - S * dy;
    real_type const ndy = C * dy + S * dx;
    m_x0                = cx + ndx;
    m_y0                = cy + ndy;
    m_theta0 += angle;
  }

  void ClothoidData::origin_at( real_type const s_origin )
  {
    real_type       C, S;
    real_type const sdk = s_origin * m_dk;
    GeneralizedFresnelCS( sdk * s_origin, m_kappa0 * s_origin, m_theta0, C, S );
    m_x0 += s_origin * C;
    m_y0 += s_origin * S;
    m_theta0 += s_origin * ( m_kappa0 + 0.5 * sdk );
    m_kappa0 += sdk;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidData::split_at_flex( ClothoidData & C0, ClothoidData & C1 ) const
  {
    // flex inside, split clothoid
    real_type const sflex = -m_kappa0 / m_dk;
    C0.m_theta0           = m_theta0 + 0.5 * m_kappa0 * sflex;
    eval( sflex, C0.m_x0, C0.m_y0 );
    C1.m_x0     = C0.m_x0;
    C1.m_y0     = C0.m_y0;
    C1.m_theta0 = C0.m_theta0 + Utils::m_pi;  // reverse curve
    C0.m_kappa0 = C1.m_kappa0 = 0;
    C0.m_dk = C1.m_dk = m_dk;
    return sflex;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  real_type ClothoidData::aplus( real_type const dtheta ) const
  {
    real_type tmp = 2 * dtheta * m_dk;
    real_type k0  = m_kappa0;
    if ( k0 < 0 )
    {
      tmp = -tmp;
      k0  = -k0;
    }
    return 2 * dtheta / ( k0 + sqrt( tmp + k0 * k0 ) );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  static real_type const one_degree = Utils::m_pi / 180;

  bool ClothoidData::bbTriangle(
    real_type const L,
    real_type &     xx0,
    real_type &     yy0,
    real_type &     xx1,
    real_type &     yy1,
    real_type &     xx2,
    real_type &     yy2 ) const
  {
    real_type const theta_max = theta( L );
    real_type const theta_min = m_theta0;
    real_type const dtheta    = abs( theta_max - theta_min );
    if ( dtheta < Utils::m_pi_2 )
    {
      real_type alpha, tx0, ty0;
      eval( 0, xx0, yy0 );
      eval_D( 0, tx0, ty0 );
      if ( dtheta > one_degree )
      {
        real_type tx1, ty1;
        eval( L, xx1, yy1 );
        eval_D( L, tx1, ty1 );
        real_type const det = tx1 * ty0 - tx0 * ty1;
        alpha               = ( ( yy1 - yy0 ) * tx1 - ( xx1 - xx0 ) * ty1 ) / det;
      }
      else
      {
        // se angolo troppo piccolo uso approx piu rozza
        alpha = L;
      }
      xx2 = xx0 + alpha * tx0;
      yy2 = yy0 + alpha * ty0;
      return true;
    }
    return false;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  bool ClothoidData::bbTriangle_ISO(
    real_type const L,
    real_type const offs,
    real_type &     xx0,
    real_type &     yy0,
    real_type &     xx1,
    real_type &     yy1,
    real_type &     xx2,
    real_type &     yy2 ) const
  {
    real_type const theta_max = theta( L );
    real_type const theta_min = m_theta0;
    real_type const dtheta    = abs( theta_max - theta_min );
    if ( dtheta < Utils::m_pi_2 )
    {
      real_type alpha, tx0, ty0;
      eval_ISO( 0, offs, xx0, yy0 );
      eval_D( 0, tx0, ty0 );  // no offset solo scalato
      if ( dtheta > one_degree )
      {
        real_type tx1, ty1;
        eval_ISO( L, offs, xx1, yy1 );
        eval_D( L, tx1, ty1 );  // no offset solo scalato
        real_type const det = tx1 * ty0 - tx0 * ty1;
        alpha               = ( ( yy1 - yy0 ) * tx1 - ( xx1 - xx0 ) * ty1 ) / det;
      }
      else
      {
        // se angolo troppo piccolo uso approx piu rozza
        alpha = L;
      }
      xx2 = xx0 + alpha * tx0;
      yy2 = yy0 + alpha * ty0;
      return true;
    }
    return false;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  int ClothoidData::build_G1(
    real_type const x0,
    real_type const y0,
    real_type const theta0,
    real_type const x1,
    real_type const y1,
    real_type const theta1,
    G2derivative &  G,
    real_type const tol )
  {
    auto & L = G.L;

    static constexpr real_type CF[]{ 2.989696028701907,  0.716228953608281, -0.458969738821509,
                                     -0.502821153340377, 0.261062141752652, -0.045854475238709 };

    m_x0     = x0;
    m_y0     = y0;
    m_theta0 = theta0;

    // traslazione in (0,0)
    real_type const dx   = x1 - x0;
    real_type const dy   = y1 - y0;
    real_type const r    = hypot( dx, dy );
    real_type const phi  = atan2( dy, dx );
    real_type       phi0 = theta0 - phi;
    real_type       phi1 = theta1 - phi;

    phi0 -= Utils::m_2pi * round( phi0 / Utils::m_2pi );
    phi1 -= Utils::m_2pi * round( phi1 / Utils::m_2pi );

    if ( phi0 > Utils::m_pi )
      phi0 -= Utils::m_2pi;
    else if ( phi0 < -Utils::m_pi )
      phi0 += Utils::m_2pi;
    if ( phi1 > Utils::m_pi )
      phi1 -= Utils::m_2pi;
    else if ( phi1 < -Utils::m_pi )
      phi1 += Utils::m_2pi;

    real_type delta = phi1 - phi0;

    // punto iniziale
    real_type       X  = phi0 * Utils::m_1_pi;
    real_type       Y  = phi1 * Utils::m_1_pi;
    real_type const xy = X * Y;
    Y *= Y;
    X *= X;
    real_type A = ( phi0 + phi1 ) * ( CF[0] + xy * ( CF[1] + xy * CF[2] ) + ( CF[3] + xy * CF[4] ) * ( X + Y ) +
                                      CF[5] * ( X * X + Y * Y ) );
    // newton
    real_type g = 0;
    real_type intC[3], intS[3];
    integer   niter = 0;
    do
    {
      GeneralizedFresnelCS( 3, 2 * A, delta - A, phi0, intC, intS );
      g                  = intS[0];
      real_type const dg = intC[2] - intC[1];
      A -= g / dg;
    } while ( ++niter <= 10 && abs( g ) > tol );

    Utils::Check( abs( g ) <= tol, "Newton do not converge, g = {} niter = {}\n", g, niter );
    GeneralizedFresnelCS( 2 * A, delta - A, phi0, intC[0], intS[0] );
    L = r / intC[0];

    Utils::Check( L > 0, "Negative length L = {}\n", L );
    m_kappa0 = ( delta - A ) / L;
    m_dk     = 2 * A / L / L;

    G.k0 = m_kappa0;
    G.dk = m_dk;
    G.k1 = m_kappa0 + L * m_dk;
    G.A  = m_dk * L * L;
    G.B  = m_kappa0 * L;

    return niter;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  int ClothoidData::build_G1_D(
    real_type const x0,
    real_type const y0,
    real_type const theta0,
    real_type const x1,
    real_type const y1,
    real_type const theta1,
    G2derivative &  G,
    real_type const tol )
  {
    real_type intC[3], intS[3];

    int niter = build_G1( x0, y0, theta0, x1, y1, theta1, G, tol );

    auto const & L = G.L;
    auto const & A = G.A;
    auto const & B = G.B;

    GeneralizedFresnelCS( 3, A, B, m_theta0, intC, intS );

    Eigen::Matrix<real_type, 3, 3> mat;
    Eigen::Matrix<real_type, 3, 2> rhs;
    Eigen::Matrix<real_type, 3, 2> sol;

    // Alias per chiarezza
    real_type const & X__0 = intC[0];
    real_type const & X__1 = intC[1];
    real_type const & X__2 = intC[2];
    real_type const & Y__0 = intS[0];
    real_type const & Y__1 = intS[1];
    real_type const & Y__2 = intS[2];

    real_type const & kappa = m_kappa0;
    real_type const & dk    = m_dk;

    // Costruzione matrice
    mat << X__0, -G.L * Y__1, -0.5 * G.L * Y__2, Y__0, G.L * X__1, 0.5 * G.L * X__2, 0, 1, 0.5;

    // Costruzione RHS come matrice 3x2 (due colonne → due sistemi)
    rhs << G.L * Y__0, 0, -G.L * X__0, 0, -1, 1;

    // Fattorizzazione una sola volta (molto più efficiente)
    Eigen::ColPivHouseholderQR<Eigen::Matrix<real_type, 3, 3>> solver( mat );
    sol = solver.solve( rhs );

    // Estrazione risultati
    auto const L__L = sol.coeff( 0, 0 );
    auto const B__L = sol.coeff( 1, 0 );
    auto const A__L = sol.coeff( 2, 0 );

    auto const L__R = sol.coeff( 0, 1 );
    auto const B__R = sol.coeff( 1, 1 );
    auto const A__R = sol.coeff( 2, 1 );

    G.L__L  = L__L;
    G.A__L  = A__L;
    G.B__L  = B__L;
    G.k__L  = ( B__L - kappa * L__L ) / L;
    G.dk__L = ( A__L / L - 2 * dk * L__L ) / L;

    G.L__R  = L__R;
    G.A__R  = A__R;
    G.B__R  = B__R;
    G.k__R  = ( B__R - kappa * L__R ) / L;
    G.dk__R = ( A__R / L - 2 * dk * L__R ) / L;

    return niter;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  int ClothoidData::build_G1_DD(
    real_type const x0,
    real_type const y0,
    real_type const theta0,
    real_type const x1,
    real_type const y1,
    real_type const theta1,
    G2derivative &  G,
    real_type const tol )
  {
#if 0
  
    real_type eps = 1e-5;
    G2derivative GL, GR;
    build_G1_D( x0, y0, theta0-eps, x1, y1, theta1, GL, tol );
    build_G1_D( x0, y0, theta0+eps, x1, y1, theta1, GR, tol );
    
    fmt::print( "L__L  = {}\n",  (GR.L-GL.L)/(2*eps) );
    fmt::print( "L__LL = {}\n",  (GR.L__L-GL.L__L)/(2*eps) );
    fmt::print( "L__LR = {}\n",  (GR.L__R-GL.L__R)/(2*eps) );

    fmt::print( "A__L  = {}\n",  (GR.A-GL.A)/(2*eps) );
    fmt::print( "A__LL = {}\n",  (GR.A__L-GL.A__L)/(2*eps) );
    fmt::print( "A__LR = {}\n",  (GR.A__R-GL.A__R)/(2*eps) );

    fmt::print( "B__L  = {}\n",  (GR.B-GL.B)/(2*eps) );
    fmt::print( "B__LL = {}\n",  (GR.B__L-GL.B__L)/(2*eps) );
    fmt::print( "B__LR = {}\n",  (GR.B__R-GL.B__R)/(2*eps) );

    fmt::print( "k__L  = {}\n",  (GR.k0-GL.k0)/(2*eps) );
    fmt::print( "k__LL = {}\n",  (GR.k__L-GL.k__L)/(2*eps) );
    fmt::print( "k__LR = {}\n",  (GR.k__R-GL.k__R)/(2*eps) );

    fmt::print( "dk__L  = {}\n", (GR.dk-GL.dk)/(2*eps) );
    fmt::print( "dk__LL = {}\n", (GR.dk__L-GL.dk__L)/(2*eps) );
    fmt::print( "dk__LR = {}\n", (GR.dk__R-GL.dk__R)/(2*eps) );
    
    build_G1_D( x0, y0, theta0, x1, y1, theta1-eps, GL, tol );
    build_G1_D( x0, y0, theta0, x1, y1, theta1+eps, GR, tol );

    fmt::print( "L__R  = {}\n",  (GR.L-GL.L)/(2*eps) );
    fmt::print( "L__RL = {}\n",  (GR.L__L-GL.L__L)/(2*eps) );
    fmt::print( "L__RR = {}\n",  (GR.L__R-GL.L__R)/(2*eps) );

    fmt::print( "A__R  = {}\n",  (GR.A-GL.A)/(2*eps) );
    fmt::print( "A__RL = {}\n",  (GR.A__L-GL.A__L)/(2*eps) );
    fmt::print( "A__RR = {}\n",  (GR.A__R-GL.A__R)/(2*eps) );

    fmt::print( "B__R  = {}\n",  (GR.B-GL.B)/(2*eps) );
    fmt::print( "B__RL = {}\n",  (GR.B__L-GL.B__L)/(2*eps) );
    fmt::print( "B__RR = {}\n",  (GR.B__R-GL.B__R)/(2*eps) );

    fmt::print( "k__R  = {}\n",  (GR.k0-GL.k0)/(2*eps) );
    fmt::print( "k__RL = {}\n",  (GR.k__L-GL.k__L)/(2*eps) );
    fmt::print( "k__RR = {}\n",  (GR.k__R-GL.k__R)/(2*eps) );

    fmt::print( "dk__R  = {}\n", (GR.dk-GL.dk)/(2*eps) );
    fmt::print( "dk__RL = {}\n", (GR.dk__L-GL.dk__L)/(2*eps) );
    fmt::print( "dk__RR = {}\n", (GR.dk__R-GL.dk__R)/(2*eps) );

#endif

    real_type intC[5], intS[5];

    int niter = build_G1( x0, y0, theta0, x1, y1, theta1, G, tol );

    auto const & L = G.L;
    auto const & A = G.A;
    auto const & B = G.B;

    GeneralizedFresnelCS( 5, A, B, m_theta0, intC, intS );

    Eigen::Matrix<real_type, 3, 3> mat;
    Eigen::Matrix<real_type, 3, 2> rhs;
    Eigen::Matrix<real_type, 3, 2> sol;

    // Alias per chiarezza
    auto const & X__0 = intC[0];
    auto const & X__1 = intC[1];
    auto const & X__2 = intC[2];
    auto const & X__3 = intC[3];
    auto const & X__4 = intC[4];

    auto const & Y__0 = intS[0];
    auto const & Y__1 = intS[1];
    auto const & Y__2 = intS[2];
    auto const & Y__3 = intS[3];
    auto const & Y__4 = intS[4];

    auto const & kappa = m_kappa0;
    auto const & dk    = m_dk;

    // Costruzione matrice
    mat << X__0, -L * Y__1, -0.5 * L * Y__2, Y__0, L * X__1, 0.5 * L * X__2, 0, 1, 0.5;

    // Costruzione RHS come matrice 3x2 (due colonne → due sistemi)
    rhs << L * Y__0, 0, -L * X__0, 0, -1, 1;

    // Fattorizzazione una sola volta (molto più efficiente)
    Eigen::ColPivHouseholderQR<Eigen::Matrix<real_type, 3, 3>> solver( mat );
    sol = solver.solve( rhs );

    // Estrazione risultati
    auto const L__L = sol.coeff( 0, 0 );
    auto const B__L = sol.coeff( 1, 0 );
    auto const A__L = sol.coeff( 2, 0 );

    auto const L__R = sol.coeff( 0, 1 );
    auto const B__R = sol.coeff( 1, 1 );
    auto const A__R = sol.coeff( 2, 1 );

    G.L__L  = L__L;
    G.A__L  = A__L;
    G.B__L  = B__L;
    G.k__L  = ( B__L - kappa * L__L ) / L;
    G.dk__L = ( A__L / L - 2 * dk * L__L ) / L;

    G.L__R  = L__R;
    G.A__R  = A__R;
    G.B__R  = B__R;
    G.k__R  = ( B__R - kappa * L__R ) / L;
    G.dk__R = ( A__R / L - 2 * dk * L__R ) / L;

    auto const & kappa__L = G.k__L;
    auto const & dk__L    = G.dk__L;

    auto const & kappa__R = G.k__R;
    auto const & dk__R    = G.dk__R;

    Eigen::Matrix<real_type, 3, 3> rhs2;
    Eigen::Matrix<real_type, 3, 3> sol2;

    {
      auto t1  = A__L * A__L;
      auto t3  = X__3 * B__L;
      auto t6  = B__L * B__L;
      auto t9  = X__1 * B__L;
      auto t15 = Y__1 * B__L;
      auto t18 = t15 + Y__2 * A__L / 2.0 + Y__0;
      auto t44 = A__R * A__R;
      auto t46 = B__R * A__R;
      auto t49 = B__R * B__R;
      auto t62 = Y__3 * B__L;
      auto t75 = X__2 * A__L + 2.0 * X__0 + 2.0 * t9;
      auto t92 = A__R * X__2;
      auto t95 = B__R * X__1;

      rhs2( 0, 0 ) = L * ( t1 * X__4 + 4.0 * A__L * ( t3 + X__2 ) + 4.0 * t6 * X__2 + 8.0 * t9 + 4.0 * X__0 ) / 4.0 +
                     2.0 * L__L * t18;
      rhs2( 0, 1 ) = L *
                       ( A__R * ( X__4 * A__L + 2.0 * X__2 + 2.0 * t3 ) +
                         2.0 * B__R * ( X__3 * A__L + 2.0 * X__2 * B__L + 2.0 * X__1 ) ) /
                       4.0 +
                     Y__2 * L__L * A__R / 2.0 + Y__1 * L__L * B__R + t18 * L__R;
      rhs2( 0, 2 ) = L * ( 4.0 * X__2 * t49 + 4.0 * X__3 * t46 + X__4 * t44 ) / 4.0 +
                     L__R * ( A__R * Y__2 + 2.0 * B__R * Y__1 );

      rhs2( 1, 0 ) = L * ( t1 * Y__4 + 4.0 * A__L * ( t62 + Y__2 ) + 4.0 * t6 * Y__2 + 8.0 * t15 + 4.0 * Y__0 ) / 4.0 -
                     t75 * L__L;
      rhs2( 1, 1 ) = L *
                       ( A__R * ( Y__4 * A__L + 2.0 * Y__2 + 2.0 * t62 ) +
                         4.0 * B__R * ( Y__2 * B__L + Y__3 * A__L / 2.0 + Y__1 ) ) /
                       4.0 -
                     L__L * t92 / 2.0 - L__L * t95 - t75 * L__R / 2.0;
      rhs2( 1, 2 ) = L * ( 4.0 * Y__2 * t49 + 4.0 * Y__3 * t46 + Y__4 * t44 ) / 4.0 - ( t92 + 2.0 * t95 ) * L__R;

      rhs2( 2, 0 ) = 0.0;
      rhs2( 2, 1 ) = 0.0;
      rhs2( 2, 2 ) = 0.0;
    }

    sol2 = solver.solve( rhs2 );

    // Estrazione risultati
    auto const L__LL = sol2.coeff( 0, 0 );
    auto const B__LL = sol2.coeff( 1, 0 );
    auto const A__LL = sol2.coeff( 2, 0 );

    auto const L__LR = sol2.coeff( 0, 1 );
    auto const B__LR = sol2.coeff( 1, 1 );
    auto const A__LR = sol2.coeff( 2, 1 );

    auto const L__RR = sol2.coeff( 0, 2 );
    auto const B__RR = sol2.coeff( 1, 2 );
    auto const A__RR = sol2.coeff( 2, 2 );

    // LL
    G.L__LL  = L__LL;
    G.A__LL  = A__LL;
    G.B__LL  = B__LL;
    G.k__LL  = ( B__LL - 2 * kappa__L * L__L - kappa * L__LL ) / L;
    G.dk__LL = ( ( A__LL - 2 * dk * L__L * L__L ) / L - 4 * L__L * dk__L - 2 * L__LL * dk ) / L;

    // RR
    G.L__RR  = L__RR;
    G.A__RR  = A__RR;
    G.B__RR  = B__RR;
    G.k__RR  = ( B__RR - 2 * kappa__R * L__R - kappa * L__RR ) / L;
    G.dk__RR = ( ( A__RR - 2 * dk * L__R * L__R ) / L - 4 * L__R * dk__R - 2 * L__RR * dk ) / L;

    // LR
    G.L__LR  = L__LR;
    G.A__LR  = A__LR;
    G.B__LR  = B__LR;
    G.k__LR  = ( B__LR - kappa__R * L__L - kappa__L * L__R - kappa * L__LR ) / L;
    G.dk__LR = ( ( A__LR - 2 * dk * L__R * L__L ) / L - 2 * ( L__L * dk__R + L__R * dk__L + L__LR * dk ) ) / L;

    return niter;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  static real_type kappa_fun( real_type const theta0, real_type const theta )
  {
    real_type const x = theta0 * theta0;
    real_type const a = -3.714 + x * 0.178;
    real_type const b = -1.913 - x * 0.0753;
    real_type const c = 0.999 + x * 0.03475;
    real_type const d = 0.191 - x * 0.00703;
    real_type const e = 0.500 - x * -0.00172;
    real_type const t = d * theta0 + e * theta;
    return a * theta0 + b * theta + c * ( t * t * t );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  static real_type theta_guess( real_type const theta0, real_type const k0, bool & ok )
  {
    real_type const x   = theta0 * theta0;
    real_type const a   = -3.714 + x * 0.178;
    real_type const b   = -1.913 - x * 0.0753;
    real_type const c   = 0.999 + x * 0.03475;
    real_type const d   = 0.191 - x * 0.00703;
    real_type const e   = 0.500 - x * -0.00172;
    real_type const e2  = e * e;
    real_type const dt  = d * theta0;
    real_type const dt2 = dt * dt;
    real_type const A   = c * e * e2;
    real_type const B   = 3 * ( c * d * e2 * theta0 );
    real_type const C   = 3 * c * e * dt2 + b;
    real_type const D   = c * ( dt * dt2 ) + a * theta0 - k0;

    PolynomialRoots::Cubic const cubicSolver( A, B, C, D );

    real_type     r[3];
    integer const nr = cubicSolver.get_real_roots( r );

    // cerco radice reale piu vicina
    real_type theta;
    switch ( nr )
    {
      case 0:
      default: ok = false; return 0;
      case 1: theta = r[0]; break;
      case 2:
        if ( abs( r[0] - theta0 ) < abs( r[1] - theta0 ) )
          theta = r[0];
        else
          theta = r[1];
        break;
      case 3:
        theta = r[0];
        for ( integer i = 1; i < 3; ++i )
        {
          if ( abs( theta - theta0 ) > abs( r[i] - theta0 ) ) theta = r[i];
        }
        break;
    }
    ok = abs( theta - theta0 ) < Utils::m_pi;
    return theta;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  bool ClothoidData::build_forward(
    real_type const x0,
    real_type const y0,
    real_type const theta0,
    real_type const kappa0,
    real_type const x1,
    real_type const y1,
    real_type const tol,
    real_type &     L )
  {
    // Compute guess angles
    real_type const dx   = x1 - x0;
    real_type const dy   = y1 - y0;
    real_type const len  = hypot( dy, dx );
    real_type const arot = atan2( dy, dx );
    real_type       th0  = theta0 - arot;
    // normalize angle
    while ( th0 > Utils::m_pi ) th0 -= Utils::m_2pi;
    while ( th0 < -Utils::m_pi ) th0 += Utils::m_2pi;

    // solve the problem from (0,0) to (1,0)
    real_type const k0    = kappa0 * len;
    real_type const alpha = 2.6;
    real_type const thmin = max( -Utils::m_pi, -theta0 / 2 - alpha );
    real_type const thmax = min( Utils::m_pi, -theta0 / 2 + alpha );
    real_type const Kmin  = kappa_fun( th0, thmax );
    real_type const Kmax  = kappa_fun( th0, thmin );
    bool            ok;
    real_type       th = theta_guess( th0, max( min( k0, Kmax ), Kmin ), ok );
    if ( ok )
    {
      for ( integer iter = 0; iter < 20; ++iter )
      {
        G2derivative G;
        build_G1_D( 0, 0, th0, 1, 0, th, G, tol );
        real_type const f   = m_kappa0 - k0;  // use kappa0 of the class
        real_type const df  = G.k__R;
        real_type const dth = f / df;
        th -= dth;
        if ( abs( dth ) < tol && abs( f ) < tol )
        {
          // transform solution
          G2derivative solution_data;
          build_G1( x0, y0, theta0, x1, y1, arot + th, solution_data, tol );
          L = solution_data.L;
          return true;
        }
      }
    }
    return false;
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  void ClothoidData::info( ostream_type & s ) const
  {
    fmt::print(
      s,
      "x0     = {}\n"
      "y0     = {}\n"
      "theta0 = {}\n"
      "kappa0 = {}\n"
      "dk     = {}\n",
      m_x0,
      m_y0,
      m_theta0,
      m_kappa0,
      m_dk );
  }

  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

}  // namespace G2lib

// EOF: Fresnel.cc
