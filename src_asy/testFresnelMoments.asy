// Check of the generalized Fresnel moments of clothoidLib.asylib against the 45-digit table
// fresnel_moments_ref.txt (same cases as src_tests/fresnel_moments_ref.hxx; columns:
// a b X0 Y0 X1 Y1 X2 Y2).  Run from this directory:  asy -noV testFresnelMoments.asy
// Draws nothing; aborts if a check fails.

include "clothoidLib.asylib";

file fin = input("fresnel_moments_ref.txt");
real e3 = 0;  // max error of nk = 3
real es = 0;  // max error of the scalar version, in units of its tolerance
int  n  = 0;
while ( true ) {
  real a = fin;
  if ( eof(fin) ) break;
  real b = fin;
  real[] R = fin.dimension(6);
  pair[] CS = GeneralizedFresnelCS( 3, a, b, 0 );
  for ( int k = 0; k < 3; ++k ) e3 = max( e3, abs(CS[k].x-R[2k]), abs(CS[k].y-R[2k+1]) );
  pair c = GeneralizedFresnelCS( a, b, 0 );
  // the scalar version uses evalXYaLarge from |a| >= 1: there it loses ~eps*|b|
  real tx = abs(a) < 1 ? 4e-15 : 4e-15 + 4e-16*abs(b);
  es = max( es, abs(c.x-R[0])/tx, abs(c.y-R[1])/tx );
  ++n;
}
write( format("%d cases", n) );
write( format("nk=3: max error %.2e (tolerance 4e-15)", e3) );
write( format("scalar: max error %.2f times its tolerance", es) );
if ( n == 0 || !( e3 <= 4e-15 ) || !( es <= 1 ) ) abort( "testFresnelMoments FAILED" );
write( "testFresnelMoments PASSED" );
