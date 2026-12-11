#include "WETDRY_OPTIONS.h"
#ifdef ALLOW_SEAICE
# include "SEAICE_OPTIONS.h"
#endif

C---+----1----+----2----+----3----+----4----+----5----+----6----+----7-|--+----|
CBOP
C !ROUTINE: WETDRY_SEAICE_FREESLIP

C !INTERFACE:
      SUBROUTINE WETDRY_SEAICE_FREESLIP( wdEtaZ, wdZetaZ, myThid )

C !DESCRIPTION:
C     Free slip at the ice faces pkg/wetdry closes (dry faces, wdIceSeal,
C     wdIceGround, ice thinner than wdIceMinHeff), as at land.
C     With SEAICE_no_slip=.FALSE. S/R SEAICE_CALC_VISCOSITIES zeroes the
C     shear viscosity at Z points with the static mask HEFFM only. At a
C     face pkg/wetdry closes all four HEFFM are 1, so wdEtaZ stays the average
C     of the four cells, including the stiff grounded fast ice: the partly
C     covered cell next to it feels a no-slip wall with the fast ice's
C     viscosity, which its own weak ice and area-scaled drag cannot
C     balance (Colville freshet: 2-10 m/s ice next to the fast-ice edge).
C     Here wdEtaZ and wdZetaZ are also zeroed at Z points next to a closed
C     face (seaiceMaskU/V, set in S/R WETDRY_UPDATE_MASKS).
C     With SEAICE_no_slip=.TRUE. the same happens, but only at Z points
C     whose four faces are all open in the static mask (wdSIMaskU0/V0;
C     not SIMaskU/V, which S/R WETDRY_UPDATE_MASKS also closes at dry
C     faces, so dry faces would stay no-slip walls): there
C     the closure comes from pkg/wetdry alone, and the closed face would
C     otherwise act as a no-slip wall with the fast ice's viscosity. Z
C     points next to land keep the no-slip boundary condition.
C     Called from S/R SEAICE_CALC_VISCOSITIES.

C !USES:
      IMPLICIT NONE
#include "SIZE.h"
#include "EEPARAMS.h"
#include "PARAMS.h"
#ifdef ALLOW_SEAICE
# include "SEAICE_SIZE.h"
# include "SEAICE_PARAMS.h"
# include "SEAICE_GRID.h"
#endif
#include "WETDRY.h"

C !INPUT/OUTPUT PARAMETERS:
C     wdEtaZ, wdZetaZ :: shear and bulk viscosity at Z points (masked here)
      _RL wdEtaZ (1-OLx:sNx+OLx,1-OLy:sNy+OLy,nSx,nSy)
      _RL wdZetaZ(1-OLx:sNx+OLx,1-OLy:sNy+OLy,nSx,nSy)
      INTEGER myThid
CEOP

#if ( defined ALLOW_WETDRY && defined ALLOW_SEAICE && defined SEAICE_CGRID )
C !LOCAL VARIABLES:
      INTEGER i, j, bi, bj
      _RL maskZ, openZ

      IF ( .NOT.useWETDRY ) RETURN

      DO bj=myByLo(myThid), myByHi(myThid)
       DO bi=myBxLo(myThid), myBxHi(myThid)
        DO j=1-OLy+1,sNy+OLy-1
         DO i=1-OLx+1,sNx+OLx-1
          maskZ = seaiceMaskU(i,j,bi,bj)*seaiceMaskU(i,j-1,bi,bj)
     &          * seaiceMaskV(i,j,bi,bj)*seaiceMaskV(i-1,j,bi,bj)
          IF ( SEAICE_no_slip ) THEN
C-    no slip: leave Z points that touch a land wall alone
           openZ = wdSIMaskU0(i,j,bi,bj)*wdSIMaskU0(i,j-1,bi,bj)
     &           * wdSIMaskV0(i,j,bi,bj)*wdSIMaskV0(i-1,j,bi,bj)
           maskZ = oneRL - openZ*( oneRL - maskZ )
          ENDIF
          wdEtaZ (i,j,bi,bj) = wdEtaZ (i,j,bi,bj)*maskZ
          wdZetaZ(i,j,bi,bj) = wdZetaZ(i,j,bi,bj)*maskZ
         ENDDO
        ENDDO
       ENDDO
      ENDDO
#endif /* ALLOW_WETDRY and ALLOW_SEAICE and SEAICE_CGRID */

      RETURN
      END
