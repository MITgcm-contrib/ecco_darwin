#include "WETDRY_OPTIONS.h"
#ifdef ALLOW_SHELFICE
# include "SHELFICE_OPTIONS.h"
#endif

C---+----1----+----2----+----3----+----4----+----5----+----6----+----7-|--+----|
CBOP
C !ROUTINE: WETDRY_SHELFICE_DRY

C !INTERFACE:
      SUBROUTINE WETDRY_SHELFICE_DRY( myThid )

C     !DESCRIPTION:
C     Ramp off the ice-ocean fluxes of pkg/shelfice on dry columns:
C     grounded ice that sits on the film is not in contact with the
C     ocean, so it neither melts nor freezes. Called from
C     SHELFICE_THERMODYNAMICS after the fluxes are computed and before
C     SHELFICE_STEP_ICEMASS, so that the ocean forcing (shelficeForcingT/S,
C     and the fresh water in EmPmR) and the ice mass both see the
C     ramped fluxes. Same ramp as WETDRY_DRY_FORCING: 0 at a column
C     depth of wdCritDepth or less, 1 at 2*wdCritDepth or more.

C     !USES:
      IMPLICIT NONE
#include "SIZE.h"
#include "EEPARAMS.h"
#include "PARAMS.h"
#include "GRID.h"
#include "SURFACE.h"
#include "DYNVARS.h"
#include "WETDRY.h"
#ifdef ALLOW_SHELFICE
# include "SHELFICE.h"
#endif

C     !INPUT PARAMETERS:
C     myThid :: my Thread Id number
      INTEGER myThid
CEOP

#if defined ALLOW_WETDRY && defined ALLOW_SHELFICE
C     !LOCAL VARIABLES:
C     fD :: 0 on a dry column, 1 on a wet one
      INTEGER i, j, bi, bj
      _RL fD

      IF ( .NOT.( useWETDRY .AND. wdDryForcing ) ) RETURN

      DO bj=myByLo(myThid), myByHi(myThid)
       DO bi=myBxLo(myThid), myBxHi(myThid)
        DO j=1-OLy,sNy+OLy
         DO i=1-OLx,sNx+OLx
          fD = MIN( oneRL, MAX( zeroRL,
     &       ( etaH(i,j,bi,bj) + Ro_surf(i,j,bi,bj) - R_low(i,j,bi,bj)
     &         - wdCritDepth )/wdCritDepth ) )
          shelfIceHeatFlux(i,j,bi,bj) = shelfIceHeatFlux(i,j,bi,bj)*fD
          shelfIceFreshWaterFlux(i,j,bi,bj) =
     &        shelfIceFreshWaterFlux(i,j,bi,bj)*fD
          shelficeForcingT(i,j,bi,bj) = shelficeForcingT(i,j,bi,bj)*fD
          shelficeForcingS(i,j,bi,bj) = shelficeForcingS(i,j,bi,bj)*fD
         ENDDO
        ENDDO
       ENDDO
      ENDDO
#endif /* ALLOW_WETDRY and ALLOW_SHELFICE */

      RETURN
      END
