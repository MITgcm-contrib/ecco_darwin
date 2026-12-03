#include "BBL_OPTIONS.h"

CBOP
C     !ROUTINE: BBL_INIT_VARIA

C     !INTERFACE:
      SUBROUTINE BBL_INIT_VARIA( myThid )

C     !DESCRIPTION:
C     Initialize BBL variables

C     !USES:
      IMPLICIT NONE
#include "SIZE.h"
#include "EEPARAMS.h"
#include "PARAMS.h"
#include "GRID.h"
#include "DYNVARS.h"
#include "BBL.h"
#ifdef ALLOW_PTRACERS
#include "PTRACERS_SIZE.h"
#include "PTRACERS_PARAMS.h"
#include "PTRACERS_FIELDS.h"
#include "BBL_PTR.h"
#endif /* ALLOW_PTRACERS */

C     !INPUT/OUTPUT PARAMETERS:
C     myThid      :: my Thread Id number
      INTEGER myThid
CEOP

#ifdef ALLOW_BBL

C     !LOCAL VARIABLES:
C     i,j,bi,bj :: loop indices
C     kBot      :: k index of bottommost wet grid
      INTEGER i,j,bi,bj,kBot
#ifdef ALLOW_PTRACERS
C     iTr       :: passive tracer index
      INTEGER iTr
#endif /* ALLOW_PTRACERS */

C     Initialize arrays in common blocks.
      DO bj = myByLo(myThid), myByHi(myThid)
       DO bi = myBxLo(myThid), myBxHi(myThid)
        DO j=1-OLy,sNy+OLy
         DO i=1-OLx,sNx+OLx
          kBot = max(1,kLowC(i,j,bi,bj))
          bbl_theta(i,j,bi,bj)     = theta(i,j,kBot,bi,bj)
          bbl_salt (i,j,bi,bj)     = salt (i,j,kBot,bi,bj)
          bbl_eta(i,j,bi,bj)       = 0. _d 0
          bbl_TendTheta(i,j,bi,bj) = 0. _d 0
          bbl_TendSalt (i,j,bi,bj) = 0. _d 0
          bbl_TendTheta2(i,j,bi,bj) = 0. _d 0
          bbl_TendSalt2 (i,j,bi,bj) = 0. _d 0
         ENDDO
        ENDDO
#ifdef ALLOW_PTRACERS
C     BBL passive tracers from the bottom cells (unless read from
C     pickup_bbl below); pkg/ptracers is initialised before pkg/bbl
        DO iTr=1,PTRACERS_num
         DO j=1-OLy,sNy+OLy
          DO i=1-OLx,sNx+OLx
           kBot = max(1,kLowC(i,j,bi,bj))
           bbl_TendPtr(i,j,bi,bj,iTr) = 0. _d 0
           bbl_TendPtr2(i,j,bi,bj,iTr) = 0. _d 0
           bbl_ptr(i,j,bi,bj,iTr) = 0. _d 0
           IF ( bbl_doPtracers .AND. iTr.LE.PTRACERS_numInUse )
     &          bbl_ptr(i,j,bi,bj,iTr) = pTracer(i,j,kBot,bi,bj,iTr)
          ENDDO
         ENDDO
        ENDDO
#endif /* ALLOW_PTRACERS */
       ENDDO
      ENDDO

      IF ( ( startTime.EQ.baseTime .AND. nIter0.EQ.0
     &                           .AND. pickupSuff.EQ.' ' )
     &     .OR. bbl_coldStart ) THEN

C     Read initialization files, if available.
       IF ( bbl_thetaFile .NE. ' ' ) THEN
         CALL READ_FLD_XY_RL( bbl_thetaFile, ' ',
     &                        bbl_theta, 0, myThid )
         CALL EXCH_XY_RL( bbl_theta, myThid )
       ENDIF
       IF ( bbl_saltFile .NE. ' ' ) THEN
         CALL READ_FLD_XY_RL( bbl_saltFile, ' ',
     &                        bbl_salt, 0, myThid )
         CALL EXCH_XY_RL( bbl_salt, myThid )
       ENDIF
       IF ( bbl_etaFile .NE. ' ' ) THEN
         CALL READ_FLD_XY_RL( bbl_etaFile, ' ',
     &                        bbl_eta, 0, myThid )
         CALL EXCH_XY_RL( bbl_eta, myThid )
       ENDIF

      ELSE

C     Restart from a pickup.
         CALL BBL_READ_PICKUP( nIter0, myThid )

C     End start-from-iter-zero if/else block.
      ENDIF

C     No BBL in skipped columns (bbl_skipIceCavity): a BBL read from a
C     file or pickup there is dropped
      DO bj = myByLo(myThid), myByHi(myThid)
       DO bi = myBxLo(myThid), myBxHi(myThid)
        DO j=1-OLy,sNy+OLy
         DO i=1-OLx,sNx+OLx
          IF ( bbl_kBot(i,j,bi,bj).EQ.0 ) bbl_eta(i,j,bi,bj) = 0. _d 0
         ENDDO
        ENDDO
       ENDDO
      ENDDO

#endif /* ALLOW_BBL */

      RETURN
      END
