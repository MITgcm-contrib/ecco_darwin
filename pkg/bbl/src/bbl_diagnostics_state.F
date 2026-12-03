#include "BBL_OPTIONS.h"

C---+----1----+----2----+----3----+----4----+----5----+----6----+----7-|--+----|
CBOP 0
C !ROUTINE: BBL_DIAGNOSTICS_STATE

C !INTERFACE:
      SUBROUTINE BBL_DIAGNOSTICS_STATE(
     I                     myTime, myIter, myThid )

C     !DESCRIPTION:
C     Fill-in diagnostics array for BBL state variables

C     !USES:
      IMPLICIT NONE
#include "SIZE.h"
#include "EEPARAMS.h"
#include "PARAMS.h"
#include "GRID.h"
#include "BBL.h"

C     !INPUT PARAMETERS:
C     myTime   :: Current time of simulation ( s )
C     myIter   :: Current iteration number in simulation
C     myThid   :: my Thread Id number
      _RL     myTime
      INTEGER myIter, myThid
CEOP

#ifdef ALLOW_BBL
C     !LOCAL VARIABLES:
#ifdef ALLOW_DIAGNOSTICS
C     tend3d    :: BBL tendency at every level (bottom cell and, for a
C                  two-cell host, the cell above; 0 elsewhere)
C     bblh3d    :: BBL thickness in each level; the BBL fills the bottom
C                  cell first, then (two-cell host) the cell above
      INTEGER bi, bj, i, j, k, iFld, kBot
      LOGICAL doT, doS, doH(3)
      _RL     e1
      _RL     bblh3d(1:sNx,1:sNy,Nr)
      _RL     tend3d(1:sNx,1:sNy,Nr)
      LOGICAL  DIAGNOSTICS_IS_ON
      EXTERNAL DIAGNOSTICS_IS_ON
#endif /* ALLOW_DIAGNOSTICS */

#ifdef ALLOW_DIAGNOSTICS
      IF ( useDiagnostics ) THEN

         CALL DIAGNOSTICS_FILL( bbl_theta    , 'BBLtheta',
     &                          0, 1, 0, 1, 1, myThid )
         CALL DIAGNOSTICS_FILL( bbl_salt     , 'BBLsalt ',
     &                          0, 1, 0, 1, 1, myThid )
         CALL DIAGNOSTICS_FILL( bbl_eta      , 'BBLeta  ',
     &                          0, 1, 0, 1, 1, myThid )
         CALL DIAGNOSTICS_FILL( bbl_TendTheta, 'BBLtendT',
     &                          0, 1, 0, 1, 1, myThid )
         CALL DIAGNOSTICS_FILL( bbl_TendSalt , 'BBLtendS',
     &                          0, 1, 0, 1, 1, myThid )

         doT = DIAGNOSTICS_IS_ON( 'BBLtT3D ', myThid )
         doS = DIAGNOSTICS_IS_ON( 'BBLtS3D ', myThid )
         DO iFld = 1, 2
         IF ( (iFld.EQ.1.AND.doT) .OR. (iFld.EQ.2.AND.doS) ) THEN
          DO bj = myByLo(myThid), myByHi(myThid)
          DO bi = myBxLo(myThid), myBxHi(myThid)
           DO k = 1, Nr
            DO j = 1, sNy
             DO i = 1, sNx
              tend3d(i,j,k) = 0. _d 0
              IF ( k.EQ.bbl_kBot(i,j,bi,bj) .AND. iFld.EQ.1 )
     &             tend3d(i,j,k) = bbl_TendTheta(i,j,bi,bj)
              IF ( k.EQ.bbl_kBot(i,j,bi,bj) .AND. iFld.EQ.2 )
     &             tend3d(i,j,k) = bbl_TendSalt(i,j,bi,bj)
              IF ( k.EQ.bbl_kTop(i,j,bi,bj) .AND.
     &             k.LT.bbl_kBot(i,j,bi,bj) ) THEN
               IF ( iFld.EQ.1 ) tend3d(i,j,k) =
     &              bbl_TendTheta2(i,j,bi,bj)
               IF ( iFld.EQ.2 ) tend3d(i,j,k) =
     &              bbl_TendSalt2(i,j,bi,bj)
              ENDIF
             ENDDO
            ENDDO
           ENDDO
           IF ( iFld.EQ.1 ) CALL DIAGNOSTICS_FILL( tend3d,
     &          'BBLtT3D ', 0, Nr, 3, bi, bj, myThid )
           IF ( iFld.EQ.2 ) CALL DIAGNOSTICS_FILL( tend3d,
     &          'BBLtS3D ', 0, Nr, 3, bi, bj, myThid )
          ENDDO
          ENDDO
         ENDIF
         ENDDO

         doH(1) = DIAGNOSTICS_IS_ON( 'BBLh3D  ', myThid )
         doH(2) = DIAGNOSTICS_IS_ON( 'BBLhT3D ', myThid )
         doH(3) = DIAGNOSTICS_IS_ON( 'BBLhS3D ', myThid )
         IF ( doH(1) .OR. doH(2) .OR. doH(3) ) THEN
          DO bj = myByLo(myThid), myByHi(myThid)
          DO bi = myBxLo(myThid), myBxHi(myThid)
           DO k = 1, Nr
            DO j = 1, sNy
             DO i = 1, sNx
              bblh3d(i,j,k) = 0. _d 0
             ENDDO
            ENDDO
           ENDDO
           DO j = 1, sNy
            DO i = 1, sNx
             kBot = bbl_kBot(i,j,bi,bj)
             IF ( kBot.GT.0 ) THEN
              e1 = MIN( bbl_eta(i,j,bi,bj),
     &                  drF(kBot)*hFacC(i,j,kBot,bi,bj) )
              bblh3d(i,j,kBot) = e1
              IF ( bbl_kTop(i,j,bi,bj).LT.kBot ) bblh3d(i,j,kBot-1)
     &             = MAX( 0. _d 0, bbl_eta(i,j,bi,bj) - e1 )
             ENDIF
            ENDDO
           ENDDO
           IF ( doH(1) ) CALL DIAGNOSTICS_FILL( bblh3d,
     &          'BBLh3D  ', 0, Nr, 3, bi, bj, myThid )
           DO iFld = 2, 3
            IF ( doH(iFld) ) THEN
             DO k = 1, Nr
              DO j = 1, sNy
               DO i = 1, sNx
                IF ( iFld.EQ.2 ) tend3d(i,j,k) = bblh3d(i,j,k)
     &                                         * bbl_theta(i,j,bi,bj)
                IF ( iFld.EQ.3 ) tend3d(i,j,k) = bblh3d(i,j,k)
     &                                         * bbl_salt (i,j,bi,bj)
               ENDDO
              ENDDO
             ENDDO
             IF ( iFld.EQ.2 ) CALL DIAGNOSTICS_FILL( tend3d,
     &            'BBLhT3D ', 0, Nr, 3, bi, bj, myThid )
             IF ( iFld.EQ.3 ) CALL DIAGNOSTICS_FILL( tend3d,
     &            'BBLhS3D ', 0, Nr, 3, bi, bj, myThid )
            ENDIF
           ENDDO
          ENDDO
          ENDDO
         ENDIF

      ENDIF
#endif /* ALLOW_DIAGNOSTICS */

#endif /* ALLOW_BBL */

      RETURN
      END
