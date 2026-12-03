#include "BBL_OPTIONS.h"

CBOP
C     !ROUTINE: BBL_CALC_RHS

C     !INTERFACE:
      SUBROUTINE BBL_CALC_RHS(
     I        myTime, myIter, myThid )

C     !DESCRIPTION:
C     Calculate tendency of tracers due to bottom boundary layer.
C
C     The lateral exchange is computed in flux form so that the result
C     does not depend on the order in which faces are visited, and
C     therefore not on the domain decomposition (tiling):
C      1) vertical detrainment, pointwise, over the whole tile + halo;
C      2) decide, for every face, whether it is active and which side
C         is the donor, from the state after step 1; replenish the
C         thickness of interior donor cells, then exchange bbl_eta;
C      3) compute all face volume transports from this frozen state,
C         limit them so that no cell gives away more than half of its
C         bbl volume, nor receives more than half of its residual
C         volume, then update all interior cells at once.
C     Faces between an interior and a halo cell are computed by both
C     neighbouring tiles from identical halo data, hence identically.
C     This requires OLx,OLy >= 2 (see BBL_CHECK).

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
#ifdef ALLOW_AUTODIFF_TAMC
# include "tamc.h"
#endif

C     !INPUT PARAMETERS:
C     myTime    :: Current time in simulation
C     myIter    :: Current time-step number
C     myThid    :: my Thread Id number
      _RL     myTime
      INTEGER myIter, myThid

C     !OUTPUT PARAMETERS:

C     !LOCAL VARIABLES:
C     bi,bj     :: Tile indices
C     i,j       :: Loop indices
C     id,jd     :: Donor cell indices of a face
C     ir,jr     :: Receiver cell indices of a face
C     kBot      :: k index of bottommost wet grid box
C     kLowC1    :: k index of bottommost (i-1,j) or (i,j-1) cell
C     kLowC2    :: k index of bottommost (i,j) cell
C     kl        :: k index at which to compare 2 cells
C     eta0      :: bbl_eta after vertical detrainment, before replenish
C     dirX      :: zonal face (i-1|i) donor: +1 = (i-1), -1 = (i), 0 = off
C     dirY      :: merid. face (j-1|j) donor: +1 = (j-1), -1 = (j), 0 = off
C     thk       :: thickness of bottommost wet grid cell
C     tLoc,sLoc :: T/S of bottommost wet grid cell
C     rhoLoc    :: in situ density of bottommost wet grid cell
C     rhoBBL    :: in situ density of bottom boundary layer
C     resThk    :: thk - bbl_eta
C     resTheta  :: Theta of residual volume resThk
C     resSalt   :: Salt of residual volume resThk
C     volX,volY :: volume transport through zonal/meridional faces
C     sumOut    :: total volume a cell gives away
C     sumIn     :: total volume a cell receives
C     inTheta   :: received theta content
C     inSalt    :: received salt content
C     bbl_rho1  :: density of the (i-1,j) or (i,j-1) cell
C     bbl_rho2  :: density of the (i,j) cell
C     deltaRho  :: density change
C     deltaDpt  :: depth change
C     isDonor   :: cell is a donor across at least one face
C     etaNew    :: updated bbl_eta
C     tmpVol    :: temporary volume
C     velX,velY :: BBL speed through zonal/meridional faces (m/s)
C     fLoc      :: |f| at a face, bounded below by bbl_fMin
C     uEnt      :: BBL speed used for entrainment (fastest active face)
C     gPrime    :: reduced gravity of the BBL over the cell (m/s^2)
C     riB       :: bulk Richardson number g'*bbl_eta/uEnt^2
C     wEnt      :: entrainment velocity (m/s)
C     dEta      :: entrained thickness
C     ramp      :: 0 to 1 as gPrime goes from 0 to bbl_gpTaper
C     fMix      :: fraction of the BBL dissolved into its cell
C     resetBBL  :: set the BBL to the bottom-cell properties
C     wDet      :: detrainment velocity used in pass 1 (m/s)
C     uOut      :: fastest outflow speed of a cell (m/s)
C     cellT/S   :: cell T/S after this step's BBL tendency
C     kBotDt    :: tracer time step of the bottommost wet level
C     diagFld   :: signed face field for diagnostics
C     Two-cell host (bbl_kTop < bbl_kBot, see bbl_hostMinThk): the BBL
C     fills the bottom cell (thickness thk) first, then the cell above
C     (thickness h2). The residual water of each level is kept apart:
C     a "residual stack", bottom to top, of level-1 then level-2 water.
C     thkH      :: host thickness (thk, or thk + h2 for a two-cell host)
C     brT,brS   :: brine T/S content (per area) added to the bottom cell
C                  this step by pkg/salt_plume and mixed into the BBL
C     exT,exS   :: mean T/S of the residual water a receiver gives away
C     exTg,exSg :: the same for two-cell hosts, exchanged (valid in halo)
C     recvT/S   :: T/S content a donor receives in exchange (two-cell)
C     eOld      :: bbl_eta before the lateral update of this step
C     bTOld,bSOld :: bbl_theta/salt before the lateral update of this step
C     dEtaH     :: entrained thickness of a two-cell host
C     sumInL    :: limited volume a two-cell host receives (pass 2a-prime)
C     twoCell   :: the column has a two-cell host
      INTEGER bi, bj
      INTEGER i, j, id, jd, ir, jr, kBot, kLowC1, kLowC2, kl, kf
      _RL     eta0 (1-OLx:sNx+OLx,1-OLy:sNy+OLy,nSx,nSy)
      INTEGER dirX (1-OLx:sNx+OLx,1-OLy:sNy+OLy,nSx,nSy)
      INTEGER dirY (1-OLx:sNx+OLx,1-OLy:sNy+OLy,nSx,nSy)
      _RL     thk     (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     tLoc    (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     sLoc    (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     rhoLoc  (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     rhoBBL  (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     resThk  (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     resTheta(1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     resSalt (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     volX    (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     volY    (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     sumOut  (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     sumIn   (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     inTheta (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
#ifdef ALLOW_PTRACERS
C     iTr       :: passive tracer index
C     inPtr     :: received passive tracer content
C     cellP     :: passive tracer of the cell after this step's tendency
      INTEGER iTr
      _RL     inPtr (1-OLx:sNx+OLx,1-OLy:sNy+OLy,PTRACERS_num)
      _RL     cellP
C     two-cell host: exPg = residual tracer a receiver gives away
C     (exchanged), recvP = tracer content a donor receives, bPOld = BBL
C     tracer before the lateral update
      _RL     exPg (1-OLx:sNx+OLx,1-OLy:sNy+OLy,nSx,nSy,PTRACERS_num)
      _RL     recvP (1-OLx:sNx+OLx,1-OLy:sNy+OLy,PTRACERS_num)
      _RL     bPOld (1-OLx:sNx+OLx,1-OLy:sNy+OLy,PTRACERS_num)
      _RL     q1P, q2P, o1P, o2P, c1P, c2P, cP, aP, bPF, f1P, fTotP
      _RL     cDP, wP, dtP
      _RL     xInP (1-OLx:sNx+OLx,1-OLy:sNy+OLy,PTRACERS_num)
      _RL     xRcP (1-OLx:sNx+OLx,1-OLy:sNy+OLy,PTRACERS_num)
      _RL     xTdP (1-OLx:sNx+OLx,1-OLy:sNy+OLy,PTRACERS_num)
#endif /* ALLOW_PTRACERS */
      _RL     inSalt  (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     bbl_rho1, bbl_rho2, deltaRho, deltaDpt
      _RL     etaNew, tmpVol
      _RL     velX (1-OLx:sNx+OLx,1-OLy:sNy+OLy,nSx,nSy)
      _RL     velY (1-OLx:sNx+OLx,1-OLy:sNy+OLy,nSx,nSy)
      _RL     fLoc, uNof, hDon, dlt, sinB
      _RL     uEnt, gPrime, riB, dEta, cellT, cellS, kBotDt
      _RL     wEnt (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     rampFld (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     ramp, fMix, wDet, uOut
      LOGICAL isDonor, resetBBL
      _RL     thkH    (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     brT (1-OLx:sNx+OLx,1-OLy:sNy+OLy,nSx,nSy)
      _RL     brS (1-OLx:sNx+OLx,1-OLy:sNy+OLy,nSx,nSy)
      _RL     exT     (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     exTg (1-OLx:sNx+OLx,1-OLy:sNy+OLy,nSx,nSy)
      _RL     exSg (1-OLx:sNx+OLx,1-OLy:sNy+OLy,nSx,nSy)
      _RL     exS     (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     recvT   (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     recvS   (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     eOld    (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     bTOld   (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     bSOld   (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     dEtaH   (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     sumInL  (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      LOGICAL twoCell
C     xSum*     :: zonal-face (west + east) part of the per-cell sums;
C                  the meridional part (south + north) is added after,
C                  so that mirror-image cells in x and in y add the
C                  same numbers in the same order
      _RL     xSumO (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     xSumI (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     xInT  (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     xInS  (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     xRcT  (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     xRcS  (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     xTdT  (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     xTdS  (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     h1, h2, vIn, vOut, xO, vA, s0
      _RL     q1T, q2T, q1S, q2S, cT, cS, aT, aS
      _RL     eF, eF1, eF2, bTF, bSF, c1T, c2T, c1S, c2S
      _RL     f1T, f1S, fTotT, fTotS, w1, r1, r2
      _RL     o1T, o2T, o1S, o2S, vD, cDT, cDS, aD
#ifdef ALLOW_DIAGNOSTICS
      _RL     diagFld (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      LOGICAL doDiagTrp, doDiagVel
      LOGICAL  DIAGNOSTICS_IS_ON
      EXTERNAL DIAGNOSTICS_IS_ON
#endif /* ALLOW_DIAGNOSTICS */
#ifdef BBL_CHECK_BUDGET
C     tileSumT/S :: per-tile sum of BBL T/S tendency x volume x dt
C     tileAbsT/S :: per-tile sum of its absolute value (for scaling)
C     msgBuf     :: Informational/error message buffer
      INTEGER k
      _RL     vol, sumT, sumS, absT, absS
      _RL     tileSumT(nSx,nSy), tileSumS(nSx,nSy)
      _RL     tileAbsT(nSx,nSy), tileAbsS(nSx,nSy)
      CHARACTER*(MAX_LEN_MBUF) msgBuf
#endif /* BBL_CHECK_BUDGET */
CEOP

#ifdef ALLOW_AUTODIFF_TAMC
C     BBL state is overwritten below: store it for the adjoint
CADJ STORE bbl_eta   = comlev1, key = ikey_dynamics, kind = isbyte
CADJ STORE bbl_theta = comlev1, key = ikey_dynamics, kind = isbyte
CADJ STORE bbl_salt  = comlev1, key = ikey_dynamics, kind = isbyte
# ifdef ALLOW_PTRACERS
CADJ STORE bbl_ptr   = comlev1, key = ikey_dynamics, kind = isbyte
# endif
#endif /* ALLOW_AUTODIFF_TAMC */

C     detrainment velocity of pass 1: with bbl_selectDetrain = 1 a dense
C     BBL detrains only where it does not flow out (after the face
C     directions are known, in the replenish loop below)
      wDet = bbl_wvel
      IF ( bbl_selectDetrain .EQ. 1 ) wDet = 0. _d 0

C==== Pass 1: vertical detrainment, face directions, replenishment.
      DO bj=myByLo(myThid),myByHi(myThid)
       DO bi=myBxLo(myThid),myBxHi(myThid)

#ifdef ALLOW_PTRACERS
        IF ( bbl_doPtracers ) THEN
         DO iTr=1,PTRACERS_numInUse
          DO j=1-OLy,sNy+OLy
           DO i=1-OLx,sNx+OLx
            bbl_TendPtr(i,j,bi,bj,iTr) = 0. _d 0
            bbl_TendPtr2(i,j,bi,bj,iTr) = 0. _d 0
           ENDDO
          ENDDO
         ENDDO
        ENDIF
#endif /* ALLOW_PTRACERS */

C     Initialize tendency terms, make local copy of
C     bottomost temperature, salinity, in-situ density
C     and in-situ BBL density.
        DO j=1-OLy,sNy+OLy
         DO i=1-OLx,sNx+OLx
          bbl_TendTheta(i,j,bi,bj) = 0. _d 0
          bbl_TendSalt (i,j,bi,bj) = 0. _d 0
          kBot        = max(1,bbl_kBot(i,j,bi,bj))
          tLoc(i,j)   = theta(i,j,kBot,bi,bj)
          sLoc(i,j)   = salt (i,j,kBot,bi,bj)
          thk(i,j)    = drF(kBot) * hFacC(i,j,kBot,bi,bj)
          thkH(i,j)   = thk(i,j)
          IF ( bbl_kTop(i,j,bi,bj).LT.bbl_kBot(i,j,bi,bj) )
     &         thkH(i,j) = thk(i,j)
     &                   + drF(kBot-1) * hFacC(i,j,kBot-1,bi,bj)
          brT(i,j,bi,bj) = 0. _d 0
          brS(i,j,bi,bj) = 0. _d 0
          bbl_TendTheta2(i,j,bi,bj) = 0. _d 0
          bbl_TendSalt2 (i,j,bi,bj) = 0. _d 0
          rhoLoc(i,j) = rhoInSitu(i,j,kBot,bi,bj)
          IF ( kBot .EQ. Nr ) THEN
           rhoBBL(i,j) = bbl_rho_nr(i,j,bi,bj)
          ELSE
           rhoBBL(i,j) = rhoInSitu(i,j,kBot+1,bi,bj)
          ENDIF
         ENDDO
        ENDDO

C     BBL fade-out ramp: 0 to 1 as gPrime goes from 0 to bbl_gpTaper
        DO j=1-OLy,sNy+OLy
         DO i=1-OLx,sNx+OLx
          gPrime = gravity*recip_rhoConst
     &           * ( rhoBBL(i,j) - rhoLoc(i,j) )
          IF ( bbl_gpTaper.GT.0. ) THEN
           rampFld(i,j) = MIN( 1. _d 0,
     &                    MAX( 0. _d 0, gPrime/bbl_gpTaper ) )
          ELSEIF ( gPrime.GT.0. ) THEN
           rampFld(i,j) = 1. _d 0
          ELSE
           rampFld(i,j) = 0. _d 0
          ENDIF
         ENDDO
        ENDDO
#if (defined ALLOW_AUTODIFF_TAMC) && (defined BBL_WITH_STABLE_ADJOINT)
C     stable adjoint: no sensitivity through the fade-out ramp
        CALL ZERO_ADJ_LOC( 1, rampFld, myThid )
#endif

C--   Vertical exchange between BBL and residual volume of bottommost
C     wet grid box. This operation does not change total tracer
C     quantity in bottommost wet grid box. Pointwise, so it is done
C     identically in the halo of this tile and the interior of its
C     neighbour.
        DO j=1-OLy,sNy+OLy
         DO i=1-OLx,sNx+OLx
          kBot = bbl_kBot(i,j,bi,bj)
          IF ( kBot .GT. 0 ) THEN
           IF ( bbl_gpTaper.GT.0. .OR. bbl_tauMix.GT.0. ) THEN
C     Continuous variant: detrain at bbl_wvel and dissolve a fraction
C     fMix of the BBL into its cell; fMix goes from 0 for
C     gPrime >= bbl_gpTaper to min(1,dt/bbl_tauMix) for gPrime <= 0.
C     BBL T/S are unchanged, so the cell content is conserved.
            kBotDt = dTtracerLev(kBot)
            ramp = rampFld(i,j)
            fMix = 1. _d 0
            IF ( bbl_tauMix.GT.0. )
     &           fMix = MIN( 1. _d 0, kBotDt/bbl_tauMix )
            fMix = ( 1. _d 0 - ramp )*fMix
            bbl_eta(i,j,bi,bj) = MAX( 0. _d 0,
     &           bbl_eta(i,j,bi,bj)*( 1. _d 0 - fMix )
     &           - wDet*kBotDt )
            resetBBL = bbl_eta(i,j,bi,bj) .EQ. 0. _d 0
           ELSE
C     If model density is lower than BBL, slowly diffuse upward.
            IF ( rhoLoc(i,j) .LT. rhoBBL(i,j) )
     &            bbl_eta(i,j,bi,bj) = max ( 0. _d 0 ,
     &            bbl_eta(i,j,bi,bj) - wDet * dTtracerLev(kBot) )
C     If model density is higher than BBL then mix instantly.
            resetBBL = rhoLoc(i,j) .GE. rhoBBL(i,j) .OR.
     &                 bbl_eta(i,j,bi,bj) .EQ. 0. _d 0
           ENDIF
           IF ( resetBBL ) THEN
            bbl_theta(i,j,bi,bj) = tLoc(i,j)
            bbl_salt (i,j,bi,bj) = sLoc(i,j)
            bbl_eta  (i,j,bi,bj) = 0. _d 0
#ifdef ALLOW_PTRACERS
            IF ( bbl_doPtracers ) THEN
             DO iTr=1,PTRACERS_numInUse
              bbl_ptr(i,j,bi,bj,iTr) = pTracer(i,j,kBot,bi,bj,iTr)
             ENDDO
            ENDIF
#endif /* ALLOW_PTRACERS */
           ENDIF
C     two-cell host: with r* (z*) the host thickness changes with the
C     free surface, so a BBL that filled the host can now be thicker
C     than it; keep only what fits (the rest becomes cell water, so the
C     cell content is unchanged)
           IF ( bbl_kTop(i,j,bi,bj).LT.kBot .AND.
     &          bbl_eta(i,j,bi,bj).GT.thkH(i,j) )
     &          bbl_eta(i,j,bi,bj) = thkH(i,j)
          ENDIF
          eta0(i,j,bi,bj) = bbl_eta(i,j,bi,bj)
          dirX(i,j,bi,bj) = 0
          dirY(i,j,bi,bj) = 0
          velX(i,j,bi,bj) = 0. _d 0
          velY(i,j,bi,bj) = 0. _d 0
         ENDDO
        ENDDO

C--   Zonal faces (i-1|i). Heavy BBL water that sits higher than light
C     BBL water flows towards it. Compare the bbl densities at the
C     higher pressure (highest possible density of given t,s);
C     bbl in situ density is stored in k > kLowC indices.
        DO j=1-OLy,sNy+OLy
         DO i=2-OLx,sNx+OLx
          kLowC1 = bbl_kBot(i-1,j,bi,bj)
          kLowC2 = bbl_kBot(i  ,j,bi,bj)
C     maskInW is 0 on faces beyond an open boundary (pkg/obcs), where
C     the halo neighbor is not a real cell; else it is the wet mask
          IF ((kLowC1.GT.0).AND.(kLowC2.GT.0)
     &        .AND.(maskInW(i,j,bi,bj).GT.0.)) THEN
           kl = MAX(kLowC1,kLowC2) + 1
C     parentheses make deltaDpt exactly antisymmetric (and exactly 0
C     for equal BBL tops), so mirror-image faces get opposite signs
           deltaDpt = ( R_low(i-1,j,bi,bj) + eta0(i-1,j,bi,bj) )
     &              - ( R_low(i  ,j,bi,bj) + eta0(i  ,j,bi,bj) )
           IF ( deltaDpt .GT. 0. ) THEN
            IF ( kl .GT. Nr ) THEN
             bbl_rho1 = bbl_rho_nr(i-1,j,bi,bj)
            ELSE
             bbl_rho1 = rhoInSitu(i-1,j,kl,bi,bj)
            ENDIF
            bbl_rho2 = rhoInSitu(i,j,kLowC2,bi,bj)
           ELSE
            bbl_rho1 = rhoInSitu(i-1,j,kLowC1,bi,bj)
            IF ( kl .GT. Nr ) THEN
             bbl_rho2 = bbl_rho_nr(i,j,bi,bj)
            ELSE
             bbl_rho2 = rhoInSitu(i,j,kl,bi,bj)
            ENDIF
           ENDIF
           deltaRho = bbl_rho2 - bbl_rho1
           IF ( (deltaRho*deltaDpt) .LT. 0. ) THEN
            IF ( bbl_rho1 .GT. bbl_rho2 ) THEN
             dirX(i,j,bi,bj) =  1
            ELSE
             dirX(i,j,bi,bj) = -1
            ENDIF
            velX(i,j,bi,bj) = bbl_hvel
            IF ( bbl_useNofSpeed ) THEN
C     downslope fraction of the Nof speed g'*slope/f, g' from the
C     density contrast and slope from the BBL tops of the two cells
             fLoc = MAX( bbl_fMin,
     &            ABS( fCori(i-1,j,bi,bj) + fCori(i,j,bi,bj) )*halfRL )
             IF ( bbl_nofDragCd.GT.0. ) THEN
C     downslope part from the drag balance; h of the donor cell
              uNof = gravity*recip_rhoConst*ABS(deltaRho)
     &             * ABS(deltaDpt)*recip_dxC(i,j,bi,bj) / fLoc
              IF ( dirX(i,j,bi,bj).EQ.1 ) THEN
               hDon = MAX( bbl_nofDragHmin, eta0(i-1,j,bi,bj) )
              ELSE
               hDon = MAX( bbl_nofDragHmin, eta0(i,j,bi,bj) )
              ENDIF
              dlt  = bbl_nofDragCd*uNof / ( fLoc*hDon )
              sinB = 2. _d 0*dlt
     &             / ( 1. _d 0 + SQRT( 1. _d 0 + 4. _d 0*dlt*dlt ) )
              uNof = uNof*sinB*SQRT( 1. _d 0 - sinB*sinB )
              velX(i,j,bi,bj) = MIN( bbl_hvel, bbl_nofCoeff*uNof )
             ELSE
              velX(i,j,bi,bj) = MIN( bbl_hvel, bbl_nofCoeff
     &            * gravity*recip_rhoConst*ABS(deltaRho)
     &            * ABS(deltaDpt)*recip_dxC(i,j,bi,bj) / fLoc )
             ENDIF
            ENDIF
           ENDIF
          ENDIF
         ENDDO
        ENDDO

C--   Meridional faces (j-1|j), same as above.
        DO j=2-OLy,sNy+OLy
         DO i=1-OLx,sNx+OLx
          kLowC1 = bbl_kBot(i,j-1,bi,bj)
          kLowC2 = bbl_kBot(i,j  ,bi,bj)
          IF ((kLowC1.GT.0).AND.(kLowC2.GT.0)
     &        .AND.(maskInS(i,j,bi,bj).GT.0.)) THEN
           kl = MAX(kLowC1,kLowC2) + 1
           deltaDpt = ( R_low(i,j-1,bi,bj) + eta0(i,j-1,bi,bj) )
     &              - ( R_low(i,j  ,bi,bj) + eta0(i,j  ,bi,bj) )
           IF ( deltaDpt .GT. 0. ) THEN
            IF ( kl .GT. Nr ) THEN
             bbl_rho1 = bbl_rho_nr(i,j-1,bi,bj)
            ELSE
             bbl_rho1 = rhoInSitu(i,j-1,kl,bi,bj)
            ENDIF
            bbl_rho2 = rhoInSitu(i,j,kLowC2,bi,bj)
           ELSE
            bbl_rho1 = rhoInSitu(i,j-1,kLowC1,bi,bj)
            IF ( kl .GT. Nr ) THEN
             bbl_rho2 = bbl_rho_nr(i,j,bi,bj)
            ELSE
             bbl_rho2 = rhoInSitu(i,j,kl,bi,bj)
            ENDIF
           ENDIF
           deltaRho = bbl_rho2 - bbl_rho1
           IF ( (deltaRho*deltaDpt) .LT. 0. ) THEN
            IF ( bbl_rho1 .GT. bbl_rho2 ) THEN
             dirY(i,j,bi,bj) =  1
            ELSE
             dirY(i,j,bi,bj) = -1
            ENDIF
            velY(i,j,bi,bj) = bbl_hvel
            IF ( bbl_useNofSpeed ) THEN
             fLoc = MAX( bbl_fMin,
     &            ABS( fCori(i,j-1,bi,bj) + fCori(i,j,bi,bj) )*halfRL )
             IF ( bbl_nofDragCd.GT.0. ) THEN
              uNof = gravity*recip_rhoConst*ABS(deltaRho)
     &             * ABS(deltaDpt)*recip_dyC(i,j,bi,bj) / fLoc
              IF ( dirY(i,j,bi,bj).EQ.1 ) THEN
               hDon = MAX( bbl_nofDragHmin, eta0(i,j-1,bi,bj) )
              ELSE
               hDon = MAX( bbl_nofDragHmin, eta0(i,j,bi,bj) )
              ENDIF
              dlt  = bbl_nofDragCd*uNof / ( fLoc*hDon )
              sinB = 2. _d 0*dlt
     &             / ( 1. _d 0 + SQRT( 1. _d 0 + 4. _d 0*dlt*dlt ) )
              uNof = uNof*sinB*SQRT( 1. _d 0 - sinB*sinB )
              velY(i,j,bi,bj) = MIN( bbl_hvel, bbl_nofCoeff*uNof )
             ELSE
              velY(i,j,bi,bj) = MIN( bbl_hvel, bbl_nofCoeff
     &            * gravity*recip_rhoConst*ABS(deltaRho)
     &            * ABS(deltaDpt)*recip_dyC(i,j,bi,bj) / fLoc )
             ENDIF
            ENDIF
           ENDIF
          ENDIF
         ENDDO
        ENDDO
#if (defined ALLOW_AUTODIFF_TAMC) && (defined BBL_WITH_STABLE_ADJOINT)
C     stable adjoint (cf. GMREDI_WITH_STABLE_ADJOINT): no sensitivity
C     through the BBL speeds, which on steep slopes makes the adjoint
C     grow without bound; the adjoint keeps the transport of BBL water
C     by the speeds of the forward run
        CALL ZERO_ADJ_LOC( 1, velX(1-OLx,1-OLy,bi,bj), myThid )
        CALL ZERO_ADJ_LOC( 1, velY(1-OLx,1-OLy,bi,bj), myThid )
#endif

C--   Replenish thickness of interior donor cells, if needed.
        DO j=1,sNy
         DO i=1,sNx
          isDonor = dirX(i  ,j,bi,bj) .EQ. -1 .OR.
     &              dirX(i+1,j,bi,bj) .EQ.  1 .OR.
     &              dirY(i,j  ,bi,bj) .EQ. -1 .OR.
     &              dirY(i,j+1,bi,bj) .EQ.  1
          IF ( isDonor .AND.
     &         ( bbl_theta(i,j,bi,bj) .EQ. tLoc(i,j) ) .AND.
     &         ( bbl_salt (i,j,bi,bj) .EQ. sLoc(i,j) ) .AND.
     &         ( bbl_eta  (i,j,bi,bj) .LT. bbl_initEta ) ) THEN
C     the BBL takes cell water only from the bottom cell (thk)
           IF ( bbl_kTop(i,j,bi,bj).LT.bbl_kBot(i,j,bi,bj) ) THEN
            bbl_eta(i,j,bi,bj) = MAX( bbl_eta(i,j,bi,bj),
     &                                MIN( bbl_initEta, thk(i,j) ) )
           ELSE
            bbl_eta(i,j,bi,bj) = min ( bbl_initEta, thk(i,j) )
           ENDIF
          ENDIF
C     plume-like detrainment: a dense BBL detrains at
C     bbl_wvel*max(0, 1 - uOut/bbl_uDet), uOut the fastest outflow
C     speed of the cell, so a stagnant BBL detrains fully and a plume
C     flowing out faster than bbl_uDet keeps its water
          kBot = bbl_kBot(i,j,bi,bj)
          IF ( bbl_selectDetrain.EQ.1 .AND. kBot.GT.0 .AND.
     &         rhoLoc(i,j).LT.rhoBBL(i,j) ) THEN
           uOut = 0. _d 0
           IF ( dirX(i  ,j,bi,bj).EQ.-1 )
     &          uOut = MAX( uOut, velX(i  ,j,bi,bj) )
           IF ( dirX(i+1,j,bi,bj).EQ. 1 )
     &          uOut = MAX( uOut, velX(i+1,j,bi,bj) )
           IF ( dirY(i,j  ,bi,bj).EQ.-1 )
     &          uOut = MAX( uOut, velY(i,j  ,bi,bj) )
           IF ( dirY(i,j+1,bi,bj).EQ. 1 )
     &          uOut = MAX( uOut, velY(i,j+1,bi,bj) )
           IF ( bbl_resolvedThk.GT.0. )
     &          uOut = uOut*bbl_resFac(i,j,bi,bj)
           bbl_eta(i,j,bi,bj) = MAX( 0. _d 0, bbl_eta(i,j,bi,bj)
     &          - bbl_wvel*dTtracerLev(kBot)
     &          * MAX( 0. _d 0, 1. _d 0 - uOut/bbl_uDet ) )
          ENDIF
         ENDDO
        ENDDO

C--   end bi,bj loops.
       ENDDO
      ENDDO

C     Halo cells now need the replenished thickness of their own tile.
      CALL EXCH_XY_RL( bbl_eta, myThid )

C==== Pass 2a: face volume transports from the frozen state and the
C     limiter factors of interior cells. A cell may give away at most
C     half of its bbl volume and receive at most half of its residual
C     volume, summed over its faces. The factors of halo cells are taken
C     from the tile that owns them (EXCH below): computing them in the
C     halo would need the neighbours of halo cells, which are not valid
C     at cubed-sphere corners, and both tiles must use the same factors
C     on a shared face for the exchange to be conservative.
      DO bj=myByLo(myThid),myByHi(myThid)
       DO bi=myBxLo(myThid),myBxHi(myThid)

        CALL BBL_BOTTOM_STATE( bi, bj,
     O       tLoc, sLoc, thk, resThk, resTheta, resSalt, rhoLoc, rhoBBL,
     I       myThid )
        CALL BBL_RAW_VOLUMES( bi, bj,
     I       dirX(1-OLx,1-OLy,bi,bj), dirY(1-OLx,1-OLy,bi,bj),
     I       velX(1-OLx,1-OLy,bi,bj), velY(1-OLx,1-OLy,bi,bj), resThk,
     O       volX, volY, sumOut, sumIn,
     I       myThid )

        DO j=1-OLy,sNy+OLy
         DO i=1-OLx,sNx+OLx
          bbl_sclOut(i,j,bi,bj) = 1. _d 0
          bbl_sclIn (i,j,bi,bj) = 1. _d 0
         ENDDO
        ENDDO
        DO j=1,sNy
         DO i=1,sNx
          tmpVol = bbl_eta(i,j,bi,bj) * rA(i,j,bi,bj) * 0.5 _d 0
          IF ( sumOut(i,j) .GT. tmpVol )
     &         bbl_sclOut(i,j,bi,bj) = tmpVol / sumOut(i,j)
          tmpVol = resThk(i,j) * rA(i,j,bi,bj) * 0.5 _d 0
          IF ( sumIn(i,j) .GT. tmpVol )
     &         bbl_sclIn(i,j,bi,bj) = tmpVol / sumIn(i,j)
         ENDDO
        ENDDO

C--   end bi,bj loops.
       ENDDO
      ENDDO

      CALL EXCH_XY_RL( bbl_sclOut, myThid )
      CALL EXCH_XY_RL( bbl_sclIn , myThid )

C==== Pass 2a-prime: two-cell host. The residual water a receiver gives away
C     is the bottom of its residual stack (level-1 residual first, then
C     level 2) over the limited volume it takes in. Computed for the
C     interior cells of each tile, then exchanged, so that a halo
C     receiver gets the value of its own tile (also on the cube edges).
C     The faces are summed in the same order as in BBL_FACE_APPLY.
      IF ( bbl_hostMinThk.GT.0. ) THEN
      DO bj=myByLo(myThid),myByHi(myThid)
       DO bi=myBxLo(myThid),myBxHi(myThid)
        CALL BBL_BOTTOM_STATE( bi, bj,
     O       tLoc, sLoc, thk, resThk, resTheta, resSalt, rhoLoc, rhoBBL,
     I       myThid )
        CALL BBL_RAW_VOLUMES( bi, bj,
     I       dirX(1-OLx,1-OLy,bi,bj), dirY(1-OLx,1-OLy,bi,bj),
     I       velX(1-OLx,1-OLy,bi,bj), velY(1-OLx,1-OLy,bi,bj), resThk,
     O       volX, volY, sumOut, sumIn,
     I       myThid )
        DO j=1,sNy
         DO i=1,sNx+1
          IF ( dirX(i,j,bi,bj) .EQ. 1 ) THEN
           volX(i,j) = volX(i,j) * min( bbl_sclOut(i-1,j,bi,bj),
     &                                      bbl_sclIn(i,j,bi,bj) )
          ELSEIF ( dirX(i,j,bi,bj) .EQ. -1 ) THEN
           volX(i,j) = volX(i,j) * min( bbl_sclOut(i,j,bi,bj),
     &                                      bbl_sclIn(i-1,j,bi,bj) )
          ENDIF
C     resolution taper on the limited face volume (both sides equal)
          IF ( bbl_resolvedThk.GT.0. ) volX(i,j) = volX(i,j)
     &       * MIN( bbl_resFac(i-1,j,bi,bj), bbl_resFac(i,j,bi,bj) )
         ENDDO
        ENDDO
        DO j=1,sNy+1
         DO i=1,sNx
          IF ( dirY(i,j,bi,bj) .EQ. 1 ) THEN
           volY(i,j) = volY(i,j) * min( bbl_sclOut(i,j-1,bi,bj),
     &                                      bbl_sclIn(i,j,bi,bj) )
          ELSEIF ( dirY(i,j,bi,bj) .EQ. -1 ) THEN
           volY(i,j) = volY(i,j) * min( bbl_sclOut(i,j,bi,bj),
     &                                      bbl_sclIn(i,j-1,bi,bj) )
          ENDIF
          IF ( bbl_resolvedThk.GT.0. ) volY(i,j) = volY(i,j)
     &       * MIN( bbl_resFac(i,j-1,bi,bj), bbl_resFac(i,j,bi,bj) )
         ENDDO
        ENDDO
        DO j=1-OLy,sNy+OLy
         DO i=1-OLx,sNx+OLx
          exTg(i,j,bi,bj) = resTheta(i,j)
          exSg(i,j,bi,bj) = resSalt (i,j)
         ENDDO
        ENDDO
        DO j=1,sNy
         DO i=1,sNx
          IF ( bbl_kTop(i,j,bi,bj).LT.bbl_kBot(i,j,bi,bj) ) THEN
C     same grouping as in pass 2b: (west + east) + (south + north)
           vIn  = 0. _d 0
           vOut = 0. _d 0
           IF ( dirX(i  ,j,bi,bj).EQ. 1 .AND. volX(i  ,j).GT.0. )
     &          vIn = vIn + volX(i  ,j)
           IF ( dirX(i+1,j,bi,bj).EQ.-1 .AND. volX(i+1,j).GT.0. )
     &          vIn = vIn + volX(i+1,j)
           IF ( dirY(i,j  ,bi,bj).EQ. 1 .AND. volY(i,j  ).GT.0. )
     &          vOut = vOut + volY(i,j  )
           IF ( dirY(i,j+1,bi,bj).EQ.-1 .AND. volY(i,j+1).GT.0. )
     &          vOut = vOut + volY(i,j+1)
           sumInL(i,j) = vIn + vOut
           IF ( sumInL(i,j).GT.0. ) THEN
            CALL BBL_HOST_STACK( i, j, bi, bj,
     I           bbl_eta(i,j,bi,bj), bbl_theta(i,j,bi,bj),
     I           bbl_salt(i,j,bi,bj), brT(i,j,bi,bj), brS(i,j,bi,bj),
     O           h1, h2, r1, r2, q1T, q2T, q1S, q2S,
     O           o1T, o2T, o1S, o2S,
     I           myThid )
            vIn = sumInL(i,j)*recip_rA(i,j,bi,bj)
            CALL BBL_STACK_SLICE( zeroRL, vIn, r1, r2, q1T, q2T, cT )
            CALL BBL_STACK_SLICE( zeroRL, vIn, r1, r2, q1S, q2S, cS )
            exTg(i,j,bi,bj) = cT/vIn
            exSg(i,j,bi,bj) = cS/vIn
#ifdef ALLOW_PTRACERS
            IF ( bbl_doPtracers ) THEN
             kBot = bbl_kBot(i,j,bi,bj)
             DO iTr=1,PTRACERS_numInUse
              CALL BBL_HOST_STACK1( h1, h2, bbl_eta(i,j,bi,bj),
     I             bbl_ptr(i,j,bi,bj,iTr),
     I             pTracer(i,j,kBot,bi,bj,iTr)*h1,
     I             pTracer(i,j,kBot-1,bi,bj,iTr)*h2,
     O             r1, r2, q1P, q2P, o1P, o2P )
              CALL BBL_STACK_SLICE( zeroRL, vIn, r1, r2, q1P, q2P, cP )
              exPg(i,j,bi,bj,iTr) = cP/vIn
             ENDDO
            ENDIF
#endif /* ALLOW_PTRACERS */
           ENDIF
          ENDIF
         ENDDO
        ENDDO
       ENDDO
      ENDDO
      CALL EXCH_XY_RL( exTg, myThid )
      CALL EXCH_XY_RL( exSg, myThid )
#ifdef ALLOW_PTRACERS
      IF ( bbl_doPtracers ) THEN
       DO iTr=1,PTRACERS_numInUse
        CALL EXCH_XY_RL( exPg(1-OLx,1-OLy,1,1,iTr), myThid )
       ENDDO
      ENDIF
#endif /* ALLOW_PTRACERS */
      ENDIF

C==== Pass 2b: limited face volumes and simultaneous update of all
C     interior cells.
      DO bj=myByLo(myThid),myByHi(myThid)
       DO bi=myBxLo(myThid),myBxHi(myThid)

        CALL BBL_BOTTOM_STATE( bi, bj,
     O       tLoc, sLoc, thk, resThk, resTheta, resSalt, rhoLoc, rhoBBL,
     I       myThid )
        CALL BBL_RAW_VOLUMES( bi, bj,
     I       dirX(1-OLx,1-OLy,bi,bj), dirY(1-OLx,1-OLy,bi,bj),
     I       velX(1-OLx,1-OLy,bi,bj), velY(1-OLx,1-OLy,bi,bj), resThk,
     O       volX, volY, sumOut, sumIn,
     I       myThid )
        DO j=1-OLy,sNy+OLy
         DO i=1-OLx,sNx+OLx
          wEnt(i,j) = 0. _d 0
          thkH(i,j) = thk(i,j)
          kBot = bbl_kBot(i,j,bi,bj)
          IF ( bbl_kTop(i,j,bi,bj).LT.kBot ) thkH(i,j) = thk(i,j)
     &         + drF(kBot-1) * hFacC(i,j,kBot-1,bi,bj)
         ENDDO
        ENDDO


C--   Apply the limiter to the faces of interior cells.
        DO j=1,sNy
         DO i=1,sNx+1
          IF ( dirX(i,j,bi,bj) .EQ. 1 ) THEN
           volX(i,j) = volX(i,j) * min( bbl_sclOut(i-1,j,bi,bj),
     &                                      bbl_sclIn(i,j,bi,bj) )
          ELSEIF ( dirX(i,j,bi,bj) .EQ. -1 ) THEN
           volX(i,j) = volX(i,j) * min( bbl_sclOut(i,j,bi,bj),
     &                                      bbl_sclIn(i-1,j,bi,bj) )
          ENDIF
C     resolution taper on the limited face volume (both sides equal)
          IF ( bbl_resolvedThk.GT.0. ) volX(i,j) = volX(i,j)
     &       * MIN( bbl_resFac(i-1,j,bi,bj), bbl_resFac(i,j,bi,bj) )
         ENDDO
        ENDDO
        DO j=1,sNy+1
         DO i=1,sNx
          IF ( dirY(i,j,bi,bj) .EQ. 1 ) THEN
           volY(i,j) = volY(i,j) * min( bbl_sclOut(i,j-1,bi,bj),
     &                                      bbl_sclIn(i,j,bi,bj) )
          ELSEIF ( dirY(i,j,bi,bj) .EQ. -1 ) THEN
           volY(i,j) = volY(i,j) * min( bbl_sclOut(i,j,bi,bj),
     &                                      bbl_sclIn(i,j-1,bi,bj) )
          ENDIF
          IF ( bbl_resolvedThk.GT.0. ) volY(i,j) = volY(i,j)
     &       * MIN( bbl_resFac(i,j-1,bi,bj), bbl_resFac(i,j,bi,bj) )
         ENDDO
        ENDDO
#if (defined ALLOW_AUTODIFF_TAMC) && (defined BBL_WITH_STABLE_ADJOINT)
C     stable adjoint: the face volumes (BBL thickness x speed, limiter)
C     are passive too, so the adjoint only carries tracers along the
C     BBL flow of the forward run
        CALL ZERO_ADJ_LOC( 1, volX, myThid )
        CALL ZERO_ADJ_LOC( 1, volY, myThid )
#endif

#ifdef ALLOW_DIAGNOSTICS
C--   Signed face transports (m^3/s) and speeds (m/s), positive towards
C     increasing i or j.
        IF ( useDiagnostics ) THEN
         doDiagTrp = DIAGNOSTICS_IS_ON( 'BBLuTrp ', myThid )
     &          .OR. DIAGNOSTICS_IS_ON( 'BBLvTrp ', myThid )
         doDiagVel = DIAGNOSTICS_IS_ON( 'BBLuVel ', myThid )
     &          .OR. DIAGNOSTICS_IS_ON( 'BBLvVel ', myThid )
         IF ( doDiagTrp ) THEN
          DO j=1-OLy,sNy+OLy
           DO i=1-OLx,sNx+OLx
            diagFld(i,j) = 0. _d 0
            IF ( dirX(i,j,bi,bj).EQ.1 ) diagFld(i,j) = volX(i,j)
     &           / dTtracerLev(bbl_kBot(i-1,j,bi,bj))
            IF ( dirX(i,j,bi,bj).EQ.-1 ) diagFld(i,j) = -volX(i,j)
     &           / dTtracerLev(bbl_kBot(i,j,bi,bj))
           ENDDO
          ENDDO
          CALL DIAGNOSTICS_FILL( diagFld, 'BBLuTrp ',
     &                           0, 1, 2, bi, bj, myThid )
          DO j=1-OLy,sNy+OLy
           DO i=1-OLx,sNx+OLx
            diagFld(i,j) = 0. _d 0
            IF ( dirY(i,j,bi,bj).EQ.1 ) diagFld(i,j) = volY(i,j)
     &           / dTtracerLev(bbl_kBot(i,j-1,bi,bj))
            IF ( dirY(i,j,bi,bj).EQ.-1 ) diagFld(i,j) = -volY(i,j)
     &           / dTtracerLev(bbl_kBot(i,j,bi,bj))
           ENDDO
          ENDDO
          CALL DIAGNOSTICS_FILL( diagFld, 'BBLvTrp ',
     &                           0, 1, 2, bi, bj, myThid )
         ENDIF
         IF ( doDiagVel ) THEN
          DO j=1-OLy,sNy+OLy
           DO i=1-OLx,sNx+OLx
            diagFld(i,j) = dirX(i,j,bi,bj)*velX(i,j,bi,bj)
           ENDDO
          ENDDO
          CALL DIAGNOSTICS_FILL( diagFld, 'BBLuVel ',
     &                           0, 1, 2, bi, bj, myThid )
          DO j=1-OLy,sNy+OLy
           DO i=1-OLx,sNx+OLx
            diagFld(i,j) = dirY(i,j,bi,bj)*velY(i,j,bi,bj)
           ENDDO
          ENDDO
          CALL DIAGNOSTICS_FILL( diagFld, 'BBLvVel ',
     &                           0, 1, 2, bi, bj, myThid )
         ENDIF
        ENDIF
#endif /* ALLOW_DIAGNOSTICS */

C--   Residual water a receiver gives away: resTheta/Salt, or for a
C     two-cell host exTg/exSg (pass 2a-prime, valid in halo).
        DO j=1-OLy,sNy+OLy
         DO i=1-OLx,sNx+OLx
          exT(i,j) = resTheta(i,j)
          exS(i,j) = resSalt (i,j)
          IF ( bbl_kTop(i,j,bi,bj).LT.bbl_kBot(i,j,bi,bj) ) THEN
           exT(i,j) = exTg(i,j,bi,bj)
           exS(i,j) = exSg(i,j,bi,bj)
          ENDIF
         ENDDO
        ENDDO

C--   Tracer tendencies of the bottommost wet cell, and volume and
C     content that each interior cell gives away and receives.
C     Exchanging dVol of donor bbl water against dVol of receiver
C     residual water moves dVol*(bblTracer_d - resTracer_r).
        DO j=1,sNy
         DO i=1,sNx
          sumOut (i,j) = 0. _d 0
          sumIn  (i,j) = 0. _d 0
          inTheta(i,j) = 0. _d 0
          inSalt (i,j) = 0. _d 0
          recvT  (i,j) = 0. _d 0
          recvS  (i,j) = 0. _d 0
          dEtaH  (i,j) = 0. _d 0
         ENDDO
        ENDDO
#ifdef ALLOW_PTRACERS
        IF ( bbl_doPtracers ) THEN
         DO iTr=1,PTRACERS_numInUse
          DO j=1,sNy
           DO i=1,sNx
            inPtr(i,j,iTr) = 0. _d 0
            recvP(i,j,iTr) = 0. _d 0
           ENDDO
          ENDDO
         ENDDO
        ENDIF
#endif /* ALLOW_PTRACERS */
        DO j=1,sNy
         DO i=1,sNx+1
          IF ( volX(i,j) .GT. 0. ) THEN
           IF ( dirX(i,j,bi,bj) .EQ. 1 ) THEN
            id = i-1
            ir = i
           ELSE
            id = i
            ir = i-1
           ENDIF
           CALL BBL_FACE_APPLY(
     I          volX(i,j), id, j, ir, j, bi, bj,
     I          thk, exT, exS,
     U          sumOut, sumIn, inTheta, inSalt, recvT, recvS,
     I          myThid )
#ifdef ALLOW_PTRACERS
           IF ( bbl_doPtracers ) CALL BBL_FACE_APPLY_PTR(
     I          volX(i,j), id, j, ir, j, bi, bj, thk, resThk, exPg,
     U          inPtr, recvP,
     I          myThid )
#endif /* ALLOW_PTRACERS */
          ENDIF
         ENDDO
        ENDDO
C     keep the zonal-face part and restart the sums for the meridional
C     faces (see xSum*)
        DO j=1,sNy
         DO i=1,sNx
          xSumO(i,j) = sumOut (i,j)
          xSumI(i,j) = sumIn  (i,j)
          xInT (i,j) = inTheta(i,j)
          xInS (i,j) = inSalt (i,j)
          xRcT (i,j) = recvT  (i,j)
          xRcS (i,j) = recvS  (i,j)
          xTdT (i,j) = bbl_TendTheta(i,j,bi,bj)
          xTdS (i,j) = bbl_TendSalt (i,j,bi,bj)
          sumOut (i,j) = 0. _d 0
          sumIn  (i,j) = 0. _d 0
          inTheta(i,j) = 0. _d 0
          inSalt (i,j) = 0. _d 0
          recvT  (i,j) = 0. _d 0
          recvS  (i,j) = 0. _d 0
          bbl_TendTheta(i,j,bi,bj) = 0. _d 0
          bbl_TendSalt (i,j,bi,bj) = 0. _d 0
         ENDDO
        ENDDO
#ifdef ALLOW_PTRACERS
        IF ( bbl_doPtracers ) THEN
         DO iTr=1,PTRACERS_numInUse
          DO j=1,sNy
           DO i=1,sNx
            xInP(i,j,iTr) = inPtr(i,j,iTr)
            xRcP(i,j,iTr) = recvP(i,j,iTr)
            xTdP(i,j,iTr) = bbl_TendPtr(i,j,bi,bj,iTr)
            inPtr(i,j,iTr) = 0. _d 0
            recvP(i,j,iTr) = 0. _d 0
            bbl_TendPtr(i,j,bi,bj,iTr) = 0. _d 0
           ENDDO
          ENDDO
         ENDDO
        ENDIF
#endif /* ALLOW_PTRACERS */
        DO j=1,sNy+1
         DO i=1,sNx
          IF ( volY(i,j) .GT. 0. ) THEN
           IF ( dirY(i,j,bi,bj) .EQ. 1 ) THEN
            jd = j-1
            jr = j
           ELSE
            jd = j
            jr = j-1
           ENDIF
           CALL BBL_FACE_APPLY(
     I          volY(i,j), i, jd, i, jr, bi, bj,
     I          thk, exT, exS,
     U          sumOut, sumIn, inTheta, inSalt, recvT, recvS,
     I          myThid )
#ifdef ALLOW_PTRACERS
           IF ( bbl_doPtracers ) CALL BBL_FACE_APPLY_PTR(
     I          volY(i,j), i, jd, i, jr, bi, bj, thk, resThk, exPg,
     U          inPtr, recvP,
     I          myThid )
#endif /* ALLOW_PTRACERS */
          ENDIF
         ENDDO
        ENDDO
C     total = (west + east) + (south + north)
        DO j=1,sNy
         DO i=1,sNx
          sumOut (i,j) = xSumO(i,j) + sumOut (i,j)
          sumIn  (i,j) = xSumI(i,j) + sumIn  (i,j)
          inTheta(i,j) = xInT (i,j) + inTheta(i,j)
          inSalt (i,j) = xInS (i,j) + inSalt (i,j)
          recvT  (i,j) = xRcT (i,j) + recvT  (i,j)
          recvS  (i,j) = xRcS (i,j) + recvS  (i,j)
          bbl_TendTheta(i,j,bi,bj) = xTdT(i,j)
     &                             + bbl_TendTheta(i,j,bi,bj)
          bbl_TendSalt (i,j,bi,bj) = xTdS(i,j)
     &                             + bbl_TendSalt (i,j,bi,bj)
         ENDDO
        ENDDO
#ifdef ALLOW_PTRACERS
        IF ( bbl_doPtracers ) THEN
         DO iTr=1,PTRACERS_numInUse
          DO j=1,sNy
           DO i=1,sNx
            inPtr(i,j,iTr) = xInP(i,j,iTr) + inPtr(i,j,iTr)
            recvP(i,j,iTr) = xRcP(i,j,iTr) + recvP(i,j,iTr)
            bbl_TendPtr(i,j,bi,bj,iTr) = xTdP(i,j,iTr)
     &                                 + bbl_TendPtr(i,j,bi,bj,iTr)
           ENDDO
          ENDDO
         ENDDO
        ENDIF
#endif /* ALLOW_PTRACERS */

C--   Two-cell host: keep the BBL state before the lateral update.
        DO j=1,sNy
         DO i=1,sNx
          eOld (i,j) = bbl_eta  (i,j,bi,bj)
          bTOld(i,j) = bbl_theta(i,j,bi,bj)
          bSOld(i,j) = bbl_salt (i,j,bi,bj)
         ENDDO
        ENDDO
#ifdef ALLOW_PTRACERS
        IF ( bbl_doPtracers ) THEN
         DO iTr=1,PTRACERS_numInUse
          DO j=1,sNy
           DO i=1,sNx
            bPOld(i,j,iTr) = bbl_ptr(i,j,bi,bj,iTr)
           ENDDO
          ENDDO
         ENDDO
        ENDIF
#endif /* ALLOW_PTRACERS */

C--   Adjust bbl thickness and tracer properties of interior cells.
        DO j=1,sNy
         DO i=1,sNx
          IF ( sumOut(i,j).GT.0. .OR. sumIn(i,j).GT.0. ) THEN
           tmpVol = bbl_eta(i,j,bi,bj)*rA(i,j,bi,bj) - sumOut(i,j)
           etaNew = ( tmpVol + sumIn(i,j) ) / rA(i,j,bi,bj)
           IF ( etaNew .LT. 0.0001 ) THEN
            bbl_eta  (i,j,bi,bj) = 0. _d 0
            bbl_theta(i,j,bi,bj) = tLoc(i,j)
            bbl_salt (i,j,bi,bj) = sLoc(i,j)
#ifdef ALLOW_PTRACERS
            IF ( bbl_doPtracers ) THEN
             kBot = max(1,bbl_kBot(i,j,bi,bj))
             DO iTr=1,PTRACERS_numInUse
              bbl_ptr(i,j,bi,bj,iTr) = pTracer(i,j,kBot,bi,bj,iTr)
             ENDDO
            ENDIF
#endif /* ALLOW_PTRACERS */
           ELSE
            IF ( sumIn(i,j) .GT. 0. ) THEN
             bbl_theta(i,j,bi,bj) =
     &            ( tmpVol*bbl_theta(i,j,bi,bj) + inTheta(i,j) )
     &            / ( etaNew*rA(i,j,bi,bj) )
             bbl_salt (i,j,bi,bj) =
     &            ( tmpVol*bbl_salt (i,j,bi,bj) + inSalt (i,j) )
     &            / ( etaNew*rA(i,j,bi,bj) )
#ifdef ALLOW_PTRACERS
             IF ( bbl_doPtracers ) THEN
              DO iTr=1,PTRACERS_numInUse
               bbl_ptr(i,j,bi,bj,iTr) =
     &            ( tmpVol*bbl_ptr(i,j,bi,bj,iTr) + inPtr(i,j,iTr) )
     &            / ( etaNew*rA(i,j,bi,bj) )
              ENDDO
             ENDIF
#endif /* ALLOW_PTRACERS */
            ENDIF
            bbl_eta(i,j,bi,bj) = etaNew
           ENDIF
          ENDIF
         ENDDO
        ENDDO

C--   Entrainment of residual water into a moving BBL that is denser
C     than its cell: E(Ri) = (0.08-0.1*Ri)/(1+5*Ri) for Ri < 0.8
C     (Turner 1986), w_E = E*U. Mixes within the bottommost cell only,
C     so it does not change the cell's tracer content.
        IF ( bbl_selectEntrain .EQ. 1 ) THEN
         DO j=1,sNy
          DO i=1,sNx
           kBot = bbl_kBot(i,j,bi,bj)
           IF ( kBot.GT.0 .AND. bbl_eta(i,j,bi,bj).GT.0. ) THEN
            uEnt = 0. _d 0
            IF ( bbl_entRelVel ) THEN
C     BBL face velocity (dir x speed) relative to the resolved velocity
C     of that face at the shallower bottom level of its two cells
             IF ( dirX(i  ,j,bi,bj).NE.0 ) THEN
              kf = MIN( bbl_kBot(i-1,j,bi,bj), kBot )
              uEnt = MAX( uEnt, ABS( dirX(i,j,bi,bj)*velX(i,j,bi,bj)
     &                             - uVel(i,j,kf,bi,bj) ) )
             ENDIF
             IF ( dirX(i+1,j,bi,bj).NE.0 ) THEN
              kf = MIN( bbl_kBot(i+1,j,bi,bj), kBot )
              uEnt = MAX( uEnt, ABS( dirX(i+1,j,bi,bj)
     &                             *velX(i+1,j,bi,bj)
     &                             - uVel(i+1,j,kf,bi,bj) ) )
             ENDIF
             IF ( dirY(i,j  ,bi,bj).NE.0 ) THEN
              kf = MIN( bbl_kBot(i,j-1,bi,bj), kBot )
              uEnt = MAX( uEnt, ABS( dirY(i,j,bi,bj)*velY(i,j,bi,bj)
     &                             - vVel(i,j,kf,bi,bj) ) )
             ENDIF
             IF ( dirY(i,j+1,bi,bj).NE.0 ) THEN
              kf = MIN( bbl_kBot(i,j+1,bi,bj), kBot )
              uEnt = MAX( uEnt, ABS( dirY(i,j+1,bi,bj)
     &                             *velY(i,j+1,bi,bj)
     &                             - vVel(i,j+1,kf,bi,bj) ) )
             ENDIF
            ELSE
             IF ( dirX(i  ,j,bi,bj).NE.0 )
     &            uEnt = MAX( uEnt, velX(i  ,j,bi,bj) )
             IF ( dirX(i+1,j,bi,bj).NE.0 )
     &            uEnt = MAX( uEnt, velX(i+1,j,bi,bj) )
             IF ( dirY(i,j  ,bi,bj).NE.0 )
     &            uEnt = MAX( uEnt, velY(i,j  ,bi,bj) )
             IF ( dirY(i,j+1,bi,bj).NE.0 )
     &            uEnt = MAX( uEnt, velY(i,j+1,bi,bj) )
            ENDIF
            IF ( bbl_resolvedThk.GT.0. )
     &           uEnt = uEnt*bbl_resFac(i,j,bi,bj)
            gPrime = gravity*recip_rhoConst
     &             * ( rhoBBL(i,j) - rhoLoc(i,j) )
            IF ( uEnt.GT.0. .AND. gPrime.GT.0. ) THEN
             riB = gPrime*bbl_eta(i,j,bi,bj) / ( uEnt*uEnt )
             IF ( riB .LT. 0.8 _d 0 ) wEnt(i,j) = uEnt
     &            * ( 0.08 _d 0 - 0.1 _d 0*riB )
     &            / ( 1. _d 0 + 5. _d 0*riB )
C     fade out near neutral density (E is largest as gPrime -> 0)
             IF ( bbl_gpTaper.GT.0. ) wEnt(i,j) = wEnt(i,j)
     &            * MIN( 1. _d 0, gPrime/bbl_gpTaper )
            ENDIF
           ENDIF
          ENDDO
         ENDDO
#if (defined ALLOW_AUTODIFF_TAMC) && (defined BBL_WITH_STABLE_ADJOINT)
C     stable adjoint: no sensitivity through the entrainment speed
         CALL ZERO_ADJ_LOC( 1, wEnt, myThid )
#endif
         DO j=1,sNy
          DO i=1,sNx
           kBot = bbl_kBot(i,j,bi,bj)
           twoCell = bbl_kTop(i,j,bi,bj).LT.kBot
           IF ( twoCell .AND. bbl_eta(i,j,bi,bj).GT.0. ) THEN
C     two-cell host: entrain from the residual stack in the final
C     host update below
            dEtaH(i,j) = MAX( 0. _d 0, MIN( wEnt(i,j)*dTtracerLev(kBot),
     &                        thkH(i,j) - bbl_eta(i,j,bi,bj) ) )
           ELSEIF ( kBot.GT.0 .AND. bbl_eta(i,j,bi,bj).GT.0. ) THEN
            kBotDt = dTtracerLev(kBot)
            dEta = MIN( wEnt(i,j)*kBotDt,
     &                  thk(i,j) - bbl_eta(i,j,bi,bj) )
            IF ( dEta .GT. 0. ) THEN
C     residual water after this step's BBL tendency of the cell
             cellT = tLoc(i,j) + bbl_TendTheta(i,j,bi,bj)*kBotDt
             cellS = sLoc(i,j) + bbl_TendSalt (i,j,bi,bj)*kBotDt
             tmpVol = thk(i,j) - bbl_eta(i,j,bi,bj)
             bbl_theta(i,j,bi,bj) = ( bbl_eta(i,j,bi,bj)
     &            * bbl_theta(i,j,bi,bj) + dEta
     &            * ( cellT*thk(i,j)
     &              - bbl_theta(i,j,bi,bj)*bbl_eta(i,j,bi,bj) )/tmpVol )
     &            / ( bbl_eta(i,j,bi,bj) + dEta )
             bbl_salt (i,j,bi,bj) = ( bbl_eta(i,j,bi,bj)
     &            * bbl_salt (i,j,bi,bj) + dEta
     &            * ( cellS*thk(i,j)
     &              - bbl_salt (i,j,bi,bj)*bbl_eta(i,j,bi,bj) )/tmpVol )
     &            / ( bbl_eta(i,j,bi,bj) + dEta )
#ifdef ALLOW_PTRACERS
             IF ( bbl_doPtracers ) THEN
              DO iTr=1,PTRACERS_numInUse
               cellP = pTracer(i,j,kBot,bi,bj,iTr)
     &               + bbl_TendPtr(i,j,bi,bj,iTr)*PTRACERS_dTLev(kBot)
               bbl_ptr(i,j,bi,bj,iTr) = ( bbl_eta(i,j,bi,bj)
     &            * bbl_ptr(i,j,bi,bj,iTr) + dEta
     &            * ( cellP*thk(i,j)
     &            - bbl_ptr(i,j,bi,bj,iTr)*bbl_eta(i,j,bi,bj) )/tmpVol )
     &            / ( bbl_eta(i,j,bi,bj) + dEta )
              ENDDO
             ENDIF
#endif /* ALLOW_PTRACERS */
             bbl_eta(i,j,bi,bj) = bbl_eta(i,j,bi,bj) + dEta
            ENDIF
           ENDIF
          ENDDO
         ENDDO
        ENDIF
C--   Two-cell host: BBL entrainment and the T/S of both host levels.
C     The residual stack after the lateral exchange is, bottom to top:
C     the water received from receivers (vOut, content recvT/S), then
C     the frozen residual stack without its lowest vIn (given away).
C     Entrainment takes dEtaH from the bottom of that stack. The final
C     BBL (bottom up, uniform T/S) and the remaining stack then fill
C     the two levels, and the tendencies follow from the change of
C     each level content. The bottom level also gets the brine
C     content brT/brS from pkg/salt_plume, so it is included here.
        DO j=1,sNy
         DO i=1,sNx
          kBot = bbl_kBot(i,j,bi,bj)
          IF ( bbl_kTop(i,j,bi,bj).LT.kBot .AND. ( sumOut(i,j).GT.0.
     &         .OR. sumIn(i,j).GT.0. .OR. dEtaH(i,j).GT.0.
     &         .OR. brT(i,j,bi,bj).NE.0. .OR. brS(i,j,bi,bj).NE.0. ) )
     &         THEN
           kBotDt = dTtracerLev(kBot)
           CALL BBL_HOST_STACK( i, j, bi, bj,
     I          eOld(i,j), bTOld(i,j), bSOld(i,j),
     I          brT(i,j,bi,bj), brS(i,j,bi,bj),
     O          h1, h2, r1, r2, q1T, q2T, q1S, q2S,
     O          o1T, o2T, o1S, o2S,
     I          myThid )
C     level contents (per area) at the start of the step, with brine
           c1T = tLoc(i,j)*h1 + brT(i,j,bi,bj)
           c1S = sLoc(i,j)*h1 + brS(i,j,bi,bj)
           c2T = theta(i,j,kBot-1,bi,bj)*h2
           c2S = salt (i,j,kBot-1,bi,bj)*h2
           vIn  = sumIn (i,j)*recip_rA(i,j,bi,bj)
           vOut = sumOut(i,j)*recip_rA(i,j,bi,bj)
C     a BBL thinner than 1e-4 m after the lateral update was reset above
C     (bbl_eta = 0): its water (vD, content cDT/cDS) joins the bottom of
C     the residual stack
           vD  = 0. _d 0
           cDT = 0. _d 0
           cDS = 0. _d 0
           IF ( bbl_eta(i,j,bi,bj).EQ.0. ) THEN
            vD = MAX( 0. _d 0, eOld(i,j) - vOut + vIn )
            IF ( vD.GT.0. ) THEN
             cDT = ( eOld(i,j) - vOut )*bTOld(i,j)
     &           + inTheta(i,j)*recip_rA(i,j,bi,bj)
             cDS = ( eOld(i,j) - vOut )*bSOld(i,j)
     &           + inSalt (i,j)*recip_rA(i,j,bi,bj)
            ENDIF
           ENDIF
C     entrained water: first from the received water, then from the
C     frozen stack above what was given away
           xO = MIN( dEtaH(i,j), vOut )
           aT = 0. _d 0
           aS = 0. _d 0
           IF ( vOut.GT.0. ) THEN
            aT = recvT(i,j)*recip_rA(i,j,bi,bj)/vOut
            aS = recvS(i,j)*recip_rA(i,j,bi,bj)/vOut
           ENDIF
           s0 = vIn + dEtaH(i,j) - xO
           CALL BBL_STACK_SLICE( vIn, dEtaH(i,j)-xO, r1, r2,
     &                           q1T, q2T, cT )
           CALL BBL_STACK_SLICE( vIn, dEtaH(i,j)-xO, r1, r2,
     &                           q1S, q2S, cS )
C     final BBL (after the lateral update above, plus entrainment)
           eF = bbl_eta(i,j,bi,bj) + dEtaH(i,j)
           IF ( eF.GT.0. ) THEN
            bTF = ( bbl_eta(i,j,bi,bj)*bbl_theta(i,j,bi,bj)
     &            + xO*aT + cT ) / eF
            bSF = ( bbl_eta(i,j,bi,bj)*bbl_salt (i,j,bi,bj)
     &            + xO*aS + cS ) / eF
           ELSE
            bTF = bbl_theta(i,j,bi,bj)
            bSF = bbl_salt (i,j,bi,bj)
           ENDIF
           eF1 = MIN( eF, h1 )
           eF2 = MAX( 0. _d 0, eF - h1 )
C     remaining stack: reset BBL water (vD), received water left (vA),
C     then the frozen stack from s0 up; its lowest w1 = h1 - eF1 fills
C     level 1
           vA = vOut - xO
           w1 = h1 - eF1
           CALL BBL_STACK_SLICE( s0, r1+r2-s0, r1, r2, q1T, q2T, fTotT )
           CALL BBL_STACK_SLICE( s0, r1+r2-s0, r1, r2, q1S, q2S, fTotS )
           fTotT = fTotT + vA*aT + cDT
           fTotS = fTotS + vA*aS + cDS
           f1T = 0. _d 0
           f1S = 0. _d 0
           IF ( vD.GT.0. ) THEN
            aD  = MIN( w1, vD )
            f1T = aD*cDT/vD
            f1S = aD*cDS/vD
            w1  = w1 - aD
           ENDIF
           f1T = f1T + MIN( w1, vA )*aT
           f1S = f1S + MIN( w1, vA )*aS
           IF ( w1.GT.vA ) THEN
            CALL BBL_STACK_SLICE( s0, w1-vA, r1, r2, q1T, q2T, cT )
            CALL BBL_STACK_SLICE( s0, w1-vA, r1, r2, q1S, q2S, cS )
            f1T = f1T + cT
            f1S = f1S + cS
           ENDIF
C     content outside the stack (o_k) stays in level k
           f1T   = f1T   + o1T
           f1S   = f1S   + o1S
           fTotT = fTotT + o1T + o2T
           fTotS = fTotS + o1S + o2S
           bbl_TendTheta (i,j,bi,bj) = ( bTF*eF1 + f1T - c1T )
     &                                 / ( h1*kBotDt )
           bbl_TendSalt  (i,j,bi,bj) = ( bSF*eF1 + f1S - c1S )
     &                                 / ( h1*kBotDt )
           bbl_TendTheta2(i,j,bi,bj) = ( bTF*eF2 + fTotT - f1T - c2T )
     &                                 / ( h2*kBotDt )
           bbl_TendSalt2 (i,j,bi,bj) = ( bSF*eF2 + fTotS - f1S - c2S )
     &                                 / ( h2*kBotDt )
#ifdef ALLOW_PTRACERS
C     passive tracers: the same host update as T/S
           IF ( bbl_doPtracers ) THEN
            dtP = PTRACERS_dTLev(kBot)
            DO iTr=1,PTRACERS_numInUse
             c1P = pTracer(i,j,kBot  ,bi,bj,iTr)*h1
             c2P = pTracer(i,j,kBot-1,bi,bj,iTr)*h2
             CALL BBL_HOST_STACK1( h1, h2, eOld(i,j), bPOld(i,j,iTr),
     I            c1P, c2P,
     O            r1, r2, q1P, q2P, o1P, o2P )
             aP = 0. _d 0
             IF ( vOut.GT.0. )
     &            aP = recvP(i,j,iTr)*recip_rA(i,j,bi,bj)/vOut
             CALL BBL_STACK_SLICE( vIn, dEtaH(i,j)-xO, r1, r2,
     &                             q1P, q2P, cP )
             bPF = bbl_ptr(i,j,bi,bj,iTr)
             IF ( eF.GT.0. ) bPF = ( bbl_eta(i,j,bi,bj)
     &            *bbl_ptr(i,j,bi,bj,iTr) + xO*aP + cP ) / eF
             cDP = 0. _d 0
             IF ( vD.GT.0. ) cDP = ( eOld(i,j) - vOut )*bPOld(i,j,iTr)
     &                           + inPtr(i,j,iTr)*recip_rA(i,j,bi,bj)
             CALL BBL_STACK_SLICE( s0, r1+r2-s0, r1, r2,
     &                             q1P, q2P, fTotP )
             fTotP = fTotP + vA*aP + cDP + o1P + o2P
             wP  = h1 - eF1
             f1P = 0. _d 0
             IF ( vD.GT.0. ) THEN
              f1P = MIN( wP, vD )*cDP/vD
              wP  = wP - MIN( wP, vD )
             ENDIF
             f1P = f1P + MIN( wP, vA )*aP
             IF ( wP.GT.vA ) THEN
              CALL BBL_STACK_SLICE( s0, wP-vA, r1, r2, q1P, q2P, cP )
              f1P = f1P + cP
             ENDIF
             f1P = f1P + o1P
             bbl_TendPtr (i,j,bi,bj,iTr) = ( bPF*eF1 + f1P - c1P )
     &                                     / ( h1*dtP )
             bbl_TendPtr2(i,j,bi,bj,iTr) = ( bPF*eF2 + fTotP - f1P
     &                                       - c2P ) / ( h2*dtP )
             bbl_ptr(i,j,bi,bj,iTr) = bPF
            ENDDO
           ENDIF
#endif /* ALLOW_PTRACERS */
           bbl_eta  (i,j,bi,bj) = eF
           bbl_theta(i,j,bi,bj) = bTF
           bbl_salt (i,j,bi,bj) = bSF
          ENDIF
         ENDDO
        ENDDO

#ifdef ALLOW_DIAGNOSTICS
        IF ( useDiagnostics ) CALL DIAGNOSTICS_FILL( wEnt, 'BBLwEnt ',
     &                                   0, 1, 2, bi, bj, myThid )
#endif /* ALLOW_DIAGNOSTICS */

C--   end bi,bj loops.
       ENDDO
      ENDDO

      CALL EXCH_XY_RL( bbl_eta      , myThid )
      CALL EXCH_XY_RL( bbl_theta    , myThid )
      CALL EXCH_XY_RL( bbl_salt     , myThid )
      CALL EXCH_XY_RL( bbl_TendTheta, myThid )
      CALL EXCH_XY_RL( bbl_TendSalt , myThid )
      IF ( bbl_hostMinThk.GT.0. ) THEN
       CALL EXCH_XY_RL( bbl_TendTheta2, myThid )
       CALL EXCH_XY_RL( bbl_TendSalt2 , myThid )
      ENDIF
#ifdef ALLOW_PTRACERS
      IF ( bbl_doPtracers ) THEN
       DO iTr=1,PTRACERS_numInUse
        CALL EXCH_XY_RL( bbl_ptr    (1-OLx,1-OLy,1,1,iTr), myThid )
        CALL EXCH_XY_RL( bbl_TendPtr(1-OLx,1-OLy,1,1,iTr), myThid )
        IF ( bbl_hostMinThk.GT.0. )
     &   CALL EXCH_XY_RL( bbl_TendPtr2(1-OLx,1-OLy,1,1,iTr), myThid )
       ENDDO
      ENDIF
#endif /* ALLOW_PTRACERS */

#ifdef BBL_CHECK_BUDGET
C--   BBL lateral exchange only moves T/S between bottom cells, so the
C     volume-weighted sum of its tendencies over the domain should be 0.
      DO bj=myByLo(myThid),myByHi(myThid)
       DO bi=myBxLo(myThid),myBxHi(myThid)
        tileSumT(bi,bj) = 0. _d 0
        tileSumS(bi,bj) = 0. _d 0
        tileAbsT(bi,bj) = 0. _d 0
        tileAbsS(bi,bj) = 0. _d 0
        DO j=1,sNy
         DO i=1,sNx
          k = bbl_kBot(i,j,bi,bj)
          IF ( k .GT. 0 ) THEN
           vol = rA(i,j,bi,bj)*drF(k)*hFacC(i,j,k,bi,bj)
     &         * dTtracerLev(k)
           tileSumT(bi,bj) = tileSumT(bi,bj)
     &                     + bbl_TendTheta(i,j,bi,bj)*vol
           tileSumS(bi,bj) = tileSumS(bi,bj)
     &                     + bbl_TendSalt(i,j,bi,bj)*vol
           tileAbsT(bi,bj) = tileAbsT(bi,bj)
     &                     + ABS(bbl_TendTheta(i,j,bi,bj))*vol
           tileAbsS(bi,bj) = tileAbsS(bi,bj)
     &                     + ABS(bbl_TendSalt(i,j,bi,bj))*vol
           IF ( bbl_kTop(i,j,bi,bj).LT.k ) THEN
            vol = rA(i,j,bi,bj)*drF(k-1)*hFacC(i,j,k-1,bi,bj)
     &          * dTtracerLev(k-1)
            tileSumT(bi,bj) = tileSumT(bi,bj)
     &                      + bbl_TendTheta2(i,j,bi,bj)*vol
            tileSumS(bi,bj) = tileSumS(bi,bj)
     &                      + bbl_TendSalt2(i,j,bi,bj)*vol
            tileAbsT(bi,bj) = tileAbsT(bi,bj)
     &                      + ABS(bbl_TendTheta2(i,j,bi,bj))*vol
            tileAbsS(bi,bj) = tileAbsS(bi,bj)
     &                      + ABS(bbl_TendSalt2(i,j,bi,bj))*vol
           ENDIF
          ENDIF
         ENDDO
        ENDDO
       ENDDO
      ENDDO
      CALL GLOBAL_SUM_TILE_RL( tileSumT, sumT, myThid )
      CALL GLOBAL_SUM_TILE_RL( tileSumS, sumS, myThid )
      CALL GLOBAL_SUM_TILE_RL( tileAbsT, absT, myThid )
      CALL GLOBAL_SUM_TILE_RL( tileAbsS, absS, myThid )
      _BEGIN_MASTER( myThid )
      WRITE(msgBuf,'(A,I10,1P4E14.6)')
     &     'BBL_BUDGET it,sumT,absT,sumS,absS',
     &     myIter, sumT, absT, sumS, absS
      CALL PRINT_MESSAGE( msgBuf, standardMessageUnit,
     &                    SQUEEZE_RIGHT, myThid )
      _END_MASTER( myThid )
#ifdef ALLOW_PTRACERS
      IF ( bbl_doPtracers ) THEN
       DO iTr=1,PTRACERS_numInUse
        DO bj=myByLo(myThid),myByHi(myThid)
         DO bi=myBxLo(myThid),myBxHi(myThid)
          tileSumT(bi,bj) = 0. _d 0
          tileAbsT(bi,bj) = 0. _d 0
          DO j=1,sNy
           DO i=1,sNx
            k = bbl_kBot(i,j,bi,bj)
            IF ( k .GT. 0 ) THEN
             vol = rA(i,j,bi,bj)*drF(k)*hFacC(i,j,k,bi,bj)
     &           * PTRACERS_dTLev(k)
             tileSumT(bi,bj) = tileSumT(bi,bj)
     &                       + bbl_TendPtr(i,j,bi,bj,iTr)*vol
             tileAbsT(bi,bj) = tileAbsT(bi,bj)
     &                       + ABS(bbl_TendPtr(i,j,bi,bj,iTr))*vol
             IF ( bbl_kTop(i,j,bi,bj).LT.k ) THEN
              vol = rA(i,j,bi,bj)*drF(k-1)*hFacC(i,j,k-1,bi,bj)
     &            * PTRACERS_dTLev(k-1)
              tileSumT(bi,bj) = tileSumT(bi,bj)
     &                        + bbl_TendPtr2(i,j,bi,bj,iTr)*vol
              tileAbsT(bi,bj) = tileAbsT(bi,bj)
     &                        + ABS(bbl_TendPtr2(i,j,bi,bj,iTr))*vol
             ENDIF
            ENDIF
           ENDDO
          ENDDO
         ENDDO
        ENDDO
        CALL GLOBAL_SUM_TILE_RL( tileSumT, sumT, myThid )
        CALL GLOBAL_SUM_TILE_RL( tileAbsT, absT, myThid )
        _BEGIN_MASTER( myThid )
        WRITE(msgBuf,'(A,I10,I4,1P2E14.6)')
     &       'BBL_BUDGET_PTR it,iTr,sum,abs', myIter, iTr, sumT, absT
        CALL PRINT_MESSAGE( msgBuf, standardMessageUnit,
     &                      SQUEEZE_RIGHT, myThid )
        _END_MASTER( myThid )
       ENDDO
      ENDIF
#endif /* ALLOW_PTRACERS */
#endif /* BBL_CHECK_BUDGET */

      RETURN
      END

C---+----1----+----2----+----3----+----4----+----5----+----6----+----7-|--+----|
CBOP
C     !ROUTINE: BBL_FACE_APPLY

C     !INTERFACE:
      SUBROUTINE BBL_FACE_APPLY(
     I        dVol, id, jd, ir, jr, bi, bj,
     I        thk, resTheta, resSalt,
     U        sumOut, sumIn, inTheta, inSalt, recvT, recvS,
     I        myThid )

C     !DESCRIPTION:
C     Add the effect of a volume dVol of donor (id,jd) bbl water
C     exchanged against receiver (ir,jr) residual water: T/S tendency
C     of both bottommost wet cells, and the volume and T/S content
C     given away / received, for whichever of the two cells is in the
C     tile interior.

C     !USES:
      IMPLICIT NONE
#include "SIZE.h"
#include "EEPARAMS.h"
#include "PARAMS.h"
#include "GRID.h"
#include "BBL.h"

C     !INPUT/OUTPUT PARAMETERS:
C     dVol      :: exchanged volume (m^3)
C     id,jd     :: donor cell indices
C     ir,jr     :: receiver cell indices
C     bi,bj     :: tile indices
C     thk       :: thickness of bottommost wet grid cell
C     resTheta  :: Theta of residual volume
C     resSalt   :: Salt of residual volume
C     sumOut    :: total volume a cell gives away
C     sumIn     :: total volume a cell receives
C     inTheta   :: received theta content
C     inSalt    :: received salt content
C     recvT,S   :: T/S content of the residual water a donor receives
C     myThid    :: my Thread Id number
      _RL     dVol
      INTEGER id, jd, ir, jr, bi, bj
      _RL     thk     (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     resTheta(1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     resSalt (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     sumOut  (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     sumIn   (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     inTheta (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     inSalt  (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     recvT   (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     recvS   (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      INTEGER myThid
CEOP

C     !LOCAL VARIABLES:
C     tendT,tendS :: T/S content moved per unit time
C     inD, inR    :: donor / receiver cell is in the tile interior
C     dtD, dtR    :: tracer time step at donor / receiver bottom level
      _RL     tendT, tendS, dtD, dtR
      LOGICAL inD, inR

      inD = id.GE.1 .AND. id.LE.sNx .AND. jd.GE.1 .AND. jd.LE.sNy
      inR = ir.GE.1 .AND. ir.LE.sNx .AND. jr.GE.1 .AND. jr.LE.sNy

C     The tendency of each cell is applied over the tracer time step of
C     its own level, so both get exactly dVol*(bblTracer_d-resTracer_r)
C     (conservative, and consistent with the bbl_eta update).
      dtD = dTtracerLev(bbl_kBot(id,jd,bi,bj))
      dtR = dTtracerLev(bbl_kBot(ir,jr,bi,bj))

      IF ( inD ) THEN
       tendT = dVol * (bbl_theta(id,jd,bi,bj) - resTheta(ir,jr)) / dtD
       tendS = dVol * (bbl_salt (id,jd,bi,bj) - resSalt (ir,jr)) / dtD
       bbl_TendTheta(id,jd,bi,bj) = bbl_TendTheta(id,jd,bi,bj)
     &      - tendT / rA(id,jd,bi,bj) / thk(id,jd)
       bbl_TendSalt (id,jd,bi,bj) = bbl_TendSalt (id,jd,bi,bj)
     &      - tendS / rA(id,jd,bi,bj) / thk(id,jd)
       sumOut(id,jd) = sumOut(id,jd) + dVol
       recvT (id,jd) = recvT (id,jd) + dVol*resTheta(ir,jr)
       recvS (id,jd) = recvS (id,jd) + dVol*resSalt (ir,jr)
      ENDIF
      IF ( inR ) THEN
       tendT = dVol * (bbl_theta(id,jd,bi,bj) - resTheta(ir,jr)) / dtR
       tendS = dVol * (bbl_salt (id,jd,bi,bj) - resSalt (ir,jr)) / dtR
       bbl_TendTheta(ir,jr,bi,bj) = bbl_TendTheta(ir,jr,bi,bj)
     &      + tendT / rA(ir,jr,bi,bj) / thk(ir,jr)
       bbl_TendSalt (ir,jr,bi,bj) = bbl_TendSalt (ir,jr,bi,bj)
     &      + tendS / rA(ir,jr,bi,bj) / thk(ir,jr)
       sumIn  (ir,jr) = sumIn  (ir,jr) + dVol
       inTheta(ir,jr) = inTheta(ir,jr) + dVol*bbl_theta(id,jd,bi,bj)
       inSalt (ir,jr) = inSalt (ir,jr) + dVol*bbl_salt (id,jd,bi,bj)
      ENDIF

      RETURN
      END

C---+----1----+----2----+----3----+----4----+----5----+----6----+----7-|--+----|
CBOP
C     !ROUTINE: BBL_BOTTOM_STATE

C     !INTERFACE:
      SUBROUTINE BBL_BOTTOM_STATE( bi, bj,
     O       tLoc, sLoc, thk, resThk, resTheta, resSalt, rhoLoc, rhoBBL,
     I       myThid )

C     !DESCRIPTION:
C     T/S, thickness and density of the bottommost wet cell, and
C     thickness and T/S of its residual (non-BBL) volume.

C     !USES:
      IMPLICIT NONE
#include "SIZE.h"
#include "EEPARAMS.h"
#include "PARAMS.h"
#include "GRID.h"
#include "DYNVARS.h"
#include "BBL.h"

C     !INPUT/OUTPUT PARAMETERS:
      INTEGER bi, bj, myThid
      _RL     tLoc    (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     sLoc    (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     thk     (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     resThk  (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     resTheta(1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     resSalt (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     rhoLoc  (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     rhoBBL  (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
CEOP

C     !LOCAL VARIABLES:
      INTEGER i, j, kBot
      _RL     h2

        DO j=1-OLy,sNy+OLy
         DO i=1-OLx,sNx+OLx
          kBot        = max(1,bbl_kBot(i,j,bi,bj))
          tLoc(i,j)   = theta(i,j,kBot,bi,bj)
          sLoc(i,j)   = salt (i,j,kBot,bi,bj)
          thk(i,j)    = drF(kBot) * hFacC(i,j,kBot,bi,bj)
          IF ( bbl_kTop(i,j,bi,bj).LT.bbl_kBot(i,j,bi,bj) ) THEN
C     two-cell host: residual volume and mean T/S over both cells
           h2 = drF(kBot-1) * hFacC(i,j,kBot-1,bi,bj)
           resThk(i,j) = thk(i,j) + h2 - bbl_eta(i,j,bi,bj)
           IF ( resThk(i,j).GT.0. ) THEN
            resTheta(i,j) = ( tLoc(i,j)*thk(i,j)
     &           + theta(i,j,kBot-1,bi,bj)*h2
     &           - bbl_theta(i,j,bi,bj)*bbl_eta(i,j,bi,bj) )/resThk(i,j)
            resSalt (i,j) = ( sLoc(i,j)*thk(i,j)
     &           + salt (i,j,kBot-1,bi,bj)*h2
     &           - bbl_salt (i,j,bi,bj)*bbl_eta(i,j,bi,bj) )/resThk(i,j)
           ELSE
            resThk  (i,j) = 0. _d 0
            resTheta(i,j) = tLoc(i,j)
            resSalt (i,j) = sLoc(i,j)
           ENDIF
          ELSE
          resThk(i,j) = thk(i,j) - bbl_eta(i,j,bi,bj)
          IF ( bbl_kBot(i,j,bi,bj).GT.0 .AND. resThk(i,j).GT.0. ) THEN
           resTheta(i,j) = ( tLoc(i,j)*thk(i,j)
     &          - bbl_theta(i,j,bi,bj)*bbl_eta(i,j,bi,bj) )/resThk(i,j)
           resSalt (i,j) = ( sLoc(i,j)*thk(i,j)
     &          - bbl_salt (i,j,bi,bj)*bbl_eta(i,j,bi,bj) )/resThk(i,j)
          ELSE
           resThk  (i,j) = 0. _d 0
           resTheta(i,j) = tLoc(i,j)
           resSalt (i,j) = sLoc(i,j)
          ENDIF
          ENDIF
          rhoLoc(i,j) = rhoInSitu(i,j,kBot,bi,bj)
          IF ( kBot .EQ. Nr ) THEN
           rhoBBL(i,j) = bbl_rho_nr(i,j,bi,bj)
          ELSE
           rhoBBL(i,j) = rhoInSitu(i,j,kBot+1,bi,bj)
          ENDIF
         ENDDO
        ENDDO


      RETURN
      END

C---+----1----+----2----+----3----+----4----+----5----+----6----+----7-|--+----|
CBOP
C     !ROUTINE: BBL_RAW_VOLUMES

C     !INTERFACE:
      SUBROUTINE BBL_RAW_VOLUMES( bi, bj,
     I       dirX, dirY, velX, velY, resThk,
     O       volX, volY, sumOut, sumIn,
     I       myThid )

C     !DESCRIPTION:
C     Volume exchanged through each active face before the limiter, and
C     the total volume each cell gives away / receives.

C     !USES:
      IMPLICIT NONE
#include "SIZE.h"
#include "EEPARAMS.h"
#include "PARAMS.h"
#include "GRID.h"
#include "BBL.h"

C     !INPUT/OUTPUT PARAMETERS:
      INTEGER bi, bj, myThid
      INTEGER dirX    (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      INTEGER dirY    (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     velX    (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     velY    (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     resThk  (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     volX    (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     volY    (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     sumOut  (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     sumIn   (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
CEOP

C     !LOCAL VARIABLES:
C     xO, xI    :: zonal-face part of sumOut, sumIn (summed first, then
C                  the meridional part is added: mirror-exact in x, y)
      INTEGER i, j, id, jd, ir, jr
      _RL     xO (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     xI (1-OLx:sNx+OLx,1-OLy:sNy+OLy)

      DO j=1-OLy,sNy+OLy
       DO i=1-OLx,sNx+OLx
        volX  (i,j) = 0. _d 0
        volY  (i,j) = 0. _d 0
        sumOut(i,j) = 0. _d 0
        sumIn (i,j) = 0. _d 0
       ENDDO
      ENDDO

C--   Unlimited volume transport through each active face: each face
C     on its own may move at most half the donor bbl volume and half
C     the receiver residual volume (as in the original scheme).
        DO j=1-OLy,sNy+OLy
         DO i=2-OLx,sNx+OLx
          IF ( dirX(i,j) .NE. 0 ) THEN
           IF ( dirX(i,j) .EQ. 1 ) THEN
            id = i-1
            ir = i
           ELSE
            id = i
            ir = i-1
           ENDIF
           volX(i,j) = max( 0. _d 0, min(
     &          bbl_eta(id,j,bi,bj) * rA(id,j,bi,bj) * 0.5 _d 0,
     &          resThk(ir,j) * rA(ir,j,bi,bj) * 0.5 _d 0,
     &          dyG(i,j,bi,bj)*bbl_eta(id,j,bi,bj)*velX(i,j)
     &          *dTtracerLev(bbl_kBot(id,j,bi,bj)) ))
           sumOut(id,j) = sumOut(id,j) + volX(i,j)
           sumIn (ir,j) = sumIn (ir,j) + volX(i,j)
          ENDIF
         ENDDO
        ENDDO
        DO j=1-OLy,sNy+OLy
         DO i=1-OLx,sNx+OLx
          xO(i,j) = sumOut(i,j)
          xI(i,j) = sumIn (i,j)
          sumOut(i,j) = 0. _d 0
          sumIn (i,j) = 0. _d 0
         ENDDO
        ENDDO
        DO j=2-OLy,sNy+OLy
         DO i=1-OLx,sNx+OLx
          IF ( dirY(i,j) .NE. 0 ) THEN
           IF ( dirY(i,j) .EQ. 1 ) THEN
            jd = j-1
            jr = j
           ELSE
            jd = j
            jr = j-1
           ENDIF
           volY(i,j) = max( 0. _d 0, min(
     &          bbl_eta(i,jd,bi,bj) * rA(i,jd,bi,bj) * 0.5 _d 0,
     &          resThk(i,jr) * rA(i,jr,bi,bj) * 0.5 _d 0,
     &          dxG(i,j,bi,bj)*bbl_eta(i,jd,bi,bj)*velY(i,j)
     &          *dTtracerLev(bbl_kBot(i,jd,bi,bj)) ))
           sumOut(i,jd) = sumOut(i,jd) + volY(i,j)
           sumIn (i,jr) = sumIn (i,jr) + volY(i,j)
          ENDIF
         ENDDO
        ENDDO
        DO j=1-OLy,sNy+OLy
         DO i=1-OLx,sNx+OLx
          sumOut(i,j) = xO(i,j) + sumOut(i,j)
          sumIn (i,j) = xI(i,j) + sumIn (i,j)
         ENDDO
        ENDDO

      RETURN
      END

C---+----1----+----2----+----3----+----4----+----5----+----6----+----7-|--+----|
CBOP
C     !ROUTINE: BBL_FACE_APPLY_PTR

C     !INTERFACE:
      SUBROUTINE BBL_FACE_APPLY_PTR(
     I        dVol, id, jd, ir, jr, bi, bj, thk, resThk, exPg,
     U        inPtr, recvP,
     I        myThid )

C     !DESCRIPTION:
C     Same as BBL_FACE_APPLY, for the passive tracers: a volume dVol of
C     donor (id,jd) bbl water is exchanged against receiver (ir,jr)
C     residual water; tendency of both bottommost wet cells (over the
C     passive tracer time step of their level) and tracer content
C     received by the receiver, for cells in the tile interior.

C     !USES:
      IMPLICIT NONE
#include "SIZE.h"
#include "EEPARAMS.h"
#include "PARAMS.h"
#include "GRID.h"
#include "BBL.h"
#ifdef ALLOW_PTRACERS
#include "PTRACERS_SIZE.h"
#include "PTRACERS_PARAMS.h"
#include "PTRACERS_FIELDS.h"
#include "BBL_PTR.h"
#endif /* ALLOW_PTRACERS */

C     !INPUT/OUTPUT PARAMETERS:
C     dVol      :: exchanged volume (m^3)
C     id,jd     :: donor cell indices
C     ir,jr     :: receiver cell indices
C     bi,bj     :: tile indices
C     thk       :: thickness of bottommost wet grid cell
C     resThk    :: thickness of residual (non-BBL) volume
C     exPg      :: residual tracer a two-cell host receiver gives away
C     inPtr     :: received passive tracer content
C     recvP     :: tracer content of the residual water a donor receives
C     myThid    :: my Thread Id number
      _RL     dVol
      INTEGER id, jd, ir, jr, bi, bj
      _RL     thk     (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL     resThk  (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
#ifdef ALLOW_PTRACERS
      _RL     exPg (1-OLx:sNx+OLx,1-OLy:sNy+OLy,nSx,nSy,PTRACERS_num)
      _RL     inPtr   (1-OLx:sNx+OLx,1-OLy:sNy+OLy,PTRACERS_num)
      _RL     recvP   (1-OLx:sNx+OLx,1-OLy:sNy+OLy,PTRACERS_num)
#else
      _RL     exPg(1), inPtr(1), recvP(1)
#endif
      INTEGER myThid
CEOP

#ifdef ALLOW_PTRACERS
C     !LOCAL VARIABLES:
C     iTr         :: passive tracer index
C     kD, kR      :: bottommost wet level of donor / receiver
C     resP        :: passive tracer of the receiver residual volume
C     tendP       :: tracer content moved per unit time
C     inD, inR    :: donor / receiver cell is in the tile interior
      INTEGER iTr, kD, kR
      _RL     resP, tendP
      LOGICAL inD, inR

      inD = id.GE.1 .AND. id.LE.sNx .AND. jd.GE.1 .AND. jd.LE.sNy
      inR = ir.GE.1 .AND. ir.LE.sNx .AND. jr.GE.1 .AND. jr.LE.sNy
      kD  = max(1,bbl_kBot(id,jd,bi,bj))
      kR  = max(1,bbl_kBot(ir,jr,bi,bj))

      DO iTr=1,PTRACERS_numInUse
C     same expressions as resTheta in BBL_BOTTOM_STATE
       IF ( resThk(ir,jr) .GT. 0. ) THEN
        resP = ( pTracer(ir,jr,kR,bi,bj,iTr)*thk(ir,jr)
     &       - bbl_ptr(ir,jr,bi,bj,iTr)*bbl_eta(ir,jr,bi,bj) )
     &       / resThk(ir,jr)
       ELSE
        resP = pTracer(ir,jr,kR,bi,bj,iTr)
       ENDIF
       IF ( bbl_kTop(ir,jr,bi,bj).LT.bbl_kBot(ir,jr,bi,bj) )
     &      resP = exPg(ir,jr,bi,bj,iTr)
       IF ( inD ) THEN
        recvP(id,jd,iTr) = recvP(id,jd,iTr) + dVol*resP
        tendP = dVol * (bbl_ptr(id,jd,bi,bj,iTr) - resP)
     &        / PTRACERS_dTLev(kD)
        bbl_TendPtr(id,jd,bi,bj,iTr) = bbl_TendPtr(id,jd,bi,bj,iTr)
     &       - tendP / rA(id,jd,bi,bj) / thk(id,jd)
       ENDIF
       IF ( inR ) THEN
        tendP = dVol * (bbl_ptr(id,jd,bi,bj,iTr) - resP)
     &        / PTRACERS_dTLev(kR)
        bbl_TendPtr(ir,jr,bi,bj,iTr) = bbl_TendPtr(ir,jr,bi,bj,iTr)
     &       + tendP / rA(ir,jr,bi,bj) / thk(ir,jr)
        inPtr(ir,jr,iTr) = inPtr(ir,jr,iTr)
     &       + dVol*bbl_ptr(id,jd,bi,bj,iTr)
       ENDIF
      ENDDO
#endif /* ALLOW_PTRACERS */

      RETURN
      END

C---+----1----+----2----+----3----+----4----+----5----+----6----+----7-|--+----|
CBOP
C     !ROUTINE: BBL_HOST_STACK

C     !INTERFACE:
      SUBROUTINE BBL_HOST_STACK( i, j, bi, bj,
     I        eta, bT, bS, brT, brS,
     O        h1, h2, r1, r2, q1T, q2T, q1S, q2S,
     O        o1T, o2T, o1S, o2S,
     I        myThid )

C     !DESCRIPTION:
C     Residual stack of a two-cell BBL host (levels kBot-1 and kBot).
C     The BBL (thickness eta, T/S bT/bS) fills the bottom cell first.
C     Level k keeps residual thickness r_k and T/S content q_k (per
C     area); the bottom cell content includes the brine brT/brS.
C     A level that the BBL fills to round-off (r_k < 1e-9 of the cell)
C     has no residual water: its content (o_k, per area: round-off, or
C     a mismatch from other processes) stays in level k and is not
C     exchanged, so the host conserves T/S exactly. Only round-off may
C     be cut here: a larger cut takes real residual water out of the
C     volume budget of the stack (cone test: S out of range).

C     !USES:
      IMPLICIT NONE
#include "SIZE.h"
#include "EEPARAMS.h"
#include "PARAMS.h"
#include "GRID.h"
#include "DYNVARS.h"
#include "BBL.h"

C     !INPUT/OUTPUT PARAMETERS:
      INTEGER i, j, bi, bj, myThid
      _RL     eta, bT, bS, brT, brS
      _RL     h1, h2, r1, r2, q1T, q2T, q1S, q2S
      _RL     o1T, o2T, o1S, o2S
CEOP

C     !LOCAL VARIABLES:
      INTEGER kBot
      _RL     e1, e2, t1, t2, s1, s2

      kBot = bbl_kBot(i,j,bi,bj)
      h1 = drF(kBot  ) * hFacC(i,j,kBot  ,bi,bj)
      h2 = drF(kBot-1) * hFacC(i,j,kBot-1,bi,bj)
      e1 = MIN( eta, h1 )
      e2 = MIN( MAX( 0. _d 0, eta - h1 ), h2 )
      r1 = h1 - e1
      r2 = h2 - e2
      IF ( r1.LT.1. _d -9*h1 ) r1 = 0. _d 0
      IF ( r2.LT.1. _d -9*h2 ) r2 = 0. _d 0
      t1 = theta(i,j,kBot  ,bi,bj)*h1 + brT
      s1 = salt (i,j,kBot  ,bi,bj)*h1 + brS
      t2 = theta(i,j,kBot-1,bi,bj)*h2
      s2 = salt (i,j,kBot-1,bi,bj)*h2
      q1T = t1 - bT*e1
      q1S = s1 - bS*e1
      q2T = t2 - bT*e2
      q2S = s2 - bS*e2
      o1T = 0. _d 0
      o1S = 0. _d 0
      o2T = 0. _d 0
      o2S = 0. _d 0
      IF ( r1.EQ.0. ) THEN
       o1T = q1T
       o1S = q1S
       q1T = 0. _d 0
       q1S = 0. _d 0
      ENDIF
      IF ( r2.EQ.0. ) THEN
       o2T = q2T
       o2S = q2S
       q2T = 0. _d 0
       q2S = 0. _d 0
      ENDIF

      RETURN
      END

C---+----1----+----2----+----3----+----4----+----5----+----6----+----7-|--+----|
CBOP
C     !ROUTINE: BBL_STACK_SLICE

C     !INTERFACE:
      SUBROUTINE BBL_STACK_SLICE( s0, v, r1, r2, q1, q2, cont )

C     !DESCRIPTION:
C     Tracer content (per area) of the slice [s0, s0+v] of a residual
C     stack: level-1 water (thickness r1, content q1) at the bottom,
C     level-2 water (r2, q2) above it. The slice is clipped to the stack.

C     !USES:
      IMPLICIT NONE

C     !INPUT/OUTPUT PARAMETERS:
      _RL     s0, v, r1, r2, q1, q2, cont
CEOP

C     !LOCAL VARIABLES:
      _RL     a, b

      cont = 0. _d 0
      IF ( v.LE.0. ) RETURN
C     part in level 1
      a = MAX( 0. _d 0, MIN( s0+v, r1 ) - MAX( s0, 0. _d 0 ) )
      IF ( a.GT.0. .AND. r1.GT.0. ) cont = cont + a*q1/r1
C     part in level 2
      b = MAX( 0. _d 0, MIN( s0+v, r1+r2 ) - MAX( s0, r1 ) )
      IF ( b.GT.0. .AND. r2.GT.0. ) cont = cont + b*q2/r2

      RETURN
      END

C---+----1----+----2----+----3----+----4----+----5----+----6----+----7-|--+----|
CBOP
C     !ROUTINE: BBL_HOST_STACK1

C     !INTERFACE:
      SUBROUTINE BBL_HOST_STACK1( h1, h2, eta, bP, c1, c2,
     O                            r1, r2, q1, q2, o1, o2 )

C     !DESCRIPTION:
C     Residual stack of a two-cell BBL host for one tracer (as in
C     BBL_HOST_STACK): cell contents c1 (bottom cell, thickness h1) and
C     c2 (cell above, h2) per area, BBL thickness eta and tracer bP. A
C     level that the BBL fills to round-off keeps its content in o_k.

C     !USES:
      IMPLICIT NONE

C     !INPUT/OUTPUT PARAMETERS:
      _RL     h1, h2, eta, bP, c1, c2
      _RL     r1, r2, q1, q2, o1, o2
CEOP

C     !LOCAL VARIABLES:
      _RL     e1, e2

      e1 = MIN( eta, h1 )
      e2 = MIN( MAX( 0. _d 0, eta - h1 ), h2 )
      r1 = h1 - e1
      r2 = h2 - e2
      IF ( r1.LT.1. _d -9*h1 ) r1 = 0. _d 0
      IF ( r2.LT.1. _d -9*h2 ) r2 = 0. _d 0
      q1 = c1 - bP*e1
      q2 = c2 - bP*e2
      o1 = 0. _d 0
      o2 = 0. _d 0
      IF ( r1.EQ.0. ) THEN
       o1 = q1
       q1 = 0. _d 0
      ENDIF
      IF ( r2.EQ.0. ) THEN
       o2 = q2
       q2 = 0. _d 0
      ENDIF

      RETURN
      END
