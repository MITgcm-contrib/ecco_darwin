#include "WETDRY_OPTIONS.h"
#ifdef ALLOW_SHELFICE
# include "SHELFICE_OPTIONS.h"
#endif

C---+----1----+----2----+----3----+----4----+----5----+----6----+----7-|--+----|
CBOP
C !ROUTINE: WETDRY_UPDATE_MASKS

C !INTERFACE:
      SUBROUTINE WETDRY_UPDATE_MASKS(
     I                       inStep, myTime, myIter, myThid )

C     !DESCRIPTION:
C     Open or close each W and S face according to the local water level
C     (Casulli 2009, Stelling & Duinmeijer 2003):
C       z_bf = MAX( R_low(i-1), R_low(i) )             bed crest at face
C       h_f  = MAX( Ro_surf+etaH (i-1), Ro_surf+etaH (i) ) - z_bf
C       face is open if h_f > wdCritDepth
C     then set maskW/S = static mask * face mask. The face mask is also
C     applied to hFacW/S in S/R UPDATE_R_STAR (r*) or UPDATE_SURF_DR
C     (surface-level NLFS), which must be called after this routine.
C     When called within the time step (inStep=T), also:
C      - if wdCarryVel, give a face that just opened the velocity u* of
C        the upstream face of its wet cell, if that flows towards it
C        (otherwise the advancing front restarts from rest at every new
C        cell, a drag that does not decrease with resolution),
C      - relax u* (in gU,gV) to zero in thin water (Oey 2005),
C      - set the momentum-advection factor wdAdvFacW/S used in
C        S/R MOM_VECINV at the next time step,
C      - reset the Adams-Bashforth momentum history on closed faces.

C     !USES:
      IMPLICIT NONE
C     == Global variables ===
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
C     inStep :: called from within the time step (not initialisation)
C     myTime :: current time in simulation
C     myIter :: current iteration number
C     myThid :: my Thread Id number
      LOGICAL inStep
      _RL     myTime
      INTEGER myIter
      INTEGER myThid
CEOP

#ifdef ALLOW_WETDRY
C     !LOCAL VARIABLES:
C     zbf     :: bed crest at the face [m]
C     hf      :: flow depth over the crest [m]
C     newMask :: updated face mask
C     nFlips  :: number of face changes (tile, then global)
      INTEGER i, j, k, bi, bj
      _RL zbf, hf, newMask, rlxRange, advRange
      _RL sumT, sumH, cMax
      INTEGER iUp, jUp, ks
C     pHead :: pressure head of a column: surface (or ice base) plus the
C              ice load in metres of water, Ro_surf + etaH + M/rhoConst
C     sLev  :: surface (or ice base) of a column, Ro_surf + etaH
C     iA,jA :: column with the higher head (it supplies the water)
      _RL pHead(1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL sLev (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      INTEGER iA, jA, iB, jB
C     hRmp  :: flow depth at the face for the thin-water ramps: without
C              ice the same as hf; under ice the actual water thickness
C              (the thinner of the two columns), not the head
      _RL hRmp
C     hRlx  :: flow depth for the thin-water relaxation: hRmp, but under
C              ice (wdIceLift) the lower-head column counts with the
C              depth the head difference can lift it to. Else a column
C              on the film never takes water (hRmp = wdMinDepth gives a
C              relaxation factor of 0) and a grounding line cannot
C              retreat until the stored head is meters. As for the face
C              depth, the ice base of the higher-head column is not a
C              limit (the water lifts the ice): with it, the depth is
C              negative wherever that ice base is below the next bed,
C              and the grounding line lags the flotation line (3-D
C              wetdry_shelfice with wdDragDepth=2: 291 vs. 25 columns)
      _RL hRlx
C     fCap  :: upper limit of the relaxation factor of a face that fills
C              a lower-head column under ice: the column depth grows by
C              about g*dt^2/dx^2 * factor * (head difference) * (face
C              depth) in a step; keep that below wdFillFrac of its depth
C              (else a column with metres of stored head goes from the
C              film to metres of water in a few steps)
C              Only with wdRelaxSolve: the cap scales u* (gU,gV), which
C              holds the ice-load pressure force; without wdRelaxSolve
C              the 2-D solve is not scaled, so the cap weakens only the
C              force that keeps water out of grounded columns, and the
C              grounding line runs ahead of the flotation line
C              (verification/wetdry_shelfice: 27 columns flood in 9 h)
C              The fraction is wdFillFrac (data.wetdry).
      _RL fCap
      _RL nFlipsTile(nSx,nSy)
      _RL nFlips
C     openW/S :: 1 where the face opened at this call (else 0)
C     srcU/V  :: u*,v* taken from the upstream face, for opened faces
      _RS openW(1-OLx:sNx+OLx,1-OLy:sNy+OLy,nSx,nSy)
      _RS openS(1-OLx:sNx+OLx,1-OLy:sNy+OLy,nSx,nSy)
      _RL srcU (1-OLx:sNx+OLx,1-OLy:sNy+OLy)
      _RL srcV (1-OLx:sNx+OLx,1-OLy:sNy+OLy)

      rlxRange = wdDragDepth - wdMinDepth
      advRange = wdAdvDepth  - wdCritDepth
      DO bj=myByLo(myThid), myByHi(myThid)
       DO bi=myBxLo(myThid), myBxHi(myThid)
        nFlipsTile(bi,bj) = 0. _d 0
        DO j=1-OLy,sNy+OLy
         DO i=1-OLx,sNx+OLx
          openW(i,j,bi,bj) = zeroRS
          openS(i,j,bi,bj) = zeroRS
          sLev(i,j)  = Ro_surf(i,j,bi,bj) + etaH(i,j,bi,bj)
          pHead(i,j) = sLev(i,j)
         ENDDO
        ENDDO
#ifdef ALLOW_SHELFICE
C-    under ice, water moves along the pressure: add the ice load
        IF ( useShelfIce ) THEN
         DO j=1-OLy,sNy+OLy
          DO i=1-OLx,sNx+OLx
           pHead(i,j) = sLev(i,j)
     &                + shelficeMass(i,j,bi,bj)*recip_rhoConst
          ENDDO
         ENDDO
        ENDIF
#endif /* ALLOW_SHELFICE */

C--   West faces
        DO j=1,sNy
         DO i=1,sNx+1
          newMask = 0. _d 0
          wdRelaxW(i,j,bi,bj) = 0. _d 0
          wdAdvFacW(i,j,bi,bj) = 0. _d 0
          wdUpwShW(i,j,bi,bj) = oneRL
          IF ( kSurfW(i,j,bi,bj).LE.Nr ) THEN
           zbf = MAX( R_low(i-1,j,bi,bj), R_low(i,j,bi,bj) )
           iA = i
           IF ( pHead(i-1,j).GT.pHead(i,j) ) iA = i-1
C-    open if the higher head is above the crest by more than
C     wdCritDepth and that column holds more than wdCritDepth (without
C     ice: the same as the higher surface minus the crest). Under ice
C     the water can lift the ice off the bed, so the head, not the ice
C     base, must clear the crest
           hf  = pHead(iA,j) - zbf
           IF ( hf.GT.wdCritDepth .AND.
     &          sLev(iA,j)-R_low(iA,j,bi,bj).GT.wdCritDepth )
     &      newMask = 1. _d 0
C-    under ice, hysteresis: a closed face into a column on the film
C     opens only once the higher head exceeds the other by wdHeadOpen;
C     an open face stays open while either column is wet and its head
C     clears the crest (else the face flips open/shut every step when
C     the two heads differ by centimetres at a grounding line)
           IF ( pHead(i-1,j).GT.sLev(i-1,j) .OR.
     &          pHead(i,j).GT.sLev(i,j) ) THEN
            iB = 2*i - 1 - iA
            IF ( wdMaskW(i,j,bi,bj).EQ.zeroRS ) THEN
             IF ( sLev(iB,j)-R_low(iB,j,bi,bj).LE.wdCritDepth .AND.
     &            pHead(iA,j)-pHead(iB,j).LE.wdHeadOpen )
     &         newMask = 0. _d 0
            ELSE
             IF ( ( sLev(i-1,j)-R_low(i-1,j,bi,bj).GT.wdCritDepth .AND.
     &              pHead(i-1,j)-zbf.GT.wdCritDepth ) .OR.
     &            ( sLev(i,j)-R_low(i,j,bi,bj).GT.wdCritDepth .AND.
     &              pHead(i,j)-zbf.GT.wdCritDepth ) )
     &         newMask = 1. _d 0
C-    ... but it shuts once the film column pushes: its head exceeds
C     the other by more than wdHeadOpen (ice above flotation would
C     squeeze out more water than the film holds)
             IF ( sLev(iA,j)-R_low(iA,j,bi,bj).LE.wdCritDepth .AND.
     &            pHead(iA,j)-pHead(iB,j).GT.wdHeadOpen )
     &         newMask = 0. _d 0
            ENDIF
           ENDIF
           hRmp = hf
           IF ( pHead(i-1,j).GT.sLev(i-1,j) .OR.
     &          pHead(i,j).GT.sLev(i,j) )
     &      hRmp = MIN( hf, sLev(iA,j) - zbf,
     &                  sLev(i-1,j) - R_low(i-1,j,bi,bj),
     &                  sLev(i,j) - R_low(i,j,bi,bj) )
           hRlx = hRmp
           fCap = oneRL
#ifdef ALLOW_SHELFICE
           IF ( useShelfIce .AND. wdIceLift .AND.
     &          ( pHead(i-1,j).GT.sLev(i-1,j) .OR.
     &            pHead(i,j).GT.sLev(i,j) ) ) THEN
            iB = 2*i - 1 - iA
            hRlx = MIN( hf,
     &                  sLev(iA,j) - R_low(iA,j,bi,bj),
     &                  sLev(iB,j) - R_low(iB,j,bi,bj)
     &                  + wdLiftFac*( pHead(iA,j) - pHead(iB,j) ) )
            IF ( wdRelaxSolve .AND.
     &           pHead(iA,j).GT.pHead(iB,j) ) fCap = wdFillFrac
     &        *MAX( sLev(iB,j)-R_low(iB,j,bi,bj), wdMinDepth )
     &        /( gravity*deltaTFreeSurf*deltaTFreeSurf
     &           *recip_dxC(i,j,bi,bj)*recip_dxC(i,j,bi,bj)
     &           *( pHead(iA,j) - pHead(iB,j) )
     &           *MAX( hRlx, wdMinDepth ) )
           ENDIF
#endif /* ALLOW_SHELFICE */
           wdRelaxW(i,j,bi,bj) = newMask*MIN( oneRL, fCap )
           IF ( rlxRange.GT.zeroRL ) wdRelaxW(i,j,bi,bj) = newMask
     &        *MIN( oneRL, fCap,
     &              MAX( zeroRL, (hRlx-wdMinDepth)/rlxRange ) )
           wdAdvFacW(i,j,bi,bj) = newMask
           IF ( advRange.GT.zeroRL ) wdAdvFacW(i,j,bi,bj) = newMask
     &        *MIN( oneRL, MAX( zeroRL, (hRmp-wdCritDepth)/advRange ) )
C-    upwind vertical shear in thin water only (wdShearDepth)
           IF ( wdShearDepth.GT.zeroRL ) wdUpwShW(i,j,bi,bj) =
     &       MAX( oneRL - wdAdvFacW(i,j,bi,bj), MIN( oneRL, MAX( zeroRL,
     &            ( 2. _d 0*wdShearDepth - hRmp )/wdShearDepth ) ) )
          ENDIF
C-    count each face once: face sNx+1 is face 1 of the next tile
          IF ( newMask.NE.wdMaskW(i,j,bi,bj) .AND. i.LE.sNx )
     &      nFlipsTile(bi,bj) = nFlipsTile(bi,bj) + 1. _d 0
          IF ( newMask.GT.wdMaskW(i,j,bi,bj) ) openW(i,j,bi,bj) = oneRS
          wdMaskW(i,j,bi,bj) = newMask
         ENDDO
        ENDDO

C--   South faces
        DO j=1,sNy+1
         DO i=1,sNx
          newMask = 0. _d 0
          wdRelaxS(i,j,bi,bj) = 0. _d 0
          wdAdvFacS(i,j,bi,bj) = 0. _d 0
          wdUpwShS(i,j,bi,bj) = oneRL
          IF ( kSurfS(i,j,bi,bj).LE.Nr ) THEN
           zbf = MAX( R_low(i,j-1,bi,bj), R_low(i,j,bi,bj) )
           jA = j
           IF ( pHead(i,j-1).GT.pHead(i,j) ) jA = j-1
           hf  = pHead(i,jA) - zbf
           IF ( hf.GT.wdCritDepth .AND.
     &          sLev(i,jA)-R_low(i,jA,bi,bj).GT.wdCritDepth )
     &      newMask = 1. _d 0
C-    under ice, hysteresis: a closed face into a column on the film
C     opens only once the higher head exceeds the other by wdHeadOpen;
C     an open face stays open while either column is wet and its head
C     clears the crest (else the face flips open/shut every step when
C     the two heads differ by centimetres at a grounding line)
           IF ( pHead(i,j-1).GT.sLev(i,j-1) .OR.
     &          pHead(i,j).GT.sLev(i,j) ) THEN
            jB = 2*j - 1 - jA
            IF ( wdMaskS(i,j,bi,bj).EQ.zeroRS ) THEN
             IF ( sLev(i,jB)-R_low(i,jB,bi,bj).LE.wdCritDepth .AND.
     &            pHead(i,jA)-pHead(i,jB).LE.wdHeadOpen )
     &         newMask = 0. _d 0
            ELSE
             IF ( ( sLev(i,j-1)-R_low(i,j-1,bi,bj).GT.wdCritDepth .AND.
     &              pHead(i,j-1)-zbf.GT.wdCritDepth ) .OR.
     &            ( sLev(i,j)-R_low(i,j,bi,bj).GT.wdCritDepth .AND.
     &              pHead(i,j)-zbf.GT.wdCritDepth ) )
     &         newMask = 1. _d 0
             IF ( sLev(i,jA)-R_low(i,jA,bi,bj).LE.wdCritDepth .AND.
     &            pHead(i,jA)-pHead(i,jB).GT.wdHeadOpen )
     &         newMask = 0. _d 0
            ENDIF
           ENDIF
           hRmp = hf
           IF ( pHead(i,j-1).GT.sLev(i,j-1) .OR.
     &          pHead(i,j).GT.sLev(i,j) )
     &      hRmp = MIN( hf, sLev(i,jA) - zbf,
     &                  sLev(i,j-1) - R_low(i,j-1,bi,bj),
     &                  sLev(i,j) - R_low(i,j,bi,bj) )
           hRlx = hRmp
           fCap = oneRL
#ifdef ALLOW_SHELFICE
           IF ( useShelfIce .AND. wdIceLift .AND.
     &          ( pHead(i,j-1).GT.sLev(i,j-1) .OR.
     &            pHead(i,j).GT.sLev(i,j) ) ) THEN
            jB = 2*j - 1 - jA
            hRlx = MIN( hf,
     &                  sLev(i,jA) - R_low(i,jA,bi,bj),
     &                  sLev(i,jB) - R_low(i,jB,bi,bj)
     &                  + wdLiftFac*( pHead(i,jA) - pHead(i,jB) ) )
            IF ( wdRelaxSolve .AND.
     &           pHead(i,jA).GT.pHead(i,jB) ) fCap = wdFillFrac
     &        *MAX( sLev(i,jB)-R_low(i,jB,bi,bj), wdMinDepth )
     &        /( gravity*deltaTFreeSurf*deltaTFreeSurf
     &           *recip_dyC(i,j,bi,bj)*recip_dyC(i,j,bi,bj)
     &           *( pHead(i,jA) - pHead(i,jB) )
     &           *MAX( hRlx, wdMinDepth ) )
           ENDIF
#endif /* ALLOW_SHELFICE */
           wdRelaxS(i,j,bi,bj) = newMask*MIN( oneRL, fCap )
           IF ( rlxRange.GT.zeroRL ) wdRelaxS(i,j,bi,bj) = newMask
     &        *MIN( oneRL, fCap,
     &              MAX( zeroRL, (hRlx-wdMinDepth)/rlxRange ) )
           wdAdvFacS(i,j,bi,bj) = newMask
           IF ( advRange.GT.zeroRL ) wdAdvFacS(i,j,bi,bj) = newMask
     &        *MIN( oneRL, MAX( zeroRL, (hRmp-wdCritDepth)/advRange ) )
C-    upwind vertical shear in thin water only (wdShearDepth)
           IF ( wdShearDepth.GT.zeroRL ) wdUpwShS(i,j,bi,bj) =
     &       MAX( oneRL - wdAdvFacS(i,j,bi,bj), MIN( oneRL, MAX( zeroRL,
     &            ( 2. _d 0*wdShearDepth - hRmp )/wdShearDepth ) ) )
          ENDIF
          IF ( newMask.NE.wdMaskS(i,j,bi,bj) .AND. j.LE.sNy )
     &      nFlipsTile(bi,bj) = nFlipsTile(bi,bj) + 1. _d 0
          IF ( newMask.GT.wdMaskS(i,j,bi,bj) ) openS(i,j,bi,bj) = oneRS
          wdMaskS(i,j,bi,bj) = newMask
         ENDDO
        ENDDO

       ENDDO
      ENDDO

C-    Faces on tile edges (i=1, sNx+1 ...) are computed by both tiles
C     and give the same answer; exchange to fill the full overlap
      CALL EXCH_UV_XY_RS( wdMaskW, wdMaskS, .FALSE., myThid )
      CALL EXCH_UV_XY_RL( wdRelaxW, wdRelaxS, .FALSE., myThid )
      CALL EXCH_UV_XY_RL( wdAdvFacW, wdAdvFacS, .FALSE., myThid )
      CALL EXCH_UV_XY_RL( wdUpwShW, wdUpwShS, .FALSE., myThid )

      CALL GLOBAL_SUM_TILE_RL( nFlipsTile, nFlips, myThid )
      _BEGIN_MASTER(myThid)
      wdNflips = NINT( nFlips )
      _END_MASTER(myThid)

C-    Opened faces on tile edges take u* from the overlap: it must be
C     valid there (DYNAMICS does not fill the full overlap)
      IF ( inStep .AND. wdCarryVel )
     &     CALL EXCH_UV_XYZ_RL( gU, gV, .TRUE., myThid )

C--   Apply the face mask to maskW/S (hFacW/S done in UPDATE_R_STAR)
      DO bj=myByLo(myThid), myByHi(myThid)
       DO bi=myBxLo(myThid), myBxHi(myThid)

#ifdef NONLIN_FRSURF
C-    The face thickness comes from the mean (r*: rStarFacW/S) or the
C     minimum (surface-level NLFS: hFac_surfW/S) of the two surface
C     heights and can drop to (or below) zero on an open face next to a
C     bed step: keep at least a film of wdMinDepth on open faces
C-    upwind side of each face: from the surface velocity within the time
C     step; at initialisation from wdUpW/S (WETDRY_INIT_VARIA: initial
C     velocity, or the pickup on a restart)
        IF ( wdUpwindFace .AND. inStep ) THEN
         DO j=2-OLy,sNy+OLy
          DO i=2-OLx,sNx+OLx
           ks = 1
           IF ( select_rStar.EQ.0 ) ks = MIN( kSurfW(i,j,bi,bj), Nr )
           wdUpW(i,j,bi,bj) = 0. _d 0
           IF ( uVel(i,j,ks,bi,bj).GT.zeroRL ) wdUpW(i,j,bi,bj) = 1.
           IF ( uVel(i,j,ks,bi,bj).LT.zeroRL ) wdUpW(i,j,bi,bj) = -1.
           ks = 1
           IF ( select_rStar.EQ.0 ) ks = MIN( kSurfS(i,j,bi,bj), Nr )
           wdUpS(i,j,bi,bj) = 0. _d 0
           IF ( vVel(i,j,ks,bi,bj).GT.zeroRL ) wdUpS(i,j,bi,bj) = 1.
           IF ( vVel(i,j,ks,bi,bj).LT.zeroRL ) wdUpS(i,j,bi,bj) = -1.
          ENDDO
         ENDDO
        ENDIF
        IF ( select_rStar.GT.0 ) THEN
         IF ( wdUpwindFace ) THEN
C-    face thickness from the upwind surface height (default: mean)
          DO j=2-OLy,sNy+OLy
           DO i=2-OLx,sNx+OLx
            IF ( wdMaskW(i,j,bi,bj).NE.zeroRS ) THEN
             IF ( wdUpW(i,j,bi,bj).GT.zeroRL ) THEN
              rStarFacW(i,j,bi,bj) = 1. _d 0 + etaH(i-1,j,bi,bj)
     &          /( rSurfW(i,j,bi,bj) - rLowW(i,j,bi,bj) )
             ELSEIF ( wdUpW(i,j,bi,bj).LT.zeroRL ) THEN
              rStarFacW(i,j,bi,bj) = 1. _d 0 + etaH(i,j,bi,bj)
     &          /( rSurfW(i,j,bi,bj) - rLowW(i,j,bi,bj) )
             ENDIF
            ENDIF
            IF ( wdMaskS(i,j,bi,bj).NE.zeroRS ) THEN
             IF ( wdUpS(i,j,bi,bj).GT.zeroRL ) THEN
              rStarFacS(i,j,bi,bj) = 1. _d 0 + etaH(i,j-1,bi,bj)
     &          /( rSurfS(i,j,bi,bj) - rLowS(i,j,bi,bj) )
             ELSEIF ( wdUpS(i,j,bi,bj).LT.zeroRL ) THEN
              rStarFacS(i,j,bi,bj) = 1. _d 0 + etaH(i,j,bi,bj)
     &          /( rSurfS(i,j,bi,bj) - rLowS(i,j,bi,bj) )
             ENDIF
            ENDIF
           ENDDO
          ENDDO
         ENDIF
         DO j=1-OLy,sNy+OLy
          DO i=1-OLx,sNx+OLx
           IF ( wdMaskW(i,j,bi,bj).NE.zeroRS ) rStarFacW(i,j,bi,bj) =
     &       MAX( rStarFacW(i,j,bi,bj), wdMinDepth
     &            /( rSurfW(i,j,bi,bj) - rLowW(i,j,bi,bj) ) )
           IF ( wdMaskS(i,j,bi,bj).NE.zeroRS ) rStarFacS(i,j,bi,bj) =
     &       MAX( rStarFacS(i,j,bi,bj), wdMinDepth
     &            /( rSurfS(i,j,bi,bj) - rLowS(i,j,bi,bj) ) )
          ENDDO
         ENDDO
#ifdef ALLOW_SHELFICE
C-    under ice, an open face whose higher-head column has its ice base
C     below the crest (at a grounding line) only gets the film above:
C     the water lifts the ice instead, so give the face the water depth
C     of that column, at most the head above the crest and at most the
C     depth of the other column plus the head difference (the ice can
C     only lift as far as the pressure pushes it)
         IF ( useShelfIce .AND. wdIceLift ) THEN
          DO j=1-OLy,sNy+OLy
           DO i=1-OLx,sNx+OLx
            sLev(i,j)  = Ro_surf(i,j,bi,bj) + etaH(i,j,bi,bj)
            pHead(i,j) = sLev(i,j)
     &                 + shelficeMass(i,j,bi,bj)*recip_rhoConst
           ENDDO
          ENDDO
          DO j=2-OLy,sNy+OLy
           DO i=2-OLx,sNx+OLx
            IF ( wdMaskW(i,j,bi,bj).NE.zeroRS .AND.
     &           rSurfW(i,j,bi,bj).GT.rLowW(i,j,bi,bj) ) THEN
             iA = i
             IF ( pHead(i-1,j).GT.pHead(i,j) ) iA = i-1
             zbf = MAX( R_low(i-1,j,bi,bj), R_low(i,j,bi,bj) )
             iB = 2*i - 1 - iA
             hf  = MAX( sLev(iB,j) - R_low(iB,j,bi,bj), wdMinDepth )
     &           + wdLiftFac*( pHead(iA,j) - pHead(iB,j) )
             hf  = MIN( sLev(iA,j) - R_low(iA,j,bi,bj),
     &                  pHead(iA,j) - zbf, hf )
             rStarFacW(i,j,bi,bj) = MAX( rStarFacW(i,j,bi,bj),
     &            hf/( rSurfW(i,j,bi,bj) - rLowW(i,j,bi,bj) ) )
            ENDIF
            IF ( wdMaskS(i,j,bi,bj).NE.zeroRS .AND.
     &           rSurfS(i,j,bi,bj).GT.rLowS(i,j,bi,bj) ) THEN
             jA = j
             IF ( pHead(i,j-1).GT.pHead(i,j) ) jA = j-1
             zbf = MAX( R_low(i,j-1,bi,bj), R_low(i,j,bi,bj) )
             jB = 2*j - 1 - jA
             hf  = MAX( sLev(i,jB) - R_low(i,jB,bi,bj), wdMinDepth )
     &           + wdLiftFac*( pHead(i,jA) - pHead(i,jB) )
             hf  = MIN( sLev(i,jA) - R_low(i,jA,bi,bj),
     &                  pHead(i,jA) - zbf, hf )
             rStarFacS(i,j,bi,bj) = MAX( rStarFacS(i,j,bi,bj),
     &            hf/( rSurfS(i,j,bi,bj) - rLowS(i,j,bi,bj) ) )
            ENDIF
           ENDDO
          ENDDO
         ENDIF
#endif /* ALLOW_SHELFICE */
        ELSE
         IF ( wdUpwindFace ) THEN
C-    face thickness from the upwind surface height (CALC_SURF_DR uses
C     the lower one, which throttles the flux at the shoreline)
          DO j=2-OLy,sNy+OLy
           DO i=2-OLx,sNx+OLx
            ks = kSurfW(i,j,bi,bj)
            IF ( wdMaskW(i,j,bi,bj).NE.zeroRS .AND. ks.LE.Nr ) THEN
             IF ( wdUpW(i,j,bi,bj).GT.zeroRL ) THEN
              hFac_surfW(i,j,bi,bj) = h0FacW(i,j,ks,bi,bj)
     &          + ( Ro_surf(i-1,j,bi,bj) + etaH(i-1,j,bi,bj)
     &            - rSurfW(i,j,bi,bj) )*recip_drF(ks)
             ELSEIF ( wdUpW(i,j,bi,bj).LT.zeroRL ) THEN
              hFac_surfW(i,j,bi,bj) = h0FacW(i,j,ks,bi,bj)
     &          + ( Ro_surf(i,j,bi,bj) + etaH(i,j,bi,bj)
     &            - rSurfW(i,j,bi,bj) )*recip_drF(ks)
             ENDIF
            ENDIF
            ks = kSurfS(i,j,bi,bj)
            IF ( wdMaskS(i,j,bi,bj).NE.zeroRS .AND. ks.LE.Nr ) THEN
             IF ( wdUpS(i,j,bi,bj).GT.zeroRL ) THEN
              hFac_surfS(i,j,bi,bj) = h0FacS(i,j,ks,bi,bj)
     &          + ( Ro_surf(i,j-1,bi,bj) + etaH(i,j-1,bi,bj)
     &            - rSurfS(i,j,bi,bj) )*recip_drF(ks)
             ELSEIF ( wdUpS(i,j,bi,bj).LT.zeroRL ) THEN
              hFac_surfS(i,j,bi,bj) = h0FacS(i,j,ks,bi,bj)
     &          + ( Ro_surf(i,j,bi,bj) + etaH(i,j,bi,bj)
     &            - rSurfS(i,j,bi,bj) )*recip_drF(ks)
             ENDIF
            ENDIF
           ENDDO
          ENDDO
         ENDIF
         DO j=1-OLy,sNy+OLy
          DO i=1-OLx,sNx+OLx
           ks = kSurfW(i,j,bi,bj)
           IF ( wdMaskW(i,j,bi,bj).NE.zeroRS .AND. ks.LE.Nr )
     &       hFac_surfW(i,j,bi,bj) = MAX( hFac_surfW(i,j,bi,bj),
     &                                    wdMinDepth*recip_drF(ks) )
           ks = kSurfS(i,j,bi,bj)
           IF ( wdMaskS(i,j,bi,bj).NE.zeroRS .AND. ks.LE.Nr )
     &       hFac_surfS(i,j,bi,bj) = MAX( hFac_surfS(i,j,bi,bj),
     &                                    wdMinDepth*recip_drF(ks) )
          ENDDO
         ENDDO
        ENDIF
#endif /* NONLIN_FRSURF */

        DO k=1,Nr
         DO j=1-OLy,sNy+OLy
          DO i=1-OLx,sNx+OLx
           maskW(i,j,k,bi,bj) = wdMaskW0(i,j,k,bi,bj)
     &                        * wdMaskW(i,j,bi,bj)
           maskS(i,j,k,bi,bj) = wdMaskS0(i,j,k,bi,bj)
     &                        * wdMaskS(i,j,bi,bj)
          ENDDO
         ENDDO
        ENDDO
        IF ( inStep .AND. wdCarryVel ) THEN
C-    Opened faces: carry the depth-mean u* of the upstream face of the
C     wet cell onto all levels of the new face (a level-by-level copy
C     is unstable with Nr > 1). Source values are computed first, so
C     that successive opened faces do not chain.
         DO j=1,sNy
          DO i=1,sNx+1
           srcU(i,j) = 0. _d 0
           IF ( openW(i,j,bi,bj).NE.zeroRS ) THEN
            iUp = i+1
            IF ( Ro_surf(i-1,j,bi,bj)+etaH(i-1,j,bi,bj) .GE.
     &           Ro_surf(i,j,bi,bj)  +etaH(i,j,bi,bj) ) iUp = i-1
            sumT = 0. _d 0
            sumH = 0. _d 0
            DO k=1,Nr
             sumT = sumT + gU(iUp,j,k,bi,bj)*hFacW(iUp,j,k,bi,bj)*drF(k)
             sumH = sumH + hFacW(iUp,j,k,bi,bj)*drF(k)
            ENDDO
            IF ( sumH.GT.zeroRL ) THEN
             IF ( iUp.LT.i ) srcU(i,j) = MAX( sumT/sumH, zeroRL )
             IF ( iUp.GT.i ) srcU(i,j) = MIN( sumT/sumH, zeroRL )
            ENDIF
C-    not faster than the critical speed sqrt(g*hf) of the flow depth
C     over the opened face: the upstream face can be much deeper, and
C     its speed on a film-thin face gave transient speeds of ~40 m/s
            hf = MAX( Ro_surf(i-1,j,bi,bj) + etaH(i-1,j,bi,bj),
     &                Ro_surf(i,j,bi,bj)   + etaH(i,j,bi,bj) )
     &         - MAX( R_low(i-1,j,bi,bj), R_low(i,j,bi,bj) )
            cMax = SQRT( gravity*MAX( hf, zeroRL ) )
            srcU(i,j) = MAX( -cMax, MIN( cMax, srcU(i,j) ) )
           ENDIF
          ENDDO
         ENDDO
         DO j=1,sNy+1
          DO i=1,sNx
           srcV(i,j) = 0. _d 0
           IF ( openS(i,j,bi,bj).NE.zeroRS ) THEN
            jUp = j+1
            IF ( Ro_surf(i,j-1,bi,bj)+etaH(i,j-1,bi,bj) .GE.
     &           Ro_surf(i,j,bi,bj)  +etaH(i,j,bi,bj) ) jUp = j-1
            sumT = 0. _d 0
            sumH = 0. _d 0
            DO k=1,Nr
             sumT = sumT + gV(i,jUp,k,bi,bj)*hFacS(i,jUp,k,bi,bj)*drF(k)
             sumH = sumH + hFacS(i,jUp,k,bi,bj)*drF(k)
            ENDDO
            IF ( sumH.GT.zeroRL ) THEN
             IF ( jUp.LT.j ) srcV(i,j) = MAX( sumT/sumH, zeroRL )
             IF ( jUp.GT.j ) srcV(i,j) = MIN( sumT/sumH, zeroRL )
            ENDIF
            hf = MAX( Ro_surf(i,j-1,bi,bj) + etaH(i,j-1,bi,bj),
     &                Ro_surf(i,j,bi,bj)   + etaH(i,j,bi,bj) )
     &         - MAX( R_low(i,j-1,bi,bj), R_low(i,j,bi,bj) )
            cMax = SQRT( gravity*MAX( hf, zeroRL ) )
            srcV(i,j) = MAX( -cMax, MIN( cMax, srcV(i,j) ) )
           ENDIF
          ENDDO
         ENDDO
         DO k=1,Nr
          DO j=1,sNy
           DO i=1,sNx+1
            IF ( openW(i,j,bi,bj).NE.zeroRS )
     &        gU(i,j,k,bi,bj) = srcU(i,j)*maskW(i,j,k,bi,bj)
           ENDDO
          ENDDO
          DO j=1,sNy+1
           DO i=1,sNx
            IF ( openS(i,j,bi,bj).NE.zeroRS )
     &        gV(i,j,k,bi,bj) = srcV(i,j)*maskS(i,j,k,bi,bj)
           ENDDO
          ENDDO
         ENDDO
        ENDIF

        IF ( inStep ) THEN
         DO k=1,Nr
          DO j=1-OLy,sNy+OLy
           DO i=1-OLx,sNx+OLx
C-    Thin-water relaxation of u*,v* (zero on closed faces)
            gU(i,j,k,bi,bj) = gU(i,j,k,bi,bj)*wdRelaxW(i,j,bi,bj)
            gV(i,j,k,bi,bj) = gV(i,j,k,bi,bj)*wdRelaxS(i,j,bi,bj)
#ifdef ALLOW_SOLVE4_PS_AND_DRAG
C-    ... and the implicit surface-pressure increment, so that the 2-D
C     solve sees the same damping (else the pressure-driven part of
C     u(n+1) in thin water is not damped at all)
            IF ( wdRelaxSolve ) THEN
             dU_psFacX(i,j,k,bi,bj) = dU_psFacX(i,j,k,bi,bj)
     &                              *wdRelaxW(i,j,bi,bj)
             dV_psFacY(i,j,k,bi,bj) = dV_psFacY(i,j,k,bi,bj)
     &                              *wdRelaxS(i,j,bi,bj)
            ENDIF
#endif /* ALLOW_SOLVE4_PS_AND_DRAG */
C-    Forget the momentum tendency history on closed faces
#ifdef ALLOW_ADAMSBASHFORTH_3
            guNm(i,j,k,bi,bj,1) = guNm(i,j,k,bi,bj,1)*maskW(i,j,k,bi,bj)
            guNm(i,j,k,bi,bj,2) = guNm(i,j,k,bi,bj,2)*maskW(i,j,k,bi,bj)
            gvNm(i,j,k,bi,bj,1) = gvNm(i,j,k,bi,bj,1)*maskS(i,j,k,bi,bj)
            gvNm(i,j,k,bi,bj,2) = gvNm(i,j,k,bi,bj,2)*maskS(i,j,k,bi,bj)
#else
            guNm1(i,j,k,bi,bj) = guNm1(i,j,k,bi,bj)*maskW(i,j,k,bi,bj)
            gvNm1(i,j,k,bi,bj) = gvNm1(i,j,k,bi,bj)*maskS(i,j,k,bi,bj)
#endif
           ENDDO
          ENDDO
         ENDDO
        ENDIF

       ENDDO
      ENDDO

C-    Refresh the overlap after the changes above (faces on tile edges
C     are set by both tiles and must agree for conservation)
      IF ( inStep .AND. wdCarryVel )
     &     CALL EXCH_UV_XYZ_RL( gU, gV, .TRUE., myThid )

#ifdef ALLOW_DIAGNOSTICS
      IF ( useDiagnostics .AND. inStep ) THEN
        CALL DIAGNOSTICS_FILL_RS( wdMaskW, 'WDmaskW ', 0, 1, 0,1,1,
     &                            myThid )
        CALL DIAGNOSTICS_FILL_RS( wdMaskS, 'WDmaskS ', 0, 1, 0,1,1,
     &                            myThid )
      ENDIF
#endif /* ALLOW_DIAGNOSTICS */

C--   depth-dependent (Manning) bottom drag from the new face depths
      IF ( wdManningN.GT.zeroRL .OR. wdManningFile.NE.' ' )
     &     CALL WETDRY_BOTDRAG( myTime, myThid )

#endif /* ALLOW_WETDRY */

      RETURN
      END
