#include "GMREDI_OPTIONS.h"

#ifdef ALLOW_GMREDI

      SUBROUTINE GMREDI_UPDATE_K( myTime, myThid )

      IMPLICIT NONE

#include "EEPARAMS.h"
#include "SIZE.h"
#include "PARAMS.h"
#include "GRID.h"
#include "GMREDI.h"

      _RL myTime
      INTEGER myThid

      INTEGER i, j, k, bi, bj
      INTEGER recLo, recHi
      INTEGER ILNBLNK
      EXTERNAL ILNBLNK
      _RL relTime, cycleTime, phaseTime, fracTime, alpha
      LOGICAL needRead
      CHARACTER*(MAX_LEN_FNAM) fldName

C--   Nothing to do when both coefficient fields are time independent.
      IF ( .NOT.GM_useTimeDepK3dGM .AND.
     &     .NOT.GM_useTimeDepK3dRedi ) RETURN

C--   Find the two records surrounding myTime. Record 1 is located at
C     GM_K3dTimeOffset, and consecutive records are separated by
C     GM_K3dTimeInterval seconds.
      relTime = myTime - GM_K3dTimeOffset

      IF ( GM_K3dNrecords.LE.1 ) THEN
C--     A single record is constant in time, periodic or not.
        recLo = 1
        recHi = 1
        alpha = 0. _d 0
      ELSEIF ( GM_K3dPeriodic ) THEN
C--     The cycle contains GM_K3dNrecords equally spaced records.
        cycleTime = GM_K3dNrecords*GM_K3dTimeInterval
        phaseTime = MODULO( relTime, cycleTime )
        recLo = INT( phaseTime/GM_K3dTimeInterval ) + 1
        recLo = MIN( recLo, GM_K3dNrecords )
        recHi = recLo + 1
        IF ( recHi .GT. GM_K3dNrecords ) recHi = 1
        fracTime = phaseTime - (recLo-1)*GM_K3dTimeInterval
        alpha = fracTime/GM_K3dTimeInterval
      ELSE
C--     Non-periodic series: hold the first/last value outside the
C       input range, and interpolate between records inside the range.
        IF ( relTime .LE. 0. _d 0 ) THEN
          recLo = 1
          recHi = 2
          alpha = 0. _d 0
        ELSEIF ( relTime .GE.
     &           (GM_K3dNrecords-1)*GM_K3dTimeInterval ) THEN
          recLo = GM_K3dNrecords - 1
          recHi = GM_K3dNrecords
          alpha = 1. _d 0
        ELSE
          recLo = INT( relTime/GM_K3dTimeInterval ) + 1
          recHi = recLo + 1
          fracTime = relTime - (recLo-1)*GM_K3dTimeInterval
          alpha = fracTime/GM_K3dTimeInterval
        ENDIF
      ENDIF

C--   Read the new pair only when the bracketing records have changed.
      needRead = .NOT.GM_K3dCacheReady
      IF ( GM_K3dCacheReady ) THEN
        IF ( GM_K3dRecLo.NE.recLo .OR. GM_K3dRecHi.NE.recHi )
     &       needRead = .TRUE.
      ENDIF

      IF ( needRead ) THEN
#ifdef GM_READ_K3D_REDI
        IF ( GM_useTimeDepK3dRedi ) THEN
          WRITE(fldName,'(A,".",I4.4)')
     &       GM_K3dRediFile(1:ILNBLNK(GM_K3dRediFile)), recLo
          CALL READ_FLD_XYZ_RL( fldName, ' ', GM_K3dRediRec0,
     &                         0, myThid )
          CALL EXCH_XYZ_RL( GM_K3dRediRec0, myThid )
          WRITE(fldName,'(A,".",I4.4)')
     &       GM_K3dRediFile(1:ILNBLNK(GM_K3dRediFile)), recHi
          CALL READ_FLD_XYZ_RL( fldName, ' ', GM_K3dRediRec1,
     &                         0, myThid )
          CALL EXCH_XYZ_RL( GM_K3dRediRec1, myThid )
        ENDIF
#endif
#ifdef GM_READ_K3D_GM
        IF ( GM_useTimeDepK3dGM ) THEN
          WRITE(fldName,'(A,".",I4.4)')
     &       GM_K3dGMFile(1:ILNBLNK(GM_K3dGMFile)), recLo
          CALL READ_FLD_XYZ_RL( fldName, ' ', GM_K3dGMRec0,
     &                         0, myThid )
          CALL EXCH_XYZ_RL( GM_K3dGMRec0, myThid )
          WRITE(fldName,'(A,".",I4.4)')
     &       GM_K3dGMFile(1:ILNBLNK(GM_K3dGMFile)), recHi
          CALL READ_FLD_XYZ_RL( fldName, ' ', GM_K3dGMRec1,
     &                         0, myThid )
          CALL EXCH_XYZ_RL( GM_K3dGMRec1, myThid )
        ENDIF
#endif
        _BARRIER
        _BEGIN_MASTER( myThid )
        GM_K3dRecLo = recLo
        GM_K3dRecHi = recHi
        GM_K3dCacheReady = .TRUE.
        _END_MASTER( myThid )
        _BARRIER
      ENDIF

C--   Interpolate the active coefficient fields for every local tile.
#ifdef GM_READ_K3D_REDI
      IF ( GM_useTimeDepK3dRedi ) THEN
        DO bj = myByLo(myThid), myByHi(myThid)
          DO bi = myBxLo(myThid), myBxHi(myThid)
            DO k=1,Nr
              DO j=1-OLy,sNy+OLy
                DO i=1-OLx,sNx+OLx
                  GM_inpK3dRedi(i,j,k,bi,bj) =
     &              (oneRL-alpha)*GM_K3dRediRec0(i,j,k,bi,bj)
     &                + alpha*GM_K3dRediRec1(i,j,k,bi,bj)
                ENDDO
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDIF
#endif
#ifdef GM_READ_K3D_GM
      IF ( GM_useTimeDepK3dGM ) THEN
        DO bj = myByLo(myThid), myByHi(myThid)
          DO bi = myBxLo(myThid), myBxHi(myThid)
            DO k=1,Nr
              DO j=1-OLy,sNy+OLy
                DO i=1-OLx,sNx+OLx
                  GM_inpK3dGM(i,j,k,bi,bj) =
     &              (oneRL-alpha)*GM_K3dGMRec0(i,j,k,bi,bj)
     &                + alpha*GM_K3dGMRec1(i,j,k,bi,bj)
                ENDDO
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDIF
#endif
      _BARRIER

      RETURN
      END

#endif /* ALLOW_GMREDI */
