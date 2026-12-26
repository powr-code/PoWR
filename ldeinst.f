      SUBROUTINE LDEINST (BSCALE, EINST, NDIM, INDLOW, INDNUP, LASTIND)
C***********************************************************************
C***  BSCALE = .TRUE.:  The Einstein coefficients A(NUP,LOW) of the lines
C***                    1...LASTIND are weighted with w_low * w_up 
C***                    (from WLDL, current depth point, see LDCOMA). 
C***                    Thus all radiative line rates, line opacities 
C***                    and emissivities, and their derivatives, are 
C***                    weighted consistently.
C***  BSCALE = .FALSE.: The original values are restored.
C***  Marker values (EINST <= 0, e.g. rudimental lines) are not touched.
C***********************************************************************

      USE COMLEVELDISS
      IMPLICIT NONE
      LOGICAL :: BSCALE
      INTEGER :: NDIM, LASTIND, IND, LOW, NUP
      REAL, DIMENSION(NDIM,NDIM) :: EINST
      INTEGER, DIMENSION(LASTIND) :: INDLOW, INDNUP

      IF (BSCALE) THEN
         IF (BEINSTSCALED) RETURN
         IF (ALLOCATED(EINSTSAVELD)) THEN
            IF (SIZE(EINSTSAVELD) .LT. LASTIND) DEALLOCATE(EINSTSAVELD)
         ENDIF
         IF (.NOT. ALLOCATED(EINSTSAVELD)) 
     >      ALLOCATE (EINSTSAVELD(MAX(LASTIND,1)))
         DO IND=1, LASTIND
            LOW = INDLOW(IND)
            NUP = INDNUP(IND)
            EINSTSAVELD(IND) = EINST(NUP,LOW)
            IF (EINST(NUP,LOW) .GT. .0) 
     >         EINST(NUP,LOW) = EINST(NUP,LOW) * WLDL(LOW) * WLDL(NUP)
         ENDDO
         BEINSTSCALED = .TRUE.
      ELSE
         IF (.NOT. BEINSTSCALED) RETURN
         DO IND=1, LASTIND
            EINST(INDNUP(IND),INDLOW(IND)) = EINSTSAVELD(IND)
         ENDDO
         BEINSTSCALED = .FALSE.
      ENDIF

      RETURN
      END SUBROUTINE LDEINST
