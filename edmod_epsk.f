      SUBROUTINE EDMOD_EPSK (ND, XJL, XHL, XNL, GLF2, VLF2, EPSK)
C***  EDDIMIX FREQ (A. Mang, 2026-10), only with the EDDIMIX FREQ card:
C***  frequency-dependent eps for the current frequency, from the
C***  ray-by-ray moments of this frequency (same requirement as the
C***  EPSGMAX estimate in COLI, but not maximised over frequency):
C***    req(L) = MAX( -(G/V*N + H)/J , -H/J )   at full points L
C***    eps(L) = FAC * MAX(req(L), req(L+1), 0) + ADD   at interstice L
C***  (a negative requirement, H outward, gives eps = ADD, like COLI's
C***  own estimate 2*max+0.1 whose frequency maximum is never negative),
C***  limited to [MIN, MAX] (EDDIMIX FREQ options, COMMON /EMIXFREQC/).
C***  TERM HJ (EMFTERM=1): req = -H/J only; the wind-base gradient term is
C***  left to the EDDIG reset (violating it was tolerated in all tests).
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: ND
      REAL, DIMENSION(ND), INTENT(IN) :: XJL, XHL, XNL, GLF2, VLF2
      REAL, DIMENSION(ND), INTENT(OUT) :: EPSK
      LOGICAL :: BEMIXFREQ
      REAL :: EMFFAC, EMFADD, EMFMIN, EMFMAX
      INTEGER :: EMFTERM
      COMMON /EMIXFREQC/ BEMIXFREQ, EMFFAC, EMFADD, EMFMIN, EMFMAX,
     >                   EMFTERM
      INTEGER, PARAMETER :: NDMAX = 200
      REAL :: REQ(NDMAX), E
      INTEGER :: L
      DO L=1, MIN(ND,NDMAX)
        REQ(L) = 0.
        IF (ABS(XJL(L)) .GT. 1.E-300) THEN
          IF (EMFTERM .EQ. 1) THEN
            REQ(L) = -XHL(L)/XJL(L)
          ELSE
            REQ(L) = AMAX1(-(GLF2(L)/VLF2(L)*XNL(L)+XHL(L))/XJL(L),
     >                     -XHL(L)/XJL(L))
          ENDIF
        ENDIF
      ENDDO
      DO L=1, MIN(ND,NDMAX)-1
        E = EMFFAC * AMAX1(REQ(L), REQ(L+1), 0.) + EMFADD
        E = AMAX1(E, EMFMIN)
        E = AMIN1(E, EMFMAX)
        EPSK(L) = E
      ENDDO
      EPSK(ND) = EPSK(ND-1)
      RETURN
      END
