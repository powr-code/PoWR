      SUBROUTINE EPSK_SPEC (ND, EPSK, XLAMK, NLB, EKSPEC)
C****************************************************************
C***  EDDIMIX FREQ (A. Mang, 2026-10): spectrum of the eps used in the
C***  moment equation, for the plot of PLOT_EPSK. One call per frequency
C***  of the last iteration of a COLI+ / COLI++: for every interstice L,
C***  EKSPEC(IB,L) keeps the largest eps of the frequencies that fall into
C***  wavelength bin IB (bins of 0.005 dex in log10(lambda/A) from 0 up;
C***  EKSPEC < 0 = no frequency in that bin).
C***    Called by COLI
C****************************************************************
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: ND, NLB
      REAL, DIMENSION(ND), INTENT(IN) :: EPSK
      REAL, INTENT(IN) :: XLAMK
      REAL, DIMENSION(NLB,ND), INTENT(INOUT) :: EKSPEC
      REAL, PARAMETER :: LBMIN = 0., DLB = 0.005
      INTEGER :: L, IB

      IF (XLAMK .LE. 0.) RETURN
      IB = INT((LOG10(XLAMK) - LBMIN) / DLB) + 1
      IB = MAX(1, MIN(NLB, IB))
      DO L=1, ND-1
        EKSPEC(IB,L) = MAX(EKSPEC(IB,L), EPSK(L))
      ENDDO

      RETURN
      END
