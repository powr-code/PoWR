      SUBROUTINE EPSK_STAT (ND, EPSK, XLAMK, NEKBIN, NEKHIST, EKMIN,
     >                      EKMAX, EKLMAX, NEKGT1, NEKFREQ)
C****************************************************************
C***  EDDIMIX FREQ (A. Mang, 2026-10): statistics of the per-frequency
C***  eps actually handed to COLIMO in the last iteration; one call per
C***  frequency, printed at the end of the job by PRI_EPSK.
C***  Per interstice L: exact minimum and maximum (and the wavelength
C***  of the maximum), number of frequencies with eps > 1, and a
C***  histogram in log10(eps) with bins of 0.01 dex from -3 to +5
C***  (values outside go to the first / last bin) for the median.
C***    Called by COLI
C****************************************************************
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: ND, NEKBIN
      REAL, DIMENSION(ND), INTENT(IN) :: EPSK
      REAL, INTENT(IN) :: XLAMK
      INTEGER, DIMENSION(NEKBIN,ND), INTENT(INOUT) :: NEKHIST
      REAL, DIMENSION(ND), INTENT(INOUT) :: EKMIN, EKMAX, EKLMAX
      INTEGER, DIMENSION(ND), INTENT(INOUT) :: NEKGT1
      INTEGER, INTENT(INOUT) :: NEKFREQ
      INTEGER :: L, IB
      REAL :: E

      NEKFREQ = NEKFREQ + 1
      DO L=1, ND-1
        E = EPSK(L)
        IF (E .LT. EKMIN(L)) EKMIN(L) = E
        IF (E .GT. EKMAX(L)) THEN
          EKMAX(L) = E
          EKLMAX(L) = XLAMK
        ENDIF
        IF (E .GT. 1.) NEKGT1(L) = NEKGT1(L) + 1
        IF (E .GT. 0.) THEN
          IB = INT((LOG10(E) + 3.) * 100.) + 1
          IB = MAX(1, MIN(NEKBIN, IB))
        ELSE
          IB = 1
        ENDIF
        NEKHIST(IB,L) = NEKHIST(IB,L) + 1
      ENDDO

      RETURN
      END
