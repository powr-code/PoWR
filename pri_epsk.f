      SUBROUTINE PRI_EPSK (ND, NEKBIN, NEKHIST, EKMIN, EKMAX, EKLMAX,
     >                     NEKGT1, NEKFREQ, VELO, VDOP, ITMAX, JOBNUM)
C****************************************************************
C***  EDDIMIX FREQ (A. Mang, 2026-10): replaces the EPSG overview
C***  (PRI_EPSG, 'EMIX' lines) when eps is chosen per frequency: per
C***  interstice L (between depth points L and L+1), minimum, median
C***  and maximum of the eps used in the moment equation over all
C***  frequencies of the last iteration, the wavelength of the maximum
C***  and the share of frequencies with eps > 1. Lines start with
C***  'EMIXF:' (grep). Median from a 0.01 dex histogram (EPSK_STAT).
C***    Called by COLI
C****************************************************************
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: ND, NEKBIN, NEKFREQ, ITMAX, JOBNUM
      INTEGER, DIMENSION(NEKBIN,ND), INTENT(IN) :: NEKHIST
      REAL, DIMENSION(ND), INTENT(IN) :: EKMIN, EKMAX, EKLMAX, VELO
      INTEGER, DIMENSION(ND), INTENT(IN) :: NEKGT1
      REAL, INTENT(IN) :: VDOP
      INTEGER, PARAMETER :: hCPR = 0
      INTEGER :: L, IB, NCUM, NHALF
      REAL :: EMED, VMID

      IF (NEKFREQ .LE. 0) RETURN
      WRITE (hCPR,*)
      WRITE (hCPR,'(A,I7,A,I2,A,I7)')
     >  'EDDIMIX FREQ: eps used in the moment equation, over',
     >  NEKFREQ, ' frequencies of iteration IT=', ITMAX,
     >  ', job', JOBNUM
      WRITE (hCPR,'(A)')
     >  '  (replaces the EMIX table; the per-depth EPSG is not used '
     >  // 'with EDDIMIX FREQ. L = interstice L..L+1, median to '
     >  // '0.01 dex)'
      WRITE (hCPR,'(A)') 'EMIXF:    L   v[km/s]       min    median'
     >  // '       max  lambda(max)[A]  eps>1[%]'
      NHALF = (NEKFREQ + 1) / 2
      DO L=1, ND-1
        NCUM = 0
        DO IB=1, NEKBIN
          NCUM = NCUM + NEKHIST(IB,L)
          IF (NCUM .GE. NHALF) EXIT
        ENDDO
        EMED = 10.**(-3. + (FLOAT(IB) - 0.5) * 0.01)
        EMED = MAX(EKMIN(L), MIN(EKMAX(L), EMED))
C***    median in the bin of the minimum (e.g. the ADD floor): the minimum
        IF (EKMIN(L) .GT. 0.) THEN
          IF (IB .EQ. MAX(1, MIN(NEKBIN,
     >        INT((LOG10(EKMIN(L)) + 3.) * 100.) + 1))) EMED = EKMIN(L)
        ENDIF
        VMID = 0.5 * (VELO(L) + VELO(L+1)) * VDOP
        WRITE (hCPR,'(A,I5,F10.2,3(1X,1PE9.2),0PF16.3,F10.1)')
     >    'EMIXF:', L, VMID, EKMIN(L), EMED, EKMAX(L), EKLMAX(L),
     >    100. * FLOAT(NEKGT1(L)) / FLOAT(NEKFREQ)
      ENDDO
      WRITE (hCPR,*)

      RETURN
      END
