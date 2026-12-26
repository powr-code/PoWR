      SUBROUTINE PLOT_EPSK (ND, NLB, EKSPEC, VELO, VDOP, TAUROSS,
     >                      JOBNUM, MODHEAD)
C****************************************************************
C***  EDDIMIX FREQ (A. Mang, 2026-10): WRplot of the eps used in the
C***  moment equation versus wavelength at three depths of the last
C***  COLI+ / COLI++ (largest eps per 0.005 dex bin, from EPSK_SPEC):
C***    outer wind   interstice where v is closest to vinf / 2
C***    transition   interstice where v is closest to 10 km/s
C***    photosphere  interstice where tau_Ross passes 2/3
C***  Written to the file 'eddimix.plot' in the working directory; 
C***  so the plot
C***  of the latest COLI+ stays visible during the following plain COLIs.
C***    Called by COLI
C****************************************************************
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: ND, NLB, JOBNUM
      REAL, DIMENSION(NLB,ND), INTENT(IN) :: EKSPEC
      REAL, DIMENSION(ND), INTENT(IN) :: VELO, TAUROSS
      REAL, INTENT(IN) :: VDOP
      CHARACTER(100), INTENT(IN) :: MODHEAD
      INTEGER, PARAMETER :: hCPR = 0
      REAL, PARAMETER :: LBMIN = 0., DLB = 0.005
      INTEGER :: LSEL(3), K, L, IB, N, IU, IBLO, IBHI
      REAL, DIMENSION(NLB) :: X, Y
      REAL :: VINF, VM, D, DBEST, XMIN, XMAX, EFLOOR
      CHARACTER(60) :: HEAD1, HEAD2
      CHARACTER(60), DIMENSION(3) :: LAB
      CHARACTER(8), DIMENSION(3), PARAMETER ::
     >  CSTYLE = (/ 'COLOR=1 ', 'COLOR=2 ', 'COLOR=4 ' /)
      CHARACTER(1) :: BS

      BS = CHAR(92)
      VINF = VELO(1) * VDOP

C***  The three depths
      DO K=1, 2
        DBEST = 1.E30
        LSEL(K) = 1
        DO L=1, ND-1
          VM = 0.5 * (VELO(L) + VELO(L+1)) * VDOP
          IF (K .EQ. 1) THEN
            D = ABS(VM - 0.5 * VINF)
          ELSE
            D = ABS(LOG10(MAX(VM, 1.E-10) / 10.))
          ENDIF
          IF (D .LT. DBEST) THEN
            DBEST = D
            LSEL(K) = L
          ENDIF
        ENDDO
      ENDDO
      LSEL(3) = ND - 1
      DO L=1, ND-1
        IF (TAUROSS(L+1) .GE. 2./3.) THEN
          LSEL(3) = L
          EXIT
        ENDIF
      ENDDO
      DO K=1, 3
        VM = 0.5 * (VELO(LSEL(K)) + VELO(LSEL(K)+1)) * VDOP
        IF (K .EQ. 1) WRITE (LAB(K),'(A,I4,A,F8.1,A)')
     >    'outer wind   L=', LSEL(K), '  v=', VM, ' km/s'
        IF (K .EQ. 2) WRITE (LAB(K),'(A,I4,A,F8.2,A)')
     >    'transition   L=', LSEL(K), '  v=', VM, ' km/s'
        IF (K .EQ. 3) WRITE (LAB(K),'(A,I4,A,F7.3)')
     >    'photosphere  L=', LSEL(K), '  #t#&TRoss&M=',
     >    0.5 * (TAUROSS(LSEL(K)) + TAUROSS(LSEL(K)+1))
      ENDDO

C***  x range: from the shortest wavelength of the grid to half a dex
C***  beyond the last bin where eps leaves the floor at one of the three
C***  depths (at least 1 to 4, i.e. 10 to 1E4 A); longward eps is the floor
      IBLO = NLB
      IBHI = 1
      DO K=1, 3
        EFLOOR = 1.E30
        DO IB=1, NLB
          IF (EKSPEC(IB,LSEL(K)) .GT. 0.) THEN
            IBLO = MIN(IBLO, IB)
            EFLOOR = MIN(EFLOOR, EKSPEC(IB,LSEL(K)))
          ENDIF
        ENDDO
        DO IB=1, NLB
          IF (EKSPEC(IB,LSEL(K)) .GT. 1.03 * EFLOOR) IBHI = MAX(IBHI,IB)
        ENDDO
      ENDDO
      IF (IBLO .GE. NLB) RETURN
      XMIN = MIN(1., FLOAT(INT(LBMIN + (IBLO - 1) * DLB)))
      XMAX = MAX(4., FLOAT(NINT(2. * (LBMIN + IBHI * DLB) + 1.)) / 2.)

      OPEN (NEWUNIT=IU, FILE='eddimix.plot', STATUS='REPLACE')
      HEAD1 = ' EDDIMIX FREQ: EPS USED PER FREQUENCY AT THREE DEPTHS'
      HEAD2 = MODHEAD(13:32)
      HEAD2(22:) = 'EPS(LAMBDA), LARGEST PER 0.005 DEX'
      WRITE (IU, '(A,A)') 'PLOT: ', HEAD1
      WRITE (IU, '(A)') BS // 'INBOX'
      WRITE (IU, '(A)') BS // 'FONT=HELVET'
      WRITE (IU, '(A,I7)')
     >   BS // 'LUNA XMAX YMAX 0.7 0. 0.4 -90. JOB No.', JOBNUM
      DO K=1, 3
        WRITE (IU, '(A)') BS // CSTYLE(K)
        WRITE (IU, '(A,F3.1,A)') BS // 'LUN XMIN YMAX 0.5 M-',
     >    0.5 + 0.5 * FLOAT(K), ' 0.3 ' // TRIM(LAB(K))
      ENDDO
      WRITE (IU, '(A)') BS // 'COLOR=1'

      DO K=1, 3
        N = 0
        DO IB=1, NLB
          IF (LBMIN + (FLOAT(IB) - 0.5) * DLB .GT. XMAX) EXIT
          IF (EKSPEC(IB,LSEL(K)) .GT. 0.) THEN
            N = N + 1
            X(N) = LBMIN + (FLOAT(IB) - 0.5) * DLB
            Y(N) = LOG10(EKSPEC(IB,LSEL(K)))
          ENDIF
        ENDDO
        IF (K .EQ. 1) THEN
          CALL PLOTANF (IU, HEAD1, HEAD2,
     >      BS // 'CENTER' // BS // 'log (wavelength / Angstrom)',
     >      BS // 'CENTER' // BS // 'log #e#',
     >      0., XMIN, XMAX, 0.5, 1., 0.,
     >      0., 0., 0., 0.5, 1., 0.,
     >      X, Y, N, 5)
        ELSE
          CALL PLOTCONS (IU, X, Y, N, CSTYLE(K))
        ENDIF
      ENDDO
      CLOSE (IU)
      WRITE (hCPR,'(A,3I5)') 'EDDIMIX FREQ: eps(lambda) at L =',
     >  LSEL(1), LSEL(2), LSEL(3)
      WRITE (hCPR,'(A)') '  written to eddimix.plot'

      RETURN
      END
