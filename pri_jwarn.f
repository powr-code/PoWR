      SUBROUTINE PRI_JWARN (NJWARN, NJWLINE, JWI, JWR, NJWTOP, JWLIMIT,
     >                      LEVEL, NDIM, VELO, VDOP, ND)
C****************************************************************
C***  JWARN (A. Mang, 2026-10): list of the lines whose J-bar from the
C***  ray-by-ray J differs from the moment J-bar (collected by
C***  CHECK_LINES), worst first, at the end of the job:
C***    first the lines with moment J-bar <= 0 where the ray J-bar is
C***    positive (most such depths first), then by |log10(mom/ray)|.
C***  NJWTOP lines are listed (0 = all), each starting with
C***  'WARNING JWARN:' (grep); one summary line follows.
C***    Called by COLI
C****************************************************************
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: NJWARN, NJWLINE, NJWTOP, NDIM, ND
      INTEGER, DIMENSION(8,*), INTENT(IN) :: JWI
      REAL, DIMENSION(2,*), INTENT(IN) :: JWR
      REAL, INTENT(IN) :: JWLIMIT, VDOP
      CHARACTER(10), DIMENSION(NDIM), INTENT(IN) :: LEVEL
      REAL, DIMENSION(ND), INTENT(IN) :: VELO
      INTEGER, PARAMETER :: hCPR = 0
      INTEGER, DIMENSION(NJWARN) :: IDX
      INTEGER :: I, J, JBEST, ITMP, NPRINT, LM
      REAL :: VLM
      LOGICAL :: BWORSE

      WRITE (hCPR,*)
C***  Compact layout (Hamann, 2026-10-28): dex = log10(mom/ray) is
C***    defined once here, not repeated in the column header
      WRITE (hCPR,'(A,F5.2,A,I6,A,I6,A)')
     >  'JWARN: dex = log10(J-bar moment / J-bar ray); |dex| >',
     >  JWLIMIT, ' or moment J-bar <= 0 in', NJWARN, ' of',
     >  NJWLINE, ' lines (depths with a level at POPMIN not checked)'
      IF (NJWARN .LE. 0) RETURN

      IF (NJWTOP .GT. 0) THEN
        NPRINT = MIN(NJWTOP, NJWARN)
      ELSE
        NPRINT = NJWARN
      ENDIF
      DO I=1, NJWARN
        IDX(I) = I
      ENDDO
C***  Partial selection sort: the NPRINT worst lines to the front
      DO I=1, NPRINT
        JBEST = I
        DO J=I+1, NJWARN
          IF (JWI(8,IDX(J)) .NE. JWI(8,IDX(JBEST))) THEN
            BWORSE = JWI(8,IDX(J)) .GT. JWI(8,IDX(JBEST))
          ELSE
            BWORSE = ABS(JWR(2,IDX(J))) .GT. ABS(JWR(2,IDX(JBEST)))
          ENDIF
          IF (BWORSE) JBEST = J
        ENDDO
        ITMP = IDX(I)
        IDX(I) = IDX(JBEST)
        IDX(JBEST) = ITMP
      ENDDO

C***  Columns: rank, line index, upper - lower level, wavelength, dex at
C***    the worst depth L and its velocity, range of depths beyond the
C***    limit, number of depths with moment J-bar <= 0
      WRITE (hCPR,'(A)') 'WARNING JWARN: rank    IND upper     -lower  '
     >  // '       lambda[A]    dex   L v[km/s]  L range n<=0'
      DO I=1, NPRINT
        J = IDX(I)
        LM = JWI(4,J)
        IF (LM .GT. 0) THEN
          VLM = VELO(LM) * VDOP
        ELSE
          VLM = 0.
        ENDIF
        WRITE (hCPR,'(A,I5,I7,1X,A10,A,A10,F11.2,SP,F7.2,SS,I4,I8,
     >                I5,A,I3,I5)')
     >    'WARNING JWARN:', I, JWI(1,J), LEVEL(JWI(2,J)), '-',
     >    LEVEL(JWI(3,J)), JWR(1,J), JWR(2,J), LM, NINT(VLM),
     >    JWI(6,J), '-', JWI(7,J), JWI(8,J)
      ENDDO
      IF (NPRINT .LT. NJWARN) WRITE (hCPR,'(A,I5,A,I6,A)')
     >  'WARNING JWARN: the', NPRINT, ' worst of', NJWARN,
     >  ' lines listed (JWARN ALL lists all)'
      WRITE (hCPR,*)

      RETURN
      END
