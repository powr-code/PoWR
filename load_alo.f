      SUBROUTINE LOAD_ALO (ND, NDDIM, NDIM, MAXINDE, LASTIND, NAUTO,
     >                     INDLOW, INDNUP, EINST,
     >                     XLAMAPPMEAN, XLAMAPPUMEAN, XLAMAPPLMEAN,
     >                     iALOentry, OPL)
C*******************************************************************************
C***  READING THE ALO FILE (WRITTEN BY COLI IN CASE OF "XJLAPP COLI")
C***  FOR MAIN PROGRAM "STEAL"
C***  iALOentry = 0 : no ALO file or no ALO entries found
C***              1 : diagonal ALO found
C***              3 : diagonal and tri-diagonal ALO found
C***  CALLED FROM: STEAL
C***  written by CLAUDE
C*******************************************************************************

      IMPLICIT NONE

      INTEGER, INTENT(IN) :: ND, NDDIM, NDIM, MAXINDE, LASTIND, NAUTO
      INTEGER, DIMENSION(LASTIND), INTENT(IN) :: INDNUP, INDLOW
      REAL, DIMENSION(NDIM,NDIM), INTENT(IN) :: EINST
      REAL, DIMENSION(NDDIM * MAXINDE) :: XLAMAPPMEAN,
     >                                    XLAMAPPUMEAN, XLAMAPPLMEAN
      INTEGER, INTENT(OUT) :: iALOentry

      INTEGER :: IND, NUP, LOW, LASTINDAUTO, IERR, IDUMMY
      LOGICAL :: BALOEXIST, bFIRST
      CHARACTER(8) :: NAME, OPL

      !File and channel handles (=KANAL)
      INTEGER, PARAMETER :: hALO  = 23      !integer handle of the ALO file

      LASTINDAUTO = LASTIND + NAUTO

C***  Open file ALO written by COLI in case of XJLAPP COLI
      INQUIRE (FILE='ALO', EXIST=BALOEXIST)
      IF (.NOT. BALOEXIST) THEN
        iALOentry = 0
        IF (OPL == 'COLI') THEN
           WRITE (0,*) '*** WARNING: ALO-LINE=COLI requested, but' //
     >      ' file ALO not found -- fallback to ALO-LINE=LCORE'
           OPL = 'LCORE'
        ENDIF
        RETURN
      ENDIF
      CALL OPENEXMS (hALO, IDUMMY, IDUMMY, 'ALO', 'UNKNOWN', IERR)

C***  ALOs from "XJLAPP COLI" are only calculated for normal lines
C***  The first (non-rudimental) line decides which entries exist
      iALOentry = 1
      bFIRST = .TRUE.
      DO IND=1, LASTINDAUTO
C***     skip rudimental lines
         IF (IND .LE. LASTIND) THEN
            NUP=INDNUP(IND)
            LOW=INDLOW(IND)
            IF (EINST(LOW,NUP) == -2.) CYCLE
         ENDIF

         WRITE (NAME, '(A3, I5)')   'ALO', IND
         CALL READMS (hALO,XLAMAPPMEAN(1+ND*(IND-1)),ND,NAME, IERR)
         IF (bFIRST .AND. IERR == -10) THEN
            iALOentry = 0
            EXIT
         ENDIF
         IF (bFIRST) iALOentry = 3
         IF (iALOentry == 3) THEN
           WRITE (NAME, '(A3, I5)')   'ALU', IND
           CALL READMS (hALO,XLAMAPPUMEAN(1+ND*(IND-1)),ND,NAME, IERR)
           IF (bFIRST .AND. IERR == -10) iALOentry = 1
           WRITE (NAME, '(A3, I5)')   'ALL', IND
           CALL READMS (hALO,XLAMAPPLMEAN(1+ND*(IND-1)),ND,NAME, IERR)
           IF (bFIRST .AND. IERR == -10) iALOentry = 1
         ENDIF
         bFIRST = .FALSE.
      ENDDO

      CALL CLOSMS (hALO, IERR)

      RETURN
      END
