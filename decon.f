      SUBROUTINE DECON (LSOPA,LSINT,IFLUX,JOBMAX,MODHIST, 
     >                  BUNLU, IVERS, XDATA, MAXXDAT, NEW_XDATA)
C***********************************************************************
C***  DECODING INPUT OPTIONS, CALLED FROM WRCONT *******************************
C***********************************************************************

      IMPLICIT NONE

      INTEGER :: I, NPAR, IFLUX, JOBMAX, IVERS,
     >           LSOPA, LSINT, IDX, NPAR_X, MAXXDAT
      INTEGER, DIMENSION(1) :: MODHIST

      CHARACTER(14), DIMENSION(5) :: ACTPAR
      CHARACTER(80) :: KARTE
      CHARACTER*20 ACTPAR_X

      LOGICAL BUNLU, XACTIVE, NEW_XDATA
      !File and channel handles (=KANAL)
      INTEGER, PARAMETER :: hCPR = 0 !write to wruniqX.cpr (stderr)

      REAL XDATA(MAXXDAT), SCRATCH

C***  DEFAULT VALUES
      LSOPA=-1
      LSINT=-1
      IFLUX=-1
      JOBMAX=-1
      BUNLU = .FALSE.
      IVERS = 4

C***  XDATA are only read here if not present on MODEL yet
      XACTIVE = (XDATA(1) .GT. .0)

      OPEN (1,FILE='CARDS', STATUS='UNKNOWN')
      REWIND (1)

      DO !--- Loop over all CARDS lines ---

        READ (1, '(A)', END=1) KARTE

        CALL SARGC(KARTE,NPAR)
        IF ( NPAR .LT. 1) CYCLE
        IF ( NPAR .GT. 5) NPAR = 5

        DO I=1, NPAR
          CALL SARGV(KARTE,I,ACTPAR(I))
        ENDDO

C***    PRINT options ************************

        IF (ACTPAR(1) .EQ. 'PRINT') THEN
C                           =====
          IF (ACTPAR(2) .EQ. 'FLUX') THEN
C                             ====
             IFLUX=1

          ELSE IF (ACTPAR(2) .EQ. 'INT') THEN
C                                  ===
             READ (ACTPAR(3), *, ERR=90) LSINT
             IF (LSINT .EQ. 0) LSINT=1

          ELSE IF (ACTPAR(2) .EQ. 'OPA ') THEN
C                                  ===
             READ (ACTPAR(3), *, ERR=90) LSOPA
             IF (LSOPA .EQ. 0) LSOPA=1

          ENDIF

C***    Other (not PRINT) options *****************************

        ELSE IF (ACTPAR(1) .EQ. 'JOBMAX') THEN
C                                ======
          READ (ACTPAR(2), *, ERR=90) JOBMAX

        ELSE IF (ACTPAR(1) .EQ. 'UNLUTEC') THEN
C                                =======
          BUNLU=.TRUE.

        ELSE IF (ACTPAR(1) .EQ. 'OB-VERS') THEN
C                                =======
          IF (NPAR .EQ. 2 .OR. ACTPAR(3) .EQ. 'WRCONT') THEN
            READ (ACTPAR(2), *, ERR=90) IVERS
          ENDIF

C*********** SPECIAL BLOCK FOR X-RAYS  **************************
      ELSE IF (.NOT. XACTIVE .AND. ACTPAR(1) .EQ. 'XRAY') THEN
C                                                  ====
        NEW_XDATA = .TRUE.

C***    XMM Xray band is default: 0.2 ... 12.0 keV
        XDATA(9)  = 12.398/ 12.0
        XDATA(10) = 12.398/ 0.2

        CALL SARGC(KARTE,NPAR_X)

        DO I=2, NPAR_X - 1
          CALL SARGV (KARTE, I, ACTPAR_X)
          IF (ACTPAR_X .EQ. 'XFILL') THEN
            CALL SARGV (KARTE, I+1, ACTPAR_X)
            READ (ACTPAR_X, '(F20.0)', ERR=92) XDATA(1)
          ELSEIF (ACTPAR_X .EQ. 'XRAYT') THEN
            CALL SARGV (KARTE, I+1, ACTPAR_X)
            READ (ACTPAR_X, '(F20.0)', ERR=92) XDATA(2)
          ELSEIF (ACTPAR_X .EQ. 'XRMIN') THEN
            CALL SARGV (KARTE, I+1, ACTPAR_X)
            READ (ACTPAR_X, '(F20.0)', ERR=92) XDATA(3)
C         Differential Emission Measure for X-rays
          ELSEIF (ACTPAR_X .EQ. 'DIFF-EM-EXP') THEN
           CALL SARGV (KARTE, I+1, ACTPAR_X)
           READ (ACTPAR_X, '(F20.0)', ERR=92) XDATA(4)
           IF (XDATA(4) .NE. 1.5 .AND. XDATA(4) .NE. 2.5) THEN
              WRITE (0,*) '*** Only values 1.5 or 2.5 permitted as'
              WRITE (0,*) '*** exponents for diff. emmission measure'
              GOTO 92
           ENDIF
C         Or second component
          ELSEIF (ACTPAR_X .EQ. 'XFILL2') THEN
            CALL SARGV (KARTE, I+1, ACTPAR_X)
            READ (ACTPAR_X, '(F20.0)', ERR=92) XDATA(5)
          ELSEIF (ACTPAR_X .EQ. 'XRAYT2') THEN
            CALL SARGV (KARTE, I+1, ACTPAR_X)
            READ (ACTPAR_X, '(F20.0)', ERR=92) XDATA(6)
          ELSEIF (ACTPAR_X .EQ. 'XRMIN2') THEN
            CALL SARGV (KARTE, I+1, ACTPAR_X)
            READ (ACTPAR_X, '(F20.0)', ERR=92) XDATA(7)
C         Automatic adjustment of logLx/Lbol
          ELSEIF (ACTPAR_X .EQ. 'LOGLXLBOL') THEN
            CALL SARGV (KARTE, I+1, ACTPAR_X)
            READ (ACTPAR_X, '(F20.0)', ERR=92) XDATA(8)
          ELSEIF (ACTPAR_X .EQ. 'XSTART') THEN
            CALL SARGV (KARTE, I+1, ACTPAR_X)
            READ (ACTPAR_X, '(F20.0)', ERR=92) XDATA(9)
C         In case X-range given in KEV: Lambda(ang)=12.398/E(keV)
          ELSEIF (ACTPAR_X .EQ. 'XSTART_KEV') THEN
            CALL SARGV (KARTE, I+1, ACTPAR_X)
            READ (ACTPAR_X, '(F20.0)', ERR=92) XDATA(9)
            IF (XDATA(9) .LE. 0.0) GOTO 94
            XDATA(9)=12.398/XDATA(9)
          ELSEIF (ACTPAR_X .EQ. 'XEND') THEN
            CALL SARGV (KARTE, I+1, ACTPAR_X)
            READ (ACTPAR_X, '(F20.0)', ERR=92) XDATA(10)
          ELSEIF (ACTPAR_X .EQ. 'XEND_KEV') THEN
            CALL SARGV (KARTE, I+1, ACTPAR_X)
            READ (ACTPAR_X, '(F20.0)', ERR=92) XDATA(10)
            IF (XDATA(10) .LE. 0.0) GOTO 94
            XDATA(10)=12.398/XDATA(10)
          ENDIF
        ENDDO

C       Check for consistency
        IF (XDATA(4) .GT. 0. .AND. XDATA(5) .GT. 0.) THEN
           WRITE (0,*) '*** SORRY, DIFF-EM-EXP does NOT allow 2nd XFILL'
           GOTO 92
        ENDIF
C       ENSURE THAT THE BOUNDARIES GO FROM LOWER TO HIGHER WAVELENGTHS
        IF (XDATA(10) .LT. XDATA(9)) THEN
           SCRATCH = XDATA(10)
           XDATA(10) = XDATA(9)
           XDATA(9) = SCRATCH
        ENDIF


        ENDIF  
 
      ENDDO

C***  END-OF-FILE REACHED *****************************************
    1 CONTINUE
      CLOSE (1)
      RETURN
 
C***  ERROR EXITS **************************************************

   90 WRITE (hCPR,*) '*** DECON: FATAL ERROR WHEN DECODING NUMBER'
      GOTO 92

   94 WRITE (hCPR,*)'DECSTAR: RANGE IN KEV CANNOT INCLUDE 0'
      GOTO 92

   92 WRITE (hCPR,*) '*** THE ERROR OCCURED IN THE FOLLOWING LINE:'
      WRITE (hCPR,*) KARTE(:IDX(KARTE))
      STOP 'ERROR in DECON/WRCONT'
      
      END
