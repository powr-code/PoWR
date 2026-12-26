      SUBROUTINE DECCOLI (LSOPA,LSINT,MODHIST,
     >             LPOPAB,LPOPABD,LEVDEBUG,LPJNUE,
     >             LPJNUED,LASERV,PARALAS, LPSNUE,LPSNUED,
     $             MAXPLOT, RANGE1, RANGE2, EXLAM1, EXLAM2,MAXEXT,
     $             NEWWRC, BCOLIRAY, 
     >             CLHLP, BITCONT, BPLOT, IPLOT, LPLOT, ND, OPC, OPL,
     >             IVERS, BEMIX, EMIXSTART, EMIXMAX,
     >             BEMIXFIX, EMIXFIX, IVERS_FE_EXPFAC, BPLOTALPHA,
     >             XLAM_FINE_START, XLAM_FINE_END, LPLOT_WCHARM, 
     >             XLP1, XLP2, GAMMACOLI, GAMMAT, UNLU_TAUMAX, 
     >             UNLU_TAUMAX2, bKALPHA, bHYDROSOLVE, VELOMODFAK,
     >             bForceCOLIP, bTDIFFUS, DRLINES_CARD)
C*******************************************************************************
C***  DECODES INPUT CARDS FOR MAIN PROGRAM "COLI"
C*******************************************************************************

      !IMPLICIT NONE
 
      DIMENSION LINE(1),MODHIST(1)
      CHARACTER(80) :: KARTE
      CHARACTER*80 DRLINES_CARD
      LOGICAL :: BCOLIRAY, CLHLP, BITCONT, 
     >           BPLOT, BEMIX, BEMIXFIX, BPLOTALPHA
      INTEGER, DIMENSION(MAXPLOT) :: LPOPAB, LPOPABD, LPJNUE, LPJNUED,
     >                               LPSNUE, LPSNUED
      REAL, INTENT(INOUT) :: VELOMODFAK
      REAL :: PARALAS, tempREAL, DELTAC
C***  EDDIMIX FREQ (A. Mang, 2026-10): per-frequency eps
      LOGICAL :: BEMIXFREQ
      REAL :: EMFFAC, EMFADD, EMFMIN, EMFMAX
      INTEGER :: EMFTERM, IPED
      COMMON /EMIXFREQC/ BEMIXFREQ, EMFFAC, EMFADD, EMFMIN, EMFMAX,
     >                   EMFTERM
C***  JWARN (A. Mang, 2026-10): warning when moment and ray-by-ray J-bar of a line differ
      LOGICAL :: BJWARN
      REAL :: JWLIMIT
      INTEGER :: NJWTOP, IJW
      COMMON /JWARNC/ BJWARN, JWLIMIT, NJWTOP
      CHARACTER(30), DIMENSION(20) :: ACTPAR
      CHARACTER(8) :: OPC, OPL
      LOGICAL, INTENT(INOUT) :: bKALPHA, bForceCOLIP, bTDIFFUS
      LOGICAL, INTENT(OUT) :: bHYDROSOLVE
       
      INTEGER :: LSOPA, LSINT, IPLOT, LPLOT
      REAL :: RANGE1, RANGE2, DUNLU, DUNLUR


      !File and channel handles (=KANAL)
      INTEGER, PARAMETER :: hOUT = 6        !write to wruniqX.out (stdout)
      INTEGER, PARAMETER :: hCPR = 0        !write to wruniqX.cpr (stderr)


C***  DEFAULT VALUES
      LSOPA   = -1
      LSINT   = -1
      LEVDEBUG= 0
      LASERV  = 1
      PARALAS = 0.01
      BCOLIRAY = .FALSE.
      CLHLP = .FALSE.
      BITCONT = .TRUE.
      BPLOT = .FALSE.
      IPLOT = ND / 2
      LPLOT = 10000
      OPC = 'NONE'
      IVERS = 4
      BPLOTALPHA = .FALSE.
      bHYDROSOLVE = .FALSE.
      bTDIFFUS = .TRUE.
      DRLINES_CARD = ''
    
C***  Version of exponential factor in Fe lines (rates and eta) 
      IVERS_FE_EXPFAC = 1

C***  NUMBER OF REPEAT ITERATIONS BETWEEN TWO COLI+ JOBS
C***   This default must agree with the definition in DECSTE (STEAL)
      NEWWRC=6

C***  EDDIMIX enabled
      BEMIX = .TRUE.
      EMIXSTART = 1.0
      BEMIXFIX = .FALSE.
      EMIXFIX = 1.0
      EMIXMAX=-1.
C***  EDDIMIX FREQ (A. Mang, 2026-10): per-frequency eps: defaults
      BEMIXFREQ = .FALSE.
      EMFFAC = 2.
      EMFADD = 0.1
      EMFMIN = 0.
      EMFMAX = 1.E30
      EMFTERM = 1
C***  JWARN (A. Mang, 2026-10): warning when moment and ray-by-ray J-bar of a line differ: defaults
C***    on by default (user, 2026-10-26); NO JWARN switches it off
      BJWARN = .TRUE.
      JWLIMIT = 0.3
      NJWTOP = 50

      DO I=1,MAXPLOT
        LPOPAB (I) = 0
        LPOPABD(I) = 0
        LPJNUE (I) = 0
        LPJNUED(I) = 0
        LPSNUE (I) = 0
        LPSNUED(I) = 0
      ENDDO

      NOPLOT = 0
      NJPLOT = 0
      NSPLOT = 0

      RANGE1 = -1.
      RANGE2 = -1.

      EXLAM1 = -1.
      EXLAM2 = -1.

C***  Default values for extension of the fine grid (for Integration in STEALCL)
      XLAM_FINE_START =  100.
      XLAM_FINE_END   = 2000.

C***  Default-Range which is plotted
      XLP1 = 100.
      XLP2 = 1000.

C***  Special PLOT of WCHARM factors; If this set to zero, no plot is prepared
      LPLOT_WCHARM = 0

c      GAMMACOLI = 0.  !this will ALWAYS lead to a crash
      GAMMACOLI = 1.

C***  Parameters for Unsoeld-Lucy method, needed by FREQUINT
      GAMMAT = 0.
      UNLU_TAUMAX = 1000.
      UNLU_TAUMAX2 = 100.

      OPEN (1, FILE='CARDS', STATUS='UNKNOWN')
      REWIND 1
    6 READ (1,FMT='(A)', END=100) KARTE
 
      CALL SARGC(KARTE,NPAR)
      IF ( NPAR < 1) GOTO 6
      IF ( NPAR > 20) NPAR = 20

      DO I=1, NPAR
        CALL SARGV(KARTE,I,ACTPAR(I))
      ENDDO

      IF (ACTPAR(1) .EQ. 'PRINT') THEN
C                         =====
        IF ( ACTPAR(2) .EQ. 'INTL') THEN
C                            ====
            READ (ACTPAR(3),8, ERR=99) XL
    8       FORMAT (F10.0)
            LSINT=IFIX(XL)
            IF (LSINT.EQ.0) LSINT=1

        ELSE IF ( ACTPAR(2) .EQ. 'OPAL') THEN
C                                 ====
            READ (ACTPAR(3),8, ERR=99) XL
            LSOPA=IFIX(XL)
            IF (LSOPA.EQ.0) LSOPA=1

        ENDIF

      ELSEIF ( ACTPAR(1)(:7) .EQ. 'DRLINES' ) THEN
C                              =======
         DRLINES_CARD = KARTE
 
      ELSEIF (ACTPAR(1) .EQ. 'CMFDLEV') THEN
C                         =======
        READ(ACTPAR(2),'(I10)', ERR=99) LEVDEBUG
        GOTO 6
        ENDIF


      IF (ACTPAR(1) .EQ. 'LASERV') THEN
C                         ======
        READ (ACTPAR(2),'(I10)', ERR=99) LASERV
        IF (NPAR == 3) THEN
          READ (ACTPAR(3),'(G10.0)', ERR=99) PARALAS
        ELSEIF (NPAR > 3) THEN
          DO IPAR=3, NPAR-1
            SELECTCASE (ACTPAR(IPAR))
              CASE ('LINES', 'LINE', 'L')
                IF (NPAR >= (IPAR+1)) THEN
                  READ (ACTPAR(IPAR+1), '(F10.0)', IOSTAT=IERR) tempREAL
                  IF (IERR == 0) THEN
                    PARALAS = tempREAL
                  ENDIF                    
                ENDIF
            ENDSELECT
          ENDDO
        ENDIF
        GOTO 6
        ENDIF

      IF (ACTPAR(1) .EQ. 'EXTEND') THEN
C                         ======
        READ (ACTPAR(2), '(F10.0)', ERR=99) EXLAM1
        READ (ACTPAR(3), '(F10.0)', ERR=99) EXLAM2
        GOTO 6
      ENDIF

      IF (ACTPAR(1) .EQ. 'NEWWRC' ) THEN
C                         ======
         READ (ACTPAR(2),'(F10.0)',ERR=99) XL
         NEWWRC=IFIX(XL)
      ENDIF

      IF (ACTPAR(1) .EQ. 'OB-VERS') THEN
C                         =======
         IF (NPAR .EQ. 2 .OR. ACTPAR(3) .EQ. 'COLI') THEN
           READ (ACTPAR(2),'(I10.0)', ERR=99) IVERS
         ENDIF
      ENDIF

      IF (ACTPAR(1) == 'NOTDIFFUS') THEN
C                       =========
         bTDIFFUS = .FALSE.
      ENDIF
         
C********************  CMF PLOT OPTION  **********************************

      IF (ACTPAR(1) .EQ. 'CMFPLOT') THEN
C                         =======
        IF (NPAR .LT. 2) THEN
         PRINT *,'CMFPLOT: MISSING OPTION(S)'
         GOTO 6
         ENDIF
C***  CMFPLOT RANGE lambda1 lambda2
C***    - WITH THIS OPTION, ONLY ONE PLOT OF EACH QUANTITY (J, KAPPA, S) 
C***     IS POSSIBLE
        IF (ACTPAR(2) .EQ. 'RANGE') THEN
C                           =====
           MAXPLOT = 1
           READ (ACTPAR(3), '(F10.0)', ERR=99) RANGE1
           READ (ACTPAR(4), '(F10.0)', ERR=99) RANGE2
           GOTO 6
           ENDIF

        IF (ACTPAR(2) .EQ. 'OPAB') THEN
C                           ====
         IF (NOPLOT.EQ.MAXPLOT) THEN
          PRINT *,'CMF DECODE WARNING > EXTRA PLOTOPTIONS IGNORED'
          GOTO 6
         ENDIF
         NOPLOT=NOPLOT+1
         READ(ACTPAR(3),'(I10)', ERR=99) LPOPAB(NOPLOT)
         READ(ACTPAR(4),'(I10)', ERR=99) LPOPABD(NOPLOT)
         GOTO 6
         ENDIF

        IF (ACTPAR(2) .EQ. 'JNUE') THEN
C                           ====
         IF (NJPLOT.EQ.MAXPLOT) THEN
          PRINT *,'CMF DECODE WARNING > EXTRA PLOTOPTIONS IGNORED'
          GOTO 6
         ENDIF
         NJPLOT = NJPLOT + 1
         READ (ACTPAR(3),'(I10)', ERR=99) LPJNUE(NJPLOT)
         READ (ACTPAR(4),'(I10)', ERR=99) LPJNUED(NJPLOT)
         GOTO 6
         ENDIF

        IF (ACTPAR(2) .EQ. 'SNUE') THEN
C                           ====
         IF (NSPLOT.EQ.MAXPLOT) THEN
          PRINT *,'CMF DECODE WARNING > EXTRA PLOTOPTIONS IGNORED'
          GOTO 6
         ENDIF
         NSPLOT=NSPLOT+1
         READ (ACTPAR(3), '(I10)', ERR=99) LPSNUE(NSPLOT)
         READ (ACTPAR(4), '(I10)', ERR=99) LPSNUED(NSPLOT)
         GOTO 6
         ENDIF

      ENDIF

      IF (ACTPAR(1) .EQ. 'PLOT') THEN
C                           ====
           IF (ACTPAR(2) == 'ALPHA') THEN
              BPLOTALPHA = .TRUE.
              GOTO 6
           ENDIF
      ENDIF

      IF (ACTPAR(1) .EQ. 'PURE' .AND. ACTPAR(2) .EQ. 'COLIRAY') THEN
C                           ====                       =======
         BCOLIRAY = .TRUE.
         GOTO 6
      ENDIF

      IF (ACTPAR(1) .EQ. 'OPC') THEN
C                           ===
         OPC = ACTPAR(2)
         GOTO 6
      ENDIF

C***  New version, includes DELTAC on same line
C***  Same block for DECCOLI and DECSTE 
      IF (ACTPAR(1)(:8) .EQ. 'ALO-CONT' .OR. 
C                               ========
     >    ACTPAR(1)(:8) .EQ. 'ALO_CONT') THEN
C                               ========
         IF (NPAR .LT. 2) GOTO 99
         OPC = ACTPAR(2)

C*       Following block reads DELTAC - not be needed in DECCOLI
         IF (NPAR .GE. 3) THEN
            IF (ACTPAR(3) .EQ. 'DELTAC') THEN
               IF (NPAR .LT. 4) GOTO 998
               READ (ACTPAR(4),'(F30.0)', ERR=998) DELTAC
            ENDIF
         ENDIF
         GOTO 6
      ENDIF

      IF (ACTPAR(1) .EQ. 'COLI') THEN
C                           ====
          IF (ACTPAR(2) .EQ. 'OUTPUT' .AND. ACTPAR(3) .EQ. 'ONLY') THEN
            CLHLP = .TRUE.
            GOTO 6
          ENDIF

          IF (ACTPAR(2) .EQ. 'PLOT') THEN
            BPLOT = .TRUE.
            IF (NPAR .GE. 3) THEN
              READ (ACTPAR(3),'(I10)', ERR=99) IPLOT
            ENDIF
            IF (NPAR .GE. 4) THEN
              READ (ACTPAR(4),'(I10)', ERR=99) LPLOT
            ENDIF
            GOTO 6

          ELSE IF (ACTPAR(2) .EQ. 'PLOT_WCHARM') THEN
            READ (ACTPAR(3),'(I10)', ERR=99) LPLOT_WCHARM

          ELSE IF (ACTPAR(2) .EQ. 'UNLUPAR') THEN
            DO IPAR=3, NPAR-1
               IF (ACTPAR(IPAR) .EQ. 'GAMMAT') THEN
                  READ (ACTPAR(IPAR+1),'(F10.0)', ERR=99) GAMMAT
               ELSE IF (ACTPAR(IPAR) .EQ. 'TAUMAX') THEN
                  READ (ACTPAR(IPAR+1),'(F10.0)', ERR=99) UNLU_TAUMAX
               ELSE IF (ACTPAR(IPAR) .EQ. 'TAUMAX2') THEN
                  READ (ACTPAR(IPAR+1),'(F10.0)', ERR=99) UNLU_TAUMAX2
               ENDIF
            ENDDO
          ENDIF
          IF (ACTPAR(2) .EQ. 'COLI+') THEN
C                             =====
            NEWWRC = 1
            bForceCOLIP = .TRUE.
            GOTO 6
          ENDIF
          IF (ACTPAR(2) .EQ. 'PLOTRANGE') THEN
            READ (ACTPAR(3),'(F10.0)', ERR=99) XLP1
            READ (ACTPAR(4),'(F10.0)', ERR=99) XLP2
            GOTO 6
          ENDIF
          IF (ACTPAR(2) .EQ. 'GAMMA') THEN
            READ (ACTPAR(3),'(F10.0)', ERR=99) GAMMACOLI
            GOTO 6
          ENDIF
      ENDIF
C***  End of Options beginning with COLI ...

      IF (KARTE(:22) == 'NO CONTINUUM ITERATION') THEN
C                          ======================
         BITCONT = .FALSE.
         GOTO 6
      ENDIF

      IF (ACTPAR(1) .EQ. 'NO' .AND. 
     >    ACTPAR(2) .EQ. 'EDDIMIX') THEN
C                           =======
         BEMIX = .FALSE.
         GOTO 6
      ENDIF

      IF (ACTPAR(1) .EQ. 'EDDIMIX') THEN
C                         =======
         IF (NPAR .LT. 2) THEN
            WRITE (0,*) 'ERROR: EDDIMIX needs parameters'
            GOTO 99
         ENDIF

         IF (ACTPAR(2) .EQ. 'START') THEN
C                            =====
            IF (NPAR .LT. 3) THEN
               WRITE (0,*) 'ERROR: EDDIMIX START needs a value'
               GOTO 99
            ENDIF
            READ (ACTPAR(3),'(F10.0)', ERR=99) EMIXSTART
            GOTO 6

         ELSEIF (ACTPAR(2) .EQ. 'FIX' .OR. ACTPAR(2) .EQ. 'MIN') THEN
C                                ===
            BEMIXFIX = .TRUE.
            IF (NPAR .LT. 3) THEN
               WRITE (0,*) 'ERROR: EDDIMIX MIN needs a value'
               GOTO 99
            ENDIF
            READ (ACTPAR(3),'(F10.0)', ERR=99) EMIXFIX
            GOTO 6
         ELSEIF (ACTPAR(2) .EQ. 'MAX') THEN
C                                ===
            IF (NPAR .LT. 3) THEN
               WRITE (0,*) 'ERROR: EDDIMIX MAX needs a value'
               GOTO 99
            ENDIF
            READ (ACTPAR(3),'(F10.0)', ERR=99) EMIXMAX

         ELSEIF (ACTPAR(2) .EQ. 'FREQ') THEN
C***                             ====
C***  EDDIMIX FREQ (A. Mang, 2026-10): per-frequency eps
C***  EDDIMIX FREQ [FAC <f>] [ADD <a>] [MIN <m>] [MAX <M>] [TERM FULL|HJ]
C***    frequency-dependent eps: in every ray-by-ray pass, for each
C***    frequency, eps = FAC * max(requirement of this frequency, 0) + ADD,
C***    limited to [MIN, MAX]; stored per frequency in the EDDI file.
C***    TERM HJ: requirement -H/J only (the wind-base term is left to
C***    the EDDIG reset). Replaces the EDDIMIX START/FIX/MAX lines.
            BEMIXFREQ = .TRUE.
            DO IPED=3, NPAR-1, 2
               IF (ACTPAR(IPED) .EQ. 'FAC') THEN
                  READ (ACTPAR(IPED+1),'(F30.0)', ERR=99) EMFFAC
               ELSEIF (ACTPAR(IPED) .EQ. 'ADD') THEN
                  READ (ACTPAR(IPED+1),'(F30.0)', ERR=99) EMFADD
               ELSEIF (ACTPAR(IPED) .EQ. 'MIN') THEN
                  READ (ACTPAR(IPED+1),'(F30.0)', ERR=99) EMFMIN
               ELSEIF (ACTPAR(IPED) .EQ. 'MAX') THEN
                  READ (ACTPAR(IPED+1),'(F30.0)', ERR=99) EMFMAX
               ELSEIF (ACTPAR(IPED) .EQ. 'TERM') THEN
                  IF (ACTPAR(IPED+1) .EQ. 'FULL') THEN
                     EMFTERM = 0
                  ELSEIF (ACTPAR(IPED+1) .EQ. 'HJ') THEN
                     EMFTERM = 1
                  ELSE
                     GOTO 99
                  ENDIF
               ELSE
                  GOTO 99
               ENDIF
            ENDDO
            IF (MOD(NPAR,2) .NE. 0) GOTO 99
         ENDIF
         GOTO 6
      ENDIF
C***  End of EDDIMIX options

C***  JWARN (A. Mang, 2026-10): warning when moment and ray-by-ray J-bar of a line differ
C***  JWARN [LIMIT <dex>] [TOP <n> | ALL] : in every job with a ray-by-ray
C***    pass (COLI+, COLI++) the J-bar of each line is also integrated
C***    from the ray-by-ray J; lines where |log10(J-bar moment / J-bar ray)|
C***    exceeds LIMIT (default 0.3 dex) at any depth, or where the moment
C***    J-bar is <= 0 while the ray J-bar is positive, are collected and
C***    listed at the end of the job, worst first: the TOP n (default 50)
C***    or ALL of them. Report only: nothing in the model is changed.
C***    On by default: the card only sets the options; NO JWARN switches
C***    the check off.
        IF (ACTPAR(1) .EQ. 'NO' .AND. ACTPAR(2) .EQ. 'JWARN') THEN
          BJWARN = .FALSE.
          GOTO 6
        ENDIF
        IF (ACTPAR(1) .EQ. 'JWARN') THEN
          BJWARN = .TRUE.
          IJW = 2
          DO WHILE (IJW .LE. NPAR)
            IF (ACTPAR(IJW) .EQ. 'LIMIT' .AND. IJW .LT. NPAR) THEN
              READ (ACTPAR(IJW+1),'(F10.0)', ERR=99) JWLIMIT
              IF (JWLIMIT .LE. 0.) GOTO 99
              IJW = IJW + 2
            ELSEIF (ACTPAR(IJW) .EQ. 'TOP' .AND. IJW .LT. NPAR) THEN
              READ (ACTPAR(IJW+1),'(I10)', ERR=99) NJWTOP
              IF (NJWTOP .LE. 0) GOTO 99
              IJW = IJW + 2
            ELSEIF (ACTPAR(IJW) .EQ. 'ALL') THEN
              NJWTOP = 0
              IJW = IJW + 1
            ELSE
              GOTO 99
            ENDIF
          ENDDO
          GOTO 6
        ENDIF

        IF (ACTPAR(1)(:16) == 'IRONLINES-EXPFAC') THEN
C                              ================
           IF (ACTPAR(2) == 'OFF') THEN
              IVERS_FE_EXPFAC = 0
              WRITE (0,*) '*** WARNING: non-standard ' // KARTE
           ELSEIF (ACTPAR(2) == 'TEFF') THEN
              IVERS_FE_EXPFAC = 1
           ELSEIF (ACTPAR(2) == 'TRADITIONAL') THEN
              IVERS_FE_EXPFAC = 2
              WRITE (0,*) '*** WARNING: non-standard ' // KARTE
           ELSE
              WRITE (0,*) '*** WARNING: Invalid option ' // KARTE
           ENDIF
         GOTO 6
         ENDIF

        !Force calculation of force multipliers
        ! Note: Usually this is automatically forced from the HYDRO interval option
        !       By using the FORCEMULTIPLIERS card you can ensure that the calculation
        !       is done at every COLI even if the HYDRO calculations are never performed
        !Full syntax is FORCEMULTIPLIERS but ACTPAR currently only reads up to 14 chars
        IF (ACTPAR(1)(1:9) == 'FORCEMULT') THEN
C                              =========
         bKALPHA = .TRUE.
         IF (NPAR > 2) THEN
           DO I=2, NPAR
             IF ((ACTPAR(I) == 'VMOD') .AND. (NPAR >= (I+1))) THEN
               READ (ACTPAR(I+1), '(F20.0)', IOSTAT=IERR) tempREAL
               IF (IERR == 0) THEN
                 VELOMODFAK = tempREAL
               ENDIF               
             ENDIF
           ENDDO
         ENDIF
         GOTO 6
        ENDIF

        IF (ACTPAR(1) == 'HYDRO') THEN
C                         =====
         bHYDROSOLVE = .TRUE.
         IF (NPAR > 2) THEN
           DO I=2, NPAR
             IF ((ACTPAR(I) == 'VMOD') .AND. (NPAR >= (I+1))) THEN
               READ (ACTPAR(I+1), '(F20.0)', IOSTAT=IERR) tempREAL
               IF (IERR == 0) THEN
                 VELOMODFAK = tempREAL
               ENDIF               
             ENDIF
           ENDDO
         ENDIF
         GOTO 6
        ENDIF


C***    Same  block for DECCOLI and DECSTE 
        IF (ACTPAR(1) .EQ. 'XJLAPP' .OR. 
C                              ======
     >         ACTPAR(1)(:8) .EQ. 'ALO-LINE' .OR. 
C                                  ========
     >         ACTPAR(1)(:8) .EQ. 'ALO_LINE') THEN
C                                  ========

           IF (NPAR < 2) GOTO 998
           OPL = ACTPAR(2)
           IF (OPL .EQ. 'NEW' .OR. OPL .EQ. 'CORE') THEN
C             Read optional wavelength range
              IF (NPAR .GT. 2) THEN
C             Plain numbers without keyword
                 READ (ACTPAR(3),'(F10.0)', ERR=20) XLAM_FINE_START
                 READ (ACTPAR(4),'(F10.0)', ERR=20) XLAM_FINE_END
              ENDIF 
C             If failed, try to find keywords
   20         DO IPAR=3, NPAR
                IF (ACTPAR(IPAR) .EQ. 'XLAM_FINE_START') THEN
                  IF (IPAR+1 .GT. NPAR) THEN
                    WRITE (0,*) 'ERROR: VALUE MISSING'
                    GOTO 99
                  ELSE 
                    READ (ACTPAR(IPAR+1),'(F10.0)',ERR=99) XLAM_FINE_START
                  ENDIF
                ELSEIF (ACTPAR(IPAR) .EQ. 'XLAM_FINE_END') THEN
                  IF (IPAR+1 .GT. NPAR) THEN
                    WRITE (0,*) 'ERROR: VALUE MISSING'
                    GOTO 99
                  ELSE
                    READ (ACTPAR(IPAR+1),'(F10.0)', ERR=99) XLAM_FINE_END
                  ENDIF
                ENDIF
              ENDDO
           ENDIF
        ENDIF        

C***    I do not see any usage of the following option! wrh  1-Oct-2026
        IF (ACTPAR(1) .EQ. 'XJCAPP' .AND.
     >         ACTPAR(2) .EQ. 'NEW') THEN
C                              ===========
         IF (NPAR .GT. 2) THEN
           READ (ACTPAR(3),'(F10.0)', ERR=99) XLAM_FINE_START
           READ (ACTPAR(4),'(F10.0)', ERR=99) XLAM_FINE_END
         ENDIF 
        ENDIF

      GOTO 6


C***  END-OF-DATA REACHED: REGULAR EXIT
  100 CONTINUE
      CLOSE (1)

      RETURN

C***  ERROR EXITS:  ************************************************
  998 WRITE (hCPR,*) 'ERROR: MISSING PARAMETER'
      GOTO 99


   99 CONTINUE
      WRITE (hCPR,*) 'ERROR WHEN DECODING THE FOLLOWING LINE:'
      WRITE (hCPR,*) KARTE
      STOP 'ERROR'

      END

