      SUBROUTINE CHECK_LINES(XK, XKMIN, XKMID, XKMAX, 
     >             LINECHECK, ILINECHECK, NLINE, MAXLIN, LEVEL,
     >             LIND, LINDS, WS, BPLOT, RADIUS, NLACT, LINE, 
C***  for PRELINECL
     >             NUP, LOW, N, XLAM, NDIM, ND, XJLMEAN, ELEVEL, 
     >             XLAMAPPMEAN, bALOTri, XLAMAPPUMEAN, XLAMAPPLMEAN,
     >             INDNUP, INDLOW, NDDIM, 
C***  and also for LIOP
     >             EINST, WEIGHT, XLAMSOR, ENTOT, POPNUM, RSTAR, 
     >             OPAL, ETAL, VDOPUNIT, hMODEL, hALO, OPL,
     >             XJLRAYM, BJWRAY, JWLIMIT, NJWARN, NJWLINE,
     >             MAXJW, JWI, JWR)
C****************************************************************
C***  Adds new Lines to the List of Active Lines
C***    The Line Opacities are prepared
C***  Deletes Lines which are finished from the List
C***    The J-bars are writted to the Model File
C***
C***  Active lines are 1 ... NLACT and identified via the 
C***  LIND array. LIND returns the IND (line index) for an 
C***  active transition. LIND == 0 means that this entry is
C***  unused. Note that due to additions and removals LIND is
C***  not necessarily filled as a block, but instead might have
C***  a mix or zero and non-zero entries between 1 and MAXLIN.
C***
C***    Called by COLI
C****************************************************************

C***  LEVEL DISSOLUTION: BLEVELDISS, WLINELD
      USE COMLEVELDISS
C***  Functions of the level dissolution (see module COMLEVELDISS)
      REAL, EXTERNAL :: WLINELD

      INTEGER, INTENT(IN) :: hMODEL, hALO
      LOGICAL, INTENT(IN) :: bALOTri

      DIMENSION XKMIN(NLINE), XKMID(NLINE), XKMAX(NLINE), LINE(NLINE)
      DIMENSION LIND(MAXLIN), LINDS(MAXLIN), WS(MAXLIN)
      DIMENSION NUP(MAXLIN), LOW(MAXLIN), XLAM(MAXLIN)
      DIMENSION XLAMSOR(NLINE)
      DIMENSION RADIUS(ND)
      DIMENSION EINST(NDIM,NDIM), WEIGHT(NDIM)
      DIMENSION XJLMEAN(NDDIM,MAXLIN), XLAMAPPMEAN(NDDIM, MAXLIN)
      DIMENSION XLAMAPPUMEAN(NDDIM,MAXLIN), XLAMAPPLMEAN(NDDIM, MAXLIN)
      DIMENSION OPAL(NDDIM,MAXLIN), ETAL(NDDIM,MAXLIN)

      LOGICAL BPLOT
      REAL :: POPMIN

      CHARACTER(8) :: NAME, OPL
      CHARACTER(10), DIMENSION(NDIM) :: LEVEL
      
      REAL, PARAMETER :: ALOMAX = 0.9999999999
C***  JWARN (A. Mang, 2026-10): warning when moment and ray-by-ray J-bar of a line differ
C***    compares the ray-by-ray J-bar (XJLRAYM) with the moment J-bar of
C***    each finished line; flagged lines are stored in JWI / JWR and
C***    listed, worst first, at the end of the job (PRI_JWARN). Report only.
C***    JWI(1..8,i): IND, upper level, lower level, depth of the largest
C***      |log10(mom/ray)|, number of depths above the limit, first and
C***      last of them, number of depths with moment J-bar <= 0 < ray J-bar
C***    JWR(1..2,i): wavelength [A], largest log10(mom/ray) (signed;
C***      > 0: the moment J-bar is too high; convention of W.-R. Hamann)
      REAL, DIMENSION(NDDIM,MAXLIN) :: XJLRAYM
      LOGICAL :: BJWRAY
      REAL :: JWLIMIT, DJW, DJWMAX
      INTEGER :: NJWARN, NJWLINE, LJWMAX, NJWDEP, LJW1, LJW2, NJWNEG
      INTEGER :: MAXJW
      INTEGER, DIMENSION(8,MAXJW) :: JWI
      REAL, DIMENSION(2,MAXJW) :: JWR
C***  JWARN (wrh + Claude, 2026-12): depths where one of the two levels
C***    is at POPMIN are not checked (numerical noise only); COLI has
C***    set these POPNUMs to zero (POPMIN_NULLING).
C***    POPNUM is stored with leading dimension ND (as read by READMS)
      DIMENSION POPNUM(ND,N)

C***  At the first call of this routine we have
C***  LINECHECK = 1  and  ILINECHECK = LINE(LINECHECK)
C***  This has been prepared in the subroutine PREPK, 
C***  together with the XKMIN and XKMAX arrays.

C***  In subsequent call, LINECHECK always keeps its current
C***  value. This is possible since the lines are ordered by
C***  wavelengths and thus each line has only one wavelength
C***  regime where it is active. (I.e., once its active region
C***  has passed, it will never be active again!)
      

C****************************************************************
C***  Check the currently active lines if they can be checked out
C****************************************************************
      DO NL=1, MAXLIN
         LACT = LIND(NL)
         LACTS = LINDS(NL)
         IF (LACT .EQ. 0) CYCLE
C***     Line has been finished? -> Store XJL and check-out
C***      (for iron lines, storing is done in WMODCOLI)
         IF (XKMAX(LACTS) .LT. XK) THEN
C***        JWARN: compare ray-by-ray and moment J-bar of this line
            IF (BJWRAY) THEN
              NJWLINE = NJWLINE + 1
              DJWMAX = 0.
              LJWMAX = 0
              NJWDEP = 0
              NJWNEG = 0
              LJW1 = 0
              LJW2 = 0
              DO L=1, ND
                IF (XJLRAYM(L,NL) .LE. 0.) CYCLE
                IF (POPNUM(L,NUP(NL)) .LE. 0. .OR.
     >              POPNUM(L,LOW(NL)) .LE. 0.) CYCLE
                IF (XJLMEAN(L,NL) .LE. 0.) THEN
C***              moment J-bar <= 0 where the ray J-bar is positive
                  NJWNEG = NJWNEG + 1
                  IF (LJW1 .EQ. 0) LJW1 = L
                  LJW2 = L
                  CYCLE
                ENDIF
                DJW = LOG10(XJLMEAN(L,NL) / XJLRAYM(L,NL))
                IF (ABS(DJW) .GT. ABS(DJWMAX)) THEN
                  DJWMAX = DJW
                  LJWMAX = L
                ENDIF
                IF (ABS(DJW) .GT. JWLIMIT) THEN
                  NJWDEP = NJWDEP + 1
                  IF (LJW1 .EQ. 0) LJW1 = L
                  LJW2 = L
                ENDIF
              ENDDO
              IF ((NJWDEP .GT. 0 .OR. NJWNEG .GT. 0) .AND.
     >            NJWARN .LT. MAXJW) THEN
                NJWARN = NJWARN + 1
                JWI(1,NJWARN) = LACT
                JWI(2,NJWARN) = NUP(NL)
                JWI(3,NJWARN) = LOW(NL)
                JWI(4,NJWARN) = LJWMAX
                JWI(5,NJWARN) = NJWDEP
                JWI(6,NJWARN) = LJW1
                JWI(7,NJWARN) = LJW2
                JWI(8,NJWARN) = NJWNEG
                JWR(1,NJWARN) = XLAM(NL)
                JWR(2,NJWARN) = DJWMAX
              ENDIF
            ENDIF
            DO L=1, ND
              XJLMEAN(L,NL) = XJLMEAN(L,NL) / WS(NL)
     >                         /RADIUS(L)/RADIUS(L)
              XLAMAPPMEAN(L,NL) = XLAMAPPMEAN(L,NL) / WS(NL)
     >                         /RADIUS(L)/RADIUS(L)
C***          Limit to values between 0 and ALOMAX:
              XLAMAPPMEAN(L,NL) = MAX(0., XLAMAPPMEAN(L,NL))
              XLAMAPPMEAN(L,NL) = MIN(XLAMAPPMEAN(L,NL), ALOMAX)
              IF (bALOTri) THEN
                XLAMAPPUMEAN(L,NL) = XLAMAPPUMEAN(L,NL) / WS(NL)
     >                         /RADIUS(L)/RADIUS(L)
                XLAMAPPLMEAN(L,NL) = XLAMAPPLMEAN(L,NL) / WS(NL)
     >                         /RADIUS(L)/RADIUS(L)
              ENDIF
            ENDDO
            IF (LACT <= 9999) THEN
              WRITE (NAME,'(A3,I4,A1)') 'XJL',LACT,' '
            ELSE
              WRITE (NAME,'(A3,I5)') 'XJL',LACT
            ENDIF
C***        Write J_L_bar into MODEL file
            CALL WRITMS(hMODEL, 
     >        XJLMEAN(1,NL), ND, NAME, -1, IDUMMY, IERR)

C***        Write freq.-integrated ALO into ALO file
            IF (OPL == 'COLI') THEN
              WRITE (NAME,'(A3,I5)') 'ALO', LACT
              CALL WRITMS(hALO, 
     >          XLAMAPPMEAN(1,NL), ND, NAME, -1, IDUMMY, IERR)
C***          Tri-diagonal ALO is only calculated and stored
C***          if requested via CARDS line (XJLAPP COLI TRI)
              IF (bALOTri) THEN
                WRITE (NAME,'(A3,I5)') 'ALU', LACT
                CALL WRITMS(hALO, 
     >            XLAMAPPUMEAN(1,NL), ND, NAME, -1, IDUMMY, IERR)
                WRITE (NAME,'(A3,I5)') 'ALL', LACT
                CALL WRITMS(hALO, 
     >            XLAMAPPLMEAN(1,NL), ND, NAME, -1, IDUMMY, IERR)
              ENDIF
            ENDIF

C***        empty entries are marked by LIND=0
            LIND(NL) = 0

            NLACT = NLACT - 1
cc         Plotting facility not documented
cc         ELSE
cc            IF (BPLOT) THEN
cc              WRITE (40+NL,'(I8,1X,F3.0)') NINT(XK), FLOAT(NL)
cc            ENDIF
         ENDIF
      ENDDO

C***  **************************************
C***  Which lines are newly becoming active?
C***  **************************************
      DO
         IF (XK .LT. XKMIN(LINECHECK) .OR. LINECHECK .GT. NLINE) EXIT

         IF (XK .LE. XKMAX(LINECHECK)) THEN
C***     Search first free index
            DO NLNEW=1, MAXLIN
              IF (LIND(NLNEW) .EQ. 0) THEN
C***          Free table entry found at NLNEW
                LIND(NLNEW) = ILINECHECK
                LINDS(NLNEW) = LINECHECK
                WS(NLNEW) = 0.
C***            JWARN: reset the ray-by-ray accumulator of the new slot
                XJLRAYM(1:ND, NLNEW) = 0.
                DO L=1, ND
                  XLAMAPPMEAN(L, NLNEW) = 0.
                  IF (bALOTri) THEN
                    XLAMAPPUMEAN(L, NLNEW) = 0.
                    XLAMAPPLMEAN(L, NLNEW) = 0.
                  ENDIF
                ENDDO
C***            Prepare line quantities
                CALL PRELINE (NUP(NLNEW), LOW(NLNEW), ILINECHECK, N, 
     >                 XLAM(NLNEW), ND, XJLMEAN(1,NLNEW), 
     >                 ELEVEL, NDIM, INDNUP, INDLOW)
                CALL LIOP (EINST(NUP(NLNEW),LOW(NLNEW)), 
     >                 WEIGHT(LOW(NLNEW)), 
     >                 WEIGHT(NUP(NLNEW)), LOW(NLNEW), NUP(NLNEW), ND, 
     >                 XLAMSOR(LINECHECK), ENTOT, POPNUM, RSTAR, 
     >                 OPAL(1,NLNEW), ETAL(1,NLNEW), VDOPUNIT)
C***            LEVEL DISSOLUTION: ONLY THE UNDISSOLVED FRACTIONS OF 
C***            BOTH LEVELS CONTRIBUTE TO THE LINE (HHL94)
                IF (BLEVELDISS) THEN
                  DO L=1, ND
                    WLD = WLINELD (L, LOW(NLNEW), NUP(NLNEW))
                    OPAL(L,NLNEW) = OPAL(L,NLNEW) * WLD
                    ETAL(L,NLNEW) = ETAL(L,NLNEW) * WLD
                  ENDDO
                ENDIF
c                IF (BPLOT) THEN
c                  WRITE (38,'(A,F9.2,1X,F3.0,1X,A,I4,1X,I4,F11.3)') 
c     >              'KASDEF LUN ', XK, FLOAT(NLNEW), '0. 0.1 0.2 &E', 
c     >              LINECHECK, LINE(LINECHECK), 
c     >              XLAMSOR(LINECHECK)
c                  WRITE (38,'(A,F9.2,A)')
c     >              'KASDEF SYM ', XKMID(LINECHECK), 
c     >              ' 0.0 0. 0.2 -0.2 8'
c                  WRITE (38,'(A,F9.2,1X,F5.1,A)')
c     >              'KASDEF SYM ', XKMID(LINECHECK), 
c     >              FLOAT(NLNEW), ' 0. -0.2 -0.2 8'
c                ENDIF
                NLACT = NLACT + 1
                GOTO 10
              ENDIF
            ENDDO

C***        If no free entry was found: ERROR STOP:
            WRITE (0,*) '*** ERROR: Capacity of MAXLIN exceeded'
            STOP '*** FATAL ERROR in Subr. COLI -> CHECK_LINES'

   10       CONTINUE

            LINECHECK = LINECHECK + 1
            ILINECHECK = LINE(LINECHECK)
         ENDIF
      ENDDO

      RETURN
      END
