      SUBROUTINE TABREAD (NTABLE, MAXTABLE, RTABLE, VTABLE, RMAX, VFINAL,
     >                    FSONICTA_CARDS, bOLDVELOTABLE, bNEWSONIC )
C***********************************************************************
C***  READS VELOCITY STRUCTURE FROM FILE TAPE8=TABLE ********
C***  Called from: WRSTART if bVELOTABLE = .true.
C***********************************************************************
 
      REAL, DIMENSION(MAXTABLE) :: RTABLE, VTABLE
      CHARACTER KARTE*80, ACTPAR*20 
      LOGICAL bOLDVELOTABLE, bNEWSONIC
      INTEGER, PARAMETER :: hOldMODEL = 9   
      REAL FSONICTA_CARDS

C***  There are two branches: 
C***       (a) input from file TABLE
C***       (b) input from old MODEL file

      IF (bOLDVELOTABLE) GOTO 20

C*****************************************
C***  Branch (a): input from file TABLE
C*****************************************

      OPEN (8,FILE='TABLE', STATUS='OLD', ERR=90)
      I=0
    1 READ(8,'(A)', END=10) KARTE
      IF (KARTE(1:1) .EQ. '*' .OR. KARTE .EQ. '') GOTO 1
      CALL SARGC (KARTE, NPAR)
      IF (NPAR .LT. 2) GOTO 92 

      I = I + 1
      IF (I .GT. MAXTABLE) GOTO 93

      CALL SARGV (KARTE, 1, ACTPAR)
      READ (ACTPAR, '(F20.0)', ERR=91) RTABLE(I)
      CALL SARGV (KARTE, 2, ACTPAR)
      READ (ACTPAR, '(F20.0)', ERR=91) VTABLE(I)

      GOTO 1

C***  end of TABLE reached
   10 CONTINUE
      NTABLE = I
      IF (NTABLE .LT. 20) GOTO 94

C***  Re-arrange table in sequence of decreasing radial points
      IF (RTABLE(NTABLE)-RTABLE(1) .GT. .0) THEN
         DO I=1, NTABLE/2
            RSCRATCH = RTABLE(I)
            VSCRATCH = VTABLE(I)
            RTABLE(I) = RTABLE(NTABLE+1-I)            
            VTABLE(I) = VTABLE(NTABLE+1-I)            
            RTABLE(NTABLE+1-I) = RSCRATCH
            VTABLE(NTABLE+1-I) = VSCRATCH
         ENDDO
      ENDIF

C***  Check radial points for monotonic order 
      DO I=1, NTABLE-1
         ITEST=I
         IF ((RTABLE(I+1)-RTABLE(I))*(RTABLE(NTABLE)-RTABLE(1)) 
     >       .LE. .0) GOTO 95
      ENDDO

C***  Check velocity points for monotonic order 
      DO I=1, NTABLE-1
         ITEST=I
         IF ((VTABLE(I+1)-VTABLE(I))*(VTABLE(NTABLE)-VTABLE(1)) 
     >       .LE. .0) GOTO 96 
      ENDDO

C***  Shift the radial points such that the last (innermost) point is 1.0
      DO I=1, NTABLE
         RTABLE(I) = RTABLE(I) - RTABLE(NTABLE) + 1.0
      ENDDO

C***  if radial points do not cover RMAX --> fatal error
      IF (RTABLE(1) .LT. RMAX) THEN
         GOTO 98
      ELSE
C***  Table extends further than RMAX --> truncate table
C***     find table value at RMAX
         CALL SPLINPO (VTABLE_RMAX, RMAX, VTABLE, RTABLE, NTABLE)
C***     Special feature requested by Andreas: no V scaling if VFINAL<=0
         IF (VFINAL .LE. .0) VFINAL = VTABLE_RMAX
         VSCALE = VFINAL / VTABLE_RMAX
C***  cut from the table all radial points that are smaller than RMAX
C***     find index of first element that is smaller than RMAX
         L2 = ISRCHFLT(NTABLE, RTABLE, 1, RMAX)
         RTABLE(1) = RMAX
         VTABLE(1) = VFINAL
C***     shift the remaining vectorelements up 
         DO L=L2, NTABLE
            RTABLE(L+2-L2) = RTABLE(L)
            VTABLE(L+2-L2) = VTABLE(L) * VSCALE
         ENDDO      
           NTABLE = NTABLE + 1 - L2
      ENDIF 

      GOTO 30
C************************************************

   20 CONTINUE
C******************************************
C***  Branch (b): input from old MODEL file
C******************************************

      CALL OPENMS (hOldMODEL, IDUMMY, IDUMMY, 1, IERR)
      CALL READMS (hOldMODEL, NTABLE,      1, 'NTABLE', IERR)
      IF (IERR == -10) GOTO 97 
      CALL READMS (hOldMODEL, RTABLE, NTABLE, 'RTABLE', IERR)
      CALL READMS (hOldMODEL, VTABLE, NTABLE, 'VTABLE', IERR)
      IF (.NOT. bNEWSONIC) CALL READMS 
     >   (hOldMODEL, FSONICTA_CARDS, 1, 'FSON_CAR', IERR)
      CALL CLOSMS (hOldMODEL, IERR)

   30 CONTINUE
C*******************************************
C***  Write the velotable to the MODEL file
C*******************************************
      CALL OPENMS (3,IDUMMY,IDUMMY,1, IERR)
      IFLAG = -1  !'default' flagging by default ;)
      CALL WRITMS (3, NTABLE,      1, 'NTABLE', IFLAG, IDUMMY, IERR)
      CALL WRITMS (3, RTABLE, NTABLE, 'RTABLE', IFLAG, IDUMMY, IERR)
      CALL WRITMS (3, VTABLE, NTABLE, 'VTABLE', IFLAG, IDUMMY, IERR)
      CALL WRITMS (3, FSONICTA_CARDS, 1, 'FSON_CAR', IFLAG, 
     >             IDUMMY, IERR)
      CALL CLOSMS (3, IERR)

C***  regular exit:
      RETURN

C***  ERROR EXITS: ***************************************************
   90 WRITE (0,*) '*** File TABLE not found'
      GOTO 99

   91 WRITE (0,*) '*** ' // ACTPAR(:IDX(ACTPAR)) //
     >      ' cannot be decoded as floating-point number'
      GOTO 99

   92 WRITE (0,*) '*** File TABLE: line ' // KARTE(:IDX(KARTE)) //
     >            ' has not enough (two) parameters' 
      GOTO 99

   93 WRITE (0,*) '*** File TABLE has more entries than allowed:'
      WRITE (0,'(A, I6)') '*** MAXTABLE = ', MAXTABLE
      GOTO 99

   94 WRITE (0,*) '*** File TABLE has too few entries:'
      WRITE (0,'(A, I6)') '*** NTABLE = ', NTABLE
      GOTO 99

   95 WRITE (0,*) '*** Radial points are not in monotonic order:'
      WRITE (0,'(A, G20.5)') '*** RTABLE(1) = ', RTABLE(1)
      WRITE (0,'(A, G20.5, A, I6)') 
     >           '*** RTABLE(I) = ', RTABLE(ITEST), ' at I=', ITEST
      WRITE (0,'(A, G20.5, A, I6)') 
     >           '*** RTABLE(I) = ', RTABLE(ITEST+1), ' at I=', ITEST+1
      WRITE (0,'(A, G20.5)') '*** RTABLE(NTABLE) = ', RTABLE(NTABLE)
      GOTO 99

   96 WRITE (0,*) '*** velocity points are not in monotonic order:'
      WRITE (0,'(A, G20.5)') '*** VTABLE(1) = ', VTABLE(1)
      WRITE (0,'(A, G20.5, A, I6)') 
     >           '*** VTABLE(I) = ', VTABLE(ITEST), ' at I=', ITEST
      WRITE (0,'(A, G20.5, A, I6)') 
     >           '*** VTABLE(I) = ', VTABLE(ITEST+1), ' at I=', ITEST+1
      WRITE (0,'(A, G20.5)') '*** VTABLE(NTABLE) = ', VTABLE(NTABLE)
      GOTO 99

   97 WRITE (0,*) '*** OLD VELOTABLE requested, but no such data exist' 
     >            // ' on old MODEL file'
      GOTO 99

   98 WRITE (0, '(A)') '*** ERROR: TABLE does not reach till RMAX'
      WRITE (0, '(A,F10.2)') '*** largest R in table: ', RTABLE(1)
      WRITE (0, '(A,F10.2)') '*** RMAX from CARDS   : ', RMAX
      WRITE (0, '(A)') '*** --> either reduce RMAX accordingly'
      WRITE (0, '(A)') '***     or provide a TABLE thet extends further'
      GOTO 99

   99 STOP '*** FATAL ERROR detected by subroutine TABREAD'

      END
