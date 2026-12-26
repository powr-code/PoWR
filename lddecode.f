      SUBROUTINE LDDECODE (KARTE)
C***********************************************************************
C***  DECODES THE CARD  
C***     DISSOLVED-LEVELS [ELEMENTS = "C He O ..."] [NEUTRAL-PERTURBERS]
C***  Called from the input decoders of all programs.
C***  Without ELEMENTS, level dissolution is applied to H and He only.
C***  With ELEMENTS, exactly the listed elements are included (H and He
C***  must then be listed explicitly). The symbol G (generic ion) is
C***  equivalent to Fe.
C***  NEUTRAL-PERTURBERS (or NEUTRALS): the neutral perturbers H I and
C***  He I are taken into account in addition to the charged ones.
C***********************************************************************

      USE COMLEVELDISS
      IMPLICIT NONE
      CHARACTER*(*) :: KARTE
      CHARACTER(256) :: ACTPAR
      CHARACTER(2) :: SYM
      CHARACTER(80) :: CLIST
      INTEGER :: NPAR, IPAR, IEL, I, I1, NZ, IC, INEUT

      BLEVELDISS = .TRUE.
      BLDZ = .FALSE.
      BLDZ(1) = .TRUE.
      BLDZ(2) = .TRUE.
C***  the selection per element index must be re-evaluated
      IF (ALLOCATED(BLDNA)) DEALLOCATE(BLDNA)
      NLDNEUT = -1

      CALL SARGC (KARTE, NPAR)
      BLDNEUT = .FALSE.
      INEUT = 0
      DO IPAR=2, NPAR
         CALL SARGV (KARTE, IPAR, ACTPAR)
         CALL LDUPPER (ACTPAR)
         IF (ACTPAR .EQ. 'NEUTRAL-PERTURBERS' .OR. 
     >       ACTPAR .EQ. 'NEUTRALS') THEN
            BLDNEUT = .TRUE.
            INEUT = IPAR
         ENDIF
      ENDDO
      IEL = 0
      DO IPAR=2, NPAR
         CALL SARGV (KARTE, IPAR, ACTPAR)
         CALL LDUPPER (ACTPAR)
         IF (ACTPAR .EQ. 'ELEMENTS') THEN
            IEL = IPAR
            EXIT
         ENDIF
      ENDDO

      IF (IEL .GT. 0) THEN
         IF (IEL .EQ. NPAR .OR. 
     >       (IEL+1 .EQ. INEUT .AND. INEUT .EQ. NPAR)) THEN
            WRITE (0,*) '*** ERROR: DISSOLVED-LEVELS ELEMENTS: '
     >                  // 'no element symbols given'
            STOP '*** FATAL ERROR in Subr. LDDECODE'
         ENDIF
         BLDZ = .FALSE.
C***     all following parameters; each may contain several symbols
C***     (e.g. the quoted list "C He O")
         DO IPAR=IEL+1, NPAR
            IF (IPAR .EQ. INEUT) CYCLE
            CALL SARGV (KARTE, IPAR, ACTPAR)
            CALL LDUPPER (ACTPAR)
            DO IC=1, LEN(ACTPAR)
               IF (ACTPAR(IC:IC) .EQ. ',' .OR. ACTPAR(IC:IC) .EQ. '"')
     >            ACTPAR(IC:IC) = ' '
            ENDDO
            I = 1
            DO
               DO WHILE (I .LE. LEN_TRIM(ACTPAR))
                  IF (ACTPAR(I:I) .NE. ' ') EXIT
                  I = I + 1
               ENDDO
               IF (I .GT. LEN_TRIM(ACTPAR)) EXIT
               I1 = I
               DO WHILE (I .LE. LEN_TRIM(ACTPAR))
                  IF (ACTPAR(I:I) .EQ. ' ') EXIT
                  I = I + 1
               ENDDO
               IF (I-I1 .GT. 2) GOTO 90
               SYM = ACTPAR(I1:I-1)
               IF (SYM .EQ. 'G ') SYM = 'FE'
               DO NZ=1, MAXZLD
                  IF (SYM .EQ. SYMBLD(NZ)) EXIT
               ENDDO
               IF (NZ .GT. MAXZLD) GOTO 90
               BLDZ(NZ) = .TRUE.
            ENDDO
         ENDDO
      ENDIF

      CLIST = ' '
      DO NZ=1, MAXZLD
         IF (BLDZ(NZ)) CLIST = CLIST(:LEN_TRIM(CLIST)) // ' ' //
     >                         SYMBLD(NZ)
      ENDDO
      WRITE (0,'(2A)') 'DISSOLVED-LEVELS: level dissolution for',
     >                 CLIST(:LEN_TRIM(CLIST))
      IF (BLDNEUT) WRITE (0,'(A)') 'DISSOLVED-LEVELS: '
     >   // 'including neutral perturbers (H I, He I)'
      RETURN

   90 WRITE (0,*) '*** ERROR: DISSOLVED-LEVELS ELEMENTS: '
     >            // 'unknown element symbol: ', ACTPAR(I1:I-1)
      WRITE (0,*) '*** in the card: ', KARTE(:LEN_TRIM(KARTE))
      STOP '*** FATAL ERROR in Subr. LDDECODE'
      END SUBROUTINE LDDECODE
