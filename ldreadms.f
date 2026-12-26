      SUBROUTINE LDREADMS (hMODEL)
C***********************************************************************
C***  READS THE SELECTION OF ELEMENTS FOR LEVEL DISSOLUTION FROM THE
C***  MODEL FILE (channel hMODEL, record LEVDISS written by WRSTART) and 
C***  sets BLEVELDISS and BLDZ accordingly. 
C***  Without this record (older models): no level dissolution.
C***********************************************************************

      USE COMLEVELDISS
      IMPLICIT NONE
      INTEGER :: hMODEL, NZ, IERR
      INTEGER, DIMENSION(MAXZLD) :: IBLD
      CHARACTER(80) :: CLIST

      IBLD = 0
      CALL READMS (hMODEL, IBLD, MAXZLD, 'LEVDISS ', IERR)
      IF (ALLOCATED(BLDNA)) DEALLOCATE(BLDNA)
      NLDNEUT = -1
      BLDZ = .FALSE.
      BLDNEUT = .FALSE.
      IF (IERR .LT. 0) THEN
         BLEVELDISS = .FALSE.
         RETURN
      ENDIF
      DO NZ=1, MAXZLD
         BLDZ(NZ) = IBLD(NZ) .EQ. 1 .OR. IBLD(NZ) .EQ. 2
      ENDDO
      BLEVELDISS = ANY(BLDZ)
      BLDNEUT = ANY(IBLD .EQ. 2)

      IF (BLEVELDISS) THEN
         CLIST = ' '
         DO NZ=1, MAXZLD
            IF (BLDZ(NZ)) CLIST = CLIST(:LEN_TRIM(CLIST)) // ' ' //
     >                            SYMBLD(NZ)
         ENDDO
         WRITE (0,'(2A)') 'DISSOLVED-LEVELS (from MODEL, set by '
     >        // 'WRSTART): level dissolution for', CLIST(:LEN_TRIM(CLIST))
         IF (BLDNEUT) WRITE (0,'(A)') 'DISSOLVED-LEVELS (from MODEL): '
     >        // 'including neutral perturbers (H I, He I)'
      ENDIF

      RETURN
      END SUBROUTINE LDREADMS
