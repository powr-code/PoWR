      SUBROUTINE LDWRITEMS (ICH)
C***********************************************************************
C***  WRITES THE SELECTION OF ELEMENTS FOR LEVEL DISSOLUTION INTO THE 
C***  MODEL FILE (channel ICH): record LEVDISS, one integer per atomic
C***  number Z=1...MAXZLD (1 = level dissolution, 2 = level dissolution 
C***  including neutral perturbers, 0 = not). 
C***  Called from WRSTART after decoding the CARDS option.
C***********************************************************************

      USE COMLEVELDISS
      IMPLICIT NONE
      INTEGER :: ICH, NZ, IERR, IDUMMY
      INTEGER, DIMENSION(MAXZLD) :: IBLD

      IBLD = 0
      IF (BLEVELDISS) THEN
         DO NZ=1, MAXZLD
            IF (BLDZ(NZ)) IBLD(NZ) = 1
            IF (BLDZ(NZ) .AND. BLDNEUT) IBLD(NZ) = 2
         ENDDO
      ENDIF
      CALL WRITMS (ICH, IBLD, MAXZLD, 'LEVDISS ', -1, IDUMMY, IERR)

      RETURN
      END SUBROUTINE LDWRITEMS
