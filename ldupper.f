      SUBROUTINE LDUPPER (STR)
C***  converts a string to upper case

      USE COMLEVELDISS
      IMPLICIT NONE
      CHARACTER*(*) :: STR
      INTEGER :: I, IC
      DO I=1, LEN(STR)
         IC = ICHAR(STR(I:I))
         IF (IC .GE. ICHAR('a') .AND. IC .LE. ICHAR('z'))
     >      STR(I:I) = CHAR(IC - ICHAR('a') + ICHAR('A'))
      ENDDO
      RETURN
      END SUBROUTINE LDUPPER
