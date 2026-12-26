      FUNCTION XNEFFLD (EBIND, ZZ)
C***********************************************************************
C***  EFFECTIVE (HYDROGENIC) PRINCIPAL QUANTUM NUMBER OF A STATE THAT IS
C***  BOUND BY EBIND (CM**-1) TO A CORE OF CHARGE ZZ (=1 FOR H I)
C***********************************************************************

      USE COMLEVELDISS
      IMPLICIT NONE
      REAL :: XNEFFLD, EBIND, ZZ

      IF (EBIND .GT. .0) THEN
         XNEFFLD = ZZ * SQRT(RYDLD / EBIND)
      ELSE
C***     STATE AT (OR ABOVE) THE IONIZATION LIMIT
         XNEFFLD = 1.E10
      ENDIF

      RETURN
      END FUNCTION XNEFFLD
