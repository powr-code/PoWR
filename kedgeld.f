      FUNCTION KEDGELD (EDGE, ZZ, NF, XLAMBDA)
C***********************************************************************
C***  INDEX OF THE LAST FREQUENCY POINT (XLAMBDA ascending) WHERE THE 
C***  BOUND-FREE CROSS SECTION OF AN EDGE (CM**-1) CAN BE NON-ZERO WITH 
C***  LEVEL DISSOLUTION, i.e. beyond the first line of the series:
C***  N*(W) > NLOW + 1   <=>   W > EDGE - RYD*ZZ**2 / (NLOW+1)**2
C***  (This limit is independent of depth.)
C***********************************************************************

      USE COMLEVELDISS
      IMPLICIT NONE
      REAL, EXTERNAL :: XNEFFLD
      INTEGER :: KEDGELD, NF, K
      REAL :: EDGE, ZZ, XNLOW, WCUT
      REAL, DIMENSION(NF) :: XLAMBDA

      XNLOW = XNEFFLD(EDGE, ZZ)
      WCUT = EDGE - RYDLD * ZZ*ZZ / ((XNLOW+1.)*(XNLOW+1.))
      KEDGELD = 0
      DO K=1, NF
         IF (1.E8/XLAMBDA(K) .LE. WCUT) EXIT
         KEDGELD = K
      ENDDO

      RETURN
      END FUNCTION KEDGELD
