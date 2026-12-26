      FUNCTION WLINELD (L, LOW, NUP)
C***********************************************************************
C***  WEIGHT w(LOW)*w(NUP) OF THE LINE LOW-NUP AT DEPTH POINT L,
C***  from the array WOCCLD prepared by LDPREPW (1 if not available)
C***********************************************************************

      USE COMLEVELDISS
      IMPLICIT NONE
      REAL :: WLINELD
      INTEGER :: L, LOW, NUP

      WLINELD = 1.
      IF (.NOT. ALLOCATED(WOCCLD)) RETURN
      IF (L .GT. SIZE(WOCCLD,1)) RETURN
      IF (LOW .LE. SIZE(WOCCLD,2)) WLINELD = WLINELD * WOCCLD(L,LOW)
      IF (NUP .LE. SIZE(WOCCLD,2)) WLINELD = WLINELD * WOCCLD(L,NUP)

      RETURN
      END FUNCTION WLINELD
