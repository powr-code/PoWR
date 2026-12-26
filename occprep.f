      SUBROUTINE OCCPREP (ANE, TL, BETAPRE, A, X)
C***********************************************************************
C***  DEPTH-DEPENDENT FACTORS FOR OCCPROBP (to be calculated only once
C***  per depth point when many occupation probabilities are needed)
C***  ANE <= 0 is flagged by BETAPRE < 0 (-> w = 1)
C***********************************************************************

      USE COMLEVELDISS
      IMPLICIT NONE
      REAL :: ANE, TL, BETAPRE, A, X

      IF (ANE .LE. .0) THEN
         BETAPRE = -1.
         A = .0
         X = 1.
         RETURN
      ENDIF

C***  factor of the critical field strength, Eq. (A.2)
      BETAPRE = 8.3E14 * ANE**(-2./3.)
C***  correlation parameter, Eq. (A.4)
      A = 0.09 * ANE**(1./6.) / SQRT(TL)
C***  Eq. (A.7)
      X = (1. + A)**3.15

      RETURN
      END SUBROUTINE OCCPREP
