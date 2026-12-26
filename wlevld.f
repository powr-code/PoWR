      FUNCTION WLEVLD (EBIND, ZZ, BETAPRE, A, X, ENEUT)
C***********************************************************************
C***  OCCUPATION PROBABILITY OF A LEVEL WITH BINDING ENERGY EBIND 
C***  (CM**-1) TO A CORE OF CHARGE ZZ; BETAPRE, A, X from OCCPREP,
C***  neutral perturber densities ENEUT from LDNEUT.
C***  Levels at or above the ionization limit (EBIND <= 0, e.g. 
C***  auto-ionizing upper levels of DRTRANSITs) are not affected: w = 1
C***********************************************************************

      USE COMLEVELDISS
      IMPLICIT NONE
      REAL, EXTERNAL :: XNEFFLD, OCCPROBP
      REAL :: WLEVLD, EBIND, ZZ, BETAPRE, A, X
      REAL, DIMENSION(2) :: ENEUT

      IF (EBIND .LE. .0) THEN
         WLEVLD = 1.
      ELSE
         WLEVLD = OCCPROBP (XNEFFLD(EBIND, ZZ), ZZ, BETAPRE, A, X, 
     >                      ENEUT)
      ENDIF

      RETURN
      END FUNCTION WLEVLD
