      FUNCTION OCCPROBP (XN, ZZ, BETAPRE, A, X, ENEUT)
C***********************************************************************
C***  OCCUPATION PROBABILITY, HHL94 Eqs. (A.2) - (A.6), 
C***  with BETAPRE, A, X from Subr. OCCPREP;
C***  multiplied by the contribution of the neutral perturbers H I and 
C***  He I with number densities ENEUT(1:2) (CM**-3; from Subr. LDNEUT,
C***  zero if not switched on): hard-sphere model of HM88 (Eq. 4.26)
C***     w_neutral = exp[ -4pi/3 * sum_k N_k (r_n + r_k)**3 ]
C***  with the mean radius of the radiator state, averaged over l
C***  (statistical weights 2l+1) and expressed by the effective
C***  quantum number:  r_n = a0 (5 n**2 + 1) / (4 ZZ)
C***********************************************************************

      USE COMLEVELDISS
      IMPLICIT NONE
      REAL :: OCCPROBP, XN, ZZ, BETAPRE, A, X
      REAL, DIMENSION(2) :: ENEUT
      REAL :: XKN, BETAC, F, RN, EXPO
      INTEGER :: K

      IF (XN .LE. .0) THEN
         OCCPROBP = 1.
         RETURN
      ENDIF

C***  NEUTRAL PERTURBERS
      EXPO = .0
      IF (ENEUT(1) .GT. .0 .OR. ENEUT(2) .GT. .0) THEN
         RN = A0LD * (5. * XN*XN + 1.) / (4. * ZZ)
         DO K=1, 2
            IF (ENEUT(K) .GT. .0) EXPO = EXPO + 
     >         ENEUT(K) * (RN + RPERTLD(K)*A0LD)**3
         ENDDO
         EXPO = 4.18879 * EXPO
      ENDIF

      IF (BETAPRE .LT. .0) THEN
         OCCPROBP = EXP(-MIN(EXPO, 700.))
         RETURN
      ENDIF

C***  Eq. (A.3)
      IF (XN .LE. 3.) THEN
         XKN = 1.
      ELSE
         XKN = 16./3. * XN / ((XN+1.)*(XN+1.))
      ENDIF

C***  critical field strength, Eq. (A.2)
      BETAC = BETAPRE * ZZ*ZZ*ZZ * XKN / (XN*XN*XN*XN)

C***  Eqs. (A.5), (A.6)
      F = 0.1402 * (X + 4. * (ZZ-1.) * A*A*A) * BETAC*BETAC*BETAC
     >    / (1. + 0.1285 * X * BETAC * SQRT(BETAC))
      OCCPROBP = F / (1. + F)
      IF (EXPO .GT. .0) OCCPROBP = OCCPROBP * EXP(-MIN(EXPO, 700.))

      RETURN
      END FUNCTION OCCPROBP
