      SUBROUTINE LDCOMA (ENE, TL, N, NCHARG, ELEVEL, EION, 
     >                   NF, XLAMBDA, NFEDGE, SIGMAKI,
     >                   LASTKON, KONTLOW, KONTNUP, NOM, KODAT, MAXATOM,
     >                   EN, ENTOTL)
C***********************************************************************
C***  STEAL - LINPOP - COMA, at the current depth point:
C***  - OCCUPATION PROBABILITIES WLDL(J) OF ALL LEVELS
C***  - EFFECTIVE BOUND-FREE CROSS SECTIONS SIGMAKI(K,KON), overwritten
C***    from the original ones (SIGMAKI0LD) for the current T and n_e:
C***      W >= EDGE:  w_low * sigma
C***      W <  EDGE:  (w_low - w(n*)) * sigma_edge * (EDGE/W)**3 
C***    (NFEDGE must have been extended to the redmost possible point,
C***     see KEDGELD)
C***  ENE = electron density (clumps), TL = temperature
C***  EN = current relative population numbers, ENTOTL = total number 
C***  density of atoms (clumps), for the neutral perturbers
C***  Elements not selected for level dissolution: w = 1, and their 
C***  cross sections are not touched
C***********************************************************************

      USE COMLEVELDISS
      IMPLICIT NONE
      LOGICAL, EXTERNAL :: LDELEM
      REAL, EXTERNAL :: XNEFFLD, OCCPROBP, WLEVLD
      INTEGER :: N, NF, LASTKON, J, K, KON, LOW, NUP, MAXATOM
      INTEGER, DIMENSION(N) :: NCHARG, NOM
      INTEGER, DIMENSION(MAXATOM) :: KODAT
      INTEGER, DIMENSION(LASTKON) :: KONTLOW, KONTNUP, NFEDGE
      REAL, DIMENSION(N) :: ELEVEL, EION
      REAL, DIMENSION(NF) :: XLAMBDA
      REAL, DIMENSION(NF,LASTKON) :: SIGMAKI
      REAL :: ENE, TL, BETAPRE, A, X, ZZ, EDGE, W, WLOW, FDISS, ENTOTL
      REAL, DIMENSION(N) :: EN
      REAL, DIMENSION(2) :: ENEUT

      IF (.NOT. ALLOCATED(SIGMAKI0LD)) THEN
         WRITE (0,*) '*** ERROR: LEVEL DISSOLUTION: SIGMAKI0LD missing'
         STOP '*** FATAL ERROR in Subr. LDCOMA'
      ENDIF

      IF (ALLOCATED(WLDL)) THEN
         IF (SIZE(WLDL) .LT. N) DEALLOCATE(WLDL)
      ENDIF
      IF (.NOT. ALLOCATED(WLDL)) ALLOCATE (WLDL(N))

      CALL OCCPREP (ENE, TL, BETAPRE, A, X)
      CALL LDNEUT (1, 1, N, EN, ENTOTL, NOM, NCHARG, KODAT, MAXATOM,
     >             ENEUT)
      DO J=1, N
         IF (LDELEM(NOM(J), KODAT, MAXATOM)) THEN
            ZZ = FLOAT(NCHARG(J)+1)
            WLDL(J) = WLEVLD (EION(J)-ELEVEL(J), ZZ, BETAPRE, A, X, 
     >                        ENEUT)
         ELSE
            WLDL(J) = 1.
         ENDIF
      ENDDO

      DO KON=1, LASTKON
         LOW = KONTLOW(KON)
         NUP = KONTNUP(KON)
         IF (.NOT. LDELEM(NOM(LOW), KODAT, MAXATOM)) CYCLE
         EDGE = ELEVEL(NUP) + EION(LOW) - ELEVEL(LOW)
         ZZ = FLOAT(NCHARG(LOW)+1)
         WLOW = OCCPROBP (XNEFFLD(EDGE,ZZ), ZZ, BETAPRE, A, X, ENEUT)
         DO K=1, NFEDGE(KON)
            W = 1.E8 / XLAMBDA(K)
            IF (W .GE. EDGE) THEN
               SIGMAKI(K,KON) = SIGMAKI0LD(K,KON) * WLOW
            ELSE
               FDISS = WLOW - OCCPROBP (XNEFFLD(EDGE-W,ZZ), ZZ, 
     >                                  BETAPRE, A, X, ENEUT)
               SIGMAKI(K,KON) = 
     >            SIGEDGELD(KON) * (EDGE/W)**3 * MAX(FDISS, .0)
            ENDIF
         ENDDO
      ENDDO

      RETURN
      END SUBROUTINE LDCOMA
