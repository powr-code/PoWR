      SUBROUTINE LDPREPW (ND, N, T, RNE, ENTOT, DENSCON, 
     >                    NCHARG, ELEVEL, EION, NOM, KODAT, MAXATOM,
     >                    POPNUM, NPOP)
C***********************************************************************
C***  PREPARES THE ARRAY WOCCLD(L,J) OF OCCUPATION PROBABILITIES 
C***  FOR ALL LEVELS J=1..N AT ALL DEPTH POINTS L=1..ND
C***  The electron density refers to the clumps (ENTOT * DENSCON)
C***  Levels of elements not selected for level dissolution: w = 1
C***  POPNUM(ND,NPOP): population numbers (NPOP <= N levels), for the 
C***  densities of the neutral perturbers
C***********************************************************************

      USE COMLEVELDISS
      IMPLICIT NONE
      LOGICAL, EXTERNAL :: LDELEM
      REAL, EXTERNAL :: WLEVLD
      INTEGER :: ND, N, L, J, MAXATOM, NPOP
      INTEGER, DIMENSION(N) :: NCHARG, NOM
      INTEGER, DIMENSION(MAXATOM) :: KODAT
      REAL, DIMENSION(ND) :: T, RNE, ENTOT, DENSCON
      REAL, DIMENSION(N) :: ELEVEL, EION
      REAL, DIMENSION(ND,NPOP) :: POPNUM
      REAL, DIMENSION(2) :: ENEUT
      REAL :: BETAPRE, A, X, ZZ

      IF (ALLOCATED(WOCCLD)) DEALLOCATE(WOCCLD)
      ALLOCATE (WOCCLD(ND,N))

      DO L=1, ND
         CALL OCCPREP (RNE(L)*ENTOT(L)*DENSCON(L), T(L), BETAPRE, A, X)
         CALL LDNEUT (L, ND, NPOP, POPNUM, ENTOT(L)*DENSCON(L), 
     >                NOM, NCHARG, KODAT, MAXATOM, ENEUT)
         DO J=1, N
            IF (LDELEM(NOM(J), KODAT, MAXATOM)) THEN
               ZZ = FLOAT(NCHARG(J)+1)
               WOCCLD(L,J) = WLEVLD (EION(J)-ELEVEL(J), ZZ,BETAPRE,A,X,
     >                               ENEUT)
            ELSE
               WOCCLD(L,J) = 1.
            ENDIF
         ENDDO
      ENDDO

      RETURN
      END SUBROUTINE LDPREPW
