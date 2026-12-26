      SUBROUTINE LDCRATE (CRATE, NDIM, N, NOM, NCHARG, ELEVEL, ENLTE,
     >                    IONGRND, LASTKON, KONTLOW, KONTNUP)
C***********************************************************************
C***  COLLISIONAL RATE COEFFICIENTS (from COLLI) WITH LEVEL DISSOLUTION,
C***  using WLDL (current depth point, see LDCOMA):
C***  - bound-bound i <-> j (same ion): weighted with w_i * w_j
C***  - bound-free i <-> continuum:     weighted with w_i
C***  - additional collisional ionization (HHL94, Eq. 2.14) by
C***    excitation into the dissolved parts of the upper levels j:
C***       w_i * sum_j (1-w_j) C_ij   (into the parent ground state),
C***    with recombination from detailed balance (LTE pop. ratio)
C***********************************************************************

      USE COMLEVELDISS
      IMPLICIT NONE
      INTEGER :: NDIM, N, LASTKON, I, J, KON, LOW, NUP, IGR
      REAL, DIMENSION(NDIM,NDIM) :: CRATE
      INTEGER, DIMENSION(N) :: NOM, NCHARG, IONGRND
      REAL, DIMENSION(N) :: ELEVEL, ENLTE
      INTEGER, DIMENSION(LASTKON) :: KONTLOW, KONTNUP
      REAL, DIMENSION(N) :: DCION

C***  DISSOLVED-UPPER-LEVEL CONTRIBUTIONS (FROM THE ORIGINAL RATES)
      DO I=1, N
         DCION(I) = .0
         DO J=1, N
            IF (J .EQ. I) CYCLE
            IF (NOM(J) .NE. NOM(I) .OR. NCHARG(J) .NE. NCHARG(I)) CYCLE
            IF (ELEVEL(J) .GT. ELEVEL(I)) 
     >         DCION(I) = DCION(I) + (1. - WLDL(J)) * CRATE(I,J)
         ENDDO
         DCION(I) = WLDL(I) * DCION(I)
      ENDDO

C***  BOUND-BOUND (SAME ION)
      DO I=1, N
         DO J=1, N
            IF (J .EQ. I) CYCLE
            IF (NOM(J) .NE. NOM(I) .OR. NCHARG(J) .NE. NCHARG(I)) CYCLE
            CRATE(I,J) = CRATE(I,J) * WLDL(I) * WLDL(J)
         ENDDO
      ENDDO

C***  BOUND-FREE: only the undissolved fraction of the lower level
      DO KON=1, LASTKON
         LOW = KONTLOW(KON)
         NUP = KONTNUP(KON)
         CRATE(LOW,NUP) = CRATE(LOW,NUP) * WLDL(LOW)
         CRATE(NUP,LOW) = CRATE(NUP,LOW) * WLDL(LOW)
      ENDDO

C***  ADD THE DISSOLVED PART TO THE IONIZATION INTO THE PARENT 
C***  GROUND STATE (and recombination by detailed balance)
      DO I=1, N
         IGR = IONGRND(I)
         IF (IGR .LE. 0 .OR. IGR .GT. N .OR. DCION(I) .LE. .0) CYCLE
         IF (ENLTE(IGR) .LE. .0) CYCLE
         CRATE(I,IGR) = CRATE(I,IGR) + DCION(I)
         CRATE(IGR,I) = CRATE(IGR,I) + DCION(I) * ENLTE(I) / ENLTE(IGR)
      ENDDO

      RETURN
      END SUBROUTINE LDCRATE
