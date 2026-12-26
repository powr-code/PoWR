      SUBROUTINE LDNEUT (L, ND, N, POPNUM, ENTOTCL, NOM, NCHARG, 
     >                   KODAT, MAXATOM, ENEUT)
C***********************************************************************
C***  NUMBER DENSITIES ENEUT(1:2) (CM**-3) OF THE NEUTRAL PERTURBERS 
C***  H I AND He I AT DEPTH POINT L, from the relative population 
C***  numbers POPNUM(L,J) of all levels of H I resp. He I and the total
C***  number density of atoms ENTOTCL (in the clumps).
C***  ENEUT = 0 if neutral perturbers are not switched on (BLDNEUT).
C***  The list of the H I and He I levels is built on first use.
C***********************************************************************

      USE COMLEVELDISS
      IMPLICIT NONE
      INTEGER :: L, ND, N, MAXATOM, J, I, NA
      INTEGER, DIMENSION(N) :: NOM, NCHARG
      INTEGER, DIMENSION(MAXATOM) :: KODAT
      REAL, DIMENSION(ND,N) :: POPNUM
      REAL, DIMENSION(2) :: ENEUT
      REAL :: ENTOTCL

      ENEUT = .0
      IF (.NOT. BLDNEUT) RETURN

      IF (NLDNEUT .LT. 0) THEN
         IF (ALLOCATED(LDNEUTLEV))  DEALLOCATE(LDNEUTLEV)
         IF (ALLOCATED(LDNEUTKIND)) DEALLOCATE(LDNEUTKIND)
         ALLOCATE (LDNEUTLEV(N), LDNEUTKIND(N))
         NLDNEUT = 0
         DO I=1, MIN(2, MAXATOM)
            NA = KODAT(I)
            IF (NA .LE. 0) CYCLE
            DO J=1, N
               IF (NOM(J) .EQ. NA .AND. NCHARG(J) .EQ. 0) THEN
                  NLDNEUT = NLDNEUT + 1
                  LDNEUTLEV(NLDNEUT)  = J
                  LDNEUTKIND(NLDNEUT) = I
               ENDIF
            ENDDO
         ENDDO
      ENDIF

      DO I=1, NLDNEUT
         J = LDNEUTLEV(I)
         IF (J .GT. N) CYCLE
         ENEUT(LDNEUTKIND(I)) = ENEUT(LDNEUTKIND(I)) + POPNUM(L,J)
      ENDDO
      ENEUT = ENEUT * ENTOTCL

      RETURN
      END SUBROUTINE LDNEUT
