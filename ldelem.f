      FUNCTION LDELEM (NA, KODAT, MAXATOM)
C***********************************************************************
C***  .TRUE. if level dissolution is applied to element index NA
C***  (= NOM of a level). KODAT(NZ) is the element index of the element
C***  with atomic number NZ (0 if not included in the model).
C***  The table BLDNA is built at the first call after LDDECODE.
C***********************************************************************

      USE COMLEVELDISS
      IMPLICIT NONE
      LOGICAL :: LDELEM
      INTEGER :: NA, MAXATOM, NZ
      INTEGER, DIMENSION(MAXATOM) :: KODAT

      IF (.NOT. ALLOCATED(BLDNA)) THEN
         ALLOCATE (BLDNA(MAXATOM))
         BLDNA = .FALSE.
         DO NZ=1, MIN(MAXATOM, MAXZLD)
            IF (KODAT(NZ) .GE. 1 .AND. KODAT(NZ) .LE. MAXATOM)
     >         BLDNA(KODAT(NZ)) = BLDZ(NZ)
         ENDDO
      ENDIF

      LDELEM = .FALSE.
      IF (NA .GE. 1 .AND. NA .LE. SIZE(BLDNA)) LDELEM = BLDNA(NA)

      RETURN
      END FUNCTION LDELEM
