      SUBROUTINE READMS(ICHANNEL, X, NDIM, NAMEARG, IERR)
C************************************************************
C***  ROUTINE VON LASR KOESTERKE           8-Sep-1995 15:51:52
C************************************************************

      CHARACTER(8) :: NAME, CDUMMY
      CHARACTER(*) :: NAMEARG

      INTEGER :: IKINDSTR, ICHANNEL, IDUMMY, IERR, NDIM
      REAL :: X

C***  the input string-variable, which might have any length, is
C***  augmented by blanks or truncated to 8 characters
      NAME = NAMEARG

      CALL CMSSTORE (ICHANNEL, IDUMMY, IDUMMY, NAME, CDUMMY, X, NDIM, 
     >              'READ', IERR)

      RETURN
      END
