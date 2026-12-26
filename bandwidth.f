      SUBROUTINE BANDWIDTH (ND, RADIUS, OPAC, OPAL, LINPRO, AVOIGT, 
     >                      NDDIM,NBL, MAXLAP, XMAX, XMAXBROAD, XMAXLIN,
     >                      PHITAB, NFDIMPHITAB, 
     >                      DXMAX, LEVELNUP, LEVELLOW,
     >                      BDD_VDOP, GRIEMPAR, VDOP, ALN, bHYDROGEN,
     >                      TAUMAX, TAUMINBROAD, XMAXLINL)
C***********************************************************************
C***  Called from: STARKBROAD
C***  This subroutine estimates the necessary line bandwidth
C***  such that the *static* optical depth drops under a specified limit 
C***  XMAXLIN = maximum bandwidth of line NBL
C***  XMAXLINL = bandwidth of line NBL at depth point L 
C***  XMAXBROAD = maximum of all accuring bandwidths
C***
C***  Detailed comment on the L-STARK branch:
C***     Approximative treatment for linear stark broadening of hydrogenic ions
C***     using a joined profile function of a Doppler and a Holtsmark profile
C***     (Note: This is inferior to precise tables!)
C***     Details:
C***     - The parameter GRIEMPAR has been precalculated in LINSTARK
C***     - Normalized profile function is calculated in PHIHOLTSMARK
C***     - BETA and BETADOP need to be provided in Angstroem/cm, which is
C***         guaranteed by the definition of GRIEMPAR in LINSTARK
C***********************************************************************
      INTEGER, INTENT(IN) :: NFDIMPHITAB, ND, NBL, MAXLAP
      REAL, INTENT(IN) :: TAUMINBROAD

      REAL, DIMENSION(-NFDIMPHITAB:NFDIMPHITAB, ND) :: PHITAB
      REAL, DIMENSION(MAXLAP,NDDIM) :: AVOIGT, GRIEMPAR
      REAL, DIMENSION(ND) :: RADIUS, OPAC, OPAL, XMAXLINL
      CHARACTER(8) :: LINPRO
      CHARACTER(10) :: LEVELNUP, LEVELLOW
      LOGICAL :: BDD_VDOP, bHYDROGEN

      REAL, EXTERNAL :: PHIHOLTSMARK
      
      REAL, PARAMETER :: CLIGHT  = 2.99792458E5    ! c in km / s
      
C***  Optical Depth limit: the smaller this value, the larger the bandwidth 
C***  (Jan 2017: Default now in formal.f, can be adjusted via FORMAL_CARDS)
      TAUCRIT = TAUMINBROAD

C***  The TAU test proceeds from X = XMAX outward
C***  TAU = integral OPAL * PHI(X) * dr
C***  with PHI(X) depending on broadening type LINPRO
      X = XMAX
    3 CONTINUE  ! start of frequenxy loop

      TAU  = .0
      TAUC = .0
      DO L=2, ND

C***     depth-dependent VOIGT profile
         IF (LINPRO .EQ. 'BRD-HeI ' .OR.
     >       LINPRO .EQ. 'VOIGT   ' .OR.
     >       LINPRO .EQ. 'Q-STARK ') THEN     
            PHI = VOIGTH(AVOIGT(NBL,L), X)
         
C***     depth-dependent Holtsmark profile
         ELSE IF (LINPRO == 'L-STARK ') THEN     
            DLAMDOPREL = (VDOP / CLIGHT)
            BETA = GRIEMPAR(NBL,L) * (EXP(ALN*X) - 1.)
            BETADOP = GRIEMPAR(NBL,L) * DLAMDOPREL
            PHI = PHIHOLTSMARK(BETA, BETADOP, bHYDROGEN)

C***     tabulated STARK profiles (H I and He II)
         ELSE IF (LINPRO(:3) .EQ. 'BRD') THEN
            K = INT(X/DXMAX)
C***        Note: only the bue wing is tested
            PHI =  PHITAB(K,L)

C***     Error branch
         ELSE
            WRITE (0,*) '*** UNKNOWN PROFILE TYPE: ', LINPRO
            STOP ' *** FATAL ERROR IN SUBROUTINE BANDWIDTH'
         ENDIF

C***     Integration over radius
            TAU = TAU +  
     >            (RADIUS(L-1) - RADIUS(L)) * OPAL(L) * PHI
            IF (TAU > TAUCRIT) XMAXLINL(L) = X
            TAUC = TAUC + 0.5 * 
     >            (RADIUS(L-1) - RADIUS(L)) * OPAC(L)
C***        Integrate only up to a point 
C***        where the continuum opacity exceeds the specified TAUMAX     
            IF (TAUC > TAUMAX) EXIT

      ENDDO

C***  must X be incremented further? 
      IF (TAU .GT. TAUCRIT) THEN

C***    Special restriction for L-STARK (Holtzmark)
        IF (LINPRO == 'L-STARK ') THEN     
           IF (X > 1./DLAMDOPREL) THEN
C***          Do not increase BANDWIDTH if X > C/VDOP
C***          Cut profile, but write warning into CPR and OUT            
              WRITE (0,'(4A)') 'WARNING: BANDWIDTH CANNOT'
     >          //  ' FULLY COVER L-STARK PROFILE FOR ',              
     >                    LEVELNUP, ' - ', LEVELLOW
              WRITE (*,'(4A)') 'WARNING: BANDWIDTH CANNOT'
     >          //  ' FULLY COVER L-STARK PROFILE FOR ',              
     >                    LEVELNUP, ' - ', LEVELLOW
              GOTO 44
           ENDIF
        ENDIF

C***    Loop to the beginning with incremented X 
        X = X + DXMAX

C***    Check for Tabulated profiles:
C***    Print a warning if end of the tabulated profile is exceeded
        K = INT(X/DXMAX)
        IF (LINPRO(:3) .EQ. 'BRD' .AND. K .GT. NFDIMPHITAB) THEN
           WRITE (0,'(5A)') 'WARNING: PROFILE NOT FULLY COVERED BY ',
     >        'TABLE DIM. NFDIMPHITAB: ', LEVELNUP, ' - ', LEVELLOW
           GOTO 44
        ENDIF

C***    Loop back ************************************************
        GOTO 3
      
      ENDIF

   44 CONTINUE
      XMAXLIN = MAXVAL (XMAXLINL,ND)

C***  Ensure monotonic increase of XMAXLINL
      DO L=2, ND
         XMAXLINL(L) = MAX (XMAXLINL(L), XMAXLINL(L-1))
      ENDDO

C***  OPTICAL DEPTH IN THE LINE CENTER (used for skipping too weak lines)
      TAUCENTER= .5 * (RADIUS(1) - RADIUS(2)) * OPAL(1)
      DO L=2, ND-1
         TAUCENTER = TAUCENTER + 0.5 * (RADIUS(L-1) - RADIUS(L+1)) * OPAL(L)
      ENDDO
      TAUCENTER = TAUCENTER +.5 * (RADIUS(ND-1) - RADIUS(ND)) * OPAL(ND)
      IF (TAUCENTER .LT. TAUCRIT) THEN
         XMAXLIN = .0
      ENDIF

      XMAXBROAD = MAX(XMAXBROAD,XMAXLIN)

      RETURN
      END

