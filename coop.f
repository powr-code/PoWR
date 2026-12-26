      SUBROUTINE COOP (XLAM,ND,T,RNE,POPNUM,ENTOT,RSTAR,
     $                 OPA,ETA,THOMSON,IWARN,MAINPRO,MAINLEV,NOM,KODAT,
     $                 NDIM,N,MAXATOM,LEVEL,NCHARG,WEIGHT,ELEVEL,EION,
     $                 EINST,ALPHA,SEXPO,
     $                 ADDCON1, ADDCON2, ADDCON3, 
     $                 IGAUNT,SIGMATHK,SEXPOK,EDGEK,K,NF,SIGMAKI, 
     $                 RADIUS,KONTNUP,KONTLOW,LASTKON,XDATA)
C***********************************************************************
C***  NON-LTE CONTINUOUS OPACITY AT GIVEN FREQUENCY FOR ALL DEPTH POINTS
C***  CALLED FROM VARIOUS PLACES: 
C***                  WRCONT
C***                  COMO
C***                  FORMAL
C***                  FORMAL - FORMCMF
C***                  STEAL - LINPOP - CCORE
C***                  STEAL - LINPOP - OPAROSS
C***                  WRCONT - DIFDTDR - OPAROSS
C***                  COMO - DIFDTDR - OPAROSS
C***                  COLI - DIFDTDR - OPAROSS
C***                  STEAL - TAUSCAL (2x) - OPAROSS
C***                  STEAL - ENSURETAUMAX - TAUSCAL (2x) - OPAROSS
C***  SIMILAR SUBROUTINES: CMFCOOP, COOPFRQ, DCOOP
C***  This version (23-Mar-2007) assumes that KODAT positions
C***  (i.e. KODATIND) give the atomic number (NCORECHARGE)
C***  LEVEL DISSOLUTION (Hubeny, Hummer & Lanz 1994) is accounted for
C***  if BLEVELDISS is set (FORMAL only, see module COMLEVELDISS)
C***********************************************************************

      USE COMLEVELDISS
C***  Functions of the level dissolution (see module COMLEVELDISS)
      LOGICAL, EXTERNAL :: LDELEM
      REAL, EXTERNAL :: XNEFFLD, OCCPROBP
 
C***  MAXIMUM ION CHARGE WHICH MAY OCCUR
      PARAMETER ( MAXION = 31 )
C***  MAXIMUM X-RAY DATA
      PARAMETER ( MAXXDAT = 10)
C***  Dimension of the core-charge data locally provided here
      PARAMETER (MAXATOMDIM = 30)

      DIMENSION XDATA(MAXXDAT)
      DIMENSION NCHARG(N),WEIGHT(N),ELEVEL(N),EION(N)
      DIMENSION NOM(N)
      DIMENSION KODAT(MAXATOM)
      REAL, DIMENSION(MAXATOM,MAXATOM) :: SIGMATHK, SEXPOK, EDGEK
      DIMENSION EINST(NDIM,NDIM)
      DIMENSION POPNUM(ND,N)
      DIMENSION OPA(ND),ETA(ND),THOMSON(ND)
      CHARACTER(8), DIMENSION(ND) :: IWARN
      DIMENSION RADIUS(ND)
      DIMENSION T(ND),RNE(ND),ENTOT(ND)
      DIMENSION KONTNUP(LASTKON),KONTLOW(LASTKON)
      DIMENSION SIGMAKI(NF,LASTKON)
      DIMENSION GFF(0:MAXION)
      DIMENSION KODATIND(MAXATOMDIM)
C***  BOUND-FREE CROSS SECTIONS AT THE EDGES (LEVEL DISSOLUTION ONLY)
      DIMENSION SIGEDGE(LASTKON)
      CHARACTER*10 LEVEL(N),MAINPRO(ND),MAINLEV(ND)
      LOGICAL XRAYS, KSHELL
C***  LEVEL DISSOLUTION FOR THE CURRENT CONTINUUM (selected element)
      LOGICAL BLDKON
      REAL, DIMENSION(2) :: ENEUTLD
      
      REAL, PARAMETER :: EXPMIN = -300.

C***  Output of laser warnings for bound-free transitions
      INTEGER, SAVE :: NWARN
      DATA NWARN /0/ ! no warning has been issued yet

C***  C1 = H * C / K    ( CM * KELVIN )
      DATA C1 / 1.4388 /
C***  C2 = 2 * H * C    ( G * CM**3 / S**2 )
      DATA C2 / 3.9724E-16 /
C***  SIGMAE = ELCTRON SCATTERING CROSS SECTION  ( CM**2 )
      DATA SIGMAE / 0.6652E-24 /
C***  C3 = RECIPROCAL STATISTICAL WEIGHT OF FREE ELECTRON  ( CM**3 * KELVIN**(3/2) )
      DATA C3 / 2.07E-16 /
C***  CFF = COEFFICIENT FOR FREE-FREE CROSS SECTION ( ALLEN PAGE 100, CM**5 )
      DATA CFF / 1.370E-23 /

      W  = 1.E8/XLAM
      W3 = W*W*W
 
C***  K-SHELL ABSORPTION CROSS-SECTIONS PROVIDED BY DATOM FILE ?
      KSHELL = .FALSE.
      DO NA=1, MAXATOM
        DO ISTATE=1, MAXATOM
         IF (SIGMATHK(NA,ISTATE) .NE. .0) THEN
            KSHELL = .TRUE.
            EXIT
         ENDIF
        ENDDO
      ENDDO

C***  X-RAY EMISSION SWITCHED ON BY CARD OPTION ?
      XRAYS = .FALSE.
      IF (XDATA(1) .NE. 0.) XRAYS = .TRUE.

C***  ONLY NEEDED FOR K-SHELL OR XRAY BRANCH
      IF (XRAYS .OR. KSHELL) THEN 
C***     Establish KODAT index for each used element
C***     First find number of used elements
         NATOMMAX = NOM(N)
         IF (MAXATOM .GT. MAXATOMDIM) THEN
            WRITE (0,*) '*** ERROR: MAXATOMDIM TOO SMALL'
            STOP 'ERROR IN COOP'
         ENDIF

C***     Now find for each NA the corresponding KODAT index
         DO NA=1, NATOMMAX
            KODATIND(NA) = 0
            DO J = 1, MAXATOM
               IF (NA .EQ. KODAT(J)) KODATIND(NA) = J 
            ENDDO
            IF (KODATIND(NA) .EQ. 0) THEN
               WRITE (0,*) '*** ERROR: ELEMENT NOT FOUND'
               STOP 'ERROR IN COOP'
            ENDIF
            IF (KODATIND(NA) .GT. MAXATOMDIM) THEN
               WRITE (0,*) '*** ERROR: NCORECHARGE NOT FOUND'
               STOP 'ERROR IN COOP'
            ENDIF
         ENDDO
      ENDIF

C***  PARAMETER FOR X-RAY SOURCE, AND SOME PREPARATIONS
      IF (XRAYS) THEN
         XFILL = XDATA(1)
         XRAYT = XDATA(2)
         XMINR = XDATA(3)
         DIFFEMEXP = XDATA(4)
         EXPVAL = -C1*W/XRAYT
         IF (EXPVAL >= EXPMIN) THEN           
           EXPFACXRAY = EXP(EXPVAL)
         ELSE 
           EXPFACXRAY = 0.
         ENDIF
         PRESIGXRAY = CFF / W3 / SQRT(XRAYT)
         IF (XDATA(5) .NE. 0.) THEN
            XFILL2 = XDATA(5)
            XRAYT2 = XDATA(6)
            XMINR2 = XDATA(7)
            EXPVAL = -C1*W/XRAYT2
            IF (EXPVAL >= EXPMIN) THEN           
              EXPFACXRAY2 = EXP(EXPVAL)
            ELSE 
              EXPFACXRAY2 = 0.
            ENDIF
            PRESIGXRAY2 = CFF / W3 / SQRT(XRAYT2)
         ENDIF
C***    Calculate number of free electrons, assuming full ionization
C***    Because of number conservation, this can be done for any depth point
         RNEXRAY = .0
         DO J = 1, N
          RNEXRAY = RNEXRAY + POPNUM(1,J) * KODATIND(NOM(J)) 
         ENDDO
      ENDIF
 
C***  LEVEL DISSOLUTION: THE BOUND-FREE CROSS SECTIONS ARE EXTRAPOLATED
C***  BELOW THE EDGES WITH THE HYDROGENIC SLOPE, STARTING FROM THEIR
C***  THRESHOLD VALUES
      IF (BLEVELDISS) THEN
         DO KON=1, LASTKON
            J=KONTNUP(KON)
            I=KONTLOW(KON)
            EDGE=ELEVEL(J)+EION(I)-ELEVEL(I)
            SIGMATH=EINST(I,J)*1.E-18
            CALL PHOTOCS (SIGEDGE(KON),SIGMATH,EDGE,EDGE,ALPHA,SEXPO,
     >                    ADDCON1, ADDCON2, ADDCON3, 
     >                    IGAUNT,KON)
         ENDDO
      ENDIF

C***  LOOP OVER ALL DEPTH POINTS  --------------------------------------
      DO 1 L=1,ND
      NBFLASER = 0
   55 CONTINUE
      OPAMAX=.0
      OPAL=.0
      ETAL=.0
      IWARN(L)='        '
      TL=T(L)
      ROOTTL=SQRT(TL)
      T32=TL*ROOTTL
C***  LEVEL DISSOLUTION: DEPTH-DEPENDENT FACTORS OF THE OCCUPATION 
C***  PROBABILITIES (ELECTRON DENSITY IN CM**-3)
C***  (AND DENSITIES OF THE NEUTRAL PERTURBERS, IF SWITCHED ON)
      IF (BLEVELDISS) THEN
         CALL OCCPREP (RNE(L)*ENTOT(L), TL, BETAPRE, ACORR, XCORR)
         CALL LDNEUT (L, ND, N, POPNUM, ENTOT(L), NOM, NCHARG, 
     >                KODAT, MAXATOM, ENEUTLD)
      ENDIF
 
C***  BOUND-FREE  ******************************************************
C***  I = LOW      J = UP
      DO 5 KON=1,LASTKON
      J=KONTNUP(KON)
      I=KONTLOW(KON)
      EDGE=ELEVEL(J)+EION(I)-ELEVEL(I)

C***  LEVEL DISSOLUTION ONLY FOR THE SELECTED ELEMENTS
      BLDKON = BLEVELDISS
      IF (BLDKON) BLDKON = LDELEM(NOM(I), KODAT, MAXATOM)

      IF (BLDKON) THEN
C***     LEVEL DISSOLUTION: EFFECTIVE QUANTUM NUMBER OF THE LOWER LEVEL
         ZZ = FLOAT(NCHARG(I)+1)
         XNLOW = XNEFFLD(EDGE, ZZ)
         IF (W .LT. EDGE) THEN
C***        BELOW THE EDGE: TRANSITIONS INTO THE DISSOLVED PARTS OF THE 
C***        UPPER LEVELS OF THE SERIES. N* = EFFECTIVE QUANTUM NUMBER OF 
C***        THE STATE REACHED BY THE PHOTON (HHL94, Eq. 2.10)
C***        DISSOLVED FRACTION TIMES W(LOW):  WLOW - W(N*)
C***        The pseudo-continuum is restricted to frequencies beyond the
C***        first line of the series (N* > NLOW + 1)
            XNSTAR = XNEFFLD(EDGE-W, ZZ)
            IF (XNSTAR .LE. XNLOW + 1.) GOTO 5
            WLOW = OCCPROBP(XNLOW, ZZ, BETAPRE, ACORR, XCORR, ENEUTLD)
            FDISS = WLOW - OCCPROBP(XNSTAR, ZZ, BETAPRE, ACORR, XCORR,
     >                              ENEUTLD)
            IF (FDISS .LE. 1.E-10) GOTO 5
            SIGMA = SIGEDGE(KON) * (EDGE/W)**3 * FDISS
            GOTO 7
         ENDIF
C***     ABOVE THE EDGE: OCCUPATION PROBABILITY OF THE LOWER LEVEL
         WLOW = OCCPROBP(XNLOW, ZZ, BETAPRE, ACORR, XCORR, ENEUTLD)
      ELSE
         IF (W .LT. EDGE) GOTO 5
      ENDIF
 
C***  CALCULATE SIGMA, THE FREQUENCY-DEPENDENT CROSS SECTION
C***  IF ( K .GT. 0 ) IT IS ASSUMED THAT THE BOUND-FREE CROSS SECTIONS SIGMA
C***  HAVE BEEN ALREADY CALCULATED ( ARRAY SIGMAKI )
      IF (K .GT. 0) THEN
            SIGMA=SIGMAKI(K,KON)
            ELSE
            SIGMATH=EINST(I,J)*1.E-18
            CALL PHOTOCS (SIGMA,SIGMATH,EDGE,W,ALPHA,SEXPO,
     >                    ADDCON1, ADDCON2, ADDCON3, 
     >                    IGAUNT,KON)
            ENDIF
            IF (SIGMA < 0.) THEN
              WRITE (0,*) 'COOP WARNINING: negative BF cross section!'
            ENDIF
C***  LEVEL DISSOLUTION: ONLY THE UNDISSOLVED FRACTION OF LEVEL I
      IF (BLDKON) SIGMA = SIGMA * WLOW
    7 CONTINUE
            
 
C***  RECIPROCAL STATISTICAL WEIGHT OF FREE ELECTRON
      WE=C3*RNE(L)*ENTOT(L)/T32
      EXPVAL = C1*(EDGE-W)/TL
      IF (EXPVAL >= EXPMIN) THEN
        G=WEIGHT(I)/WEIGHT(J)*WE*EXP(EXPVAL)
      ELSE 
        G=0.
      ENDIF
      EMINDU=G*POPNUM(L,J)*SIGMA

C***  Set emissivities zero if both levels are equal (=POPMIN)
      IF (POPNUM(L,I) .EQ. POPNUM(L,J)) EMINDU = .0

      SUM=POPNUM(L,I)*SIGMA-EMINDU
C***  LASER WARNING IF STIMULATED EMISSION EXCEEDS ABSORPTION IN THIS TRANSITION
C***  IF THIS BF opacity is negative, it is not added to the sum
      IF (SUM.LT. .0) THEN
         IWARN(L)='*       '
         IF (NWARN .EQ. 0)  THEN
            WRITE (0, 90) L, LEVEL(I), LEVEL(J)
   90       FORMAT ('*** WARNING FROM Subr. COOP: ',
     >       'LASERING BOUND-FREE CONTINUA SUPPRESSED',
     >       /,'*** THIS OCCURED FOR THE FIRST TIME AT DEPTH INDEX', I7, 
     >       /,'*** BETWEEN LEVELS ', A10, ' AND ', A10 )
             NWARN = NWARN + 1
         ENDIF
      ELSE
         OPAL=OPAL+SUM
         ETAL=ETAL+EMINDU
      ENDIF
      IF(SUM .LT. OPAMAX) GOTO 5
        OPAMAX=SUM
        MAINPRO(L)='BOUND-FREE'
        MAINLEV(L)=LEVEL(I)
    5 CONTINUE

C***  K-SHELL IONISATION  **********************************************
      IF (KSHELL) THEN      
C***     LOOP OVER ALL LEVELS 
         LASTNOMJ = -1
         LASTISTATE = -1
         DO 6 J=1,N
            NOMJ = NOM(J)
            ISTATE = NCHARG(J) + 1
C***        ARE THERE K-SHELL-DATA FOR CURRENT ELEMENT?
            IF (SIGMATHK(NOMJ,ISTATE) .EQ. 0.) GOTO 6

C***        IS RADIATION HARDER THAN K-SHELL EDGE ? 
            IF (W .LT. EDGEK(NOMJ,ISTATE)) GOTO 6

C***        K-SHELL IONIZATION NEEDS IONS WITH AT LEAST 3 ELECTRONS LEFT
            IF (KODATIND(NOMJ) - NCHARG(J) .LT. 3) THEN  
               WRITE (0,*) 'UNEXPECTED INCONSISTENCY WITH K-SHELL DATA'
               STOP 'ERROR in Subr. COOP'
            ENDIF

            IF (LASTNOMJ .NE. NOMJ .OR. LASTISTATE .NE. ISTATE) THEN
               CALL KSIGMA (SIGMAK, SIGMATHK(NOMJ,ISTATE), 
     >                   EDGEK(NOMJ,ISTATE), W, SEXPOK(NOMJ,ISTATE))
               LASTNOMJ = NOMJ
               LASTISTATE = ISTATE
            ENDIF

            SUM = POPNUM(L,J) * SIGMAK
            OPAL = OPAL + SUM
            IF (SUM .GT. OPAMAX) THEN
               OPAMAX=SUM
               MAINPRO(L) = 'K-SHELL'
               MAINLEV(L) = LEVEL(J)(:2)
               WRITE (MAINLEV(L)(4:5), '(I2)') ISTATE 
            ENDIF
    6    CONTINUE
      ENDIF

C***  X-RAY EMISSION -------------------------------------------------
      IF (XRAYS) THEN
C***     X-RAY SOURCE: FREE-FREE BREMSSTRAHLUNG 
         IF ((XFILL .GT. 0.) .AND. (RADIUS(L) .GE. XMINR)) THEN
            DO I=1, N
               NCHARI = KODATIND(NOM(I)) 
               SIGMAFF= PRESIGXRAY * FLOAT(NCHARI * NCHARI)
               SUM = RNEXRAY * ENTOT(L) * POPNUM(L,I) * SIGMAFF * XFILL
C***           For the differential emission measure option, 
C***           the exponential factor is replaced by a function 
C***           that depends on the DEM exponent - see documentation
               IF (DIFFEMEXP .EQ. .0) THEN
                  FDEM = EXPFACXRAY
               ELSE IF (DIFFEMEXP .EQ. 1.5) THEN
                  XXMAX = C1*W/XRAYT 
                  XXMIN = C1*W/TL
                  FDEM  = (EXPFACXRAY - EXP(-XXMIN)) / XXMAX
C*                normalization
                  FDEM = FDEM * 0.5 / ((XRAYT/TL)**0.5 - 1.)
               ELSE IF (DIFFEMEXP .EQ. 2.5) THEN
                  XXMAX = C1*W/XRAYT 
                  XXMIN = C1*W/TL
                  FDEM  = EXPFACXRAY - EXP(-XXMIN)
     >                  + XXMAX * EXPFACXRAY - XXMIN * EXP(-XXMIN)
                  FDEM = FDEM / (XXMAX*XXMAX)
C*                normalization
                  FDEM = FDEM * 1.5 / ((XRAYT/TL)**1.5 - 1.)
               ELSE
                  WRITE (0,*) '*** XRAY DIFFERENTIAL EMISSION MEASURE:' 
                  WRITE (0,*) '*** INVALID EXPONENT:', DIFFEMEXP
                  STOP '*** FATAL ERROR IN SUBR. COOP'
               ENDIF
               EMINDU = SUM * FDEM
               SUM = SUM - EMINDU
C*             In the DEM branch, the opacity NOT incremented
               IF (DIFFEMEXP .EQ. .0) OPAL = OPAL + SUM
               ETAL = ETAL + EMINDU 
               IF (SUM .GE. OPAMAX) THEN
                  OPAMAX=SUM
                  MAINPRO(L)='XRAYSOURCE'
                  MAINLEV(L)=LEVEL(I)
               ENDIF
            ENDDO
         ENDIF
         IF ((XFILL2 .GT. 0.) .AND. (RADIUS(L) .GE. XMINR2)) THEN
            DO I=1, N
               NCHARI = KODATIND(NOM(I)) 
               SIGMAFF= PRESIGXRAY2 * FLOAT(NCHARI * NCHARI)
               SUM = RNEXRAY * ENTOT(L) * POPNUM(L,I) * SIGMAFF *XFILL2
               EMINDU = SUM * EXPFACXRAY2
               SUM = SUM - EMINDU
C*             In the DEM branch, the opacity NOT incremented
               IF (DIFFEMEXP .EQ. .0) OPAL = OPAL + SUM
               ETAL = ETAL + EMINDU 
               IF (SUM .GE. OPAMAX) THEN
                  OPAMAX=SUM
                  MAINPRO(L)='XRAYSOURCE'
                  MAINLEV(L)=LEVEL(I)
               ENDIF
            ENDDO
         ENDIF
      ENDIF
 
C***  FREE-FREE  *******************************************************
C***  PRECALCULATE FREE-FREE GAUNT FACTORS FOR THE DIFFERENT ION CHARGES
      GFF(0)=.0
      DO 10 ION=1, MAXION
      CALL GAUNTFF (GIII,ION,XLAM,TL)
      GFF(ION)=GIII*FLOAT(ION*ION)
   10 CONTINUE

C***  PRECALCULATE SIGMAFF, LEAVING OUT THE FACTOR NCHARGE*NCHARGE
      PRESIG=CFF/W3/ROOTTL
      EXPVAL = -C1*W/TL
      IF (EXPVAL >= EXPMIN) THEN
        EXPFAC=EXP(EXPVAL)
      ELSE 
        EXPFAC = 0.
      ENDIF
      DO 3 I=1,N
      NCHARI=NCHARG(I)
      IF (NCHARI .GT. MAXION) THEN
         WRITE (0,*) '*** ERROR COOP: MAXION TOO SMALL'
         STOP '*** ERROR IN COOP'
      ENDIF
      SIGMAFF=PRESIG*GFF(NCHARI)
      SUM=RNE(L)*ENTOT(L)*POPNUM(L,I)*SIGMAFF
      EMINDU=SUM*EXPFAC
      SUM=SUM-EMINDU
      OPAL=OPAL+SUM
      ETAL=ETAL+EMINDU
      IF (SUM.LT.OPAMAX) GOTO 3
      OPAMAX=SUM
      MAINPRO(L)='FREE-FREE'
      MAINLEV(L)=LEVEL(I)
    3 CONTINUE

C***  If total true continuum opacity is negative: 
C***  re-do the whole calculation, but skip lasering bound-free transitions 
C***  Note: in the version with strict suppression (wrh  4-Apr-2019)
C***        this condition should never be met, and is therefore
C***        commented 
cc      IF (OPAL .LE. .0 .AND. NBFLASER .EQ. 0) THEN
cc         NBFLASER = 1 
cc         GOTO 55
cc      ENDIF

C***  ATENTION NOTICE: LINE IS IMPORTANT FOR ALL ETAL MODIFIED BEFORE 
      ETAL=ETAL*C2*W3
 
C***  THOMSON SCATTERING ***********************************************
      SUM=RNE(L)*SIGMAE
      IF (SUM.LT.OPAMAX) GOTO 4
      MAINPRO(L)='THOMSON'
      MAINLEV(L)='ELECTRON'
    4 OPAL=OPAL+SUM
C***  THOMSON = RELATIVE FRACTION FROM THE TOTAL OPACITY
      THOMSON(L)=SUM/OPAL
 
      OPA(L)=OPAL*ENTOT(L)*RSTAR
      ETA(L)=ETAL*ENTOT(L)*RSTAR
    1 CONTINUE
C***  ENDLOOP  ---------------------------------------------------------
 
      RETURN
      END
