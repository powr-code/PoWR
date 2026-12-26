 	      SUBROUTINE CBBH (OMEGA,IND,NUP,LOW,TL,TROOT,T32,NDIM,N,NCHARG,
     $                 EINST,COCO,KEYCBB,WEIGHT,WAVENUM,WN2,WN3,MAINQN)
C***********************************************************************
C***  COLLISIONAL BOUND-BOUND TRANSITIONS OF HYDROGEN
C***  CALCULATION OF OMEGA(UP-LOW)
C***  OMEGA(UP-LOW) IS CALCULATED DEPENDING ON KEYWORD KEYCBB  *********
C***  Called from: COLLI
C***********************************************************************
 
      DIMENSION NCHARG(N),WEIGHT(N)
      DIMENSION EINST(NDIM,NDIM),COCO(4,IND), MAINQN(IND)
      CHARACTER*4 KEYCBB(IND)
 
C***  C1 = H * C / K    ( CM * ANGSTROEM )
      DATA C1 / 1.4388 /
C***  DATA from Przybilla & Butler 2004 (file by priv. comm)
      REAL UPS_TAB (16,7,6)
      REAL TPB (16)
      DATA (UPS_TAB(INDT,2,1),INDT = 1,16)
     > /6.40e-01,6.98e-01,7.57e-01,8.09e-01,
     >  8.97e-01,9.78e-01,1.06e+00,1.15e+00,
     >  1.32e+00,1.51e+00,1.68e+00,2.02e+00,
     >  2.33e+00,2.97e+00,3.50e+00,3.95e+00/
      DATA (UPS_TAB(INDT,3,1),INDT = 1,16)
     > /2.20e-01,2.40e-01,2.50e-01,2.61e-01,
     >  2.88e-01,3.22e-01,3.59e-01,3.96e-01,
     >  4.64e-01,5.26e-01,5.79e-01,6.70e-01,
     >  7.43e-01,8.80e-01,9.79e-01,1.06e+00/
      DATA (UPS_TAB(INDT,4,1),INDT = 1,16)
     > /9.93e-02,1.02e-01,1.10e-01,1.22e-01,
     >  1.51e-01,1.80e-01,2.06e-01,2.28e-01,
     >  2.66e-01,2.95e-01,3.18e-01,3.55e-01,
     >  3.83e-01,4.30e-01,4.63e-01,4.88e-01/
       DATA (UPS_TAB(INDT,5,1),INDT = 1,16)
     > /4.92e-02,5.84e-02,7.17e-02,8.58e-02,
     >  1.12e-01,1.33e-01,1.50e-01,1.64e-01,
     >  1.85e-01,2.01e-01,2.12e-01,2.29e-01,
     >  2.39e-01,2.59e-01,2.71e-01,2.81e-01/
       DATA (UPS_TAB(INDT,6,1),INDT = 1,16)
     > /2.97e-02,4.66e-02,6.28e-02,7.68e-02,
     >  9.82e-02,1.14e-01,1.25e-01,1.33e-01,
     >  1.45e-01,1.53e-01,1.58e-01,1.65e-01,
     >  1.70e-01,1.77e-01,1.82e-01,1.85e-01/
       DATA (UPS_TAB(INDT,7,1),INDT = 1,16)
     > /5.03e-02,6.72e-02,7.86e-02,8.74e-02,
     >  1.00e-01,1.10e-01,1.16e-01,1.21e-01,
     >  1.27e-01,1.31e-01,1.34e-01,1.36e-01,
     >  1.37e-01,1.39e-01,1.39e-01,1.40e-01/
       DATA (UPS_TAB(INDT,3,2),INDT = 1,16)
     > /2.35e+01,2.78e+01,3.09e+01,3.38e+01,
     >  4.01e+01,4.71e+01,5.45e+01,6.20e+01,
     >  7.71e+01,9.14e+01,1.05e+02,1.29e+02,
     >  1.51e+02,1.93e+02,2.26e+02,2.52e+02/
       DATA (UPS_TAB(INDT,4,2),INDT = 1,16)
     > /1.07e+01,1.15e+01,1.23e+01,1.34e+01,
     >  1.62e+01,1.90e+01,2.18e+01,2.44e+01,
     >  2.89e+01,3.27e+01,3.60e+01,4.14e+01,
     >  4.56e+01,5.31e+01,5.83e+01,6.23e+01/
       DATA (UPS_TAB(INDT,5,2),INDT = 1,16)
     > /5.22e+00,5.90e+00,6.96e+00,8.15e+00,
     >  1.04e+01,1.23e+01,1.39e+01,1.52e+01,
     >  1.74e+01,1.90e+01,2.03e+01,2.23e+01,
     >  2.37e+01,2.61e+01,2.78e+01,2.89e+01/
       DATA (UPS_TAB(INDT,6,2),INDT = 1,16)
     > /2.91e+00,4.53e+00,6.06e+00,7.32e+00,
     >  9.17e+00,1.05e+01,1.14e+01,1.21e+01,
     >  1.31e+01,1.38e+01,1.44e+01,1.51e+01,
     >  1.56e+01,1.63e+01,1.68e+01,1.71e+01/
      DATA (UPS_TAB(INDT,7,2),INDT = 1,16)
     > /5.25e+00,7.26e+00,8.47e+00,9.27e+00,
     >  1.03e+01,1.08e+01,1.12e+01,1.14e+01,
     >  1.17e+01,1.18e+01,1.19e+01,1.19e+01,
     >  1.20e+01,1.19e+01,1.19e+01,1.19e+01/
      DATA (UPS_TAB(INDT,4,3),INDT = 1,16)
     > /1.50e+02,1.90e+02,2.28e+02,2.70e+02,
     >  3.64e+02,4.66e+02,5.70e+02,6.72e+02,
     >  8.66e+02,1.04e+03,1.19e+03,1.46e+03,
     >  1.67e+03,2.08e+03,2.39e+03,2.62e+03/
      DATA (UPS_TAB(INDT,5,3),INDT = 1,16)
     > /7.89e+01,9.01e+01,1.07e+02,1.26e+02,
     >  1.66e+02,2.03e+02,2.37e+02,2.68e+02,
     >  3.19e+02,3.62e+02,3.98e+02,4.53e+02,
     >  4.95e+02,5.68e+02,6.16e+02,6.51e+02/
      DATA (UPS_TAB(INDT,6,3),INDT = 1,16)
     > /4.13e+01,6.11e+01,8.21e+01,1.01e+02,
     >  1.31e+02,1.54e+02,1.72e+02,1.86e+02,
     >  2.08e+02,2.24e+02,2.36e+02,2.53e+02,
     >  2.65e+02,2.83e+02,2.94e+02,3.02e+02/
      DATA (UPS_TAB(INDT,7,3),INDT = 1,16)
     > /7.60e+01,1.07e+02,1.25e+02,1.37e+02,
     >  1.52e+02,1.61e+02,1.68e+02,1.72e+02,
     >  1.78e+02,1.81e+02,1.83e+02,1.85e+02,
     >  1.86e+02,1.87e+02,1.86e+02,1.87e+02/
      DATA (UPS_TAB(INDT,5,4),INDT = 1,16)
     > /5.90e+02,8.17e+02,1.07e+03,1.35e+03,
     >  1.93e+03,2.47e+03,2.96e+03,3.40e+03,
     >  4.14e+03,4.75e+03,5.25e+03,6.08e+03,
     >  6.76e+03,8.08e+03,9.13e+03,1.00e+04/
      DATA (UPS_TAB(INDT,6,4),INDT = 1,16)
     > /2.94e+02,4.21e+02,5.78e+02,7.36e+02,
     >  1.02e+03,1.26e+03,1.46e+03,1.64e+03,
     >  1.92e+03,2.15e+03,2.33e+03,2.61e+03,
     >  2.81e+03,3.15e+03,3.36e+03,3.51e+03/
      DATA (UPS_TAB(INDT,7,4),INDT = 1,16)
     > /4.79e+02,7.06e+02,8.56e+02,9.66e+02,
     >  1.11e+03,1.21e+03,1.29e+03,1.34e+03,
     >  1.41e+03,1.46e+03,1.50e+03,1.55e+03,
     >  1.57e+03,1.61e+03,1.62e+03,1.63e+03/
      DATA (UPS_TAB(INDT,6,5),INDT = 1,16)
     > /1.93e+03,2.91e+03,4.00e+03,5.04e+03,
     >  6.81e+03,8.20e+03,9.29e+03,1.02e+04,
     >  1.15e+04,1.26e+04,1.34e+04,1.49e+04,
     >  1.63e+04,1.97e+04,2.27e+04,2.54e+04/
      DATA (UPS_TAB(INDT,7,5),INDT = 1,16)
     > /1.95e+03,3.24e+03,4.20e+03,4.95e+03,
     >  6.02e+03,6.76e+03,7.29e+03,7.70e+03,
     >  8.26e+03,8.63e+03,8.88e+03,9.21e+03,
     >  9.43e+03,9.78e+03,1.00e+04,1.02e+04/
      DATA (UPS_TAB(INDT,7,6),INDT = 1,16)
     > /6.81e+03,1.17e+04,1.50e+04,1.73e+04,
     >  2.03e+04,2.21e+04,2.33e+04,2.41e+04,
     >  2.52e+04,2.60e+04,2.69e+04,2.90e+04,
     >  3.17e+04,3.94e+04,4.73e+04,5.50e+04/
      DATA TPB / 2500.,5000.,7500.,10000.,15000.,
     >         20000.,25000.,30000.,40000.,
     >         50000.,60000.,80000.,100000.,
     >         150000.,200000.,250000./
C***  H I  *************************************************************
      IF (NCHARG(LOW) .EQ. 0) THEN
C***  OMEGA (UP-LOW) ACCORDING TO JEFFERIES P. 118 (EQ. 6.24)
         IF (KEYCBB(IND) .EQ. '    ') THEN
C                              ====
          OMEGA=3.24*EINST(NUP,LOW)/WN2/T32/(C1*WAVENUM/TL)**1.68
         ELSE IF (KEYCBB(IND) .EQ. 'PB04') THEN
            IF (MAINQN(NUP) .EQ. 0) THEN
               WRITE (0,*) ' PRINCIPAL QUANTUM NUMBER NOT DEFINED '
               WRITE (0,*) ' LEVEL INDEX =  ',NUP
               STOP ' ERROR IN CBBH '
            ENDIF
            IF (MAINQN(LOW) .EQ. 0) THEN
               WRITE (0,*) ' PRINCIPAL QUANTUM NUMBER NOT DEFINED '
               WRITE (0,*) ' LEVEL INDEX =  ',LOW
               STOP ' ERROR IN CBBH '
            ENDIF

            IF (MAINQN(LOW) .GT. 6) THEN
               WRITE (0,*) 'NO PB04 DATA AVALIABLE FOR LOWER '
               WRITE (0,*) ' LEVEL INDEX =  ',LOW
               STOP ' ERROR IN CBBH '
            ENDIF
            IF (MAINQN(NUP) .GT. 7) THEN
               WRITE (0,*) 'NO PB04 DATA AVALIABLE FOR UPPER '
               WRITE (0,*) ' LEVEL INDEX =  ',NUP
               STOP ' ERROR IN CBBH '
            ENDIF

C***  EXTRAPOLATION WITH T^(-1/2) FOR VALUES OUTSIDE PB04 RANGE
            IF (TL .LE. TPB(1)) THEN
               UPS = UPS_TAB(16,MAINQN(NUP),MAINQN(LOW))*(TL/TPB(1))**0.68
            ELSE IF (TL .GE. TPB(16)) THEN
               UPS = UPS_TAB(16,MAINQN(NUP),MAINQN(LOW))*(TL/TPB(16))**0.68
C*** INTERPOLATION IN PB04 TABLE
            ELSE
               CALL SPLINPO(UPS,TL,UPS_TAB(1,MAINQN(NUP),MAINQN(LOW)),
     >                      TPB,16)
            ENDIF
            OMEGA=8.63E-6/WEIGHT(NUP)/TROOT*UPS
         ELSE
C***  NO/UNKNOWN KEYWORD 'KEYCBB' DECODED
          WRITE (0,*) ' H I: WRONG KEYWORD KEYCBB ' // KEYCBB(IND)
          STOP 'ERROR'
         ENDIF
 
C***  H II  ************************************************************
      ELSE
          CALL REMARK ('H II - LINE TRANSITION')
          STOP 'ERROR'
      ENDIF
 
      RETURN
      END
