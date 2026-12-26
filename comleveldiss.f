      MODULE COMLEVELDISS
C***  (file aaa_comleveldiss.f: the name ensures that the module is
C***   compiled before its users also in alphabetical order)
C***********************************************************************
C***  LEVEL DISSOLUTION: OCCUPATION PROBABILITY FORMALISM
C***    Hummer & Mihalas 1988, ApJ 331, 794 (HM88)
C***    Hubeny, Hummer & Lanz 1994, A&A 282, 151 (HHL94)
C***
C***  The option DISSOLVED-LEVELS [ELEMENTS = "..."] in CARDS is only
C***  interpreted by WRSTART (Subr. DECSTAR), because the additional 
C***  frequency points (FGRID) are required. WRSTART writes the selection 
C***  of elements into the MODEL file (record LEVDISS, Subr. LDWRITEMS).
C***  COLI, COMO, WRCONT, STEAL read it from there (Subr. LDREADMS, 
C***  called by RMODCOLI, REMOCO, RMODCON, REMOST); 
C***  their input decoders do not interpret the card.
C***  FORMAL reads the record of the (first) model (FORMOSA) as default;
C***  DISSOLVED-LEVELS [ELEMENTS = "..."] or NO DISSOLVED-LEVELS in
C***  FORMAL_CARDS (Subr. DECFORM) override it.
C***  Without the record (older models), BLEVELDISS remains .FALSE., 
C***  i.e. all routines behave exactly as without this module.
C***  The card (decoded by Subr. LDDECODE) may contain the option
C***       DISSOLVED-LEVELS ELEMENTS = "C He O"
C***  Only the levels of the listed elements are then treated with level
C***  dissolution. Without ELEMENTS, only H and He are included.
C***  All other elements are treated as without level dissolution 
C***  (w = 1, see LDELEM).
C***
C***  Interpretation of the PoWR population numbers: POPNUM are taken as
C***  populations of the unperturbed atom; only the fraction w (the
C***  occupation probability) of each level is undissolved. Therefore
C***   - a bound-free transition from level i is weighted with w_i,
C***   - below its edge the dissolved fraction (HHL94 Eq. 2.10)
C***         w_i * D_i = w_i - w(n*)
C***     extends the bound-free continuum (pseudo-continuum)
C***   - a line i -> j is weighted with w_i * w_j.
C***  Opacity and emissivity are weighted alike, so that the source
C***  functions are not changed (LTE stays LTE).
C***  Levels above the ionization limit (e.g. upper levels of DRTRANSITs)
C***  are not affected (w = 1).
C***
C***  Perturbers: by default only charged perturbers (ions and electrons)
C***  are considered (HHL94, Appendix A). With the option
C***       DISSOLVED-LEVELS NEUTRAL-PERTURBERS
C***  (or short NEUTRALS) also neutral perturbers (H I and He I) are 
C***  taken into account, with the hard-sphere model of HM88 (Eq. 4.26):
C***       w = w_charged * w_neutral,
C***       w_neutral = exp[ -4pi/3 * sum_k N_k (r_n + r_k)**3 ],
C***  where r_n is the mean radius of the radiator level (averaged over l)
C***  and r_k the radius of the perturber (ground state), see OCCPROBP.
C***  The neutral densities (in the clumps) are taken from the current 
C***  population numbers (Subr. LDNEUT). This option is stored in the 
C***  record LEVDISS as flag value 2 instead of 1.
C***
C***  Rate equations (STEAL): with POPNUM being the unperturbed 
C***  populations, the equations of HHL94 (Eq. 2.23) become
C***   - all bound-bound rates i <-> j (radiative and collisional)
C***     are weighted with w_i * w_j
C***   - bound-free rates with the same effective cross sections as 
C***     the opacity (w_i, resp. w_i - w(n*) below the edge)
C***   - collisional ionization is enhanced by the excitations into the
C***     dissolved parts of the upper levels (HHL94 Eq. 2.14):
C***       w_i * sum_j (1-w_j) C_ij
C***  The LTE populations are not changed, and detailed balance holds.
C***  The occupation probabilities are not linearized (they are 
C***  updated with T, n_e (and neutral densities) at each call of COMA).
C***  The dissolved fractions (1-w)*n of the (high, weakly populated)
C***  levels are still counted as bound in the number conservation.
C***
C***  used in: COOP, CMFCOOP, DECFORM, FORMAL, FORMOSA, COLI, 
C***           CHECK_LINES, WRSTART,
C***           DECSTAR, BFCROSS, LINPOP, COMA, FGRID
C***  The subroutines and functions of the level dissolution are in
C***  separate files (external procedures, USE COMLEVELDISS):
C***   XNEFFLD, OCCPREP, OCCPROBP, WLEVLD, LDDECODE,
C***   LDWRITEMS, LDREADMS, LDUPPER, LDELEM, LDNEUT,
C***   LDPREPW, WLINELD, LDSIGSTORE, KEDGELD, LDCOMA, LDEINST, LDCRATE
C***  Callers must declare the type of the functions used, e.g.
C***       LOGICAL, EXTERNAL :: LDELEM
C***       REAL, EXTERNAL :: XNEFFLD, OCCPROBP, WLEVLD, WLINELD
C***       INTEGER, EXTERNAL :: KEDGELD
C***********************************************************************

      IMPLICIT NONE

      LOGICAL, SAVE :: BLEVELDISS = .FALSE.

C***  ELEMENTS SELECTED FOR LEVEL DISSOLUTION, by atomic number
C***  Default: H and He; else option ELEMENTS = "..." of DISSOLVED-LEVELS
      INTEGER, PARAMETER :: MAXZLD = 30
C***  (set by LDDECODE; only used if BLEVELDISS)
      LOGICAL, DIMENSION(MAXZLD), SAVE :: BLDZ = .FALSE.
      CHARACTER(2), DIMENSION(MAXZLD), PARAMETER :: SYMBLD = (/
     >    'H ','HE','LI','BE','B ','C ','N ','O ','F ','NE',
     >    'NA','MG','AL','SI','P ','S ','CL','AR','K ','CA',
     >    'SC','TI','V ','CR','MN','FE','CO','NI','CU','ZN' /)
C***  Selection per element index NA (via KODAT), built on first use
      LOGICAL, ALLOCATABLE, DIMENSION(:), SAVE :: BLDNA

C***  NEUTRAL PERTURBERS (H I, He I) switched on 
C***  (option NEUTRAL-PERTURBERS of DISSOLVED-LEVELS)
      LOGICAL, SAVE :: BLDNEUT = .FALSE.
C***  Indices of the levels of H I and He I, and the perturber (1 = H I,
C***  2 = He I) they belong to; built on first use (Subr. LDNEUT)
      INTEGER, SAVE :: NLDNEUT = -1
      INTEGER, ALLOCATABLE, DIMENSION(:), SAVE :: LDNEUTLEV, LDNEUTKIND
C***  Bohr radius (cm), and radii of the neutral perturbers in units of
C***  the Bohr radius: H I 1s (3/2 a0); He I 1s**2 (3/2 a0 / Z_eff, with
C***  the screened charge Z_eff = 27/16)
      REAL, PARAMETER :: A0LD = 0.529177E-8
      REAL, PARAMETER, DIMENSION(2) :: RPERTLD = (/ 1.5, 0.8889 /)

C***  OCCUPATION PROBABILITIES OF ALL LEVELS AT ALL DEPTH POINTS,
C***  WOCCLD(L,J), prepared by Subr. LDPREPW (used in COLI)
      REAL, ALLOCATABLE, DIMENSION(:,:), SAVE :: WOCCLD

C***  STEAL: ORIGINAL (UNWEIGHTED) BOUND-FREE CROSS SECTIONS ON THE 
C***  CONTINUUM FREQUENCY GRID, AND THRESHOLD CROSS SECTIONS
C***  (prepared by Subr. BFCROSS)
      REAL, ALLOCATABLE, DIMENSION(:,:), SAVE :: SIGMAKI0LD
      REAL, ALLOCATABLE, DIMENSION(:), SAVE :: SIGEDGELD
C***  STEAL: OCCUPATION PROBABILITIES AT THE CURRENT DEPTH POINT, and
C***  original Einstein coefficients of the lines while they are scaled
      REAL, ALLOCATABLE, DIMENSION(:), SAVE :: WLDL, EINSTSAVELD
      LOGICAL, SAVE :: BEINSTSCALED = .FALSE.

C***  RYDBERG CONSTANT ( CM**-1 )
      REAL, PARAMETER :: RYDLD = 109737.316

      END MODULE COMLEVELDISS
