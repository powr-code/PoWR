
# Makefile to create all PoWR exe-files (.exe and .exe.opt) from the .f files in the same directory
# H. Todt 01.11.2022 htodt@astro.physik.uni-potsdam.de

# NOTE : use for gfortran fitting my_date.f and my_clock.f
# NOTE : module comvelotable.f

linkdate=$(shell date "+%a %b %d %H:%M:%S %Z %Y")
linkuser=$(shell whoami)
linkhost=$(shell hostname)

INSTALLDIR=~htodt/exe_wrh64_test.dir
# INSTALLDIR=~htodt/exe_wrh64_test5.dir

# FC = gfortran-mp-13
# from WRplot:
# FFLAGS =  -mcmodel=large -g -O2 -fno-automatic -m64 -fdefault-integer-8 -fdefault-real-8 -fdefault-double-8 -fdollar-ok -ffixed-line-length-132 -fbacktrace
# from WRH .login : plus -fdefault-double-8 ; does not work with -static or -static-libgfortran because of relocation truncated to fit: R_X86_64_PC32 against `.bss.argc_save'
# -lblas for idamax()
## -fexpensive-optimizations creates SIGILL in wrstart.exe.opt
#  till fipa-cp-alignemt
# 02 till fipa-sra  ######### -ffpe-trap=invalid,zero,overflow

# FFLAGS = -m64 -fexpensive-optimizations -fno-eliminate-unused-debug-symbols -finline-functions -funswitch-loops -fpredictive-commoning -fgcse-after-reload -ftree-loop-vectorize -ftree-loop-distribute-patterns -ftree-slp-vectorize -fvect-cost-model -ftree-partial-pre -fipa-cp-clone -fipa-sra -fipa-icf  -fisolate-erroneous-paths-dereference  -flra-remat  -foptimize-sibling-calls  -foptimize-strlen  -fpartial-inlining  -fpeephole2  -freorder-blocks -freorder-blocks-and-partition -freorder-functions  -frerun-cse-after-loop   -fsched-interblock  -fsched-spec  -fschedule-insns  -fschedule-insns2  -fstrict-aliasing -fstrict-overflow  -ftree-builtin-call-dce  -ftree-switch-conversion -ftree-tail-merge  -ftree-pre  -ftree-vrp -fipa-ra -fipa-cp-alignment -fipa-cp -findirect-inlining  -finline-small-functions -fhoist-adjacent-loads -fgcse  -fgcse-lm -fdevirtualize -fdevirtualize-speculatively -fdelete-null-pointer-checks -fcse-follow-jumps  -fcse-skip-blocks -fcrossjumping -fcaller-saves -falign-loops  -falign-labels -g -gdwarf-4 -ffpe-trap=invalid,zero,overflow  -fdec -O1 -fthread-jumps -falign-functions  -falign-jumps  -frecord-marker=4 -llapack -lblas -std=legacy -fallow-argument-mismatch -Wno-argument-mismatch -m64 -fdefault-integer-8 -fdefault-real-8 -fdefault-double-8 -fdollar-ok -ffixed-line-length-132 -fno-automatic -Wall -L /Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/usr/lib
# FFLAGS = -ffpe-trap=invalid,zero,overflow -fdec -O3 -frecord-marker=4 -fallow-argument-mismatch -Wno-argument-mismatch -m64 -fdefault-integer-8 -fdefault-real-8 -fdefault-double-8 -fdollar-ok -ffixed-line-length-132 -fno-automatic -Wall
# FFLAGS_OPT = $(FFLAGS)
# FFLAGS = -extend_source -g -O2  -m64 -fdefault-integer-8 -fdefault-real-8 -fdefault-double-8 -fdollar-ok -ffixed-line-length-132 -fbacktrace -O0

FC = ifort -i8 -r8
FFLAGS     = -assume byterecl -save -extend-source  -O1 -fpe0 -traceback -mcmodel medium -g -fpconstant -fp-model strict
FFLAGS_OPT = -assume byterecl -save -extend-source  -O2 -fpe0 -traceback -mcmodel medium -g -axCORE-AVX2 -ipo -unroll -fpconstant -fp-model strict

MKLPATH    = ${MKLROOT}/lib/intel64
MKLINCLUDE = ${MKLROOT}/include

LINKER_OPTIONS = -L${MKLPATH} -I${MKLINCLUDE} -lmkl_intel_lp64 -lmkl_sequential -lmkl_core -lpthread -mcmodel medium 
LINKER_DYNAMIC = -shared-intel 
LINKER_STATIC  = -L${MKLPATH} -I${MKLINCLUDE} -Wl,--start-group ${MKLPATH}/libmkl_intel_lp64.a ${MKLPATH}/libmkl_sequential.a ${MKLPATH}/libmkl_core.a -Wl,--end-group -lpthread 

ADAPTEROBJECTS  =  adapop.o  adapter.o  adatrans.o  addhistentry.o append_autolevels.o chrinstr.o  clock.o  closms.o  cmsstore.o  count.o  datom.o  decadp.o  fedat.o  findcharge.o  idx.o  install.o  isrcheq.o  jsymset.o  lengthms.o  lipo.o  openms.o  priadp.o  readms.o  remark.o  rmodadp.o  sargc.o  sargp.o  sargrest.o  sargv.o  second.o  stamp.o  storage.o  writms.o 
COLIOBJECTS     =  comleveldiss.o  addhistentry.o  addopa.o  append_autolevels.o  backjc.o  bnue.o  calc_s.o  check_cont.o  check_lines.o  cldiffus.o  clloade.o  clock.o  clopene.o  closms.o  clsavee.o  clsavewc.o  cmfcoop.o  cmffeop.o  cmsstore.o  coli.o  colihist.o  colimo.o  colimop.o  coli_setzero.o  coliwm.o  coop.o  count.o  datom.o  dbnuedt.o  deccoli.o  difdtdr.o  drlevel.o  edmod_epsk.o  epsk_spec.o  epsk_stat.o  fecheck.o  fedat.o  findcharge.o  folr.o  frequint.o  frequnorm.o  gauntff.o  genwp1.o  gethistentry.o  horner.o  idx.o  install.o  inv.o  invtri.o  isamax.o  isrcheq.o  isrchfgt.o  jsymset.o  ksigma.o  lddecode.o  ldelem.o  ldneut.o  ldprepw.o  ldreadms.o  ldupper.o  lintridiagsol.o  liop.o  my_isamax.o  occprep.o  occprobp.o  opaross.o  openexms.o  openms.o  owninv.o  photocs.o  photon3.o  plot_epsk.o  plotalpha.o  plotanf.o  plotcon.o  plotcons.o  polyfit.o  popmin_nulling.o  preline.o  prep_drlines.o  prepk.o  prep_ppp.o  pri_epsg.o  pri_epsk.o  pri_jwarn.o  readms.o  remark.o  rmodcoli.o  rsort.o  sargc.o  sargp.o  sargv.o  second.o  seqlinecl.o  set_momzero.o  setup_ff.o  sfit.o  sfitplo.o  shift.o  shortray.o  splinpo_fast.o  stamp.o  storage.o  store_ff.o  tradfun.o  vmf.o  wlevld.o  wlineld.o  wmodcoli.o  writms.o  xneffld.o 
COMOOBJECTS     =  comleveldiss.o  addhistentry.o  append_autolevels.o  bfcross.o  bnue.o  clock.o  closms.o  cmsstore.o  como.o  coop.o  count.o  datom.o  dbnuedt.o  decnot.o  decomo.o  difdtdr.o  diffus.o  fedat.o  findcharge.o  folr.o  gauntff.o  gethistentry.o  idx.o  install.o  invtri.o  isrcheq.o  jsymset.o  ksigma.o  lddecode.o  ldelem.o  ldneut.o  ldreadms.o  ldsigstore.o  ldupper.o  momo.o  occprep.o  occprobp.o  opaross.o  openms.o  photocs.o  photon3.o  plohtot.o  plotanf.o  plotanfs.o  plotcon.o  plotcons.o  plotopa.o  plotrtau1.o  popmin_nulling.o  prihtot.o  primint.o  priopa.o  readms.o  remark.o  remoco.o  sargc.o  sargp.o  sargv.o  second.o  stamp.o  storage.o  tradfun.o  wlevld.o  writms.o  xneffld.o 
EXTRAPOBJECTS   =  addhistentry.o  aitken.o append_autolevels.o  change.o  clock.o  closms.o  cmsstore.o  count.o  datom.o  decnot.o  extrap.o  fedat.o  findcharge.o  gauntff.o   idx.o  inhibit.o  isrcheq.o  jsymset.o  ng3.o  ng4.o  openms.o  pricorr.o  priex.o  readms.o  remark.o  sargc.o  sargp.o  sargv.o  second.o  stamp.o  storage.o  writms.o 
FORMALOBJECTS   = comleveldiss.o  append_autolevels.o  backjc.o  bandwidth.o  bnue.o  clock.o  closms.o  cmffeop.o  cmfset_formal.o  cmsstore.o  convolgauss_flex.o  convolopafe.o  coop.o  copy_secondmodel.o  count.o  datom.o  dbnuedt.o  decform.o  diffus.o  drtrans.o  elimin.o  equal.o  fecheck.o  fedat.o  fierfc.o  filterfunctions.o  findcharge.o  findind.o  findldr.o  folr.o  formal.o  formcmf.o  formosa.o  gauntff.o  genw0.o  gmalu.o  horner.o  idx.o  insert_line.o  install.o  inv.o  invtri.o  isamax.o  isrcheq.o  isrchfge.o  isrchfgt.o  isrchfle.o  isrchflt.o  jsymset.o  kholtsmark.o  ksigma.o  lddecode.o  ldelem.o  ldneut.o  ldreadms.o  ldupper.o  limbdark_output.o  limbdark_prep.o  linstark.o  liop.o  lipo.o  ltepop.o  macroclump.o  manipop.o  mdmv.o  mdv.o  merge_rgrid.o  moment0.o  moment1.o  moment2.o  msub.o  multiple.o  multspli.o  mvmd.o  mvv.o  my_isamax.o  newpol2.o  nowind.o  obsfram.o  occprep.o  occprobp.o  openms.o  owninv.o  phiholtsmark.o  photocs.o  photon3.o  plotanf.o  plotanfs.o  plotcon.o  plotcons.o  plot_secondmodel_grid.o  plotvdop.o  plot_windrot_grid.o  polyfit.o  popmin_nulling.o  preform.o  prepmacroclump.o  prepray.o  pridwl.o  priopal.o  pri_par.o  pripro.o  quadstark.o  read_h_starkdata.o  read_linecard_parameters.o  readms.o  remark.o  rescale_secmod.o  rotation_prep.o  sargc.o  sargp.o  sargrest.o  sargv.o  sdot.o  second.o  secondmodel_define.o  secondmodel_prep.o  set_pop_zero.o  setup.o  sfit.o  sfitplo.o  shift.o  sofbet.o  splinpo.o  splinpo_fast.o  stamp.o  starkbroad.o  starkdamp_hei.o  starkhei_tab.o  starkheii.o  starkheiiprep.o  starkhi.o  stark_hi_lemke.o  stark_hi_tremblay.o  starkholtsmark.o  starkprof.o  starkvoigt.o  storage.o  taucmu.o  tradfun.o  tradwl.o  transform_rgrid.o  traplo.o  trbk.o  vadd.o  vcse1f.o  vdop_struct.o  vmalv.o  vmf.o  voigth.o  wlevld.o  writms.o  xneffld.o  zoneint.o 
LEVELCARDSOBJECTS = levelcards.o sargv.o sargp.o idx.o
MODIFYOBJECTS   =  addhistentry.o  append_autolevels.o change.o  clock.o  closms.o  cmsstore.o  count.o  datom.o  fedat.o  findcharge.o  gethistentry.o  idx.o  inhibit.o  intepo.o  isrcheq.o  jsymset.o  modify.o  openms.o  primo.o  readms.o  remark.o  sargc.o  sargp.o  sargv.o  second.o  stamp.o  storage.o  writms.o 
MSINFOOBJECTS   =  idx.o  msinfo.o  storage.o
NEWDATOMOBJECTS =  findelement.o  idx.o  jsymset.o  newdatom.o  newdatomion.o  sargc.o  sargp.o  sargv.o 
NEWFORMAL_CARDSOBJECTS =  append_autolevels.o clock.o  closms.o  cmsstore.o  count.o  datom.o  fedat.o  findcharge.o  idx.o  install.o  isrcheq.o  jsymset.o  newformal_cards.o  openms.o  readms.o  remark.o  sargc.o  sargp.o  sargrest.o  sargv.o  storage.o 
NJNOBJECTS      =  addhistentry.o  closms.o  cmsstore.o  idx.o  jsymset.o  njn.o  openms.o  readms.o  storage.o  writms.o 
STEALOBJECTS    =  comleveldiss.o  addhistentry.o  addopa.o  adjgamma.o  adjust_lx.o  aitken.o  append_autolevels.o  backuppopnum.o  bfcross.o  bnue.o  brmv.o  brnorm2.o  brtpup.o  brvdivs.o  brvm.o  brvvdy.o  calcgammaradmean.o  calcmassfromgeff.o  calcwc.o  cbbfe.o  cbbh.o  cbbhe.o  cbbmore.o  cbbn.o  ccore.o  change.o  clock.o  closms.o  clump_struct.o  cmsstore.o  cofreq.o  colli.o  coma.o  comvelotable.o  connect_velotable.o  coop.o  coopfrq.o  count.o  datom.o  dbnuedt.o  dcoop.o  decnot.o  decste.o  decvelpar.o  delpla.o  deltagr.o  deltagrthin.o  deriv.o  dliop.o  dmopen.o  drdat.o  ensuretaumax.o  erf.o  expint1exp.o  extrap.o  fecheck.o  fedat.o  feop_steal.o  filterfunctions.o  findcharge.o  flag_zerorates.o  flgrid.o  funsch.o  gauntff.o  geomesh.o  gethistentry.o  gradiff.o  hysthdruku.o  hystruku.o  idx.o  inhibit.o  initfcorr.o  initvel.o  initvelbetapar.o  install.o  integrate.o  interpolatepopnum.o  interpolatetemp.o  inv.o  isamax.o  ismax.o  isrcheq.o  isrchfge.o  isrchfgt.o  isrchfle.o  isrchflt.o  isrchne.o  jlderiv.o  jsymset.o  kedgeld.o  ksigma.o  lcore.o  ldcoma.o  ldcrate.o  lddecode.o  ldeinst.o  ldelem.o  ldneut.o  ldreadms.o  ldsigstore.o  ldupper.o  lengthms.o  linpop.o  linsol.o  linsol_split.o  liop.o  lipo.o  load_alo.o  load_ff.o  loadwc.o  ltepop.o  mgoetz.o  mlanger.o  my_isamax.o  nextjob.o  ng3.o  ng4.o  nltepop.o  occprep.o  occprobp.o  opaross.o  openexms.o  openms.o  overlap.o  owninv.o  pgrid.o  photocs.o  photon3.o  plocc.o  plotacc.o  plotalpha.o  plotanf.o  plotanfs.o  plotapp.o  plotcon.o  plotcons.o  plotdep.o  plotflu.o  plotgamma.o  plotgradi.o  plothsum.o  plotjline.o  plotjnue.o  plotpop.o  plotsigmafe.o  plott.o  plotunlu.o  plotv.o  plotvgrad.o  popzero.o  preline.o  prep_drlines.o  prepkubat.o  preplotapp.o  pri1rat.o  pricc.o  pricolr.o  pricomp.o  pricorr.o  pridat.o  priex.o  priexpo.o  priflux.o  prigahist.o  prihist.o  prijost.o  prilc.o  primat.o  primod.o  printmodelsummary.o  print_veloinfo.o  print_xrayinfo.o  pripop.o  prirat.o  pritau.o  priunlu.o  radio.o  radnet.o  readms.o  redcor.o  regridoldpop.o  regula.o  remark.o  remarkf.o  remost.o  rgrid.o  rsort.o  sargc.o  sargp.o  sargv.o  sdot.o  second.o  seqlinecl.o  setxjc.o  setxjfine.o  setxjl.o  setxjlalo.o  shift.o  shiftreal.o  shiftstring.o  smach.o  splinpo.o  splinpox.o  stamp.o  steal.o  sthist.o  storage.o  tauscal.o  tcolor.o  tdiffus.o  tempcorr.o  tempcorr_expdamp.o  tempcorr_fluxerr.o  tradfun.o  trbk.o  velobeta.o  velthin.o  vmf.o  vsub.o  wlevld.o  writms.o  wrvel.o  xextinc.o  xneffld.o  xrudi.o  zanstra.o 
WRCONTOBJECTS   =  comleveldiss.o  addhistentry.o  append_autolevels.o  bnue.o  clock.o  closms.o  cmsstore.o  coop.o  count.o  datom.o  dbnuedt.o  decon.o  delpla.o  difdtdr.o  diffus.o  elimin.o  equal.o  fedat.o  filterfunctions.o  findcharge.o  gauntff.o  gethistentry.o  horner.o  idx.o  install.o  inv.o  isamax.o  isrcheq.o  jsymset.o  ksigma.o  lddecode.o  ldelem.o  ldneut.o  ldreadms.o  ldupper.o  lipo.o  mdmv.o  mdv.o  moment0.o  moment1.o  moment2.o  msub.o  mvmd.o  mvv.o  my_isamax.o  occprep.o  occprobp.o  opaross.o  openms.o  openmsr.o  owninv.o  photocs.o  photon3.o  plotanf.o  plotcon.o  plotcons.o  polyfit.o  popmin_nulling.o  pricolr.o  priflux.o  priint.o  prijost.o  priopa.o  readms.o  regula.o  remark.o  rmodcon.o  sargc.o  sargp.o  sargv.o  second.o  setup.o  sfit.o  sfitplo.o  splinpo.o  stamp.o  storage.o  tcolor.o  tradfun.o  trbk.o  tremain.o  vadd.o  vmf.o  wlevld.o  wrcont.o  writms.o  xextinc.o  xneffld.o  xrudi.o  zanstra.o 
WRSTARTOBJECTS  =  comleveldiss.o  addhistentry.o  append_autolevels.o  bfcross.o  bnue.o  clock.o  closms.o  clump_struct.o  cmsstore.o  comvelotable.o  connect_velotable.o  coop.o  coopfrq.o  count.o  datom.o  dbnuedt.o  decfreq.o  decstar.o  decvelpar.o  deltagr.o  deltagrthin.o  dtdr.o  fedat.o  fgrid.o  findcharge.o  gauntff.o  geomesh.o  gradiff.o  grey.o  hysthdruku.o  hystruku.o  idx.o  initvel.o  initvelbetapar.o  install.o  isrcheq.o  isrchflt.o  isrchfgt.o  isrchne.o  jstart.o  jsymset.o  ksigma.o  lddecode.o  ldelem.o  ldneut.o  ldreadms.o  ldsigstore.o  ldupper.o  ldwritems.o  lipo.o  lowercase.o  ltepop.o  mgoetz.o  mlanger.o  my_clock.o  my_date.o  occprep.o  occprobp.o  opagrey.o  opaross.o  openms.o  pgrid.o  photocs.o  photon3.o  plotanf.o  plotanfs.o  plotcon.o  plotcons.o  plotgradi.o  plotv.o  plotvgrad.o  prep_drlines.o  prep_gammarad.o  pricomp.o  primod.o  print_veloinfo.o  priparam.o  prixdat.o  readms.o  readoldt.o  regula.o  remark.o  rgrid.o  ruku.o  sargc.o  sargp.o  sargv.o  second.o  sequin.o  shiftreal.o  shiftstring.o  splinpo.o  splinpox.o  stamp.o  storage.o  tabread.o  tauscal.o  trbk.o  velobeta.o  velthin.o  wlevld.o  writms.o  wrstart.o  wrvel.o  xneffld.o 
LAPACKOBJECTS   =  dgemm.o dgetf2.o dgetrf.o dgetri.o dlaswp.o dswap.o dtrsm.o ilaenv.o lsame.o xerbla.o dlamch.o idamax.o dscal.o dger.o dgemv.o ieeeck.o iparmq.o dtrtri.o dtrti2.o dtrmm.o dtrmv.o

ADAPTERSOURCES  =  $(patsubst %.o, %.f,$(ADAPTEROBJECTS))
COLISOURCES     =  $(patsubst %.o, %.f,$(COLIOBJECTS))
COMOSOURCES     =  $(patsubst %.o, %.f,$(COMOOBJECTS))
EXTRAPSOURCES   =  $(patsubst %.o, %.f,$(EXTRAPOBJECTS))
FORMALSOURCES   =  $(patsubst %.o, %.f,$(FORMALOBJECTS))
LEVELCARDSSOURCES   =  $(patsubst %.o, %.f,$(LEVELCARDSOBJECTS))
MODIFYSOURCES   =  $(patsubst %.o, %.f,$(MODIFYOBJECTS))
MSINFOSOURCES   =  $(patsubst %.o, %.f,$(MSINFOOBJECTS))
NEWDATOMSOURCES =  $(patsubst %.o, %.f,$(NEWDATOMOBJECTS))
NEWFORMAL_CARDSSOURCES   =  $(patsubst %.o, %.f,$(NEWFORMAL_CARDSOBJECTS))
NJNSOURCES      =  $(patsubst %.o, %.f,$(NJNOBJECTS))
STEALSOURCES    =  $(patsubst %.o, %.f,$(STEALOBJECTS))
WRCONTSOURCES   =  $(patsubst %.o, %.f,$(WRCONTOBJECTS))
WRSTARTSOURCES  =  $(patsubst %.o, %.f,$(WRSTARTOBJECTS))
LAPACKSOURCES   =  $(patsubst %.o, %.f,$(LAPACKOBJECTS))

# PROGRAMS = adapter.exe coli.exe como.exe extrap.exe formal.exe modify.exe msinfo.exe newdatom.exe newformal_cards.exe njn.exe steal.exe wrcont.exe wrstart.exe
PROGRAMS = adapter.exe coli.exe como.exe extrap.exe formal.exe levelcards.exe modify.exe msinfo.exe newdatom.exe newformal_cards.exe njn.exe steal.exe wrcont.exe wrstart.exe
# PROGRAMS_OPT = adapter.exe.opt coli.exe.opt como.exe.opt extrap.exe.opt formal.exe.opt modify.exe.opt msinfo.exe.opt newdatom.exe.opt newformal_cards.exe.opt njn.exe.opt steal.exe.opt wrcont.exe.opt wrstart.exe.opt
PROGRAMS_OPT = adapter.exe.opt coli.exe.opt como.exe.opt extrap.exe.opt formal.exe.opt levelcards.exe.opt modify.exe.opt msinfo.exe.opt newdatom.exe.opt newformal_cards.exe.opt njn.exe.opt steal.exe.opt wrcont.exe.opt wrstart.exe.opt

PROGRAMS_dim    = adapter.exe coli.exe como.exe extrap.exe formal.exe steal.exe wrcont.exe wrstart.exe
PROGRAMS_iff    = steal.exe coli.exe
INDEXMAX_std    = 1E7
INDEXMAX_vd20   = 4E7
INDEXMAX_xxl    = 1E8
NFEREADMAX_std  = 3E5
NFEREADMAX_vd20 = 5E5
NFEREADMAX_xxl  = 6E5
IFF_MAX_std     = 80000
IFF_MAX_std     = 200000
IFF_MAX_std     = 300000



.PHONY : all all_exe all_opt clean install uninstall
.INTERMEDIATE : %.for

define newline


endef

all : all_exe all_opt
all_exe : $(PROGRAMS)
all_opt : $(PROGRAMS_OPT)

adapter.exe :             $(ADAPTEROBJECTS)
adapter.exe.opt :         $(ADAPTERSOURCES)

coli.exe :                $(COLIOBJECTS) 
coli.exe.opt :            $(COLISOURCES) 

como.exe :                $(COMOOBJECTS) 
como.exe.opt :            $(COMOSOURCES) 

extrap.exe :              $(EXTRAPOBJECTS)
extrap.exe.opt :          $(EXTRAPSOURCES) 

formal.exe :              $(FORMALOBJECTS) 
formal.exe.opt :          $(FORMALSOURCES) 

levelcards.exe :          $(LEVELCARDSOBJECTS) 
levelcards.exe.opt :      $(LEVELCARDSSOURCES) 

modify.exe :              $(MODIFYOBJECTS) 
modify.exe.opt :          $(MODIFYSOURCES) 

msinfo.exe :              $(MSINFOOBJECTS) 
msinfo.exe.opt :          $(MSINFOSOURCES) 

newdatom.exe :            $(NEWDATOMOBJECTS) 
newdatom.exe.opt :        $(NEWDATOMSOURCES) 

newformal_cards.exe :     $(NEWFORMAL_CARDSOBJECTS) 
newformal_cards.exe.opt : $(NEWFORMAL_CARDSSOURCES) 

njn.exe :                 $(NJNOBJECTS) 
njn.exe.opt :             $(NJNSOURCES) 

steal.exe :               $(STEALOBJECTS)
steal.exe.opt :           $(STEALSOURCES) 

wrcont.exe :              $(WRCONTOBJECTS)
wrcont.exe.opt :          $(WRCONTSOURCES) 

wrstart.exe :             $(WRSTARTOBJECTS) 
wrstart.exe.opt :         $(WRSTARTSOURCES)

%.exe: 
	make -B main$(patsubst %.exe,%,$(@)).for
	$(FC) -o $(@) $(FFLAGS) $(LINKER_OPTIONS) $(LINKER_DYNAMIC) $(^) main$(patsubst %.exe,%,$(@)).for 

%.exe.opt : 
	make -B main$(patsubst %.exe.opt,%,$(@)).for
	cat main$(patsubst %.exe.opt,%,$(@)).for $(^) >> all.for
	mv all.for main$(patsubst %.exe.opt,%,$(@)).for
	$(FC) -o $(@) $(FFLAGS_OPT) $(LINKER_OPTIONS) $(LINKER_DYNAMIC) main$(patsubst %.exe.opt,%,$(@)).for


# for each program a file main${progam}.for is required in which ${progam}.f is called;
# the creation of the .for file is enforced whenever a program must be re-made
%.for :
	@printf "      PROGRAM MAIN$(patsubst main%.for,%,$(@)) \n"                > main$(patsubst main%.for,%,$(@)).for
	@printf "C***  Provide Link data for possible use in the programm\n"      >> main$(patsubst main%.for,%,$(@)).for
	@printf "      CHARACTER LINK_DATE*30, LINK_USER*10, LINK_HOST*60\n"      >> main$(patsubst main%.for,%,$(@)).for
	@printf "      COMMON / COM_LINKINFO / LINK_DATE, LINK_USER, LINK_HOST\n" >> main$(patsubst main%.for,%,$(@)).for
	@printf "      LINK_DATE = '$(linkdate)'\n"                               >> main$(patsubst main%.for,%,$(@)).for
	@printf "      LINK_USER = '$(linkuser)'\n"                               >> main$(patsubst main%.for,%,$(@)).for
	@printf "      LINK_HOST = '$(linkhost)'\n"                               >> main$(patsubst main%.for,%,$(@)).for
	@printf "                               \n"                               >> main$(patsubst main%.for,%,$(@)).for
	@printf "      CALL $(patsubst main%.for,%,$(@)) \n"                      >> main$(patsubst main%.for,%,$(@)).for
	@printf "      END\n"                                                     >> main$(patsubst main%.for,%,$(@)).for


.f.o :
	$(FC) $(FFLAGS) -c $?

install : $(PROGRAMS_OPT)
	mkdir -p $(INSTALLDIR)
	$(foreach program, $(^), @cp -v $(program) $(INSTALLDIR)/$(program) $(newline) )

uninstall :
	rm -rf $(INSTALLDIR)

clean :
	rm -f *.o
	rm -f *.for
	rm -f *.exe
	rm -f *.exe.opt

clean_exe :
	rm -f *.for
	rm -f *.exe
	rm -f *.exe.opt
