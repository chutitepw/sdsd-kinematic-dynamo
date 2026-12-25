FCOMP = mpif90

## debug
#OPTS     = -c -O0 -g -traceback -fpe:0 -check all -fpstkchk
##

## MPI
OPTS   = -c -O3
LINKOPTS = -O3 -o
#### debugging flags for gfortran
# OPTS    = -c -O0 -g -fbounds-check
# LINKOPTS = -O0 -g -fbounds-check -o
#### debugging flags for nvfortran
# OPTS = -c -O0 -g -Mbounds
# LINKOPTS = -O0 -g -Mbounds -o
##

## GPU
# OPTS     = -c -O3 -acc
# LINKOPTS = -acc -O3 -o
##

## GPU on NASA
#MPTINCL = /nasa/hpe/mpt/2.28_25Apr23_rhel87/include/
#PROCTYPE = skylake-64
#GPUTYPE = cc70
#OPTIMIZE = -O3

#MPTINCL = /nasa/hpe/mpt/2.30_rhel88/include/
#PROCTYPE = zen3
#GPUTYPE = cc80
#OPTIMIZE = -Ofast

#MPTINCL = /nasa/hpe/mpt/2.30_rhel88/include/
#PROCTYPE = px
#GPUTYPE = cc90
#OPTIMIZE = -Ofast

#MPTINCL = $(shell mpifort --showme:incdirs)
PROCTYPE = px
GPUTYPE = cc90
OPTIMIZE = -O3

#FCOMP = nvfortran
#OPTS = -c -I$(MPTINCL) $(OPTIMIZE) -tp=$(PROCTYPE) -acc=gpu -gpu=$(GPUTYPE) -lmpi
#LINKOPTS = -I$(MPTINCL) $(OPTIMIZE) -tp=$(PROCTYPE) -acc=gpu -gpu=$(GPUTYPE) -lmpi -o

FCOMP = /opt/nvidia/hpc_sdk/Linux_x86_64/26.11/comm_libs/mpi/bin/mpifort
OPTS = -c $(OPTIMIZE) -tp=$(PROCTYPE) -acc=gpu -gpu=$(GPUTYPE) 
LINKOPTS = $(OPTIMIZE) -tp=$(PROCTYPE) -acc=gpu -gpu=$(GPUTYPE) -o


#FCOMP = mpif90
#OPTS = -c $(OPTIMIZE) -tp=$(PROCTYPE) -acc=gpu -gpu=$(GPUTYPE)
#LINKOPTS = $(OPTIMIZE) -tp=$(PROCTYPE) -acc=gpu -gpu=$(GPUTYPE) -o


#### CPU build with gfortran + MPI (used to verify the FR-BR2 / implicit code)
#FCOMP = mpif90
#OPTS = -c -O2 -ffree-line-length-none -fallow-argument-mismatch
#LINKOPTS = -O2 -o

SETUPOPTS = $(OPTS)

SWP	= swplist
OBJS = setup3d.o main.o readinput.o readGRIDinfo.o \
	connectivity.o connect_bdry.o map_proc_match.o \
	getIVCELL_proc.o map_interior_interface.o \
	getedges.o init_setup.o map_der_basefunc.o \
	calcjacob.o setinitialcond.o tecplotter3d.o \
	tecplotter3dsetup.o tecplot1.o getfluxes.o \
	compflux.o interfaceflux_all.o procintflux_all.o \
	bcflux_e.o bcvisflux_e.o nablaQsp.o compresid.o \
	iterations.o write_data.o read_data_restart.o \
	transfinite_mapping.o calcjacob_transfinite.o gauss_integration.o \
	perturbation_placement.o perturb_flow.o prescribed_flow_karak2017.o \
	fr_setup.o fr_resid.o fr_divclean.o implicit.o fr_selftest.o bc_check.o

### Possible source files that may be used again in the future
#	prescribed_flow_miesch2016.o prescribed_flow_yeates2013.o \
#	prescribed_flow_karak2016.o prescribed_flow_karak2017.o
#	prescribed_flow_kumar2019.o

#   ssSolve.o diffusive_divB.o divBf_average.o

sdsd:$(OBJS)
	$(FCOMP) $(LINKOPTS) ./rundir/sdsd $(OBJS)

clean:
	 rm  *.o *.mod

.SUFFIXES: .o .F .c .f .swp .f90 .F90

setup3d.o: setup3d.F90
	$(FCOMP)  $(SETUPOPTS) $(DEFINES) setup3d.F90 -o setup3d.o

# every object uses the setup3d module; the FR face loops include fr_trace.inc
$(filter-out setup3d.o,$(OBJS)): setup3d.o
fr_resid.o: fr_trace.inc

.F.o:
	$(FCOMP) $(OPTS) $(DEFINES) $<

.f.o:
	$(FCOMP)  $(OPTS) $(DEFINES) $<

.f90.o:
	$(FCOMP)  $(OPTS) $(DEFINES) $<

.F90.o:
	$(FCOMP)  $(OPTS) $(DEFINES) $<

.F.swp:
	$(SWP) -c $(FFLAGS) $(QV_OPT) $(DEFINES) -WK,-cmp=$*.m $<

.f.swp:
	$(SWP) -c $(FFLAGS) $(QV_OPT) $(DEFINES) -WK,-cmp=$*.m $<

.c.swp:
	$(SWP) -c $(CFLAGS) $(QV_OPT) $(DEFINES) $<
