FCOMP = nvfortran

## debug
#OPTS     = -c -O0 -g -traceback -fpe:0 -check all -fpstkchk
##

## MPI
# OPTS   = -c -O3 -ffree-line-length-none
# LINKOPTS = -O3 -ffree-line-length-none -o
#
# OPTS   = -c -O0 -g -ffree-line-length-none
# LINKOPTS = -O0 -g -ffree-line-length-none -o
#
OPTS   = -c -Ofast
LINKOPTS = -Ofast -o
#
#OPTS    = -c -O0 -g -Mbounds
#LINKOPTS = -O0 -g -Mbounds -o
##

## GPU
# OPTS     = -c -O3 -acc
# LINKOPTS = -acc -O3 -o
##


PROCTYPE = skylake-64
OPTIMIZE = -Ofast

#PROCTYPE = zen3
#OPTIMIZE = -Ofast

#PROCTYPE = px
#OPTIMIZE = -Ofast

FCOMP = nvfortran
OPTS = -c $(OPTIMIZE) -tp=$(PROCTYPE) -noacc
LINKOPTS = $(OPTIMIZE) -tp=$(PROCTYPE) -noacc -o

SWP	= swplist
OBJS = Toolbox_Tecplot.o postProcess.o

.PHONY: clean set all

all: set postProcess

postProcess: $(OBJS)
	$(FCOMP) $(LINKOPTS) ./../rundir/postProcess-sky_ele-currentHelicity.exe $(OBJS)


# postProcess: $(OBJS)
# 	$(FCOMP) $(LINKOPTS) ./../rundir/postProcess.exe $(OBJS)

clean:
	 rm  *.o *.mod

set:
	export FORTRANOPT=vaxio

.SUFFIXES: .o .F .c .f .swp .f90 .F90

.F.o:
	$(FCOMP) $(OPTS) $(DEFINES) $<

.f.o:
	$(FCOMP) $(OPTS) $(DEFINES) $<

.f90.o:
	$(FCOMP) $(OPTS) $(DEFINES) $<

.F90.o:
	$(FCOMP) $(OPTS) $(DEFINES) $<

.F.swp:
	$(SWP) -c $(FFLAGS) $(QV_OPT) $(DEFINES) -WK,-cmp=$*.m $<

.f.swp:
	$(SWP) -c $(FFLAGS) $(QV_OPT) $(DEFINES) -WK,-cmp=$*.m $<

.c.swp:
	$(SWP) -c $(CFLAGS) $(QV_OPT) $(DEFINES) $<
