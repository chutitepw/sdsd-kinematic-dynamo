FCOMP    = gfortran
OPTS     = -c -O3
#OPTS     = -c -O0 -g -traceback -fpe:0 -check all -fpstkchk

SWP	= swplist
LINKOPTS = -O3 -o
OBJS = setup.o main.o read_input.o connectivity.o \
	coor_transform.o create_init_hex.o getedges.o \
	MapBasefunc.o refine.o transfinite_mapping.o \
	write_data.o
	
sd3dhexa:$(OBJS)
	$(FCOMP) $(LINKOPTS) ./rundir/cubed_sphere $(OBJS)

clean:
	 rm  *.o *.mod
#	$(RM) $(EXEC) $(OBJS)

.SUFFIXES:
.SUFFIXES: .o .F .c .f .swp .f90

.F.o:
	$(FCOMP) $(OPTS) $(DEFINES) $<

.f.o:
	$(FCOMP)  $(OPTS) $(DEFINES) $<

.f90.o:
	$(FCOMP)  $(OPTS) $(DEFINES) $<

.F.swp:
	$(SWP) -c $(FFLAGS) $(QV_OPT) $(DEFINES) -WK,-cmp=$*.m $<

.f.swp:
	$(SWP) -c $(FFLAGS) $(QV_OPT) $(DEFINES) -WK,-cmp=$*.m $<

.c.swp:
	$(SWP) -c $(CFLAGS) $(QV_OPT) $(DEFINES) $<
