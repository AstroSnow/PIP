TARGET = a.out
OBJECTS = rand_compat.o Util_rot.o BMP_rot.o Matrix_rot.o \
	Globalvar.o NEI_elements.o Parameters.o MPI_rot.o Boundary_rot.o Scheme_rot.o \
	Res_rot.o Gra_rot.o PIP_rot.o NEI_rot.o TS_rot.o HC_rot.o Visc_rot.o\
	IOT_rot.o IO_rot.o   \
	HLL_rot.o Model_rot.o \
	Solver_rot.o\
	set_coordinate_NUG.o set_fold_grid.o \
	linear_wave.o  \
	shock_tube.o explosion.o currentsheet.o KH.o RT.o\
	Orszag_Tang.o FieldLoop.o ambipolar.o PNcoupling.o\
	HCtest.o HCtest_Tonly.o Flare.o Coalescence.o Sedov.o tearing.o \
	NUwave.o Reconnection.o BMP_density.o blob.o field_diffusion.o\
	CS_collapse.o asym_currentsheet.o CSC.o\
	Alfven_Damping.o cnd_tube.o shock_tube_ion.o\
	MRI.o disk_flare.o mass_load_prom.o KHnlev.o KHtube.o\
	Initial_rot.o  main.o relax_prom.o relax_prom2.o procedures.o hsstatic.o\
	resonator.o ionrectest.o  Complete_spectrum.o shock_tube_stab.o shock_tube_stab2.o \
	shock_tube_stab3.o shock_tube_photon.o kink_wave.o RMI.o kink_instability.o jetcrosssection.o HC_tests.o tracer_adv.o nei_relax.o nei_wave.o nei_cond.o nei_atmos.o hc_sine.o nei_tscan.o sprec_nei.o nei_pulse.o smooth_adv.o riemann1d.o khi_lecoanet.o
MOD_FILES = rand_compat.mod util_rot.mod globalvar.mod parameters.mod \
	scheme_rot.mod hc_rot.mod \
	res_rot.mod gra_rot.mod pip_rot.mod nei_rot.mod nei_elements.mod visc_rot.mod\
	mpi_rot.mod io_rot.mod \
	hll_rot.mod model_rot.mod  \
	boundary_rot.mod solver_rot.mod matrix_rot.mod initial_rot.mod  procedures.mod

#FC = gfortran
FC = h5pfc
#FC = mpif90-mpich-mp -O2
#FC = mpif90-mpich-mp


FFLAGS = -O2
#FFLAGS = 
LDFLAGS =
LIB_DIR=.
#DEBUG = -g -pg
DEBUG= -ffpe-trap=invalid,zero,overflow -fbacktrace -fbounds-check -g
#DEBUG= -ffpe-trap=invalid,overflow -fbacktrace -fbounds-check -g
#DEBUG= -fbacktrace -fbounds-check -g
#DEBUG= -fbacktrace -g
#DEBUG=  -fallow-argument-mismatch -ffpe-trap=invalid,zero,overflow -fbacktrace -fbounds-check -g
# Production build: make OPT=1 (no bounds checking, -O3 -march=native; floating-point traps kept).
# About 10% faster than the default (checking) build; build on the machine that runs it (-march=native).
ifeq ($(OPT),1)
FFLAGS = -O3 -march=native
DEBUG = -ffpe-trap=invalid,zero,overflow -fbacktrace -g
endif

.SUFFIXES : .o .f90
.f90.o:
	${FC} ${FFLAGS} ${DEBUG} -c $<


${TARGET} : ${OBJECTS}
	${FC} ${DEBUG} -L$(LIB_DIR) ${LDFLAGS} -o $@ ${OBJECTS}
#	rm ${OBJECTS} ${MOD_FILES}
clean:
	rm ${TARGET} ${OBJECTS} ${MOD_FILES}

datatidy:
	rm Data/*

print_vars:
	@echo "FC='${FC}'"
