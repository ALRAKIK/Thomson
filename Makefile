# ------------------------------------------------------------------ #
#  Thomson : make Thomson   (optimised, OpenMP)                       #
#            make Thomson_d (debug: bounds checks, no optimisation)   #
#  threads : export OMP_NUM_THREADS=8   (default: all cores)          #
# ------------------------------------------------------------------ #

FC   = gfortran
LIBS = -llapack -lblas
BIN  = Thomson

# module files first: gcd_distance -> thomson_energy -> thomson_symmetry -> program
SRC  = src/Clifford_distance.f90 src/Energy.f90 src/Symmetry.f90 src/utilites.f90 src/Thomson.f90

FFLAGS  = -O3 -mcpu=native -funroll-loops -fopenmp -cpp \
          -Wall -Wno-unused -Wno-unused-dummy-argument -fallow-argument-mismatch

FFLAGS_D = -O0 -g -fopenmp -cpp -fcheck=all -fbacktrace -Wall -Wno-unused \
           -Wno-unused-dummy-argument -fallow-argument-mismatch

help:
	@echo " -----------------------------------------"
	@echo "  make Thomson    | optimised + OpenMP"
	@echo "  make Thomson_d  | debug build"
	@echo "  make clean"
	@echo " -----------------------------------------"

Thomson: $(SRC)
	$(FC) $(FFLAGS) $(SRC) -o $(BIN) $(LIBS)
	@rm -f *.mod

Thomson_d: $(SRC)
	$(FC) $(FFLAGS_D) $(SRC) -o $(BIN) $(LIBS)
	@rm -f *.mod

clean:
	$(RM) $(BIN) *.mod animation.mp4 data.out figure.png test fort.4 fort.3 energy.dat data_frame.dat

.PHONY: help clean Thomson Thomson_d
