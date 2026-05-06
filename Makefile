# Build reorder_oasis on Levante.
#
# Modules expected to be loaded before "make":
#   module load intel-oneapi-compilers/2023.2.1-gcc-11.2.0
#   module load intel-oneapi-mpi/2021.5.0-intel-2021.5.0
#   module load netcdf-fortran/4.5.3-intel-oneapi-mpi-2021.5.0-intel-2021.5.0
#
# (Equivalent stacks with gcc/openmpi work too; just adjust FC/MPIFC.)

FC      = mpiifort
FFLAGS  = -O2 -qopenmp -fpp -g -traceback -heap-arrays 64

NF_INC     := $(shell nf-config --fflags)
NF_LIB     := $(shell nf-config --flibs)
NF_PREFIX  := $(shell nf-config --prefix)
# Bake an rpath so the binary works without LD_LIBRARY_PATH set at runtime
# (the Levante netcdf-fortran modules do not modify LD_LIBRARY_PATH).
NF_RPATH   := -Wl,-rpath,$(NF_PREFIX)/lib

EXE = reorder_oasis

all: $(EXE)

$(EXE): reorder_oasis.F90
	$(FC) $(FFLAGS) $(NF_INC) -o $@ $< $(NF_LIB) $(NF_RPATH)

clean:
	rm -f $(EXE) *.o *.mod

.PHONY: all clean
