#!/usr/bin/env bash
# Example launcher for reorder_oasis on Levante.
#
# Adapt 5120 -> 4096 OASIS coupling files for the DARS2 mesh.
# Reads:
#   /work/ab0246/a270092/input/fesom2/dars2/dist_5120/rpart.out
#   /work/ab0246/a270092/input/fesom2/dars2/dist_4096/rpart.out
#   /work/ab0246/a270092/input/oasis/cy48r1/TCO319-DARS2/5120/*
# Writes:
#   /work/ab0246/a270092/input/oasis/cy48r1/TCO319-DARS2/4096/*

set -euo pipefail

module purge
module load intel-oneapi-compilers/2023.2.1-gcc-11.2.0
module load intel-oneapi-mpi/2021.5.0-intel-2021.5.0
module load netcdf-fortran/4.5.3-intel-oneapi-mpi-2021.5.0-intel-2021.5.0

DIST_OLD=/work/ab0246/a270092/input/fesom2/dars2/dist_5120
DIST_NEW=/work/ab0246/a270092/input/fesom2/dars2/dist_4096
OASIS_IN=/work/ab0246/a270092/input/oasis/cy48r1/TCO319-DARS2/5120
OASIS_OUT=/work/ab0246/a270092/input/oasis/cy48r1/TCO319-DARS2/4096

# 5 MPI ranks (one per rmp file is plenty; rst/vegin are small) x 8 OMP threads.
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-8}
NPROCS=${NPROCS:-5}

cd "$(dirname "$0")"
make -s

mpiexec -n "$NPROCS" ./reorder_oasis "$DIST_OLD" "$DIST_NEW" "$OASIS_IN" "$OASIS_OUT"
