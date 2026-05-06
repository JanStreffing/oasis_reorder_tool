#!/bin/bash
#SBATCH --job-name=oasis_reorder
#SBATCH --partition=shared
#SBATCH --account=ab0246
#SBATCH --time=00:30:00
#SBATCH --nodes=1
#SBATCH --ntasks=5
#SBATCH --cpus-per-task=8
#SBATCH --mem=120G
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
#SBATCH --chdir=/work/ab0246/a270092/input/oasis/cy48r1/reorder_tool

set -euo pipefail

module purge
module load intel-oneapi-compilers/2023.2.1-gcc-11.2.0
module load intel-oneapi-mpi/2021.5.0-intel-2021.5.0
module load netcdf-fortran/4.5.3-intel-oneapi-mpi-2021.5.0-intel-2021.5.0

DIST_OLD=/work/ab0246/a270092/input/fesom2/dars2/dist_5120
DIST_NEW=/work/ab0246/a270092/input/fesom2/dars2/dist_2560
OASIS_IN=/work/ab0246/a270092/input/oasis/cy48r1/TCO319-DARS2/5120
OASIS_OUT=/work/ab0246/a270092/input/oasis/cy48r1/TCO319-DARS2/2560

# Cap OMP threads — Slurm on the shared partition tends to over-allocate
# cpus-per-task, and 5 x 27 oversubscribes a Levante node.
export OMP_NUM_THREADS=8
export OMP_PROC_BIND=close
export OMP_PLACES=cores

ulimit -s unlimited
ulimit -a 2>&1 | head -8

echo "=== reorder_oasis ${SLURM_JOB_ID} ==="
echo "host:           $(hostname)"
echo "pwd:            $(pwd)"
echo "ranks:          ${SLURM_NTASKS}"
echo "threads/rank:   ${OMP_NUM_THREADS}"
echo "binary exists:  $(ls -la ./reorder_oasis 2>&1)"
echo "DIST_OLD:       ${DIST_OLD}"
echo "DIST_NEW:       ${DIST_NEW}"
echo "OASIS_IN:       ${OASIS_IN}"
echo "OASIS_OUT:      ${OASIS_OUT}"
echo

# Tell Intel MPI to use srun's PMI server (default would be Hydra's own).
export I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so

# Use srun's pmi2 plugin — Levante also offers pmix(_v3,_v5), but Intel MPI
# 2021.5 here only speaks PMI2 cleanly to srun.
srun --mpi=pmi2 ./reorder_oasis "${DIST_OLD}" "${DIST_NEW}" "${OASIS_IN}" "${OASIS_OUT}"

echo
echo "=== output ==="
ls -la "${OASIS_OUT}/"
