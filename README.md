# reorder_oasis

Take an OASIS coupling directory (`rmp_*.nc`, `rstos.nc`, ...) whose FESOM-side
data is laid out in PE-contiguous order for one FESOM partition (e.g. 5120
ranks) and rewrite it for a different partition (e.g. 4096 or 2560 ranks).

## What it does

For each natural global FESOM node n, both `dist_OLD/rpart.out` and
`dist_NEW/rpart.out` give its position in their respective PE-contiguous
file orderings. Compose old⁻¹ ∘ new to get a permutation, then for each
NetCDF variable in each file:

- **`src_address` / `dst_address` (rmp files)** — if the matching
  `*_grid_size == nod2D`, replace each integer value `v -> remap(v)`
  (1-based).
- **Any other variable with a dim of size `nod2D`** — read, permute along
  that dim, write back. Handles 1D and 2D vars.
- **Everything else** — plain `cp`.

Files outside the hard-coded list (rmp_*, rstos*, rstas*, vegin) are not
touched. Files in the list that don't exist in the input dir are silently
skipped.

## Files in this directory

| File | What |
|---|---|
| `reorder_oasis.F90` | Single-source MPI + OpenMP Fortran program |
| `Makefile` | Builds with Intel + Intel-MPI + NetCDF-Fortran 4.5.3, rpath baked in |
| `submit.sh` | SLURM batch script (5 ranks x 8 OMP threads on `shared`) |
| `run.sh` | Same launch logic for an interactive shell |
| `reorder_oasis` | Pre-built binary |

## Build

Loaded modules:

```
module load intel-oneapi-compilers/2023.2.1-gcc-11.2.0
module load intel-oneapi-mpi/2021.5.0-intel-2021.5.0
module load netcdf-fortran/4.5.3-intel-oneapi-mpi-2021.5.0-intel-2021.5.0
make
```

The Makefile uses `nf-config` for include/lib paths and bakes the NetCDF
library path as an `rpath`, so the binary runs without `LD_LIBRARY_PATH`.

## Run on Levante (SLURM)

Edit the four paths at the top of `submit.sh`:

```bash
DIST_OLD=/work/ab0246/a270092/input/fesom2/dars2/dist_5120
DIST_NEW=/work/ab0246/a270092/input/fesom2/dars2/dist_NNNN
OASIS_IN=/work/ab0246/a270092/input/oasis/cy48r1/TCO319-DARS2/5120
OASIS_OUT=/work/ab0246/a270092/input/oasis/cy48r1/TCO319-DARS2/NNNN
```

then `sbatch submit.sh`. Wall time for the dars2 mesh (3.1 M nodes,
~5 GB total NetCDF) is ~5–10 s.

## Levante-specific gotchas

These are baked into `submit.sh` / `Makefile`; flagged here in case you
hit similar issues elsewhere:

1. **`srun` cwd**: `srun ./binary` execs from `/var/spool/slurmd/jobNNN/`.
   Solved with `#SBATCH --chdir=...`.
2. **MPI launcher**: Levante's `MpiDefault=pmix_v3` doesn't pair with the
   Intel-MPI 2021.5 build here — ranks come up as rank-0-of-1, which then
   segfault in UCX. Use `srun --mpi=pmi2` and
   `export I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so`.
3. **Stack overflow inside `nf90_get_var`**: NetCDF-Fortran was being fed
   compiler-generated stack temporaries that overflowed for 3.1 M-element
   arrays. Build with `-heap-arrays 64` and run with `ulimit -s unlimited`.

## Verification

The output cannot be byte-compared against an independently-generated
target, because reorder vs. fresh-SCRIP-run produce different file metadata
and different floating-point rounding. The right test is:

> Every variable in the output must contain exactly the same set of values
> as the input — just permuted.

Sorted-hash check (Python + `netCDF4`):

```python
import numpy as np, hashlib
from netCDF4 import Dataset
def vh(ds, vn):
    a = np.asarray(ds.variables[vn][...]).ravel()
    return hashlib.sha256(np.sort(a).tobytes()).hexdigest()[:16]
a, b = Dataset(IN), Dataset(OUT)
for vn in sorted(set(a.variables) & set(b.variables)):
    print(vn, vh(a, vn) == vh(b, vn))
```

For the dars2 mesh this gives 7/7 on `rstos.nc` and 19/19 on
`rmp_A320_to_feom_BICUBIC.nc`.

## Background

- FESOM `rpart.out` format: `fesom-2.7/src/oce_local.F90` ~lines 295–328.
- FESOM-OASIS partition definition (Apple, offset = sum of preceding
  ranks' `myDim_nod2D`): `cpl_driver.F90` ~lines 520–531.
- `myList_nod2D` built in natural-global order:
  `gen_comm.F90` ~lines 40–46.
