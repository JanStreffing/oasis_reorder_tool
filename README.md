# reorder_oasis

Take an OASIS coupling directory (`rmp_*.nc`, `rstos.nc`, ...) whose FESOM-side
data is laid out in PE-contiguous order for one FESOM partition (e.g. 5120
ranks) and rewrite it for a different partition (e.g. 4096 or 2560 ranks).

## What it does

For each natural global FESOM node n, both `dist_OLD/rpart.out` and
`dist_NEW/rpart.out` give its position in their respective PE-contiguous
file orderings. Compose new ∘ old⁻¹ to get a permutation, then for each
NetCDF variable in each file:

- **`src_address` / `dst_address` (rmp files)** — if the matching
  `*_grid_size == nod2D`, replace each integer value `v -> remap(v)`
  (1-based).
- **Any other variable with a dim of size `nod2D`** — read, permute along
  that dim, write back. 1D and 2D only: a >2D variable logs a WARNING and
  is passed through unpermuted, and the run still exits 0.
- **Every other variable** — left exactly as the `cp` left it.

The file list is fixed, and only `rmp_` is a glob: `rmp_*.nc`, `rstos.nc`,
`rstos.nc_recv`, `rstas.nc`, `rstas.nc_recv`, `vegin.nc`. Entries that
don't exist in the input dir are silently skipped. Anything else in the
input dir is not copied to the output dir either, so `OASIS_OUT` is not a
complete pool directory — it holds these files and nothing more.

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

## Usage

```
reorder_oasis <dist_old_dir> <dist_new_dir> <oasis_in_dir> <oasis_out_dir>
```

Runs under MPI: files are handed out round-robin across ranks, and each
rank uses OpenMP within a file. `submit.sh` and `run.sh` are wrappers
around this one call.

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

## What it catches, and what it doesn't

Both of these abort the run:

```
ERROR: nod2D mismatch between rpart.out files:   <old>   <new>
ERROR: remap permutation is invalid
```

The first means `DIST_OLD` and `DIST_NEW` are partitions of different
meshes. The second means an `rpart.out` is not a permutation of the global
nodes, in practice a truncated or half-written file.

Not fatal, and the trap worth knowing about: an empty or mistyped
`OASIS_IN` gives you `processing 0 files`, `all done`, exit 0 and an empty
output directory. Read the file count before believing the job worked.

Nothing ties either `rpart.out` to the contents of `OASIS_IN`, so feeding
it weights that belong to some third partition produces a wrongly permuted
set without complaint.

## Verification

The output cannot be byte-compared against an independently-generated
target, because reorder vs. fresh-SCRIP-run produce different file metadata
and different floating-point rounding.

The check below tests that every variable in the output holds exactly the
same set of values as the input, just permuted. That is necessary but not
sufficient: it passes for *any* permutation, including the identity and
including a wrong one. Read a pass as "nothing was lost or corrupted", not
as "the mapping is right".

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

The only sufficient test is end-to-end: a short coupled run at the new core
count, with the exchanged fields compared against the same run at the old
one. Expect physical agreement rather than bit reproducibility, since
changing the partition changes FP summation order in FESOM anyway.

## Background

- FESOM `rpart.out` format: `fesom-2.7/src/oce_local.F90` ~lines 295–328.
- FESOM-OASIS partition definition (Apple, offset = sum of preceding
  ranks' `myDim_nod2D`): `cpl_driver.F90` ~lines 520–531.
- `myList_nod2D` built in natural-global order:
  `gen_comm.F90` ~lines 40–46.
