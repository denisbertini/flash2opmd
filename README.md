# flash2opmd

[![docs](https://img.shields.io/badge/docs-flash2opmd--docs-blue)](https://denisbertini.github.io/flash2opmd-docs/)

Convert FLASH (FLASH4.8 classic HDF5 plotfiles) to openPMD / ADIOS2 BP5 —
offline, MPI-parallel, bit-exact validated. User documentation (units,
reading recipes, validation, HPC playbook) lives at
**<https://denisbertini.github.io/flash2opmd-docs/>**.

Sibling project of
[sdf2opmd](https://github.com/denisbertini/sdf2opmd) (EPOCH/SDF → openPMD);
same philosophy: **offline conversion, native datatypes, nothing dropped
silently, two validation gates** (rtol-0 bit-exact against the source and
independent-reader physics comparison) before anything is called done.

Status: **v1 works**. LaserSlab octree case (2D cylindrical, 8 AMR
levels, 1245 leaves, 11 variables + RayData) converts and passes the
bit-exactness gate: `13695 blocks / 3962255 cells` byte-for-byte
against the source plotfile. Start with [MAPPING.md](MAPPING.md) — the
normative map from FLASH format-9 plotfiles to openPMD, verified against
the FLASH4.8 source **and** a live octree run, not folklore.

Usage:

```sh
cmake -S . -B build -DCMAKE_PREFIX_PATH="<openPMD>;<ADIOS2>" && cmake --build build -j
./build/flash2opmd --info -i lasplot_hdf5_plt_cnt_0000            # inspect
./build/flash2opmd -i 'lasplot_hdf5_plt_cnt_*.h5' -o out/         # convert series
# gate (must be built against the same ADIOS2 as the converter):
./build/flash2validate out/simData_%07T.bp lasplot_hdf5_plt_cnt_0000
```

AMR is stored with the openPMD multi-grid convention (WarpX/AMReX
style): `dens`, `dens_2` … `dens_8` records, per-level `gridSpacing` /
`gridGlobalOffset`, each leaf a sparse `storeChunk` on its level's
lattice. Readers should load per patch/selection (that is what the gate
checks; whole-dataset loads over many chunks are unreliable on some
ADIOS2 builds — see MAPPING.md "Reader interop").

Plan:

1. reference data: small FLASH runs (uniform 2D/3D, particles, AMR, 1D)
   generated with the pp-flash container workflow on virgo4;
2. v1: uniform-grid fields + particles + full provenance, `--shards`,
   `--compress`, gates;
3. v2: mesh refinement via the openPMD multi-grid convention used by
   WarpX/AMReX (`rho_1`, `gridSpacing_1`, sparse per-block chunks).

License: GPL-3.0-only.
