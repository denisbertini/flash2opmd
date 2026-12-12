# flash2opmd

[![docs](https://img.shields.io/badge/docs-flash2opmd--docs-blue)](https://denisbertini.github.io/flash2opmd-docs/) [![CI](https://github.com/denisbertini/flash2opmd/actions/workflows/ci.yml/badge.svg)](https://github.com/denisbertini/flash2opmd/actions/workflows/ci.yml) [![License: GPL-3.0-only](https://img.shields.io/badge/License-GPL--3.0--only-blue.svg)](LICENSE) [![release](https://img.shields.io/github/v/release/denisbertini/flash2opmd?label=release&sort=semver)](https://github.com/denisbertini/flash2opmd/releases/latest)

**Offline, bit-exact converter from FLASH HDF5 plotfiles and checkpoints to
openPMD / ADIOS2 BP5.**

`flash2opmd` translates output from the [FLASH](https://flash.uchicago.edu)
hydrodynamics code (FLASH4.8 format-9 HDF5 files) into self-describing
[openPMD](https://www.openpmd.org) datasets on
[ADIOS2](https://adios2.readthedocs.io) BP5 storage.

* **Model-agnostic.** The converter is physics-blind: it converts the
  block tables and variable list it finds. Any FLASH setup writing the
  standard HDF5 layout works — not just the LaserSlab case used for
  validation.
* **Sibling of [`sdf2opmd`](https://github.com/denisbertini/sdf2opmd)**
  (EPOCH/SDF → openPMD).

**Shared principles:**

* **Native datatypes, zero silent drops** — float32 stays float32; anything
  that cannot be converted stops the run with a stated reason (particle
  data found in a checkpoint is reported, never silently skipped).
* **Full provenance** — FLASH version, setup call, runtime parameters
  (`rtp_*`), every scalar-table entry (`scalar_*`), extrema, geometry.
  Root datasets outside the handled model are reported, never silently
  skipped. Units are attached where certain (`dens`, `pres`) and marked
  dimensionless elsewhere — FLASH stores none, and this tool never
  guesses them.
* **Verified, not trusted** — `flash2validate` re-derives the grid model
  from the source file independently and compares every block
  byte-for-byte.

## Build & use

Requires C++20, CMake ≥ 3.22, MPI, HDF5, openPMD-api ≥ 0.16 with ADIOS2.

```sh
cmake -S . -B build -DCMAKE_C_COMPILER=mpicc -DCMAKE_CXX_COMPILER=mpicxx \
      -DCMAKE_PREFIX_PATH="<openPMD-install>;<ADIOS2-install>"
cmake --build build -j

./build/flash2opmd --info -i las_hdf5_plt_cnt_0000                # inspect
mpirun -n N ./build/flash2opmd -i las_hdf5_plt_cnt_0* -o out/     # convert
./build/flash2validate 'out/simData_%07T.bp' las_hdf5_plt_cnt_0000  # prove
```

Output iterations are keyed by the `nstep` stored **inside** each file,
not by filename counters.

**Docs:** [denisbertini.github.io/flash2opmd-docs](https://denisbertini.github.io/flash2opmd-docs/)
— units policy, AMR reading recipes, validation guide, HPC/container playbook.

## Features

* Octree AMR as `dens`, `dens_2`, …, `dens_8` — the openPMD multi-grid
  convention (WarpX/AMReX standard), one sparse chunk per leaf block.
* Plotfiles **and** checkpoints; multi-rank conversion (leaf-striped;
  output identical for any rank count — checked on every push by CI,
  against a stock conda-forge ADIOS2/openPMD stack).
* `RayData` laser diagnostics → `aux_RayData` records.
* Reads plain HDF5 — **no FLASH installation** needed, at build or run time.

Also gate-verified in CI on synthetic (generated) files: float32 and
**float64** octrees, 1- and 2-rank runs, particle-data reporting — run
against a stock conda-forge ADIOS2/openPMD stack, proving the pipeline
is not tied to one particular ADIOS2 build.

Still unverified on real data: float64 and uniform-grid reference
benchmarks, Blosc compression (needs an ADIOS2 built with Blosc2; the
reference build lacks it and says so), tracer-particle (`*_part_*`)
files.

> **Reader note:** level grids contain holes — uncovered cells read as
> zero. Read per patch via `available_chunks()`, and use readers built
> against the same ADIOS2 as the converter. Details: docs site,
> MAPPING.md "Reader interop".

## Validation status

| input | result |
| :--- | :--- |
| `LaserSlab` 2D cylindrical octree plotfile (FLASH 4.8): 8 AMR levels, 1 245 leaves, 11 variables + RayData | **PASS** — 13 695 blocks / 3 962 255 cells bit-exact (rtol = 0), 0 failures; identical with 1 and 2 ranks |
| same run's checkpoint (`*_hdf5_chk_*`, 44 variables) | **PASS** — 54 780 blocks / 14 023 680 cells, 0 failures |
| `RayData` table (91 267 × 5) | bit-exact, column by column |

Normative schema: [MAPPING.md](MAPPING.md) — translation rules verified
against the FLASH4.8 source and live octree output.

## License

GPL-3.0-only — see [LICENSE](LICENSE).
