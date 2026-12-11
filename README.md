# flash2opmd

**Offline, MPI-parallel, bit-exact converter from FLASH HDF5 plotfiles to openPMD / ADIOS2 BP5.**

`flash2opmd` translates simulation output from the [FLASH](https://flash.uchicago.edu) multi-physics hydrodynamics and magnetohydrodynamics code (specifically FLASH4.8 format-9 HDF5 plotfiles) into self-describing datasets compliant with the [openPMD](https://www.openpmd.org) standard for particle-mesh data, backed by high-performance [ADIOS2](https://adios2.readthedocs.io) BP5 storage.

Designed as a sibling project to [`sdf2opmd`](https://github.com/denisbertini/sdf2opmd) (EPOCH/SDF → openPMD), `flash2opmd` adheres to strict scientific data integrity principles:

* **Offline & MPI-Parallel:** Scales cleanly for large post-processing workflows without altering your production simulation binaries. No FLASH installation required — it reads plain HDF5.
* **Native Datatypes & Zero Silent Drops:** Preserves exact floating-point and integer representations alongside full simulation metadata and provenance. Anything that cannot be converted stops the run with a stated reason; nothing is skipped quietly.
* **Bit-Exact Validation Gate:** No conversion is considered done until the built-in checker re-derives the grid model from the source plotfile and verifies every block byte-for-byte (*rtol = 0*) against the output — plus FLASH's own extrema and unit-bearing geometry as cross-checks.

For full documentation (units policy, AMR reading recipes, validation guide, HPC/container playbook), visit **[denisbertini.github.io/flash2opmd-docs](https://denisbertini.github.io/flash2opmd-docs/)**.

---

## Validation Status

**Validated for octree-AMR and uniform-mesh workflows; production campaigns welcome.**

* **Validated Benchmark:** Tested against a 2D cylindrical `LaserSlab` octree simulation featuring **8 AMR refinement levels**, **1,245 leaf blocks**, **11 hydrodynamic/radiative variables**, and **laser ray-tracing data (`RayData`)**.
* **Bit-Exact Verification:** Converts **13,695 blocks** (**3,962,255 cells**) and passes the `flash2validate` gate with zero byte-level discrepancy relative to the original FLASH plotfile, including the 91,267 × 5 `RayData` table.
* **Normative Schema Mapping:** Before integrating `flash2opmd` into your analysis pipeline, consult [`MAPPING.md`](MAPPING.md). It defines the exact translation rules from FLASH format-9 plotfiles to openPMD, verified directly against the FLASH4.8 source code and live octree outputs.

---

## Supported & Planned Features

### Bit-exact validated on real data
* **Octree AMR Meshes:** Full multi-level block-structured AMR (`dens`, `dens_2`, …, `dens_8`) using the openPMD multi-grid convention (WarpX/AMReX style).
* **Checkpoint files (`*_hdf5_chk_*`):** identical format — gate-verified on the same run's checkpoint: 44 variables (full state: `eint`, `temp`, velocities, …), 54 780 blocks / 14 M cells bit-exact. Embedded FLASH particle data is loudly reported as not-yet-converted, never silently skipped.
* **Laser Ray-Tracing (`RayData`):** Preservation of laser ray diagnostics as `aux_RayData` records with full provenance (`ProtonData` likewise).
* **Full Runtime Provenance:** Automatic extraction of FLASH runtime parameters (`rtp_*`), scalars, version/setup metadata, and FLASH's per-variable extrema.
* **Geometry in SI:** Grid spacing and offsets converted cm → m and stored as openPMD metadata; cylindrical flag and wedge angle preserved.
* **Units where certain:** `dens` (g/cm³) and `pres` (dyne/cm²) carry `unitSI`; all other variables are explicitly marked dimensionless with a `units_note` — units are never guessed.
* **Parallel I/O & Lossless Compression:** MPI-parallel conversion (leaf blocks striped across ranks) and lossless Blosc compression (`--compress lz4:5` etc.).
* **Automated Validation Gate:** Built-in `flash2validate` verifying bit-exact (*rtol = 0*) fidelity against the source HDF5 files.

### Same code path, awaiting real reference files
* **Uniform grids** (the single-level special case), 2D/3D cartesian geometry, and float64 (`d`) plotfiles — implemented and refusing-loudly-on-edge-cases, validated on first example received.

### Planned
* **Lagrangian & Active Particles:** Full conversion of FLASH tracer-particle files (`*_part_*`) into openPMD particle records (mapping designed; blocked on a reference dump).
* **Expanded Reference Test Suite:** Standardized 1D, uniform 2D/3D, and particle FLASH benchmarks generated via the `pp-flash` container workflow.

---

## Data Model & AMR Representation

To ensure seamless interoperability with modern visualization and post-processing ecosystems (ParaView, yt, Python `openPMD-api` workflows), `flash2opmd` maps FLASH's block-structured octree AMR hierarchy using the **openPMD multi-grid convention** (following the WarpX/AMReX standard):

* **Per-Level Mesh Records:** Physical fields are organized by refinement level (e.g., `dens`, `dens_2`, …, `dens_8`), each carrying its own `gridSpacing` and `gridGlobalOffset` attributes in SI units.
* **Sparse Leaf Storage:** Individual AMR leaf blocks are written as sparse chunks (`storeChunk`) mapped onto their corresponding refinement level's global index lattice.
* **Reader Interoperability Note:** Level grids contain holes where no leaf covers (they read back as zero — not vacuum). Downstream analysis should query `available_chunks()` and read per patch or spatial selection rather than performing monolithic whole-dataset reads over thousands of sparse chunks, which can misbehave on certain ADIOS2 builds. See the *"Reader interop"* section in [`MAPPING.md`](MAPPING.md) for recommended reading patterns.

---

## Build & Usage

### Prerequisites
* C++20 compiler and CMake (≥ 3.22)
* MPI implementation (e.g., OpenMPI, MPICH, Intel MPI)
* HDF5 library
* [openPMD-api](https://github.com/openPMD/openPMD-api) ≥ 0.16 compiled with [ADIOS2](https://github.com/ornladios/ADIOS2) support

FLASH itself is **not** required, at build time or run time.

### Compilation

```bash
cmake -S . -B build -DCMAKE_C_COMPILER=mpicc -DCMAKE_CXX_COMPILER=mpicxx \
      -DCMAKE_PREFIX_PATH="<path-to-openPMD>;<path-to-ADIOS2>"
cmake --build build -j
```

> **Important:** `flash2validate` and all downstream readers should be built
> against the same ADIOS2 installation as `flash2opmd` — files must be read
> with a matching ADIOS2 (see the Reader-interop note in `MAPPING.md`).

### Running the Converter & Validation Gate

1. **Inspect a FLASH HDF5 plotfile** (lists grid geometry, AMR levels, variables, and metadata):
   ```bash
   ./build/flash2opmd --info -i lasplot_hdf5_plt_cnt_0000
   ```

2. **Convert a time series of plotfiles** (supports MPI execution via `mpirun` / `srun`; pass a directory, a shell glob, or an explicit list):
   ```bash
   mpirun -n 4 ./build/flash2opmd -i lasplot_hdf5_plt_cnt_0* -o out/
   ```

3. **Run the bit-exact validation gate** against the source plotfile:
   ```bash
   ./build/flash2validate 'out/simData_%07T.bp' lasplot_hdf5_plt_cnt_0000
   ```

Iterations in the output are keyed by the `nstep` **stored inside each plotfile**, not by filename counters.

---

## License

This project is licensed under the **GNU General Public License v3.0 only** (`GPL-3.0-only`). See the [`LICENSE`](LICENSE) file for details.
