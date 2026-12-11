# flash2opmd

Convert FLASH (FLASH4.8 classic HDF5 plotfiles) to openPMD / ADIOS2 BP5 —
offline, MPI-parallel, bit-exact validated.

Sibling project of
[sdf2opmd](https://github.com/denisbertini/sdf2opmd) (EPOCH/SDF → openPMD);
same philosophy: **offline conversion, native datatypes, nothing dropped
silently, two validation gates** (rtol-0 bit-exact against the source and
independent-reader physics comparison) before anything is called done.

Status: **design**. Start with [MAPPING.md](MAPPING.md) — the normative
map from FLASH format-9 plotfiles to openPMD, verified against the
FLASH4.8 source, not folklore.

Plan:

1. reference data: small FLASH runs (uniform 2D/3D, particles, AMR, 1D)
   generated with the pp-flash container workflow on virgo4;
2. v1: uniform-grid fields + particles + full provenance, `--shards`,
   `--compress`, gates;
3. v2: mesh refinement via the openPMD multi-grid convention used by
   WarpX/AMReX (`rho_1`, `gridSpacing_1`, sparse per-block chunks).

License: GPL-3.0-only (to be added with first code).
