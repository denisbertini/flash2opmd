# FLASH → openPMD mapping (v1 spec)

Source: FLASH4.8 classic HDF5 plotfiles ("format 9", flat root layout).
Verified against the FLASH4.8 source tree (`source/IO/IOMain/hdf5/`),
the shipped readers (`tools/python/flashfile/FlashFile.py`,
`tools/pfocu/`, GSI `pp-flash/flash_io`) — not against folklore.
This document is normative for the converter; anything not listed here is
out of scope for v1.

## Source format, in one paragraph

A FLASH plotfile (`<basenm>hdf5_plt_cnt_NNNN`, no extension) is ONE HDF5
file, usually written with parallel (MPI-IO, collective) HDF5. There are
no HDF5 groups: everything is at the root. Grid structure is a block
table (`node type`, `refine level`, `bounding box`, `block size`, `gid`,
`processor number`); physics data is one dataset per variable named by
its (4-char, lowercased) label with shape `[nblk, nz, ny, nx]`, float32
by default, attributes `minimum`/`maximum`. Time, step, geometry, and
the complete runtime parameter list are stored in compound "name/value"
scalar tables. Guard cells are NOT stored. Face-centered variables are
NOT present in plotfiles. There are NO units/WriteHints/XMF — units are
a CGS convention per variable name.

## Datasets that define the run (read once per file)

| FLASH (root dataset) | contents | converter use |
| :--- | :--- | :--- |
| `sim info` (compound) | flash version, build info, file format version | `provenance` attrs (`flash_version`, ...) |
| `real scalars` / `integer scalars` / `string scalars` / `logical scalars` (compound arrays, 80-char space-padded `name` field) | `time`, `dt`, `nstep`, `nxb/nyb/nzb`, `dimensionality`, `geometry`, `globalNumBlocks`, ... | iteration `time`/`dt` (+`timeUnitSI`), iteration attr `nstep`; grid geometry; **`dimensionality` is normative for NDIM**, never the shape |
| `* runtime parameters` (4 compound arrays) | every `flash.par` entry | copied verbatim to iteration attrs under `flash_par_*` (names trimmed of padding; `dummy` filler entries dropped) |
| `unknown names` `[nvar,1]` | authoritative variable labels (may be longer than the truncated dataset names) | record names (trim; keep lowercase), `sdf_id`-style attr `flash_label` |

Gotchas, all verified in source: names are 80-byte space-padded; empty
categories contain a fake `dummy` entry; float plotfiles TRUNCATE dataset
names to 4 chars while `unknown names` holds the label; `nstep` is
written as `nstep+1` except the very first output; the `_NNNN` file
counter is a plotfile sequence, NOT the iteration.

## Block (AMR) table

| FLASH dataset | shape | meaning |
| :--- | :--- | :--- |
| `node type` | `[nblk]` | 1 = leaf; **only leaves are converted** |
| `refine level` | `[nblk]` | octree level; refinement ratio 2 |
| `bounding box` | `[nblk,3,2]` | lower/upper corner per dim (3-D even for 1-D/2-D runs; unused dims zero) |
| `block size` | `[nblk,3]` | physical extent per dim |
| `gid` | `[nblk,15/9/5]` | neighbor/parent/child ids (1-based, 0/-1 none) — provenance only in v1 |
| `processor number` | `[nblk]` | writing rank at plot time — provenance attr only |

Cell counts per block come from `nxb/nyb/nzb`; cell size of a level-L
block = `block size / (nxb·2^L)` — cross-checked against the bounding box
per block, converter aborts on inconsistency (never guesses).

## Fields (v1: uniform grid, single level)

For each entry `i` of `unknown names`, from dataset `<name>`:

| openPMD | FLASH source |
| :--- | :--- |
| `meshes/<name>` (scalar record, one component) | dataset `<name>`, leaves only |
| `gridSpacing`, `gridGlobalOffset`, `axisLabels` | computed from level-0 block geometry, `dimensionality`, `geometry` |
| `geometry` | `cartesian` if `geometry` string is `cartesian`; `thetaMode`-less `cylindrical` kept as `cartesian` + attrs `flash_geometry` (no openPMD standard for FLASH cylindrical yet) |
| `dataOrder = C` | file layout is `[blk, z, y, x]`, i.e. x-fastest inside a block |
| `unitDimension`, `unitSI` | name→CGS dictionary (below) × codeUnits factor; unknown names → dimensionless + attr `units_note` (never guessed) |
| attrs `minimum`/`maximum` | copied from the dataset attributes |
| chunk = one FLASH leaf block | `storeChunk` at offset `(block lower − domain lower)/cellsize(level)` |

Multi-level (v2, following the WarpX/AMReX openPMD convention):
`<name>` = level 0, `<name>_L` = refined level L, with `gridSpacing_L`,
`gridGlobalOffset_L` attributes; each level a sparse set of per-block
`storeChunk`s. yt/openpmd-viewer already parse this convention.

## Particles (`<basenm>hdf5_part_NNNN`)

| openPMD | FLASH source |
| :--- | :--- |
| `particles/<species>/{position,positionOffset}/{x,y,z}` | `tracer particles[:, prop]` columns named `pos1..3` |
| `particles/<species>/momentum/*` or `velocity/*` | columns `vel1..3` (declared as velocity in FLASH; stored as velocity) |
| `particles/<species>/weighting` | `mass` column if present (FLASH weights ARE masses; documented per run) |
| `particles/<species>/<other props>` | remaining `particle names` columns, each its own 1-D record |
| iteration link | part-files carry the same `real scalars`; matched to the plotfile by `time` |

Units: FLASH particle positions = cm, velocities = cm/s (CGS convention),
documented per run; provenance attrs keep the raw `particle names` order.

## Beam-line datasets (plotfiles of proton/laser builds)

`ProtonData` `[unlimited,4]` and `RayData` `[unlimited,5]` are appended
in-situ to plotfiles. v1: copied to iteration attrs/auxiliary records
`proton_data`, `ray_data` with column-name attrs (names per FLASH proton
diagnostics doc). Never dropped silently.

## What is NOT converted (reported, never silent)

- checkpoints (`_chk_`): different dataset set, restart-only — skip
  with a note (openPMD has no restart concept).
- face-centered variables: do not exist in plotfiles.
- VisIt/XMF sidecars: not written by this FLASH lineage.
- `gid` topology graph: stored as opaque provenance attrs only.

## File naming / series

Input series = sorted `*hdf5_plt_cnt_*` (optionally `_forced_` variants
excluded by default). Iteration number in openPMD = `nstep` from the
file (fallback: plotfile counter, attr `flash_plt_cnt` set either way).

## Findings from the live LaserSlab conversion (verified 2026-12-11)

These were invisible in the writer source and only showed up against a
real octree plotfile. They are all handled in `src/` and enforced by the
gate (`tests/validate.cpp`):

1. **Short variable names are NUL-padded, not space-padded.** The
   `unknown names` rows are fixed 4-byte fields; `ye` is stored as
   `ye\0\0`. Any trim set must include NUL **with explicit length**
   (`" \t\0"` as a C string literal silently stops at the NUL). An
   embedded NUL in an openPMD record name corrupts ADIOS attribute
   names downstream.
2. **Per-variable `minimum`/`maximum` dataset attributes are 2-element
   float arrays `{extremum value, block index as float}`,** not scalars.
   Reading element 1 as a double is both wrong (it is a block number)
   and can smash the stack. Read the array, reduce over value slots.
3. **`integer scalars` values are int32 members** in the compound
   `{"name" S80, "value" i4}` (not ASCII text as sometimes assumed);
   `real scalars` values are float64. Compound stride must come from
   `H5Tget_size`, not from `name + value` sizes.
4. **Domain origin must be taken over ALL blocks, not only coarsest
   leaves.** In this run every level-1 leaf sits at r=0 edge but the
   refined z-edge belongs to level-1 strips only beyond z=0.0174 cm;
   a min-over-leaves-of-min-level origin produced a zero-extent grid.
5. **AMR levels: leaf cell widths wobble in the last float32 bits**
   (`bounding box` is float32). The cell size of a level is taken from
   its first leaf and a 1e-3 relative spread check guards the "uniform
   lattice per level" assumption.

## Reader interop (important)

The local stack (openPMD 0.17.1 on the bbstage ADIOS2 fork) round-trips
its own BP4/BP5 files **bit-exactly**, verified block by block:
`GATE PASSED: 13695 blocks, 3962255 cells`. Two hard caveats measured on
that stack:

* Whole-dataset `loadChunk()` over a record assembled from many sparse
  per-block chunks returns deterministically scrambled content on this
  ADIOS2 build. Per-block/selection reads are exact. AMR-aware readers
  should always read per patch anyway; `flash2validate` does.
* Files written by the bbstage fork were **not readable** by a vanilla
  ADIOS2 2.13 (pip wheel `openpmd-api`/`adios2`): vanilla BP4/BP5
  readers mis-parse or reject the metadata (silently wrong data in the
  BP5 case!). Convert with the flash2opmd build matching the readers'
  ADIOS2 — on the clusters this means building inside the container or
  against the cluster ADIOS2, which is what production users will do.
