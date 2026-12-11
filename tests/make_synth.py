#!/usr/bin/env python3
"""Generate a minimal synthetic FLASH format-9 plotfile for CI.

Produces a file byte-layout-compatible with what FLASH 4.x HDF5 output
writes (verified against a real LaserSlab plotfile): flat root group,
S4 variable names, float32 bounding boxes, {name,value} compound scalar
tables.  The grid is a 2D cylindrical 2-level octree (6 level-1 leaves +
2 internal parents refined to 8 level-2 children) with deterministic
pseudo-random field values, so flash2opmd + flash2validate can run the
full bit-exactness gate in CI without any measurement data.

Usage: make_synth.py OUTFILE [--double] [--part]
  --double  float64 ("d"-style) variable datasets
  --part    embed fake tracer-particle datasets (part_x/..., exercises
            the "particle data reported, not skipped" path)
"""
import sys

import h5py
import numpy as np

OUT = sys.argv[1]
DT = np.float64 if "--double" in sys.argv else np.float32
PART = "--part" in sys.argv

NBX, NBY, NBZ = 16, 16, 1          # cells per block (nxb, nyb, nzb)
W1 = 0.16                          # level-1 block width, cm
CELL2 = W1 / 2.0 / NBX             # level-2 cell width
WEDGE = 0.008726646259971648       # 0.5 degrees, constant theta extent

# level-1 grid 4 x 2 blocks; parents at (2,0) (3,0) refined 2x2
blocks = []                        # (level, i, j) in level's own lattice
for j in range(2):
    for i in range(4):
        blocks.append((1, i, j))
children = []
for (pi, pj) in [(2, 0), (3, 0)]:
    for dj in range(2):
        for di in range(2):
            children.append((2, pi * 2 + di, pj * 2 + dj))
# interleave children before their parents' neighbours: block order is
# arbitrary in FLASH (space-filling curve) - proves order independence
blocks = (
    [b for b in blocks if (b[1], b[2]) not in ((2, 0), (3, 0))]
    + children
    + [(1, 2, 0), (1, 3, 0)]
)
nblk = len(blocks)
parents = {(2, 0), (3, 0)}

bbox = np.zeros((nblk, 3, 2), np.float32)
ntype = np.zeros(nblk, np.int32)
level = np.zeros(nblk, np.int32)
bsize = np.zeros((nblk, 3), np.float32)
for b, (lv, i, j) in enumerate(blocks):
    w = W1 / lv                     # lv 2 = half width (levels 1,2 here)
    bbox[b, 0] = [i * w, (i + 1) * w]
    bbox[b, 1] = [j * w, (j + 1) * w]
    bbox[b, 2] = [0.0, WEDGE]
    bsize[b] = [w, w, WEDGE]
    level[b] = lv
    ntype[b] = 0 if (lv == 1 and (i, j) in parents) else 1

rng = np.random.default_rng(20261211)
varnames = [b"dens", b"eint", b"temp"]
data = {v: rng.random((nblk, NBZ, NBY, NBX), dtype=DT) for v in varnames}
data[b"dens"] = data[b"dens"] * 1.1 + 1e-7       # positive, like density
for v in data:                                   # a few negative values
    data[v][:, 0, 0, 0] = [-3.5, 0.25] * (nblk // 2) + data[v][:, 0, 0, 0]

S80 = np.dtype("S80")


def pad(n):
    """FLASH pads table names with spaces (not NUL): byte-faithful."""
    return n.encode().ljust(80)


def table(names, values):
    dt_ = np.dtype([("name", S80), ("value", np.asarray(values).dtype)])
    return np.array([(pad(n), v) for n, v in zip(names, values)], dtype=dt_)


strtable = np.dtype([("name", S80), ("value", S80)])
booltable = np.dtype([("name", S80), ("value", "<i4")])

with h5py.File(OUT, "w") as f:
    f.create_dataset("unknown names", data=np.array(
        [v for v in varnames], dtype="S4").reshape(-1, 1))
    f.create_dataset("node type", data=ntype)
    f.create_dataset("refine level", data=level)
    f.create_dataset("bounding box", data=bbox)
    f.create_dataset("block size", data=bsize)
    for v, arr in data.items():
        d = f.create_dataset(v.decode(), data=arr)
        d.attrs["minimum"] = np.array([arr.min()], DT)
        d.attrs["maximum"] = np.array([arr.max()], DT)

    f.create_dataset("real scalars", data=table(
        ["time", "dt", "dum"], [0.5, 0.01, 0.0]))
    f.create_dataset("integer scalars", data=table(
        ["nstep", "dimensionality", "nxb", "nyb", "nzb", "nomeshvars"],
        [7, 2, NBX, NBY, NBZ, len(varnames)]))
    f.create_dataset("string scalars", data=np.array(
        [(pad("geometry"), b"cylindrical".ljust(80))], dtype=strtable))

    siminfo = np.dtype([("file format version", "<i4"), ("setup call", "S400"),
                        ("file creation time", S80), ("flash version", S80)])
    f.create_dataset("sim info", data=np.array(
        [(9, b"synthetic CI generator make_synth.py".ljust(400),
          b"2026-12-11".ljust(80), b"FLASH 4.8 (synthetic)".ljust(80))],
        dtype=siminfo))

    f.create_dataset("real runtime parameters", data=table(
        ["gridsize", "xprob", "dtinit", "dtmax"], [128.0, 0.64, 1e-9, 1e-3]))
    f.create_dataset("integer runtime parameters", data=table(
        ["nsteps", "plotint"], [100, 10]))
    f.create_dataset("string runtime parameters", data=np.array(
        [(pad("eosmode"), b"general".ljust(80))], dtype=strtable))
    f.create_dataset("logical runtime parameters", data=np.array(
        [(pad("grav_enabled"), 0), (pad("laser"), 1)], dtype=booltable))

    if PART:
        f.create_dataset("particle element ids",
                         data=np.arange(10, dtype=np.int64))
        f.create_dataset("part_x", data=np.linspace(0.0, 0.6, 10))
        f.create_dataset("part_y", data=np.linspace(0.0, 0.3, 10))

print(f"wrote {OUT}: {nblk} blocks "
      f"({int((ntype == 1).sum())} leaves), {len(varnames)} vars, "
      f"{'float64' if DT is np.float64 else 'float32'}")
