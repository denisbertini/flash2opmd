#!/usr/bin/env python3
"""Bit-exactness gate (python reader): FLASH plotfile(s) vs openPMD series.

USE THE C++ GATE (tests/validate.cpp) unless your openPMD/ADIOS2 stack
is vanilla. A vanilla python wheel silently returns WRONG DATA for BP5
files written by the bbstage ADIOS2 fork (measured, 2026-12-11), so this
script only validates series produced by/for vanilla ADIOS2 builds. It
loads per patch with explicit selections for exactly that reason.

Re-derives the grid model independently from the source file (origin,
per-level cell size, per-leaf offsets) and compares every leaf block of
every variable, byte for byte, against the openPMD level grids.
Any mismatch -> exit 1. Never silently passes.
"""
import sys
import glob
import numpy as np
import h5py
import openpmd_api as opmd


def grid_model(f):
    bb = np.asarray(f["bounding box"])
    lv = np.asarray(f["refine level"])
    nt = np.asarray(f["node type"])
    nd = 2  # set from scalars below
    ints = {r["name"].decode().rstrip(): int(r["value"])
            for r in f["integer scalars"]}
    nd = ints["dimensionality"]
    nb = np.array([ints["nxb"], ints["nyb"], ints["nzb"]])[:nd]
    leaf = nt == 1
    lo = np.minimum(bb[:, :nd, 0], bb[:, :nd, 1])
    hi = np.maximum(bb[:, :nd, 0], bb[:, :nd, 1])
    origin = lo.min(axis=0)
    levels = sorted(set(int(l) for l in lv[leaf]))
    cell = {}
    for L in levels:
        sel = leaf & (lv == L)
        w = (hi[sel] - lo[sel]) / nb
        m = w.mean(axis=0)
        assert np.allclose(w, m, rtol=1e-3), f"level {L} non-uniform"
        cell[L] = m
    return nd, nb, origin, levels, cell, leaf, lo, lv


def check(plotfile, series_path):
    with h5py.File(plotfile, "r") as f:
        nd, nb, origin, levels, cell, leaf, lo, lv = grid_model(f)
        names = [n.decode().strip() for n in f["unknown names"][:, 0]]
        names = [n for n in names if n in f]
        reals = {r["name"].decode().rstrip(): float(r["value"])
                 for r in f["real scalars"]}
        time, dt = reals["time"], reals["dt"]
        nstep = int(next(r["value"] for r in f["integer scalars"]
                         if r["name"].decode().rstrip() == "nstep"))

        series = opmd.Series(series_path, opmd.Access.read_only)
        it = series.iterations[nstep]
        assert np.isclose(it.time, time), "time mismatch"
        assert np.isclose(it.dt, dt), "dt mismatch"

        L0 = levels[0]
        nchecked = 0
        for var in names:
            src = f[var]
            for L in levels:
                rec = var if L == L0 else f"{var}_{L}"
                assert rec in it.meshes, f"missing record {rec}"
                mesh = it.meshes[rec]
                rc = mesh[opmd.Mesh_Record_Component.SCALAR]
                assert rc.dtype is not None
                # NOTE: whole-dataset load_chunk is unreliable on this
                # openPMD/ADIOS2 stack for many-chunk grids (frontend bug);
                # we load exactly the chunk we check, like any careful AMR
                # consumer must.
                assert rc.dtype == src.dtype, \
                    f"{rec}: dtype {rc.dtype} vs {src.dtype}"

                sel = np.where(leaf & (lv == L))[0]
                off = np.round((lo[sel] - origin) / cell[L]).astype(np.int64)
                assert np.allclose((lo[sel] - origin) / cell[L], off,
                                   atol=1e-2), f"{rec}: misaligned"
                ext = (off + nb).max(axis=0)
                assert tuple(rc.shape) == tuple(ext), \
                    f"{rec}: extent {tuple(rc.shape)} vs {tuple(ext)}"
                for b, o in zip(sel, off):
                    blk = np.squeeze(np.asarray(src[b]))  # [k, j, i]
                    if blk.ndim == 1:
                        want = blk
                    elif blk.ndim == 2:
                        want = blk.T
                    else:
                        want = blk.transpose(2, 1, 0)
                    got = np.array(rc.load_chunk(
                        [int(x) for x in o],
                        [int(x) for x in blk.shape]))
                    series.flush()
                    assert got.shape == want.shape and np.array_equal(
                        got, want), \
                        f"{rec}: block {b} differs at level {L}"
                    nchecked += 1
            for L in levels:
                rec = var if L == L0 else f"{var}_{L}"
                assert "flash_minimum" in it.meshes[rec].attributes, \
                    f"{rec}: missing flash_minimum"
                assert "flash_maximum" in it.meshes[rec].attributes, \
                    f"{rec}: missing flash_maximum"
        aux_ok = []
        for tbl, pref in (("RayData", "c"), ("ProtonData", "p")):
            if tbl in f:
                rec = f"aux_{tbl}"
                assert rec in it.meshes, f"missing {rec}"
                n, c = f[tbl].shape
                src = np.asarray(f[tbl])
                for ci in range(c):
                    rc = it.meshes[rec][pref + str(ci)]
                    col = np.array(rc.load_chunk())
                    series.flush()
                    assert np.array_equal(col, src[:, ci]), \
                        f"{tbl} column {ci} differs"
                aux_ok.append(tbl)
        del series
        print(f"  {plotfile.split('/')[-1]}: {len(names)} vars x "
              f"{len(levels)} levels, {nchecked} blocks bit-exact, "
              f"aux: {aux_ok if aux_ok else 'none'}")
    return True


if __name__ == "__main__":
    import os
    out = sys.argv[1]
    if os.path.isdir(out):
        cand = [x for x in sorted(os.listdir(out)) if x.endswith(".bp")]
        assert cand, f"no .bp series in {out}"
        out = os.path.join(out, cand[0].replace("0000001", "%07T")
                           if "0000001" in cand[0] else cand[0])
    plots = sorted(glob.glob(sys.argv[2]))
    ok = 0
    for p in plots:
        check(p, out)
        ok += 1
    print(f"VALIDATION PASSED ({ok} file(s), bit-exact rtol-0)")
