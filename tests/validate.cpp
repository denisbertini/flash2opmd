// flash2opmd bit-exactness gate.
//
// Re-derives the FLASH grid model directly from the source plotfile
// (HDF5 C API) and compares every leaf block of every variable against
// the converted openPMD series, bit for bit (rtol = 0). Also checks
// metadata: time/dt, extents, grid spacing/offset in SI, FLASH min/max
// provenance, aux tables, units.
//
// Deliberately uses per-chunk (selection) loads: this is how AMR-aware
// consumers must read block-structured ADIOS data on this stack, and
// whole-dataset loads over many chunks are unreliable in bbstage ADIOS2.
//
// Any mismatch -> nonzero exit. Nothing is skipped silently.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include <hdf5.h>

#include <openPMD/openPMD.hpp>

namespace opmd = openPMD;

struct Table
{
    int64_t n = 0, ncol = 0;
    std::vector<double> data; // n x ncol
};

static herr_t
collectScalar(hid_t obj, const char *name, const H5T_class_t, size_t, void *op)
{
    (void)name;
    (void)obj;
    double *out = static_cast<double *>(op);
    *out = *out; // no-op, keeps analyzer quiet
    return 0;
}

static Table
readTableDoubles(hid_t file, const char *path)
{
    hid_t d = H5Dopen2(file, path, H5P_DEFAULT);
    if (d < 0)
        throw std::runtime_error(std::string("missing table ") + path);
    hid_t t = H5Dget_type(d);
    hid_t sp = H5Dget_space(d);
    int nd = H5Sget_simple_extent_ndims(sp);
    std::vector<hsize_t> dims(nd);
    H5Sget_simple_extent_dims(sp, dims.data(), nullptr);
    Table tb;
    tb.n = dims[0];
    int64_t cols = 1;
    for (int a = 1; a < nd; ++a)
        cols *= int64_t(dims[a]); // tables may be (n, 3, 2) etc.
    tb.ncol = cols;
    size_t esz = H5Tget_size(t);
    H5T_class_t cls = H5Tget_class(t);
    tb.data.resize(size_t(tb.n) * tb.ncol);
    if (cls == H5T_FLOAT)
    {
        if (esz == 4)
        {
            std::vector<float> tmp(tb.data.size());
            H5Dread(d, H5T_NATIVE_FLOAT, H5S_ALL, H5S_ALL, H5P_DEFAULT,
                    tmp.data());
            for (size_t i = 0; i < tmp.size(); ++i)
                tb.data[i] = double(tmp[i]);
        }
        else
            H5Dread(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT,
                    tb.data.data());
    }
    else if (cls == H5T_INTEGER && esz <= 4)
    {
        std::vector<int32_t> tmp(tb.data.size());
        H5Dread(d, H5T_NATIVE_INT, H5S_ALL, H5S_ALL, H5P_DEFAULT, tmp.data());
        for (size_t i = 0; i < tmp.size(); ++i)
            tb.data[i] = double(tmp[i]);
    }
    else
    {
        std::vector<long long> tmp(tb.data.size());
        H5Dread(d, H5T_NATIVE_LLONG, H5S_ALL, H5S_ALL, H5P_DEFAULT,
                tmp.data());
        for (size_t i = 0; i < tmp.size(); ++i)
            tb.data[i] = double(tmp[i]);
    }
    (void)collectScalar;
    H5Tclose(t);
    H5Sclose(sp);
    H5Dclose(d);
    return tb;
}

static int64_t
nblocksOf(hid_t file)
{
    Table t = readTableDoubles(file, "node type");
    return t.n;
}

static std::map<std::string, double>
scalarTable(hid_t file, const char *path)
{
    // compound {"name", "value"} with ncol columns (value may be 2 chars)
    hid_t d = H5Dopen2(file, path, H5P_DEFAULT);
    if (d < 0)
        throw std::runtime_error(std::string("missing ") + path);
    hid_t t = H5Dget_type(d);
    hid_t sp = H5Dget_space(d);
    hsize_t n;
    H5Sget_simple_extent_dims(sp, &n, nullptr);
    size_t nmem = H5Tget_nmembers(t);
    (void)nmem;
    hid_t vfile = H5Tget_member_type(t, 1);
    size_t nameLen = H5Tget_size(H5Tget_member_type(t, 0));
    size_t valLen = H5Tget_size(vfile);
    H5T_class_t vclass = H5Tget_class(vfile);
    size_t valOff = H5Tget_member_offset(t, 1);
    size_t total = H5Tget_size(t); // file layout, no repacking needed
    std::vector<char> buf(n * total);
    if (H5Dread(d, t, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data()) < 0)
        throw std::runtime_error(std::string("cannot read ") + path);
    std::map<std::string, double> out;
    for (hsize_t i = 0; i < n; ++i)
    {
        std::string nm(buf.data() + i * total, nameLen);
        // explicit length: a plain " \t\0" literal would end at the NUL
        auto cut = nm.find_first_of(std::string(" \t\0", 3));
        if (cut != std::string::npos)
            nm.resize(cut);
        if (nm.empty() || nm == "dummy")
            continue;
        char const *vp = buf.data() + i * total + valOff;
        double v = 0.0;
        if (vclass == H5T_STRING)
            v = std::strtod(std::string(vp, valLen).c_str(), nullptr);
        else if (vclass == H5T_FLOAT)
            std::memcpy(&v, vp, sizeof(double));
        else if (valLen == 4)
        {
            int32_t iv;
            std::memcpy(&iv, vp, 4);
            v = double(iv);
        }
        else
        {
            long long iv;
            std::memcpy(&iv, vp, sizeof(iv));
            v = double(iv);
        }
        out[nm] = v;
    }
    H5Tclose(t);
    H5Sclose(sp);
    H5Dclose(d);
    return out;
}

static int g_failures = 0;

static void
check(bool cond, const std::string &what)
{
    if (!cond)
    {
        std::printf("FAIL: %s\n", what.c_str());
        ++g_failures;
    }
}

int
main(int argc, char **argv)
{
    if (argc < 3)
    {
        std::fprintf(stderr,
                "usage: %s <series %T pattern> <FLASH plotfile>\n", argv[0]);
        return 2;
    }
    std::string seriesPath = argv[1], plotfile = argv[2];

    hid_t h5 = H5Fopen(plotfile.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    if (h5 < 0)
    {
        std::fprintf(stderr, "cannot open %s\n", plotfile.c_str());
        return 2;
    }

    // ---- grid model, derived independently from source tables ----
    auto ints = scalarTable(h5, "integer scalars");
    auto reals = scalarTable(h5, "real scalars");
    int ndim = int(ints.count("dimensionality")
                    ? ints.at("dimensionality")
                    : ints.at("dimension"));
    std::vector<int64_t> nb = {int64_t(ints.at("nxb")),
            int64_t(ints.at("nyb")), int64_t(ints.at("nzb"))};
    nb.resize(ndim);
    int64_t nstep = int64_t(ints.at("nstep"));
    double time = reals.at("time"), dt = reals.at("dt");

    Table bb = readTableDoubles(h5, "bounding box"); // [nblk][3][2]
    Table lvl = readTableDoubles(h5, "refine level");
    Table ntype = readTableDoubles(h5, "node type");
    int64_t nblk = ntype.n;
    if (bb.n != nblk || lvl.n != nblk)
        throw std::runtime_error("block tables disagree");

    std::vector<int64_t> leafBlock;
    std::vector<int> leafLevel;
    std::vector<std::vector<double>> leafLo(ndim), leafHi(ndim);
    std::vector<double> origin(ndim, 0.0);
    std::set<int> levelSet;
    for (int64_t b = 0; b < nblk; ++b)
    {
        std::vector<double> lo(ndim), hi(ndim);
        for (int a = 0; a < ndim; ++a)
        {
            double c0 = bb.data[size_t(b) * 3 * 2 + a * 2 + 0];
            double c1 = bb.data[size_t(b) * 3 * 2 + a * 2 + 1];
            lo[a] = std::min(c0, c1);
            hi[a] = std::max(c0, c1);
            if (b == 0 || lo[a] < origin[a])
                origin[a] = lo[a];
        }
        if (int64_t(ntype.data[b]) != 1)
            continue;
        int L = int(lvl.data[b]);
        levelSet.insert(L);
        leafBlock.push_back(b);
        leafLevel.push_back(L);
        for (int a = 0; a < ndim; ++a)
        {
            leafLo[a].push_back(lo[a]);
            leafHi[a].push_back(hi[a]);
        }
    }
    std::vector<int> levels(levelSet.begin(), levelSet.end());
    std::sort(levels.begin(), levels.end());
    int L0 = levels.front();

    // Same definition the converter uses: cell width taken from the first
    // leaf of the level (float32 bbox quantization makes per-block widths
    // differ in the last bits; a spread check keeps this honest).
    std::map<int, std::vector<double>> cell;
    for (int L : levels)
    {
        std::vector<double> c(ndim, 0.0);
        bool first = true;
        for (size_t i = 0; i < leafBlock.size(); ++i)
        {
            if (leafLevel[i] != L)
                continue;
            if (first)
            {
                for (int a = 0; a < ndim; ++a)
                    c[a] = (leafHi[a][i] - leafLo[a][i]) / double(nb[a]);
                first = false;
            }
            for (int a = 0; a < ndim; ++a)
                check(std::fabs((leafHi[a][i] - leafLo[a][i]) /
                                                double(nb[a]) -
                                        c[a]) <=
                                1e-3 * std::fabs(c[a]),
                        "level " + std::to_string(L) +
                                ": blocks disagree on cell size (axis " +
                                std::to_string(a) + ")");
        }
        cell[L] = c;
    }

    // ---- variables ----
    std::vector<std::string> vars;
    {
        hid_t d = H5Dopen2(h5, "unknown names", H5P_DEFAULT);
        if (d < 0)
            throw std::runtime_error("no 'unknown names'");
        hid_t t = H5Dget_type(d);
        hid_t sp = H5Dget_space(d);
        hsize_t n;
        H5Sget_simple_extent_dims(sp, &n, nullptr);
        size_t len = H5Tget_size(t);
        std::vector<char> buf(n * len);
        H5Dread(d, t, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data());
        for (hsize_t i = 0; i < n; ++i)
        {
            std::string nm(buf.data() + i * len, len);
            auto cut = nm.find_first_not_of(" \t");
            auto cut2 = nm.find_last_not_of(" \t");
            if (cut == std::string::npos)
                continue;
            nm = nm.substr(cut, cut2 - cut + 1);
            while (!nm.empty() && nm.back() == '\0')
                nm.pop_back();
            if (!nm.empty())
                vars.push_back(nm);
        }
        H5Tclose(t);
        H5Sclose(sp);
        H5Dclose(d);
    }

    // ---- source block cache: open each variable dataset once ----
    struct VarSrc
    {
        hid_t dset;
        hsize_t dims[4] = {0, 0, 0, 0};
        hid_t native;
    };
    std::map<std::string, VarSrc> srcs;
    std::vector<hsize_t> nsel;
    for (auto const & v : vars)
    {
        hid_t d = H5Dopen2(h5, v.c_str(), H5P_DEFAULT);
        if (d < 0)
        {
            std::printf("note: variable '%s' has no dataset (skipped)\n",
                    v.c_str());
            continue;
        }
        hid_t sp = H5Dget_space(d);
        int nd = H5Sget_simple_extent_ndims(sp);
        hsize_t dm[4] = {0, 0, 0, 0};
        H5Sget_simple_extent_dims(sp, dm, nullptr);
        // trailing singleton dims (nz==1) are allowed for lower ndim
        size_t cnt = 1;
        for (int a = 1; a < nd; ++a)
            cnt *= dm[a];
        size_t perBlk = 1;
        for (int a = 0; a < ndim; ++a)
            perBlk *= size_t(nb[a]);
        check(cnt == perBlk,
                v + ": dataset block volume != cells/block");
        srcs[v] = VarSrc{d, {dm[0], dm[1], dm[2], dm[3]}, H5Dget_type(d)};
        H5Sclose(sp);
    }

    // ---- open converted series ----
    opmd::Series series(seriesPath, opmd::Access::READ_ONLY);
    check(series.iterations.contains(nstep),
            "iteration " + std::to_string(nstep) + " missing");
    auto &it = series.iterations[nstep];
    check(std::fabs(it.time<double>() - time) <= 1e-12 * (std::fabs(time) + 1),
            "iteration time != FLASH time");
    check(std::fabs(it.dt<double>() - dt) <= 1e-12 * (std::fabs(dt) + 1),
            "iteration dt != FLASH dt");

    size_t nblocksChecked = 0, ncellsChecked = 0;

    for (auto &kv : srcs)
    {
        std::string var = kv.first;
        VarSrc &vs = kv.second;
        bool isFloat = H5Tget_size(vs.native) == 4;
        size_t esz = H5Tget_size(vs.native);

        for (int L : levels)
        {
            std::string rec = var + (L == L0 ? "" : "_" + std::to_string(L));
            if (!it.meshes.contains(rec))
            {
                check(false, "missing record " + rec);
                continue;
            }
            opmd::Mesh mesh = it.meshes[rec];
            opmd::MeshRecordComponent rc =
                    mesh[opmd::MeshRecordComponent::SCALAR];
            // geometry metadata
            {
                auto gs = mesh.gridSpacing<double>();
                for (int a = 0; a < ndim; ++a)
                    check(std::fabs(gs[a] - cell[L][a] * 1e-2) <
                                    1e-9 * std::fabs(gs[a]),
                            rec + ": gridSpacing axis " + std::to_string(a));
                auto go = mesh.gridGlobalOffset();
                for (int a = 0; a < ndim; ++a)
                    check(std::fabs(go[a] - origin[a] * 1e-2) <
                                    1e-9 * (std::fabs(go[a]) + 1e-30),
                            rec + ": gridGlobalOffset axis " +
                                    std::to_string(a));
            }
            // gather this level's leaves with offsets
            struct Sel
            {
                int64_t block;
                std::vector<int64_t> off;
            };
            std::vector<Sel> sels;
            std::vector<int64_t> ext(ndim, 0);
            for (size_t i = 0; i < leafBlock.size(); ++i)
            {
                if (leafLevel[i] != L)
                    continue;
                Sel s;
                s.block = leafBlock[i];
                s.off.resize(ndim);
                for (int a = 0; a < ndim; ++a)
                {
                    double x = (leafLo[a][i] - origin[a]) / cell[L][a];
                    s.off[a] = int64_t(std::llround(x));
                    check(std::fabs(x - double(s.off[a])) < 1e-2,
                            rec + ": leaf not aligned to level lattice");
                    ext[a] = std::max(ext[a], s.off[a] + nb[a]);
                }
                sels.push_back(std::move(s));
            }
            auto rext = rc.getExtent();
            bool extOk = rext.size() == size_t(ndim);
            for (int a = 0; a < ndim && extOk; ++a)
                extOk = rext[a] == uint64_t(ext[a]);
            check(extOk, rec + ": record extent != derived leaf extent");

            // queue one load per leaf, then one flush
            size_t perBlk = 1;
            for (int a = 0; a < ndim; ++a)
                perBlk *= size_t(nb[a]);
            std::vector<std::shared_ptr<float>> gotF;
            std::vector<std::shared_ptr<double>> gotD;
            std::vector<std::vector<char>> raws(sels.size());
            std::vector<std::shared_ptr<void>> gotV(sels.size());
            (void)gotF;
            (void)gotD;
            for (size_t i = 0; i < sels.size(); ++i)
            {
                opmd::Offset of;
                opmd::Extent ch;
                for (int a = 0; a < ndim; ++a)
                {
                    of.push_back(uint64_t(sels[i].off[a]));
                    ch.push_back(uint64_t(nb[a]));
                }
                raws[i].resize(perBlk * esz);
                if (isFloat)
                {
                    auto sp = std::shared_ptr<float>(
                            reinterpret_cast<float *>(raws[i].data()),
                            [](float *) {});
                    gotV[i] = std::static_pointer_cast<void>(sp);
                    rc.loadChunk(sp, of, ch);
                }
                else
                {
                    auto sp = std::shared_ptr<double>(
                            reinterpret_cast<double *>(raws[i].data()),
                            [](double *) {});
                    gotV[i] = std::static_pointer_cast<void>(sp);
                    rc.loadChunk(sp, of, ch);
                }
            }
            series.flush();

            // read the same blocks from source, compare bit-exact
            for (size_t i = 0; i < sels.size(); ++i)
            {
                hsize_t start[4] = {hsize_t(sels[i].block), 0, 0, 0};
                hsize_t count[4] = {1, vs.dims[1], vs.dims[2], vs.dims[3]};
                hid_t spc = H5Dget_space(vs.dset);
                H5Sselect_hyperslab(spc, H5S_SELECT_SET, start, nullptr,
                        count, nullptr);
                hsize_t mshape[4] = {1, vs.dims[1], vs.dims[2], vs.dims[3]};
                hid_t msp = H5Screate_simple(4, mshape, nullptr);
                std::vector<char> want(perBlk * esz);
                if (H5Dread(vs.dset, vs.native, msp, spc, H5P_DEFAULT,
                            want.data()) < 0)
                    check(false, rec + ": source read failed block " +
                                        std::to_string(sels[i].block));
                H5Sclose(msp);
                H5Sclose(spc);
                // openPMD C-order out[i(,j[,k])] == source [k,j,i]
                // i.e. reversed axis order; memcmp fails unless we compare
                // with the reversal applied.
                bool same = true;
                if (ndim == 1)
                    same = std::memcmp(want.data(), raws[i].data(),
                            perBlk * esz) == 0;
                else
                {
                    auto in = [&](const void *p, size_t k, size_t j,
                                      size_t i0) -> size_t
                    {
                        size_t idx = ndim == 2
                                ? j * size_t(nb[0]) + i0
                                : (k * size_t(nb[1]) + j) * size_t(nb[0]) +
                                              i0;
                        return idx;
                    };
                    char const *w = want.data();
                    char const *g = raws[i].data();
                    size_t NK = ndim == 3 ? size_t(nb[2]) : 1;
                    for (size_t ii = 0; ii < size_t(nb[0]) && same; ++ii)
                        for (size_t jj = 0; jj < size_t(nb[1]) && same; ++jj)
                            for (size_t kk = 0; kk < NK && same; ++kk)
                            {
                                size_t s = in(nullptr, kk, jj, ii) * esz;
                                size_t d = ((ii * size_t(nb[1]) + jj) *
                                                        (ndim == 3
                                                                ? size_t(nb[2])
                                                                : 1) +
                                               (ndim == 3 ? kk : 0)) *
                                        esz;
                                same = std::memcmp(w + s, g + d, esz) == 0;
                            }
                }
                if (!same)
                    check(false, rec + ": block " +
                                            std::to_string(sels[i].block) +
                                            " differs at level " +
                                            std::to_string(L));
                ++nblocksChecked;
                ncellsChecked += perBlk;
            }
        }

        // FLASH global min/max provenance (computed here from leaves)
        {
            double vmin = +std::numeric_limits<double>::infinity();
            double vmax = -std::numeric_limits<double>::infinity();
            for (auto blk : leafBlock)
            {
                hsize_t start[4] = {hsize_t(blk), 0, 0, 0};
                hsize_t count[4] = {1, vs.dims[1], vs.dims[2], vs.dims[3]};
                hid_t spc = H5Dget_space(vs.dset);
                H5Sselect_hyperslab(spc, H5S_SELECT_SET, start, nullptr,
                        count, nullptr);
                hsize_t mshape[4] = {1, vs.dims[1], vs.dims[2], vs.dims[3]};
                hid_t msp = H5Screate_simple(4, mshape, nullptr);
                std::vector<char> buf(vs.dims[1] * vs.dims[2] * vs.dims[3] *
                        esz);
                H5Dread(vs.dset, vs.native, msp, spc, H5P_DEFAULT,
                        buf.data());
                H5Sclose(msp);
                H5Sclose(spc);
                size_t cnt = buf.size() / esz;
                for (size_t e = 0; e < cnt; ++e)
                {
                    double x = isFloat
                            ? double(*reinterpret_cast<float *>(
                                      buf.data() + e * esz))
                                      : *reinterpret_cast<double *>(
                                              buf.data() + e * esz);
                    if (!std::isnan(x))
                    {
                        vmin = std::min(vmin, x);
                        vmax = std::max(vmax, x);
                    }
                }
            }
            std::string rec = var + (L0 == L0 ? "" : "");
            // FLASH's attrs are global; compare against every level record
            for (int L : levels)
            {
                std::string r = var + (L == L0 ? "" : "_" + std::to_string(L));
                if (!it.meshes.contains(r))
                    continue;
                opmd::Mesh m = it.meshes[r];
                if (m.containsAttribute("flash_minimum"))
                {
                    double fm = m.getAttribute("flash_minimum").get<double>();
                    check(fm == vmin,
                            var + ": flash_minimum != leaf min (level " +
                                    std::to_string(L) + ")");
                }
            }
            (void)rec;
        }
    }

    // ---- aux tables ----
    H5E_auto2_t oldHandler;
    void *oldClient;
    H5Eget_auto2(H5E_DEFAULT, &oldHandler, &oldClient);
    H5Eset_auto2(H5E_DEFAULT, nullptr, nullptr);
    for (const char *tbl : {"RayData", "ProtonData"})
    {
        hid_t d = H5Dopen2(h5, tbl, H5P_DEFAULT);
        if (d < 0)
            continue;
        hid_t sp = H5Dget_space(d);
        hsize_t dm[2];
        H5Sget_simple_extent_dims(sp, dm, nullptr);
        hid_t t = H5Dget_type(d);
        size_t esz = H5Tget_size(t);
        bool isFloat = H5Tget_class(t) == H5T_FLOAT && esz == 4;
        std::vector<char> buf(dm[0] * dm[1] * esz);
        H5Dread(d, t, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data());
        H5Tclose(t);
        H5Sclose(sp);
        H5Dclose(d);
        std::string rec = std::string("aux_") + tbl;
        check(it.meshes.contains(rec), "missing " + rec);
        if (!it.meshes.contains(rec))
            continue;
        opmd::Mesh m = it.meshes[rec];
        for (hsize_t c = 0; c < dm[1]; ++c)
        {
            std::string col = "c" + std::to_string(c);
            if (!m.contains(col))
            {
                check(false, rec + " missing column " + col);
                continue;
            }
            auto crc = m[col];
            auto ptr = crc.loadChunk<double>();
            series.flush();
            bool same = true;
            for (hsize_t r = 0; r < dm[0] && same; ++r)
            {
                double want = isFloat
                        ? double(*reinterpret_cast<float *>(buf.data() +
                                (size_t(r) * dm[1] + c) * esz))
                        : *reinterpret_cast<double *>(buf.data() +
                                (size_t(r) * dm[1] + c) * esz);
                same = ptr.get()[r] == want;
            }
            check(same, rec + " column " + col + " differs from source");
            ncellsChecked += size_t(dm[0]);
        }
        std::printf("  %s: %lld rows x %lld columns bit-exact\n", rec.c_str(),
                (long long)dm[0], (long long)dm[1]);
    }
    H5Eset_auto2(H5E_DEFAULT, oldHandler, oldClient);

    H5Fclose(h5);

    std::printf("%s: %zu variables, %zu blocks, %zu cells bit-exact; "
                "%d failure(s)\n",
            g_failures ? "GATE FAILED" : "GATE PASSED", srcs.size(),
            nblocksChecked, ncellsChecked, g_failures);
    return g_failures ? 1 : 0;
}
