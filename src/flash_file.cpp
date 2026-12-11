#include "flash_file.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <set>
#include <stdexcept>

namespace flash2opmd
{
namespace
{

constexpr size_t NAME_LEN = 80;

std::string
trim(std::string const & s)
{
    // note: explicit length - a plain " \t\0" literal would end at the NUL
    static std::string const ws = std::string(" \t\0", 3);
    size_t b = s.find_first_not_of(ws);
    if (b == std::string::npos)
        return "";
    size_t e = s.find_last_not_of(ws);
    return s.substr(b, e - b + 1);
}

[[noreturn]] void
fail(std::string const & what, std::string const & path)
{
    throw std::runtime_error(path + ": " + what);
}

// Read a 1-D compound ["name","value"] numeric table (ints/reals).
// Member matching by name tolerates FLASH's exact struct layout.
template<typename T>
std::vector<std::pair<std::string, T>>
readNumTable(hid_t file, char const * dset, std::string const & path)
{
    hid_t d = H5Dopen2(file, dset, H5P_DEFAULT);
    if (d < 0)
        return {};
    struct Row
    {
        char name[NAME_LEN];
        T value;
    };
    hid_t mt = H5Tcreate(H5T_COMPOUND, sizeof(Row));
    hid_t st = H5Tcopy(H5T_C_S1);
    H5Tset_size(st, NAME_LEN);
    H5Tset_strpad(st, H5T_STR_NULLPAD);
    H5Tinsert(mt, "name", offsetof(Row, name), st);
    hid_t vt = std::is_floating_point_v<T> ? H5Tcopy(H5T_NATIVE_DOUBLE)
                                           : H5Tcopy(H5T_NATIVE_INT);
    H5Tinsert(mt, "value", offsetof(Row, value), vt);

    hid_t sp = H5Dget_space(d);
    hsize_t n = 0;
    H5Sget_simple_extent_dims(sp, &n, nullptr);
    std::vector<Row> buf(n);
    herr_t ok = H5Dread(d, mt, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data());
    if (ok < 0)
        fail(std::string("cannot read ") + dset, path);
    std::vector<std::pair<std::string, T>> out;
    for (auto const & r : buf)
    {
        std::string nm = trim(std::string(r.name, NAME_LEN));
        if (nm.empty() || nm == "dummy") // FLASH padding filler
            continue;
        out.emplace_back(nm, r.value);
    }
    H5Tclose(vt);
    H5Tclose(mt);
    H5Tclose(st);
    H5Sclose(sp);
    H5Dclose(d);
    return out;
}

// Same for string-valued tables.
std::vector<std::pair<std::string, std::string>>
readStrTable(hid_t file, char const * dset, std::string const & path)
{
    hid_t d = H5Dopen2(file, dset, H5P_DEFAULT);
    if (d < 0)
        return {};
    struct Row
    {
        char name[NAME_LEN];
        char value[NAME_LEN];
    };
    hid_t st = H5Tcopy(H5T_C_S1);
    H5Tset_size(st, NAME_LEN);
    H5Tset_strpad(st, H5T_STR_NULLPAD);
    hid_t mt = H5Tcreate(H5T_COMPOUND, sizeof(Row));
    H5Tinsert(mt, "name", offsetof(Row, name), st);
    H5Tinsert(mt, "value", offsetof(Row, value), st);
    hid_t sp = H5Dget_space(d);
    hsize_t n = 0;
    H5Sget_simple_extent_dims(sp, &n, nullptr);
    std::vector<Row> buf(n);
    herr_t ok = H5Dread(d, mt, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data());
    if (ok < 0)
        fail(std::string("cannot read ") + dset, path);
    std::vector<std::pair<std::string, std::string>> out;
    for (auto const & r : buf)
    {
        std::string nm = trim(std::string(r.name, NAME_LEN));
        if (nm.empty() || nm == "dummy")
            continue;
        out.emplace_back(nm, trim(std::string(r.value, NAME_LEN)));
    }
    H5Tclose(mt);
    H5Tclose(st);
    H5Sclose(sp);
    H5Dclose(d);
    return out;
}

template<typename T>
T
lookup(std::vector<std::pair<std::string, T>> const & t, std::string const & k,
        T dflt)
{
    auto it = std::find_if(t.begin(), t.end(),
            [&](auto const & e) { return e.first == k; });
    return it == t.end() ? dflt : it->second;
}

// Read a full numeric dataset into doubles (small block-table datasets).
std::vector<double>
readDoubles(hid_t file, char const * name, std::string const & path)
{
    hid_t d = H5Dopen2(file, name, H5P_DEFAULT);
    if (d < 0)
        fail(std::string("missing dataset '") + name + "'", path);
    hid_t native = H5Dget_type(d);
    hid_t mem = H5Tget_native_type(native, H5T_DIR_ASCEND);
    hid_t sp = H5Dget_space(d);
    hsize_t count = 0;
    H5Sget_simple_extent_dims(sp, nullptr, nullptr);
    {
        int nd = H5Sget_simple_extent_ndims(sp);
        std::vector<hsize_t> dims(nd);
        H5Sget_simple_extent_dims(sp, dims.data(), nullptr);
        count = 1;
        for (auto v : dims)
            count *= v;
    }
    size_t esz = H5Tget_size(mem);
    H5T_class_t cls = H5Tget_class(mem);
    std::vector<double> out(count);
    if (cls == H5T_FLOAT)
    {
        if (esz <= 8)
        {
            std::vector<char> b(count * esz);
            H5Dread(d, mem, H5S_ALL, H5S_ALL, H5P_DEFAULT, b.data());
            for (hsize_t i = 0; i < count; ++i)
                out[i] = esz == 4
                        ? double(*reinterpret_cast<float *>(b.data()
                                                + i * esz))
                        : double(*reinterpret_cast<double *>(b.data()
                                                + i * esz));
        }
        else
            fail(std::string("wide float in ") + name, path);
    }
    else if (cls == H5T_INTEGER)
    {
        std::vector<char> b(count * esz);
        H5Dread(d, mem, H5S_ALL, H5S_ALL, H5P_DEFAULT, b.data());
        for (hsize_t i = 0; i < count; ++i)
        {
            char const * p = b.data() + i * esz;
            if (esz == 4)
                out[i] = double(*reinterpret_cast<const int32_t *>(p));
            else if (esz == 8)
                out[i] = double(*reinterpret_cast<const int64_t *>(p));
            else
                out[i] = esz == 2
                        ? double(*reinterpret_cast<const int16_t *>(p))
                        : double(*reinterpret_cast<const int8_t *>(p));
        }
    }
    else
        fail(std::string("non-numeric block table: ") + name, path);
    H5Tclose(native);
    H5Tclose(mem);
    H5Sclose(sp);
    H5Dclose(d);
    return out;
}

} // namespace

FlashFile::
FlashFile(std::string const & path)
{
    file_ = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    if (file_ < 0)
        fail("cannot open HDF5 file", path);

    auto reals = readNumTable<double>(file_, "real scalars", path);
    auto ints = readNumTable<int>(file_, "integer scalars", path);
    auto strs = readStrTable(file_, "string scalars", path);
    time = lookup(reals, "time", 0.0);
    dt = lookup(reals, "dt", 0.0);
    nstep = lookup(ints, "nstep", 0);
    ndim = (int)lookup(ints, "dimensionality", 3);
    geometry = lookup(strs, std::string("geometry"), std::string("cartesian"));
    nb[0] = lookup(ints, "nxb", 1);
    nb[1] = lookup(ints, "nyb", 1);
    nb[2] = lookup(ints, "nzb", 1);

    // sim info: two members of interest from one compound row
    {
        struct Mem
        {
            char ver[80];
            char setup[400];
        };
        hid_t d = H5Dopen2(file_, "sim info", H5P_DEFAULT);
        if (d >= 0)
        {
            hid_t mt = H5Tcreate(H5T_COMPOUND, sizeof(Mem));
            hid_t st = H5Tcopy(H5T_C_S1);
            H5Tset_size(st, 80);
            H5Tinsert(mt, "flash version", offsetof(Mem, ver), st);
            hid_t st2 = H5Tcopy(H5T_C_S1);
            H5Tset_size(st2, 400);
            H5Tinsert(mt, "setup call", offsetof(Mem, setup), st2);
            Mem m{};
            if (H5Dread(d, mt, H5S_ALL, H5S_ALL, H5P_DEFAULT, &m) >= 0)
            {
                flashVersion = trim(std::string(m.ver, 80));
                setupCall = trim(std::string(m.setup, 400));
            }
            H5Tclose(st2);
            H5Tclose(st);
            H5Tclose(mt);
            H5Dclose(d);
        }
    }

    // variable labels
    {
        hid_t d = H5Dopen2(file_, "unknown names", H5P_DEFAULT);
        if (d < 0)
            fail("no 'unknown names' - not a FLASH plotfile?", path);
        hid_t ft = H5Dget_type(d);
        size_t len = H5Tget_size(ft);
        hid_t sp = H5Dget_space(d);
        int nd = H5Sget_simple_extent_ndims(sp);
        std::vector<hsize_t> dims(nd);
        H5Sget_simple_extent_dims(sp, dims.data(), nullptr);
        hsize_t n = dims[0];
        std::vector<char> buf(n * len);
        H5Dread(d, ft, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data());
        for (hsize_t i = 0; i < n; ++i)
        {
            std::string nm = trim(std::string(buf.data() + i * len, len));
            if (!nm.empty())
                varNames.push_back(nm);
        }
        H5Tclose(ft);
        H5Sclose(sp);
        H5Dclose(d);
    }

    // block tables
    auto ntype = readDoubles(file_, "node type", path);
    auto level = readDoubles(file_, "refine level", path);
    auto bbox = readDoubles(file_, "bounding box", path); // [nblk][nd][2]
    nblocks = (int64_t)ntype.size();
    if ((int64_t)level.size() != nblocks || bbox.size() != (size_t)nblocks * 3 * 2)
        fail("inconsistent block tables", path);
    for (int64_t b = 0; b < nblocks; ++b)
    {
        if (originAll.empty())
            originAll.assign(ndim, 0.0);
        for (int a = 0; a < ndim; ++a)
        {
            double c0 = bbox[(b * 3 + a) * 2 + 0];
            double c1 = bbox[(b * 3 + a) * 2 + 1];
            double lo = std::min(c0, c1);
            if (b == 0 || lo < originAll[a])
                originAll[a] = lo;
        }
        if (int(ntype[b]) != 1)
            continue;
        LeafGeom g;
        g.block = b;
        g.level = int(level[b]);
        g.lo.resize(ndim);
        g.hi.resize(ndim);
        for (int a = 0; a < ndim; ++a)
        {
            double c0 = bbox[(b * 3 + a) * 2 + 0];
            double c1 = bbox[(b * 3 + a) * 2 + 1];
            g.lo[a] = std::min(c0, c1);
            g.hi[a] = std::max(c0, c1);
        }
        leaves.push_back(std::move(g));
    }
    if (leaves.empty())
        fail("no leaf blocks", path);
    if (ndim < 3)
    { // dim 2 of the (always 3-D) bounding box carries the theta wedge
        int64_t const b = leaves.front().block;
        thetaWedge = std::fabs(bbox[(b * 3 + 2) * 2 + 1]
                - bbox[(b * 3 + 2) * 2 + 0]);
    }
}

FlashFile::
~FlashFile()
{
    if (file_ >= 0)
        H5Fclose(file_);
}

bool
FlashFile::
hasParticleData() const
{
    // FLASH writes particle fields in checkpoints as datasets whose names
    // start with "part_" plus the index tables "particle element ids" /
    // "particle mass" etc.
    const char *markers[] = {"particle element ids", "particle mass",
            "particle time", "part_x", "part_y", "part_z"};
    for (auto m : markers)
    {
        htri_t ok = H5Lexists(file_, m, H5P_DEFAULT);
        if (ok > 0)
            return true;
    }
    // generic sweep over root links for part_* datasets
    struct Ctx { bool found; } ctx{false};
    H5Literate(file_, H5_INDEX_NAME, H5_ITER_NATIVE, nullptr,
            +[](hid_t, const char *name, const H5L_info_t *, void *op) -> herr_t
            {
                auto *c = static_cast<Ctx *>(op);
                if (strncmp(name, "part_", 5) == 0)
                {
                    c->found = true;
                    return 1; // stop
                }
                return 0;
            },
            &ctx);
    return ctx.found;
}

namespace {
// table rows are {"name" S80, "value" ...} in ANY member order: locate
// members by name (logical scalars stores value first!)
void
readAnyScalars(hid_t file, char const *table,
        std::vector<RuntimeParam> &out)
{
    if (H5Lexists(file, table, H5P_DEFAULT) <= 0)
        return; // optional table; probe silently
    hid_t d = H5Dopen2(file, table, H5P_DEFAULT);
    if (d < 0)
        return;
    hid_t t = H5Dget_type(d);
    if (H5Tget_class(t) != H5T_COMPOUND)
    {
        H5Tclose(t);
        H5Dclose(d);
        return;
    }
    hid_t sp = H5Dget_space(d);
    hsize_t n = 0;
    H5Sget_simple_extent_dims(sp, &n, nullptr);
    size_t nmOff = 0, vOff = 0, total = H5Tget_size(t);
    H5T_class_t vclass = H5T_NO_CLASS;
    size_t vlen = 0;
    for (unsigned m = 0; m < H5Tget_nmembers(t); ++m)
    {
        char *mname = H5Tget_member_name(t, m);
        hid_t mt = H5Tget_member_type(t, m);
        if (std::string(mname) == "name")
            nmOff = H5Tget_member_offset(t, m);
        else if (std::string(mname) == "value")
        {
            vOff = H5Tget_member_offset(t, m);
            vclass = H5Tget_class(mt);
            vlen = H5Tget_size(mt);
        }
        free(mname);
        H5Tclose(mt);
    }
    std::vector<char> buf(size_t(n) * total);
    if (vclass != H5T_NO_CLASS
            && H5Dread(d, t, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf.data()) >= 0)
    {
        for (hsize_t i = 0; i < n; ++i)
        {
            char const *row = buf.data() + size_t(i) * total;
            std::string nm = trim(std::string(row + nmOff, 80));
            if (nm.empty() || nm == "dummy")
                continue;
            RuntimeParam rp;
            rp.name = nm;
            char const *vp = row + vOff;
            if (vclass == H5T_FLOAT && vlen == 8)
            {
                std::memcpy(&rp.r, vp, 8);
                rp.kind = RuntimeParam::Real;
            }
            else if (vclass == H5T_FLOAT && vlen == 4)
            {
                float x;
                std::memcpy(&x, vp, 4);
                rp.r = double(x);
                rp.kind = RuntimeParam::Real;
            }
            else if (vclass == H5T_INTEGER)
            {
                int32_t x = 0;
                if (vlen <= 4)
                    std::memcpy(&x, vp, vlen);
                else
                {
                    long long ll;
                    std::memcpy(&ll, vp, sizeof(ll));
                    x = int32_t(ll);
                }
                rp.i = x;
                rp.kind = RuntimeParam::Int;
            }
            else if (vclass == H5T_STRING)
            {
                rp.s = trim(std::string(vp, vlen));
                rp.kind = RuntimeParam::Str;
            }
            else
                continue;
            out.push_back(std::move(rp));
        }
    }
    H5Tclose(t);
    H5Sclose(sp);
    H5Dclose(d);
}
} // namespace

std::vector<RuntimeParam>
FlashFile::
fileScalars() const
{
    std::vector<RuntimeParam> out;
    for (char const *t : {"real scalars", "integer scalars",
                           "logical scalars", "string scalars"})
        readAnyScalars(file_, t, out);
    return out;
}

std::vector<std::string>
FlashFile::
unhandledDatasets(std::vector<std::string> const &handled) const
{
    // grid model + metadata fully consumed by the converter or by
    // fileScalars()/runtimeParams():
    static std::set<std::string> const standard = {
            "unknown names",      "bounding box",     "refine level",
            "node type",          "bflags",           "block size",
            "coordinates",        "gid",              "processor number",
            "which child",        "file format",      "file path",
            "geometry",           "simulation",       "sim info",
            "real scalars",       "integer scalars",  "logical scalars",
            "string scalars",     "real runtime parameters",
            "integer runtime parameters",
            "logical runtime parameters",
            "string runtime parameters",
            "runtime parameter info", "scalar array table"};
    std::set<std::string> skip = standard;
    for (auto const &v : varNames)
        skip.insert(v);
    for (auto const &h : handled)
        skip.insert(h);
    struct Ctx
    {
        std::set<std::string> const *skip;
        std::vector<std::string> *out;
    } ctx{&skip, new std::vector<std::string>};
    H5Literate(file_, H5_INDEX_NAME, H5_ITER_INC, nullptr,
            +[](hid_t, const char *name, const H5L_info_t *, void *op) -> herr_t
            {
                auto *c = static_cast<Ctx *>(op);
                std::string n(name);
                if (c->skip->count(n))
                    return 0;
                // particle fields are reported by hasParticleData()
                if (n.rfind("part_", 0) == 0 || n.rfind("particle ", 0) == 0)
                    return 0;
                c->out->push_back(n);
                return 0;
            },
            &ctx);
    std::vector<std::string> out;
    out.swap(*ctx.out);
    delete ctx.out;
    return out;
}

int
FlashFile::
minLevel() const
{
    int m = leaves[0].level;
    for (auto const & l : leaves)
        m = std::min(m, l.level);
    return m;
}

std::vector<double>
FlashFile::
origin() const
{
    return originAll;
}

std::vector<double>
FlashFile::
cellSize(int level) const
{
    std::vector<double> c(ndim, -1.0);
    for (auto const & l : leaves)
    {
        if (l.level != level)
            continue;
        for (int a = 0; a < ndim; ++a)
        {
            double cell = (l.hi[a] - l.lo[a]) / double(nb[a]);
            if (c[a] < 0)
                c[a] = cell;
            else if (std::fabs(cell - c[a])
                    > 1e-3 * std::fabs(c[a])) // float32 bboxes
                throw std::runtime_error(
                        "blocks of level " + std::to_string(level)
                        + " disagree on cell size along axis "
                        + std::to_string(a)
                        + "; this grid is not a uniform AMR lattice");
        }
    }
    return c;
}

std::vector<int64_t>
FlashFile::
levelOffset(LeafGeom const & l, std::vector<double> const & org,
        std::vector<double> const & cell) const
{
    std::vector<int64_t> off(ndim);
    for (int a = 0; a < ndim; ++a)
    {
        double x = (l.lo[a] - org[a]) / cell[a];
        off[a] = int64_t(std::lround(x));
        if (std::fabs(x - double(off[a])) > 1e-2)
            throw std::runtime_error(
                    "block at level " + std::to_string(l.level)
                    + " is not aligned to the level grid (axis "
                    + std::to_string(a) + ")");
    }
    return off;
}

std::vector<int64_t>
FlashFile::
levelExtent(int level, std::vector<double> const & org) const
{
    std::vector<double> cell = cellSize(level);
    std::vector<int64_t> ext(ndim, 0);
    for (auto const & l : leaves)
    {
        if (l.level != level)
            continue;
        auto off = levelOffset(l, org, cell);
        for (int a = 0; a < ndim; ++a)
            ext[a] = std::max(ext[a], off[a] + nb[a]);
    }
    return ext;
}

bool
FlashFile::
hasVar(std::string const & var) const
{
    return H5Lexists(file_, var.c_str(), H5P_DEFAULT) > 0;
}

int
FlashFile::
dtype(std::string const & var) const
{
    hid_t d = H5Dopen2(file_, var.c_str(), H5P_DEFAULT);
    if (d < 0)
        fail("variable dataset missing: " + var, "");
    hid_t t = H5Dget_type(d);
    int rc = H5Tget_size(t) == 4 ? 0 : 1;
    H5Tclose(t);
    H5Dclose(d);
    return rc;
}

size_t
FlashFile::
elemSize(std::string const & var) const
{
    return dtype(var) == 0 ? 4u : 8u;
}

double
FlashFile::
attrMinMax(std::string const & var, char const * which) const
{
    hid_t d = H5Dopen2(file_, var.c_str(), H5P_DEFAULT);
    if (d < 0)
        fail("variable dataset missing: " + var, "");
    hid_t a = H5Aopen(d, which, H5P_DEFAULT);
    double v = 0;
    if (a >= 0)
    {
        // FLASH stores ["minimum"|"maximum"] as a 2-element float array:
        // {extremum value, block index}. Reduce properly over elements.
        hid_t at = H5Aget_space(a);
        hsize_t cnt = 0;
        H5Sget_simple_extent_dims(at, &cnt, nullptr);
        hid_t nat = H5Aget_type(a);
        size_t esz = H5Tget_size(nat);
        bool isFloat = H5Tget_class(nat) == H5T_FLOAT && esz == 4;
        std::vector<double> vals(cnt, 0.0);
        if (isFloat)
        {
            std::vector<float> tmp(cnt);
            H5Aread(a, H5T_NATIVE_FLOAT, tmp.data());
            for (size_t e = 0; e < cnt; ++e)
                vals[e] = double(tmp[e]);
        }
        else
            H5Aread(a, H5T_NATIVE_DOUBLE, vals.data());
        bool wantMin = std::string(which) == "minimum";
        v = wantMin ? std::numeric_limits<double>::infinity()
                    : -std::numeric_limits<double>::infinity();
        for (size_t e = 0; e < cnt / 2 * 2; e += 2) // pairs (value, block)
        {
            if (wantMin)
                v = std::min(v, vals[e]);
            else
                v = std::max(v, vals[e]);
        }
        if (cnt == 1)
            v = vals[0];
        H5Tclose(nat);
        H5Sclose(at);
        H5Aclose(a);
    }
    H5Dclose(d);
    return v;
}

double
FlashFile::
attrMin(std::string const & var) const
{
    return attrMinMax(var, "minimum");
}

double
FlashFile::
attrMax(std::string const & var) const
{
    return attrMinMax(var, "maximum");
}

std::vector<char>
FlashFile::
readBlock(std::string const & var, LeafGeom const & l) const
{
    hid_t d = H5Dopen2(file_, var.c_str(), H5P_DEFAULT);
    if (d < 0)
        fail("variable dataset missing: " + var, "");
    hid_t sp = H5Dget_space(d);
    hsize_t dims[4];
    H5Sget_simple_extent_dims(sp, dims, nullptr); // [nblk, nz, ny, nx]
    hsize_t start[4] = {hsize_t(l.block), 0, 0, 0};
    hsize_t count[4] = {1, dims[1], dims[2], dims[3]};
    H5Sselect_hyperslab(sp, H5S_SELECT_SET, start, nullptr, count, nullptr);
    hsize_t mshape[4] = {1, dims[1], dims[2], dims[3]};
    hid_t msp = H5Screate_simple(4, mshape, nullptr);
    size_t esz = elemSize(var);
    std::vector<char> buf(size_t(dims[1]) * dims[2] * dims[3] * esz);
    hid_t native = H5Dget_type(d);
    herr_t ok = H5Dread(d, native, msp, sp, H5P_DEFAULT, buf.data());
    H5Tclose(native);
    H5Sclose(msp);
    H5Sclose(sp);
    H5Dclose(d);
    if (ok < 0)
        fail("read failed for variable " + var, "");
    return buf;
}

bool
FlashFile::
hasTable(std::string const & name) const
{
    return H5Lexists(file_, name.c_str(), H5P_DEFAULT) > 0;
}

std::vector<double>
FlashFile::
readTable(std::string const & name, int64_t & nrow, int64_t & ncol) const
{
    hid_t d = H5Dopen2(file_, name.c_str(), H5P_DEFAULT);
    if (d < 0)
        return {};
    hid_t sp = H5Dget_space(d);
    hsize_t dims[2] = {0, 0};
    H5Sget_simple_extent_dims(sp, dims, nullptr);
    nrow = int64_t(dims[0]);
    ncol = int64_t(dims[1]);
    std::vector<double> out(size_t(nrow) * ncol);
    hid_t t = H5Dget_type(d);
    hid_t mem = H5Tget_native_type(t, H5T_DIR_ASCEND);
    H5Dread(d, mem, H5S_ALL, H5S_ALL, H5P_DEFAULT, out.data());
    H5Tclose(mem);
    H5Tclose(t);
    H5Sclose(sp);
    H5Dclose(d);
    return out;
}

std::vector<RuntimeParam>
FlashFile::
runtimeParams() const
{
    std::vector<RuntimeParam> out;
    for (auto const & [n, v] : readNumTable<int>(file_,
            "integer runtime parameters", ""))
        out.push_back({n, RuntimeParam::Int, long(v), 0, "", false});
    for (auto const & [n, v] : readNumTable<double>(file_,
            "real runtime parameters", ""))
        out.push_back({n, RuntimeParam::Real, 0, v, "", false});
    for (auto const & [n, v] : readStrTable(file_,
            "string runtime parameters", ""))
        out.push_back({n, RuntimeParam::Str, 0, 0, v, false});
    for (auto const & [n, v] : readNumTable<int>(file_,
            "logical runtime parameters", ""))
        out.push_back({n, RuntimeParam::Bool, 0, 0, "", v != 0});
    return out;
}

} // namespace flash2opmd
