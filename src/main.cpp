// flash2opmd - convert FLASH4.8 classic HDF5 plotfiles to openPMD/BP5.
//
// Layout decisions and dataset semantics: MAPPING.md (verified against the
// FLASH4.8 source and a real LaserSlab octree plotfile). Philosophy as in
// sdf2opmd: native datatypes, nothing dropped silently, provenance kept.
//
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <list>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include <mpi.h>

#include <openPMD/openPMD.hpp>

#include "cxxopts.hpp"
#include "flash_file.hpp"

namespace opmd = openPMD;
using namespace flash2opmd;

namespace
{

struct Opts
{
    std::vector<std::string> input;
    std::string outdir;
    std::string name = "simData_%07T.bp";
    std::vector<std::string> fields;
    std::string compress;
    bool info = false;
    bool quiet = false;
};

std::vector<std::string>
splitCsv(std::string const & s)
{
    std::vector<std::string> out;
    size_t p = 0;
    while (p <= s.size())
    {
        size_t q = s.find(',', p);
        if (q == std::string::npos)
            q = s.size();
        if (q > p)
            out.push_back(s.substr(p, q - p));
        p = q + 1;
    }
    return out;
}

Opts
parseCli(int argc, char * * argv)
{
    Opts o;
    cxxopts::Options opts("flash2opmd",
            "Convert FLASH4.8 HDF5 plotfiles to openPMD (ADIOS2 BP5).\n"
            "One iteration per input plotfile; AMR levels become suffixed\n"
            "mesh records (openPMD multi-grid convention, as in WarpX).");
    // clang-format off
    opts.add_options()
        ("h,help", "print help")
        ("i,input", "plotfile(s) or directories to scan",
            cxxopts::value<std::vector<std::string>>(o.input))
        ("o,outdir", "output directory (default: alongside inputs)",
            cxxopts::value<std::string>(o.outdir))
        ("n,name", "iteration file pattern (default simData_%07T.bp)",
            cxxopts::value<std::string>(o.name))
        ("f,fields", "comma-separated variables (default: all)",
            cxxopts::value<std::string>())
        ("compress", "lossless Blosc compression: cname[:level] with cname "
                     "one of blosclz, lz4, lz4hc, zlib, zstd (default 5); "
                     "needs an ADIOS2 build with Blosc2 support",
            cxxopts::value<std::string>(o.compress))
        ("info", "print plotfile summary and exit")
        ("quiet", "reduce output");
    // clang-format on
    auto res = opts.parse(argc, argv);
    if (res.count("help"))
    {
        std::cout << opts.help() << std::endl;
        std::exit(0);
    }
    if (res.count("fields"))
    {
        o.fields = splitCsv(res["fields"].as<std::string>());
    }
    o.info = res.count("info") > 0;
    o.quiet = res.count("quiet") > 0;
    if (o.input.empty())
        throw std::runtime_error("no input: give -i file(s) or directory");
    if (!o.compress.empty())
    {
        static std::vector<std::string> const names = {
            "blosclz", "lz4", "lz4hc", "zlib", "zstd"};
        std::string cname = o.compress, level;
        auto c = cname.find(':');
        if (c != std::string::npos)
        {
            level = cname.substr(c + 1);
            cname.erase(c);
        }
        if (std::find(names.begin(), names.end(), cname) == names.end())
            throw std::runtime_error("--compress: unknown sub-compressor '"
                    + cname + "'");
        if (!level.empty()
                && (level.size() != 1 || level[0] < '0' || level[0] > '9'))
            throw std::runtime_error("--compress: level must be 0-9");
    }
    return o;
}

std::vector<std::string>
expandInputs(std::vector<std::string> const & in)
{
    std::vector<std::string> out;
    for (auto const & p : in)
    {
        std::error_code ec;
        if (std::filesystem::is_directory(p, ec))
        {
            for (auto const & e : std::filesystem::directory_iterator(p))
            {
                std::string n = e.path().filename().string();
                if (n.find("hdf5_plt_cnt_") != std::string::npos
                        || n.find("hdf5_chk_") != std::string::npos)
                    out.push_back(e.path().string());
            }
        }
        else
            out.push_back(p);
    }
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
}

// FLASH CGS conventions; only what can be stated without guessing.
struct UnitInfo
{
    opmd::unit_representations::AsArray dim{}; // [L, M, T, I, theta, N, J]
    double si = 1.0;
    bool known = false;
};

UnitInfo
unitsFor(std::string const & var)
{
    UnitInfo u;
    if (var == "dens")
    { // g/cm^3 -> kg/m^3 ; order [L, M, T, I, theta, N, J]
        u.dim = {-3., 1., 0., 0., 0., 0., 0.};
        u.si = 1e-3;
        u.known = true;
    }
    else if (var == "pres")
    { // dyne/cm^2 -> Pa
        u.dim = {-1., 1., -2., 0., 0., 0., 0.};
        u.si = 0.1;
        u.known = true;
    }
    return u;
}

// File tile layout [nz, ny, nx] (x fastest) -> C-order buffer for the
// openPMD extent (nx, ny[, nz]) over the first ndim physical axes.
template<typename T>
std::vector<T>
toCOrder(char const * raw, int ndim, int64_t nx, int64_t ny, int64_t nz)
{
    T const * in = reinterpret_cast<T const *>(raw);
    std::vector<T> out;
    if (ndim == 1)
    {
        out.assign(in, in + nx);
    }
    else if (ndim == 2)
    {
        out.resize(size_t(nx) * ny);
        for (int64_t i = 0; i < nx; ++i)
            for (int64_t j = 0; j < ny; ++j)
                out[size_t(i) * ny + j] = in[size_t(j) * nx + i];
    }
    else
    {
        out.resize(size_t(nx) * ny * nz);
        for (int64_t i = 0; i < nx; ++i)
            for (int64_t j = 0; j < ny; ++j)
                for (int64_t k = 0; k < nz; ++k)
                    out[size_t(i) * ny * nz + size_t(j) * nz + k] =
                            in[(size_t(k) * ny + j) * nx + i];
    }
    return out;
}

void
printInfo(FlashFile const & ff, std::string const & path)
{
    std::printf("%s\n", path.c_str());
    std::printf("  FLASH %s | ndim=%d | geometry=%s | time=%g dt=%g nstep=%ld\n",
            ff.flashVersion.c_str(), ff.ndim, ff.geometry.c_str(), ff.time,
            ff.dt, (long)ff.nstep);
    std::printf("  blocks=%lld leaves=%lld cells/block=(%lld,%lld,%lld)\n",
            (long long)ff.nblocks, (long long)ff.leaves.size(), (long long)ff.nb[0],
            (long long)ff.nb[1], (long long)ff.nb[2]);
    std::map<int, int> hist;
    for (auto const & l : ff.leaves)
        ++hist[l.level];
    std::printf("  levels:");
    for (auto const & [L, n] : hist)
        std::printf(" %d:%d", L, n);
    std::printf("\n  variables:");
    for (auto const & v : ff.varNames)
        std::printf(" %s", v.c_str());
    std::printf("\n");
}

} // namespace

int
main(int argc, char * * argv)
{
    MPI_Init(&argc, &argv);
    int rank = 0, size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    try
    {
        Opts o = parseCli(argc, argv);
        auto files = expandInputs(o.input);
        if (files.empty())
            throw std::runtime_error("no plotfiles found");

        if (o.info)
        {
            if (rank == 0)
                for (auto const & f : files)
                {
                    FlashFile ff(f);
                    printInfo(ff, f);
                }
            MPI_Finalize();
            return 0;
        }

        std::string outdir = o.outdir;
        if (outdir.empty())
            outdir = std::filesystem::path(files.front()).parent_path();
        if (rank == 0)
            std::filesystem::create_directories(outdir);
        MPI_Barrier(MPI_COMM_WORLD);

        std::string config = "{}";
        if (!o.compress.empty())
        {
            std::string cname = o.compress, level = "5";
            auto c = cname.find(':');
            if (c != std::string::npos)
            {
                level = cname.substr(c + 1);
                cname.erase(c);
            }
            config = R"({"adios2":{"dataset":{"operators":[{"type":"blosc","parameters":{)"
                     R"("cname":")" + cname + R"(","clevel":")" + level
                     + R"(","doshuffle":"BLOSC_SHUFFLE"}}]}}})";
            if (rank == 0)
                std::printf("== compress: blosc cname=%s clevel=%s "
                            "doshuffle=BLOSC_SHUFFLE (lossless)\n",
                        cname.c_str(), level.c_str());
        }

        opmd::Series series(
                (std::filesystem::path(outdir) / o.name).string(),
                opmd::Access::CREATE, MPI_COMM_WORLD, config);
        series.setIterationEncoding(opmd::IterationEncoding::fileBased);
        series.setAuthor("flash2opmd");
        series.setSoftware("flash2opmd", "0.1.0 + FLASH-HDF5 format 9");

        std::set<int64_t> seenIter;
        for (auto const & path : files)
        {
            FlashFile ff(path);

            if (std::find(seenIter.begin(), seenIter.end(), ff.nstep)
                    != seenIter.end())
                throw std::runtime_error(
                        "duplicate nstep in input list - cannot map to "
                        "unique openPMD iterations");
            seenIter.insert(ff.nstep);

            if (rank == 0 && !o.quiet)
                printInfo(ff, path);

            if (rank == 0)
                for (auto const & extra : ff.unhandledDatasets(
                            {"RayData", "ProtonData"}))
                    std::printf("  NOTE: root dataset '%s' is not part of "
                                "the mesh/scalar model handled by v1 and "
                                "was NOT converted\n",
                            extra.c_str());

            if (rank == 0 && ff.hasParticleData())
                std::printf("  NOTE: %s contains FLASH particle data; "
                            "particle conversion is not implemented yet - "
                            "particle datasets are NOT in the output\n",
                        std::filesystem::path(path).filename().string().c_str());

            auto const origin = ff.origin();

            std::vector<int> levels;
            for (auto const & l : ff.leaves)
                if (std::find(levels.begin(), levels.end(), l.level)
                        == levels.end())
                    levels.push_back(l.level);
            std::sort(levels.begin(), levels.end());
            int const L0 = levels.front();

            opmd::Iteration & it = series.iterations[ff.nstep];
            it.setTime(ff.time);
            it.setDt(ff.dt);
            it.setTimeUnitSI(1.0); // FLASH times are seconds

            // provenance
            if (rank == 0)
            {
                it.setAttribute("flash_file",
                        std::filesystem::path(path).filename().string());
                it.setAttribute("flash_geometry", ff.geometry);
                it.setAttribute("flash_dimensionality", int32_t(ff.ndim));
                it.setAttribute("flash_nstep", int32_t(ff.nstep));
                it.setAttribute("flash_version", ff.flashVersion);
                it.setAttribute("flash_setup_call", ff.setupCall);
                for (auto const & sp : ff.fileScalars())
                {
                    std::string nm = "scalar_" + sp.name;
                    switch (sp.kind)
                    {
                    case RuntimeParam::Int:
                    case RuntimeParam::Bool:
                        it.setAttribute(nm,
                                int32_t(sp.kind == RuntimeParam::Int ? sp.i
                                                                     : sp.b));
                        break;
                    case RuntimeParam::Real:
                        it.setAttribute(nm, sp.r);
                        break;
                    case RuntimeParam::Str:
                        it.setAttribute(nm, sp.s);
                        break;
                    }
                }
                for (auto const & rp : ff.runtimeParams())
                {
                    std::string nm = "rtp_" + rp.name;
                    switch (rp.kind)
                    {
                    case RuntimeParam::Int:
                        it.setAttribute(nm, int32_t(rp.i));
                        break;
                    case RuntimeParam::Real:
                        it.setAttribute(nm, rp.r);
                        break;
                    case RuntimeParam::Str:
                        it.setAttribute(nm, rp.s);
                        break;
                    case RuntimeParam::Bool:
                        it.setAttribute(nm, int32_t(rp.b ? 1 : 0));
                        break;
                    }
                }
            }

            // axis labels / geometry
            std::vector<std::string> labels;
            bool cyl = ff.geometry.find("cylindrical") != std::string::npos;
            if (cyl && ff.ndim == 2)
                labels = {"r", "z"};
            else if (cyl && ff.ndim == 3)
                throw std::runtime_error(
                        "3D cylindrical geometry not supported yet: " + path);
            else if (ff.ndim == 1)
                labels = {"x"};
            else if (ff.ndim == 2)
                labels = {"x", "y"};
            else
                labels = {"x", "y", "z"};

            // theta wedge (2D cylindrical runs): constant extent in dim 2
            if (cyl && ff.ndim == 2 && ff.thetaWedge > 0 && rank == 0)
                it.setAttribute("flash_theta_wedge_rad", ff.thetaWedge);

            // openPMD storeChunk does not copy: buffers must outlive
            // flush(). Keep every chunk buffer until the iteration is
            // written out.
            std::list<std::vector<float>> keepF;
            std::list<std::vector<double>> keepD;
            for (auto const & var : ff.varNames)
            {
                if (!o.fields.empty()
                        && std::find(o.fields.begin(), o.fields.end(), var)
                                == o.fields.end())
                    continue;
                if (!ff.hasVar(var))
                {
                    if (rank == 0)
                        std::printf("  note: '%s' listed in unknown names "
                                    "but has no dataset; skipped\n",
                                var.c_str());
                    continue;
                }
                int const dt = ff.dtype(var);
                auto odtype = dt == 0 ? opmd::determineDatatype<float>()
                                      : opmd::determineDatatype<double>();
                UnitInfo u = unitsFor(var);

                for (int level : levels)
                {

                    auto cell = ff.cellSize(level);
                    auto ext = ff.levelExtent(level, origin);
                    std::string recName =
                            var + (level == L0 ? "" : "_" + std::to_string(level));

                    opmd::Mesh mesh = it.meshes[recName];
                    mesh.setGeometry(cyl && ff.ndim == 2
                                    ? opmd::Mesh::Geometry::cylindrical
                                    : opmd::Mesh::Geometry::cartesian);
                    mesh.setAxisLabels(labels);
                    std::vector<double> sp_SI(ff.ndim), off_SI(ff.ndim);
                    for (int a = 0; a < ff.ndim; ++a)
                    {
                        sp_SI[a] = cell[a] * 1e-2; // FLASH length unit: cm
                        off_SI[a] = origin[a] * 1e-2;
                    }
                    mesh.setGridSpacing(sp_SI);
                    mesh.setGridGlobalOffset(off_SI);
                    mesh.setGridUnitSI(1.0);
                    mesh.setDataOrder(opmd::Mesh::DataOrder::C);
                    mesh.setUnitDimension(u.dim);
                    mesh.setUnitSI(u.si);
                    if (!u.known)
                        mesh.setAttribute("units_note",
                                std::string("FLASH CGS convention; units for "
                                            "'")
                                        + var
                                        + "' not documented - left "
                                          "dimensionless on purpose");
                    mesh.setAttribute("flash_level", double(level));
                    mesh.setAttribute("flash_variable", var);

                    opmd::RecordComponent rc =
                            mesh[opmd::MeshRecordComponent::SCALAR];
                    opmd::Extent extent;
                    for (int a = 0; a < ff.ndim; ++a)
                        extent.push_back(uint64_t(ext[a]));
                    rc.resetDataset(opmd::Dataset(odtype, extent));

                    for (size_t li = 0; li < ff.leaves.size(); ++li)
                    {
                        auto const & leaf = ff.leaves[li];
                        if (leaf.level != level || int64_t(li) % size != rank)
                            continue;
                        auto off = ff.levelOffset(leaf, origin, cell);
                        auto raw = ff.readBlock(var, leaf);
                        opmd::Offset offset;
                        opmd::Extent chunk;
                        for (int a = 0; a < ff.ndim; ++a)
                        {
                            offset.push_back(uint64_t(off[a]));
                            chunk.push_back(uint64_t(ff.nb[a]));
                        }
                        if (dt == 0)
                        {
                            keepF.emplace_back(toCOrder<float>(raw.data(),
                                    ff.ndim, ff.nb[0], ff.nb[1], ff.nb[2]));
                            rc.storeChunk(keepF.back(), std::move(offset),
                                    std::move(chunk));
                        }
                        else
                        {
                            keepD.emplace_back(toCOrder<double>(raw.data(),
                                    ff.ndim, ff.nb[0], ff.nb[1], ff.nb[2]));
                            rc.storeChunk(keepD.back(), std::move(offset),
                                    std::move(chunk));
                        }
                    }
                }

                // FLASH's own global extrema, kept as provenance
                if (rank == 0)
                {
                    double mn = ff.attrMin(var), mx = ff.attrMax(var);
                    for (int level : levels)
                    {
                        std::string recName = var
                                + (level == L0 ? ""
                                               : "_" + std::to_string(level));
                        it.meshes[recName].setAttribute(
                                "flash_minimum", mn);
                        it.meshes[recName].setAttribute(
                                "flash_maximum", mx);
                    }
                }
            }

            // append tables written in-situ by laser/proton builds
            for (auto const & tbl : {std::pair<std::string, std::string>(
                         "RayData", "c"),
                     std::pair<std::string, std::string>("ProtonData", "p")})
            {
                if (!ff.hasTable(tbl.first))
                    continue;
                int64_t nrow = 0, ncol = 0;
                auto data = rank == 0 ? ff.readTable(tbl.first, nrow, ncol)
                                      : std::vector<double>{};
                if (nrow == 0)
                    continue;
                opmd::Mesh m = it.meshes["aux_" + tbl.first];
                m.setGeometry(opmd::Mesh::Geometry::cartesian);
                m.setAxisLabels({"index"});
                m.setGridSpacing(std::vector<double>{1.0});
                m.setGridGlobalOffset(std::vector<double>{0.0});
                m.setGridUnitSI(1.0);
                m.setDataOrder(opmd::Mesh::DataOrder::C);
                m.setAttribute("flash_note",
                        std::string("in-situ appended FLASH table '")
                                + tbl.first + "'; columns are FLASH's "
                                              "internal diagnostic order");
                for (int64_t c = 0; c < ncol; ++c)
                {
                    opmd::MeshRecordComponent rc =
                            m[tbl.second + std::to_string(c)];
                    rc.resetDataset(opmd::Dataset(
                            opmd::determineDatatype<double>(),
                            opmd::Extent{uint64_t(nrow)}));
                    if (rank == 0)
                    {
                        keepD.emplace_back(size_t(nrow));
                        for (int64_t r = 0; r < nrow; ++r)
                            keepD.back()[size_t(r)] =
                                    data[size_t(r) * ncol + c];
                        rc.storeChunk(keepD.back(), opmd::Offset{0},
                                opmd::Extent{uint64_t(nrow)});
                    }
                }
            }

            series.flush(); // iteration complete
            keepF.clear();
            keepD.clear();
            if (rank == 0 && !o.quiet)
                std::printf("  -> iteration %lld written\n",
                        (long long)ff.nstep);
        }

        series.close();
        MPI_Barrier(MPI_COMM_WORLD);
        if (rank == 0)
            std::printf("done: %zu iteration(s) in %s\n", seenIter.size(),
                    outdir.c_str());
    }
    catch (std::exception const & e)
    {
        std::fprintf(stderr, "flash2opmd: %s\n", e.what());
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    MPI_Finalize();
    return 0;
}
