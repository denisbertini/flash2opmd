#pragma once
//
// Reader for FLASH4.8 classic "format 9" flat HDF5 plotfiles.
//
// Dataset and scalar names verified against the FLASH4.8 source
// (source/IO/IOMain/hdf5/) and against a real LaserSlab plotfile; see
// MAPPING.md. Everything lives at the HDF5 root; scalar/rtp tables are
// compound "name"/"value" arrays with 80-char space-padded names.
//
#include <cstdint>
#include <string>
#include <vector>

#include <hdf5.h>

namespace flash2opmd
{

struct RuntimeParam
{
    std::string name;
    enum Kind { Int, Real, Str, Bool } kind;
    long i = 0;
    double r = 0;
    std::string s;
    bool b = false;
};

struct LeafGeom
{
    int64_t block = 0;  // row index in the file's block axis
    int level = 0;
    std::vector<double> lo, hi;  // signed physical coords, ndim entries
};

class FlashFile
{
public:
    explicit
    FlashFile(std::string const & path);
    ~FlashFile();

    FlashFile(FlashFile const &) = delete;
    FlashFile & operator=(FlashFile const &) = delete;

    // ---- header (read at open) ----
    double time = 0.0;             // "time"   [s]
    double dt = 0.0;               // "dt"     [s]
    int64_t nstep = 0;             // "nstep"
    int ndim = 3;                  // "dimensionality"
    std::string geometry;          // e.g. "cartesian", "cylindrical"
    double thetaWedge = 0.0;       // 2D runs: constant extent of bbox dim 2
    int64_t nb[3] = {1, 1, 1};     // cells per block per axis
    int64_t nblocks = 0;           // all blocks in file
    std::string flashVersion;      // "sim info" / "flash version"
    std::string setupCall;         // "sim info" / "setup call"
    std::vector<std::string> varNames;  // "unknown names", trimmed

    // checkpoint files embed particle datasets when the run tracks
    // particles; v1 does not convert them and must say so loudly.
    bool hasParticleData() const;

    std::vector<LeafGeom> leaves;  // node type == 1
    std::vector<double> originAll; // min corner over all blocks, ndim axes

    // ---- grid model (leaves-only; nesting validated) ----
    int minLevel() const;
    // Domain origin per axis: min corner over ALL blocks (leaves of the
    // coarsest level need not cover domain edges - refined edges are legal).
    std::vector<double> origin() const;
    // Cell size for a level (uniform per level; validated, throws if not).
    std::vector<double> cellSize(int level) const;
    // Number of cells of the level-L logical grid per axis (covers leaves).
    std::vector<int64_t>
    levelExtent(int level, std::vector<double> const & origin) const;
    // Chunk offset of a leaf in its level grid, in cells.
    std::vector<int64_t>
    levelOffset(LeafGeom const & leaf, std::vector<double> const & origin,
            std::vector<double> const & cell) const;

    // ---- variables ----
    bool hasVar(std::string const & var) const;
    // 0 = float32, 1 = float64
    int dtype(std::string const & var) const;
    double attrMin(std::string const & var) const;
    double attrMax(std::string const & var) const;
    // Read one block's data, file layout [nz, ny, nx] (x fastest).
    std::vector<char>
    readBlock(std::string const & var, LeafGeom const & leaf) const;
    size_t elemSize(std::string const & var) const;

    // ---- auxiliary append datasets (may be absent) ----
    // Reads the whole [N, C] double table (RayData, ProtonData).
    bool hasTable(std::string const & name) const;
    std::vector<double>
    readTable(std::string const & name, int64_t & nrow, int64_t & ncol) const;

    std::vector<RuntimeParam> runtimeParams() const;

    // ALL rows of the four file-level scalar tables (real/integer/
    // logical/string), independent of which entries the converter itself
    // uses: everything in the file must reach the output.
    std::vector<RuntimeParam> fileScalars() const;

    // root datasets that conversion does not cover (exotic physics-module
    // extras, guard surfaces, ...): reported, never silently ignored.
    std::vector<std::string> unhandledDatasets(
            std::vector<std::string> const & handled) const;

private:
    double attrMinMax(std::string const & var, char const * which) const;

public:

private:
    hid_t file_ = -1;
};

} // namespace flash2opmd
