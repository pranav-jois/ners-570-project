#pragma once

// Minimal, dependency-free writer for the GSD 2.0 binary file format
// (https://gsd.readthedocs.io/en/stable/specification.html), the format read
// by gsd.hoomd, HOOMD-blue, OVITO and freud.
//
// File layout:
//   [header, 256 bytes][name list][index][data chunk][data chunk]...
// The index lists every chunk as (frame, id, type, N, M, location) and must
// stay sorted by (frame, id); the id is the chunk name's position in the name
// list. Data for a frame is appended at the end of the file first and its index
// entries are written last, so a run that crashes or is cancelled still leaves
// a readable file containing every completed frame.

#include <cstdint>
#include <fstream>
#include <string>
#include <vector>

namespace md {

enum class GsdType : std::uint8_t {
    uint8 = 1,
    uint16 = 2,
    uint32 = 3,
    uint64 = 4,
    int8 = 5,
    int16 = 6,
    int32 = 7,
    int64 = 8,
    float32 = 9,
    float64 = 10,
};

std::size_t gsd_sizeof(GsdType type);

// Raw on-disk structs (layout fixed by the GSD specification).
#pragma pack(push, 1)
struct GsdHeader {
    std::uint64_t magic;
    std::uint64_t index_location;
    std::uint64_t index_allocated_entries;
    std::uint64_t namelist_location;
    std::uint64_t namelist_allocated_entries;
    std::uint32_t schema_version;
    std::uint32_t gsd_version;
    char application[64];
    char schema[64];
    char reserved[80];
};

struct GsdIndexEntry {
    std::uint64_t frame;
    std::uint64_t N;
    std::int64_t location;
    std::uint32_t M;
    std::uint16_t id;
    std::uint8_t type;
    std::uint8_t flags;
};
#pragma pack(pop)

static_assert(sizeof(GsdHeader) == 256, "GSD header must be 256 bytes");
static_assert(sizeof(GsdIndexEntry) == 32, "GSD index entry must be 32 bytes");

constexpr std::uint64_t kGsdMagic = 0x65DF65DF65DF65DFull;
constexpr std::size_t kGsdNameSize = 64;

constexpr std::uint32_t gsd_make_version(std::uint32_t major,
                                         std::uint32_t minor) {
    return (major << 16) | minor;
}

class GsdWriter {
public:
    // Creates (truncates) `path`. Every chunk name that will ever be written
    // must be listed in `names`; their order sets the chunk ids.
    GsdWriter(const std::string& path, const std::string& application,
              const std::string& schema, std::uint32_t schema_version,
              const std::vector<std::string>& names);

    // Add one chunk (N rows x M columns of `type`) to the current frame.
    // Chunks with N == 0 are skipped, as the GSD library does not allow them.
    void write_chunk(const std::string& name, GsdType type, std::uint64_t N,
                     std::uint32_t M, const void* data);

    // Commit the current frame: write its index entries and flush.
    void end_frame();

    std::uint64_t frames_written() const { return frame_; }

private:
    void write_at(std::uint64_t offset, const void* data, std::size_t bytes);
    void grow_index(std::size_t needed);
    void write_header();

    std::fstream out_;
    std::string path_;
    GsdHeader header_{};
    std::vector<std::string> names_;
    std::vector<GsdIndexEntry> index_;    // committed entries
    std::vector<GsdIndexEntry> pending_;  // entries of the current frame
    std::uint64_t file_size_ = 0;
    std::uint64_t frame_ = 0;
};

}  // namespace md
