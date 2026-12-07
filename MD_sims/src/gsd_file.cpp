#include "gsd_file.hpp"

#include <algorithm>
#include <cstring>
#include <stdexcept>

namespace md {

namespace {
constexpr std::uint64_t kInitialIndexEntries = 256;
}  // namespace

std::size_t gsd_sizeof(GsdType type) {
    switch (type) {
        case GsdType::uint8:
        case GsdType::int8:
            return 1;
        case GsdType::uint16:
        case GsdType::int16:
            return 2;
        case GsdType::uint32:
        case GsdType::int32:
        case GsdType::float32:
            return 4;
        case GsdType::uint64:
        case GsdType::int64:
        case GsdType::float64:
            return 8;
    }
    return 0;
}

GsdWriter::GsdWriter(const std::string& path, const std::string& application,
                     const std::string& schema, std::uint32_t schema_version,
                     const std::vector<std::string>& names)
    : out_(path, std::ios::binary | std::ios::in | std::ios::out |
                     std::ios::trunc),
      path_(path),
      names_(names) {
    if (!out_) {
        throw std::runtime_error("cannot open output file: " + path);
    }
    if (names_.empty() || names_.size() >= UINT16_MAX) {
        throw std::invalid_argument("GsdWriter: bad number of chunk names");
    }
    for (const std::string& n : names_) {
        if (n.empty() || n.size() >= kGsdNameSize) {
            throw std::invalid_argument("GsdWriter: bad chunk name '" + n +
                                        "'");
        }
    }

	// name list (GSD 2.x): names packed back to back, each followed by one
    // '\0', in id order. The unused tail of the block stays zero.
    const std::uint64_t namelist_entries = names_.size() + 16;
    std::vector<char> namelist(namelist_entries * kGsdNameSize, 0);
    std::size_t pos = 0;
    for (const std::string& n : names_) {
        std::memcpy(namelist.data() + pos, n.data(), n.size());
        pos += n.size() + 1;  // the '\0' is already in the zeroed buffer
    }

    header_.magic = kGsdMagic;
    header_.namelist_location = sizeof(GsdHeader);
    header_.namelist_allocated_entries = namelist_entries;
    header_.index_location =
        header_.namelist_location + namelist_entries * kGsdNameSize;
    header_.index_allocated_entries = kInitialIndexEntries;
    header_.schema_version = schema_version;
    header_.gsd_version = gsd_make_version(2, 0);
    std::strncpy(header_.application, application.c_str(),
                 sizeof(header_.application) - 1);
    std::strncpy(header_.schema, schema.c_str(), sizeof(header_.schema) - 1);

    // an all-zero index means "no chunks yet" (location 0 marks unused)
    const std::vector<GsdIndexEntry> empty_index(kInitialIndexEntries,
                                                 GsdIndexEntry{});
    write_header();
    write_at(header_.namelist_location, namelist.data(), namelist.size());
    write_at(header_.index_location, empty_index.data(),
             empty_index.size() * sizeof(GsdIndexEntry));
    file_size_ = header_.index_location +
                 kInitialIndexEntries * sizeof(GsdIndexEntry);
    out_.flush();
}

void GsdWriter::write_at(std::uint64_t offset, const void* data,
                         std::size_t bytes) {
    out_.seekp(static_cast<std::streamoff>(offset));
    out_.write(static_cast<const char*>(data),
               static_cast<std::streamsize>(bytes));
    if (!out_) {
        throw std::runtime_error("error writing GSD file: " + path_);
    }
}

void GsdWriter::write_header() {
    write_at(0, &header_, sizeof(GsdHeader));
}

void GsdWriter::write_chunk(const std::string& name, GsdType type,
                            std::uint64_t N, std::uint32_t M,
                            const void* data) {
    const auto it = std::find(names_.begin(), names_.end(), name);
    if (it == names_.end()) {
        throw std::invalid_argument("GsdWriter: chunk name '" + name +
                                    "' was not registered");
    }
    if (N == 0 || M == 0) {
        return;
    }

    GsdIndexEntry e{};
    e.frame = frame_;
    e.N = N;
    e.M = M;
    e.id = static_cast<std::uint16_t>(it - names_.begin());
    e.type = static_cast<std::uint8_t>(type);
    e.flags = 0;
    e.location = static_cast<std::int64_t>(file_size_);

    for (const GsdIndexEntry& p : pending_) {
        if (p.id == e.id) {
            throw std::invalid_argument("GsdWriter: chunk '" + name +
                                        "' written twice in one frame");
        }
    }

    const std::size_t bytes = N * M * gsd_sizeof(type);
    write_at(file_size_, data, bytes);
    file_size_ += bytes;
    pending_.push_back(e);
}

// Move the index to the end of the file with room for at least `needed`
// entries. The header is updated only after the new index is fully on disk.
void GsdWriter::grow_index(std::size_t needed) {
    std::uint64_t alloc = header_.index_allocated_entries;
    while (alloc < needed) alloc *= 2;

    std::vector<GsdIndexEntry> block(alloc, GsdIndexEntry{});
    std::copy(index_.begin(), index_.end(), block.begin());
    const std::uint64_t location = file_size_;
    write_at(location, block.data(), block.size() * sizeof(GsdIndexEntry));
    file_size_ += block.size() * sizeof(GsdIndexEntry);
    out_.flush();

    header_.index_location = location;
    header_.index_allocated_entries = alloc;
    write_header();
    out_.flush();
}

void GsdWriter::end_frame() {
    // readers binary-search the index by (frame, id)
    std::sort(pending_.begin(), pending_.end(),
              [](const GsdIndexEntry& a, const GsdIndexEntry& b) {
                  return a.id < b.id;
              });

    // make sure all data is on disk before the index points at it
    out_.flush();

    if (index_.size() + pending_.size() > header_.index_allocated_entries) {
        grow_index(index_.size() + pending_.size());
    }

    if (!pending_.empty()) {
        write_at(header_.index_location + index_.size() * sizeof(GsdIndexEntry),
                 pending_.data(), pending_.size() * sizeof(GsdIndexEntry));
        index_.insert(index_.end(), pending_.begin(), pending_.end());
    }
    out_.flush();

    pending_.clear();
    ++frame_;
}

}  // namespace md
