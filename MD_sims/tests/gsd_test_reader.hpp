#pragma once

// Header-only GSD reader for the tests. It applies the same checks the
// official gsd library (gsd.c, used by gsd.hoomd / HOOMD / OVITO) applies
// when opening a file, so a file that passes here opens there too:
//   * magic number, gsd_version in [1.0, 3.0), schema "hoomd" < 2.0
//   * name list and index lie inside the file
//   * every used index entry has a valid type, flags == 0, a known id, a
//     frame < index_allocated_entries, and data inside the file
//   * the index is sorted by (frame, id): gsd 2.x files are binary-searched
// Chunks are looked up with the same binary search the library uses.

#include <cstdint>
#include <cstring>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <vector>

#include "gsd_file.hpp"

namespace gsdtest {

class GsdReader {
public:
    explicit GsdReader(const std::string& path) {
        std::ifstream in(path, std::ios::binary);
        if (!in) throw std::runtime_error("cannot open " + path);
        bytes_.assign(std::istreambuf_iterator<char>(in),
                      std::istreambuf_iterator<char>());

        if (bytes_.size() < sizeof(md::GsdHeader)) fail("file too small");
        std::memcpy(&header_, bytes_.data(), sizeof(header_));
        if (header_.magic != md::kGsdMagic) fail("bad magic");
        if (header_.gsd_version < md::gsd_make_version(1, 0) ||
            header_.gsd_version >= md::gsd_make_version(3, 0)) {
            fail("unsupported gsd_version");
        }
        if (std::string(header_.schema) != "hoomd") fail("schema != hoomd");
        if (header_.schema_version >= md::gsd_make_version(2, 0)) {
            fail("hoomd schema version >= 2.0");
        }

        // name list
        const std::uint64_t nl_end =
            header_.namelist_location +
            header_.namelist_allocated_entries * md::kGsdNameSize;
        if (nl_end > bytes_.size()) fail("name list past end of file");
        for (std::uint64_t i = 0; i < header_.namelist_allocated_entries;
             i++) {
            char name[md::kGsdNameSize + 1] = {0};
            std::memcpy(name,
                        bytes_.data() + header_.namelist_location +
                            i * md::kGsdNameSize,
                        md::kGsdNameSize);
            if (name[0] == 0) break;
            names_.emplace_back(name);
        }

        // index
        const std::uint64_t idx_end =
            header_.index_location +
            header_.index_allocated_entries * sizeof(md::GsdIndexEntry);
        if (idx_end > bytes_.size()) fail("index past end of file");
        for (std::uint64_t i = 0; i < header_.index_allocated_entries; i++) {
            md::GsdIndexEntry e;
            std::memcpy(&e,
                        bytes_.data() + header_.index_location +
                            i * sizeof(md::GsdIndexEntry),
                        sizeof(e));
            if (e.location == 0) break;
            check_entry(e);
            if (!index_.empty()) {
                const md::GsdIndexEntry& prev = index_.back();
                if (e.frame < prev.frame ||
                    (e.frame == prev.frame && e.id <= prev.id)) {
                    fail("index not sorted by (frame, id)");
                }
            }
            index_.push_back(e);
        }
    }

    std::uint64_t nframes() const {
        return index_.empty() ? 0 : index_.back().frame + 1;
    }
    const md::GsdHeader& header() const { return header_; }
    const std::vector<std::string>& names() const { return names_; }

    bool has(std::uint64_t frame, const std::string& name) const {
        return find(frame, name) != nullptr;
    }

    // Read a chunk as T (T must match the stored type's size).
    // Sets N and M to the chunk's shape.
    template <typename T>
    std::vector<T> read(std::uint64_t frame, const std::string& name,
                        std::uint64_t* N = nullptr,
                        std::uint32_t* M = nullptr) const {
        const md::GsdIndexEntry* e = find(frame, name);
        if (!e) {
            throw std::runtime_error("chunk '" + name + "' not in frame " +
                                     std::to_string(frame));
        }
        if (md::gsd_sizeof(static_cast<md::GsdType>(e->type)) != sizeof(T)) {
            throw std::runtime_error("chunk '" + name +
                                     "': wrong element type requested");
        }
        std::vector<T> out(e->N * e->M);
        std::memcpy(out.data(), bytes_.data() + e->location,
                    out.size() * sizeof(T));
        if (N) *N = e->N;
        if (M) *M = e->M;
        return out;
    }

    md::GsdType type_of(std::uint64_t frame, const std::string& name) const {
        const md::GsdIndexEntry* e = find(frame, name);
        if (!e) throw std::runtime_error("no chunk " + name);
        return static_cast<md::GsdType>(e->type);
    }

private:
    [[noreturn]] void fail(const std::string& why) const {
        throw std::runtime_error("invalid GSD file: " + why);
    }

    void check_entry(const md::GsdIndexEntry& e) const {
        const std::size_t sz =
            md::gsd_sizeof(static_cast<md::GsdType>(e.type));
        if (sz == 0) fail("bad chunk type");
        if (e.location + e.N * e.M * sz > bytes_.size()) {
            fail("chunk data past end of file");
        }
        if (e.frame >= header_.index_allocated_entries) fail("bad frame");
        if (e.id >= names_.size()) fail("bad chunk id");
        if (e.flags != 0) fail("bad flags");
    }

    const md::GsdIndexEntry* find(std::uint64_t frame,
                                  const std::string& name) const {
        std::size_t id = 0;
        while (id < names_.size() && names_[id] != name) id++;
        if (id == names_.size()) return nullptr;

        // binary search on (frame, id), as gsd_find_chunk does for 2.x files
        long L = 0, R = static_cast<long>(index_.size()) - 1;
        while (L <= R) {
            const long m = (L + R) / 2;
            const md::GsdIndexEntry& e = index_[m];
            if (e.frame < frame || (e.frame == frame && e.id < id)) {
                L = m + 1;
            } else if (e.frame > frame || (e.frame == frame && e.id > id)) {
                R = m - 1;
            } else {
                return &e;
            }
        }
        return nullptr;
    }

    std::vector<char> bytes_;
    md::GsdHeader header_{};
    std::vector<std::string> names_;
    std::vector<md::GsdIndexEntry> index_;
};

}  // namespace gsdtest
