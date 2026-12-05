#include "hal/export.h"
#include "subtree_writer.h"

#include "align.h"
#include "process_memory.h"


#include <boost/pending/disjoint_sets.hpp>
#include <cstdlib>
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/maximum_weighted_matching.hpp>
#include <boost/multiprecision/cpp_int.hpp>
#include <atomic>
#include <algorithm>
#include <array>
#include <cctype>
#include <charconv>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <deque>
#include <exception>
#include <iterator>
#include <list>
#include <limits>
#include <map>
#include <optional>
#include <memory>
#include <numeric>
#include <random>
#include <sstream>
#include <mutex>
#include <shared_mutex>
#include <span>
#include <string_view>
#include <stdexcept>
#include <tuple>
#include <set>
#include <unordered_set>
#include <system_error>
#include <type_traits>
#include <unordered_map>
#include <variant>

#ifdef _OPENMP
#include <omp.h>
#endif

#if defined(__GLIBC__)
#include <malloc.h>
#endif

namespace RaMesh::hal_export {


struct PathCoverResult {
    std::vector<std::vector<OccurrenceId>> paths;
    std::unordered_map<OccurrenceId, bool> forward_by_occurrence;
};
struct OccurrenceIdView {
    std::span<const OccurrenceId> explicit_ids;
    OccurrenceId dense_first = 0;
    size_t dense_count = 0;

    static OccurrenceIdView explicitList(
        const std::vector<OccurrenceId>& ids) {
        return OccurrenceIdView{
            std::span<const OccurrenceId>(ids),
            0,
            0};
    }

    static OccurrenceIdView dense(
        OccurrenceId first,
        size_t count) {
        return OccurrenceIdView{{}, first, count};
    }

    bool isDense() const noexcept {
        return explicit_ids.empty() && dense_count != 0;
    }

    size_t size() const noexcept {
        return isDense() ? dense_count
                         : explicit_ids.size();
    }
};

template<typename Index>
struct EdgeIndexView {
    static_assert(
        std::is_same_v<Index, uint32_t> ||
        std::is_same_v<Index, uint64_t>);

    explicit EdgeIndexView(
        const std::vector<Index>& indices)
        : values(indices) {}

    size_t size() const noexcept {
        return values.size();
    }

    uint64_t operator[](size_t index) const noexcept {
        return static_cast<uint64_t>(values[index]);
    }

private:
    std::span<const Index> values;
};

struct ImplicitEdgeIndexView {
    explicit ImplicitEdgeIndexView(size_t all_edge_count)
        : count(all_edge_count) {}

    size_t size() const noexcept {
        return count;
    }

    uint64_t operator[](size_t index) const noexcept {
        return static_cast<uint64_t>(index);
    }

private:
    size_t count;
};

template<typename EdgeIndices, typename OrderKeyFor>
PathCoverResult buildMaximumCardinalityWeightPathCoverDetailedImpl(
    const std::vector<uint64_t>& run_ids,
    const std::vector<EdgeSupport>& edges,
    EdgeIndices edge_indices,
    const OrderKeyFor& order_key_for,
    ExportStats* stats);

template<typename EdgeIndices, typename OrderKeyFor>
PathCoverResult buildMaximumCardinalityWeightPathCoverDetailedImpl(
    OccurrenceIdView run_ids,
    const std::vector<EdgeSupport>& edges,
    EdgeIndices edge_indices,
    const OrderKeyFor& order_key_for,
    ExportStats* stats);

template<typename OrderKeyFor>
AncestralSequenceAssembly buildAncestralSequenceAssemblyImpl(
    const std::vector<uint64_t>& occurrence_ids,
    const std::vector<EdgeSupport>& edges,
    const OrderKeyFor& order_key_for,
    const std::vector<TerminalEndSupport>& terminal_ends,
    uint32_t scaffold_gap_length,
    ExportStats* stats);

template<typename OrderKeyFor>
AncestralSequenceAssembly buildAncestralSequenceAssemblyImpl(
    OccurrenceIdView occurrence_ids,
    const std::vector<EdgeSupport>& edges,
    const OrderKeyFor& order_key_for,
    const std::vector<TerminalEndSupport>& terminal_ends,
    uint32_t scaffold_gap_length,
    ExportStats* stats);

struct PreparedRecordIndex {
    ExportBlockOrderKey order_key;
    uint64_t offset = 0;
    uint64_t size = 0;
};

struct PreparedManagerSequence {
    std::string species;
    std::string sequence;
    uint64_t length = 0;
};

struct CommonRunPreparationStats {
    uint64_t projected_run_count = 0;
    uint64_t secondary_candidate_runs = 0;
    uint64_t secondary_accepted_runs = 0;
    uint64_t secondary_conflict_rejected_runs = 0;
    uint64_t secondary_redundant_runs = 0;
    uint64_t secondary_rejected_bases = 0;
    bool source_lengths_valid = true;
};

struct PreparedCommonRunCache {
    std::filesystem::path metadata_path;
    std::filesystem::path dna_path;
    uint64_t dna_bytes = 0;
    CommonRunPreparationStats stats;
};

class PreparedExportInput {
public:
    PreparedExportInput(
        std::filesystem::path spool_path,
        std::vector<PreparedRecordIndex> records,
        std::vector<PreparedManagerSequence> manager_sequences,
        int parallel_threads)
        : spool_path_(std::move(spool_path)),
          records_(std::move(records)),
          manager_sequences_(std::move(manager_sequences)),
          parallel_threads_(parallel_threads) {}

    int parallelThreads() const noexcept { return parallel_threads_; }

    ~PreparedExportInput() {
        std::error_code error;
        std::filesystem::remove(spool_path_, error);
        if (common_run_cache_) {
            std::filesystem::remove(
                common_run_cache_->metadata_path,
                error);
            error.clear();
            std::filesystem::remove(
                common_run_cache_->dna_path,
                error);
        }
    }

    PreparedExportInput(const PreparedExportInput&) = delete;
    PreparedExportInput& operator=(const PreparedExportInput&) = delete;

    const std::filesystem::path& spoolPath() const noexcept {
        return spool_path_;
    }

    const std::vector<PreparedRecordIndex>& records() const noexcept {
        return records_;
    }

    const std::vector<PreparedManagerSequence>& managerSequences() const noexcept {
        return manager_sequences_;
    }

    // Callers must hold commonRunCacheMutex() while inspecting or publishing
    // the cache. Keeping synchronization with the prepared input makes cache
    // construction single-writer without changing either public export API.
    bool disjointCommonRuns() const noexcept { return disjoint_common_runs_.load(); }
    void rememberDisjointCommonRuns() const noexcept { disjoint_common_runs_.store(true); }

    std::mutex& commonRunCacheMutex() const noexcept {
        return common_run_cache_mutex_;
    }

    const std::optional<PreparedCommonRunCache>&
    commonRunCacheLocked() const noexcept {
        return common_run_cache_;
    }

    void publishCommonRunCacheLocked(
        PreparedCommonRunCache cache) const {
        if (common_run_cache_) {
            throw std::logic_error(
                "Prepared common run cache was published twice");
        }
        common_run_cache_ = std::move(cache);
    }

private:
    std::filesystem::path spool_path_;
    std::vector<PreparedRecordIndex> records_;
    std::vector<PreparedManagerSequence> manager_sequences_;
    int parallel_threads_;
    mutable std::atomic<bool> disjoint_common_runs_{false};
    mutable std::mutex common_run_cache_mutex_;
    mutable std::optional<PreparedCommonRunCache> common_run_cache_;
};



namespace {

void rejectDirectoryOutput(const std::filesystem::path& path) {
    if (std::filesystem::is_directory(path)) {
        throw std::invalid_argument(
            "Output destination is a directory: " + path.string());
    }
}


struct LeafRow {
    std::string row_id;
    std::string leaf_name;
    std::string chr_name;
    // Internal species-qualified key.  The public HAL leaf sequence name is
    // the original chr_name and is assigned only when emissions are written.
    std::string hal_sequence_name;
    uint64_t segment_start = 0;
    uint32_t segment_length = 0;
    bool reversed = false;
    std::string aligned;
};

struct BlockMSA {
    uint64_t block_id = 0;
    std::string ref_row_id;
    size_t alignment_length = 0;
    bool secondary_homology = false;
    ExportBlockOrderKey order_key;
    std::vector<LeafRow> leaf_rows;
};
template <typename T>
void writePreparedPod(std::ostream& output, const T& value) {
    static_assert(std::is_trivially_copyable_v<T>);
    output.write(
        reinterpret_cast<const char*>(&value),
        static_cast<std::streamsize>(sizeof(T)));
    if (!output) {
        throw std::runtime_error("Failed writing prepared export input");
    }
}

template <typename T>
T readPreparedPod(std::istream& input) {
    static_assert(std::is_trivially_copyable_v<T>);
    T value{};
    input.read(
        reinterpret_cast<char*>(&value),
        static_cast<std::streamsize>(sizeof(T)));
    if (!input) {
        throw std::runtime_error("Prepared export input is truncated");
    }
    return value;
}

void writePreparedString(
    std::ostream& output,
    std::string_view value) {
    const uint64_t size = value.size();
    writePreparedPod(output, size);
    output.write(
        value.data(),
        static_cast<std::streamsize>(size));
    if (!output) {
        throw std::runtime_error("Failed writing prepared export input");
    }
}

std::string readPreparedString(std::istream& input) {
    const uint64_t size = readPreparedPod<uint64_t>(input);
    if (size > static_cast<uint64_t>(
                   std::numeric_limits<size_t>::max()) ||
        size > static_cast<uint64_t>(
                   std::numeric_limits<std::streamsize>::max())) {
        throw std::overflow_error(
            "Prepared export string exceeds addressable storage");
    }
    std::string value(static_cast<size_t>(size), '\0');
    input.read(
        value.data(),
        static_cast<std::streamsize>(size));
    if (!input) {
        throw std::runtime_error("Prepared export input is truncated");
    }
    return value;
}

void skipPreparedString(
    std::istream& input,
    uint64_t record_end) {
    const uint64_t size = readPreparedPod<uint64_t>(input);
    if (size > static_cast<uint64_t>(
                   std::numeric_limits<std::streamoff>::max())) {
        throw std::overflow_error(
            "Prepared export string exceeds seekable storage");
    }
    const auto begin = input.tellg();
    if (begin < 0) {
        throw std::runtime_error(
            "Prepared export input is truncated");
    }
    const auto begin_offset = static_cast<uint64_t>(
        static_cast<std::streamoff>(begin));
    if (begin_offset > record_end ||
        size > record_end - begin_offset) {
        throw std::runtime_error(
            "Prepared export string exceeds its record");
    }
    const auto offset = static_cast<std::streamoff>(size);
    input.seekg(offset, std::ios::cur);
    if (!input || input.tellg() != begin + offset) {
        throw std::runtime_error(
            "Prepared export input is truncated");
    }
}

void writePreparedBlockMSA(
    std::ostream& output,
    const BlockMSA& msa) {
    constexpr uint32_t kRecordVersion = 1;
    writePreparedPod(output, kRecordVersion);
    writePreparedPod(output, msa.block_id);
    writePreparedString(output, msa.ref_row_id);
    writePreparedPod(
        output,
        static_cast<uint64_t>(msa.alignment_length));
    writePreparedPod(
        output,
        static_cast<uint8_t>(msa.secondary_homology));
    writePreparedString(output, msa.order_key.ref_species);
    writePreparedString(output, msa.order_key.ref_chr);
    writePreparedPod(output, msa.order_key.ref_start);
    writePreparedPod(output, msa.order_key.block_id);
    writePreparedPod(
        output,
        static_cast<uint64_t>(msa.leaf_rows.size()));
    for (const auto& row : msa.leaf_rows) {
        writePreparedString(output, row.row_id);
        writePreparedString(output, row.leaf_name);
        writePreparedString(output, row.chr_name);
        writePreparedString(output, row.hal_sequence_name);
        writePreparedPod(output, row.segment_start);
        writePreparedPod(output, row.segment_length);
        writePreparedPod(
            output,
            static_cast<uint8_t>(row.reversed));
        writePreparedString(output, row.aligned);
    }
}

BlockMSA readPreparedBlockMSA(std::istream& input) {
    constexpr uint32_t kRecordVersion = 1;
    if (readPreparedPod<uint32_t>(input) != kRecordVersion) {
        throw std::runtime_error(
            "Prepared export input has an unsupported record version");
    }
    BlockMSA msa;
    msa.block_id = readPreparedPod<uint64_t>(input);
    msa.ref_row_id = readPreparedString(input);
    const uint64_t alignment_length =
        readPreparedPod<uint64_t>(input);
    if (alignment_length >
        static_cast<uint64_t>(
            std::numeric_limits<size_t>::max())) {
        throw std::overflow_error(
            "Prepared alignment width exceeds addressable storage");
    }
    msa.alignment_length =
        static_cast<size_t>(alignment_length);
    msa.secondary_homology =
        readPreparedPod<uint8_t>(input) != 0;
    msa.order_key.ref_species =
        readPreparedString(input);
    msa.order_key.ref_chr =
        readPreparedString(input);
    msa.order_key.ref_start =
        readPreparedPod<uint64_t>(input);
    msa.order_key.block_id =
        readPreparedPod<uint64_t>(input);
    const uint64_t row_count =
        readPreparedPod<uint64_t>(input);
    if (row_count >
        static_cast<uint64_t>(
            std::numeric_limits<size_t>::max())) {
        throw std::overflow_error(
            "Prepared row count exceeds addressable storage");
    }
    msa.leaf_rows.reserve(
        static_cast<size_t>(row_count));
    for (uint64_t row_index = 0;
         row_index < row_count;
         ++row_index) {
        LeafRow row;
        row.row_id = readPreparedString(input);
        row.leaf_name = readPreparedString(input);
        row.chr_name = readPreparedString(input);
        row.hal_sequence_name =
            readPreparedString(input);
        row.segment_start =
            readPreparedPod<uint64_t>(input);
        row.segment_length =
            readPreparedPod<uint32_t>(input);
        row.reversed =
            readPreparedPod<uint8_t>(input) != 0;
        row.aligned = readPreparedString(input);
        if (row.aligned.size() !=
            msa.alignment_length) {
            throw std::runtime_error(
                "Prepared aligned row has an inconsistent width");
        }
        msa.leaf_rows.push_back(std::move(row));
    }
    return msa;
}

template <typename Callback>
void replayPreparedBlocks(
    const PreparedExportInput& prepared,
    Callback&& callback) {
    std::ifstream input(
        prepared.spoolPath(),
        std::ios::binary);
    if (!input) {
        throw std::runtime_error(
            "Cannot reopen prepared export input: " +
            prepared.spoolPath().string());
    }
    for (const auto& record : prepared.records()) {
        input.seekg(
            static_cast<std::streamoff>(record.offset),
            std::ios::beg);
        if (!input) {
            throw std::runtime_error(
                "Cannot seek prepared export input");
        }
        BlockMSA msa = readPreparedBlockMSA(input);
        const auto end = input.tellg();
        if (end < 0 ||
            static_cast<uint64_t>(
                static_cast<std::streamoff>(end)) !=
                record.offset + record.size ||
            exportBlockOrderLess(
                msa.order_key,
                record.order_key) ||
            exportBlockOrderLess(
                record.order_key,
                msa.order_key)) {
            throw std::runtime_error(
                "Prepared export record index is inconsistent");
        }
        callback(std::move(msa));
    }
}

struct TransparentStringHash {
    using is_transparent = void;
    size_t operator()(std::string_view value) const noexcept {
        return std::hash<std::string_view>{}(value);
    }
    size_t operator()(const std::string& value) const noexcept {
        return (*this)(std::string_view(value));
    }
};

struct TransparentStringEqual {
    using is_transparent = void;
    bool operator()(
        std::string_view lhs,
        std::string_view rhs) const noexcept {
        return lhs == rhs;
    }
};

class RunStorage {
public:
    class DnaView {
    public:
        DnaView() = default;
        DnaView(std::string_view view) noexcept
            : view_(view) {}

        const char* data() const noexcept {
            return view_.data();
        }
        size_t size() const noexcept {
            return view_.size();
        }
        bool empty() const noexcept {
            return view_.empty();
        }
        std::string_view::const_iterator begin() const noexcept {
            return view_.begin();
        }
        std::string_view::const_iterator end() const noexcept {
            return view_.end();
        }
        char operator[](size_t index) const {
            return view_[index];
        }
        operator std::string_view() const noexcept {
            return view_;
        }

        friend bool operator==(
            const DnaView& lhs,
            const DnaView& rhs) noexcept {
            return lhs.view_ == rhs.view_;
        }
        friend bool operator!=(
            const DnaView& lhs,
            const DnaView& rhs) noexcept {
            return !(lhs == rhs);
        }
        friend bool operator<(
            const DnaView& lhs,
            const DnaView& rhs) noexcept {
            return lhs.view_ < rhs.view_;
        }

    private:
        friend class RunStorage;
        DnaView(
            std::shared_ptr<const std::vector<char>> owner,
            size_t begin,
            size_t length)
            : owner_(std::move(owner)),
              view_(owner_->data() + begin, length) {}

        std::shared_ptr<const std::vector<char>> owner_;
        std::string_view view_;
    };

    ~RunStorage() {
        external_dna_input_.close();
        if (!external_dna_path_.empty()) {
            std::error_code error;
            std::filesystem::remove(
                external_dna_path_,
                error);
        }
    }

    RunStorage() = default;
    RunStorage(const RunStorage&) = delete;
    RunStorage& operator=(const RunStorage&) = delete;

    uint32_t intern(std::string_view value) {
        const auto found =
            identity_by_text_.find(value);
        if (found != identity_by_text_.end()) {
            return found->second;
        }
        if (identities_.size() >=
            std::numeric_limits<uint32_t>::max()) {
            throw std::overflow_error(
                "HAL run identity table exceeds 32-bit ids");
        }
        const uint32_t id =
            static_cast<uint32_t>(identities_.size());
        identities_.emplace_back(value);
        identity_by_text_.emplace(
            std::string_view(identities_.back()),
            id);
        return id;
    }

    const std::string& identity(uint32_t id) const {
        if (id >= identities_.size()) {
            throw std::out_of_range(
                "HAL run identity id is outside its table");
        }
        return identities_[id];
    }

    uint64_t appendDNA(std::string_view dna) {
        if (external_dna_active_) {
            throw std::logic_error(
                "Cannot append DNA after HAL run storage compaction");
        }
        if (dna.size() > std::numeric_limits<uint32_t>::max()) {
            throw std::overflow_error("HAL run DNA exceeds 32-bit run length");
        }
        const uint64_t offset = allocateDNA(static_cast<uint32_t>(dna.size()));
        std::copy(dna.begin(), dna.end(), mutableDNA(offset));
        return offset;
    }


    uint64_t appendDNAFrom(
        std::istream& input,
        uint32_t length) {
        const uint64_t offset =
            allocateDNA(length);
        input.read(
            mutableDNA(offset),
            static_cast<std::streamsize>(length));
        if (static_cast<uint32_t>(
                input.gcount()) != length) {
            throw std::runtime_error(
                "Prepared common run DNA cache is truncated");
        }
        return offset;
    }
    void replaceDNA(
        uint64_t offset,
        std::string_view dna) {
        if (external_dna_active_) {
            throw std::logic_error(
                "Cannot replace compacted external HAL run DNA");
        }
        const size_t chunk_id =
            static_cast<size_t>(offset >> 32U);
        const uint32_t begin =
            static_cast<uint32_t>(offset);
        if (chunk_id >= dna_chunks_.size() ||
            begin > dna_chunks_[chunk_id].used ||
            dna.size() >
                dna_chunks_[chunk_id].used - begin) {
            throw std::out_of_range(
                "HAL pooled run DNA replacement is outside its chunk");
        }
        std::copy(
            dna.begin(),
            dna.end(),
            mutableDNA(offset));
    }

    DnaView dna(uint64_t offset, uint32_t length) const {
        if (!external_dna_active_) {
            const size_t chunk_id = static_cast<size_t>(offset >> 32U);
            const uint32_t begin = static_cast<uint32_t>(offset);
            if (chunk_id >= dna_chunks_.size() ||
                begin > dna_chunks_[chunk_id].used ||
                length > dna_chunks_[chunk_id].used - begin) {
                throw std::out_of_range(
                    "HAL pooled run DNA slice is outside its chunk");
            }
            return DnaView(std::string_view(
                dna_chunks_[chunk_id].data.get() + begin,
                length));
        }

        if (offset > external_dna_bytes_ ||
            length > external_dna_bytes_ - offset) {
            throw std::out_of_range(
                "HAL external run DNA slice is outside its spool");
        }
        if (length == 0) {
            return DnaView(std::string_view{});
        }

        if (mapped_dna_) {
            const auto bases = mapped_dna_->getData(offset, length);
            return DnaView(std::string_view(bases.data(), bases.size()));
        }
        constexpr uint64_t kCacheBlockBytes =
            4ULL * 1024ULL * 1024ULL;
        const uint64_t last = offset + length - 1;
        const uint64_t block_begin =
            (offset / kCacheBlockBytes) * kCacheBlockBytes;
        if (last / kCacheBlockBytes ==
            offset / kCacheBlockBytes) {
            const size_t block_size = static_cast<size_t>(
                std::min<uint64_t>(
                    kCacheBlockBytes,
                    external_dna_bytes_ - block_begin));
            auto owner = externalBlock(
                block_begin,
                block_size);
            return DnaView(
                std::move(owner),
                static_cast<size_t>(offset - block_begin),
                length);
        }

        // A view must be contiguous. A span crossing a cache-block boundary
        // therefore gets one exact, pinned allocation for the duration of
        // that view instead of growing the resident cache.
        auto owner = readExternalRange(
            offset,
            static_cast<size_t>(length));
        return DnaView(
            std::move(owner),
            0,
            length);
    }

    size_t identityBytes() const {
        size_t bytes = 0;
        for (const auto& identity : identities_) {
            bytes += identity.capacity();
        }
        return bytes;
    }
    size_t identityCount() const noexcept {
        return identities_.size();
    }

    size_t dnaCapacityBytes() const {
        if (!external_dna_active_) {
            return dna_capacity_bytes_;
        }
        std::shared_lock<std::shared_mutex> lock(
            external_cache_mutex_);
        return external_cache_bytes_;
    }

    uint64_t dnaDiskBytes() const noexcept {
        return external_dna_bytes_;
    }

    void clearDNA() {
        if (external_dna_active_) {
            throw std::logic_error(
                "Cannot clear compacted external HAL run DNA");
        }
        std::vector<DnaChunk>{}.swap(dna_chunks_);
        dna_capacity_bytes_ = 0;
    }

    void adoptExternalDNA(
        const std::filesystem::path& path,
        uint64_t bytes) {
        if (!dna_chunks_.empty() ||
            external_dna_active_) {
            throw std::logic_error(
                "HAL run DNA storage is not empty before compaction");
        }
        std::ifstream input(path, std::ios::binary);
        if (!input) {
            throw std::runtime_error(
                "Cannot open compacted external HAL run DNA");
        }
        if (bytes != 0) {
            try {
                mapped_dna_ = std::make_unique<SeqPro::MemoryMapper>(path);
            } catch (const SeqPro::FileException&) {
                // Small address spaces can still use the bounded block reader.
            }
            if (mapped_dna_ && mapped_dna_->getFileSize() != bytes) {
                throw std::runtime_error("Compacted HAL DNA spool length changed");
            }
        }
        external_dna_path_ = path;
        external_dna_bytes_ = bytes;
        external_dna_input_ = std::move(input);
        external_dna_active_ = true;
    }

private:
    struct DnaChunk {
        std::unique_ptr<char[]> data;
        uint32_t capacity = 0;
        uint32_t used = 0;
    };

    struct ExternalCacheBlock {
        uint64_t begin = 0;
        std::shared_ptr<const std::vector<char>> bytes;
    };

    uint64_t allocateDNA(uint32_t length) {
        constexpr uint32_t kChunkBytes = 4U * 1024U * 1024U;
        if (dna_chunks_.empty() ||
            dna_chunks_.back().capacity - dna_chunks_.back().used < length) {
            if (dna_chunks_.size() >= std::numeric_limits<uint32_t>::max()) {
                throw std::overflow_error("HAL DNA chunk index overflow");
            }
            const uint32_t capacity = std::max(kChunkBytes, length);
            if (capacity > std::numeric_limits<size_t>::max() - dna_capacity_bytes_) {
                throw std::overflow_error("HAL DNA allocation size overflow");
            }
            dna_chunks_.push_back(
                DnaChunk{std::unique_ptr<char[]>(new char[capacity]), capacity, 0});
            dna_capacity_bytes_ += capacity;
        }
        DnaChunk& chunk = dna_chunks_.back();
        // A whole run occupies one allocation. Slices can advance its low
        // 32-bit offset without copying DNA or invalidating existing views.
        const uint64_t offset =
            (static_cast<uint64_t>(dna_chunks_.size() - 1) << 32U) | chunk.used;
        chunk.used += length;
        return offset;
    }

    char* mutableDNA(uint64_t offset) {
        return dna_chunks_[static_cast<size_t>(offset >> 32U)].data.get() +
               static_cast<uint32_t>(offset);
    }

    std::shared_ptr<const std::vector<char>> readExternalRangeLocked(
        uint64_t offset,
        size_t length) const {
        if (offset >
            static_cast<uint64_t>(
                std::numeric_limits<std::streamoff>::max())) {
            throw std::overflow_error(
                "HAL external run DNA offset exceeds stream limits");
        }
        auto bytes =
            std::make_shared<std::vector<char>>(length);
        external_dna_input_.clear();
        external_dna_input_.seekg(
            static_cast<std::streamoff>(offset),
            std::ios::beg);
        if (!external_dna_input_) {
            throw std::runtime_error(
                "Cannot seek compacted external HAL run DNA");
        }
        external_dna_input_.read(
            bytes->data(),
            static_cast<std::streamsize>(length));
        if (static_cast<size_t>(
                external_dna_input_.gcount()) != length) {
            throw std::runtime_error(
                "Compacted external HAL run DNA is truncated");
        }
        return bytes;
    }

    std::shared_ptr<const std::vector<char>> readExternalRange(
        uint64_t offset,
        size_t length) const {
        std::lock_guard<std::mutex> lock(
            external_dna_input_mutex_);
        return readExternalRangeLocked(offset, length);
    }

    std::shared_ptr<const std::vector<char>> externalBlock(
        uint64_t block_begin,
        size_t block_size) const {
        constexpr size_t kCacheBytes =
            64ULL * 1024ULL * 1024ULL;
        {
            // Hits do not mutate recency state, so independent consensus
            // threads only take a shared metadata lock and keep their own
            // shared_ptr pin across any later eviction.
            std::shared_lock<std::shared_mutex> lock(
                external_cache_mutex_);
            const auto found =
                external_cache_by_offset_.find(block_begin);
            if (found != external_cache_by_offset_.end()) {
                return found->second->bytes;
            }
        }

        // Cache hits never wait for disk I/O. Misses share the stream lock
        // through publication and recheck after acquiring it, so queued
        // readers do not allocate and read the same cacheable block again.
        std::lock_guard<std::mutex> input_lock(
            external_dna_input_mutex_);
        {
            std::shared_lock<std::shared_mutex> lock(
                external_cache_mutex_);
            const auto found =
                external_cache_by_offset_.find(block_begin);
            if (found != external_cache_by_offset_.end()) {
                return found->second->bytes;
            }
        }
        auto bytes =
            readExternalRangeLocked(
                block_begin,
                block_size);
        const size_t resident_bytes =
            bytes->capacity();
        if (resident_bytes > kCacheBytes) {
            return bytes;
        }

        std::unique_lock<std::shared_mutex> lock(
            external_cache_mutex_);
        while (external_cache_bytes_ >
               kCacheBytes - resident_bytes) {
            auto victim =
                external_cache_.end();
            for (auto candidate =
                     external_cache_.end();
                 candidate !=
                     external_cache_.begin();) {
                --candidate;
                if (candidate->bytes.use_count() == 1) {
                    victim = candidate;
                    break;
                }
            }
            if (victim == external_cache_.end()) {
                // Current DnaViews pin the retained blocks. This miss stays
                // transient rather than exceeding the 64 MiB cache budget.
                return bytes;
            }
            external_cache_bytes_ -=
                victim->bytes->capacity();
            external_cache_by_offset_.erase(
                victim->begin);
            external_cache_.erase(victim);
        }
        external_cache_.push_front(
            ExternalCacheBlock{
                block_begin,
                std::move(bytes)});
        external_cache_by_offset_.emplace(
            block_begin,
            external_cache_.begin());
        external_cache_bytes_ +=
            external_cache_.front()
                .bytes->capacity();
        return external_cache_.front().bytes;
    }

    std::deque<std::string> identities_;
    std::unordered_map<
        std::string_view,
        uint32_t,
        TransparentStringHash,
        TransparentStringEqual> identity_by_text_;
    std::vector<DnaChunk> dna_chunks_;
    size_t dna_capacity_bytes_ = 0;
    bool external_dna_active_ = false;

    std::unique_ptr<SeqPro::MemoryMapper> mapped_dna_;
    std::filesystem::path external_dna_path_;
    uint64_t external_dna_bytes_ = 0;
    mutable std::ifstream external_dna_input_;
    mutable std::mutex external_dna_input_mutex_;
    mutable std::shared_mutex external_cache_mutex_;
    mutable std::list<ExternalCacheBlock> external_cache_;
    mutable std::unordered_map<
        uint64_t,
        std::list<ExternalCacheBlock>::iterator>
        external_cache_by_offset_;
    mutable size_t external_cache_bytes_ = 0;
};

struct LeafRunSpan {
    RunStorage* storage = nullptr;
    uint32_t row_ordinal = 0;
    uint32_t leaf_name = 0;
    uint32_t chr_name = 0;
    uint32_t hal_sequence_name = 0;
    uint64_t start = 0;
    uint64_t dna_offset = 0;
    uint32_t length = 0;
    bool reversed = false;
};

const std::string& spanIdentity(
    const LeafRunSpan& span,
    uint32_t identity_id) {
    if (span.storage == nullptr) {
        throw std::logic_error(
            "HAL run span has no identity storage");
    }
    return span.storage->identity(identity_id);
}

RunStorage::DnaView spanDNA(
    const LeafRunSpan& span) {
    if (span.storage == nullptr) {
        throw std::logic_error(
            "HAL run span has no DNA storage");
    }
    return span.storage->dna(
        span.dna_offset,
        span.length);
}
uint32_t parseRowOrdinal(std::string_view row_id) {
    const size_t separator = row_id.rfind('\1');
    if (separator == std::string_view::npos ||
        separator + 1 == row_id.size()) {
        throw std::runtime_error(
            "Prepared occurrence has an invalid row id");
    }
    uint32_t ordinal = 0;
    const char* begin =
        row_id.data() + separator + 1;
    const char* end =
        row_id.data() + row_id.size();
    const auto parsed =
        std::from_chars(begin, end, ordinal);
    if (parsed.ec != std::errc{} ||
        parsed.ptr != end) {
        throw std::runtime_error(
            "Prepared occurrence has an invalid row ordinal");
    }
    return ordinal;
}

bool rowOrdinalLexLess(
    uint32_t lhs,
    uint32_t rhs) {
    std::array<char, 10> lhs_text{};
    std::array<char, 10> rhs_text{};
    const auto lhs_end =
        std::to_chars(
            lhs_text.data(),
            lhs_text.data() + lhs_text.size(),
            lhs);
    const auto rhs_end =
        std::to_chars(
            rhs_text.data(),
            rhs_text.data() + rhs_text.size(),
            rhs);
    return std::string_view(
               lhs_text.data(),
               lhs_end.ptr) <
           std::string_view(
               rhs_text.data(),
               rhs_end.ptr);
}
struct FlatLeafSpanStorage {
    std::vector<LeafRunSpan> spans;
};

class LeafSpanList {
    struct FlatView {
        FlatLeafSpanStorage* storage = nullptr;
        uint64_t offset = 0;
        uint32_t count = 0;
    };

public:
    using value_type = LeafRunSpan;
    using iterator = LeafRunSpan*;
    using const_iterator = const LeafRunSpan*;

    size_t size() const noexcept {
        if (const auto* flat = std::get_if<FlatView>(&state_)) {
            return flat->count;
        }
        return std::get<std::vector<LeafRunSpan>>(state_).size();
    }

    bool empty() const noexcept {
        return size() == 0;
    }

    iterator begin() noexcept {
        if (const auto* flat = std::get_if<FlatView>(&state_)) {
            return flat->storage->spans.data() + flat->offset;
        }
        return std::get<std::vector<LeafRunSpan>>(state_).data();
    }

    iterator end() noexcept {
        return begin() + size();
    }

    const_iterator begin() const noexcept {
        if (const auto* flat = std::get_if<FlatView>(&state_)) {
            return flat->storage->spans.data() + flat->offset;
        }
        return std::get<std::vector<LeafRunSpan>>(state_).data();
    }

    const_iterator end() const noexcept {
        return begin() + size();
    }

    const_iterator cbegin() const noexcept {
        return begin();
    }

    const_iterator cend() const noexcept {
        return end();
    }

    LeafRunSpan& operator[](size_t index) {
        return begin()[index];
    }

    const LeafRunSpan& operator[](size_t index) const {
        return begin()[index];
    }

    LeafRunSpan& back() {
        return (*this)[size() - 1];
    }

    const LeafRunSpan& back() const {
        return (*this)[size() - 1];
    }

    void reserve(size_t size) {
        requireMutable().reserve(size);
    }

    void push_back(LeafRunSpan span) {
        requireMutable().push_back(std::move(span));
    }

    template <typename Iterator>
    void insert(
        iterator position,
        Iterator first,
        Iterator last) {
        auto& working = requireMutable();
        if (position != end()) {
            throw std::logic_error(
                "HAL run span insertion is append-only");
        }
        working.insert(working.end(), first, last);
    }

    LeafSpanList& operator=(
        std::vector<LeafRunSpan>&& spans) {
        requireMutable() = std::move(spans);
        return *this;
    }

    void bindFlat(FlatLeafSpanStorage& flat, uint64_t offset) {
        const size_t count = requireMutable().size();
        if (count > std::numeric_limits<uint32_t>::max()) {
            throw std::overflow_error("Too many occurrences in one HAL run");
        }
        state_.emplace<FlatView>(
            FlatView{&flat, offset, static_cast<uint32_t>(count)});
    }

private:
    std::vector<LeafRunSpan>& requireMutable() {
        auto* working = std::get_if<std::vector<LeafRunSpan>>(&state_);
        if (working == nullptr) {
            throw std::logic_error(
                "Cannot mutate compacted HAL run spans");
        }
        return *working;
    }

    std::variant<std::vector<LeafRunSpan>, FlatView> state_;
};



class FlatPresenceStorage {
public:
    explicit FlatPresenceStorage(size_t node_count)
        : node_count_(node_count),
          words_per_run_((node_count + 63) / 64) {}

    uint64_t append(
        const std::vector<uint8_t>& presence) {
        if (presence.size() != node_count_) {
            throw std::invalid_argument(
                "HAL run presence width differs from the tree");
        }
        const uint64_t offset = words_.size();
        words_.resize(
            words_.size() + words_per_run_,
            0);
        for (size_t index = 0;
             index < presence.size();
             ++index) {
            if (presence[index] != 0) {
                words_[static_cast<size_t>(offset) +
                       index / 64] |=
                    uint64_t{1} << (index % 64);
            }
        }
        return offset;
    }

    bool contains(
        uint64_t offset,
        size_t node_id) const {
        if (node_id >= node_count_ ||
            offset > words_.size() ||
            words_per_run_ >
                words_.size() - offset) {
            throw std::out_of_range(
                "HAL compact presence lookup is outside its domain");
        }
        return (words_[static_cast<size_t>(offset) +
                       node_id / 64] &
                (uint64_t{1} << (node_id % 64))) != 0;
    }

    size_t capacityBytes() const noexcept {
        return words_.capacity() * sizeof(uint64_t);
    }

private:
    size_t node_count_ = 0;
    size_t words_per_run_ = 0;
    std::vector<uint64_t> words_;
};

struct LeafOccurrence {
    uint64_t run_id = 0;
    const LeafRunSpan* span = nullptr;
    bool forward_to_canonical = true;
    uint32_t copy_index = 0;
    uint32_t sequence_rank = 0;
};

class BlockIdList {
    struct InlineIds {
        std::array<uint64_t, 2> values{};
        uint8_t count = 0;
    };

public:
    using iterator = uint64_t*;
    using const_iterator = const uint64_t*;

    size_t size() const noexcept {
        if (const auto* small = std::get_if<InlineIds>(&state_)) {
            return small->count;
        }
        return std::get<std::vector<uint64_t>>(state_).size();
    }

    bool empty() const noexcept {
        return size() == 0;
    }

    iterator begin() noexcept {
        if (auto* small = std::get_if<InlineIds>(&state_)) {
            return small->values.data();
        }
        return std::get<std::vector<uint64_t>>(state_).data();
    }

    iterator end() noexcept {
        return begin() + size();
    }

    const_iterator begin() const noexcept {
        if (const auto* small = std::get_if<InlineIds>(&state_)) {
            return small->values.data();
        }
        return std::get<std::vector<uint64_t>>(state_).data();
    }

    const_iterator end() const noexcept {
        return begin() + size();
    }

    void push_back(uint64_t value) {
        if (auto* small = std::get_if<InlineIds>(&state_)) {
            if (small->count < small->values.size()) {
                small->values[small->count++] = value;
                return;
            }
            std::vector<uint64_t> many;
            many.reserve(4);
            many.insert(
                many.end(),
                small->values.begin(),
                small->values.end());
            many.push_back(value);
            state_.emplace<std::vector<uint64_t>>(std::move(many));
        } else {
            std::get<std::vector<uint64_t>>(state_).push_back(value);
        }
    }

    template <typename Iterator>
    void insert(
        iterator position,
        Iterator first,
        Iterator last) {
        if (position != end()) {
            throw std::logic_error(
                "HAL Block provenance insertion is append-only");
        }
        for (; first != last; ++first) {
            push_back(*first);
        }
    }

    void erase(iterator first, iterator last) {
        if (last != end()) {
            throw std::logic_error(
                "HAL Block provenance erasure must trim a suffix");
        }
        const size_t kept =
            static_cast<size_t>(first - begin());
        if (auto* many = std::get_if<std::vector<uint64_t>>(&state_)) {
            many->resize(kept);
            if (kept <= 2) {
                InlineIds small;
                std::copy(many->begin(), many->end(), small.values.begin());
                small.count = static_cast<uint8_t>(kept);
                state_.emplace<InlineIds>(small);
            }
        } else {
            std::get<InlineIds>(state_).count = static_cast<uint8_t>(kept);
        }
    }

    friend bool operator==(
        const BlockIdList& lhs,
        const BlockIdList& rhs) {
        return lhs.size() == rhs.size() &&
               std::equal(
                   lhs.begin(),
                   lhs.end(),
                   rhs.begin());
    }

private:
    std::variant<InlineIds, std::vector<uint64_t>> state_{InlineIds{}};
};

struct ColumnRun {
    uint64_t run_id = 0;
    uint64_t block_id = 0;
    uint32_t col_beg = 0;
    uint32_t col_end = 0;
    bool secondary_homology = false;
    uint64_t presence_offset = 0;
    LeafSpanList leaf_spans;
    BlockIdList source_block_ids;
};

constexpr uint64_t kCommonRunCacheMagic =
    0x52414d415852554eULL;
constexpr uint64_t kCommonRunCacheVersion = 1;

struct CacheFileGuard {
    std::filesystem::path path;
    bool armed = true;
    ~CacheFileGuard() {
        if (!armed) {
            return;
        }
        std::error_code error;
        std::filesystem::remove(path, error);
    }
    void release() noexcept {
        armed = false;
    }
};

std::vector<ColumnRun> readCommonColumnRuns(
    const PreparedCommonRunCache& cache,
    RunStorage& storage) {
    std::ifstream metadata_input(
        cache.metadata_path,
        std::ios::binary);
    std::ifstream dna_input(
        cache.dna_path,
        std::ios::binary);
    if (!metadata_input || !dna_input) {
        throw std::runtime_error(
            "Cannot reopen prepared common run cache");
    }
    const auto header =
        readPreparedPod<std::array<uint64_t, 7>>(
            metadata_input);
    if (header[0] != kCommonRunCacheMagic ||
        header[1] != kCommonRunCacheVersion) {
        throw std::runtime_error(
            "Prepared common run cache has an unsupported format");
    }
    const uint64_t identity_count = header[2];
    const uint64_t run_count = header[3];
    const uint64_t occurrence_count = header[4];
    const uint64_t dna_bytes = header[5];
    if (header[6] != 0 ||
        dna_bytes != cache.dna_bytes ||
        identity_count >
            std::numeric_limits<uint32_t>::max() ||
        run_count >
            static_cast<uint64_t>(
                std::numeric_limits<size_t>::max())) {
        throw std::runtime_error(
            "Prepared common run cache header is inconsistent");
    }
    for (uint64_t identity_id = 0;
         identity_id < identity_count;
         ++identity_id) {
        const uint32_t actual_id =
            storage.intern(
                readPreparedString(metadata_input));
        if (actual_id != identity_id) {
            throw std::runtime_error(
                "Prepared common run identity order is inconsistent");
        }
    }

    std::vector<ColumnRun> runs;
    runs.reserve(static_cast<size_t>(run_count));
    uint64_t observed_occurrences = 0;
    uint64_t observed_dna_bytes = 0;

    for (uint64_t run_index = 0;
         run_index < run_count;
         ++run_index) {
        const auto metadata =
            readPreparedPod<std::array<uint64_t, 7>>(
                metadata_input);
        if (metadata[2] >
            std::numeric_limits<uint32_t>::max() ||
            metadata[3] >
                std::numeric_limits<uint32_t>::max() ||
            metadata[2] >= metadata[3] ||
            metadata[4] > 1 ||
            metadata[6] >
                std::numeric_limits<uint32_t>::max() ||
            metadata[6] >
                occurrence_count -
                    observed_occurrences) {
            throw std::runtime_error(
                "Prepared common run metadata is out of range");
        }
        ColumnRun run;
        run.run_id = metadata[0];
        run.block_id = metadata[1];
        run.col_beg =
            static_cast<uint32_t>(metadata[2]);
        run.col_end =
            static_cast<uint32_t>(metadata[3]);
        run.secondary_homology =
            metadata[4] != 0;
        for (uint64_t source_index = 0;
             source_index < metadata[5];
             ++source_index) {
            run.source_block_ids.push_back(
                readPreparedPod<uint64_t>(
                    metadata_input));
        }
        run.leaf_spans.reserve(
            static_cast<size_t>(metadata[6]));
        for (uint64_t span_index = 0;
             span_index < metadata[6];
             ++span_index) {
            const auto span_metadata =
                readPreparedPod<std::array<uint64_t, 4>>(
                    metadata_input);
            if ((span_metadata[3] >> 33U) != 0 ||
                static_cast<uint32_t>(
                    span_metadata[0]) >=
                    identity_count ||
                static_cast<uint32_t>(
                    span_metadata[1] >> 32U) >=
                    identity_count ||
                static_cast<uint32_t>(
                    span_metadata[1]) >=
                    identity_count) {
                throw std::runtime_error(
                    "Prepared common run span metadata is out of range");
            }
            LeafRunSpan span;
            span.storage = &storage;
            span.row_ordinal =
                static_cast<uint32_t>(
                    span_metadata[0] >> 32U);
            span.leaf_name =
                static_cast<uint32_t>(
                    span_metadata[0]);
            span.chr_name =
                static_cast<uint32_t>(
                    span_metadata[1] >> 32U);
            span.hal_sequence_name =
                static_cast<uint32_t>(
                    span_metadata[1]);
            span.start = span_metadata[2];
            span.length =
                static_cast<uint32_t>(
                    span_metadata[3] >> 1U);
            span.reversed =
                (span_metadata[3] & 1U) != 0;
            if (span.length >
                dna_bytes - observed_dna_bytes) {
                throw std::runtime_error(
                    "Prepared common run spans exceed their DNA spool");
            }
            span.dna_offset =
                storage.appendDNAFrom(
                    dna_input,
                    span.length);
            observed_dna_bytes += span.length;
            ++observed_occurrences;
            run.leaf_spans.push_back(
                std::move(span));
        }
        runs.push_back(std::move(run));
    }
    if (observed_occurrences != occurrence_count ||
        observed_dna_bytes != dna_bytes ||
        metadata_input.peek() !=
            std::char_traits<char>::eof() ||
        dna_input.peek() !=
            std::char_traits<char>::eof()) {
        throw std::runtime_error(
            "Prepared common run cache has trailing or missing data");
    }
    return runs;
}

void writeCommonRunCache(
    const std::vector<ColumnRun>& runs,
    const RunStorage& storage,
    const std::filesystem::path& scratch_directory,
    const CommonRunPreparationStats& stats,
    const PreparedExportInput& prepared) {
    static std::atomic<uint64_t> next_id{0};
    std::filesystem::path metadata_path;
    std::filesystem::path dna_path;
    const uint64_t clock_id = static_cast<uint64_t>(
        std::chrono::steady_clock::now()
            .time_since_epoch()
            .count());
    do {
        metadata_path =
            scratch_directory /
            ("ramax-common-runs-" +
             std::to_string(clock_id) + "-" +
             std::to_string(
                 next_id.fetch_add(
                     1,
                     std::memory_order_relaxed)) +
             ".bin");
        dna_path = metadata_path;
        dna_path += ".dna";
    } while (std::filesystem::exists(metadata_path) ||
             std::filesystem::exists(dna_path));
    CacheFileGuard metadata_guard{metadata_path};
    CacheFileGuard dna_guard{dna_path};

    uint64_t occurrence_count = 0;
    uint64_t dna_bytes = 0;
    for (const auto& run : runs) {
        if (run.leaf_spans.size() >
            std::numeric_limits<uint32_t>::max()) {
            throw std::overflow_error(
                "Too many occurrences in one compact common run");
        }
        if (run.leaf_spans.size() >
            std::numeric_limits<uint64_t>::max() -
                occurrence_count) {
            throw std::overflow_error(
                "Compact common run occurrence count overflow");
        }
        occurrence_count += run.leaf_spans.size();
        for (const auto& span : run.leaf_spans) {
            if (span.length >
                std::numeric_limits<uint64_t>::max() -
                    dna_bytes) {
                throw std::overflow_error(
                    "Compact common run DNA size overflow");
            }
            dna_bytes += span.length;
        }
    }
    if (storage.identityCount() >
        std::numeric_limits<uint32_t>::max()) {
        throw std::overflow_error(
            "Compact common run identity count overflow");
    }

    // This is the former compact-run spool promoted to a reusable artifact:
    // identities and run boundaries precede the same fixed-width leaf-span
    // records, while DNA remains in one sequential companion file.
    std::ofstream metadata_output(
        metadata_path,
        std::ios::binary | std::ios::trunc);
    std::ofstream dna_output(
        dna_path,
        std::ios::binary | std::ios::trunc);
    if (!metadata_output || !dna_output) {
        throw std::runtime_error(
            "Cannot create prepared common run cache");
    }
    writePreparedPod(
        metadata_output,
        std::array<uint64_t, 7>{
            kCommonRunCacheMagic,
            kCommonRunCacheVersion,
            storage.identityCount(),
            runs.size(),
            occurrence_count,
            dna_bytes,
            0});
    for (uint32_t identity_id = 0;
         identity_id < storage.identityCount();
         ++identity_id) {
        writePreparedString(
            metadata_output,
            storage.identity(identity_id));
    }
    for (const auto& run : runs) {
        writePreparedPod(
            metadata_output,
            std::array<uint64_t, 7>{
                run.run_id,
                run.block_id,
                run.col_beg,
                run.col_end,
                run.secondary_homology ? 1ULL : 0ULL,
                run.source_block_ids.size(),
                run.leaf_spans.size()});
        for (uint64_t source_block_id :
             run.source_block_ids) {
            writePreparedPod(
                metadata_output,
                source_block_id);
        }
        for (const auto& span : run.leaf_spans) {
            writePreparedPod(
                metadata_output,
                std::array<uint64_t, 4>{
                    (static_cast<uint64_t>(
                         span.row_ordinal) << 32U) |
                        span.leaf_name,
                    (static_cast<uint64_t>(
                         span.chr_name) << 32U) |
                        span.hal_sequence_name,
                    span.start,
                    (static_cast<uint64_t>(
                         span.length) << 1U) |
                        span.reversed});
            const auto dna = spanDNA(span);
            if (dna.size() != span.length) {
                throw std::runtime_error(
                    "Compact common run DNA length is inconsistent");
            }
            dna_output.write(
                dna.data(),
                static_cast<std::streamsize>(
                    dna.size()));
            if (!dna_output) {
                throw std::runtime_error(
                    "Failed writing compact common run DNA");
            }
        }
    }
    metadata_output.close();
    dna_output.close();
    if (!metadata_output || !dna_output) {
        throw std::runtime_error(
            "Failed closing prepared common run cache");
    }
    std::error_code size_error;
    if (std::filesystem::file_size(
            dna_path,
            size_error) != dna_bytes ||
        size_error) {
        throw std::runtime_error(
            "Prepared common run DNA spool size is inconsistent");
    }

    PreparedCommonRunCache cache{
        metadata_path,
        dna_path,
        dna_bytes,
        stats};
    prepared.publishCommonRunCacheLocked(
        std::move(cache));
    metadata_guard.release();
    dna_guard.release();
}




void compactRuns(
    std::vector<ColumnRun>& runs,
    RunStorage& storage,
    FlatLeafSpanStorage& flat,
    const std::filesystem::path& scratch_directory) {
    static std::atomic<uint64_t> next_id{0};
    std::filesystem::path dna_path;
    const auto clock_id = std::chrono::steady_clock::now().time_since_epoch().count();
    do {
        dna_path = scratch_directory /
            ("ramax-compact-runs-" + std::to_string(clock_id) + "-" +
             std::to_string(next_id.fetch_add(1, std::memory_order_relaxed)) + ".dna");
    } while (std::filesystem::exists(dna_path));
    CacheFileGuard dna_guard{dna_path};
    std::ofstream dna_output(dna_path, std::ios::binary | std::ios::trunc);
    if (!dna_output) {
        throw std::runtime_error("Cannot create compact HAL run DNA spool");
    }
    size_t occurrence_count = 0;
    for (const auto& run : runs) {
        if (run.leaf_spans.size() > flat.spans.max_size() - occurrence_count) {
            throw std::overflow_error("HAL flat occurrence storage overflow");
        }
        occurrence_count += run.leaf_spans.size();
    }
    // Move metadata directly to its final flat order, freeing each former
    // per-run allocation as we go. Only the DNA needs a disk-backed store.
    flat.spans.reserve(occurrence_count);
    uint64_t dna_bytes = 0;
    for (auto& run : runs) {
        const size_t offset = flat.spans.size();
        for (auto span : run.leaf_spans) {
            const auto dna = spanDNA(span);
            if (dna.size() > std::numeric_limits<uint64_t>::max() - dna_bytes) {
                throw std::overflow_error("Compact HAL run DNA spool size overflow");
            }
            dna_output.write(dna.data(), static_cast<std::streamsize>(dna.size()));
            span.dna_offset = dna_bytes;
            flat.spans.push_back(span);
            dna_bytes += dna.size();
        }
        run.leaf_spans.bindFlat(flat, offset);
    }
    dna_output.close();
    if (!dna_output || std::filesystem::file_size(dna_path) != dna_bytes) {
        throw std::runtime_error("Failed writing compact HAL run DNA spool");
    }
    storage.clearDNA();
#if defined(__GLIBC__)
    ::malloc_trim(0);
#endif
    storage.adoptExternalDNA(
        dna_path,
        dna_bytes);
    dna_guard.release();
}

const ColumnRun& columnRunById(
    const std::vector<ColumnRun>& runs,
    uint64_t run_id) {
    if (run_id == 0 ||
        run_id > runs.size() ||
        runs[static_cast<size_t>(run_id - 1)]
                .run_id != run_id) {
        throw std::out_of_range(
            "HAL normalized run id is outside its dense domain");
    }
    return runs[static_cast<size_t>(run_id - 1)];
}

struct OrientedOccurrence {
    OccurrenceId occurrence_id = 0;
    uint64_t run_id = 0;
    uint32_t copy_index = 0;
    bool forward = true;
};
struct SequenceGap {
    uint64_t start = 0;
    uint32_t length = 0;
};


struct SequenceModel {
    std::string seq_name;
    std::string dna;
    std::vector<OrientedOccurrence> path;
    std::vector<ReferenceJoin> joins;
    std::vector<SequenceGap> gaps;
};

constexpr uint32_t kMissingDenseIndex =
    std::numeric_limits<uint32_t>::max();

struct ModelOccurrence {
    uint64_t start = 0;
    uint32_t run_index = kMissingDenseIndex;
    uint32_t copy_index = 0;
    uint32_t sequence_index = kMissingDenseIndex;
    uint32_t length = 0;
    bool forward = true;
};

struct NodeRun {
    uint64_t run_id = 0;
    OccurrenceId first_occurrence = 0;
    uint32_t occurrence_count = 0;
    uint32_t dna_length = 0;
    uint64_t dna_offset = 0;
};

struct ChildRunCopies {
    uint64_t run_id = 0;
    uint32_t values_offset = 0;
    uint32_t value_count = 0;
};

struct ChildCopyTable {
    int child_id = -1;
    std::vector<ChildRunCopies> runs;
    std::vector<uint32_t> values;
    std::vector<uint32_t> index_by_run;

    void indexDenseRuns() {
        // Keep a binary search for sparsely represented children. Dense
        // indices are rebuilt from the original table after disk replay.
        if (runs.empty() || runs.back().run_id / 2 >= runs.size() ||
            runs.size() >= kMissingDenseIndex) {
            return;
        }
        index_by_run.assign(static_cast<size_t>(runs.back().run_id) + 1, kMissingDenseIndex);
        for (size_t i = 0; i < runs.size(); ++i) {
            index_by_run.at(static_cast<size_t>(runs[i].run_id)) = static_cast<uint32_t>(i);
        }
    }
};

using ChildRunCopyMap = std::vector<ChildCopyTable>;

struct NodeModel {
    std::string genome_name;
    std::vector<SequenceModel> sequences;
    OccurrenceId first_occurrence = 0;
    std::vector<ModelOccurrence> occurrences;
    std::vector<NodeRun> runs;
    std::string run_dna;
    std::vector<uint32_t> run_index_by_id;
    ChildRunCopyMap parent_copy_by_child_run;
    std::vector<TerminalEndSupport> terminal_ends;
    // Only projected models and the root need assembled scaffold DNA.
    bool has_materialized_sequence_dna = true;
    bool has_materialized_run_dna = true;

    std::string_view runDNA(const NodeRun& run) const {
        if (!has_materialized_run_dna || run.dna_offset > run_dna.size() ||
            run.dna_length > run_dna.size() - run.dna_offset) {
            throw std::runtime_error("HAL consensus slice is outside its model");
        }
        return std::string_view(run_dna).substr(run.dna_offset, run.dna_length);
    }
};

enum class NodeModelLoadMode {
    ANCESTRY_INPUT, PROJECTION_INPUT, EMISSION_PARENT
};

void appendPlacedDNA(std::string& output, std::string_view bases, bool forward) {
    if (forward) {
        output.append(bases);
    } else {
        const size_t begin = output.size();
        if (bases.size() > output.max_size() - begin) {
            throw std::length_error("HAL scaffold exceeds addressable storage");
        }
        output.resize(begin + bases.size());
        std::transform(bases.rbegin(), bases.rend(), output.begin() + begin,
            [](unsigned char base) { return BASE_COMPLEMENT[base]; });
    }
}

template <typename T>
void writePreparedVector(
    std::ostream& output,
    const std::vector<T>& values) {
    static_assert(std::is_trivially_copyable_v<T>);
    writePreparedPod(
        output,
        static_cast<uint64_t>(values.size()));
    if (!values.empty()) {
        output.write(
            reinterpret_cast<const char*>(values.data()),
            static_cast<std::streamsize>(
                values.size() * sizeof(T)));
        if (!output) {
            throw std::runtime_error(
                "Failed writing disk-backed HAL model");
        }
    }
}

template <typename T>
std::vector<T> readPreparedVector(std::istream& input) {
    static_assert(std::is_trivially_copyable_v<T>);
    const uint64_t count = readPreparedPod<uint64_t>(input);
    if (count >
        static_cast<uint64_t>(
            std::numeric_limits<size_t>::max() /
            sizeof(T))) {
        throw std::overflow_error(
            "Disk-backed HAL model vector exceeds addressable storage");
    }
    std::vector<T> values(static_cast<size_t>(count));
    if (!values.empty()) {
        input.read(
            reinterpret_cast<char*>(values.data()),
            static_cast<std::streamsize>(
                values.size() * sizeof(T)));
        if (!input) {
            throw std::runtime_error(
                "Disk-backed HAL model is truncated");
        }
    }
    return values;
}

void writeNodeModel(
    std::ostream& output,
    const NodeModel& model) {
    constexpr uint32_t kModelVersion = 2;
    writePreparedPod(output, kModelVersion);
    writePreparedPod(output, static_cast<uint8_t>(model.has_materialized_sequence_dna));
    writePreparedPod(output, static_cast<uint8_t>(model.has_materialized_run_dna));
    writePreparedString(output, model.genome_name);
    writePreparedPod(
        output,
        static_cast<uint64_t>(model.sequences.size()));
    for (const auto& sequence : model.sequences) {
        writePreparedString(output, sequence.seq_name);
        writePreparedString(output, sequence.dna);
        writePreparedVector(output, sequence.path);
        writePreparedVector(output, sequence.joins);
        writePreparedVector(output, sequence.gaps);
    }
    writePreparedPod(output, model.first_occurrence);
    writePreparedVector(output, model.occurrences);
    writePreparedVector(output, model.runs);
    writePreparedString(output, model.run_dna);
    writePreparedVector(output, model.run_index_by_id);
    writePreparedPod(
        output,
        static_cast<uint64_t>(
            model.parent_copy_by_child_run.size()));
    for (const auto& table :
         model.parent_copy_by_child_run) {
        writePreparedPod(output, table.child_id);
        writePreparedVector(output, table.runs);
        writePreparedVector(output, table.values);
    }
    writePreparedPod(
        output,
        static_cast<uint64_t>(model.terminal_ends.size()));
    for (const auto& terminal :
         model.terminal_ends) {
        writePreparedPod(
            output,
            terminal.end.occurrence_id);
        writePreparedPod(
            output,
            static_cast<uint8_t>(terminal.end.side));
        writePreparedPod(
            output,
            terminal.occurrence_support);
        writePreparedVector(
            output,
            terminal.supporting_lineages);
        writePreparedPod(
            output,
            terminal.weighted_support);
    }
}

NodeModel readNodeModel(
    std::istream& input,
    NodeModelLoadMode load_mode,
    uint64_t record_end) {
    constexpr uint32_t kModelVersion = 2;
    if (readPreparedPod<uint32_t>(input) !=
        kModelVersion) {
        throw std::runtime_error(
            "Disk-backed HAL model has an unsupported version");
    }
    NodeModel model;
    const bool stored_sequence_dna = readPreparedPod<uint8_t>(input) != 0;
    const bool stored_run_dna = readPreparedPod<uint8_t>(input) != 0;
    model.has_materialized_sequence_dna = load_mode == NodeModelLoadMode::EMISSION_PARENT;
    model.has_materialized_run_dna = !model.has_materialized_sequence_dna;
    if ((model.has_materialized_sequence_dna && !stored_sequence_dna) ||
        (model.has_materialized_run_dna && !stored_run_dna)) {
        throw std::runtime_error("Incomplete HAL model for requested operation");
    }
    model.genome_name = readPreparedString(input);
    const uint64_t sequence_count =
        readPreparedPod<uint64_t>(input);
    if (sequence_count >
        static_cast<uint64_t>(
            std::numeric_limits<size_t>::max())) {
        throw std::overflow_error(
            "Disk-backed HAL sequence count exceeds addressable storage");
    }
    model.sequences.reserve(
        static_cast<size_t>(sequence_count));
    for (uint64_t index = 0;
         index < sequence_count;
         ++index) {
        SequenceModel sequence;
        sequence.seq_name =
            readPreparedString(input);
        if (model.has_materialized_sequence_dna) {
            sequence.dna =
                readPreparedString(input);
        } else {
            // Ancestry construction consumes paths, joins, occurrence
            // placements, and NodeRun::dna, never assembled sequence DNA.
            // Seek over that payload without allocating or copying it.
            skipPreparedString(input, record_end);
        }
        sequence.path =
            readPreparedVector<OrientedOccurrence>(input);
        sequence.joins =
            readPreparedVector<ReferenceJoin>(input);
        sequence.gaps =
            readPreparedVector<SequenceGap>(input);
        model.sequences.push_back(
            std::move(sequence));
    }
    model.first_occurrence =
        readPreparedPod<OccurrenceId>(input);
    model.occurrences =
        readPreparedVector<ModelOccurrence>(input);
    model.runs = readPreparedVector<NodeRun>(input);
    if (model.has_materialized_run_dna) {
        model.run_dna = readPreparedString(input);
        for (const auto& run : model.runs) model.runDNA(run);
    } else {
        skipPreparedString(input, record_end);
    }
    model.run_index_by_id =
        readPreparedVector<uint32_t>(input);
    const uint64_t table_count =
        readPreparedPod<uint64_t>(input);
    if (table_count >
        static_cast<uint64_t>(
            std::numeric_limits<size_t>::max())) {
        throw std::overflow_error(
            "Disk-backed HAL child table count exceeds addressable storage");
    }
    model.parent_copy_by_child_run.reserve(
        static_cast<size_t>(table_count));
    for (uint64_t index = 0;
         index < table_count;
         ++index) {
        ChildCopyTable table;
        table.child_id =
            readPreparedPod<int>(input);
        table.runs =
            readPreparedVector<ChildRunCopies>(input);
        table.values =
            readPreparedVector<uint32_t>(input);
        if (load_mode != NodeModelLoadMode::ANCESTRY_INPUT) {
            table.indexDenseRuns();
        }
        model.parent_copy_by_child_run.push_back(
            std::move(table));
    }
    const uint64_t terminal_count =
        readPreparedPod<uint64_t>(input);
    if (terminal_count >
        static_cast<uint64_t>(
            std::numeric_limits<size_t>::max())) {
        throw std::overflow_error(
            "Disk-backed HAL terminal count exceeds addressable storage");
    }
    model.terminal_ends.reserve(
        static_cast<size_t>(terminal_count));
    for (uint64_t index = 0;
         index < terminal_count;
         ++index) {
        TerminalEndSupport terminal;
        terminal.end.occurrence_id =
            readPreparedPod<OccurrenceId>(input);
        terminal.end.side =
            static_cast<OccurrenceEndSide>(
                readPreparedPod<uint8_t>(input));
        terminal.occurrence_support =
            readPreparedPod<uint32_t>(input);
        terminal.supporting_lineages =
            readPreparedVector<int>(input);
        terminal.weighted_support =
            readPreparedPod<long double>(input);
        model.terminal_ends.push_back(
            std::move(terminal));
    }
    return model;
}

class DiskNodeModelStore {
public:
    explicit DiskNodeModelStore(
        const std::filesystem::path& directory) {
        static std::atomic<uint64_t> next_id{0};
        const uint64_t clock_id = static_cast<uint64_t>(
            std::chrono::steady_clock::now()
                .time_since_epoch()
                .count());
        do {
            path_ =
                directory /
                ("ramax-hal-models-" +
                 std::to_string(clock_id) + "-" +
                 std::to_string(
                     next_id.fetch_add(
                         1,
                         std::memory_order_relaxed)) +
                 ".bin");
        } while (std::filesystem::exists(path_));
    }

    ~DiskNodeModelStore() {
        std::error_code error;
        std::filesystem::remove(path_, error);
    }

    void store(int node_id, const NodeModel& model) {
        std::ofstream output(
            path_,
            std::ios::binary | std::ios::app);
        if (!output) {
            throw std::runtime_error(
                "Cannot open disk-backed HAL model store");
        }
        const auto begin = output.tellp();
        writeNodeModel(output, model);
        const auto end = output.tellp();
        output.close();
        if (!output || begin < 0 || end < begin) {
            throw std::runtime_error(
                "Failed writing disk-backed HAL model");
        }
        records_[node_id] =
            PreparedRecordIndex{
                {},
                static_cast<uint64_t>(
                    static_cast<std::streamoff>(begin)),
                static_cast<uint64_t>(
                    static_cast<std::streamoff>(
                        end - begin))};
    }

    NodeModel load(
        int node_id,
        NodeModelLoadMode load_mode) const {
        const auto record_it =
            records_.find(node_id);
        if (record_it == records_.end()) {
            throw std::runtime_error(
                "Missing disk-backed HAL node model");
        }
        std::ifstream input(path_, std::ios::binary);
        if (!input) {
            throw std::runtime_error(
                "Cannot open disk-backed HAL model store");
        }
        if (record_it->second.offset >
            std::numeric_limits<uint64_t>::max() -
                record_it->second.size) {
            throw std::runtime_error(
                "Disk-backed HAL model index is inconsistent");
        }
        const uint64_t record_end =
            record_it->second.offset +
            record_it->second.size;
        if (record_end >
            static_cast<uint64_t>(
                std::numeric_limits<std::streamoff>::max())) {
            throw std::runtime_error(
                "Disk-backed HAL model index exceeds seekable storage");
        }
        input.seekg(
            static_cast<std::streamoff>(
                record_it->second.offset),
            std::ios::beg);
        if (!input) {
            throw std::runtime_error(
                "Disk-backed HAL model index is inconsistent");
        }
        NodeModel model =
            readNodeModel(
                input, load_mode, record_end);
        const auto end = input.tellg();
        if (end < 0 ||
            static_cast<uint64_t>(
                static_cast<std::streamoff>(end)) !=
                record_end) {
            throw std::runtime_error(
                "Disk-backed HAL model index is inconsistent");
        }
        return model;
    }

    uint64_t bytes() const {
        return std::filesystem::exists(path_)
                   ? std::filesystem::file_size(path_)
                   : 0;
    }

private:
    std::filesystem::path path_;
    std::unordered_map<int, PreparedRecordIndex> records_;
};


const ChildCopyTable* findChildCopies(
    const ChildRunCopyMap& mappings,
    int child_id) {
    const auto it = std::lower_bound(
        mappings.begin(),
        mappings.end(),
        child_id,
        [](const ChildCopyTable& mapping, int id) {
            return mapping.child_id < id;
        });
    return it != mappings.end() && it->child_id == child_id
               ? &*it
               : nullptr;
}

ChildCopyTable* findChildCopies(
    ChildRunCopyMap& mappings,
    int child_id) {
    const auto it = std::lower_bound(
        mappings.begin(),
        mappings.end(),
        child_id,
        [](const ChildCopyTable& mapping, int id) {
            return mapping.child_id < id;
        });
    return it != mappings.end() && it->child_id == child_id
               ? &*it
               : nullptr;
}

std::span<const uint32_t> childCopiesForRun(
    const ChildCopyTable& mapping,
    uint64_t run_id) {
    if (!mapping.index_by_run.empty()) {
        if (run_id >= mapping.index_by_run.size()) {
            return {};
        }
        const uint32_t index = mapping.index_by_run[run_id];
        if (index == kMissingDenseIndex) {
            return {};
        }
        const auto& record = mapping.runs[index];
        return {mapping.values.data() + record.values_offset, record.value_count};
    }
    const auto it = std::lower_bound(
        mapping.runs.begin(),
        mapping.runs.end(),
        run_id,
        [](const ChildRunCopies& copies, uint64_t id) {
            return copies.run_id < id;
        });
    if (it == mapping.runs.end() || it->run_id != run_id) {
        return {};
    }
    return std::span<const uint32_t>(
        mapping.values.data() + it->values_offset,
        it->value_count);
}

const NodeRun* findNodeRun(
    const NodeModel& model,
    uint64_t run_id) {
    if (run_id >= model.run_index_by_id.size()) {
        return nullptr;
    }
    const uint32_t index =
        model.run_index_by_id[static_cast<size_t>(run_id)];
    return index == kMissingDenseIndex ? nullptr
                                       : &model.runs[index];
}

const ModelOccurrence& modelOccurrence(
    const NodeModel& model,
    OccurrenceId occurrence_id) {
    if (occurrence_id < model.first_occurrence ||
        occurrence_id - model.first_occurrence >=
            model.occurrences.size()) {
        throw std::out_of_range(
            "Unknown HAL model occurrence id");
    }
    return model.occurrences[static_cast<size_t>(
        occurrence_id - model.first_occurrence)];
}

ModelOccurrence& modelOccurrence(
    NodeModel& model,
    OccurrenceId occurrence_id) {
    return const_cast<ModelOccurrence&>(
        modelOccurrence(
            static_cast<const NodeModel&>(model),
            occurrence_id));
}

void logHalMemory(
    std::string_view stage,
    size_t run_count,
    size_t occurrence_count) {
    const auto memory =
        RaMAxMemory::readProcessMemorySnapshot();
    spdlog::info(
        "[hal-memory] stage={} rss_kib={} peak_rss_kib={} "
        "virtual_kib={} runs={} occurrences={} available={}",
        stage,
        memory.rss_kib,
        memory.peak_rss_kib,
        memory.virtual_kib,
        run_count,
        occurrence_count,
        memory.available);
}



struct ChildEdgeContribution {
    long double weighted_support = 0.0L;
    uint64_t to = 0;
    uint64_t minimum_gap = std::numeric_limits<uint64_t>::max();
    size_t next = 0;
    uint32_t occurrence_support = 0;
    int child_id = -1;
    bool from_forward_to_canonical = true;
    bool to_forward_to_canonical = true;
};

struct FastInferenceResult {
    std::vector<uint8_t> present_by_node;
    std::vector<double> margin;
};

struct NodeModelBuildTimings {
    size_t candidate_occurrence_count = 0;
    size_t edge_count = 0;
    size_t path_count = 0;
    uint64_t candidate_filter_ms = 0;
    uint64_t run_dna_ms = 0;
    uint64_t edge_collect_ms = 0;
    uint64_t path_decompose_ms = 0;
    uint64_t sequence_materialize_ms = 0;
    uint64_t total_ms = 0;
};

struct RunPairKey {
    uint64_t from = 0;
    uint64_t to = 0;
    bool from_forward_to_canonical = true;
    bool to_forward_to_canonical = true;

    bool operator==(const RunPairKey& other) const {
        return from == other.from &&
               to == other.to &&
               from_forward_to_canonical == other.from_forward_to_canonical &&
               to_forward_to_canonical == other.to_forward_to_canonical;
    }
};

struct RunPairKeyHash {
    size_t operator()(const RunPairKey& key) const noexcept {
        size_t seed = std::hash<uint64_t>{}(key.from);
        seed ^= std::hash<uint64_t>{}(key.to) + 0x9e3779b97f4a7c15ULL + (seed << 6U) + (seed >> 2U);
        seed ^= std::hash<bool>{}(key.from_forward_to_canonical) +
                0x9e3779b97f4a7c15ULL + (seed << 6U) + (seed >> 2U);
        seed ^= std::hash<bool>{}(key.to_forward_to_canonical) +
                0x9e3779b97f4a7c15ULL + (seed << 6U) + (seed >> 2U);
        return seed;
    }
};


template <typename VariantLike>
std::string fetchSubSequence(const VariantLike& shared_mv,
                             const std::string& chr,
                             uint64_t start,
                             uint64_t length) {
    return std::visit([&](const auto& mgr) -> std::string {
        using PtrType = std::decay_t<decltype(mgr)>;
        if constexpr (std::is_same_v<PtrType, std::unique_ptr<SeqPro::SequenceManager>>) {
            auto chr_id = mgr->getSequenceId(chr);
            return mgr->getSubSequence(chr_id, start, length);
        } else if constexpr (std::is_same_v<PtrType, std::unique_ptr<SeqPro::MaskedSequenceManager>>) {
            auto chr_id = mgr->getSequenceId(chr);
            return mgr->getOriginalManager().getSubSequence(chr_id, start, length);
        } else {
            throw std::runtime_error("Unsupported SeqPro manager variant");
        }
    }, *shared_mv);
}

template <typename VariantLike>
uint64_t fetchSequenceLength(const VariantLike& shared_mv, const std::string& chr) {
    return std::visit([&](const auto& mgr) -> uint64_t {
        using PtrType = std::decay_t<decltype(mgr)>;
        if constexpr (std::is_same_v<PtrType, std::unique_ptr<SeqPro::SequenceManager>>) {
            return mgr->getSequenceLength(chr);
        } else if constexpr (std::is_same_v<PtrType, std::unique_ptr<SeqPro::MaskedSequenceManager>>) {
            return mgr->getOriginalManager().getSequenceLength(chr);
        } else {
            throw std::runtime_error("Unsupported SeqPro manager variant");
        }
    }, *shared_mv);
}

template <typename VariantLike>
std::vector<std::string> fetchSequenceNames(const VariantLike& shared_mv) {
    return std::visit([&](const auto& mgr) -> std::vector<std::string> {
        return mgr->getSequenceNames();
    }, *shared_mv);
}

std::string makeQualifiedLeafSequenceName(
    const std::string& species,
    const std::string& chr) {
    const std::string prefix =
        species + ".";
    if (chr.starts_with(prefix)) {
        return chr;
    }
    return prefix + chr;
}

std::string makeLeafRowId(const std::string& species, const std::string& chr) {
    return species + '\x1f' + chr;
}

bool normalizeRootNode(NewickParser& parser, const std::string& requested_root_name) {
    const auto& nodes = parser.getNodes();
    int root_id = -1;
    for (const auto& node : nodes) {
        if (node.father != -1) {
            continue;
        }
        if (root_id != -1) {
            throw std::runtime_error("HAL export phylogeny contains multiple roots");
        }
        root_id = node.id;
    }
    if (root_id == -1) {
        throw std::runtime_error("HAL export phylogeny has no root");
    }

    if (nodes[static_cast<size_t>(root_id)].isLeaf) {
        NewickTreeNode artificial_root;
        artificial_root.id = parser.currentIndex_++;
        artificial_root.name =
            requested_root_name.empty() ? std::string("ancestor") : requested_root_name;
        artificial_root.father = -1;
        artificial_root.isLeaf = false;
        artificial_root.branchLength = 0.0;
        artificial_root.leftChild = root_id;
        artificial_root.rightChild = -1;
        parser.nodes_[static_cast<size_t>(root_id)].father = artificial_root.id;
        parser.nodes_[static_cast<size_t>(root_id)].branchLength = 1.0;
        parser.nodes_.push_back(std::move(artificial_root));
        return true;
    }

    if (nodes[static_cast<size_t>(root_id)].name.empty()) {
        parser.nodes_[static_cast<size_t>(root_id)].name =
            requested_root_name.empty() ? std::string("ancestor") : requested_root_name;
        return true;
    }
    return false;
}

void validateLeafNamesExact(
    const NewickParser& parser,
    const std::map<SpeciesName, SeqPro::SharedManagerVariant>& seqpro_managers) {
    std::vector<std::string> tree_leaves = parser.getLeafNames();
    std::vector<std::string> manager_leaves;
    manager_leaves.reserve(seqpro_managers.size());
    for (const auto& [species_name, manager] : seqpro_managers) {
        (void)manager;
        manager_leaves.push_back(species_name);
    }
    std::sort(tree_leaves.begin(), tree_leaves.end());
    std::sort(manager_leaves.begin(), manager_leaves.end());
    if (tree_leaves == manager_leaves) {
        return;
    }

    std::ostringstream message;
    message << "HAL export leaf names differ between the phylogeny and sequence managers";
    std::vector<std::string> missing_in_tree;
    std::vector<std::string> missing_in_managers;
    std::set_difference(
        manager_leaves.begin(),
        manager_leaves.end(),
        tree_leaves.begin(),
        tree_leaves.end(),
        std::back_inserter(missing_in_tree));
    std::set_difference(
        tree_leaves.begin(),
        tree_leaves.end(),
        manager_leaves.begin(),
        manager_leaves.end(),
        std::back_inserter(missing_in_managers));
    for (const auto& name : missing_in_tree) {
        message << "; missing in tree: " << name;
    }
    for (const auto& name : missing_in_managers) {
        message << "; missing sequence manager: " << name;
    }
    throw std::runtime_error(message.str());
}

std::string formatScaffoldName(const std::string& genome_name, size_t index) {
    return genome_name + "refChr" + std::to_string(index);
}

std::vector<int> computePostorderInternal(const TreeMeta& tree, int node_id) {
    std::vector<int> out;
    std::function<void(int)> dfs = [&](int cur) {
        for (int child : tree.nodes[cur].children) {
            dfs(child);
        }
        if (!tree.nodes[cur].is_leaf) {
            out.push_back(cur);
        }
    };
    dfs(node_id);
    return out;
}

std::vector<uint8_t> inferDescendantUnionPresence(
    const TreeMeta& tree,
    const std::vector<uint8_t>& leaf_present) {
    if (leaf_present.size() != tree.leaf_ids.size()) {
        throw std::runtime_error(
            "Descendant-union inference received a malformed leaf state vector");
    }
    std::vector<uint8_t> present_by_node(
        tree.nodes.size(),
        0);
    for (int leaf_id : tree.leaf_ids) {
        const int leaf_index =
            tree.nodes[leaf_id].leaf_index;
        present_by_node[leaf_id] =
            leaf_present[
                static_cast<size_t>(leaf_index)];
    }
    for (int node_id : tree.internal_postorder) {
        const auto& node = tree.nodes[node_id];
        present_by_node[node_id] =
            std::any_of(
                node.children.begin(),
                node.children.end(),
                [&](int child_id) {
                    return present_by_node[child_id] != 0;
                });
    }
    return present_by_node;
}

FastInferenceResult inferDescendantUnionFast(
    const TreeMeta& tree,
    const std::vector<uint8_t>& leaf_present) {
    FastInferenceResult result;
    result.present_by_node =
        inferDescendantUnionPresence(
            tree,
            leaf_present);
    result.margin.assign(tree.nodes.size(), 1.0);
    return result;
}

BlockMSA buildBlockMSA(
    const BlockPtr& block,
    const TreeMeta& tree,
    const std::map<SpeciesName, SeqPro::SharedManagerVariant>& seqpro_managers) {
    if (!block) {
        throw std::runtime_error("Null block passed to buildBlockMSA");
    }

    std::unordered_map<std::string, std::string> sequences;
    // Freeze source case separately, but make every alignment decision on
    // uppercase DNA. HAL soft masking is restored only during HAL replay.
    std::unordered_map<std::string, std::string> output_sequences;
    std::unordered_map<ChrName, Cigar_t> cigars;
    std::unordered_map<std::string, LeafRow> rows;
    std::vector<std::pair<SpeciesChrPair, SegPtr>> occurrences;
    bool secondary_homology = false;

    {
        std::shared_lock block_lock(block->rw);
        occurrences.reserve(block->anchors.size());
        for (const auto& [species_chr, segment] : block->anchors) {
            const auto node_it = tree.name_to_id.find(species_chr.first);
            if (node_it == tree.name_to_id.end() || !tree.nodes[node_it->second].is_leaf) {
                continue;
            }
            secondary_homology =
                secondary_homology ||
                !segment->isPrimary();
            occurrences.emplace_back(species_chr, segment);
        }
    }
    std::sort(occurrences.begin(), occurrences.end(),
              [](const auto &lhs, const auto &rhs) {
                const auto &lhs_key = lhs.first;
                const auto &rhs_key = rhs.first;
                const auto &lhs_segment = lhs.second;
                const auto &rhs_segment = rhs.second;
                return std::tie(lhs_key.first, lhs_key.second,
                                lhs_segment->start, lhs_segment->length,
                                lhs_segment->strand, lhs_segment->align_role) <
                       std::tie(rhs_key.first, rhs_key.second,
                                rhs_segment->start, rhs_segment->length,
                                rhs_segment->strand, rhs_segment->align_role);
              });

    std::unordered_map<std::string, uint32_t> next_occurrence;
    std::vector<std::string> reference_rows;
    for (const auto &[species_chr, segment] : occurrences) {
      auto mgr_it = seqpro_managers.find(species_chr.first);
      if (mgr_it == seqpro_managers.end()) {
        continue;
      }

      const std::string sequence_key =
          makeLeafRowId(species_chr.first, species_chr.second);
      const uint32_t occurrence = next_occurrence[sequence_key]++;
      const std::string row_id =
          sequence_key + '\1' + std::to_string(occurrence);
      std::string dna = fetchSubSequence(mgr_it->second, species_chr.second,
                                         segment->start, segment->length);
      std::string output_dna = dna;
      std::transform(
          dna.begin(),
          dna.end(),
          dna.begin(),
          [](unsigned char base) {
              return static_cast<char>(std::toupper(base));
          });
      if (segment->strand == Strand::REVERSE) {
        reverseComplement(dna);
        reverseComplement(output_dna);
      }
      sequences.emplace(row_id, std::move(dna));
      output_sequences.emplace(
          row_id, std::move(output_dna));
      cigars.emplace(row_id, segment->cigar);

      LeafRow row;
      row.row_id = row_id;
      row.leaf_name = species_chr.first;
      row.chr_name = species_chr.second;
      row.hal_sequence_name =
          makeQualifiedLeafSequenceName(species_chr.first, species_chr.second);
      row.segment_start = segment->start;
      row.segment_length = segment->length;
      row.reversed = (segment->strand == Strand::REVERSE);
      rows.emplace(row_id, std::move(row));
      if (species_chr.first == block->ref_species &&
          species_chr.second == block->ref_chr && segment->isPrimary()) {
        reference_rows.push_back(row_id);
      }
    }

    if (sequences.empty()) {
      return {};
    }
    if (reference_rows.size() != 1) {
      throw std::runtime_error(
          "HAL export failed: block " + std::to_string(block->block_id) +
          " must contain exactly one primary declared reference occurrence '" +
          block->ref_species + "." + block->ref_chr + "', found " +
          std::to_string(reference_rows.size()));
    }
    const std::string &ref_row_id = reference_rows.front();
    const auto ref_row_it = rows.find(ref_row_id);

    try {
      mergeAlignmentByRef(ref_row_id, sequences, cigars);
    } catch (const std::exception &e) {
      std::ostringstream oss;
      oss << "HAL export failed: mergeAlignmentByRef on block "
          << block->block_id << " (" << block->ref_species << ","
          << block->ref_chr << ") threw: " << e.what();
      throw std::runtime_error(oss.str());
    }

    BlockMSA msa;
    msa.block_id = block->block_id;
    msa.ref_row_id = ref_row_id;
    msa.alignment_length = sequences.at(ref_row_id).size();
    msa.secondary_homology = secondary_homology;
    msa.order_key.ref_species = block->ref_species;
    msa.order_key.ref_chr = block->ref_chr;
    msa.order_key.ref_start = ref_row_it->second.segment_start;
    msa.order_key.block_id = block->block_id;
    msa.leaf_rows.reserve(rows.size());

    for (auto& [row_id, aligned] : sequences) {
        if (aligned.size() != msa.alignment_length) {
            throw std::runtime_error(
                "HAL export failed: inconsistent aligned row length in block " +
                std::to_string(block->block_id));
        }
        const auto output_it =
            output_sequences.find(row_id);
        if (output_it == output_sequences.end()) {
            throw std::runtime_error(
                "HAL export failed: aligned occurrence lost its source case");
        }
        size_t source_index = 0;
        for (char& base : aligned) {
            if (base == '-') {
                continue;
            }
            if (source_index >= output_it->second.size()) {
                throw std::runtime_error(
                    "HAL export failed: aligned occurrence exceeds "
                    "its source sequence");
            }
            base = output_it->second[source_index++];
        }
        if (source_index != output_it->second.size()) {
            throw std::runtime_error(
                "HAL export failed: aligned occurrence did not consume "
                "its source sequence");
        }
        auto row_it = rows.find(row_id);
        if (row_it == rows.end()) {
            throw std::runtime_error("HAL export failed: aligned occurrence lost its row metadata");
        }
        row_it->second.aligned = std::move(aligned);
        msa.leaf_rows.push_back(std::move(row_it->second));
    }
    std::sort(msa.leaf_rows.begin(), msa.leaf_rows.end(), [](const LeafRow& lhs, const LeafRow& rhs) {
        return lhs.row_id < rhs.row_id;
    });
    return msa;
}
void restoreHalSoftmask(
    const LeafRunSpan& span,
    std::string& dna,
    const SoftMask::IndexMap& softmask_indexes) {
    const std::string& leaf_name =
        spanIdentity(span, span.leaf_name);
    const auto softmask_it =
        softmask_indexes.find(leaf_name);
    if (softmask_it == softmask_indexes.end() ||
        !softmask_it->second) {
        throw std::runtime_error(
            "Missing soft-mask index for leaf genome: " +
            leaf_name);
    }
    if (dna.size() != span.length) {
        throw std::runtime_error(
            "Prepared run DNA length differs from its leaf span");
    }
    std::transform(
        dna.begin(),
        dna.end(),
        dna.begin(),
        [](unsigned char base) {
            return static_cast<char>(
                std::toupper(base));
        });
    if (span.reversed) {
        reverseComplement(dna);
    }
    softmask_it->second->restore(
        spanIdentity(span, span.chr_name),
        span.start,
        dna);
    if (span.reversed) {
        reverseComplement(dna);
    }
}

struct RowRunCursor {
    size_t next_change = 0;
    uint32_t consumed = 0;
    bool present = false;
};

// Every row is uniformly gap or non-gap until the earliest transition.
// Cache each row's next transition so long ungapped rows are scanned once.
template<class Row, class Emit>
void visitElementaryRuns(const std::vector<Row>& rows,
                         std::string Row::*aligned, Emit emit) {
    if (rows.empty() || (rows.front().*aligned).empty()) {
        return;
    }
    const size_t width = (rows.front().*aligned).size();
    if (width > std::numeric_limits<uint32_t>::max()) {
        throw std::overflow_error("Elementary run column exceeds 32-bit range");
    }
    std::unordered_set<std::string_view> ids;
    for (const auto& row : rows) {
        if (!ids.insert(row.row_id).second) {
            throw std::runtime_error("Duplicate aligned occurrence row id: " + row.row_id);
        }
        if ((row.*aligned).size() != width) {
            throw std::runtime_error("Aligned occurrence rows have inconsistent column counts");
        }
    }
    std::vector<RowRunCursor> cursors(rows.size());
    for (size_t begin = 0; begin < width;) {
        size_t end = width;
        size_t present = 0;
        for (size_t i = 0; i < rows.size(); ++i) {
            auto& cursor = cursors[i];
            if (cursor.next_change == begin) {
                const auto& bases = rows[i].*aligned;
                cursor.present = bases[begin] != '-';
                const size_t change = cursor.present
                    ? bases.find('-', begin + 1)
                    : bases.find_first_not_of('-', begin + 1);
                cursor.next_change = std::min(change, width);
            }
            present += cursor.present;
            end = std::min(end, cursor.next_change);
        }
        const auto length = static_cast<uint32_t>(end - begin);
        for (size_t i = 0; i < rows.size(); ++i) {
            if (cursors[i].present && length > rows[i].segment_length - cursors[i].consumed) {
                throw std::runtime_error("Aligned occurrence non-gap length differs from its source segment: " + rows[i].row_id);
            }
        }
        if (present) {
            emit(static_cast<uint32_t>(begin), static_cast<uint32_t>(end), present, cursors);
        }
        for (auto& cursor : cursors) {
            if (cursor.present) {
                cursor.consumed += length;
            }
        }
        begin = end;
    }
    for (size_t i = 0; i < rows.size(); ++i) {
        if (cursors[i].consumed != rows[i].segment_length) {
            throw std::runtime_error("Aligned occurrence non-gap length differs from its source segment: " + rows[i].row_id);
        }
    }
}

void appendColumnRuns(const BlockMSA& msa, const TreeMeta& tree, RunStorage& storage,
                      std::vector<ColumnRun>& runs, uint64_t& next_run_id) {
    if (msa.alignment_length == 0) {
        return;
    }
    // Intern on first use, in the same column/row order as the public projector.
    std::vector<std::optional<LeafRunSpan>> row_templates(msa.leaf_rows.size());
    visitElementaryRuns(msa.leaf_rows, &LeafRow::aligned,
        [&](uint32_t begin, uint32_t end, size_t present, const auto& cursors) {
            ColumnRun run;
            run.run_id = next_run_id++;
            run.block_id = msa.block_id;
            run.source_block_ids.push_back(msa.block_id);
            run.col_beg = begin;
            run.col_end = end;
            run.secondary_homology = msa.secondary_homology;
            run.leaf_spans.reserve(present);
            for (size_t i = 0; i < cursors.size(); ++i) {
                if (!cursors[i].present) {
                    continue;
                }
                const auto& row = msa.leaf_rows[i];
                if (!row_templates[i]) {
                    if (!tree.name_to_id.contains(row.leaf_name)) {
                        throw std::runtime_error("HAL export failed: projected leaf is absent from the phylogeny");
                    }
                    auto& span = row_templates[i].emplace();
                    span.storage = &storage;
                    span.row_ordinal = parseRowOrdinal(row.row_id);
                    span.leaf_name = storage.intern(row.leaf_name);
                    span.chr_name = storage.intern(row.chr_name);
                    span.hal_sequence_name = storage.intern(makeQualifiedLeafSequenceName(row.leaf_name, row.chr_name));
                    span.reversed = row.reversed;
                }
                auto span = *row_templates[i];
                span.length = end - begin;
                span.start = projectLeafInterval(row.segment_start, row.segment_length,
                    row.reversed, cursors[i].consumed, span.length).start;
                span.dna_offset = storage.appendDNA(std::string_view(row.aligned).substr(begin, span.length));
                run.leaf_spans.push_back(span);
            }
            runs.push_back(std::move(run));
        });
}

std::vector<ColumnRun> buildColumnRuns(
    const PreparedExportInput& prepared,
    const TreeMeta& tree,
    RunStorage& storage,
    bool* source_lengths_valid = nullptr) {
    // Projection boundaries, coordinates, orientation, homology class and
    // source DNA are independent of the phylogeny topology and HAL masking.
    // The tree is used only to reject a prepared leaf outside the validated
    // leaf-name domain. Consumer-specific case is restored after the common
    // normalized geometry has been loaded.
    std::vector<ColumnRun> runs;
    uint64_t next_run_id = 1;
    replayPreparedBlocks(
        prepared,
        [&](BlockMSA msa) {
            if (source_lengths_valid != nullptr) {
                for (const auto& row : msa.leaf_rows) {
                    const size_t source_length =
                        static_cast<size_t>(
                            std::count_if(
                                row.aligned.begin(),
                                row.aligned.end(),
                                [](char base) {
                                    return base != '-';
                                }));
                    if (source_length !=
                        row.segment_length) {
                        *source_lengths_valid = false;
                    }
                }
            }
            appendColumnRuns(
                msa,
                tree,
                storage,
                runs,
                next_run_id);
        });
    return runs;
}

struct RunCoordinateTransform {
    uint32_t root = 0;
    int8_t sign = 1;
    int64_t shift = 0;
};

class RunCoordinateUnion {
public:
    explicit RunCoordinateUnion(size_t count)
        : parent_(count),
          rank_(count, 0),
          component_size_(count, 1),
          sign_to_parent_(count, 1),
          shift_to_parent_(count, 0) {
        if (count > static_cast<size_t>(
                        std::numeric_limits<uint32_t>::max())) {
            throw std::overflow_error(
                "Too many HAL column runs for coordinate unification");
        }
        std::iota(parent_.begin(), parent_.end(), 0U);
    }

    RunCoordinateTransform find(uint32_t node) {
        const uint32_t parent = parent_.at(node);
        if (parent == node) {
            return {node, 1, 0};
        }
        const auto parent_transform = find(parent);
        const int8_t old_sign = sign_to_parent_[node];
        const int64_t old_shift = shift_to_parent_[node];
        parent_[node] = parent_transform.root;
        sign_to_parent_[node] = static_cast<int8_t>(
            parent_transform.sign * old_sign);
        shift_to_parent_[node] =
            static_cast<int64_t>(parent_transform.sign) *
                old_shift +
            parent_transform.shift;
        return {
            parent_[node],
            sign_to_parent_[node],
            shift_to_parent_[node]};
    }

    bool unite(
        uint32_t first,
        uint32_t second,
        int8_t second_sign_from_first,
        int64_t second_shift_from_first) {
        const auto first_transform = find(first);
        const auto second_transform = find(second);
        if (first_transform.root == second_transform.root) {
            const int8_t expected_sign = static_cast<int8_t>(
                second_transform.sign * second_sign_from_first);
            const int64_t expected_shift =
                static_cast<int64_t>(second_transform.sign) *
                    second_shift_from_first +
                second_transform.shift;
            if (first_transform.sign != expected_sign ||
                first_transform.shift != expected_shift) {
                throw std::runtime_error(
                    "HAL run coordinate unification found an "
                    "inconsistent homology cycle");
            }
            return false;
        }

        const uint32_t first_root = first_transform.root;
        const uint32_t second_root = second_transform.root;
        if (rank_[first_root] >= rank_[second_root]) {
            const int8_t root_sign = static_cast<int8_t>(
                first_transform.sign *
                second_sign_from_first *
                second_transform.sign);
            const int64_t root_shift =
                first_transform.shift -
                static_cast<int64_t>(
                    first_transform.sign *
                    second_sign_from_first) *
                    second_shift_from_first -
                static_cast<int64_t>(root_sign) *
                    second_transform.shift;
            parent_[second_root] = first_root;
            sign_to_parent_[second_root] = root_sign;
            shift_to_parent_[second_root] = root_shift;
            component_size_[first_root] +=
                component_size_[second_root];
            if (rank_[first_root] == rank_[second_root]) {
                ++rank_[first_root];
            }
        } else {
            const int8_t root_sign = static_cast<int8_t>(
                second_transform.sign *
                second_sign_from_first *
                first_transform.sign);
            const int64_t root_shift =
                static_cast<int64_t>(second_transform.sign) *
                    second_shift_from_first +
                second_transform.shift -
                static_cast<int64_t>(root_sign) *
                    first_transform.shift;
            parent_[first_root] = second_root;
            sign_to_parent_[first_root] = root_sign;
            shift_to_parent_[first_root] = root_shift;
            component_size_[second_root] +=
                component_size_[first_root];
        }
        return true;
    }

    uint32_t componentSize(uint32_t root) const {
        return component_size_.at(root);
    }

private:
    std::vector<uint32_t> parent_;
    std::vector<uint8_t> rank_;
    std::vector<uint32_t> component_size_;
    std::vector<int8_t> sign_to_parent_;
    std::vector<int64_t> shift_to_parent_;
};


class RollbackRunConnectivity {
public:
    explicit RollbackRunConnectivity(size_t count)
        : parent_(count),
          component_size_(count, 1) {
        std::iota(parent_.begin(), parent_.end(), 0U);
    }

    size_t snapshot() const noexcept {
        return history_.size();
    }

    uint32_t find(uint32_t node) const {
        while (parent_.at(node) != node) {
            node = parent_[node];
        }
        return node;
    }

    void unite(uint32_t first, uint32_t second) {
        first = find(first);
        second = find(second);
        if (first == second) {
            return;
        }
        if (component_size_[first] <
            component_size_[second]) {
            std::swap(first, second);
        }
        history_.push_back(
            Change{
                second,
                first,
                component_size_[first]});
        parent_[second] = first;
        component_size_[first] +=
            component_size_[second];
    }

    void rollback(size_t snapshot) {
        while (history_.size() > snapshot) {
            const Change change = history_.back();
            history_.pop_back();
            parent_[change.child] = change.child;
            component_size_[change.parent] =
                change.parent_size;
        }
    }

private:
    struct Change {
        uint32_t child = 0;
        uint32_t parent = 0;
        uint32_t parent_size = 0;
    };

    std::vector<uint32_t> parent_;
    std::vector<uint32_t> component_size_;
    std::vector<Change> history_;
};

class RollbackRunCoordinateUnion {
public:
    explicit RollbackRunCoordinateUnion(size_t count)
        : parent_(count),
          component_size_(count, 1),
          sign_to_parent_(count, 1),
          shift_to_parent_(count, 0) {
        if (count > static_cast<size_t>(
                        std::numeric_limits<uint32_t>::max())) {
            throw std::overflow_error(
                "Too many HAL runs for coordinate selection");
        }
        std::iota(parent_.begin(), parent_.end(), 0U);
    }

    size_t snapshot() const noexcept {
        return history_.size();
    }

    RunCoordinateTransform find(uint32_t node) const {
        int8_t sign = 1;
        int64_t shift = 0;
        while (parent_.at(node) != node) {
            const int8_t edge_sign =
                sign_to_parent_[node];
            shift =
                static_cast<int64_t>(edge_sign) *
                    shift +
                shift_to_parent_[node];
            sign = static_cast<int8_t>(
                edge_sign * sign);
            node = parent_[node];
        }
        return {node, sign, shift};
    }

    bool unite(
        uint32_t first,
        uint32_t second,
        int8_t second_sign_from_first,
        int64_t second_shift_from_first) {
        const auto first_transform = find(first);
        const auto second_transform = find(second);
        if (first_transform.root ==
            second_transform.root) {
            return first_transform.sign ==
                       static_cast<int8_t>(
                           second_transform.sign *
                           second_sign_from_first) &&
                   first_transform.shift ==
                       static_cast<int64_t>(
                           second_transform.sign) *
                           second_shift_from_first +
                           second_transform.shift;
        }

        uint32_t first_root =
            first_transform.root;
        uint32_t second_root =
            second_transform.root;
        if (component_size_[first_root] >=
            component_size_[second_root]) {
            const int8_t root_sign =
                static_cast<int8_t>(
                    first_transform.sign *
                    second_sign_from_first *
                    second_transform.sign);
            const int64_t root_shift =
                first_transform.shift -
                static_cast<int64_t>(
                    first_transform.sign *
                    second_sign_from_first) *
                    second_shift_from_first -
                static_cast<int64_t>(root_sign) *
                    second_transform.shift;
            history_.push_back(
                Change{
                    second_root,
                    first_root,
                    component_size_[first_root],
                    sign_to_parent_[second_root],
                    shift_to_parent_[second_root]});
            parent_[second_root] = first_root;
            sign_to_parent_[second_root] =
                root_sign;
            shift_to_parent_[second_root] =
                root_shift;
            component_size_[first_root] +=
                component_size_[second_root];
        } else {
            const int8_t root_sign =
                static_cast<int8_t>(
                    second_transform.sign *
                    second_sign_from_first *
                    first_transform.sign);
            const int64_t root_shift =
                static_cast<int64_t>(
                    second_transform.sign) *
                    second_shift_from_first +
                second_transform.shift -
                static_cast<int64_t>(root_sign) *
                    first_transform.shift;
            history_.push_back(
                Change{
                    first_root,
                    second_root,
                    component_size_[second_root],
                    sign_to_parent_[first_root],
                    shift_to_parent_[first_root]});
            parent_[first_root] = second_root;
            sign_to_parent_[first_root] =
                root_sign;
            shift_to_parent_[first_root] =
                root_shift;
            component_size_[second_root] +=
                component_size_[first_root];
        }
        return true;
    }

    void rollback(size_t snapshot) {
        while (history_.size() > snapshot) {
            const Change change = history_.back();
            history_.pop_back();
            parent_[change.child] =
                change.child;
            sign_to_parent_[change.child] =
                change.child_sign;
            shift_to_parent_[change.child] =
                change.child_shift;
            component_size_[change.parent] =
                change.parent_size;
        }
    }

private:
    struct Change {
        uint32_t child = 0;
        uint32_t parent = 0;
        uint32_t parent_size = 0;
        int8_t child_sign = 1;
        int64_t child_shift = 0;
    };

    std::vector<uint32_t> parent_;
    std::vector<uint32_t> component_size_;
    std::vector<int8_t> sign_to_parent_;
    std::vector<int64_t> shift_to_parent_;
    std::vector<Change> history_;
};
struct RunNormalizationStats {
    size_t input_runs = 0;
    size_t output_runs = 0;
    size_t overlap_constraints = 0;
    size_t connected_components = 0;
    size_t duplicate_leaf_occurrences = 0;
};

int64_t checkedSignedCoordinate(uint64_t coordinate) {
    if (coordinate >
        static_cast<uint64_t>(
            std::numeric_limits<int64_t>::max())) {
        throw std::overflow_error(
            "HAL leaf coordinate exceeds signed normalization range");
    }
    return static_cast<int64_t>(coordinate);
}

int64_t runColumnLength(const ColumnRun& run) {
    if (run.col_end <= run.col_beg) {
        throw std::runtime_error(
            "HAL column run has an empty column interval");
    }
    return static_cast<int64_t>(run.col_end - run.col_beg);
}

int64_t leafBoundaryOffset(
    const LeafRunSpan& span,
    uint64_t coordinate) {
    const uint64_t end = span.start + span.length;
    if (end < span.start ||
        coordinate < span.start ||
        coordinate > end) {
        throw std::runtime_error(
            "HAL leaf overlap boundary lies outside its run span");
    }
    const uint64_t offset = span.reversed
        ? end - coordinate
        : coordinate - span.start;
    return checkedSignedCoordinate(offset);
}

struct SecondaryRunSelectionStats {
    size_t candidate_runs = 0;
    size_t accepted_runs = 0;
    size_t rejected_runs = 0;
    size_t conflict_rejected_runs = 0;
    std::unordered_set<uint64_t>
        rejected_block_ids;
    size_t redundant_runs = 0;
    uint64_t rejected_bases = 0;
    size_t primary_overlap_constraints = 0;
};

SecondaryRunSelectionStats
selectCoordinateConsistentSecondaryRuns(
    std::vector<ColumnRun>& runs) {
    SecondaryRunSelectionStats stats;
    if (runs.empty()) {
        return stats;
    }

    struct PrimaryWindow {
        uint64_t start = 0;
        uint64_t end = 0;
        uint32_t run_index = 0;
        uint32_t span_index = 0;
    };
    struct PrimaryConstraint {
        uint32_t primary_run = 0;
        uint32_t secondary_run = 0;
        int8_t secondary_sign_from_primary = 1;
        int64_t secondary_shift_from_primary = 0;
    };

    std::unordered_map<
        std::string,
        std::vector<PrimaryWindow>>
        primary_windows_by_sequence;
    std::vector<uint32_t> secondary_runs;
    for (uint32_t run_index = 0;
         run_index < runs.size();
         ++run_index) {
        const auto& run = runs[run_index];
        const int64_t length = runColumnLength(run);
        if (run.secondary_homology) {
            secondary_runs.push_back(run_index);
            continue;
        }
        if (run.leaf_spans.size() >
            static_cast<size_t>(
                std::numeric_limits<uint32_t>::max())) {
            throw std::overflow_error(
                "Too many leaf spans in a primary HAL run");
        }
        for (uint32_t span_index = 0;
             span_index < run.leaf_spans.size();
             ++span_index) {
            const auto& span =
                run.leaf_spans[span_index];
            if (span.length != length) {
                throw std::runtime_error(
                    "Primary HAL run span length is inconsistent");
            }
            const uint64_t end =
                span.start + span.length;
            if (end < span.start) {
                throw std::overflow_error(
                    "Primary HAL leaf span coordinate overflow");
            }
            primary_windows_by_sequence[
                spanIdentity(
                    span,
                    span.hal_sequence_name)]
                .push_back(
                    PrimaryWindow{
                        span.start,
                        end,
                        run_index,
                        span_index});
        }
    }
    stats.candidate_runs = secondary_runs.size();
    if (secondary_runs.empty()) {
        return stats;
    }

    for (auto& [sequence_name, windows] :
         primary_windows_by_sequence) {
        std::sort(
            windows.begin(),
            windows.end(),
            [](const PrimaryWindow& lhs,
               const PrimaryWindow& rhs) {
                return std::tie(
                           lhs.start,
                           lhs.end,
                           lhs.run_index,
                           lhs.span_index) <
                       std::tie(
                           rhs.start,
                           rhs.end,
                           rhs.run_index,
                           rhs.span_index);
            });
        uint64_t covered_until = 0;
        bool have_window = false;
        for (const auto& window : windows) {
            if (have_window &&
                window.start < covered_until) {
                throw std::runtime_error(
                    "HAL primary runs overlap on leaf sequence " +
                    sequence_name);
            }
            covered_until = window.end;
            have_window = true;
        }
    }

    std::unordered_map<
        uint32_t,
        std::vector<PrimaryConstraint>>
        constraints_by_secondary;
    constraints_by_secondary.reserve(
        secondary_runs.size());
    std::vector<uint8_t> secondary_has_novel_span(
        runs.size(),
        0);
    for (uint32_t secondary_run :
         secondary_runs) {
        const auto& run = runs[secondary_run];
        const int64_t length = runColumnLength(run);
        for (const auto& secondary_span :
             run.leaf_spans) {
            bool overlaps_primary = false;
            if (secondary_span.length != length) {
                throw std::runtime_error(
                    "Secondary HAL run span length is inconsistent");
            }
            const auto windows_it =
                primary_windows_by_sequence.find(
                    spanIdentity(
                        secondary_span,
                        secondary_span
                            .hal_sequence_name));
            if (windows_it ==
                primary_windows_by_sequence.end()) {
                secondary_has_novel_span[
                    secondary_run] = 1;
                continue;
            }
            const uint64_t secondary_end =
                secondary_span.start +
                secondary_span.length;
            const auto& windows =
                windows_it->second;
            auto window_it = std::partition_point(
                windows.begin(),
                windows.end(),
                [&](const PrimaryWindow& window) {
                    return window.end <=
                           secondary_span.start;
                });
            while (window_it != windows.end() &&
                   window_it->start <
                       secondary_end) {
                overlaps_primary = true;
                const auto& primary_span =
                    runs[window_it->run_index]
                        .leaf_spans[
                            window_it->span_index];
                const uint64_t shared_coordinate =
                    std::max(
                        window_it->start,
                        secondary_span.start);
                const int64_t primary_offset =
                    leafBoundaryOffset(
                        primary_span,
                        shared_coordinate);
                const int64_t secondary_offset =
                    leafBoundaryOffset(
                        secondary_span,
                        shared_coordinate);
                const int8_t sign =
                    primary_span.reversed ==
                            secondary_span.reversed
                        ? 1
                        : -1;
                constraints_by_secondary[
                    secondary_run]
                    .push_back(
                        PrimaryConstraint{
                            window_it->run_index,
                            secondary_run,
                            sign,
                            secondary_offset -
                                static_cast<int64_t>(
                                    sign) *
                                    primary_offset});
                ++stats.primary_overlap_constraints;
                ++window_it;
            }
            if (!overlaps_primary) {
                secondary_has_novel_span[
                    secondary_run] = 1;
            }
        }
    }

    for (auto& [secondary_run, constraints] :
         constraints_by_secondary) {
        (void)secondary_run;
        std::sort(
            constraints.begin(),
            constraints.end(),
            [](const PrimaryConstraint& lhs,
               const PrimaryConstraint& rhs) {
                return std::tie(
                           lhs.primary_run,
                           lhs.secondary_sign_from_primary,
                           lhs.secondary_shift_from_primary) <
                       std::tie(
                           rhs.primary_run,
                           rhs.secondary_sign_from_primary,
                           rhs.secondary_shift_from_primary);
            });
        constraints.erase(
            std::unique(
                constraints.begin(),
                constraints.end(),
                [](const PrimaryConstraint& lhs,
                   const PrimaryConstraint& rhs) {
                    return lhs.primary_run ==
                               rhs.primary_run &&
                           lhs.secondary_sign_from_primary ==
                               rhs.secondary_sign_from_primary &&
                           lhs.secondary_shift_from_primary ==
                               rhs.secondary_shift_from_primary;
                }),
            constraints.end());
    }

    const auto support_weight =
        [&](uint32_t run_index) {
            const auto& run = runs[run_index];
            const unsigned __int128 occurrence_count =
                run.leaf_spans.size();
            const unsigned __int128 pair_count =
                occurrence_count > 1
                ? occurrence_count *
                      (occurrence_count - 1) /
                      2
                : 1;
            return pair_count *
                   static_cast<unsigned __int128>(
                       run.col_end - run.col_beg);
        };
    const auto run_content_less =
        [&](uint32_t lhs_index,
            uint32_t rhs_index) {
            const auto& lhs = runs[lhs_index];
            const auto& rhs = runs[rhs_index];
            const auto span_less =
                [](const LeafRunSpan& left,
                   const LeafRunSpan& right) {
                    const auto left_key =
                        std::tie(
                            spanIdentity(
                                left,
                                left.leaf_name),
                            spanIdentity(
                                left,
                                left.chr_name),
                            left.start,
                            left.length,
                            left.reversed);
                    const auto right_key =
                        std::tie(
                            spanIdentity(
                                right,
                                right.leaf_name),
                            spanIdentity(
                                right,
                                right.chr_name),
                            right.start,
                            right.length,
                            right.reversed);
                    if (left_key != right_key) {
                        return left_key < right_key;
                    }
                    return rowOrdinalLexLess(
                        left.row_ordinal,
                        right.row_ordinal);
                };
            if (std::lexicographical_compare(
                    lhs.leaf_spans.begin(),
                    lhs.leaf_spans.end(),
                    rhs.leaf_spans.begin(),
                    rhs.leaf_spans.end(),
                    span_less)) {
                return true;
            }
            if (std::lexicographical_compare(
                    rhs.leaf_spans.begin(),
                    rhs.leaf_spans.end(),
                    lhs.leaf_spans.begin(),
                    lhs.leaf_spans.end(),
                    span_less)) {
                return false;
            }
            return std::tie(
                       lhs.col_beg,
                       lhs.col_end) <
                   std::tie(
                       rhs.col_beg,
                       rhs.col_end);
        };
    struct SecondaryRunGroup {
        uint64_t block_id = 0;
        unsigned __int128 support = 0;
        std::vector<uint32_t> runs;
    };
    std::map<uint64_t, SecondaryRunGroup>
        group_by_block;
    for (uint32_t secondary_run :
         secondary_runs) {
        const uint64_t block_id =
            runs[secondary_run].block_id;
        auto& group =
            group_by_block[block_id];
        group.block_id = block_id;
        const auto weight =
            support_weight(secondary_run);
        if (std::numeric_limits<
                unsigned __int128>::max() -
                group.support <
            weight) {
            throw std::overflow_error(
                "HAL secondary block support weight overflow");
        }
        group.support += weight;
        group.runs.push_back(secondary_run);
    }
    std::vector<SecondaryRunGroup> groups;
    groups.reserve(group_by_block.size());
    for (auto& [block_id, group] :
         group_by_block) {
        (void)block_id;
        std::sort(
            group.runs.begin(),
            group.runs.end(),
            run_content_less);
        groups.push_back(std::move(group));
    }
    std::sort(
        groups.begin(),
        groups.end(),
        [&](const SecondaryRunGroup& lhs,
            const SecondaryRunGroup& rhs) {
            if (lhs.support != rhs.support) {
                return lhs.support > rhs.support;
            }
            if (std::lexicographical_compare(
                    lhs.runs.begin(),
                    lhs.runs.end(),
                    rhs.runs.begin(),
                    rhs.runs.end(),
                    run_content_less)) {
                return true;
            }
            if (std::lexicographical_compare(
                    rhs.runs.begin(),
                    rhs.runs.end(),
                    lhs.runs.begin(),
                    lhs.runs.end(),
                    run_content_less)) {
                return false;
            }
            return lhs.block_id <
                   rhs.block_id;
        });

    RollbackRunCoordinateUnion coordinates(
        runs.size());
    std::vector<uint8_t> rejected(
        runs.size(),
        0);
    for (const auto& group : groups) {
        const size_t snapshot =
            coordinates.snapshot();
        bool consistent = true;
        bool contributes_homology = false;
        for (uint32_t secondary_run :
             group.runs) {
            contributes_homology =
                contributes_homology ||
                secondary_has_novel_span[
                    secondary_run] != 0;
            const auto constraints_it =
                constraints_by_secondary.find(
                    secondary_run);
            if (constraints_it ==
                constraints_by_secondary.end()) {
                continue;
            }
            const auto& constraints =
                constraints_it->second;
            const auto& anchor =
                constraints.front();
            for (size_t constraint_index = 1;
                 constraint_index <
                     constraints.size();
                 ++constraint_index) {
                const auto& constraint =
                    constraints[constraint_index];
                const int8_t sign =
                    static_cast<int8_t>(
                        constraint
                            .secondary_sign_from_primary *
                        anchor
                            .secondary_sign_from_primary);
                const __int128 shift_wide =
                    static_cast<__int128>(
                        constraint
                            .secondary_sign_from_primary) *
                    (static_cast<__int128>(
                         anchor
                             .secondary_shift_from_primary) -
                     static_cast<__int128>(
                         constraint
                             .secondary_shift_from_primary));
                if (shift_wide <
                        std::numeric_limits<int64_t>::min() ||
                    shift_wide >
                        std::numeric_limits<int64_t>::max()) {
                    throw std::overflow_error(
                        "HAL secondary homology relation "
                        "exceeds signed coordinate range");
                }
                const bool separate_components =
                    coordinates.find(
                        anchor.primary_run).root !=
                    coordinates.find(
                        constraint.primary_run).root;
                if (!coordinates.unite(
                        anchor.primary_run,
                        constraint.primary_run,
                        sign,
                        static_cast<int64_t>(
                            shift_wide))) {
                    consistent = false;
                    break;
                }
                contributes_homology =
                    contributes_homology ||
                    separate_components;
            }
            if (!consistent) {
                break;
            }
        }
        if (consistent &&
            contributes_homology) {
            stats.accepted_runs +=
                group.runs.size();
            continue;
        }

        coordinates.rollback(snapshot);
        stats.rejected_block_ids.insert(
            group.block_id);
        stats.rejected_runs +=
            group.runs.size();
        if (consistent) {
            stats.redundant_runs +=
                group.runs.size();
        } else {
            stats.conflict_rejected_runs +=
                group.runs.size();
        }
        for (uint32_t secondary_run :
             group.runs) {
            rejected[secondary_run] = 1;
            const uint64_t run_length =
                runs[secondary_run].col_end -
                runs[secondary_run].col_beg;
            if (std::numeric_limits<uint64_t>::max() -
                    stats.rejected_bases <
                run_length) {
                throw std::overflow_error(
                    "HAL rejected secondary base count overflow");
            }
            stats.rejected_bases +=
                run_length;
        }
    }

    size_t output_index = 0;
    for (size_t input_index = 0;
         input_index < runs.size();
         ++input_index) {
        if (rejected[input_index] != 0) {
            continue;
        }
        if (output_index != input_index) {
            runs[output_index] =
                std::move(runs[input_index]);
        }
        ++output_index;
    }
    runs.resize(output_index);
    return stats;
}

TreeMeta buildLeafOnlyTree(
    const std::map<
        SpeciesName,
        SeqPro::SharedManagerVariant>&
        seqpro_managers) {
    TreeMeta leaf_tree;
    leaf_tree.nodes.reserve(
        seqpro_managers.size());
    leaf_tree.leaf_ids.reserve(
        seqpro_managers.size());
    int leaf_index = 0;
    for (const auto& [species, unused_manager] :
         seqpro_managers) {
        (void)unused_manager;
        const int node_id =
            static_cast<int>(
                leaf_tree.nodes.size());
        leaf_tree.nodes.push_back(
            TreeNodeMeta{
                .id = node_id,
                .name = species,
                .parent = -1,
                .children = {},
                .branch_length_to_parent = 0.0,
                .is_leaf = true,
                .leaf_index = leaf_index++});
        leaf_tree.name_to_id.emplace(
            species,
            node_id);
        leaf_tree.leaf_ids.push_back(
            node_id);
    }
    return leaf_tree;
}

std::unordered_set<uint64_t>
findRejectedSecondaryHomologyBlocksImpl(
    const std::vector<std::weak_ptr<Block>>& blocks,
    const std::map<
        SpeciesName,
        SeqPro::SharedManagerVariant>&
        seqpro_managers) {
    const auto prepared =
        prepareExportInput(
            blocks,
            seqpro_managers,
            std::filesystem::temp_directory_path(),
            1);
    const TreeMeta leaf_tree =
        buildLeafOnlyTree(seqpro_managers);
    RunStorage run_storage;
    auto runs =
        buildColumnRuns(
            *prepared,
            leaf_tree,
            run_storage);
    auto selection =
        selectCoordinateConsistentSecondaryRuns(runs);
    return std::move(
        selection.rejected_block_ids);
}

ColumnRun sliceColumnRun(
    const ColumnRun& run,
    uint32_t local_begin,
    uint32_t local_end) {
    const uint32_t run_length =
        run.col_end - run.col_beg;
    if (local_begin >= local_end ||
        local_end > run_length) {
        throw std::runtime_error(
            "HAL column run slice lies outside its source run");
    }
    ColumnRun result;
    result.run_id = run.run_id;
    result.block_id = run.block_id;
    result.source_block_ids =
        run.source_block_ids;
    result.col_beg = run.col_beg + local_begin;
    result.col_end = run.col_beg + local_end;
    result.secondary_homology =
        run.secondary_homology;
    result.leaf_spans.reserve(
        run.leaf_spans.size());
    const uint32_t slice_length =
        local_end - local_begin;
    for (const auto& span : run.leaf_spans) {
        if (span.length != run_length ||
            spanDNA(span).size() != run_length) {
            throw std::runtime_error(
                "HAL elementary run span length is inconsistent");
        }
        LeafRunSpan sliced = span;
        sliced.start += span.reversed
            ? span.length - local_end
            : local_begin;
        sliced.length = slice_length;
        sliced.dna_offset += local_begin;
        result.leaf_spans.push_back(
            std::move(sliced));
    }
    return result;
}

void reverseColumnRun(ColumnRun& run) {
    for (auto& span : run.leaf_spans) {
        std::string reversed_dna(spanDNA(span));
        reverseComplement(reversed_dna);
        span.dna_offset =
            span.storage->appendDNA(reversed_dna);
        span.reversed = !span.reversed;
    }
}

void finalizeNormalizedRun(
    ColumnRun& run,
    const TreeMeta& tree,
    RunNormalizationStats& stats) {
    std::sort(
        run.source_block_ids.begin(),
        run.source_block_ids.end());
    run.source_block_ids.erase(
        std::unique(
            run.source_block_ids.begin(),
            run.source_block_ids.end()),
        run.source_block_ids.end());
    if (run.source_block_ids.empty()) {
        throw std::runtime_error(
            "HAL normalized run has no source Block provenance");
    }
    std::sort(
        run.leaf_spans.begin(),
        run.leaf_spans.end(),
        [](const LeafRunSpan& lhs,
           const LeafRunSpan& rhs) {
            const auto lhs_key =
                std::tie(
                    spanIdentity(
                        lhs,
                        lhs.hal_sequence_name),
                    lhs.start,
                    lhs.length);
            const auto rhs_key =
                std::tie(
                    spanIdentity(
                        rhs,
                        rhs.hal_sequence_name),
                    rhs.start,
                    rhs.length);
            if (lhs_key != rhs_key) {
                return lhs_key < rhs_key;
            }
            return rowOrdinalLexLess(
                lhs.row_ordinal,
                rhs.row_ordinal);
        });
    std::vector<LeafRunSpan> unique_spans;
    unique_spans.reserve(run.leaf_spans.size());
    for (auto& span : run.leaf_spans) {
        if (span.length !=
                run.col_end - run.col_beg ||
            spanDNA(span).size() != span.length) {
            throw std::runtime_error(
                "HAL normalized leaf span length is inconsistent");
        }
        if (!unique_spans.empty()) {
            const auto& previous =
                unique_spans.back();
            const bool same_occurrence =
                previous.hal_sequence_name ==
                    span.hal_sequence_name &&
                previous.start == span.start &&
                previous.length == span.length;
            if (same_occurrence) {
                if (previous.reversed !=
                        span.reversed ||
                    spanDNA(previous) !=
                        spanDNA(span)) {
                    throw std::runtime_error(
                        "HAL homology links assign conflicting "
                        "orientations or DNA to one leaf occurrence");
                }
                ++stats.duplicate_leaf_occurrences;
                continue;
            }
        }
        unique_spans.push_back(std::move(span));
    }
    run.leaf_spans = std::move(unique_spans);
    for (const auto& span : run.leaf_spans) {
        const auto node_it =
            tree.name_to_id.find(
                spanIdentity(
                    span,
                    span.leaf_name));
        if (node_it == tree.name_to_id.end()) {
            throw std::runtime_error(
                "HAL normalized leaf is absent from the phylogeny");
        }
        const auto& node =
            tree.nodes[node_it->second];
        if (!node.is_leaf ||
            node.leaf_index < 0) {
            throw std::runtime_error(
                "HAL normalized occurrence belongs to a non-leaf node");
        }
    }
}

void orderNormalizedRuns(std::vector<ColumnRun>& runs) {
    std::sort(
        runs.begin(),
        runs.end(),
        [](const ColumnRun& lhs,
           const ColumnRun& rhs) {
            return std::tie(
                       lhs.block_id,
                       lhs.col_beg,
                       lhs.col_end,
                       lhs.run_id) <
                   std::tie(
                       rhs.block_id,
                       rhs.col_beg,
                       rhs.col_end,
                       rhs.run_id);
        });
    for (size_t run_index = 0;
         run_index < runs.size();
         ++run_index) {
        runs[run_index].run_id =
            run_index + 1;
    }
}

RunNormalizationStats normalizeOverlappingColumnRuns(
    std::vector<ColumnRun>& runs,
    const TreeMeta& tree) {
    RunNormalizationStats stats;
    stats.input_runs = runs.size();
    if (runs.empty()) {
        return stats;
    }

    struct LeafWindow {
        uint64_t start = 0;
        uint64_t end = 0;
        uint32_t run_index = 0;
        uint32_t span_index = 0;
    };
    struct OverlapConstraint {
        uint32_t first_run = 0;
        uint32_t second_run = 0;
        int64_t first_local_begin = 0;
        int64_t first_local_end = 0;
    };

    std::vector<OverlapConstraint> overlap_constraints;

    if (runs.size() > std::numeric_limits<uint32_t>::max()) {
        throw std::overflow_error("Too many HAL column runs for coordinate unification");
    }
    std::optional<RunCoordinateUnion> coordinates;
    std::unordered_map<
        std::string,
        std::vector<LeafWindow>>
        windows_by_sequence;
    for (uint32_t run_index = 0;
         run_index < runs.size();
         ++run_index) {
        const auto& run = runs[run_index];
        const int64_t run_length = runColumnLength(run);
        if (run.leaf_spans.size() >
            static_cast<size_t>(
                std::numeric_limits<uint32_t>::max())) {
            throw std::overflow_error(
                "Too many leaf spans in one HAL column run");
        }
        for (uint32_t span_index = 0;
             span_index < run.leaf_spans.size();
             ++span_index) {
            const auto& span = run.leaf_spans[span_index];
            if (span.length != run_length ||
                span.length == 0) {
                throw std::runtime_error(
                    "HAL elementary run span length is inconsistent");
            }
            const uint64_t end = span.start + span.length;
            if (end < span.start) {
                throw std::overflow_error(
                    "HAL leaf span coordinate overflow");
            }
            windows_by_sequence[
                spanIdentity(
                    span,
                    span.hal_sequence_name)]
                .push_back(
                    LeafWindow{
                        span.start,
                        end,
                        run_index,
                        span_index});
        }
    }

    for (auto& [sequence_name, windows] :
         windows_by_sequence) {
        std::sort(
            windows.begin(),
            windows.end(),
            [](const LeafWindow& lhs,
               const LeafWindow& rhs) {
                return std::tie(
                           lhs.start,
                           lhs.end,
                           lhs.run_index,
                           lhs.span_index) <
                       std::tie(
                           rhs.start,
                           rhs.end,
                           rhs.run_index,
                           rhs.span_index);
            });
        std::vector<size_t> active;
        for (size_t window_index = 0;
             window_index < windows.size();
             ++window_index) {
            const auto& current = windows[window_index];
            std::erase_if(
                active,
                [&](size_t active_index) {
                    return windows[active_index].end <=
                           current.start;
                });
            for (size_t active_index : active) {
                const auto& previous =
                    windows[active_index];
                if (previous.end <= current.start) {
                    continue;
                }
                if (previous.run_index ==
                    current.run_index) {
                    throw std::runtime_error(
                        "HAL column run contains overlapping "
                        "copies of leaf sequence " +
                        sequence_name);
                }

                const uint64_t shared_coordinate =
                    std::max(
                        previous.start,
                        current.start);
                const uint64_t shared_end =
                    std::min(
                        previous.end,
                        current.end);
                const auto& previous_span =
                    runs[previous.run_index]
                        .leaf_spans[
                            previous.span_index];
                const auto& current_span =
                    runs[current.run_index]
                        .leaf_spans[
                            current.span_index];
                const int64_t previous_offset =
                    leafBoundaryOffset(
                        previous_span,
                        shared_coordinate);
                const int64_t current_offset =
                    leafBoundaryOffset(
                        current_span,
                        shared_coordinate);
                const int8_t sign =
                    previous_span.reversed ==
                            current_span.reversed
                        ? 1
                        : -1;
                const int64_t shift =
                    current_offset -
                    static_cast<int64_t>(sign) *
                        previous_offset;
                if (!coordinates) {
                    coordinates.emplace(runs.size());
                }
                coordinates->unite(
                    previous.run_index,
                    current.run_index,
                    sign,
                    shift);
                const int64_t previous_end_offset =
                    leafBoundaryOffset(
                        previous_span,
                        shared_end);
                overlap_constraints.push_back(
                    OverlapConstraint{
                        previous.run_index,
                        current.run_index,
                        std::min(
                            previous_offset,
                            previous_end_offset),
                        std::max(
                            previous_offset,
                            previous_end_offset)});
                ++stats.overlap_constraints;
            }
            active.push_back(window_index);
        }
    }
    windows_by_sequence.clear();
    if (overlap_constraints.empty()) {
        orderNormalizedRuns(runs);
        stats.output_runs = runs.size();
        return stats;
    }

    std::map<uint32_t, std::vector<uint32_t>>
        members_by_root;
    std::vector<RunCoordinateTransform> transforms(
        runs.size());
    for (uint32_t run_index = 0;
         run_index < runs.size();
         ++run_index) {
        transforms[run_index] =
            coordinates->find(run_index);
        if (coordinates->componentSize(
                transforms[run_index].root) > 1) {
            members_by_root[
                transforms[run_index].root]
                .push_back(run_index);
        }
    }
    stats.connected_components =
        members_by_root.size();

    std::map<
        uint32_t,
        std::vector<const OverlapConstraint*>>
        constraints_by_root;
    for (const auto& constraint :
         overlap_constraints) {
        const uint32_t first_root =
            transforms[constraint.first_run].root;
        const uint32_t second_root =
            transforms[constraint.second_run].root;
        if (first_root != second_root) {
            throw std::runtime_error(
                "HAL overlap constraint endpoints were not unified");
        }
        constraints_by_root[first_root].push_back(
            &constraint);
    }

    std::vector<ColumnRun> normalized;
    normalized.reserve(runs.size());
    for (uint32_t run_index = 0;
         run_index < runs.size();
         ++run_index) {
        if (coordinates->componentSize(
                transforms[run_index].root) == 1) {
            normalized.push_back(
                std::move(runs[run_index]));
        }
    }

    for (auto& [root, members] : members_by_root) {
        std::sort(members.begin(), members.end());
        std::unordered_map<uint32_t, uint32_t>
            local_index_by_run;
        local_index_by_run.reserve(members.size());
        for (uint32_t local_index = 0;
             local_index < members.size();
             ++local_index) {
            local_index_by_run.emplace(
                members[local_index],
                local_index);
        }

        const auto constraint_it =
            constraints_by_root.find(root);
        if (constraint_it ==
            constraints_by_root.end()) {
            throw std::runtime_error(
                "HAL connected run component has no overlap constraints");
        }
        const auto& component_constraints =
            constraint_it->second;
        std::vector<int64_t> boundaries;
        boundaries.reserve(
            2 * (members.size() +
                 component_constraints.size()));
        for (uint32_t run_index : members) {
            const auto& transform =
                transforms[run_index];
            const int64_t length =
                runColumnLength(runs[run_index]);
            const int64_t first =
                transform.shift;
            const int64_t second =
                static_cast<int64_t>(
                    transform.sign) *
                    length +
                transform.shift;
            boundaries.push_back(
                std::min(first, second));
            boundaries.push_back(
                std::max(first, second));
        }
        for (const auto* constraint :
             component_constraints) {
            const auto& transform =
                transforms[
                    constraint->first_run];
            const int64_t first =
                static_cast<int64_t>(
                    transform.sign) *
                    constraint->first_local_begin +
                transform.shift;
            const int64_t second =
                static_cast<int64_t>(
                    transform.sign) *
                    constraint->first_local_end +
                transform.shift;
            boundaries.push_back(
                std::min(first, second));
            boundaries.push_back(
                std::max(first, second));
        }
        std::sort(boundaries.begin(), boundaries.end());
        boundaries.erase(
            std::unique(
                boundaries.begin(),
                boundaries.end()),
            boundaries.end());
        if (boundaries.size() < 2) {
            throw std::runtime_error(
                "HAL connected run component has no positive span");
        }

        const size_t cell_count =
            boundaries.size() - 1;
        size_t tree_size = 1;
        while (tree_size < cell_count) {
            if (tree_size >
                std::numeric_limits<size_t>::max() /
                    2) {
                throw std::overflow_error(
                    "HAL overlap event tree size overflow");
            }
            tree_size *= 2;
        }
        struct LocalEdge {
            uint32_t first = 0;
            uint32_t second = 0;
        };
        struct IntervalEvents {
            std::vector<uint32_t> active_runs;
            std::vector<LocalEdge> edges;
        };
        std::vector<IntervalEvents> events(
            tree_size * 2);

        auto boundaryRange = [&](
            int64_t low,
            int64_t high) {
            const size_t begin =
                static_cast<size_t>(
                    std::lower_bound(
                        boundaries.begin(),
                        boundaries.end(),
                        low) -
                    boundaries.begin());
            const size_t end =
                static_cast<size_t>(
                    std::lower_bound(
                        boundaries.begin(),
                        boundaries.end(),
                        high) -
                    boundaries.begin());
            if (begin >= end ||
                begin >= cell_count ||
                end > cell_count ||
                boundaries[begin] != low ||
                boundaries[end] != high) {
                throw std::runtime_error(
                    "HAL overlap event boundary is absent "
                    "from its coordinate component");
            }
            return std::pair{begin, end};
        };
        auto addRunInterval = [&](
            size_t begin,
            size_t end,
            uint32_t local_run) {
            begin += tree_size;
            end += tree_size;
            while (begin < end) {
                if ((begin & 1U) != 0) {
                    events[begin++].active_runs
                        .push_back(local_run);
                }
                if ((end & 1U) != 0) {
                    events[--end].active_runs
                        .push_back(local_run);
                }
                begin /= 2;
                end /= 2;
            }
        };
        auto addEdgeInterval = [&](
            size_t begin,
            size_t end,
            LocalEdge edge) {
            begin += tree_size;
            end += tree_size;
            while (begin < end) {
                if ((begin & 1U) != 0) {
                    events[begin++].edges
                        .push_back(edge);
                }
                if ((end & 1U) != 0) {
                    events[--end].edges
                        .push_back(edge);
                }
                begin /= 2;
                end /= 2;
            }
        };

        for (uint32_t local_index = 0;
             local_index < members.size();
             ++local_index) {
            const uint32_t run_index =
                members[local_index];
            const auto& transform =
                transforms[run_index];
            const int64_t length =
                runColumnLength(runs[run_index]);
            const int64_t first =
                transform.shift;
            const int64_t second =
                static_cast<int64_t>(
                    transform.sign) *
                    length +
                transform.shift;
            const auto [begin, end] =
                boundaryRange(
                    std::min(first, second),
                    std::max(first, second));
            addRunInterval(
                begin,
                end,
                local_index);
        }
        for (const auto* constraint :
             component_constraints) {
            const auto& transform =
                transforms[
                    constraint->first_run];
            const int64_t first =
                static_cast<int64_t>(
                    transform.sign) *
                    constraint->first_local_begin +
                transform.shift;
            const int64_t second =
                static_cast<int64_t>(
                    transform.sign) *
                    constraint->first_local_end +
                transform.shift;
            const auto [begin, end] =
                boundaryRange(
                    std::min(first, second),
                    std::max(first, second));
            addEdgeInterval(
                begin,
                end,
                LocalEdge{
                    local_index_by_run.at(
                        constraint->first_run),
                    local_index_by_run.at(
                        constraint->second_run)});
        }

        auto emitGroup = [&](
            const std::vector<uint32_t>&
                local_members,
            int64_t global_begin,
            int64_t global_end) {
            if (local_members.empty() ||
                global_begin >= global_end) {
                throw std::runtime_error(
                    "HAL normalized homology group is empty");
            }
            ColumnRun combined;
            bool initialized = false;
            for (uint32_t local_index :
                 local_members) {
                const uint32_t run_index =
                    members.at(local_index);
                const auto& source =
                    runs[run_index];
                const auto& transform =
                    transforms[run_index];
                const int64_t length =
                    runColumnLength(source);
                const int64_t local_begin =
                    transform.sign > 0
                    ? global_begin -
                          transform.shift
                    : transform.shift -
                          global_end;
                const int64_t local_end =
                    transform.sign > 0
                    ? global_end -
                          transform.shift
                    : transform.shift -
                          global_begin;
                if (local_begin < 0 ||
                    local_end > length ||
                    local_begin >= local_end ||
                    local_end >
                        std::numeric_limits<
                            uint32_t>::max()) {
                    throw std::runtime_error(
                        "HAL normalized run boundary is invalid");
                }
                ColumnRun fragment =
                    sliceColumnRun(
                        source,
                        static_cast<uint32_t>(
                            local_begin),
                        static_cast<uint32_t>(
                            local_end));
                if (transform.sign < 0) {
                    reverseColumnRun(fragment);
                }
                combined.secondary_homology =
                    combined.secondary_homology ||
                    fragment.secondary_homology;
                combined.source_block_ids.insert(
                    combined.source_block_ids.end(),
                    fragment.source_block_ids.begin(),
                    fragment.source_block_ids.end());
                if (!initialized ||
                    std::tie(
                        fragment.block_id,
                        fragment.col_beg,
                        fragment.run_id) <
                    std::tie(
                        combined.block_id,
                        combined.col_beg,
                        combined.run_id)) {
                    combined.run_id =
                        fragment.run_id;
                    combined.block_id =
                        fragment.block_id;
                    combined.col_beg =
                        fragment.col_beg;
                    combined.col_end =
                        fragment.col_end;
                    initialized = true;
                }
                combined.leaf_spans.insert(
                    combined.leaf_spans.end(),
                    std::make_move_iterator(
                        fragment.leaf_spans.begin()),
                    std::make_move_iterator(
                        fragment.leaf_spans.end()));
            }
            finalizeNormalizedRun(
                combined,
                tree,
                stats);
            normalized.push_back(
                std::move(combined));
        };

        RollbackRunConnectivity connectivity(
            members.size());
        std::vector<uint32_t> active_runs;
        std::map<std::vector<uint32_t>, int64_t>
            open_groups;
        auto consumeCell = [&](size_t cell_index) {
            std::map<
                uint32_t,
                std::vector<uint32_t>>
                members_by_local_root;
            for (uint32_t local_run : active_runs) {
                members_by_local_root[
                    connectivity.find(local_run)]
                    .push_back(local_run);
            }
            std::vector<std::vector<uint32_t>>
                current_groups;
            current_groups.reserve(
                members_by_local_root.size());
            for (auto& [local_root, group] :
                 members_by_local_root) {
                (void)local_root;
                std::sort(group.begin(), group.end());
                current_groups.push_back(
                    std::move(group));
            }
            std::sort(
                current_groups.begin(),
                current_groups.end());

            const int64_t global_begin =
                boundaries[cell_index];
            for (auto open_it = open_groups.begin();
                 open_it != open_groups.end();) {
                if (!std::binary_search(
                        current_groups.begin(),
                        current_groups.end(),
                        open_it->first)) {
                    emitGroup(
                        open_it->first,
                        open_it->second,
                        global_begin);
                    open_it =
                        open_groups.erase(open_it);
                } else {
                    ++open_it;
                }
            }
            for (const auto& group :
                 current_groups) {
                open_groups.try_emplace(
                    group,
                    global_begin);
            }
        };

        std::function<void(size_t, size_t, size_t)>
            visitEventTree;
        visitEventTree = [&](
            size_t node,
            size_t cell_begin,
            size_t cell_end) {
            if (cell_begin >= cell_count) {
                return;
            }
            const size_t connectivity_snapshot =
                connectivity.snapshot();
            const size_t active_snapshot =
                active_runs.size();
            active_runs.insert(
                active_runs.end(),
                events[node].active_runs.begin(),
                events[node].active_runs.end());
            for (const auto& edge :
                 events[node].edges) {
                connectivity.unite(
                    edge.first,
                    edge.second);
            }
            if (cell_end - cell_begin == 1) {
                consumeCell(cell_begin);
            } else {
                const size_t middle =
                    cell_begin +
                    (cell_end - cell_begin) / 2;
                visitEventTree(
                    node * 2,
                    cell_begin,
                    middle);
                visitEventTree(
                    node * 2 + 1,
                    middle,
                    cell_end);
            }
            active_runs.resize(active_snapshot);
            connectivity.rollback(
                connectivity_snapshot);
        };
        visitEventTree(1, 0, tree_size);
        for (const auto& [group, global_begin] :
             open_groups) {
            emitGroup(
                group,
                global_begin,
                boundaries.back());
        }
    }

    orderNormalizedRuns(normalized);
    runs = std::move(normalized);
    stats.output_runs = runs.size();
    return stats;
}

struct PreparedColumnRuns {
    std::vector<ColumnRun> runs;
    CommonRunPreparationStats stats;
    bool reused_cache = false;
};

void validatePreparedSoftmaskCoverage(
    const PreparedExportInput& prepared,
    const SoftMask::IndexMap& softmask_indexes) {
    std::string probe(1, 'N');
    for (const auto& sequence :
         prepared.managerSequences()) {
        // Baseline never asks the index about an unused empty contig, and the
        // native leaf writer also skips zero-length emissions.
        if (sequence.length == 0) {
            continue;
        }
        const auto softmask_it =
            softmask_indexes.find(
                sequence.species);
        if (softmask_it ==
                softmask_indexes.end() ||
            !softmask_it->second) {
            throw std::runtime_error(
                "Missing soft-mask index for leaf genome: " +
                sequence.species);
        }
        // Every prepared occurrence is manager-bounded. Probing the final
        // manager base preserves missing/short-index failures even when a
        // coordinate-only secondary run is removed before HAL masking.
        softmask_it->second->restore(
            sequence.sequence,
            sequence.length - 1,
            probe);
    }
}

void restoreSelectedRunSoftmask(
    std::vector<ColumnRun>& runs,
    RunStorage& storage,
    const SoftMask::IndexMap& softmask_indexes,
    bool source_lengths_valid,
    int parallel_threads) {
    if (!source_lengths_valid) {
        throw std::runtime_error(
            "Prepared occurrence length differs from its source segment");
    }
    // Before overlap normalization, each selected span owns a distinct pooled
    // DNA slice. Both fresh projection and cache replay allocate one per span.
    std::exception_ptr failure;
    std::mutex failure_mutex;
#pragma omp parallel num_threads(std::max(1, parallel_threads)) if(runs.size() >= 4096)
    {
        std::string dna;
#pragma omp for schedule(static)
        for (size_t i = 0; i < runs.size(); ++i) {
            try {
                for (const auto& span : runs[i].leaf_spans) {
                    const auto original = spanDNA(span);
                    dna.assign(original.begin(), original.end());
                    restoreHalSoftmask(span, dna, softmask_indexes);
                    storage.replaceDNA(span.dna_offset, dna);
                }
            } catch (...) {
                std::lock_guard<std::mutex> lock(failure_mutex);
                if (!failure) {
                    failure = std::current_exception();
                }
            }
        }
    }
    if (failure) {
        std::rethrow_exception(failure);
    }
}

PreparedColumnRuns prepareCommonColumnRuns(
    const PreparedExportInput& prepared,
    const TreeMeta& tree,
    RunStorage& storage) {
    std::unique_lock<std::mutex> cache_lock(
        prepared.commonRunCacheMutex());
    if (prepared.commonRunCacheLocked()) {
        PreparedCommonRunCache cache =
            *prepared.commonRunCacheLocked();
        cache_lock.unlock();
        return {
            readCommonColumnRuns(
                cache,
                storage),
            cache.stats,
            true};
    }

    PreparedColumnRuns result;
    result.runs = buildColumnRuns(
        prepared,
        tree,
        storage,
        &result.stats.source_lengths_valid);
    result.stats.projected_run_count =
        result.runs.size();
    // Secondary selection examines only intervals, orientation, support and
    // deterministic IDs. Keeping it in the common stage avoids repeating the
    // coordinate forest while leaving all case-sensitive normalization after
    // consumer DNA preparation.
    const auto selection =
        selectCoordinateConsistentSecondaryRuns(
            result.runs);
    result.stats.secondary_candidate_runs =
        selection.candidate_runs;
    result.stats.secondary_accepted_runs =
        selection.accepted_runs;
    result.stats.secondary_conflict_rejected_runs =
        selection.conflict_rejected_runs;
    result.stats.secondary_redundant_runs =
        selection.redundant_runs;
    result.stats.secondary_rejected_bases =
        selection.rejected_bases;
    writeCommonRunCache(
        result.runs,
        storage,
        prepared.spoolPath().parent_path(),
        result.stats,
        prepared);
    return result;
}

void checkNormalizedIntervals(const std::vector<ColumnRun>& runs) {

    struct LeafWindow {
        uint64_t start = 0;
        uint64_t end = 0;
        uint64_t run_id = 0;
    };

    std::unordered_map<std::string, std::vector<LeafWindow>> by_sequence;
    for (const auto& run : runs) {
        for (const auto& span : run.leaf_spans) {
            by_sequence[
                spanIdentity(
                    span,
                    span.hal_sequence_name)]
                .push_back(
                    LeafWindow{
                        span.start,
                        span.start + span.length,
                        run.run_id});
        }
    }

    for (auto& [seq_name, windows] : by_sequence) {
        std::sort(windows.begin(), windows.end(), [](const LeafWindow& a, const LeafWindow& b) {
            if (a.start != b.start) {
                return a.start < b.start;
            }
            return a.end < b.end;
        });

        for (size_t i = 1; i < windows.size(); ++i) {
            if (windows[i].start < windows[i - 1].end) {
                std::ostringstream oss;
                oss << "HAL export sanitizer failed: overlapping leaf intervals on " << seq_name
                    << " between run " << windows[i - 1].run_id
                    << " and run " << windows[i].run_id;
                throw std::runtime_error(oss.str());
            }
        }
    }

}

// Soft-mask restoration changes bases, never geometry. A disjoint common
// input certified by the first consumer only needs its canonical run order.
// Replayed spans are still checked for overlap before publication.
RunNormalizationStats normalizeForConsumer(const PreparedExportInput& prepared,
                                           std::vector<ColumnRun>& runs,
                                           const TreeMeta& tree) {
    if (prepared.disjointCommonRuns()) {
        for (const auto& run : runs) {
            const auto length = runColumnLength(run);
            for (const auto& span : run.leaf_spans) {
                if (span.length != length || span.length == 0 ||
                    span.start > std::numeric_limits<uint64_t>::max() - span.length) {
                    throw std::runtime_error("Invalid replayed elementary run span");
                }
            }
        }
        checkNormalizedIntervals(runs);
        orderNormalizedRuns(runs);
        RunNormalizationStats stats;
        stats.input_runs = stats.output_runs = runs.size();
        return stats;
    }
    auto stats = normalizeOverlappingColumnRuns(runs, tree);
    if (stats.overlap_constraints == 0) {
        prepared.rememberDisjointCommonRuns();
    } else {
        checkNormalizedIntervals(runs);
    }
    return stats;
}

void checkManagerSequenceLengths(
    const std::map<SpeciesName, SeqPro::SharedManagerVariant>& seqpro_managers) {
    for (const auto& [species_name, shared_mgr] : seqpro_managers) {
        for (const auto& chr_name : fetchSequenceNames(shared_mgr)) {
            (void)fetchSequenceLength(shared_mgr, chr_name);
        }
    }
}

struct MafReblockedRow {
    size_t last_run_start = std::numeric_limits<size_t>::max();
    uint32_t row_ordinal = 0;
    std::string leaf_name;
    std::string chr_name;
    std::string hal_sequence_name;
    uint64_t interval_start = 0;
    uint64_t interval_end = 0;
    uint64_t ungapped_length = 0;
    bool reversed = false;
    std::string aligned_dna;
};

struct MafRowKey {
    uint32_t leaf_name = 0;
    uint32_t chr_name = 0;
    uint32_t row_ordinal = 0;

    friend bool operator==(
        const MafRowKey&,
        const MafRowKey&) = default;
};

struct MafRowKeyHash {
    size_t operator()(
        const MafRowKey& key) const noexcept {
        size_t hash = key.leaf_name;
        hash ^= static_cast<size_t>(key.chr_name) +
                0x9e3779b9U +
                (hash << 6) +
                (hash >> 2);
        hash ^= static_cast<size_t>(
                    key.row_ordinal) +
                0x9e3779b9U +
                (hash << 6) +
                (hash >> 2);
        return hash;
    }
};

struct MafReblockedBlock {
    bool initialized = false;
    bool has_multi_occurrence_column = false;
    uint32_t column_end = 0;
    size_t alignment_width = 0;
    std::vector<MafReblockedRow> rows;
    std::unordered_map<
        MafRowKey,
        std::vector<size_t>,
        MafRowKeyHash>
        row_indices;
};

bool canAppendMafRun(
    const MafReblockedBlock& block,
    const ColumnRun& run) {
    return !block.initialized ||
        run.col_beg ==
            block.column_end;
}

bool mafRowContinues(
    const MafReblockedRow& row,
    const LeafRunSpan& span,
    uint64_t span_end) {
    if (row.leaf_name !=
            spanIdentity(
                span,
                span.leaf_name) ||
        row.chr_name !=
            spanIdentity(
                span,
                span.chr_name) ||
        row.hal_sequence_name !=
            spanIdentity(
                span,
                span.hal_sequence_name) ||
        row.reversed != span.reversed) {
        return false;
    }
    return span.reversed
        ? span_end ==
              row.interval_start
        : span.start ==
              row.interval_end;
}

void appendMafRun(
    MafReblockedBlock& block,
    const ColumnRun& run,
    size_t reserve_width) {
    const uint32_t run_length =
        run.col_end - run.col_beg;
    if (run_length == 0) {
        throw std::runtime_error(
            "Cannot reblock an empty MAF run");
    }
    if (block.initialized &&
        !canAppendMafRun(block, run)) {
        throw std::logic_error(
            "Cannot append a discontinuous MAF run");
    }

    const size_t old_width =
        block.alignment_width;
    for (auto& row : block.rows) {
        row.aligned_dna.append(
            run_length,
            '-');
    }
    for (const auto& span :
         run.leaf_spans) {
        if (span.length != run_length ||
            spanDNA(span).size() !=
                run_length) {
            throw std::runtime_error(
                "MAF run span length is inconsistent");
        }
        const uint64_t span_end =
            span.start + span.length;
        if (span_end < span.start) {
            throw std::overflow_error(
                "MAF run coordinate overflow");
        }

        size_t row_index =
            std::numeric_limits<
                size_t>::max();
        const MafRowKey row_key{
            span.leaf_name,
            span.chr_name,
            span.row_ordinal};
        const auto row_it =
            block.row_indices.find(row_key);
        if (row_it !=
            block.row_indices.end()) {
            for (const size_t candidate :
                 row_it->second) {
                if (block.rows[candidate].last_run_start != old_width &&
                    mafRowContinues(
                        block.rows[candidate],
                        span,
                        span_end)) {
                    row_index = candidate;
                    break;
                }
            }
        }
        if (row_index ==
            std::numeric_limits<
                size_t>::max()) {
            MafReblockedRow row;
            row.row_ordinal =
                span.row_ordinal;
            row.leaf_name =
                spanIdentity(
                    span,
                    span.leaf_name);
            row.chr_name =
                spanIdentity(
                    span,
                    span.chr_name);
            row.hal_sequence_name =
                spanIdentity(
                    span,
                    span.hal_sequence_name);
            row.interval_start =
                span.start;
            row.interval_end =
                span_end;
            row.ungapped_length =
                span.length;
            row.reversed =
                span.reversed;
            row.aligned_dna.reserve(
                reserve_width);
            row.aligned_dna.assign(
                old_width,
                '-');
            row.aligned_dna.append(
                spanDNA(span));
            row_index = block.rows.size();
            block.rows.push_back(std::move(row));
            block.row_indices[row_key].push_back(
                row_index);
            block.rows[row_index].last_run_start = old_width;
            continue;
        }
        auto& row = block.rows[row_index];
        row.last_run_start = old_width;
        const auto dna = spanDNA(span);
        std::copy(
            dna.begin(),
            dna.end(),
            row.aligned_dna.end() -
                run_length);
        if (span.reversed) {
            row.interval_start =
                span.start;
        } else {
            row.interval_end =
                span_end;
        }
        row.ungapped_length +=
            span.length;
    }

    block.initialized = true;
    block.has_multi_occurrence_column =
        block.has_multi_occurrence_column ||
        run.leaf_spans.size() >= 2;
    block.column_end = run.col_end;
    block.alignment_width +=
        run_length;
}

bool emitReblockedMafBlock(
    std::ostream& output,
    const MafReblockedBlock& block,
    const std::map<
        SpeciesName,
        SeqPro::SharedManagerVariant>&
        seqpro_managers,
    bool pairwise_mode) {
    if (!block.initialized ||
        !block.has_multi_occurrence_column ||
        block.rows.size() < 2) {
        return false;
    }

    std::map<
        SpeciesName,
        std::vector<
            const MafReblockedRow*>>
        rows_by_leaf;
    size_t maximum_copy_count = 0;
    for (const auto& row :
         block.rows) {
        auto& copies =
            rows_by_leaf[row.leaf_name];
        copies.push_back(&row);
        maximum_copy_count =
            std::max(
                maximum_copy_count,
                copies.size());
    }
    for (auto& [leaf_name, copies] :
         rows_by_leaf) {
        (void)leaf_name;
        std::sort(
            copies.begin(),
            copies.end(),
            [](const MafReblockedRow* lhs,
               const MafReblockedRow* rhs) {
                const auto lhs_key =
                    std::tie(
                        lhs->hal_sequence_name,
                        lhs->interval_start,
                        lhs->interval_end);
                const auto rhs_key =
                    std::tie(
                        rhs->hal_sequence_name,
                        rhs->interval_start,
                        rhs->interval_end);
                if (lhs_key != rhs_key) {
                    return lhs_key < rhs_key;
                }
                return rowOrdinalLexLess(
                    lhs->row_ordinal,
                    rhs->row_ordinal);
            });
    }

    output << "a score=0\n";
    for (size_t copy_index = 0;
         copy_index <
             maximum_copy_count;
         ++copy_index) {
        for (const auto& [
                 leaf_name,
                 copies] :
             rows_by_leaf) {
            (void)leaf_name;
            if (copy_index >=
                copies.size()) {
                continue;
            }
            const auto& row =
                *copies[copy_index];
            const auto manager_it =
                seqpro_managers.find(
                    row.leaf_name);
            if (manager_it ==
                seqpro_managers.end()) {
                throw std::runtime_error(
                    "MAF reblocked row references "
                    "an unknown leaf genome: " +
                    row.leaf_name);
            }
            const uint64_t sequence_length =
                fetchSequenceLength(
                    manager_it->second,
                    row.chr_name);
            if (row.interval_end <
                    row.interval_start ||
                row.interval_end >
                    sequence_length ||
                row.ungapped_length !=
                    row.interval_end -
                        row.interval_start ||
                row.aligned_dna.size() !=
                    block.alignment_width) {
                throw std::runtime_error(
                    "MAF reblocked row has invalid "
                    "coordinates or alignment width");
            }
            const uint64_t maf_start =
                row.reversed
                ? sequence_length -
                      row.interval_end
                : row.interval_start;
            const std::string& source =
                pairwise_mode
                ? row.chr_name
                : row.hal_sequence_name;
            output << "s " <<
                std::left <<
                std::setw(20) <<
                source <<
                std::right <<
                std::setw(12) <<
                maf_start <<
                std::setw(12) <<
                row.ungapped_length <<
                ' ' <<
                (row.reversed
                     ? '-'
                     : '+') <<
                std::setw(12) <<
                sequence_length <<
                ' ' <<
                row.aligned_dna <<
                '\n';
        }
    }
    output << '\n';
    return true;
}

size_t emitReblockedMafRuns(
    std::ostream& output,
    std::vector<ColumnRun>::const_iterator begin,
    std::vector<ColumnRun>::const_iterator end,
    const std::map<
        SpeciesName,
        SeqPro::SharedManagerVariant>&
        seqpro_managers,
    bool pairwise_mode) {
    size_t reserve_width = 0;
    for (auto run = begin;
         run != end;
         ++run) {
        reserve_width +=
            run->col_end -
            run->col_beg;
    }

    size_t emitted_blocks = 0;
    MafReblockedBlock block;
    for (auto run = begin;
         run != end;
         ++run) {
        if (block.initialized &&
            !canAppendMafRun(
                block,
                *run)) {
            emitted_blocks +=
                emitReblockedMafBlock(
                    output,
                    block,
                    seqpro_managers,
                    pairwise_mode)
                ? 1
                : 0;
            block = {};
        }
        appendMafRun(
            block,
            *run,
            reserve_width);
    }
    emitted_blocks +=
        emitReblockedMafBlock(
            output,
            block,
            seqpro_managers,
            pairwise_mode)
        ? 1
        : 0;
    return emitted_blocks;
}

void exportCanonicalMafImpl(
    const PreparedExportInput& prepared,
    const std::filesystem::path& maf_path,
    const std::map<
        SpeciesName,
        SeqPro::SharedManagerVariant>&
        seqpro_managers,
    bool pairwise_mode) {
    const TreeMeta leaf_tree =
        buildLeafOnlyTree(seqpro_managers);
    RunStorage run_storage;
    auto prepared_runs =
        prepareCommonColumnRuns(
            prepared,
            leaf_tree,
            run_storage);
    auto runs = std::move(prepared_runs.runs);
    const auto& preparation =
        prepared_runs.stats;
    const auto normalization =
        normalizeForConsumer(
            prepared, runs,
            leaf_tree);
    FlatLeafSpanStorage flat_spans;
    compactRuns(
        runs,
        run_storage,
        flat_spans,
        prepared.spoolPath().parent_path());
    const size_t compact_maf_bytes =
        runs.capacity() * sizeof(ColumnRun) +
        flat_spans.spans.capacity() *
            sizeof(LeafRunSpan) +
        run_storage.dnaCapacityBytes() +
        run_storage.identityBytes() +
        run_storage.identityCount() *
            (sizeof(std::string) +
             sizeof(std::string_view) +
             sizeof(uint32_t));
    spdlog::info(
        "MAF compact runs hold {} flat occurrences and {} identities; "
        "approximate resident compact payload/capacity is {} bytes "
        "({} resident DNA cache capacity bytes, {} external DNA spool bytes)",
        flat_spans.spans.size(),
        run_storage.identityCount(),
        compact_maf_bytes,
        run_storage.dnaCapacityBytes(),
        run_storage.dnaDiskBytes());
    checkManagerSequenceLengths(seqpro_managers);

    const std::filesystem::path absolute_path =
        std::filesystem::absolute(maf_path);
    if (!absolute_path.parent_path().empty()) {
        std::filesystem::create_directories(
            absolute_path.parent_path());
    }
    std::filesystem::path temporary_path =
        absolute_path;
    temporary_path += ".tmp";
    std::filesystem::path backup_path =
        absolute_path;
    backup_path += ".replace-backup";
    std::error_code cleanup_error;
    std::filesystem::remove(
        temporary_path,
        cleanup_error);
    if (std::filesystem::exists(backup_path)) {
        if (std::filesystem::exists(absolute_path)) {
            std::filesystem::remove(backup_path);
        } else {
            std::filesystem::rename(
                backup_path,
                absolute_path);
        }
    }
    struct TemporaryMafGuard {
        std::filesystem::path path;
        bool committed = false;
        ~TemporaryMafGuard() {
            if (!committed) {
                std::error_code error;
                std::filesystem::remove(path, error);
            }
        }
    } temporary_guard{temporary_path};

    std::ofstream output(
        temporary_path,
        std::ios::binary | std::ios::trunc);
    if (!output) {
        throw std::runtime_error(
            "Cannot open temporary MAF output: " +
            temporary_path.string());
    }
    output << "##maf version=1 scoring=none\n";
    size_t emitted_blocks = 0;
    size_t reblocked_groups = 0;
    size_t isolated_overlap_runs = 0;
    // Bound the extra per-worker MAF text by a conservative upper bound:
    // even if every span opens a new row, each row covers at most the group's
    // full column width. An oversized group streams once in output order.
    constexpr size_t budget = 16 * 1024 * 1024;
    size_t name_width = 20;
    for (size_t id = 0; id < run_storage.identityCount(); ++id) {
        name_width = std::max(name_width, run_storage.identity(static_cast<uint32_t>(id)).size());
    }
    const size_t line_overhead = std::min(name_width, budget) + 128;
    struct Batch { size_t first, end; bool stream; };
    std::vector<Batch> batches;
    std::vector<size_t> starts;
    size_t batch_first = 0, batch_bytes = 0;
    for (size_t i = 0; i < runs.size();) {
        size_t end = i + 1;
        if (runs[i].source_block_ids.size() == 1) {
            while (end < runs.size() && runs[end].source_block_ids == runs[i].source_block_ids) ++end;
            ++reblocked_groups;
        } else {
            ++isolated_overlap_runs;
        }
        size_t width = 0, spans = 0;
        for (size_t j = i; j < end; ++j) {
            width = std::min(budget, width + std::min<size_t>(budget, runs[j].col_end - runs[j].col_beg));
            spans = std::min(budget, spans + std::min(budget, runs[j].leaf_spans.size()));
        }
        const size_t per_row = width + line_overhead;
        const size_t bytes = (spans > budget / per_row) ? budget + 1 : spans * per_row;
        const size_t group = starts.size();
        starts.push_back(i);
        if (batch_first < group && bytes > budget - batch_bytes) {
            batches.push_back({batch_first, group, false});
            batch_first = group;
            batch_bytes = 0;
        }
        if (bytes > budget) {
            batches.push_back({group, group + 1, true});
            batch_first = group + 1;
            batch_bytes = 0;
        } else {
            batch_bytes += bytes;
        }
        i = end;
    }
    if (batch_first < starts.size()) batches.push_back({batch_first, starts.size(), false});
    starts.push_back(runs.size());

    auto render = [&](const Batch& batch, std::ostream& stream) {
        size_t count = 0;
        for (size_t i = batch.first; i < batch.end; ++i) {
            count += emitReblockedMafRuns(stream, runs.begin() + starts[i], runs.begin() + starts[i + 1],
                                          seqpro_managers, pairwise_mode);
        }
        if (!stream) throw std::runtime_error("Failed writing temporary MAF output");
        return count;
    };
    std::exception_ptr failure;
    std::mutex failure_mutex;
    std::atomic<bool> failed{false};
    const auto fail = [&] {
        std::lock_guard lock(failure_mutex);
        if (!failure) failure = std::current_exception();
        failed.store(true, std::memory_order_relaxed);
    };
    const int threads = prepared.parallelThreads();
#pragma omp parallel for ordered schedule(dynamic, 1) num_threads(threads)
    for (int64_t i = 0; i < static_cast<int64_t>(batches.size()); ++i) {
        const Batch& batch = batches[i];
        const bool direct = batch.stream || threads == 1;
        size_t count = 0;
        std::string text;
        try {
            if (!direct && !failed.load(std::memory_order_relaxed)) {
                std::ostringstream stream(std::ios::out | std::ios::binary);
                count = render(batch, stream);
                text = std::move(stream).str();
            }
        } catch (...) {
            fail();
        }
#pragma omp ordered
        {
            try {
                if (!failed.load(std::memory_order_relaxed)) {
                    if (direct) count = render(batch, output);
                    else output.write(text.data(), static_cast<std::streamsize>(text.size()));
                    if (!output) throw std::runtime_error("Failed writing temporary MAF output");
                    emitted_blocks += count;
                }
            } catch (...) {
                fail();
            }
        }
    }
    if (failure) std::rethrow_exception(failure);
    output.close();
    if (!output) {
        throw std::runtime_error(
            "Failed closing temporary MAF output");
    }

    rejectDirectoryOutput(absolute_path);
    const bool had_destination =
        std::filesystem::exists(absolute_path);
    if (had_destination) {
        std::filesystem::rename(
            absolute_path,
            backup_path);
    }
    try {
        std::filesystem::rename(
            temporary_path,
            absolute_path);
    } catch (...) {
        if (had_destination) {
            std::error_code restore_error;
            std::filesystem::rename(
                backup_path,
                absolute_path,
                restore_error);
        }
        throw;
    }
    temporary_guard.committed = true;
    if (had_destination) {
        std::error_code remove_error;
        std::filesystem::remove(
            backup_path,
            remove_error);
    }
    spdlog::info(
        "MAF export split {} elementary column runs; "
        "selected {}/{} secondary runs "
        "({} conflicting and {} redundant runs rejected, "
        "{} bp), normalized to {} runs across {} "
        "homology components, reblocked {} single-source "
        "groups, kept {} overlap-normalized runs isolated, "
        "and emitted {} MAF blocks",
        preparation.projected_run_count,
        preparation.secondary_accepted_runs,
        preparation.secondary_candidate_runs,
        preparation.secondary_conflict_rejected_runs,
        preparation.secondary_redundant_runs,
        preparation.secondary_rejected_bases,
        normalization.output_runs,
        normalization.connected_components,
        reblocked_groups,
        isolated_overlap_runs,
        emitted_blocks);
}

struct ConsensusDonorView {
    std::string_view dna;
    double weight = 0.0;
    bool prefer_internal = false;
};

bool preferConsensusDonor(
    const ConsensusDonorView& donor, const ConsensusDonorView& current) {
    if (donor.prefer_internal != current.prefer_internal) {
        return donor.prefer_internal;
    }
    if (donor.weight != current.weight) {
        return donor.weight > current.weight;
    }
    return donor.dna < current.dna;
}

template <typename DNA>
std::string buildConsensusDNAImpl(
    const std::vector<std::pair<DNA, double>>& donors,
    size_t expected_length,
    double consensus_threshold) {

    if (donors.empty()) {
        return {};
    }
    const bool donors_cover_expected_length =
        std::all_of(
            donors.begin(),
            donors.end(),
            [expected_length](const auto& donor) {
                return donor.first.size() >=
                       expected_length;
            });
    double full_coverage_total = 0.0;
    if (donors_cover_expected_length) {
        for (const auto& donor : donors) {
            full_coverage_total += donor.second;
        }
    }
    std::string consensus(expected_length, 'N');
    for (size_t col = 0; col < expected_length; ++col) {
        std::array<double, 5> weights{0.0, 0.0, 0.0, 0.0, 0.0};
        std::array<double, 5> masked_weights{0.0, 0.0, 0.0, 0.0, 0.0};
        double total =
            donors_cover_expected_length
                ? full_coverage_total
                : 0.0;
        for (const auto& [dna, weight] : donors) {
            if (col >= dna.size()) {
                continue;
            }
            const unsigned char raw_base = static_cast<unsigned char>(dna[col]);
            char base = static_cast<char>(std::toupper(raw_base));
            size_t idx = 4;
            switch (base) {
            case 'A': idx = 0; break;
            case 'C': idx = 1; break;
            case 'G': idx = 2; break;
            case 'T': idx = 3; break;
            default: idx = 4; break;
            }
            weights[idx] += weight;
            if (std::islower(raw_base)) {
                masked_weights[idx] += weight;
            }
            if (!donors_cover_expected_length) {
                total += weight;
            }
        }

        size_t best_idx = 4;
        double best_weight = -1.0;
        for (size_t i = 0; i < weights.size(); ++i) {
            if (weights[i] > best_weight) {
                best_weight = weights[i];
                best_idx = i;
            }
        }

        if (total <= 0.0 || best_weight / total < consensus_threshold) {
            consensus[col] = 'N';
        } else {
            static const char kBaseMap[5] = {'A', 'C', 'G', 'T', 'N'};
            const char base = kBaseMap[best_idx];
            consensus[col] =
                masked_weights[best_idx] * 2.0 >= best_weight
                    ? static_cast<char>(std::tolower(
                          static_cast<unsigned char>(base)))
                    : base;
        }
    }
    return consensus;
}

// In a binary tree the same two branch weights apply to millions of columns.
// Tabulate the scalar caller's exact decisions for the five base categories
// in both masking states, including its ordering of tied votes.
class BinaryConsensusTable {
public:
    BinaryConsensusTable(double first, double second, double threshold)
        : first_(first), second_(second) {
        constexpr std::string_view states = "ACGTNacgtn";
        std::array<uint8_t, 256> codes{};
        for (unsigned byte = 0; byte < codes.size(); ++byte) {
            const auto pos = states.substr(0, 4).find(static_cast<char>(std::toupper(byte)));
            codes[byte] = static_cast<uint8_t>(
                (pos == std::string_view::npos ? 4 : pos) + (std::islower(byte) ? 5 : 0));
        }
        std::array<char, 100> pair_calls{};
        std::array<char, 10> single_calls{};
        for (size_t i = 0; i < states.size(); ++i) {
            const auto a = states.substr(i, 1);
            single_calls[i] = buildConsensusDNAImpl<std::string_view>({{a, 1.0}}, 1, threshold)[0];
            for (size_t j = 0; j < states.size(); ++j) {
                pair_calls[10*i+j] = buildConsensusDNAImpl<std::string_view>(
                    {{a, first}, {states.substr(j, 1), second}}, 1, threshold)[0];
            }
        }
        for (size_t i = 0; i < codes.size(); ++i) {
            single_[i] = single_calls[codes[i]];
            for (size_t j = 0; j < codes.size(); ++j)
                pair_[256*i+j] = pair_calls[10*codes[i]+codes[j]];
        }
    }

    bool write(const std::vector<std::pair<RunStorage::DnaView, double>>& donors,
               char* out, size_t length) const {
        if (donors.size() == 1 && donors[0].first.size() >= length &&
            donors[0].second > 0 && std::isfinite(donors[0].second)) {
            const char* a = donors[0].first.data();
            for (size_t i = 0; i < length; ++i) out[i] = single_[static_cast<unsigned char>(a[i])];
            return true;
        }
        if (donors.size() != 2 || donors[0].second != first_ || donors[1].second != second_ ||
            donors[0].first.size() < length || donors[1].first.size() < length) return false;
        const auto* a = reinterpret_cast<const unsigned char*>(donors[0].first.data());
        const auto* b = reinterpret_cast<const unsigned char*>(donors[1].first.data());
        for (size_t i = 0; i < length; ++i) out[i] = pair_[256*a[i]+b[i]];
        return true;
    }

private:
    double first_, second_;
    std::array<char, 256> single_;
    std::array<char, 65536> pair_;
};

class CactusZScorePrecompute {
public:
    CactusZScorePrecompute(
        long double theta,
        size_t max_cached_exponent)
        : theta_(theta),
          beta_(1.0L - theta) {

        if (theta_ < 0.0L || theta_ > 1.0L) {
            throw std::invalid_argument(
                "Cactus adjacency theta must be in [0, 1]");
        }
        if (theta_ == 0.0L) {
            return;
        }
        terms_.reserve(max_cached_exponent + 1);
        for (size_t exponent = 0;
             exponent <= max_cached_exponent;
             ++exponent) {
            const long double power =
                std::pow(
                    beta_,
                    static_cast<long double>(exponent));
            terms_.push_back(
                PowerAndSide{
                    power,
                    (1.0L - power) / theta_});
        }
    }

    long double score(
        uint64_t left_length,
        uint64_t right_length,
        uint64_t gap_length) const {

        if (theta_ == 0.0L) {
            return static_cast<long double>(left_length) *
                   static_cast<long double>(right_length);
        }
        return sideTerm(left_length) *
               powerTerm(gap_length) *
               sideTerm(right_length);
    }

private:
    struct PowerAndSide {
        long double power = 0.0L;
        long double side = 0.0L;
    };

    long double powerTerm(uint64_t exponent) const {
        if (exponent < terms_.size()) {
            return terms_[static_cast<size_t>(exponent)]
                .power;
        }
        return std::pow(
            beta_,
            static_cast<long double>(exponent));
    }

    long double sideTerm(uint64_t length) const {
        if (length < terms_.size()) {
            return terms_[static_cast<size_t>(length)]
                .side;
        }
        return (1.0L - std::pow(
                           beta_,
                           static_cast<long double>(length))) /
               theta_;
    }

    long double theta_ = 0.0L;
    long double beta_ = 1.0L;
    std::vector<PowerAndSide> terms_;
};




std::vector<EdgeSupport> collectAdjacencySupport(
    int node_id,
    const TreeMeta& tree,
    const NodeModel& model,
    const std::unordered_map<int, NodeModel>& prior_models,
    const std::unordered_map<std::string, std::vector<LeafOccurrence>>&
        leaf_paths,
    const ExportConfig& config,
    ExportStats* stats) {
    constexpr size_t kMaximumCachedCactusExponent =
        65536;
    const size_t cache_work_budget =
        model.runs.size() >=
                kMaximumCachedCactusExponent / 4
            ? kMaximumCachedCactusExponent
            : model.runs.size() * 4;
    size_t maximum_run_length = 0;
    for (const auto& model_run : model.runs) {
        maximum_run_length =
            std::max<size_t>(maximum_run_length, model_run.dna_length);
        if (maximum_run_length >= cache_work_budget) {
            break;
        }
    }
    const CactusZScorePrecompute cactus_score(
        static_cast<long double>(
            config.adjacency_theta),
        std::min(
            maximum_run_length,
            cache_work_budget));



    auto canonical_key = [](const AdjacencyVote& vote) {
        std::pair<uint64_t, bool> first_end{
            vote.left_run_id,
            vote.left_forward_to_canonical};
        std::pair<uint64_t, bool> second_end{
            vote.right_run_id,
            !vote.right_forward_to_canonical};
        if (second_end < first_end) {
            std::swap(first_end, second_end);
        }
        return RunPairKey{
            first_end.first,
            second_end.first,
            first_end.second,
            !second_end.second};
    };

    struct ProjectedOccurrence {
        OccurrenceId occurrence_id = 0;
        bool forward = true;
        uint64_t start = 0;
        uint32_t length = 0;
    };

    // Occurrence IDs of a model are contiguous. Most oriented ends have a
    // single neighbor in one child. Hash only competing neighbors on that end.
    constexpr size_t none = std::numeric_limits<size_t>::max();
    struct Incident {
        size_t head = none;
        std::array<size_t, 2> first_on_end{none, none};
    };
    std::vector<Incident> incident(model.occurrences.size());
    std::vector<ChildEdgeContribution> contributions;
    contributions.reserve(model.occurrences.size());
    for (int child_id :
         tree.nodes[static_cast<size_t>(node_id)].children) {
        const ChildCopyTable* child_mapping =
            findChildCopies(
                model.parent_copy_by_child_run,
                child_id);
        if (child_mapping == nullptr) {
            continue;
        }
        const long double branch_length =
            tree.nodes[static_cast<size_t>(child_id)]
                .branch_length_to_parent;
        const long double child_weight =
            std::exp(
                -static_cast<long double>(
                    config.phylogenetic_phi) *
                branch_length);

        std::unordered_map<RunPairKey, size_t, RunPairKeyHash> competing;
        auto contribution_for = [&](const RunPairKey& key) -> ChildEdgeContribution& {
            auto& vertex = incident.at(static_cast<size_t>(key.from - model.first_occurrence));
            auto& direct = vertex.first_on_end[key.from_forward_to_canonical];
            size_t* slot = &direct;
            if (direct != none && contributions[direct].child_id == child_id) {
                const auto& first = contributions[direct];
                if (first.to == key.to && first.to_forward_to_canonical == key.to_forward_to_canonical) {
                    return contributions[direct];
                }
                auto [pos, added] = competing.try_emplace(key, none);
                if (!added) {
                    return contributions[pos->second];
                }
                slot = &pos->second;
            }
            const size_t index = contributions.size();
            auto& entry = contributions.emplace_back();
            entry.to = key.to;
            entry.from_forward_to_canonical = key.from_forward_to_canonical;
            entry.to_forward_to_canonical = key.to_forward_to_canonical;
            entry.child_id = child_id;
            entry.next = vertex.head;
            vertex.head = index;
            *slot = index;
            return entry;
        };
        auto parent_occurrence =
            [&](uint64_t run_id,
                uint32_t copy_index)
            -> std::optional<OccurrenceId> {
            const auto copy_map =
                childCopiesForRun(
                    *child_mapping,
                    run_id);
            const NodeRun* parent_run =
                findNodeRun(model, run_id);
            if (parent_run == nullptr ||
                copy_index >= copy_map.size()) {
                return std::nullopt;
            }
            const uint32_t parent_copy_index =
                copy_map[copy_index];
            if (parent_copy_index >=
                parent_run->occurrence_count) {
                throw std::runtime_error(
                    "HAL child adjacency maps outside parent copy range");
            }
            return parent_run->first_occurrence +
                   parent_copy_index;
        };

        std::optional<ProjectedOccurrence> previous;
        auto reset_path = [&]() {
            previous.reset();
        };
        auto add_occurrence =
            [&](uint64_t run_id,
                uint32_t copy_index,
                bool forward,
                uint64_t start,
                uint32_t length) {
            const auto mapped =
                parent_occurrence(
                    run_id,
                    copy_index);
            if (!mapped) {
                return;
            }
            const ProjectedOccurrence current{
                *mapped,
                forward,
                start,
                length};
            if (previous) {
                if (previous->occurrence_id ==
                    current.occurrence_id) {
                    if (stats != nullptr) {
                        ++stats
                              ->paralogy_self_adjacency_count;
                    }
                } else {
                    const uint64_t previous_end =
                        previous->start +
                        previous->length;
                    const uint64_t gap_bases =
                        current.start > previous_end
                            ? current.start -
                                  previous_end
                            : 0;
                    const AdjacencyVote vote{
                        previous->occurrence_id,
                        previous->forward,
                        current.occurrence_id,
                        current.forward,
                        previous->length,
                        current.length,
                        gap_bases};
                    const RunPairKey key =
                        canonical_key(vote);
                    auto& contribution = contribution_for(key);
                    contribution.minimum_gap =
                        std::min(
                            contribution
                                .minimum_gap,
                            gap_bases);
                    contribution
                        .weighted_support +=
                        cactus_score.score(
                            previous->length,
                            current.length,
                            gap_bases) *
                        child_weight;
                    ++contribution
                          .occurrence_support;
                }
            }
            previous = current;
        };

        const auto& child =
            tree.nodes[
                static_cast<size_t>(child_id)];
        if (child.is_leaf) {
            const auto path_it =
                leaf_paths.find(child.name);
            if (path_it ==
                leaf_paths.end()) {
                continue;
            }
            std::string_view sequence_name;
            for (const auto& occurrence :
                 path_it->second) {
                const std::string& current_sequence =
                    spanIdentity(
                        *occurrence.span,
                        occurrence.span
                            ->hal_sequence_name);
                if (!sequence_name.empty() &&
                    sequence_name !=
                        current_sequence) {
                    reset_path();
                }
                sequence_name = current_sequence;
                add_occurrence(
                    occurrence.run_id,
                    occurrence.copy_index,
                    occurrence
                        .forward_to_canonical,
                    occurrence.span->start,
                    occurrence.span->length);
            }
        } else {
            const auto model_it =
                prior_models.find(child_id);
            if (model_it ==
                prior_models.end()) {
                continue;
            }
            for (const auto& sequence :
                 model_it->second.sequences) {
                if (sequence.path.size() !=
                    sequence.joins.size() + 1) {
                    throw std::runtime_error(
                        "HAL internal child sequence has an invalid path/join layout");
                }
                reset_path();
                for (size_t occurrence_index = 0;
                     occurrence_index <
                     sequence.path.size();
                     ++occurrence_index) {
                    if (occurrence_index != 0 &&
                        sequence
                                .joins[
                                    occurrence_index -
                                    1]
                                .kind ==
                            ReferenceJoinKind::SCAFFOLD) {
                        reset_path();
                    }
                    const auto& occurrence =
                        sequence.path[
                            occurrence_index];
                    const auto& placement =
                        modelOccurrence(
                            model_it->second,
                            occurrence.occurrence_id);
                    add_occurrence(
                        occurrence.run_id,
                        occurrence.copy_index,
                        occurrence.forward,
                        placement.start,
                        placement.length);
                }
            }
        }

    }

    std::vector<EdgeSupport> edges;
    edges.reserve(contributions.size());
    std::vector<const ChildEdgeContribution*> neighbors;
    for (size_t i = 0; i < incident.size(); ++i) {
        neighbors.clear();
        for (size_t index = incident[i].head; index != none; index = contributions[index].next) {
            neighbors.push_back(&contributions[index]);
        }
        std::sort(neighbors.begin(), neighbors.end(), [](const auto* a, const auto* b) {
            return std::tie(a->to, a->from_forward_to_canonical, a->to_forward_to_canonical, a->child_id)
                 < std::tie(b->to, b->from_forward_to_canonical, b->to_forward_to_canonical, b->child_id);
        });
        // Same (from,to,orientation,child) order and same per-child floating
        // point accumulation as the full edge sort, including duplicate votes.
        size_t first = 0;
        while (first < neighbors.size()) {
            auto& edge = edges.emplace_back();
            const auto& key = *neighbors[first];
            edge.from = model.first_occurrence + i;
            edge.to = key.to;
            edge.from_forward_to_canonical = key.from_forward_to_canonical;
            edge.to_forward_to_canonical = key.to_forward_to_canonical;
            size_t end = first + 1;
            while (end < neighbors.size() &&
                   neighbors[end]->to == key.to &&
                   neighbors[end]->from_forward_to_canonical == key.from_forward_to_canonical &&
                   neighbors[end]->to_forward_to_canonical == key.to_forward_to_canonical) {
                ++end;
            }
            edge.supporting_children.reserve(end - first);
            for (; first < end; ++first) {
                const auto& part = *neighbors[first];
                edge.occurrence_support += part.occurrence_support;
                edge.weighted_support += part.weighted_support;
                edge.minimum_gap = std::min(edge.minimum_gap, part.minimum_gap);
                edge.supporting_children.push_back(part.child_id);
            }
        }
    }
    return edges;
}

std::unordered_map<std::string, std::vector<LeafOccurrence>> buildLeafPaths(
    const std::vector<ColumnRun>& runs, const RunStorage& storage, int threads) {
    std::vector<uint32_t> order(storage.identityCount()), rank(storage.identityCount());
    std::iota(order.begin(), order.end(), 0U);
    std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
        return storage.identity(a) < storage.identity(b);
    });
    for (size_t i = 0; i < order.size(); ++i) {
        rank[order[i]] = static_cast<uint32_t>(i);
    }

    std::unordered_map<std::string, std::vector<LeafOccurrence>> paths;
    // Normalized run IDs are the dense 1..runs.size() domain. Reuse one
    // flat counter slab for every leaf and reset only entries that occurred.
    std::vector<uint32_t> next_copy_index(
        runs.size() + 1,
        0);
    for (const auto& run : runs) {
        for (const auto& span : run.leaf_spans) {
            paths[
                spanIdentity(
                    span,
                    span.leaf_name)]
                .push_back(
                    LeafOccurrence{
                        run.run_id,
                        &span,
                        !span.reversed, 0, rank.at(span.hal_sequence_name)});
        }
    }
    std::vector<std::vector<LeafOccurrence>*> leaf_paths;
    for (auto& entry : paths) {
        leaf_paths.push_back(&entry.second);
    }
    const int workers = static_cast<int>(std::min<size_t>(
        std::max(1, threads), std::max<size_t>(1, leaf_paths.size())));
#pragma omp parallel for num_threads(workers) schedule(dynamic)
    for (size_t i = 0; i < leaf_paths.size(); ++i) {
        auto& ordered = *leaf_paths[i];
        std::sort(ordered.begin(), ordered.end(), [](const auto& a, const auto& b) {
            if (a.sequence_rank != b.sequence_rank) {
                return a.sequence_rank < b.sequence_rank;
            }
            if (a.span->start != b.span->start) {
                return a.span->start < b.span->start;
            }
            return a.run_id < b.run_id;
        });
    }
    for (auto* path : leaf_paths) {
        auto& ordered = *path;
        for (auto& occurrence : ordered) {
            if (occurrence.run_id == 0 ||
                occurrence.run_id > runs.size()) {
                throw std::out_of_range(
                    "Leaf occurrence references a run outside the dense domain");
            }
            occurrence.copy_index =
                next_copy_index[
                    static_cast<size_t>(
                        occurrence.run_id)]++;
        }
        for (const auto& occurrence : ordered) {
            next_copy_index[
                static_cast<size_t>(
                    occurrence.run_id)] = 0;
        }
    }
    return paths;
}



std::vector<TerminalEndSupport> buildTerminalEndSupport(
    int node_id,
    const TreeMeta& tree,
    const NodeModel& model,
    const std::unordered_map<int, NodeModel>& prior_models,
    const std::unordered_map<std::string, std::vector<LeafOccurrence>>&
        leaf_paths,
    const ExportConfig& config) {
    using EndKey = std::pair<OccurrenceId, uint8_t>;
    struct LineageContribution {
        uint32_t occurrence_support = 0;
        long double weighted_support = 0.0L;
    };
    std::map<EndKey, std::map<int, LineageContribution>>
        contributions;

    auto parent_occurrence =
        [&](int child_id,
            uint64_t run_id,
            uint32_t copy_index)
        -> std::optional<OccurrenceId> {
        const ChildCopyTable* child =
            findChildCopies(
                model.parent_copy_by_child_run,
                child_id);
        if (child == nullptr) {
            return std::nullopt;
        }
        const auto copies =
            childCopiesForRun(*child, run_id);
        const NodeRun* run =
            findNodeRun(model, run_id);
        if (run == nullptr ||
            copy_index >= copies.size()) {
            return std::nullopt;
        }
        const uint32_t parent_copy_index =
            copies[copy_index];
        if (parent_copy_index >=
            run->occurrence_count) {
            throw std::runtime_error(
                "HAL terminal mapping exceeds parent copy range");
        }
        return run->first_occurrence +
               parent_copy_index;
    };
    auto add_terminal =
        [&](int child_id,
            int lineage_id,
            uint64_t run_id,
            uint32_t copy_index,
            OccurrenceEndSide side) {
        const auto mapped =
            parent_occurrence(
                child_id,
                run_id,
                copy_index);
        if (!mapped) {
            return;
        }
        auto& contribution =
            contributions[EndKey{
                *mapped,
                static_cast<uint8_t>(side)}]
                         [lineage_id];
        ++contribution.occurrence_support;
        contribution.weighted_support +=
            std::exp(
                -static_cast<long double>(
                    config.phylogenetic_phi) *
                static_cast<long double>(
                    tree.nodes[
                        static_cast<size_t>(
                            child_id)]
                        .branch_length_to_parent));
    };
    auto add_leaf_terminal =
        [&](int child_id,
            uint64_t run_id,
            uint32_t copy_index,
            bool forward,
            bool sequence_start) {
        const OccurrenceEndSide side =
            sequence_start
                ? (forward
                       ? OccurrenceEndSide::LEFT
                       : OccurrenceEndSide::RIGHT)
                : (forward
                       ? OccurrenceEndSide::RIGHT
                       : OccurrenceEndSide::LEFT);
        add_terminal(
            child_id,
            child_id,
            run_id,
            copy_index,
            side);
    };

    for (int child_id :
         tree.nodes[
             static_cast<size_t>(node_id)]
             .children) {
        const auto& child =
            tree.nodes[
                static_cast<size_t>(child_id)];
        if (child.is_leaf) {
            const auto path_it =
                leaf_paths.find(child.name);
            if (path_it ==
                leaf_paths.end()) {
                continue;
            }
            const LeafOccurrence* first =
                nullptr;
            const LeafOccurrence* last =
                nullptr;
            std::string_view sequence_name;
            auto flush_sequence = [&]() {
                if (first == nullptr ||
                    last == nullptr) {
                    return;
                }
                add_leaf_terminal(
                    child_id,
                    first->run_id,
                    first->copy_index,
                    first
                        ->forward_to_canonical,
                    true);
                add_leaf_terminal(
                    child_id,
                    last->run_id,
                    last->copy_index,
                    last
                        ->forward_to_canonical,
                    false);
            };
            for (const auto& occurrence :
                 path_it->second) {
                const std::string& current_sequence =
                    spanIdentity(
                        *occurrence.span,
                        occurrence.span
                            ->hal_sequence_name);
                if (sequence_name != current_sequence) {
                    flush_sequence();
                    sequence_name = current_sequence;
                    first = nullptr;
                    last = nullptr;
                }
                if (!parent_occurrence(
                        child_id,
                        occurrence.run_id,
                        occurrence.copy_index)) {
                    continue;
                }
                if (first == nullptr) {
                    first = &occurrence;
                }
                last = &occurrence;
            }
            flush_sequence();
            continue;
        }

        const auto model_it =
            prior_models.find(child_id);
        if (model_it ==
            prior_models.end()) {
            continue;
        }
        const NodeModel& child_model =
            model_it->second;
        for (const auto& terminal :
             child_model.terminal_ends) {
            const auto& child_occurrence =
                modelOccurrence(
                    child_model,
                    terminal.end.occurrence_id);
            if (child_occurrence.run_index >=
                child_model.runs.size()) {
                throw std::runtime_error(
                    "HAL terminal provenance references an unknown child occurrence");
            }
            if (terminal
                    .supporting_lineages.size() >=
                2) {
                add_terminal(
                    child_id,
                    child_id,
                    child_model.runs[
                        child_occurrence.run_index]
                        .run_id,
                    child_occurrence.copy_index,
                    terminal.end.side);
            }
        }
    }

    std::vector<TerminalEndSupport>
        terminal_ends;
    terminal_ends.reserve(
        contributions.size());
    for (const auto& [key, by_lineage] :
         contributions) {
        TerminalEndSupport support{};
        support.end = OccurrenceEnd{
            key.first,
            static_cast<
                OccurrenceEndSide>(
                key.second)};
        for (const auto& [lineage_id,
                         contribution] :
             by_lineage) {
            support.supporting_lineages
                .push_back(lineage_id);
            support.occurrence_support +=
                contribution.occurrence_support;
            support.weighted_support +=
                contribution.weighted_support;
        }
        terminal_ends.push_back(
            std::move(support));
    }
    return terminal_ends;
}


// With at most three child contexts and one copy per child, two supported
// ancestral copies are impossible: each copy needs two distinct witnesses.
// Certify the actual paths before bypassing the general context sort.
bool buildSingleCopyMappings(
    const TreeMeta& tree, int node_id, const std::vector<uint64_t>& candidate_runs,
    const std::unordered_map<int, NodeModel>& children,
    const std::unordered_map<std::string, std::vector<LeafOccurrence>>& leaf_paths,
    NodeModel& model) {
    auto child_ids = tree.nodes[node_id].children;
    if (child_ids.size() > 3) return false;
    std::sort(child_ids.begin(), child_ids.end());
    std::vector<uint8_t> seen(model.run_index_by_id.size(), 0);
    std::array<size_t, 3> counts{};
    for (size_t index = 0; index < child_ids.size(); ++index) {
        const int child = child_ids[index];
        const auto bit = static_cast<uint8_t>(1U << index);
        auto record = [&](const auto& occurrence) {
            if (occurrence.copy_index || occurrence.run_id >= seen.size() ||
                (seen[occurrence.run_id] & bit)) return false;
            seen[occurrence.run_id] |= bit;
            ++counts[index];
            return true;
        };
        if (tree.nodes[child].is_leaf) {
            const auto path = leaf_paths.find(tree.nodes[child].name);
            if (path == leaf_paths.end()) continue;
            for (const auto& occurrence : path->second)
                if (!record(occurrence)) return false;
        } else {
            const auto found = children.find(child);
            if (found == children.end()) continue;
            for (const auto& sequence : found->second.sequences)
                for (const auto& occurrence : sequence.path)
                    if (!record(occurrence)) return false;
        }
    }
    for (size_t index = 0; index < child_ids.size(); ++index) {
        auto& table = model.parent_copy_by_child_run.emplace_back();
        table.child_id = child_ids[index];
        table.runs.reserve(counts[index]);
        const auto bit = static_cast<uint8_t>(1U << index);
        for (uint64_t run_id : candidate_runs) {
            if (run_id >= seen.size())
                throw std::runtime_error("HAL normalized run id outside the dense domain");
            if (seen[run_id] & bit) {
                table.runs.push_back({run_id, static_cast<uint32_t>(table.runs.size()), 1});
            }
        }
        table.values.assign(table.runs.size(), 0);
    }
    for (uint64_t run_id : candidate_runs) {
        model.run_index_by_id.at(run_id) = static_cast<uint32_t>(model.runs.size());
        model.runs.push_back({run_id, 0, 1, 0, 0});
    }
    return true;
}

// Ranges borrow the coordinate-sorted leaf paths for the duration of model construction.
struct SkeletonThread {
    const PreparedManagerSequence* sequence;
    std::span<const LeafOccurrence> hits;
};

using LeafThreads = std::vector<std::vector<SkeletonThread>>;

LeafThreads indexLeafThreads(const TreeMeta& tree,
        const std::vector<PreparedManagerSequence>& sequences,
        const std::unordered_map<std::string, std::vector<LeafOccurrence>>& paths) {
    LeafThreads indexed(tree.nodes.size());
    for (const auto& seq : sequences) {
        indexed.at(tree.name_to_id.at(seq.species)).push_back({&seq, {}});
    }
    for (const auto& [leaf, path] : paths) {
        auto& threads = indexed.at(tree.name_to_id.at(leaf));
        std::unordered_map<std::string_view, size_t> by_name;
        for (size_t i = 0; i < threads.size(); ++i) {
            by_name.emplace(threads[i].sequence->sequence, i);
        }
        for (size_t begin = 0; begin < path.size();) {
            size_t end = begin + 1;
            while (end < path.size() && path[end].sequence_rank == path[begin].sequence_rank) ++end;
            const auto& span = *path[begin].span;
            threads.at(by_name.at(spanIdentity(span, span.chr_name))).hits =
                std::span(path).subspan(begin, end - begin);
            begin = end;
        }
    }
    return indexed;
}

struct SkeletonAnchor {
    const LeafOccurrence* locus = nullptr;
    uint32_t thread = kMissingDenseIndex;
};

struct SkeletonIndex {
    std::vector<SkeletonThread> threads; // Borrowed leaf ranges, in election order.
    std::vector<SkeletonAnchor> anchors; // Dense NodeRun index, independent of genomic coordinate width.
    size_t elected = 0;
};

SkeletonIndex electSkeletons(int node, const TreeMeta& tree, const LeafThreads& indexed,
        const NodeModel& model, const ExportConfig& config) {
    SkeletonIndex result;
    auto& threads = result.threads;
    std::vector<int> pending{node};
    while (!pending.empty()) {
        int id = pending.back();
        pending.pop_back();
        const auto& children = tree.nodes[id].children;
        pending.insert(pending.end(), children.begin(), children.end());
        for (const auto& thread : indexed[id]) {
            // A sequence without aligned runs is its own component and has no possible placements.
            if (thread.hits.empty()) ++result.elected;
            else threads.push_back(thread);
        }
    }
    if (threads.size() >= kMissingDenseIndex) throw std::overflow_error("Too many skeleton threads");
    std::sort(threads.begin(), threads.end(), [](const auto& lhs, const auto& rhs) {
        const auto& a = *lhs.sequence;
        const auto& b = *rhs.sequence;
        if (a.length != b.length) return a.length > b.length;
        return std::tie(a.species, a.sequence) < std::tie(b.species, b.sequence);
    });
    boost::disjoint_sets_with_storage<> components(threads.size());
    std::vector<uint32_t> owner(model.runs.size(), kMissingDenseIndex);
    for (uint32_t i = 0; i < threads.size(); ++i) {
        for (const auto& hit : threads[i].hits) {
            auto& first = owner.at(model.run_index_by_id.at(hit.run_id));
            if (first == kMissingDenseIndex) first = i;
            else if (first != i) components.union_set(i, first);
        }
    }

    // Reuse the owner buffer to count each aligned run only once per candidate.
    std::fill(owner.begin(), owner.end(), kMissingDenseIndex);
    std::vector<bool> has_thread(threads.size());
    result.anchors.resize(model.runs.size());
    for (uint32_t i = 0; i < threads.size(); ++i) {
        const auto& thread = threads[i];
        const auto component = components.find_set(i);
        if (has_thread[component] && thread.sequence->length < config.min_length_for_chromosome) continue;
        uint64_t aligned = 0, novel = 0;
        for (const auto& hit : thread.hits) {
            const auto run = model.run_index_by_id[hit.run_id];
            if (owner[run] == i) continue;
            owner[run] = i;
            aligned += hit.span->length;
            if (result.anchors[run].thread == kMissingDenseIndex) novel += hit.span->length;
        }
        if (has_thread[component] &&
            static_cast<long double>(novel) / aligned < config.proportion_unaligned_bases_for_new_chromosome) continue;
        has_thread[component] = true;
        ++result.elected;
        for (const auto& hit : thread.hits) {
            auto& anchor = result.anchors[model.run_index_by_id[hit.run_id]];
            if (anchor.thread == kMissingDenseIndex) {
                anchor = {&hit, i};
            } else {
                // Covered, but repeated on this thread or present on another elected thread.
                anchor.locus = nullptr;
            }
        }
    }
    return result;
}

using TerminalSides = std::unordered_map<OccurrenceId, uint8_t>;

TerminalSides confirmedTerminalSides(const NodeModel& model) {
    TerminalSides sides;
    for (const auto& term : model.terminal_ends) {
        if (term.supporting_lineages.size() >= 2)
            sides[term.end.occurrence_id] |= 1u << static_cast<unsigned>(term.end.side);
    }
    return sides;
}

bool isTerminalSide(const TerminalSides& sides, OccurrenceId id, bool canonical_left) {
    const auto it = sides.find(id);
    const auto side = canonical_left ? OccurrenceEndSide::LEFT : OccurrenceEndSide::RIGHT;
    return it != sides.end() && (it->second & (1u << static_cast<unsigned>(side)));
}

struct SkeletonVote {
    uint32_t thread;
    bool reverse;
    uint64_t position;
    long double weight;
};

enum class PlacementReason {
    Placed, NoEvidence, ThreadConflict, StrandConflict, WideNeighborhood
};

struct SkeletonPlacement {
    uint32_t thread = kMissingDenseIndex;
    bool reverse = false;
    uint64_t position = 0;
    PlacementReason reason = PlacementReason::NoEvidence;
};

// Select the lower weighted median. Eight fixed-width radix passes bound work
// even for a high-degree endpoint. Small lists are cheaper to sort directly.
uint64_t weightedAnchorPosition(std::span<SkeletonVote> votes, long double weight) {
    long double target = weight / 2;
    for (int shift = 56; shift >= 0 && votes.size() > 16; shift -= 8) {
        std::array<long double, 256> buckets{};
        auto digit = [shift](const SkeletonVote& v) { return (v.position >> shift) & 255; };
        for (const auto& v : votes) buckets[digit(v)] += v.weight;
        size_t selected = 0;
        for (size_t bucket = 0; bucket < buckets.size(); ++bucket) {
            if (buckets[bucket] == 0) continue;
            selected = bucket;
            if (target <= buckets[bucket]) break;
            target -= buckets[bucket];
        }
        auto end = std::partition(votes.begin(), votes.end(),
                                  [&](const auto& v) { return digit(v) == selected; });
        votes = votes.first(end - votes.begin());
        if (shift == 0) return votes.front().position;
    }
    std::sort(votes.begin(), votes.end(), [](const auto& a, const auto& b) { return a.position < b.position; });
    for (const auto& v : votes) {
        if (target <= v.weight) return v.position;
        target -= v.weight;
    }
    return votes.back().position;
}

SkeletonPlacement locatePath(std::vector<SkeletonVote>& votes, bool from_neighbors, bool weak = false) {
    SkeletonPlacement p;
    if (votes.empty()) return p;
    // Any 80% majority survives weighted pairwise cancellation. Verify both
    // denominators afterwards, including all minority evidence.
    uint32_t candidate = votes.front().thread;
    long double balance = 0, total = 0;
    for (const auto& v : votes) {
        total += v.weight;
        if (v.thread == candidate) balance += v.weight;
        else if (balance >= v.weight) balance -= v.weight;
        else {
            candidate = v.thread;
            balance = v.weight - balance;
        }
    }
    std::array<long double, 2> strand{};
    for (const auto& v : votes) {
        if (v.thread == candidate) strand[v.reverse] += v.weight;
    }
    const long double on_thread = strand[0] + strand[1];
    if (weak ? on_thread * 2 <= total : on_thread * 5 < total * 4) {
        p.reason = PlacementReason::ThreadConflict;
        return p;
    }
    const bool reverse = strand[1] > strand[0];
    if (from_neighbors && strand[!reverse] > 0) {
        p.reason = PlacementReason::StrandConflict;
        return p;
    }
    auto end = std::partition(votes.begin(), votes.end(), [&](const auto& v) {
        return v.thread == candidate && v.reverse == reverse;
    });
    std::span<SkeletonVote> winners(votes.begin(), end);
    if (from_neighbors) {
        auto bounds = std::minmax_element(winners.begin(), winners.end(),
                              [](const auto& a, const auto& b) { return a.position < b.position; });
        if (bounds.second->position - bounds.first->position > 1000000) {
            p.reason = PlacementReason::WideNeighborhood;
            return p;
        }
    }
    return {candidate, reverse, weightedAnchorPosition(winners, strand[reverse]), PlacementReason::Placed};
}

std::optional<SkeletonVote> uniqueSkeletonVote(const NodeModel& model, const SkeletonIndex& index,
        const AncestralSequenceAssembly& assembly, OccurrenceId id) {
    const auto run = modelOccurrence(model, id).run_index;
    const auto& anchor = index.anchors[run];
    if (!anchor.locus || model.runs[run].occurrence_count != 1) return std::nullopt;
    const auto& hit = *anchor.locus;
    return SkeletonVote{anchor.thread, hit.forward_to_canonical != assembly.forward_by_occurrence.at(id),
        hit.span->start + hit.span->length / 2, static_cast<long double>(hit.span->length)};
}

struct SkeletonCuts {
    size_t indirect = 0;
    size_t direct = 0;
    size_t jump_cuts = 0;
    uint64_t gap_bases = 0;
};

// Join i lies between occurrences i and i+1. Prefer a gapped indirect seam;
// within the same kind use the lowest support score, then the leftmost seam.
std::optional<size_t> weakestSkeletonSeam(const AncestralSequencePath& path,
        size_t left, size_t right, bool allow_direct) {
    std::optional<size_t> best;
    for (size_t i = left; i < right; ++i) {
        const auto& join = path.joins[i];
        const bool indirect = join.kind == ReferenceJoinKind::INDIRECT && join.gap_length > 0;
        if (!indirect && !(allow_direct && join.kind == ReferenceJoinKind::DIRECT)) continue;
        if (!best || (indirect && path.joins[*best].kind == ReferenceJoinKind::DIRECT) ||
            (join.kind == path.joins[*best].kind && join.score < path.joins[*best].score)) best = i;
    }
    return best;
}

std::vector<AncestralSequencePath> splitSkeletonPaths(std::vector<AncestralSequencePath> paths,
        const NodeModel& model, const SkeletonIndex& index, const AncestralSequenceAssembly& assembly,
        SkeletonCuts& cuts) {
    if (index.anchors.empty()) return paths;
    struct Stretch {
        uint32_t thread;
        size_t first, last;
        uint64_t bp;
    };
    std::vector<AncestralSequencePath> result;
    result.reserve(paths.size());
    std::vector<Stretch> stretches;
    std::vector<size_t> seams;
    std::vector<uint64_t> thread_bp;
    for (auto& path : paths) {
        seams.clear();
        uint64_t total = 0, best = 0;
        // Resolve remaining direct conflicts within each piece bounded by jump
        // cuts. Short stretches supply votes but cannot initiate a direct cut.
        auto finishPiece = [&] {
            if (best < total - total / 5) {
                const Stretch* previous = nullptr;
                for (const auto& stretch : stretches) {
                    if (stretch.bp < 500) continue;
                    if (previous && previous->thread != stretch.thread) {
                        const auto seam = weakestSkeletonSeam(path, previous->last, stretch.first, true);
                        if (seam) seams.push_back(*seam);
                    }
                    previous = &stretch;
                }
            }
            for (const auto& stretch : stretches) thread_bp[stretch.thread] = 0;
            stretches.clear();
            total = best = 0;
        };
        std::optional<SkeletonVote> previous;
        size_t previous_offset = 0;
        for (size_t i = 0; i < path.path.size(); ++i) {
            const auto anchor = uniqueSkeletonVote(model, index, assembly, path.path[i]);
            if (!anchor) continue;
            if (previous) {
                const auto distance = std::max(anchor->position, previous->position) -
                                      std::min(anchor->position, previous->position);
                if (anchor->thread != previous->thread || distance > 1000000 ||
                    (anchor->reverse != previous->reverse && distance > 100000)) {
                    const auto seam = weakestSkeletonSeam(path, previous_offset, i, false);
                    if (seam) {
                        finishPiece();
                        seams.push_back(*seam);
                        ++cuts.jump_cuts;
                    }
                }
            }
            const auto thread = anchor->thread;
            const auto bp = static_cast<uint64_t>(anchor->weight);
            if (stretches.empty() || stretches.back().thread != thread) stretches.push_back({thread, i, i, 0});
            stretches.back().last = i;
            stretches.back().bp += bp;
            if (thread >= thread_bp.size()) thread_bp.resize(size_t(thread) + 1);
            thread_bp[thread] += bp;
            best = std::max(best, thread_bp[thread]);
            total += bp;
            previous = anchor;
            previous_offset = i;
        }
        finishPiece();
        if (seams.empty()) {
            result.push_back(std::move(path));
            continue;
        }
        size_t begin = 0;
        auto emit = [&](size_t end) {
            auto& fragment = result.emplace_back();
            fragment.path.assign(path.path.begin() + begin, path.path.begin() + end);
            fragment.joins.assign(path.joins.begin() + begin, path.joins.begin() + (end - 1));
            begin = end;
        };
        for (size_t seam : seams) {
            const auto& join = path.joins[seam];
            if (join.kind == ReferenceJoinKind::INDIRECT) ++cuts.indirect;
            else ++cuts.direct;
            cuts.gap_bases += join.gap_length;
            emit(seam + 1);
        }
        emit(path.path.size());
        // Release the input buffers as soon as their occurrences have moved.
        path = {};
    }
    return result;
}


struct LeafFlank {
    uint32_t thread;
    uint64_t position;
    uint64_t leaf_position;
    bool reverse;
};

// A vote set that lacks a majority still takes precedence over weaker sources.
using ShortVotes = std::unordered_map<uint32_t, SkeletonPlacement>;

struct LeafLocation {
    uint32_t thread = kMissingDenseIndex;
    uint64_t position = 0;
};

std::unordered_map<uint32_t, LeafLocation> shortLeafLocations(
        const SkeletonIndex& index, const NodeModel& model, const std::vector<uint32_t>& owner,
        const std::vector<SkeletonPlacement>& placements, const std::vector<uint64_t>& lengths, uint64_t limit) {
    std::unordered_map<uint32_t, std::vector<SkeletonVote>> hits;
    for (uint32_t thread = 0; thread < index.threads.size(); ++thread) {
        for (const auto& hit : index.threads[thread].hits) {
            const auto r = model.run_index_by_id.at(hit.run_id);
            if (r == kMissingDenseIndex || model.runs[r].occurrence_count != 1) continue;
            const auto path = owner.at(model.runs[r].first_occurrence - model.first_occurrence);
            if (placements[path].reason != PlacementReason::Placed && lengths[path] < limit)
                hits[path].push_back({thread, false, hit.span->start + hit.span->length / 2,
                                      static_cast<long double>(hit.span->length)});
        }
    }
    std::unordered_map<uint32_t, LeafLocation> result;
    for (auto& [path, votes] : hits) {
        std::sort(votes.begin(), votes.end(), [](const auto& a, const auto& b) { return a.thread < b.thread; });
        long double best = 0;
        for (size_t begin = 0; begin < votes.size();) {
            size_t end = begin;
            long double bp = 0;
            while (end < votes.size() && votes[end].thread == votes[begin].thread) bp += votes[end++].weight;
            if (bp > best) {
                best = bp;
                result[path] = {votes[begin].thread, weightedAnchorPosition(std::span(votes).subspan(begin, end-begin), bp)};
            }
            begin = end;
        }
    }
    return result;
}

size_t placeFromLeafFlanks(const std::vector<SkeletonThread>& threads, const NodeModel& model,
        const AncestralSequenceAssembly& assembly, const std::vector<uint32_t>& owner,
        const std::vector<bool>& direct_conflict, std::vector<SkeletonPlacement>& placements,
        ShortVotes& weak, const std::vector<uint64_t>& lengths, uint64_t limit) {
    auto singleCopy = [&](const LeafOccurrence& hit) -> const NodeRun* {
        if (hit.run_id >= model.run_index_by_id.size()) return nullptr;
        const auto run = model.run_index_by_id[hit.run_id];
        if (run == kMissingDenseIndex || model.runs[run].occurrence_count != 1) return nullptr;
        return &model.runs[run];
    };
    std::vector<std::vector<SkeletonVote>> votes(placements.size());
    for (const auto& thread : threads) {
        // Consecutive placed hits delimit a gap. Revisit its interior once
        // when the right flank is known, without allocating a per-hit index.
        std::optional<LeafFlank> left;
        size_t begin = 0;
        auto voteGap = [&](size_t end, const std::optional<LeafFlank>& right) {
            if (begin == end || (!left && !right)) return;
            const auto& flank = left ? *left : *right;
            uint64_t skel_distance = 0;
            if (left && right) {
                skel_distance = std::max(left->position, right->position) - std::min(left->position, right->position);
                if (left->thread != right->thread || left->reverse != right->reverse || skel_distance > 1000000) return;
            }
            for (size_t i = begin; i < end; ++i) {
                const auto& hit = thread.hits[i];
                const auto* run = singleCopy(hit);
                if (!run) continue;
                const auto occ = run->first_occurrence;
                const auto dst = owner.at(occ - model.first_occurrence);
                if (direct_conflict[dst]) continue;
                const auto leaf_pos = hit.span->start + hit.span->length / 2;
                uint64_t position = flank.position;
                if (left && right) {
                    if (leaf_pos < left->leaf_position || leaf_pos > right->leaf_position) continue;
                    const auto dl = leaf_pos - left->leaf_position;
                    const auto dr = right->leaf_position - leaf_pos;
                    if (dl > 1000000 || dr > 1000000 || (dl + dr == 0 && skel_distance != 0)) continue;
                    const auto offset = dl + dr == 0 ? 0 : skel_distance * dl / (dl + dr);
                    position = left->position <= right->position ? left->position + offset : left->position - offset;
                } else {
                    const auto distance = std::max(leaf_pos, flank.leaf_position) - std::min(leaf_pos, flank.leaf_position);
                    if (distance > 100000) continue;
                }
                const bool relative = hit.forward_to_canonical != assembly.forward_by_occurrence.at(occ);
                votes[dst].push_back({flank.thread, relative != flank.reverse, position,
                                      static_cast<long double>(hit.span->length)});
            }
        };
        for (size_t i = 0; i < thread.hits.size(); ++i) {
            const auto& hit = thread.hits[i];
            const auto* run = singleCopy(hit);
            if (!run) continue;
            const auto occ = run->first_occurrence;
            const auto& placed = placements[owner.at(occ - model.first_occurrence)];
            if (placed.reason != PlacementReason::Placed) continue;
            const bool relative = hit.forward_to_canonical != assembly.forward_by_occurrence.at(occ);
            const LeafFlank right{placed.thread, placed.position, hit.span->start + hit.span->length / 2,
                                  relative != placed.reverse};
            voteGap(i, right);
            left = right;
            begin = i + 1;
        }
        voteGap(thread.hits.size(), std::nullopt);
    }
    size_t placed = 0;
    for (size_t i = 0; i < votes.size(); ++i) {
        if (votes[i].empty()) continue;
        const auto candidate = locatePath(votes[i], true);
        if (lengths[i] < limit && candidate.reason != PlacementReason::Placed && !weak.contains(i))
            weak.emplace(i, locatePath(votes[i], false, true));
        if (candidate.reason == PlacementReason::Placed) {
            placements[i] = candidate;
            ++placed;
        } else if (placements[i].reason == PlacementReason::NoEvidence) {
            placements[i] = candidate;
        }
    }
    return placed;
}

void scaffoldOnSkeletons(AncestralSequenceAssembly& assembly, const NodeModel& model,
        const SkeletonIndex& index, const std::vector<EdgeSupport>& edges,
        uint32_t gap, ExportStats* stats, const ExportConfig& config) {
    const char* setting = std::getenv("RAMAX_HAL_MERGE_SHORT_UNPLACED");
    const bool merge = config.merge_short_unplaced && (!setting || std::string_view(setting) != "0") && !index.anchors.empty();
    const uint64_t limit = merge ? config.unplaced_short_max_bp : 0;
    SkeletonCuts cuts;
    auto paths = splitSkeletonPaths(std::move(assembly.sequences), model, index, assembly, cuts);
    const auto cut_count = cuts.direct + cuts.indirect;
    if (stats) {
        if (stats->direct_join_count < cuts.direct || stats->indirect_join_count < cuts.indirect ||
            stats->supported_join_count < cut_count || stats->scaffold_gap_bases < cuts.gap_bases)
            throw std::logic_error("Invalid skeleton cut accounting");
        stats->direct_join_count -= cuts.direct;
        stats->indirect_join_count -= cuts.indirect;
        stats->supported_join_count -= cut_count;
        stats->scaffold_gap_bases -= cuts.gap_bases;
        stats->reference_interval_count += cut_count;
    }
    assembly.sequences.clear();
    if (paths.size() >= kMissingDenseIndex) throw std::overflow_error("Too many skeleton paths");
    const auto terminals = confirmedTerminalSides(model);
    auto terminalAt = [&](const AncestralSequencePath& path, bool left) {
        const auto id = left ? path.path.front() : path.path.back();
        return isTerminalSide(terminals, id, left == assembly.forward_by_occurrence.at(id));
    };
    std::vector<SkeletonPlacement> placements(paths.size());
    std::vector<uint64_t> lengths(paths.size());
    std::vector<bool> direct_conflict(paths.size());
    size_t direct = 0;
    std::array<size_t, 4> hops{};
    size_t leaf_flank = 0, short_weak = 0;
    std::unordered_map<uint32_t, LeafLocation> locations;
    ShortVotes weak;
    if (!index.anchors.empty()) {
        std::vector<uint32_t> owner(model.occurrences.size());
        std::vector<SkeletonVote> votes;
        for (uint32_t i = 0; i < paths.size(); ++i) {
            votes.clear();
            for (const auto& join : paths[i].joins) lengths[i] += join.gap_length;
            for (auto id : paths[i].path) {
                owner.at(id - model.first_occurrence) = i;
                const auto run = modelOccurrence(model, id).run_index;
                lengths[i] += model.runs[run].dna_length;
                if (const auto vote = uniqueSkeletonVote(model, index, assembly, id)) votes.push_back(*vote);
            }
            placements[i] = locatePath(votes, false);
            if (placements[i].reason == PlacementReason::Placed) ++direct;
            else if (!votes.empty()) {
                direct_conflict[i] = true;
                if (lengths[i] < limit) weak.emplace(i, locatePath(votes, false, true));
            }
        }
        // Synchronous propagation. Endpoints of an insertion may touch the
        // interior of an anchored path. Direct chimeric evidence is binding.
        for (auto& newly_placed : hops) {
            std::vector<std::vector<SkeletonVote>> neighbors(paths.size());
            for (const auto& e : edges) {
                if (!(e.weighted_support > 0)) continue;
                const uint32_t a = owner.at(e.from - model.first_occurrence);
                const uint32_t b = owner.at(e.to - model.first_occurrence);
                const bool a_known = placements[a].reason == PlacementReason::Placed;
                const bool b_known = placements[b].reason == PlacementReason::Placed;
                if (a_known == b_known) continue;
                const uint32_t dst = a_known ? b : a;
                if (direct_conflict[dst]) continue;
                const bool from_left = !e.from_forward_to_canonical, to_left = e.to_forward_to_canonical;
                if (isTerminalSide(terminals, e.from, from_left) || isTerminalSide(terminals, e.to, to_left)) continue;
                const bool fa = assembly.forward_by_occurrence.at(e.from);
                const bool fb = assembly.forward_by_occurrence.at(e.to);
                const bool path_left = a_known ? to_left == fb : from_left == fa;
                const auto end_id = path_left ? paths[dst].path.front() : paths[dst].path.back();
                if (end_id != (a_known ? e.to : e.from)) continue;
                const auto& src = placements[a_known ? a : b];
                const bool flip = (fa != e.from_forward_to_canonical) != (fb != e.to_forward_to_canonical);
                neighbors[dst].push_back({src.thread, src.reverse != flip, src.position, e.weighted_support});
            }
            for (size_t i = 0; i < paths.size(); ++i) {
                if (placements[i].reason == PlacementReason::Placed || direct_conflict[i]) continue;
                placements[i] = locatePath(neighbors[i], true);
                if (placements[i].reason == PlacementReason::Placed) ++newly_placed;
                else if (lengths[i] < limit && !neighbors[i].empty())
                    weak[i] = locatePath(neighbors[i], false, true);
            }
            if (newly_placed == 0) break;
        }
        leaf_flank = placeFromLeafFlanks(index.threads, model, assembly, owner, direct_conflict, placements, weak, lengths, limit);
        for (const auto& [path, candidate] : weak) {
            if (placements[path].reason != PlacementReason::Placed && candidate.reason == PlacementReason::Placed) {
                placements[path] = candidate;
                ++short_weak;
            }
        }
        if (limit) locations = shortLeafLocations(index, model, owner, placements, lengths, limit);
    }

    std::vector<uint32_t> ordered, short_paths;
    size_t isolated = 0, direct_thread = 0, direct_strand = 0;
    size_t neighbor_thread = 0, neighbor_strand = 0, wide = 0;
    uint64_t isolated_bp = 0, direct_conflict_bp = 0, neighbor_conflict_bp = 0;
    for (uint32_t i = 0; i < paths.size(); ++i) {
        switch (placements[i].reason) {
        case PlacementReason::Placed: ordered.push_back(i); continue;
        case PlacementReason::NoEvidence: ++isolated; break;
        case PlacementReason::ThreadConflict: ++(direct_conflict[i] ? direct_thread : neighbor_thread); break;
        case PlacementReason::StrandConflict: ++(direct_conflict[i] ? direct_strand : neighbor_strand); break;
        case PlacementReason::WideNeighborhood: ++wide; break;
        }
        if (placements[i].reason == PlacementReason::NoEvidence) isolated_bp += lengths[i];
        else if (direct_conflict[i]) direct_conflict_bp += lengths[i];
        else neighbor_conflict_bp += lengths[i];
        if (lengths[i] < limit && lengths[i] <= config.unplaced_bin_cap_bp) short_paths.push_back(i);
        else assembly.sequences.push_back(std::move(paths[i]));
    }
    const size_t unplaced_long = assembly.sequences.size();
    const size_t unplaced = unplaced_long + short_paths.size();
    auto locationKey = [&](uint32_t i) {
        const auto it = locations.find(i);
        const auto loc = it == locations.end() ? LeafLocation{} : it->second;
        return std::tuple{loc.thread, loc.position, i};
    };
    std::sort(short_paths.begin(), short_paths.end(), [&](auto a, auto b) { return locationKey(a) < locationKey(b); });
    std::sort(ordered.begin(), ordered.end(), [&](uint32_t a, uint32_t b) {
        const auto& x = placements[a];
        const auto& y = placements[b];
        if (x.thread != y.thread) return x.thread < y.thread;
        if (x.position != y.position) return x.position < y.position;
        if (lengths[a] != lengths[b]) return lengths[a] > lengths[b];
        return a < b;
    });
    size_t joins = 0, groups = 0, terminal_breaks = 0;
    auto appendPath = [&](const AncestralSequencePath& path) {
        auto& last = assembly.sequences.back();
        last.joins.push_back({ReferenceJoinKind::SCAFFOLD, gap, 0});
        last.joins.insert(last.joins.end(), path.joins.begin(), path.joins.end());
        last.path.insert(last.path.end(), path.path.begin(), path.path.end());
        ++joins;
    };
    size_t bins = 0;
    uint64_t bin_bp = 0;
    for (auto i : short_paths) {
        auto& path = paths[i];
        const auto remaining = config.unplaced_bin_cap_bp - bin_bp;
        if (bins && gap <= remaining && lengths[i] <= remaining - gap &&
            !terminalAt(assembly.sequences.back(), false) && !terminalAt(path, true)) {
            appendPath(path);
            bin_bp += gap + lengths[i];
        } else {
            assembly.sequences.push_back(std::move(path));
            bin_bp = lengths[i];
            ++bins;
        }
    }
    uint32_t last_thread = kMissingDenseIndex;
    for (auto i : ordered) {
        auto& path = paths[i];
        const auto& p = placements[i];
        if (p.reverse) {
            std::reverse(path.path.begin(), path.path.end());
            std::reverse(path.joins.begin(), path.joins.end());
            for (auto id : path.path) {
                auto& forward = assembly.forward_by_occurrence.at(id);
                forward = !forward;
            }
        }
        const bool same = p.thread == last_thread;
        if (same && !terminalAt(assembly.sequences.back(), false) && !terminalAt(path, true)) {
            appendPath(path);
        } else {
            if (same) ++terminal_breaks;
            else ++groups;
            assembly.sequences.push_back(std::move(path));
        }
        last_thread = p.thread;
    }
    if (stats) {
        stats->reference_interval_count -= joins;
        stats->scaffold_join_count += joins;
        stats->scaffold_gap_bases += uint64_t(joins) * gap;
    }
    spdlog::info("HAL skeleton node={} skeletons={} anchored_paths={} unanchored_paths={} sequences={} scaffold_joins={} "
        "direct_paths={} hop1={} hop2={} occupied_threads={} terminal_breaks={} no_neighbor={} direct_thread_conflict={} "
        "direct_strand_conflict={} neighbor_thread_conflict={} neighbor_strand_conflict={} neighbor_wide={} "
        "hop3={} hop4={} indirect_cuts={} direct_cuts={} pass0a_cuts={} pass0b_cuts={} cut_gap_bp={} "
        "no_neighbor_bp={} direct_conflict_bp={} neighbor_conflict_bp={} leaf_flank={} short_weak={} unplaced_binned={} unplaced_bins={} unplaced_long={}",
        model.genome_name, index.elected, ordered.size(), unplaced, assembly.sequences.size(), joins,
        direct, hops[0], hops[1], groups, terminal_breaks, isolated, direct_thread, direct_strand,
        neighbor_thread, neighbor_strand, wide, hops[2], hops[3], cuts.indirect, cuts.direct,
        cuts.jump_cuts, cut_count - cuts.jump_cuts, cuts.gap_bases, isolated_bp, direct_conflict_bp, neighbor_conflict_bp, leaf_flank, short_weak, short_paths.size(), bins, unplaced_long);
}


using CopyEnd = std::pair<OccurrenceId, OccurrenceEndSide>;
using CopyNeighbor = std::tuple<uint8_t, uint64_t, uint8_t>;

CopyEnd copyEnd(const OrientedOccurrence& occurrence, bool left) {
    return {occurrence.occurrence_id,
            left == occurrence.forward ? OccurrenceEndSide::LEFT : OccurrenceEndSide::RIGHT};
}

// The v1.1 copy reconciler uses flanking run identities, including flanks at
// path-cover boundaries. Preserve those legacy tokens for copy inference only.
// No sequence, physical join, or adjacency vote is generated here.
std::map<CopyEnd, CopyNeighbor> copyBoundaryNeighbors(const NodeModel& child) {
    std::set<CopyEnd> terminals;
    for (const auto& term : child.terminal_ends) {
        if (term.supporting_lineages.size() >= 2) terminals.emplace(term.end.occurrence_id, term.end.side);
    }
    std::vector<std::pair<CopyEnd, CopyEnd>> free, single;
    for (const auto& sequence : child.sequences) {
        size_t begin = 0;
        for (size_t i = 0; i < sequence.path.size(); ++i) {
            if (i < sequence.joins.size() && sequence.joins[i].kind != ReferenceJoinKind::SCAFFOLD) continue;
            auto left = copyEnd(sequence.path[begin], true);
            auto right = copyEnd(sequence.path[i], false);
            bool a = terminals.contains(left), b = terminals.contains(right);
            if (a != b) single.emplace_back(a ? left : right, a ? right : left);
            else if (!a) free.emplace_back(std::min(left, right), std::max(left, right));
            begin = i + 1;
        }
    }
    std::sort(free.begin(), free.end());
    std::sort(single.begin(), single.end());
    std::map<CopyEnd, CopyNeighbor> neighbors;
    auto token = [&](CopyEnd end) -> CopyNeighbor {
        return {1, child.runs.at(modelOccurrence(child, end.first).run_index).run_id,
                static_cast<uint8_t>(end.second)};
    };
    auto link = [&](CopyEnd a, CopyEnd b) {
        neighbors.emplace(a, token(b));
        neighbors.emplace(b, token(a));
    };
    std::optional<CopyEnd> previous;
    if (!single.empty()) previous = single.front().second;
    for (const auto& [left, right] : free) {
        if (previous) link(*previous, left);
        previous = right;
    }
    if (single.size() >= 2) link(*previous, single[1].second);
    for (size_t i = 2; i + 1 < single.size(); i += 2) link(single[i].second, single[i+1].second);
    return neighbors;
}


NodeModel buildNodeModel(
    int node_id,
    const TreeMeta& tree,
    const std::vector<ColumnRun>& runs,
    const FlatPresenceStorage& run_presence,
    std::unordered_map<int, NodeModel> prior_models,
    const std::unordered_map<std::string, std::vector<LeafOccurrence>>& leaf_paths,
    const LeafThreads& threads,
    const ExportConfig& config,
    OccurrenceId* next_occurrence_id,
    ExportStats* stats,
    NodeModelBuildTimings* timings_out) {

    NodeModel model;
    model.genome_name = tree.nodes[node_id].name;
    using Clock = std::chrono::steady_clock;

    if (next_occurrence_id == nullptr || *next_occurrence_id == 0) {
        throw std::invalid_argument(
            "HAL ancestor occurrence allocator is not initialized");
    }
    auto candidate_filter_begin = Clock::now();
    std::vector<uint64_t> candidate_runs;
    candidate_runs.reserve(runs.size());
    for (const auto& run : runs) {
        if (run_presence.contains(
                run.presence_offset,
                static_cast<size_t>(node_id))) {
            candidate_runs.push_back(run.run_id);
        }
    }
    if (candidate_runs.empty()) {
        return model;
    }
    if (candidate_runs.size() >
        static_cast<size_t>(
            std::numeric_limits<uint32_t>::max())) {
        throw std::overflow_error(
            "Too many HAL runs in one ancestor model");
    }
    model.first_occurrence = *next_occurrence_id;
    model.run_index_by_id.assign(
        runs.size() + 1,
        kMissingDenseIndex);
    model.runs.reserve(candidate_runs.size());

    if (!buildSingleCopyMappings(tree, node_id, candidate_runs, prior_models, leaf_paths, model)) {
        using ContextToken = CopyNeighbor;
        using ContextSignature =
            std::pair<ContextToken, ContextToken>;
        struct ContextOccurrence {
            uint64_t run_id = 0;
            uint32_t copy_index = 0;
            bool forward = true;
        };
        struct ContextRecord {
            int child_id = -1;
            uint64_t run_id = 0;
            uint32_t copy_index = 0;
            ContextSignature signature;
        };

        std::vector<ContextRecord> contexts;
        auto add_context_path =
            [&](int child_id,
                const std::vector<ContextOccurrence>& path,
                ContextToken before = {}, ContextToken after = {}) {
                for (size_t index = 0;
                     index < path.size();
                     ++index) {
                    const auto& occurrence = path[index];
                    auto context_for_side =
                        [&](OccurrenceEndSide side) {
                            const bool neighbor_before =
                                side == OccurrenceEndSide::LEFT
                                    ? occurrence.forward
                                    : !occurrence.forward;
                            const bool has_neighbor =
                                neighbor_before
                                    ? index != 0
                                    : index + 1 < path.size();
                            if (!has_neighbor) {
                                return neighbor_before ? before : after;
                            }
                            const auto& neighbor =
                                path[neighbor_before
                                         ? index - 1
                                         : index + 1];
                            const auto neighbor_side =
                                neighbor_before
                                    ? (neighbor.forward
                                           ? OccurrenceEndSide::RIGHT
                                           : OccurrenceEndSide::LEFT)
                                    : (neighbor.forward
                                           ? OccurrenceEndSide::LEFT
                                           : OccurrenceEndSide::RIGHT);
                            return ContextToken{
                                1,
                                neighbor.run_id,
                                static_cast<uint8_t>(
                                    neighbor_side)};
                        };
                    contexts.push_back(
                        ContextRecord{
                            child_id,
                            occurrence.run_id,
                            occurrence.copy_index,
                            ContextSignature{
                                context_for_side(
                                    OccurrenceEndSide::LEFT),
                                context_for_side(
                                    OccurrenceEndSide::RIGHT)}});
                }
            };

        for (int child_id :
             tree.nodes[static_cast<size_t>(node_id)].children) {
            if (tree.nodes[static_cast<size_t>(child_id)].is_leaf) {
                const auto& child_name =
                    tree.nodes[static_cast<size_t>(child_id)].name;
                const auto path_it =
                    leaf_paths.find(child_name);
                if (path_it == leaf_paths.end()) {
                    continue;
                }
                std::vector<ContextOccurrence> path;
                std::string_view sequence_name;
                for (const auto& occurrence :
                     path_it->second) {
                    const std::string& current_sequence =
                        spanIdentity(
                            *occurrence.span,
                            occurrence.span
                                ->hal_sequence_name);
                    if (!sequence_name.empty() &&
                        current_sequence !=
                            sequence_name) {
                        add_context_path(
                            child_id,
                            path);
                        path.clear();
                    }
                    sequence_name = current_sequence;
                    path.push_back(ContextOccurrence{
                        occurrence.run_id,
                        occurrence.copy_index,
                        occurrence.forward_to_canonical});
                }
                add_context_path(child_id, path);
            } else {
                const auto child_model_it =
                    prior_models.find(child_id);
                if (child_model_it == prior_models.end()) {
                    continue;
                }
                const auto& child = child_model_it->second;
                const auto flanks = copyBoundaryNeighbors(child);
                auto flank = [&](CopyEnd end) {
                    auto it = flanks.find(end);
                    return it == flanks.end() ? ContextToken{} : it->second;
                };
                for (const auto& sequence : child.sequences) {
                    std::vector<ContextOccurrence> path;
                    ContextToken before{};
                    for (size_t i = 0; i < sequence.path.size(); ++i) {
                        const auto& occurrence = sequence.path[i];
                        if (path.empty()) before = flank(copyEnd(occurrence, true));
                        path.push_back({occurrence.run_id, occurrence.copy_index, occurrence.forward});
                        if (i == sequence.joins.size() || sequence.joins[i].kind == ReferenceJoinKind::SCAFFOLD) {
                            add_context_path(child_id, path, before, flank(copyEnd(occurrence, false)));
                            path.clear();
                        }
                    }
                }
            }
        }
        std::sort(
            contexts.begin(),
            contexts.end(),
            [](const ContextRecord& lhs,
               const ContextRecord& rhs) {
                return std::tie(
                           lhs.run_id,
                           lhs.child_id,
                           lhs.copy_index,
                           lhs.signature) <
                       std::tie(
                           rhs.run_id,
                           rhs.child_id,
                           rhs.copy_index,
                           rhs.signature);
            });
        for (size_t index = 1;
             index < contexts.size();
             ++index) {
            if (contexts[index - 1].child_id ==
                    contexts[index].child_id &&
                contexts[index - 1].run_id ==
                    contexts[index].run_id &&
                contexts[index - 1].copy_index ==
                    contexts[index].copy_index &&
                contexts[index - 1].signature !=
                    contexts[index].signature) {
                throw std::runtime_error(
                    "HAL child occurrence has inconsistent bilateral context");
            }
        }
        contexts.erase(
            std::unique(
                contexts.begin(),
                contexts.end(),
                [](const ContextRecord& lhs,
                   const ContextRecord& rhs) {
                    return lhs.child_id == rhs.child_id &&
                           lhs.run_id == rhs.run_id &&
                           lhs.copy_index == rhs.copy_index;
                }),
            contexts.end());

        model.parent_copy_by_child_run.reserve(
            tree.nodes[node_id].children.size());
        for (int child_id :
             tree.nodes[node_id].children) {
            model.parent_copy_by_child_run.push_back(
                ChildCopyTable{child_id, {}, {}, {}});
        }
        std::sort(
            model.parent_copy_by_child_run.begin(),
            model.parent_copy_by_child_run.end(),
            [](const ChildCopyTable& lhs,
               const ChildCopyTable& rhs) {
                return lhs.child_id < rhs.child_id;
            });

        std::vector<size_t> planned_run_records(
            model.parent_copy_by_child_run.size(),
            0);
        std::vector<size_t> planned_copy_values(
            model.parent_copy_by_child_run.size(),
            0);
        for (size_t begin = 0;
             begin < contexts.size();) {
            size_t end = begin + 1;
            while (end < contexts.size() &&
                   contexts[end].run_id ==
                       contexts[begin].run_id &&
                   contexts[end].child_id ==
                       contexts[begin].child_id) {
                ++end;
            }
            const auto table_it =
                std::lower_bound(
                    model.parent_copy_by_child_run.begin(),
                    model.parent_copy_by_child_run.end(),
                    contexts[begin].child_id,
                    [](const ChildCopyTable& table,
                       int child_id) {
                        return table.child_id <
                               child_id;
                    });
            if (table_it ==
                    model.parent_copy_by_child_run.end() ||
                table_it->child_id !=
                    contexts[begin].child_id) {
                throw std::logic_error(
                    "HAL context references a non-child lineage");
            }
            const size_t table_index =
                static_cast<size_t>(
                    table_it -
                    model.parent_copy_by_child_run.begin());
            ++planned_run_records[table_index];
            const uint64_t value_count =
                static_cast<uint64_t>(
                    contexts[end - 1].copy_index) +
                1;
            if (value_count >
                    std::numeric_limits<uint32_t>::max() ||
                planned_copy_values[table_index] >
                    std::numeric_limits<uint32_t>::max() -
                        value_count) {
                throw std::overflow_error(
                    "HAL child copy mapping exceeds dense index range");
            }
            planned_copy_values[table_index] +=
                static_cast<size_t>(value_count);
            begin = end;
        }
        for (size_t index = 0;
             index <
                 model.parent_copy_by_child_run.size();
             ++index) {
            model.parent_copy_by_child_run[index]
                .runs.reserve(
                    planned_run_records[index]);
            model.parent_copy_by_child_run[index]
                .values.reserve(
                    planned_copy_values[index]);
        }


        size_t context_index = 0;
        for (uint64_t run_id : candidate_runs) {
            using CopiesByChild =
                std::map<int, std::vector<uint32_t>>;
            std::map<ContextSignature, CopiesByChild>
                copies_by_signature;
            std::map<int, uint32_t> value_offsets;
            while (context_index < contexts.size() &&
                   contexts[context_index].run_id <
                       run_id) {
                ++context_index;
            }
            size_t run_context_end = context_index;
            while (run_context_end < contexts.size() &&
                   contexts[run_context_end].run_id ==
                       run_id) {
                ++run_context_end;
            }
            // Each supported ancestral copy consumes at least two distinct
            // child contexts. With fewer than four, every mapping is copy 0.
            const bool may_have_multiple_copies = run_context_end - context_index >= 4;
            size_t child_context_begin =
                context_index;
            while (child_context_begin <
                   run_context_end) {
                const int child_id =
                    contexts[child_context_begin]
                        .child_id;
                size_t child_context_end =
                    child_context_begin;
                while (child_context_end <
                           run_context_end &&
                       contexts[child_context_end]
                               .child_id ==
                           child_id) {
                    const auto& context =
                        contexts[child_context_end];
                    if (may_have_multiple_copies) {
                        copies_by_signature[context.signature][child_id].push_back(context.copy_index);
                    }
                    ++child_context_end;
                }
                auto* table =
                    findChildCopies(
                        model.parent_copy_by_child_run,
                        child_id);
                const uint64_t value_count =
                    static_cast<uint64_t>(
                        contexts[
                            child_context_end - 1]
                            .copy_index) +
                    1;
                if (value_count >
                        std::numeric_limits<uint32_t>::max() ||
                    table->values.size() >
                        std::numeric_limits<uint32_t>::max() -
                            value_count) {
                    throw std::overflow_error(
                        "HAL child copy mapping exceeds dense index range");
                }
                const uint32_t offset =
                    static_cast<uint32_t>(
                        table->values.size());
                if (may_have_multiple_copies) {
                    value_offsets.emplace(child_id, offset);
                }
                table->runs.push_back(
                    ChildRunCopies{
                        run_id,
                        offset,
                        static_cast<uint32_t>(
                            value_count)});
                table->values.resize(
                    table->values.size() +
                        static_cast<size_t>(
                            value_count),
                    0);
                child_context_begin =
                    child_context_end;
            }
            context_index = run_context_end;

            uint32_t ancestor_copy_count = 0;
            for (auto& [signature, copies_by_child] :
                 copies_by_signature) {
                (void)signature;
                std::vector<size_t> child_counts;
                child_counts.reserve(copies_by_child.size());
                for (auto& [child_id, copies] :
                     copies_by_child) {
                    (void)child_id;
                    std::sort(copies.begin(), copies.end());
                    child_counts.push_back(copies.size());
                }
                if (child_counts.size() < 2) {
                    continue;
                }
                std::sort(
                    child_counts.begin(),
                    child_counts.end(),
                    std::greater<>());
                const size_t shared_copy_count =
                    child_counts[1];
                if (shared_copy_count >
                    std::numeric_limits<uint32_t>::max() -
                        ancestor_copy_count) {
                    throw std::overflow_error(
                        "HAL reconciled ancestor copy count overflow");
                }
                for (size_t shared_index = 0;
                     shared_index < shared_copy_count;
                     ++shared_index) {
                    const uint32_t parent_copy_index =
                        ancestor_copy_count++;
                    for (const auto& [child_id, copies] :
                         copies_by_child) {
                        if (shared_index >= copies.size()) {
                            continue;
                        }
                        auto* table =
                            findChildCopies(
                                model.parent_copy_by_child_run,
                                child_id);
                        table->values[
                            value_offsets.at(child_id) +
                            copies[shared_index]] =
                            parent_copy_index;
                    }
                }
            }
            ancestor_copy_count =
                std::max<uint32_t>(
                    1,
                    ancestor_copy_count);
            const uint32_t run_index =
                static_cast<uint32_t>(
                    model.runs.size());
            if (run_id >= model.run_index_by_id.size()) {
                throw std::runtime_error(
                    "HAL normalized run id is outside the dense run domain");
            }
            model.run_index_by_id[
                static_cast<size_t>(run_id)] =
                run_index;
            model.runs.push_back(
                NodeRun{
                    run_id,
                    0,
                    ancestor_copy_count,
                    {}});
        }
    }

    for (auto& table : model.parent_copy_by_child_run) {
        table.indexDenseRuns();
    }
    size_t total_occurrence_count = 0;
    for (const auto& run : model.runs) {
        if (total_occurrence_count >
            model.occurrences.max_size() -
                run.occurrence_count) {
            throw std::overflow_error(
                "HAL ancestor occurrence storage overflow");
        }
        total_occurrence_count +=
            run.occurrence_count;
    }
    if (total_occurrence_count >
        std::numeric_limits<OccurrenceId>::max() -
            *next_occurrence_id) {
        throw std::overflow_error(
            "HAL ancestor occurrence id overflow");
    }
    model.occurrences.reserve(
        total_occurrence_count);
    for (uint32_t run_index = 0;
         run_index < model.runs.size();
         ++run_index) {
        NodeRun& run = model.runs[run_index];
        run.first_occurrence =
            *next_occurrence_id;
        for (uint32_t copy_index = 0;
             copy_index < run.occurrence_count;
             ++copy_index) {
            ModelOccurrence occurrence;
            occurrence.run_index = run_index;
            occurrence.copy_index = copy_index;
            model.occurrences.push_back(
                occurrence);
            ++*next_occurrence_id;
        }
    }

    uint64_t candidate_filter_ms = static_cast<uint64_t>(
        std::chrono::duration_cast<std::chrono::milliseconds>(
            Clock::now() - candidate_filter_begin)
            .count());
    spdlog::info(
        "HAL export ancestor {} prepared {} runs and {} occurrences "
        "in {} ms",
        model.genome_name,
        candidate_runs.size(),
        model.occurrences.size(),
        candidate_filter_ms);
    std::vector<uint64_t>{}.swap(candidate_runs);

    if (stats != nullptr) {
        stats->ancestor_occurrence_count +=
            model.occurrences.size();
    }

    struct ChildBuildInput {
        int child_id = -1;
        double weight = 0.0;
        bool is_leaf = false;
        std::string_view leaf_name;
        const NodeModel* internal_model = nullptr;
    };
    std::vector<ChildBuildInput> child_inputs;
    child_inputs.reserve(tree.nodes[node_id].children.size());
    for (int child_id : tree.nodes[node_id].children) {
        const double branch =
            std::max(
                1e-6,
                tree.nodes[child_id]
                    .branch_length_to_parent);
        const double weight = 1.0 / branch;
        if (tree.nodes[child_id].is_leaf) {
            child_inputs.push_back(
                ChildBuildInput{
                    child_id,
                    weight,
                    true,
                    tree.nodes[child_id].name,
                    nullptr});
            continue;
        }
        auto child_model_it =
            prior_models.find(child_id);
        if (child_model_it != prior_models.end()) {
            child_inputs.push_back(
                ChildBuildInput{
                    child_id,
                    weight,
                    false,
                    {},
                    &child_model_it->second});
        }
    }
    // The public bucket selector emits donors in ascending bucket ID order.
    std::sort(child_inputs.begin(), child_inputs.end(),
              [](const ChildBuildInput& lhs, const ChildBuildInput& rhs) {
                  return lhs.child_id < rhs.child_id;
              });

    auto run_dna_begin = Clock::now();
    size_t total_dna = 0;
    for (auto& model_run : model.runs) {
        const auto& run = columnRunById(runs, model_run.run_id);
        const auto length = run.col_end - run.col_beg;
        if (length > model.run_dna.max_size() - total_dna)
            throw std::length_error("HAL ancestor consensus exceeds addressable storage");
        model_run.dna_offset = total_dna;
        model_run.dna_length = length;
        total_dna += length;
    }
    model.run_dna.resize(total_dna);
    std::optional<BinaryConsensusTable> consensus_table;
    if (child_inputs.size() == 2) {
        consensus_table.emplace(child_inputs[0].weight, child_inputs[1].weight,
                                config.consensus_threshold);
    }
    std::exception_ptr consensus_failure;
    std::mutex consensus_failure_mutex;
    const int consensus_threads = static_cast<int>(std::min<size_t>(
        std::max(1, config.parallel_threads),
        std::max<size_t>(1, model.runs.size())));
#pragma omp parallel num_threads(consensus_threads)
    {
        // Each external leaf view carries a shared cache pin through the
        // consensus call. Internal-child DNA remains borrowed from its model.
        std::vector<
            std::pair<RunStorage::DnaView, double>>
            donors;
#pragma omp for schedule(dynamic, 16)
        for (int64_t run_index = 0;
             run_index < static_cast<int64_t>(model.runs.size()); ++run_index) {
            try {
                donors.clear();
                donors.reserve(child_inputs.size());
                auto& model_run = model.runs[static_cast<size_t>(run_index)];
                const auto& run = columnRunById(runs, model_run.run_id);
                for (const auto& child : child_inputs) {
                    if (!run_presence.contains(
                            run.presence_offset,
                            static_cast<size_t>(
                                child.child_id))) {
                        continue;
                    }
                    ConsensusDonorView best{{}, child.weight, !child.is_leaf};
                    RunStorage::DnaView best_leaf_pin;
                    if (child.is_leaf) {
                        for (const auto& span :
                             run.leaf_spans) {
                            if (spanIdentity(
                                    span,
                                    span.leaf_name) !=
                                child.leaf_name) {
                                continue;
                            }
                            const auto dna =
                                spanDNA(span);
                            if (dna.empty()) {
                                continue;
                            }
                            const ConsensusDonorView donor{
                                dna,
                                child.weight,
                                false};
                            if (best.dna.empty() ||
                                preferConsensusDonor(donor, best)) {
                                best = donor;
                                best_leaf_pin = dna;
                            }
                        }
                    } else {
                        const NodeRun* child_run =
                            findNodeRun(*child.internal_model, model_run.run_id);
                        if (child_run != nullptr) {
                            best.dna = child.internal_model->runDNA(*child_run);
                        }
                    }
                    if (!best.dna.empty()) {
                        donors.emplace_back(
                            child.is_leaf
                                ? best_leaf_pin
                                : RunStorage::DnaView(best.dna),
                            best.weight);
                    }
                }
                if (donors.empty()) {
                    donors.reserve(
                        run.leaf_spans.size());
                    for (const auto& span :
                         run.leaf_spans) {
                        donors.emplace_back(
                            spanDNA(span),
                            1.0);
                    }
                }
                if (consensus_table && consensus_table->write(donors,
                        model.run_dna.data() + model_run.dna_offset, model_run.dna_length)) {
                    continue;
                }
                auto consensus = buildConsensusDNAImpl(
                    donors, model_run.dna_length, config.consensus_threshold);
                if (consensus.size() > model_run.dna_length) {
                    throw std::logic_error("HAL consensus exceeds its alignment column run");
                }
                std::copy(consensus.begin(), consensus.end(),
                    model.run_dna.begin() + model_run.dna_offset);
                model_run.dna_length = static_cast<uint32_t>(consensus.size());
            } catch (...) {
                std::lock_guard<std::mutex> lock(consensus_failure_mutex);
                if (!consensus_failure) {
                    consensus_failure = std::current_exception();
                }
            }
        }
    }
    if (consensus_failure) {
        std::rethrow_exception(
            consensus_failure);
    }
    std::vector<ChildBuildInput>{}.swap(
        child_inputs);
    uint64_t run_dna_ms = static_cast<uint64_t>(
        std::chrono::duration_cast<std::chrono::milliseconds>(
            Clock::now() - run_dna_begin)
            .count());
    spdlog::info(
        "HAL export ancestor {} reconstructed {} run sequences "
        "in {} ms",
        model.genome_name,
        model.runs.size(),
        run_dna_ms);

    uint64_t edge_collect_ms = 0;
    size_t edge_count = 0;
    Clock::time_point path_decompose_begin;
    AncestralSequenceAssembly assembly;
    const uint64_t old_direct = stats ? stats->direct_join_count : 0;
    const uint64_t old_indirect = stats ? stats->indirect_join_count : 0;
    {
    auto edge_collect_begin = Clock::now();
    auto edges = collectAdjacencySupport(
        node_id,
        tree,
        model,
        prior_models,
        leaf_paths,
        config,
        stats);
    edge_count = edges.size();
    edge_collect_ms = static_cast<uint64_t>(
        std::chrono::duration_cast<std::chrono::milliseconds>(
            Clock::now() - edge_collect_begin)
            .count());
    spdlog::info(
        "HAL export ancestor {} collected {} adjacency candidates "
        "in {} ms",
        model.genome_name,
        edge_count,
        edge_collect_ms);
    const auto occurrence_order_key_for =
        [&](uint64_t occurrence_id)
            -> std::optional<RunOrderKey> {
            if (occurrence_id <
                model.first_occurrence) {
                return std::nullopt;
            }
            const uint64_t index =
                occurrence_id -
                model.first_occurrence;
            if (index >= model.occurrences.size()) {
                return std::nullopt;
            }
            const auto& occurrence =
                model.occurrences[
                    static_cast<size_t>(index)];
            const uint64_t run_id =
                model.runs[
                    occurrence.run_index].run_id;
            const auto& run =
                columnRunById(runs, run_id);
            return RunOrderKey{
                run.block_id,
                run.col_beg};
        };
    path_decompose_begin = Clock::now();
    model.terminal_ends =
        buildTerminalEndSupport(
            node_id,
            tree,
            model,
            prior_models,
            leaf_paths,
            config);
    spdlog::info(
        "HAL export ancestor {} collected {} terminal-end candidates",
        model.genome_name,
        model.terminal_ends.size());
    // Child evidence has become owned IDs, weights and lineage vectors.
    // Release the consumed models before matching allocates its workspace.
    prior_models.clear();
    assembly =
        buildAncestralSequenceAssemblyImpl(
            OccurrenceIdView::dense(
                model.first_occurrence,
                model.occurrences.size()),
            edges,
            occurrence_order_key_for,
            model.terminal_ends,
            config.scaffold_gap_length,
            stats);
    spdlog::info(
        "HAL export ancestor {} decomposed {} occurrences into {} "
        "reference intervals",
        model.genome_name,
        model.occurrences.size(),
        assembly.sequences.size());
    const auto skeletons = threads.empty() ? SkeletonIndex{} : electSkeletons(node_id, tree, threads, model, config);
    scaffoldOnSkeletons(assembly, model, skeletons, edges, config.scaffold_gap_length, stats, config);
    }
    if (stats) spdlog::info("HAL path cover node={} direct={} indirect={}", model.genome_name,
        stats->direct_join_count - old_direct, stats->indirect_join_count - old_indirect);
    size_t supported_occurrence_count = 0;
    for (const auto& sequence : assembly.sequences) {
        supported_occurrence_count += sequence.path.size();
    }
    if (supported_occurrence_count != model.occurrences.size())
        throw std::logic_error("Missing assembled occurrence");
    if (assembly.sequences.size() <
        supported_occurrence_count) {
        spdlog::info(
            "HAL export assembled {} supported occurrences into {} reference intervals for {}",
            supported_occurrence_count,
            assembly.sequences.size(),
            model.genome_name);
    }
    uint64_t path_decompose_ms = static_cast<uint64_t>(
        std::chrono::duration_cast<std::chrono::milliseconds>(Clock::now() - path_decompose_begin).count());
    if (stats != nullptr && node_id == tree.root_id) {
        stats->root_sequence_count = assembly.sequences.size();
        stats->root_singleton_sequence_count = std::count_if(
            assembly.sequences.begin(),
            assembly.sequences.end(),
            [](const auto& sequence) {
                return sequence.path.size() == 1;
            });
    }
    const size_t candidate_occurrence_count =
        model.occurrences.size();

    auto sequence_materialize_begin = Clock::now();
    // Non-root scaffolds will be projected before their first emission.
    // Their paths, joins and placements suffice to build the parent.
    model.has_materialized_sequence_dna = node_id == tree.root_id;
    model.sequences.reserve(assembly.sequences.size());
    size_t scaffold_index = 0;
    for (const auto& assembled_sequence : assembly.sequences) {
        SequenceModel sequence;
        sequence.seq_name = formatScaffoldName(
            model.genome_name, scaffold_index++);
        if (assembled_sequence.path.empty() ||
            assembled_sequence.joins.size() + 1 !=
                assembled_sequence.path.size()) {
            throw std::runtime_error(
                "Reference interval has an invalid path/join layout");
        }
        const size_t occurrence_count =
            assembled_sequence.path.size();
        if (model.has_materialized_sequence_dna) {
            size_t dna_size = 0;
            const auto add_size = [&](size_t length) {
                if (length > sequence.dna.max_size() - dna_size) {
                    throw std::length_error("HAL scaffold exceeds addressable storage");
                }
                dna_size += length;
            };
            for (OccurrenceId id : assembled_sequence.path) {
                add_size(model.runs[modelOccurrence(model, id).run_index].dna_length);
            }
            for (const auto& join : assembled_sequence.joins) {
                add_size(join.gap_length);
            }
            sequence.dna.reserve(dna_size);
        }
        sequence.joins = assembled_sequence.joins;
        sequence.path.reserve(occurrence_count);
        const size_t nonzero_gap_count =
            static_cast<size_t>(std::count_if(
                assembled_sequence.joins.begin(),
                assembled_sequence.joins.end(),
                [](const ReferenceJoin& join) {
                    return join.gap_length != 0;
                }));
        sequence.gaps.reserve(nonzero_gap_count);
        uint64_t cursor = 0;
        for (size_t occurrence_index = 0;
             occurrence_index <
                 assembled_sequence.path.size();
             ++occurrence_index) {
            if (occurrence_index != 0) {
                const uint32_t gap_length =
                    assembled_sequence
                        .joins[occurrence_index - 1]
                        .gap_length;
                if (gap_length != 0) {
                    sequence.gaps.push_back(
                        SequenceGap{cursor, gap_length});
                    if (model.has_materialized_sequence_dna) sequence.dna.append(gap_length, 'N');
                    cursor += gap_length;
                }
            }
            const OccurrenceId occurrence_id =
                assembled_sequence.path[
                    occurrence_index];
                auto& model_occurrence =
                    modelOccurrence(model, occurrence_id);
                const NodeRun& node_run =
                    model.runs[
                        model_occurrence.run_index];
                const uint64_t run_id =
                    node_run.run_id;
                const bool forward =
                    assembly.forward_by_occurrence.at(
                        occurrence_id);
                if (model.has_materialized_sequence_dna) {
                    appendPlacedDNA(sequence.dna, model.runDNA(node_run), forward);
                }
                OrientedOccurrence occurrence{
                    occurrence_id,
                    run_id,
                    model_occurrence.copy_index,
                    forward};
                sequence.path.push_back(occurrence);
                if (model.sequences.size() >=
                    static_cast<size_t>(
                        kMissingDenseIndex)) {
                    throw std::overflow_error(
                        "Too many HAL sequences in one ancestor model");
                }
                if (model_occurrence.sequence_index != kMissingDenseIndex)
                    throw std::logic_error("Duplicate assembled occurrence");
                model_occurrence.sequence_index =
                    static_cast<uint32_t>(
                        model.sequences.size());
                model_occurrence.start = cursor;
                model_occurrence.length =
                    static_cast<uint32_t>(
                        node_run.dna_length);
                model_occurrence.forward = forward;
            cursor += node_run.dna_length;
        }
        model.sequences.push_back(std::move(sequence));
    }
    uint64_t sequence_materialize_ms = static_cast<uint64_t>(
        std::chrono::duration_cast<std::chrono::milliseconds>(Clock::now() - sequence_materialize_begin).count());

    if (timings_out != nullptr) {
        timings_out->candidate_occurrence_count =
            candidate_occurrence_count;
        timings_out->edge_count = edge_count;
        timings_out->path_count = model.sequences.size();
        timings_out->candidate_filter_ms = candidate_filter_ms;
        timings_out->run_dna_ms = run_dna_ms;
        timings_out->edge_collect_ms = edge_collect_ms;
        timings_out->path_decompose_ms = path_decompose_ms;
        timings_out->sequence_materialize_ms = sequence_materialize_ms;
    }

    return model;
}

void buildNodeModelsOnDisk(
    const TreeMeta& tree,
    const std::vector<ColumnRun>& runs,
    const FlatPresenceStorage& run_presence,
    const std::unordered_map<
        std::string,
        std::vector<LeafOccurrence>>& leaf_paths,
    const ExportConfig& config,
    ExportStats* stats,
    DiskNodeModelStore& store,
    const LeafThreads& threads) {
    using Clock = std::chrono::steady_clock;
    OccurrenceId next_occurrence_id = 1;
    for (int node_id : tree.internal_postorder) {
#if defined(__GLIBC__)
        // The preceding node and its scratch state have left scope.
        ::malloc_trim(0);
#endif
        const std::string before_stage =
            "ancestor-build-before:" +
            tree.nodes[node_id].name;
        logHalMemory(
            before_stage,
            runs.size(),
            static_cast<size_t>(
                next_occurrence_id - 1));
        std::unordered_map<int, NodeModel>
            direct_internal_children;
        for (int child_id :
             tree.nodes[node_id].children) {
            if (!tree.nodes[child_id].is_leaf) {
                direct_internal_children.emplace(
                    child_id,
                    store.load(
                        child_id,
                        NodeModelLoadMode::
                            ANCESTRY_INPUT));
            }
        }
        NodeModelBuildTimings node_timings;
        const auto node_begin = Clock::now();
        NodeModel model = buildNodeModel(
            node_id,
            tree,
            runs,
            run_presence,
            std::move(direct_internal_children),
            leaf_paths,
            threads,
            config,
            &next_occurrence_id,
            stats,
            &node_timings);
        const std::string after_stage =
            "ancestor-build-after:" +
            tree.nodes[node_id].name;
        logHalMemory(
            after_stage,
            model.runs.size(),
            model.occurrences.size());
        const uint64_t node_ms =
            static_cast<uint64_t>(
                std::chrono::duration_cast<
                    std::chrono::milliseconds>(
                    Clock::now() - node_begin)
                    .count());
        node_timings.total_ms = node_ms;
        if (stats != nullptr) {
            if (node_id == tree.root_id) {
                stats->root_build_models_ms += node_ms;
                stats->root_candidate_filter_ms +=
                    node_timings.candidate_filter_ms;
                stats->root_run_dna_ms +=
                    node_timings.run_dna_ms;
                stats->root_edge_collect_ms +=
                    node_timings.edge_collect_ms;
                stats->root_path_decompose_ms +=
                    node_timings.path_decompose_ms;
                stats->root_sequence_materialize_ms +=
                    node_timings.sequence_materialize_ms;
            } else {
                stats->non_root_build_models_ms += node_ms;
                stats->non_root_candidate_filter_ms +=
                    node_timings.candidate_filter_ms;
                stats->non_root_run_dna_ms +=
                    node_timings.run_dna_ms;
                stats->non_root_edge_collect_ms +=
                    node_timings.edge_collect_ms;
                stats->non_root_path_decompose_ms +=
                    node_timings.path_decompose_ms;
                stats->non_root_sequence_materialize_ms +=
                    node_timings.sequence_materialize_ms;
            }
        }
        store.store(node_id, model);
        spdlog::info(
            "HAL export persisted ancestor {} in disk-backed model "
            "store ({} total bytes)",
            tree.nodes[node_id].name,
            store.bytes());
    }
#if defined(__GLIBC__)
    ::malloc_trim(0);
#endif
}



std::vector<uint64_t>
appendBottomEmissionsForNode(
    int node_id,
    const TreeMeta& tree,
    const std::unordered_map<int, NodeModel>& models,
    std::vector<SequenceEmission>& emissions) {

    auto model_it = models.find(node_id);
    if (model_it == models.end()) {
        throw std::runtime_error(
            "Missing node model for local subtree root");
    }

    const auto& model = model_it->second;
    std::vector<uint64_t> bottom_names(model.occurrences.size(), 0);
    uint64_t next_bottom_name = 1;
    for (const auto& sequence : model.sequences) {
        SequenceEmission emission;
        emission.genome_name = tree.nodes[node_id].name;
        emission.seq_name = sequence.seq_name;
        emission.bottom_count = sequence.path.size() + sequence.gaps.size();
        emission.bottoms.reserve(emission.bottom_count);
        emission.dna =
            std::string_view(sequence.dna);
        for (const auto& occurrence : sequence.path) {
            const auto& placement =
                modelOccurrence(
                    model,
                    occurrence.occurrence_id);
            emission.bottoms.push_back(
                BottomSegmentLine{
                    occurrence.occurrence_id,
                    next_bottom_name,
                    placement.start,
                    placement.length});
            auto& name = bottom_names[
                static_cast<size_t>(occurrence.occurrence_id - model.first_occurrence)];
            if (name == 0) {
                name = next_bottom_name;
            }
            ++next_bottom_name;
        }
        for (const auto& gap : sequence.gaps) {
            emission.bottoms.push_back(
                BottomSegmentLine{
                    0,
                    next_bottom_name,
                    gap.start,
                    gap.length});
            ++next_bottom_name;
        }
        std::sort(
            emission.bottoms.begin(),
            emission.bottoms.end(),
            [](const auto& lhs, const auto& rhs) {
                return lhs.start < rhs.start;
            });
        emissions.push_back(std::move(emission));
    }
    return bottom_names;
}
uint64_t parentBottomName(
    const NodeModel& model,
    const std::vector<uint64_t>& bottom_names,
    OccurrenceId occurrence_id) {
    if (occurrence_id < model.first_occurrence ||
        occurrence_id - model.first_occurrence >= bottom_names.size()) {
        return 0;
    }
    return bottom_names[static_cast<size_t>(occurrence_id - model.first_occurrence)];
}
OccurrenceId mapChildCopyToParentOccurrence(
    const NodeModel& parent_model,
    int child_id,
    uint64_t run_id,
    uint32_t child_copy_index) {
    const ChildCopyTable* child =
        findChildCopies(
            parent_model.parent_copy_by_child_run,
            child_id);
    const NodeRun* run =
        findNodeRun(parent_model, run_id);
    if (child == nullptr || run == nullptr) {
        throw std::runtime_error(
            "Missing reconciled child-to-parent occurrence mapping");
    }
    const auto copies =
        childCopiesForRun(*child, run_id);
    if (child_copy_index >= copies.size() ||
        copies[child_copy_index] >=
            run->occurrence_count) {
        throw std::runtime_error(
            "Invalid reconciled child-to-parent occurrence mapping");
    }
    return run->first_occurrence +
           copies[child_copy_index];
}


// Project each child run onto the parent. Order the resulting monotone
// fragments within each parent sequence, respecting the child's physical ends.
void projectInternalChildContainer(int parent_id, int child_id,
        std::unordered_map<int, NodeModel>& models, uint32_t bridge_gap, ExportStats* stats) {
    const auto& parent = models.at(parent_id);
    auto& child = models.at(child_id);
    auto sources = std::move(child.sequences);
    child.sequences.clear();
    for (auto& occurrence : child.occurrences) occurrence.sequence_index = kMissingDenseIndex;
    auto parentPlacement = [&](const OrientedOccurrence& hit) -> const ModelOccurrence& {
        const auto id = mapChildCopyToParentOccurrence(parent, child_id, hit.run_id, hit.copy_index);
        const auto& p = modelOccurrence(parent, id);
        if (p.sequence_index >= parent.sequences.size()) throw std::logic_error("Missing parent placement");
        return p;
    };
    struct Fragment {
        uint32_t parent;
        uint64_t parent_begin, parent_end;
        size_t source, begin, end;
        bool reverse;
    };
    std::vector<Fragment> fragments;
    size_t changed_parent = 0, changed_strand = 0, changed_order = 0;
    for (size_t rank = 0; rank < sources.size(); ++rank) {
        const auto& source = sources[rank];
        if (source.path.empty() || source.joins.size() != source.path.size() - 1)
            throw std::logic_error("Invalid child scaffold");
        for (size_t begin = 0; begin < source.path.size();) {
            const auto& first = parentPlacement(source.path[begin]);
            const auto* previous = &first;
            const bool reverse = first.forward != source.path[begin].forward;
            size_t end = begin + 1;
            for (; end < source.path.size(); ++end) {
                const auto& p = parentPlacement(source.path[end]);
                if (p.sequence_index != first.sequence_index) { ++changed_parent; break; }
                if ((p.forward != source.path[end].forward) != reverse) { ++changed_strand; break; }
                if (reverse ? p.start + p.length > previous->start : previous->start + previous->length > p.start) {
                    ++changed_order;
                    break;
                }
                previous = &p;
            }
            fragments.push_back({first.sequence_index, reverse ? previous->start : first.start,
                reverse ? first.start + first.length : previous->start + previous->length, rank, begin, end, reverse});
            if (begin && stats) {
                const auto& cut = source.joins[begin-1];
                if (cut.kind == ReferenceJoinKind::SCAFFOLD) --stats->scaffold_join_count;
                else {
                    --stats->supported_join_count;
                    if (cut.kind == ReferenceJoinKind::DIRECT) --stats->direct_join_count;
                    else --stats->indirect_join_count;
                }
                stats->scaffold_gap_bases -= cut.gap_length;
            }
            begin = end;
        }
    }
    if (bridge_gap) {
        std::sort(fragments.begin(), fragments.end(), [](const auto& a, const auto& b) {
            // begin is the increasing fragment ordinal within this source.
            return std::tie(a.parent, a.parent_begin, a.parent_end, a.source, a.begin) <
                   std::tie(b.parent, b.parent_begin, b.parent_end, b.source, b.begin);
        });
    }
    const auto terminals = confirmedTerminalSides(child);
    std::array<uint64_t, 3> join_counts{};
    auto appendJoin = [&](SequenceModel& seq, const ReferenceJoin& j) {
        seq.joins.push_back(j);
        ++join_counts.at(static_cast<size_t>(j.kind));
        if (j.gap_length) {
            seq.gaps.push_back({seq.dna.size(), j.gap_length});
            seq.dna.append(j.gap_length, 'N');
        }
    };
    size_t emitted = 0, bridges = 0, groups = 0, terminal_breaks = 0;
    uint32_t last_parent = kMissingDenseIndex;
    for (const auto& f : fragments) {
        const auto& source = sources[f.source];
        const auto& head = source.path[f.reverse ? f.end-1 : f.begin];
        const bool same = last_parent == f.parent;
        bool join = bridge_gap && same;
        if (!same) ++groups;
        if (join) {
            const auto& tail = child.sequences.back().path.back();
            if (isTerminalSide(terminals, tail.occurrence_id, !tail.forward) ||
                isTerminalSide(terminals, head.occurrence_id, head.forward != f.reverse)) {
                ++terminal_breaks;
                join = false;
            }
        }
        if (join) {
            appendJoin(child.sequences.back(), {ReferenceJoinKind::SCAFFOLD, bridge_gap, 0});
            ++bridges;
        } else {
            const auto rank = child.sequences.size();
            if (rank >= kMissingDenseIndex) throw std::overflow_error("Too many projected sequences");
            auto& seq = child.sequences.emplace_back();
            seq.seq_name = formatScaffoldName(child.genome_name, rank);
        }
        auto& seq = child.sequences.back();
        for (size_t offset = 0; offset < f.end-f.begin; ++offset) {
            const size_t i = f.reverse ? f.end-1-offset : f.begin+offset;
            if (offset) appendJoin(seq, source.joins[f.reverse ? i : i-1]);
            auto hit = source.path[i];
            hit.forward = hit.forward != f.reverse;
            auto& placement = modelOccurrence(child, hit.occurrence_id);
            if (placement.sequence_index != kMissingDenseIndex) throw std::logic_error("Duplicate projected occurrence");
            const auto& run = child.runs.at(placement.run_index);
            placement.sequence_index = static_cast<uint32_t>(child.sequences.size()-1);
            placement.start = seq.dna.size();
            placement.length = run.dna_length;
            placement.forward = hit.forward;
            appendPlacedDNA(seq.dna, child.runDNA(run), hit.forward);
            seq.path.push_back(hit);
            ++emitted;
        }
        last_parent = f.parent;
    }
    if (emitted != child.occurrences.size()) throw std::logic_error("Missing projected occurrence");
    if (stats) {
        if (stats->reference_interval_count < sources.size()) throw std::logic_error("Invalid projection interval count");
        stats->reference_interval_count -= sources.size();
        stats->reference_interval_count += child.sequences.size();
        stats->scaffold_join_count += bridges;
        stats->scaffold_gap_bases += uint64_t(bridges) * bridge_gap;
    }
    spdlog::info("HAL projected node={} sequences={} direct={} indirect={} scaffold={} fragments={} "
        "parent_changes={} strand_changes={} order_breaks={} parent_groups={} terminal_breaks={} bridges={}",
        child.genome_name, child.sequences.size(), join_counts[0], join_counts[1], join_counts[2], fragments.size(),
        changed_parent, changed_strand, changed_order, groups, terminal_breaks, bridges);
}


void appendInternalChildTopEmissions(
    int parent_id,
    int child_id,
    const TreeMeta& tree,
    const std::unordered_map<int, NodeModel>& models,
    const std::vector<ColumnRun>& runs,
    const FlatPresenceStorage& run_presence,
    const std::vector<uint64_t>& bottom_names,
    std::vector<SequenceEmission>& emissions) {

    auto model_it = models.find(child_id);
    if (model_it == models.end()) {
        throw std::runtime_error("Missing child node model for local subtree");
    }
    const auto& model = model_it->second;
    const auto& parent_model = models.at(parent_id);

    for (const auto& sequence : model.sequences) {
        SequenceEmission emission;
        emission.genome_name = model.genome_name;
        emission.seq_name = sequence.seq_name;
        emission.bottom_count = 0;
        emission.dna =
            std::string_view(sequence.dna);
        emission.tops.reserve(sequence.path.size() + sequence.gaps.size());
        for (const auto& occurrence : sequence.path) {
            const auto& placement =
                modelOccurrence(
                    model,
                    occurrence.occurrence_id);
            const auto& run =
                columnRunById(
                    runs,
                    occurrence.run_id);
            if (run_presence.contains(
                    run.presence_offset,
                    static_cast<size_t>(parent_id))) {
                if (findNodeRun(
                        parent_model,
                        occurrence.run_id) ==
                    nullptr) {
                    throw std::runtime_error(
                        "Missing parent occurrence for local aligned run");
                }
                const OccurrenceId parent_occurrence_id =
                    mapChildCopyToParentOccurrence(
                        parent_model,
                        child_id,
                        occurrence.run_id,
                        occurrence.copy_index);
                const uint64_t bottom_name =
                    parentBottomName(parent_model, bottom_names, parent_occurrence_id);
                if (bottom_name == 0) {
                    throw std::runtime_error(
                        "Missing parent bottom segment name for local aligned occurrence");
                }
                const auto& parent_placement =
                    modelOccurrence(
                        parent_model,
                        parent_occurrence_id);
                emission.tops.push_back(
                    TopSegmentLine{
                        occurrence.occurrence_id,
                        placement.start,
                        placement.length,
                        bottom_name,
                        computeForwardToParent(
                            occurrence.forward,
                            parent_placement.forward)});
            } else {
                emission.tops.push_back(
                    TopSegmentLine{
                        occurrence.occurrence_id,
                        placement.start,
                        placement.length,
                        std::nullopt,
                        true});
            }
        }
        for (const auto& gap : sequence.gaps) {
            emission.tops.push_back(
                TopSegmentLine{
                    0,
                    gap.start,
                    gap.length,
                    std::nullopt,
                    true});
        }
        std::sort(
            emission.tops.begin(),
            emission.tops.end(),
            [](const auto& lhs, const auto& rhs) {
                return lhs.start < rhs.start;
            });
        emissions.push_back(std::move(emission));
    }
}

void appendLeafChildTopEmissions(
    int parent_id,
    int leaf_id,
    const TreeMeta& tree,
    const std::unordered_map<int, NodeModel>& models,
    const std::unordered_map<std::string, std::vector<LeafOccurrence>>& leaf_paths,
    const std::vector<ColumnRun>& runs,
    const FlatPresenceStorage& run_presence,
    const std::map<SpeciesName, SeqPro::SharedManagerVariant>& seqpro_managers,
    const std::vector<uint64_t>& bottom_names,
    std::vector<SequenceEmission>& emissions) {

    const std::string& species_name = tree.nodes[leaf_id].name;
    auto mgr_it = seqpro_managers.find(species_name);
    if (mgr_it == seqpro_managers.end()) {
        throw std::runtime_error("Missing SeqPro manager for leaf child genome: " + species_name);
    }
    const auto& parent_model = models.at(parent_id);

    std::unordered_map<
        std::string,
        std::vector<const LeafOccurrence*>>
        windows_by_sequence;
    auto path_it = leaf_paths.find(species_name);
    if (path_it != leaf_paths.end()) {
        for (const auto& occurrence :
             path_it->second) {
            windows_by_sequence[
                spanIdentity(
                    *occurrence.span,
                    occurrence.span
                        ->hal_sequence_name)]
                .push_back(&occurrence);
        }
    }

    for (const auto& chr_name : fetchSequenceNames(mgr_it->second)) {
        const std::string qualified_sequence_name =
            makeQualifiedLeafSequenceName(species_name, chr_name);
        SequenceEmission emission;
        emission.genome_name = species_name;
        emission.seq_name = chr_name;
        emission.bottom_count = 0;
        emission.leaf_source = std::make_pair(species_name, chr_name);

        uint64_t chr_length = fetchSequenceLength(mgr_it->second, chr_name);
        auto& windows = windows_by_sequence[qualified_sequence_name];
        std::sort(windows.begin(), windows.end(), [](const auto* lhs, const auto* rhs) {
            if (lhs->span->start != rhs->span->start) {
                return lhs->span->start < rhs->span->start;
            }
            return lhs->run_id < rhs->run_id;
        });

        uint64_t cursor = 0;
        for (const LeafOccurrence* occurrence_ptr : windows) {
            const auto& occurrence = *occurrence_ptr;
            const auto& span = *occurrence.span;
            if (span.start > cursor) {
                emission.tops.push_back(
                    TopSegmentLine{0, cursor, static_cast<uint32_t>(span.start - cursor), std::nullopt, true});
            }
            const auto& run =
                columnRunById(
                    runs,
                    occurrence.run_id);
            if (run_presence.contains(
                    run.presence_offset,
                    static_cast<size_t>(parent_id))) {
                if (findNodeRun(
                        parent_model,
                        occurrence.run_id) ==
                    nullptr) {
                    throw std::runtime_error(
                        "Missing parent occurrence for local leaf-aligned run");
                }
                const OccurrenceId parent_occurrence_id =
                    mapChildCopyToParentOccurrence(
                        parent_model,
                        leaf_id,
                        occurrence.run_id,
                        occurrence.copy_index);
                const uint64_t bottom_name =
                    parentBottomName(parent_model, bottom_names, parent_occurrence_id);
                if (bottom_name == 0) {
                    throw std::runtime_error(
                        "Missing parent bottom segment name for local leaf-aligned occurrence");
                }
                const auto& parent_placement =
                    modelOccurrence(
                        parent_model,
                        parent_occurrence_id);
                emission.tops.push_back(
                    TopSegmentLine{
                        0,
                        span.start,
                        span.length,
                        bottom_name,
                        computeForwardToParent(
                            occurrence.forward_to_canonical,
                            parent_placement.forward)});
            } else {
                emission.tops.push_back(
                    TopSegmentLine{
                        0,
                        span.start,
                        span.length,
                        std::nullopt,
                        true});
            }
            cursor = span.start + span.length;
        }
        if (cursor < chr_length) {
            emission.tops.push_back(
                TopSegmentLine{0, cursor, static_cast<uint32_t>(chr_length - cursor), std::nullopt, true});
        }
        emissions.push_back(std::move(emission));
    }
}

std::vector<SequenceEmission> buildLocalSubtreeEmissions(
    int node_id,
    const TreeMeta& tree,
    const std::unordered_map<int, NodeModel>& models,
    const std::unordered_map<std::string, std::vector<LeafOccurrence>>& leaf_paths,
    const std::vector<ColumnRun>& runs,
    const FlatPresenceStorage& run_presence,
    const std::map<SpeciesName, SeqPro::SharedManagerVariant>& seqpro_managers) {

    std::vector<SequenceEmission> emissions;
    auto bottom_names = appendBottomEmissionsForNode(node_id, tree, models, emissions);
    for (int child_id : tree.nodes[node_id].children) {
        if (tree.nodes[child_id].is_leaf) {
            appendLeafChildTopEmissions(
                node_id, child_id, tree, models, leaf_paths, runs,
                run_presence, seqpro_managers, bottom_names, emissions);
        } else {
            appendInternalChildTopEmissions(
                node_id, child_id, tree, models, runs,
                run_presence, bottom_names, emissions);
        }
    }
    return emissions;
}



void accumulateEmissionStats(
    const std::vector<SequenceEmission>& emissions,
    ExportStats* stats) {
    if (stats == nullptr) {
        return;
    }
    struct ChildReferences {
        uint64_t count = 0;
        uint64_t maximum_name = 0;
        std::vector<uint64_t> seen_bits;
        std::unordered_set<uint64_t> sparse_seen;
    };
    std::unordered_map<std::string, ChildReferences> by_child;
    for (const auto& emission : emissions) {
        for (const auto& top : emission.tops) {
            if (top.parent_bottom_name) {
                ++stats->aligned_top_count;
                auto& references = by_child[emission.genome_name];
                ++references.count;
                references.maximum_name =
                    std::max(references.maximum_name, *top.parent_bottom_name);
                if (!top.forward_to_parent) {
                    ++stats->reverse_top_count;
                }
            } else {
                ++stats->insertion_top_count;
            }
        }
    }
    for (auto& [child, references] : by_child) {
        (void)child;
        const uint64_t words = references.maximum_name / 64 + 1;
        // Dense parent names need only one bit each. For genuinely sparse
        // names, a set retains unique names rather than allocating their range
        // or storing every repeated top. Both paths count exactly repeats.
        if (words <= references.count &&
            words <= references.seen_bits.max_size()) {
            references.seen_bits.assign(static_cast<size_t>(words), 0);
        }
    }
    for (const auto& emission : emissions) {
        for (const auto& top : emission.tops) {
            if (!top.parent_bottom_name) {
                continue;
            }
            auto& references = by_child.at(emission.genome_name);
            const uint64_t name = *top.parent_bottom_name;
            bool repeated = false;
            if (!references.seen_bits.empty()) {
                auto& word = references.seen_bits[static_cast<size_t>(name / 64)];
                const uint64_t mask = uint64_t{1} << (name % 64);
                repeated = (word & mask) != 0;
                word |= mask;
            } else {
                repeated = !references.sparse_seen.insert(name).second;
            }
            stats->paralogous_top_count += repeated;
        }
    }
}




} // namespace
std::shared_ptr<const PreparedExportInput> prepareExportInput(
    const std::vector<std::weak_ptr<Block>>& blocks,
    const std::map<SpeciesName, SeqPro::SharedManagerVariant>& managers,
    const std::filesystem::path& scratch_directory,
    int parallel_threads) {
    if (managers.empty()) {
        throw std::invalid_argument(
            "Prepared export input requires non-empty sequence managers");
    }
    if (parallel_threads < 1) {
        throw std::invalid_argument(
            "Prepared export input thread count must be positive");
    }
    std::filesystem::create_directories(scratch_directory);
    static std::atomic<uint64_t> next_spool_id{0};
    const uint64_t clock_id = static_cast<uint64_t>(
        std::chrono::steady_clock::now()
            .time_since_epoch()
            .count());
    std::filesystem::path spool_path;
    do {
        spool_path =
            scratch_directory /
            ("ramax-export-input-" +
             std::to_string(clock_id) + "-" +
             std::to_string(
                 next_spool_id.fetch_add(
                     1,
                     std::memory_order_relaxed)) +
             ".bin");
    } while (std::filesystem::exists(spool_path));

    struct SpoolGuard {
        std::filesystem::path path;
        bool committed = false;
        ~SpoolGuard() {
            if (!committed) {
                std::error_code error;
                std::filesystem::remove(path, error);
            }
        }
    } spool_guard{spool_path};
    std::ofstream output(
        spool_path,
        std::ios::binary | std::ios::trunc);
    if (!output) {
        throw std::runtime_error(
            "Cannot create prepared export input: " +
            spool_path.string());
    }

    const TreeMeta leaf_tree = buildLeafOnlyTree(managers);
    // Workers serialize independently and combine writes into contiguous
    // chunks. Index slots retain the input order even if chunks finish in a
    // different order, including for records with equal export sort keys.
    std::vector<PreparedRecordIndex> records(blocks.size());
    std::mutex spool_mutex;
    std::mutex error_mutex;
    std::atomic<bool> failed{false};
    std::exception_ptr failure;
    auto record_failure = [&] {
        std::lock_guard lock(error_mutex);
        if (!failure) failure = std::current_exception();
        failed.store(true, std::memory_order_relaxed);
    };
#pragma omp parallel num_threads(parallel_threads)
    {
        std::ostringstream buffer(std::ios::out | std::ios::binary);
        std::vector<size_t> slots;
        const auto flush = [&] {
            if (slots.empty()) return;
            const std::string bytes = std::move(buffer).str();
            buffer.str(std::string{});
            buffer.clear();
            uint64_t offset;
            {
                std::lock_guard lock(spool_mutex);
                const auto begin = output.tellp();
                if (begin < 0) throw std::runtime_error("Cannot position prepared export input");
                offset = static_cast<uint64_t>(static_cast<std::streamoff>(begin));
                output.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
                if (!output) throw std::runtime_error("Failed writing prepared export input");
            }
            for (size_t slot : slots) records[slot].offset += offset;
            slots.clear();
        };
#pragma omp for schedule(dynamic, 1) nowait
        for (size_t index = 0; index < blocks.size(); ++index) {
            if (failed.load(std::memory_order_relaxed)) continue;
            try {
                auto block = blocks[index].lock();
                if (!block) continue;
                auto msa = buildBlockMSA(block, leaf_tree, managers);
                if (msa.leaf_rows.empty()) continue;
                const auto begin = buffer.tellp();
                writePreparedBlockMSA(buffer, msa);
                const auto end = buffer.tellp();
                if (begin < 0 || end <= begin)
                    throw std::runtime_error("Cannot serialize prepared export record");
                records[index] = {std::move(msa.order_key),
                    static_cast<uint64_t>(static_cast<std::streamoff>(begin)),
                    static_cast<uint64_t>(end - begin)};
                slots.push_back(index);
                if (end >= std::streamoff{1 << 20}) flush();
            } catch (...) {
                record_failure();
            }
        }
        try {
            if (!failed.load(std::memory_order_relaxed)) flush();
        } catch (...) {
            record_failure();
        }
    }
    if (failure) std::rethrow_exception(failure);
    records.erase(std::remove_if(records.begin(), records.end(),
        [](const PreparedRecordIndex& record) { return record.size == 0; }), records.end());
    output.close();
    if (!output) {
        throw std::runtime_error(
            "Failed closing prepared export input");
    }
    std::sort(
        records.begin(),
        records.end(),
        [](const PreparedRecordIndex& lhs,
           const PreparedRecordIndex& rhs) {
            return exportBlockOrderLess(
                lhs.order_key,
                rhs.order_key);
        });

    std::vector<PreparedManagerSequence> layout;
    for (const auto& [species, manager] : managers) {
        for (const auto& sequence :
             fetchSequenceNames(manager)) {
            layout.push_back(
                PreparedManagerSequence{
                    species,
                    sequence,
                    fetchSequenceLength(
                        manager,
                        sequence)});
        }
    }
    std::sort(
        layout.begin(),
        layout.end(),
        [](const auto& lhs, const auto& rhs) {
            return std::tie(
                       lhs.species,
                       lhs.sequence,
                       lhs.length) <
                   std::tie(
                       rhs.species,
                       rhs.sequence,
                       rhs.length);
        });
    const uint64_t spool_bytes =
        std::filesystem::file_size(spool_path);
    auto prepared =
        std::make_shared<PreparedExportInput>(
            spool_path,
            std::move(records),
            std::move(layout), parallel_threads);
    spool_guard.committed = true;
    spdlog::info(
        "Prepared export input captured {} leaf MSAs in {} bytes "
        "(record index capacity {} bytes)",
        prepared->records().size(),
        spool_bytes,
        prepared->records().capacity() *
            sizeof(PreparedRecordIndex));
    return prepared;
}


void validatePreparedManagers(
    const PreparedExportInput& prepared,
    const std::map<
        SpeciesName,
        SeqPro::SharedManagerVariant>& managers) {
    std::vector<PreparedManagerSequence> current;
    for (const auto& [species, manager] : managers) {
        for (const auto& sequence :
             fetchSequenceNames(manager)) {
            current.push_back(
                PreparedManagerSequence{
                    species,
                    sequence,
                    fetchSequenceLength(
                        manager,
                        sequence)});
        }
    }
    const auto less = [](const auto& lhs, const auto& rhs) {
        return std::tie(
                   lhs.species,
                   lhs.sequence,
                   lhs.length) <
               std::tie(
                   rhs.species,
                   rhs.sequence,
                   rhs.length);
    };
    std::sort(current.begin(), current.end(), less);
    const auto& expected = prepared.managerSequences();
    if (current.size() != expected.size() ||
        !std::equal(
            current.begin(),
            current.end(),
            expected.begin(),
            expected.end(),
            [](const auto& lhs, const auto& rhs) {
                return lhs.species == rhs.species &&
                       lhs.sequence == rhs.sequence &&
                       lhs.length == rhs.length;
            })) {
        throw std::invalid_argument(
            "Prepared export input does not match the supplied sequence managers");
    }
}

void exportToMaf(
    const PreparedExportInput& prepared,
    const std::filesystem::path& maf_path,
    const std::map<
        SpeciesName,
        SeqPro::SharedManagerVariant>&
        seqpro_managers,
    bool pairwise_mode) {
    validatePreparedManagers(
        prepared,
        seqpro_managers);
    rejectDirectoryOutput(maf_path);
    exportCanonicalMafImpl(
        prepared,
        maf_path,
        seqpro_managers,
        pairwise_mode);
}

std::unordered_set<uint64_t>
findRejectedSecondaryHomologyBlocks(
    const std::vector<std::weak_ptr<Block>>& blocks,
    const std::map<
        SpeciesName,
        SeqPro::SharedManagerVariant>&
        seqpro_managers) {
    return findRejectedSecondaryHomologyBlocksImpl(
        blocks,
        seqpro_managers);
}

TreeMeta buildTreeMeta(const NewickParser& parser) {
    TreeMeta meta;
    const auto& nodes = parser.getNodes();
    meta.nodes.reserve(nodes.size());
    for (const auto& node : nodes) {
        TreeNodeMeta meta_node;
        meta_node.id = node.id;
        meta_node.name = node.name.empty() ? ("internal_" + std::to_string(node.id)) : node.name;
        meta_node.parent = node.father;
        meta_node.branch_length_to_parent = node.branchLength;
        meta_node.is_leaf = node.isLeaf;
        meta.nodes.push_back(std::move(meta_node));
    }

    for (auto& node : meta.nodes) {
        meta.name_to_id.emplace(node.name, node.id);
        if (node.parent == -1) {
            meta.root_id = node.id;
        }
    }
    for (auto& node : meta.nodes) {
        if (node.parent != -1) {
            meta.nodes[static_cast<size_t>(node.parent)].children.push_back(node.id);
        }
    }

    int next_leaf_index = 0;
    for (auto& node : meta.nodes) {
        if (node.is_leaf) {
            node.leaf_index = next_leaf_index++;
            meta.leaf_ids.push_back(node.id);
        }
    }
    if (meta.root_id == -1) {
        throw std::runtime_error("TreeMeta build failed: root node not found");
    }
    meta.internal_postorder = computePostorderInternal(meta, meta.root_id);
    return meta;
}


BinaryInferenceResult inferDescendantUnion(
    const TreeMeta& tree,
    const std::unordered_map<std::string, bool>& leaf_presence) {
    std::vector<uint8_t> leaf_states(tree.leaf_ids.size(), 0);
    for (int leaf_id : tree.leaf_ids) {
        const auto& leaf = tree.nodes[leaf_id];
        auto state_it = leaf_presence.find(leaf.name);
        if (state_it != leaf_presence.end() && state_it->second) {
            leaf_states[static_cast<size_t>(leaf.leaf_index)] = 1;
        }
    }

    auto fast = inferDescendantUnionFast(tree, leaf_states);
    BinaryInferenceResult result;
    result.present_by_node = std::move(fast.present_by_node);
    result.margin = std::move(fast.margin);
    result.score0.resize(tree.nodes.size(), 0.0);
    result.score1.resize(tree.nodes.size(), 0.0);
    for (const auto& node : tree.nodes) {
        const uint8_t present = result.present_by_node[static_cast<size_t>(node.id)];
        result.score0[static_cast<size_t>(node.id)] = present ? 1.0 : 0.0;
        result.score1[static_cast<size_t>(node.id)] = present ? 0.0 : 1.0;
        result.present_by_name.emplace(node.name, present);
    }
    return result;
}

LeafInterval projectLeafInterval(
    uint64_t segment_start,
    uint32_t segment_length,
    bool reversed,
    uint32_t non_gap_before,
    uint32_t run_length) {

    LeafInterval interval;
    interval.length = run_length;
    if (!reversed) {
        interval.start = segment_start + non_gap_before;
        interval.forward_to_parent = true;
    } else {
        interval.start = segment_start + (segment_length - non_gap_before - run_length);
        interval.forward_to_parent = false;
    }
    return interval;
}

std::vector<ElementaryRunProjection> projectElementaryRuns(
    const std::vector<AlignedOccurrence>& rows) {
    std::vector<ElementaryRunProjection> projections;
    visitElementaryRuns(rows, &AlignedOccurrence::aligned_dna,
        [&](uint32_t begin, uint32_t end, size_t present, const auto& cursors) {
            ElementaryRunProjection run;
            run.col_beg = begin;
            run.col_end = end;
            run.occurrences.reserve(present);
            for (size_t i = 0; i < rows.size(); ++i) {
                if (!cursors[i].present) {
                    continue;
                }
                const auto& row = rows[i];
                const auto interval = projectLeafInterval(row.segment_start, row.segment_length,
                    row.reversed, cursors[i].consumed, end - begin);
                run.occurrences.push_back({row.row_id, row.genome_name, row.sequence_name,
                    interval.start, interval.length, row.reversed, row.aligned_dna.substr(begin, end - begin)});
            }
            projections.push_back(std::move(run));
        });
    return projections;
}

bool computeForwardToParent(bool child_forward_to_canonical, bool parent_forward_to_canonical) {
    return child_forward_to_canonical == parent_forward_to_canonical;
}

std::optional<AdjacencyVote> orientAdjacencyVote(
    uint64_t left_run_id,
    bool left_forward_to_canonical,
    uint64_t right_run_id,
    bool right_forward_to_canonical,
    uint32_t left_length,
    uint32_t right_length,
    uint64_t gap_bases) {

    if (left_run_id == right_run_id) {
        return std::nullopt;
    }
    return AdjacencyVote{
        left_run_id,
        left_forward_to_canonical,
        right_run_id,
        right_forward_to_canonical,
        left_length,
        right_length,
        gap_bases};
}
long double calculateCactusZScore(
    uint64_t left_length,
    uint64_t right_length,
    uint64_t gap_length,
    long double theta) {

    if (theta < 0.0L || theta > 1.0L) {
        throw std::invalid_argument("Cactus adjacency theta must be in [0, 1]");
    }
    if (theta == 0.0L) {
        return static_cast<long double>(left_length) *
               static_cast<long double>(right_length);
    }
    const long double beta = 1.0L - theta;
    return ((1.0L - std::pow(beta, static_cast<long double>(left_length))) / theta) *
           std::pow(beta, static_cast<long double>(gap_length)) *
           ((1.0L - std::pow(beta, static_cast<long double>(right_length))) / theta);
}


std::string orientRunDNAForPlacement(const std::string& canonical_dna, bool forward) {
    std::string dna = canonical_dna;
    if (!forward) {
        reverseComplement(dna);
    }
    return dna;
}

std::string buildConsensusDNA(
    const std::vector<std::pair<std::string, double>>& donors,
    size_t expected_length,
    double consensus_threshold) {

    return buildConsensusDNAImpl(donors, expected_length, consensus_threshold);
}

std::vector<std::pair<std::string, double>> selectBestDonorsByBucket(
    const std::vector<BucketedDonor>& donors) {

    std::map<int, const BucketedDonor*> best_by_bucket;
    for (const auto& donor : donors) {
        if (donor.dna.empty()) {
            continue;
        }
        auto it = best_by_bucket.find(donor.bucket_id);
        if (it == best_by_bucket.end()) {
            best_by_bucket.emplace(donor.bucket_id, &donor);
            continue;
        }
        const auto& current = *it->second;
        if (preferConsensusDonor(
                {donor.dna, donor.weight, donor.prefer_internal},
                {current.dna, current.weight, current.prefer_internal})) {
            it->second = &donor;
        }
    }

    std::vector<std::pair<std::string, double>> selected;
    selected.reserve(best_by_bucket.size());
    for (const auto& [bucket_id, donor] : best_by_bucket) {
        (void)bucket_id;
        selected.emplace_back(donor->dna, donor->weight);
    }
    return selected;
}

bool exportBlockOrderLess(const ExportBlockOrderKey& lhs, const ExportBlockOrderKey& rhs) {
    return std::tie(lhs.ref_species, lhs.ref_chr, lhs.ref_start, lhs.block_id) <
           std::tie(rhs.ref_species, rhs.ref_chr, rhs.ref_start, rhs.block_id);
}


namespace {

struct SparseMatchingEdge {
    uint32_t first_vertex = 0;
    uint32_t second_vertex = 0;
    long double weight = 0.0L;
    uint32_t payload = 0;
};

struct SparseMatchingSelection {
    long double weight = 0.0L;
    std::vector<uint32_t> payloads;
};

bool sparseSelectionIsBetter(
    const SparseMatchingSelection& lhs,
    const SparseMatchingSelection& rhs) {
    if (lhs.payloads.size() !=
        rhs.payloads.size()) {
        return lhs.payloads.size() >
               rhs.payloads.size();
    }
    if (lhs.weight != rhs.weight) {
        return lhs.weight > rhs.weight;
    }
    return std::lexicographical_compare(
        lhs.payloads.begin(),
        lhs.payloads.end(),
        rhs.payloads.begin(),
        rhs.payloads.end());
}

struct BinaryLongDouble {
    unsigned __int128 significand = 0;
    int scale_exponent = 0;
};

BinaryLongDouble decomposeBinaryLongDouble(
    long double value) {
    if (value < 0.0L ||
        !std::isfinite(value)) {
        throw std::runtime_error(
            "Ancestral matching edge has invalid weight");
    }
    if (value == 0.0L) {
        return {};
    }
    static_assert(
        std::numeric_limits<long double>::radix == 2);
    static_assert(
        std::numeric_limits<long double>::digits <=
        128);
    int exponent = 0;
    const long double fraction =
        std::frexp(value, &exponent);
    const long double scaled_significand =
        std::ldexp(
            fraction,
            std::numeric_limits<long double>::
                digits);
    const auto significand =
        static_cast<unsigned __int128>(
            scaled_significand);
    if (significand == 0) {
        throw std::runtime_error(
            "Positive ancestral matching weight "
            "lost its binary significand");
    }
    return BinaryLongDouble{
        significand,
        exponent -
            std::numeric_limits<long double>::
                digits};
}

template<class ExactWeight>
ExactWeight exactScaledWeight(
    const BinaryLongDouble& binary,
    int minimum_scale_exponent) {
    if (binary.significand == 0) {
        return 0;
    }
    const int shift =
        binary.scale_exponent -
        minimum_scale_exponent;
    if (shift < 0) {
        throw std::runtime_error(
            "Ancestral matching exact weight has "
            "a negative scale shift");
    }
    ExactWeight result =
        static_cast<uint64_t>(
            binary.significand);
    const uint64_t high =
        static_cast<uint64_t>(
            binary.significand >> 64U);
    if (high != 0) {
        if constexpr (
            std::numeric_limits<
                ExactWeight>::digits <= 64) {
            throw std::overflow_error(
                "Ancestral matching significand exceeds "
                "the selected exact weight type");
        } else {
            result +=
                static_cast<ExactWeight>(high) <<
                64U;
        }
    }
    result <<= static_cast<unsigned>(shift);
    return result;
}

template<class ExactWeight>
SparseMatchingSelection solveExactBlossomMatching(
    const std::vector<uint32_t>& vertices,
    const std::vector<
        std::pair<uint32_t, uint32_t>>&
        component_edges,
    size_t component_begin,
    size_t component_end,
    const std::vector<SparseMatchingEdge>& edges,
    int minimum_scale_exponent) {
    using MatchingGraph =
        boost::adjacency_list<
            boost::vecS,
            boost::vecS,
            boost::undirectedS,
            boost::no_property,
            boost::property<
                boost::edge_weight_t,
                ExactWeight>>;
    MatchingGraph graph(vertices.size());
    std::unordered_map<uint32_t, uint32_t>
        local_index;
    local_index.reserve(vertices.size());
    for (uint32_t index = 0;
         index < vertices.size();
         ++index) {
        local_index.emplace(vertices[index], index);
    }

    std::vector<ExactWeight> exact_scores;
    exact_scores.reserve(
        component_end - component_begin);
    ExactWeight score_sum = 0;
    for (size_t index = component_begin;
         index < component_end;
         ++index) {
        const auto binary =
            decomposeBinaryLongDouble(
                edges[
                    component_edges[index]
                        .second]
                    .weight);
        auto score =
            exactScaledWeight<ExactWeight>(
                binary,
                minimum_scale_exponent);
        score_sum += score;
        exact_scores.push_back(
            std::move(score));
    }
    const ExactWeight cardinality_bonus =
        score_sum + 1;

    std::map<
        std::pair<uint32_t, uint32_t>,
        uint32_t>
        payload_by_vertices;
    for (size_t index = component_begin;
         index < component_end;
         ++index) {
        const auto& edge =
            edges[component_edges[index].second];
        uint32_t first =
            local_index.at(edge.first_vertex);
        uint32_t second =
            local_index.at(edge.second_vertex);
        if (second < first) {
            std::swap(first, second);
        }
        payload_by_vertices.emplace(
            std::pair{first, second},
            edge.payload);
        boost::add_edge(
            first,
            second,
            cardinality_bonus +
                exact_scores[
                    index - component_begin],
            graph);
    }

    using Vertex =
        boost::graph_traits<
            MatchingGraph>::vertex_descriptor;
    std::vector<Vertex> mate(
        boost::num_vertices(graph));
    auto mate_map =
        boost::make_iterator_property_map(
            mate.begin(),
            boost::get(
                boost::vertex_index,
                graph));
    boost::maximum_weighted_matching(
        graph,
        mate_map);
    const Vertex null_vertex =
        boost::graph_traits<
            MatchingGraph>::null_vertex();

    SparseMatchingSelection result;
    for (uint32_t local = 0;
         local < mate.size();
         ++local) {
        if (mate[local] == null_vertex ||
            local >=
                static_cast<uint32_t>(
                    mate[local])) {
            continue;
        }
        result.payloads.push_back(
            payload_by_vertices.at(
                {local,
                 static_cast<uint32_t>(
                     mate[local])}));
    }
    std::sort(
        result.payloads.begin(),
        result.payloads.end());
    return result;
}

SparseMatchingSelection solveTreeMaximumWeightMatching(
    const std::vector<uint32_t>& vertices,
    const std::vector<
        std::pair<uint32_t, uint32_t>>&
        component_edges,
    size_t component_begin,
    size_t component_end,
    const std::vector<SparseMatchingEdge>& edges) {
    const uint32_t no_vertex =
        std::numeric_limits<uint32_t>::max();
    std::unordered_map<uint32_t, uint32_t>
        local_index;
    local_index.reserve(vertices.size());
    for (uint32_t index = 0;
         index < vertices.size();
         ++index) {
        local_index.emplace(vertices[index], index);
    }

    std::vector<
        std::vector<
            std::pair<uint32_t, uint32_t>>>
        adjacency(vertices.size());
    for (size_t index = component_begin;
         index < component_end;
         ++index) {
        const uint32_t edge_index =
            component_edges[index].second;
        const auto& edge = edges[edge_index];
        const uint32_t first =
            local_index.at(edge.first_vertex);
        const uint32_t second =
            local_index.at(edge.second_vertex);
        adjacency[first].emplace_back(
            second,
            edge_index);
        adjacency[second].emplace_back(
            first,
            edge_index);
    }

    std::vector<uint32_t> parent(
        vertices.size(),
        no_vertex);
    std::vector<uint32_t> parent_edge(
        vertices.size(),
        no_vertex);
    std::vector<uint32_t> order;
    order.reserve(vertices.size());
    parent[0] = 0;
    order.push_back(0);
    for (size_t cursor = 0;
         cursor < order.size();
         ++cursor) {
        const uint32_t vertex = order[cursor];
        for (const auto& [neighbor, edge_index] :
             adjacency[vertex]) {
            if (parent[neighbor] != no_vertex) {
                continue;
            }
            parent[neighbor] = vertex;
            parent_edge[neighbor] = edge_index;
            order.push_back(neighbor);
        }
    }
    if (order.size() != vertices.size()) {
        throw std::runtime_error(
            "Sparse tree matching component is disconnected");
    }

    struct TreeObjective {
        uint64_t cardinality = 0;
        long double weight = 0.0L;
    };
    const auto objective_is_better =
        [](const TreeObjective& lhs,
           const TreeObjective& rhs) {
            return lhs.cardinality != rhs.cardinality
                ? lhs.cardinality > rhs.cardinality
                : lhs.weight > rhs.weight;
        };

    std::vector<TreeObjective>
        free_at_parent(vertices.size());
    std::vector<TreeObjective>
        matched_to_parent(vertices.size());
    std::vector<uint32_t> chosen_child(
        vertices.size(),
        no_vertex);
    for (auto order_it = order.rbegin();
         order_it != order.rend();
         ++order_it) {
        const uint32_t vertex = *order_it;
        TreeObjective baseline;
        for (const auto& [neighbor, edge_index] :
             adjacency[vertex]) {
            (void)edge_index;
            if (parent[neighbor] != vertex) {
                continue;
            }
            baseline.cardinality +=
                free_at_parent[neighbor]
                    .cardinality;
            baseline.weight +=
                free_at_parent[neighbor]
                    .weight;
        }
        matched_to_parent[vertex] = baseline;
        free_at_parent[vertex] = baseline;
        for (const auto& [child, edge_index] :
             adjacency[vertex]) {
            if (parent[child] != vertex) {
                continue;
            }
            if (baseline.cardinality <
                free_at_parent[child]
                    .cardinality) {
                throw std::runtime_error(
                    "Sparse tree matching cardinality underflow");
            }
            TreeObjective candidate{
                baseline.cardinality -
                    free_at_parent[child]
                        .cardinality +
                    matched_to_parent[child]
                        .cardinality +
                    1,
                baseline.weight -
                    free_at_parent[child]
                        .weight +
                    matched_to_parent[child]
                        .weight +
                    edges[edge_index].weight};
            if (objective_is_better(
                    candidate,
                    free_at_parent[vertex])) {
                free_at_parent[vertex] =
                    candidate;
                chosen_child[vertex] =
                    child;
            }
        }
    }

    SparseMatchingSelection result;
    result.weight =
        free_at_parent.front().weight;
    std::vector<std::pair<uint32_t, bool>>
        reconstruction{{0, false}};
    while (!reconstruction.empty()) {
        const auto [vertex, matched_by_parent] =
            reconstruction.back();
        reconstruction.pop_back();
        const uint32_t selected_child =
            matched_by_parent
            ? no_vertex
            : chosen_child[vertex];
        for (const auto& [child, edge_index] :
             adjacency[vertex]) {
            if (parent[child] != vertex) {
                continue;
            }
            const bool child_matched =
                child == selected_child;
            if (child_matched) {
                result.payloads.push_back(
                    edges[edge_index].payload);
            }
            reconstruction.emplace_back(
                child,
                child_matched);
        }
    }
    if (result.payloads.size() !=
        free_at_parent.front().cardinality) {
        throw std::runtime_error(
            "Sparse tree matching reconstruction "
            "cardinality mismatch");
    }
    std::sort(
        result.payloads.begin(),
        result.payloads.end());
    return result;
}

std::vector<uint32_t> solveSparseMaximumWeightMatching(
    uint32_t vertex_count,
    const std::vector<SparseMatchingEdge>& edges) {
    if (edges.empty()) {
        return {};
    }
    constexpr uint32_t no_edge =
        std::numeric_limits<uint32_t>::max();
    std::vector<uint32_t> parent(vertex_count);
    std::iota(parent.begin(), parent.end(), 0);
    auto find_root = [&](uint32_t value) {
        uint32_t root = value;
        while (parent[root] != root) {
            root = parent[root];
        }
        while (parent[value] != value) {
            const uint32_t next = parent[value];
            parent[value] = root;
            value = next;
        }
        return root;
    };
    auto unite = [&](uint32_t lhs, uint32_t rhs) {
        lhs = find_root(lhs);
        rhs = find_root(rhs);
        if (lhs == rhs) {
            return;
        }
        if (lhs > rhs) {
            std::swap(lhs, rhs);
        }
        parent[rhs] = lhs;
    };

    std::vector<uint32_t> degree(vertex_count, 0);
    std::vector<std::array<uint32_t, 2>> incident(
        vertex_count,
        std::array<uint32_t, 2>{no_edge, no_edge});
    for (uint32_t edge_index = 0;
         edge_index < edges.size();
         ++edge_index) {
        const auto& edge = edges[edge_index];
        if (edge.first_vertex >= vertex_count ||
            edge.second_vertex >= vertex_count ||
            edge.first_vertex == edge.second_vertex) {
            throw std::invalid_argument(
                "Sparse matching edge has invalid vertices");
        }
        unite(edge.first_vertex, edge.second_vertex);
        for (uint32_t vertex :
             {edge.first_vertex, edge.second_vertex}) {
            if (degree[vertex] < 2) {
                incident[vertex][degree[vertex]] =
                    edge_index;
            }
            ++degree[vertex];
        }
    }

    std::vector<std::pair<uint32_t, uint32_t>>
        component_edges;
    component_edges.reserve(edges.size());
    for (uint32_t edge_index = 0;
         edge_index < edges.size();
         ++edge_index) {
        component_edges.emplace_back(
            find_root(edges[edge_index].first_vertex),
            edge_index);
    }
    std::sort(
        component_edges.begin(),
        component_edges.end());

    auto solve_linear =
        [&](const std::vector<uint32_t>& ordered_edges,
            size_t begin,
            size_t end) {
            const size_t count = end - begin;
            std::vector<uint32_t> best_cardinality(
                count + 1,
                0);
            std::vector<long double> best_weight(
                count + 1,
                0.0L);
            std::vector<uint8_t> take(
                count + 1,
                0);
            for (size_t prefix = 1;
                 prefix <= count;
                 ++prefix) {
                const uint32_t include_cardinality =
                    1U +
                    (prefix > 1
                         ? best_cardinality[prefix - 2]
                         : 0U);
                const long double include_weight =
                    edges[ordered_edges[
                              begin + prefix - 1]]
                        .weight +
                    (prefix > 1
                         ? best_weight[prefix - 2]
                         : 0.0L);
                const uint32_t exclude_cardinality =
                    best_cardinality[prefix - 1];
                const long double exclude_weight =
                    best_weight[prefix - 1];
                if (include_cardinality >
                        exclude_cardinality ||
                    (include_cardinality ==
                         exclude_cardinality &&
                     include_weight >
                         exclude_weight)) {
                    best_cardinality[prefix] =
                        include_cardinality;
                    best_weight[prefix] =
                        include_weight;
                    take[prefix] = 1;
                } else {
                    best_cardinality[prefix] =
                        exclude_cardinality;
                    best_weight[prefix] =
                        exclude_weight;
                }
            }
            SparseMatchingSelection selection;
            selection.weight = best_weight[count];
            size_t prefix = count;
            while (prefix != 0) {
                if (!take[prefix]) {
                    --prefix;
                    continue;
                }
                selection.payloads.push_back(
                    edges[ordered_edges[
                              begin + prefix - 1]]
                        .payload);
                prefix = prefix > 1
                             ? prefix - 2
                             : 0;
            }
            std::sort(
                selection.payloads.begin(),
                selection.payloads.end());
            return selection;
        };

    std::vector<uint32_t> selected_payloads;
    size_t singleton_components = 0;
    size_t degree_two_components = 0;
    size_t tree_components = 0;
    size_t blossom_components = 0;
    size_t maximum_blossom_vertices = 0;
    size_t component_begin = 0;
    while (component_begin <
           component_edges.size()) {
        size_t component_end =
            component_begin + 1;
        while (component_end <
                   component_edges.size() &&
               component_edges[component_end].first ==
                   component_edges[component_begin].first) {
            ++component_end;
        }
        if (component_end - component_begin == 1) {
            ++singleton_components;
            selected_payloads.push_back(
                edges[component_edges[
                          component_begin]
                          .second]
                    .payload);
            component_begin = component_end;
            continue;
        }

        bool degree_at_most_two = true;
        uint32_t start_vertex =
            edges[component_edges[
                      component_begin]
                      .second]
                .first_vertex;
        for (size_t index = component_begin;
             index < component_end;
             ++index) {
            const auto& edge =
                edges[component_edges[index].second];
            for (uint32_t vertex :
                 {edge.first_vertex,
                  edge.second_vertex}) {
                if (degree[vertex] > 2) {
                    degree_at_most_two = false;
                } else if (
                    degree[vertex] == 1 &&
                    (degree[start_vertex] != 1 ||
                     vertex < start_vertex)) {
                    start_vertex = vertex;
                }
            }
        }

        SparseMatchingSelection selection;
        if (degree_at_most_two) {
            ++degree_two_components;
            const bool is_cycle =
                degree[start_vertex] == 2;
            std::vector<uint32_t> ordered_edges;
            ordered_edges.reserve(
                component_end - component_begin);
            uint32_t previous_edge = no_edge;
            uint32_t current_vertex = start_vertex;
            while (ordered_edges.size() <
                   component_end - component_begin) {
                uint32_t next_edge =
                    incident[current_vertex][0] !=
                            previous_edge
                        ? incident[current_vertex][0]
                        : incident[current_vertex][1];
                if (next_edge == no_edge) {
                    break;
                }
                ordered_edges.push_back(next_edge);
                const auto& edge = edges[next_edge];
                current_vertex =
                    edge.first_vertex == current_vertex
                        ? edge.second_vertex
                        : edge.first_vertex;
                previous_edge = next_edge;
            }
            if (ordered_edges.size() !=
                component_end - component_begin) {
                throw std::runtime_error(
                    "Sparse degree-two matching component traversal failed");
            }
            if (!is_cycle) {
                selection = solve_linear(
                    ordered_edges,
                    0,
                    ordered_edges.size());
            } else {
                SparseMatchingSelection exclude_last =
                    solve_linear(
                        ordered_edges,
                        0,
                        ordered_edges.size() - 1);
                SparseMatchingSelection include_last =
                    solve_linear(
                        ordered_edges,
                        1,
                        ordered_edges.size() - 2);
                include_last.weight +=
                    edges[ordered_edges.back()].weight;
                include_last.payloads.push_back(
                    edges[ordered_edges.back()].payload);
                std::sort(
                    include_last.payloads.begin(),
                    include_last.payloads.end());
                selection = sparseSelectionIsBetter(
                                include_last,
                                exclude_last)
                                ? std::move(include_last)
                                : std::move(exclude_last);
            }
        } else {
            std::vector<uint32_t> vertices;
            vertices.reserve(
                (component_end - component_begin) *
                2);
            for (size_t index = component_begin;
                 index < component_end;
                 ++index) {
                const auto& edge =
                    edges[component_edges[index].second];
                vertices.push_back(edge.first_vertex);
                vertices.push_back(edge.second_vertex);
            }
            std::sort(vertices.begin(), vertices.end());
            vertices.erase(
                std::unique(
                    vertices.begin(),
                    vertices.end()),
                vertices.end());
            if (component_end -
                        component_begin +
                    1 ==
                vertices.size()) {
                ++tree_components;
                const auto tree_begin =
                    std::chrono::steady_clock::now();
                if (vertices.size() >= 64) {
                    spdlog::info(
                        "HAL ancestral sparse matching started tree "
                        "component with {} vertices and {} edges",
                        vertices.size(),
                        component_end - component_begin);
                }
                selection =
                    solveTreeMaximumWeightMatching(
                        vertices,
                        component_edges,
                        component_begin,
                        component_end,
                        edges);
                if (vertices.size() >= 64) {
                    spdlog::info(
                        "HAL ancestral sparse matching finished tree "
                        "component with {} vertices in {} ms",
                        vertices.size(),
                        std::chrono::duration_cast<
                            std::chrono::milliseconds>(
                            std::chrono::steady_clock::now() -
                            tree_begin)
                            .count());
                }
            } else {
                const auto blossom_begin =
                    std::chrono::steady_clock::now();
                if (vertices.size() >= 64) {
                    spdlog::info(
                        "HAL ancestral sparse matching started exact "
                        "blossom component with {} vertices and {} edges",
                        vertices.size(),
                        component_end - component_begin);
                }
                ++blossom_components;
                maximum_blossom_vertices =
                    std::max(
                        maximum_blossom_vertices,
                        vertices.size());
                constexpr size_t
                    maximum_blossom_component_vertices =
                        2048;
                if (vertices.size() >
                    maximum_blossom_component_vertices) {
                    throw std::runtime_error(
                        "Ancestral matching component exceeds the exact sparse-topology limit");
                }

                int minimum_scale_exponent =
                    std::numeric_limits<int>::max();
                int maximum_scale_exponent =
                    std::numeric_limits<int>::min();
                bool have_positive_weight = false;
                for (size_t index = component_begin;
                     index < component_end;
                     ++index) {
                    const auto binary =
                        decomposeBinaryLongDouble(
                            edges[
                                component_edges[index]
                                    .second]
                                .weight);
                    if (binary.significand == 0) {
                        continue;
                    }
                    have_positive_weight = true;
                    minimum_scale_exponent =
                        std::min(
                            minimum_scale_exponent,
                            binary.scale_exponent);
                    maximum_scale_exponent =
                        std::max(
                            maximum_scale_exponent,
                            binary.scale_exponent);
                }
                if (!have_positive_weight) {
                    minimum_scale_exponent = 0;
                    maximum_scale_exponent = 0;
                }
                size_t edge_count_bits = 0;
                for (size_t count =
                         component_end -
                         component_begin;
                     count != 0;
                     count >>= 1U) {
                    ++edge_count_bits;
                }
                const size_t required_bits =
                    static_cast<size_t>(
                        std::numeric_limits<
                            long double>::digits) +
                    static_cast<size_t>(
                        maximum_scale_exponent -
                        minimum_scale_exponent) +
                    edge_count_bits +
                    8;
                if (required_bits <= 62) {
                    selection =
                        solveExactBlossomMatching<
                            int64_t>(
                            vertices,
                            component_edges,
                            component_begin,
                            component_end,
                            edges,
                            minimum_scale_exponent);
                } else if (required_bits <= 126) {
                    selection =
                        solveExactBlossomMatching<
                            __int128_t>(
                            vertices,
                            component_edges,
                            component_begin,
                            component_end,
                            edges,
                            minimum_scale_exponent);
                } else {
                    constexpr size_t
                        wide_weight_bits = 32768;
                    if (required_bits >
                        wide_weight_bits - 8) {
                        throw std::overflow_error(
                            "Ancestral matching exact weight exceeds "
                            "the supported binary exponent range");
                    }
                    using WideExactWeight =
                        boost::multiprecision::number<
                            boost::multiprecision::
                                cpp_int_backend<
                                    wide_weight_bits,
                                    wide_weight_bits,
                                    boost::multiprecision::
                                        signed_magnitude,
                                    boost::multiprecision::
                                        unchecked,
                                    void>>;
                    selection =
                        solveExactBlossomMatching<
                            WideExactWeight>(
                            vertices,
                            component_edges,
                            component_begin,
                            component_end,
                            edges,
                            minimum_scale_exponent);
                }
                if (vertices.size() >= 64) {
                    spdlog::info(
                        "HAL ancestral sparse matching finished exact "
                        "blossom component with {} vertices in {} ms",
                        vertices.size(),
                        std::chrono::duration_cast<
                            std::chrono::milliseconds>(
                            std::chrono::steady_clock::now() -
                            blossom_begin)
                            .count());
                }
            }
        }
        selected_payloads.insert(
            selected_payloads.end(),
            selection.payloads.begin(),
            selection.payloads.end());
        component_begin = component_end;
    }
    std::sort(
        selected_payloads.begin(),
        selected_payloads.end());
    spdlog::info(
        "HAL ancestral sparse matching solved {} edges in {} "
        "singleton, {} degree-two, {} tree, and {} blossom "
        "components (largest blossom {} vertices)",
        edges.size(),
        singleton_components,
        degree_two_components,
        tree_components,
        blossom_components,
        maximum_blossom_vertices);
    return selected_payloads;
}

}  // namespace

template<typename EdgeIndices, typename OrderKeyFor>
PathCoverResult buildMaximumCardinalityWeightPathCoverDetailedImpl(
    OccurrenceIdView run_ids,
    const std::vector<EdgeSupport>& edges,
    EdgeIndices edge_indices,
    const OrderKeyFor& order_key_for,
    ExportStats* stats) {

    PathCoverResult result;
    if (run_ids.size() == 0) {
        return result;
    }

    auto run_less = [&](uint64_t lhs, uint64_t rhs) {
        const auto lhs_key = order_key_for(lhs);
        const auto rhs_key = order_key_for(rhs);
        if (!lhs_key || !rhs_key) {
            return lhs < rhs;
        }
        return std::tie(
                   lhs_key->block_id,
                   lhs_key->col_beg,
                   lhs) <
               std::tie(
                   rhs_key->block_id,
                   rhs_key->col_beg,
                   rhs);
    };
    std::vector<uint64_t> sorted_runs;
    if (run_ids.isDense()) {
        if (run_ids.dense_count - 1 >
            std::numeric_limits<OccurrenceId>::max() -
                run_ids.dense_first) {
            throw std::overflow_error(
                "Dense occurrence ID range overflows");
        }
        sorted_runs.resize(run_ids.dense_count);
        std::iota(
            sorted_runs.begin(),
            sorted_runs.end(),
            run_ids.dense_first);
    } else {
        sorted_runs.assign(
            run_ids.explicit_ids.begin(),
            run_ids.explicit_ids.end());
    }
    // Dense IDs are assigned as the parent walks its ordered column runs.
    // Verify that the caller's order keys agree before using the arithmetic rank.
    const bool dense_in_key_order = run_ids.isDense() &&
        std::is_sorted(sorted_runs.begin(), sorted_runs.end(), run_less);
    if (!dense_in_key_order) {
        std::sort(sorted_runs.begin(), sorted_runs.end(), run_less);
    }
    if (std::adjacent_find(sorted_runs.begin(), sorted_runs.end()) != sorted_runs.end()) {
        throw std::runtime_error("Duplicate run id in maximum-weight path cover");
    }
    if (sorted_runs.size() >
        static_cast<size_t>(std::numeric_limits<uint32_t>::max() / 2U)) {
        throw std::overflow_error("Too many runs for ancestral extremity matching");
    }

    const uint32_t run_count = static_cast<uint32_t>(sorted_runs.size());
    const uint32_t endpoint_count = run_count * 2U;
    const uint64_t minimum_run_id =
        *std::min_element(
            sorted_runs.begin(),
            sorted_runs.end());
    const uint64_t maximum_run_id =
        *std::max_element(
            sorted_runs.begin(),
            sorted_runs.end());
    const bool use_dense_index =
        maximum_run_id - minimum_run_id <
        static_cast<uint64_t>(sorted_runs.size()) * 2;
    std::vector<int64_t> edge_by_endpoint;
    struct CandidateEdge {
        uint32_t first_endpoint = 0;
        uint32_t second_endpoint = 0;
        uint32_t child_support = 0;
        uint64_t occurrence_support = 0;
        long double weighted_support = 0.0L;
    };

    std::vector<CandidateEdge> candidates;
    candidates.reserve(edge_indices.size());
    {
        std::vector<uint32_t> dense_run_index;
        std::unordered_map<uint64_t, uint32_t>
            sparse_run_index;
        if (use_dense_index && !dense_in_key_order) {
            dense_run_index.assign(
                static_cast<size_t>(
                    maximum_run_id - minimum_run_id + 1),
                kMissingDenseIndex);
        } else if (!use_dense_index) {
            sparse_run_index.reserve(sorted_runs.size());
        }
        for (uint32_t index = 0; !dense_in_key_order && index < run_count; ++index) {
            if (use_dense_index) {
                dense_run_index[
                    static_cast<size_t>(
                        sorted_runs[index] -
                        minimum_run_id)] = index;
            } else {
                sparse_run_index.emplace(
                    sorted_runs[index],
                    index);
            }
        }
        const auto run_index_for =
            [&](uint64_t run_id)
                -> std::optional<uint32_t> {
                if (use_dense_index) {
                    if (run_id < minimum_run_id ||
                        run_id > maximum_run_id) {
                        return std::nullopt;
                    }
                    if (dense_in_key_order) {
                        return static_cast<uint32_t>(run_id - minimum_run_id);
                    }
                    const uint32_t value =
                        dense_run_index[
                            static_cast<size_t>(
                                run_id -
                                minimum_run_id)];
                    return value == kMissingDenseIndex
                               ? std::nullopt
                               : std::optional<uint32_t>(
                                     value);
                }
                const auto it =
                    sparse_run_index.find(run_id);
                return it == sparse_run_index.end()
                           ? std::nullopt
                           : std::optional<uint32_t>(
                                 it->second);
            };

        for (size_t edge_position = 0;
             edge_position < edge_indices.size();
             ++edge_position) {
            const uint64_t edge_index =
                edge_indices[edge_position];
            if (edge_index >= edges.size()) {
                throw std::out_of_range(
                    "Ancestral edge index is outside its source vector");
            }
            const auto& edge = edges[edge_index];
            const auto from_index =
                run_index_for(edge.from);
            const auto to_index =
                run_index_for(edge.to);
            if (!from_index || !to_index) {
                continue;
            }
            if (edge.from == edge.to) {
                throw std::runtime_error(
                    "Self adjacency in ancestral thread evidence for run " +
                    std::to_string(edge.from));
            }
            if (edge.supporting_children.empty() &&
                edge.occurrence_support == 0) {
                continue;
            }

            uint32_t first_endpoint =
                *from_index * 2U +
                (edge.from_forward_to_canonical ? 1U : 0U);
            uint32_t second_endpoint =
                *to_index * 2U +
                (edge.to_forward_to_canonical ? 0U : 1U);
            if (second_endpoint < first_endpoint) {
                std::swap(first_endpoint, second_endpoint);
            }
            candidates.push_back(CandidateEdge{
                first_endpoint,
                second_endpoint,
                static_cast<uint32_t>(edge.supporting_children.size()),
                edge.occurrence_support,
                edge.weighted_support});
        }
    }
    std::sort(candidates.begin(), candidates.end(), [](const auto& lhs, const auto& rhs) {
        return std::tie(lhs.first_endpoint, lhs.second_endpoint) <
               std::tie(rhs.first_endpoint, rhs.second_endpoint);
    });

    size_t unique_candidate_count = 0;
    for (size_t index = 0;
         index < candidates.size();
         ++index) {
        if (unique_candidate_count != 0 &&
            candidates[unique_candidate_count - 1]
                    .first_endpoint ==
                candidates[index].first_endpoint &&
            candidates[unique_candidate_count - 1]
                    .second_endpoint ==
                candidates[index].second_endpoint) {
            auto& aggregate =
                candidates[unique_candidate_count - 1];
            aggregate.child_support =
                std::max(
                    aggregate.child_support,
                    candidates[index].child_support);
            aggregate.occurrence_support +=
                candidates[index].occurrence_support;
            aggregate.weighted_support +=
                candidates[index].weighted_support;
        } else {
            if (unique_candidate_count != index) {
                candidates[unique_candidate_count] =
                    std::move(candidates[index]);
            }
            ++unique_candidate_count;
        }
    }
    candidates.resize(unique_candidate_count);
    auto candidate_score = [](const CandidateEdge& edge) {
        return edge.weighted_support > 0.0L
                   ? edge.weighted_support
                   : static_cast<long double>(edge.child_support) *
                             1'000'000.0L +
                         static_cast<long double>(
                             edge.occurrence_support);
    };


    {
        std::vector<uint32_t> matched_edges;
        {
            std::vector<SparseMatchingEdge>
                matching_edges;
            matching_edges.reserve(candidates.size());
            for (uint32_t edge_index = 0;
                 edge_index < candidates.size();
                 ++edge_index) {
                const auto& edge =
                    candidates[edge_index];
                matching_edges.push_back(
                    SparseMatchingEdge{
                        edge.first_endpoint,
                        edge.second_endpoint,
                        candidate_score(edge),
                        edge_index});
            }
            matched_edges =
                solveSparseMaximumWeightMatching(
                    endpoint_count,
                    matching_edges);
        }
        std::sort(
            matched_edges.begin(),
            matched_edges.end(),
            [&](uint32_t lhs, uint32_t rhs) {
                const long double lhs_score =
                    candidate_score(
                        candidates[lhs]);
                const long double rhs_score =
                    candidate_score(
                        candidates[rhs]);
                if (lhs_score != rhs_score) {
                    return lhs_score > rhs_score;
                }
                return std::tie(
                           candidates[lhs]
                               .first_endpoint,
                           candidates[lhs]
                               .second_endpoint) <
                       std::tie(
                           candidates[rhs]
                               .first_endpoint,
                           candidates[rhs]
                               .second_endpoint);
            });

        edge_by_endpoint.assign(
            endpoint_count,
            -1);
        std::vector<uint32_t> chain_parent(run_count);
        std::iota(
            chain_parent.begin(),
            chain_parent.end(),
            0);
        auto find_chain_root = [&](uint32_t value) {
            uint32_t root = value;
            while (chain_parent[root] != root) {
                root = chain_parent[root];
            }
            while (chain_parent[value] != value) {
                const uint32_t next =
                    chain_parent[value];
                chain_parent[value] = root;
                value = next;
            }
            return root;
        };
        for (uint32_t edge_index : matched_edges) {
            const auto& edge =
                candidates[edge_index];
            uint32_t first_root = find_chain_root(
                edge.first_endpoint / 2U);
            uint32_t second_root = find_chain_root(
                edge.second_endpoint / 2U);
            if (first_root == second_root) {
                continue;
            }
            if (edge_by_endpoint[
                    edge.first_endpoint] >= 0 ||
                edge_by_endpoint[
                    edge.second_endpoint] >= 0) {
                throw std::runtime_error(
                    "Maximum-weight adjacency matching emitted duplicate extremities");
            }
            if (second_root < first_root) {
                std::swap(first_root, second_root);
            }
            chain_parent[second_root] = first_root;
            edge_by_endpoint[edge.first_endpoint] =
                static_cast<int64_t>(
                    edge.second_endpoint);
            edge_by_endpoint[edge.second_endpoint] =
                static_cast<int64_t>(
                    edge.first_endpoint);
        }
    }
    std::vector<CandidateEdge>().swap(candidates);

    std::vector<uint32_t> start_endpoints;
    start_endpoints.reserve(run_count * 2U);
    for (uint32_t endpoint = 0; endpoint < endpoint_count; ++endpoint) {
        if (edge_by_endpoint[endpoint] < 0) {
            start_endpoints.push_back(endpoint);
        }
    }

    std::vector<uint8_t> visited(run_count, 0);
    result.forward_by_occurrence.reserve(run_count);
    for (uint32_t start_endpoint : start_endpoints) {
        if (visited[start_endpoint / 2U]) {
            continue;
        }
        std::vector<uint64_t> path;
        uint32_t entry_endpoint = start_endpoint;
        while (true) {
            const uint32_t run = entry_endpoint / 2U;
            if (visited[run]) {
                throw std::runtime_error(
                    "Ancestral extremity path cover contains a residual cycle");
            }
            visited[run] = 1;
            const uint64_t run_id = sorted_runs[run];
            path.push_back(run_id);
            result.forward_by_occurrence.emplace(
                run_id,
                (entry_endpoint & 1U) == 0);

            const uint32_t exit_endpoint = entry_endpoint ^ 1U;
            const int64_t adjacent_endpoint =
                edge_by_endpoint[exit_endpoint];
            if (adjacent_endpoint < 0) {
                break;
            }
            entry_endpoint =
                static_cast<uint32_t>(
                    adjacent_endpoint);
        }
        result.paths.push_back(std::move(path));
    }

    if (std::find(visited.begin(), visited.end(), 0) != visited.end()) {
        throw std::runtime_error(
            "Ancestral extremity path cover left an unreachable run");
    }
    std::sort(
        result.paths.begin(),
        result.paths.end(),
        [&](const auto& lhs, const auto& rhs) {
            return run_less(lhs.front(), rhs.front());
        });
    return result;
}

template<typename EdgeIndices, typename OrderKeyFor>
PathCoverResult buildMaximumCardinalityWeightPathCoverDetailedImpl(
    const std::vector<uint64_t>& run_ids,
    const std::vector<EdgeSupport>& edges,
    EdgeIndices edge_indices,
    const OrderKeyFor& order_key_for,
    ExportStats* stats) {
    return buildMaximumCardinalityWeightPathCoverDetailedImpl(
        OccurrenceIdView::explicitList(run_ids),
        edges,
        edge_indices,
        order_key_for,
        stats);
}


std::vector<std::vector<uint64_t>> buildMaximumCardinalityWeightPathCover(
    const std::vector<uint64_t>& run_ids,
    const std::vector<EdgeSupport>& edges,
    const std::unordered_map<uint64_t, RunOrderKey>& run_order_keys,
    ExportStats* stats) {
    const auto lookup =
        [&](uint64_t run_id)
            -> std::optional<RunOrderKey> {
            const auto it =
                run_order_keys.find(run_id);
            return it == run_order_keys.end()
                       ? std::nullopt
                       : std::optional<RunOrderKey>(
                             it->second);
        };
    return buildMaximumCardinalityWeightPathCoverDetailedImpl(
               run_ids,
               edges,
               ImplicitEdgeIndexView(edges.size()),
               lookup,
               stats)
        .paths;
}

template<typename OrderKeyFor>
AncestralSequenceAssembly buildAncestralSequenceAssemblyImpl(
    OccurrenceIdView occurrence_ids,
    const std::vector<EdgeSupport>& edges,
    const OrderKeyFor& order_key_for,
    const std::vector<TerminalEndSupport>& terminal_ends,
    uint32_t scaffold_gap_length,
    ExportStats* stats) {
    if (scaffold_gap_length == 0) {
        throw std::invalid_argument(
            "Reference indirect gaps must contain at least one base");
    }

    using EndKey = std::pair<OccurrenceId, uint8_t>;
    using EndPairKey = std::pair<EndKey, EndKey>;
    auto canonical_end_pair = [](EndKey first,
                                 EndKey second) {
        if (second < first) {
            std::swap(first, second);
        }
        return EndPairKey{first, second};
    };
    auto edge_ends = [&](const EdgeSupport& edge) {
        return canonical_end_pair(
            EndKey{
                edge.from,
                static_cast<uint8_t>(
                    edge.from_forward_to_canonical
                        ? OccurrenceEndSide::RIGHT
                        : OccurrenceEndSide::LEFT)},
            EndKey{
                edge.to,
                static_cast<uint8_t>(
                    edge.to_forward_to_canonical
                        ? OccurrenceEndSide::LEFT
                        : OccurrenceEndSide::RIGHT)});
    };

    const bool occurrence_ids_sorted =
        occurrence_ids.isDense() ||
        std::is_sorted(
            occurrence_ids.explicit_ids.begin(),
            occurrence_ids.explicit_ids.end());
    std::unordered_set<OccurrenceId>
        sparse_occurrence_set;
    if (!occurrence_ids.isDense() &&
        !occurrence_ids_sorted) {
        sparse_occurrence_set.insert(
            occurrence_ids.explicit_ids.begin(),
            occurrence_ids.explicit_ids.end());
    }
    const auto contains_occurrence =
        [&](OccurrenceId occurrence_id) {
            if (occurrence_ids.isDense()) {
                return occurrence_id >=
                           occurrence_ids.dense_first &&
                       occurrence_id -
                               occurrence_ids.dense_first <
                           occurrence_ids.dense_count;
            }
            return occurrence_ids_sorted
                       ? std::binary_search(
                             occurrence_ids.explicit_ids.begin(),
                             occurrence_ids.explicit_ids.end(),
                             occurrence_id)
                       : sparse_occurrence_set
                             .contains(occurrence_id);
        };
    std::map<EndKey, std::set<int>>
        terminal_children;
    for (const auto& terminal : terminal_ends) {
        if (!contains_occurrence(
                terminal.end.occurrence_id)) {
            throw std::invalid_argument(
                "Terminal evidence references an unknown ancestor occurrence");
        }
        auto& children = terminal_children[EndKey{
            terminal.end.occurrence_id,
            static_cast<uint8_t>(terminal.end.side)}];
        children.insert(
            terminal.supporting_lineages.begin(),
            terminal.supporting_lineages.end());
    }
    std::set<EndKey> confirmed_terminal_ends;
    for (const auto& [end, children] :
         terminal_children) {
        if (children.size() >= 2) {
            confirmed_terminal_ends.insert(end);
        }
    }

    PathCoverResult paths;
    AncestralSequenceAssembly assembly;
    uint64_t direct_join_count = 0;
    uint64_t indirect_join_count = 0;
    uint64_t gap_bases = 0;
    auto materialize_paths = [&]<typename EdgeIndex>() {
        std::vector<EdgeIndex> admissible_edges;
        admissible_edges.reserve(edges.size());
        auto evidence_is_better =
            [](const EdgeSupport& lhs,
               const EdgeSupport& rhs) {
                if (lhs.weighted_support !=
                    rhs.weighted_support) {
                    return lhs.weighted_support >
                           rhs.weighted_support;
                }
                if (lhs.supporting_children.size() !=
                    rhs.supporting_children.size()) {
                    return lhs.supporting_children.size() >
                           rhs.supporting_children.size();
                }
                if (lhs.occurrence_support !=
                    rhs.occurrence_support) {
                    return lhs.occurrence_support >
                           rhs.occurrence_support;
                }
                return lhs.minimum_gap <
                       rhs.minimum_gap;
            };
        for (size_t edge_index = 0;
             edge_index < edges.size();
             ++edge_index) {
            const auto& edge = edges[edge_index];
            const auto ends = edge_ends(edge);
            if (confirmed_terminal_ends.contains(
                    ends.first) ||
                confirmed_terminal_ends.contains(
                    ends.second)) {
                continue;
            }
            admissible_edges.push_back(
                static_cast<EdgeIndex>(edge_index));
        }

        paths =
            buildMaximumCardinalityWeightPathCoverDetailedImpl(
                occurrence_ids,
                edges,
                EdgeIndexView<EdgeIndex>(
                    admissible_edges),
                order_key_for,
                nullptr);
        assembly.forward_by_occurrence = std::move(paths.forward_by_occurrence);
        const bool dense = occurrence_ids.isDense();
        constexpr size_t no_evidence = std::numeric_limits<size_t>::max();
        std::vector<size_t> best_by_previous;
        if (dense) {
            // The matching and its path order are already fixed. Index only
            // their directed joins, then examine every admissible witness in
            // original order (the old tie break for identical end pairs).
            const auto first = occurrence_ids.dense_first;
            const size_t count = occurrence_ids.dense_count;
            const auto endpoint = [first](OccurrenceId id, bool right) {
                return 2U * static_cast<uint32_t>(id - first) + unsigned(right);
            };
            std::vector<uint32_t> successor(2 * count, kMissingDenseIndex);
            best_by_previous.assign(count, no_evidence);
            for (const auto& path : paths.paths) {
                for (size_t i = 1; i < path.size(); ++i) {
                    const auto from = path[i - 1];
                    const auto to = path[i];
                    successor[endpoint(from, assembly.forward_by_occurrence.at(from))] =
                        endpoint(to, !assembly.forward_by_occurrence.at(to));
                }
            }
            for (EdgeIndex index : admissible_edges) {
                const auto& edge = edges[index];
                if (!contains_occurrence(edge.from) || !contains_occurrence(edge.to)) continue;
                auto a = endpoint(edge.from, edge.from_forward_to_canonical);
                auto b = endpoint(edge.to, !edge.to_forward_to_canonical);
                if (successor[a] != b) {
                    if (successor[b] != a) continue;
                    std::swap(a, b);
                }
                size_t& best = best_by_previous[a / 2U];
                if (best == no_evidence || evidence_is_better(edge, edges[best])) best = index;
            }
        } else {
            std::sort(
                admissible_edges.begin(),
                admissible_edges.end(),
                [&](EdgeIndex lhs,
                    EdgeIndex rhs) {
                    const EndPairKey lhs_ends =
                        edge_ends(edges[lhs]);
                    const EndPairKey rhs_ends =
                        edge_ends(edges[rhs]);
                    if (lhs_ends != rhs_ends) {
                        return lhs_ends < rhs_ends;
                    }
                    return lhs < rhs;
                });
        }
        const auto evidence_for = [&](OccurrenceId previous, OccurrenceId current) -> const EdgeSupport& {
            if (dense) {
                const size_t best = best_by_previous[previous - occurrence_ids.dense_first];
                if (best == no_evidence) {
                    throw std::runtime_error("Evidence-constrained path cover selected an unsupported join");
                }
                return edges[best];
            }
            const EndPairKey ends = canonical_end_pair(
                EndKey{previous, uint8_t(assembly.forward_by_occurrence.at(previous)
                        ? OccurrenceEndSide::RIGHT : OccurrenceEndSide::LEFT)},
                EndKey{current, uint8_t(assembly.forward_by_occurrence.at(current)
                        ? OccurrenceEndSide::LEFT : OccurrenceEndSide::RIGHT)});
            auto it = std::lower_bound(admissible_edges.begin(), admissible_edges.end(), ends,
                [&](EdgeIndex i, const EndPairKey& candidate) { return edge_ends(edges[i]) < candidate; });
            if (it == admissible_edges.end() || edge_ends(edges[*it]) != ends) {
                throw std::runtime_error("Evidence-constrained path cover selected an unsupported join");
            }
            const EdgeSupport* best = &edges[*it];
            for (++it; it != admissible_edges.end() && edge_ends(edges[*it]) == ends; ++it) {
                if (evidence_is_better(edges[*it], *best)) best = &edges[*it];
            }
            return *best;
        };
        for (auto& path : paths.paths) {
            if (path.empty()) {
                throw std::runtime_error(
                    "Evidence-constrained path cover emitted an empty path");
            }
            AncestralSequencePath sequence;
            sequence.path = std::move(path);
            sequence.joins.reserve(
                sequence.path.size() - 1);
            for (size_t index = 0;
                 index < sequence.path.size();
                 ++index) {
                const OccurrenceId occurrence_id =
                    sequence.path[index];
                if (index == 0) {
                    continue;
                }
                const OccurrenceId previous =
                    sequence.path[index - 1];
                const EdgeSupport& edge = evidence_for(previous, occurrence_id);
                if (edge.minimum_gap == 0) {
                    sequence.joins.push_back(
                        ReferenceJoin{
                            ReferenceJoinKind::DIRECT,
                            0,
                            edge.weighted_support});
                    ++direct_join_count;
                } else {
                    sequence.joins.push_back(
                        ReferenceJoin{
                            ReferenceJoinKind::INDIRECT,
                            scaffold_gap_length,
                            edge.weighted_support});
                    ++indirect_join_count;
                    gap_bases += scaffold_gap_length;
                }
            }
            assembly.sequences.push_back(
                std::move(sequence));
        }
    };
    if (edges.empty() ||
        edges.size() - 1 <=
            std::numeric_limits<uint32_t>::max()) {
        materialize_paths.template operator()<uint32_t>();
    } else {
        materialize_paths.template operator()<uint64_t>();
    }

    if (stats != nullptr) {
        stats->path_vertex_count +=
            occurrence_ids.size();
        stats->terminal_end_candidate_count +=
            terminal_children.size();
        stats->confirmed_terminal_end_count +=
            confirmed_terminal_ends.size();
        stats->candidate_adjacency_count +=
            edges.size();
        stats->reference_interval_count +=
            assembly.sequences.size();
        stats->supported_join_count +=
            direct_join_count +
            indirect_join_count;
        stats->direct_join_count +=
            direct_join_count;
        stats->indirect_join_count +=
            indirect_join_count;
        stats->scaffold_gap_bases +=
            gap_bases;
    }
    return assembly;
}

template<typename OrderKeyFor>
AncestralSequenceAssembly buildAncestralSequenceAssemblyImpl(
    const std::vector<uint64_t>& occurrence_ids,
    const std::vector<EdgeSupport>& edges,
    const OrderKeyFor& order_key_for,
    const std::vector<TerminalEndSupport>& terminal_ends,
    uint32_t scaffold_gap_length,
    ExportStats* stats) {
    return buildAncestralSequenceAssemblyImpl(
        OccurrenceIdView::explicitList(
            occurrence_ids),
        edges,
        order_key_for,
        terminal_ends,
        scaffold_gap_length,
        stats);
}
AncestralSequenceAssembly buildAncestralSequenceAssembly(
    const std::vector<uint64_t>& occurrence_ids,
    const std::vector<EdgeSupport>& edges,
    const std::unordered_map<uint64_t, RunOrderKey>&
        occurrence_order_keys,
    const std::vector<TerminalEndSupport>& terminal_ends,
    uint32_t scaffold_gap_length,
    ExportStats* stats) {
    const auto lookup =
        [&](uint64_t occurrence_id)
            -> std::optional<RunOrderKey> {
            const auto it =
                occurrence_order_keys.find(
                    occurrence_id);
            return it ==
                           occurrence_order_keys.end()
                       ? std::nullopt
                       : std::optional<RunOrderKey>(
                             it->second);
        };
    return buildAncestralSequenceAssemblyImpl(
        occurrence_ids,
        edges,
        lookup,
        terminal_ends,
        scaffold_gap_length,
        stats);
}



std::vector<GenomeSequenceName> buildOutputSequenceOrder(
    const std::vector<std::string>& genome_order,
    const std::vector<GenomeSequenceName>& genome_sequences) {

    std::unordered_map<std::string, size_t> genome_rank;
    genome_rank.reserve(genome_order.size());
    for (size_t i = 0; i < genome_order.size(); ++i) {
        genome_rank.emplace(genome_order[i], i);
    }

    std::vector<GenomeSequenceName> ordered = genome_sequences;
    std::sort(ordered.begin(), ordered.end(), [&](const auto& lhs, const auto& rhs) {
        auto lhs_rank_it = genome_rank.find(lhs.first);
        auto rhs_rank_it = genome_rank.find(rhs.first);
        if (lhs_rank_it == genome_rank.end()) {
            throw std::runtime_error("Unknown genome in output ordering: " + lhs.first);
        }
        if (rhs_rank_it == genome_rank.end()) {
            throw std::runtime_error("Unknown genome in output ordering: " + rhs.first);
        }
        if (lhs_rank_it->second != rhs_rank_it->second) {
            return lhs_rank_it->second < rhs_rank_it->second;
        }
        return lhs.second < rhs.second;
    });

    return ordered;
}

void exportToHal(
    const PreparedExportInput& prepared,
    const std::filesystem::path& hal_path,
    const std::map<SpeciesName, SeqPro::SharedManagerVariant>& seqpro_managers,
    NewickParser parser,
    const std::string& root_name,
    const SoftMask::IndexMap& softmask_indexes,
    const ExportConfig& config,
    ExportStats* stats_out) {

    ExportStats local_stats;
    using Clock = std::chrono::steady_clock;

    if (parser.getNodes().empty()) {
        throw std::runtime_error("HAL export requires a non-empty Newick tree");
    }
    if (seqpro_managers.empty()) {
        throw std::runtime_error("HAL export requires non-empty sequence managers");
    }
    validatePreparedManagers(
        prepared,
        seqpro_managers);
    rejectDirectoryOutput(hal_path);
    if (softmask_indexes.size() != seqpro_managers.size()) {
        throw std::runtime_error(
            "HAL export requires one soft-mask index per leaf genome");
    }
    for (const auto& [species, unused_manager] : seqpro_managers) {
        (void)unused_manager;
        const auto softmask_it = softmask_indexes.find(species);
        if (softmask_it == softmask_indexes.end() || !softmask_it->second) {
            throw std::runtime_error(
                "Missing soft-mask index for leaf genome: " + species);
        }
    }
    if (!(config.proportion_unaligned_bases_for_new_chromosome >= 0.0 &&
          config.proportion_unaligned_bases_for_new_chromosome <= 1.0))
        throw std::invalid_argument("Skeleton novelty fraction must be in [0, 1]");
    if (config.adjacency_theta < 0.0 ||
        config.adjacency_theta > 1.0) {
        throw std::invalid_argument(
            "HAL adjacency theta must be in [0, 1]");
    }
    if (config.phylogenetic_phi < 0.0) {
        throw std::invalid_argument(
            "HAL phylogenetic phi must be non-negative");
    }
    if (config.scaffold_gap_length == 0) {
        throw std::invalid_argument(
            "HAL scaffold gap length must be positive");
    }
    if (normalizeRootNode(parser, root_name)) {
        spdlog::info("HAL export inserted or named the phylogeny root");
    }
    validateLeafNamesExact(parser, seqpro_managers);
    TreeMeta tree = buildTreeMeta(parser);
    local_stats.internal_node_count = tree.internal_postorder.size();
    validatePreparedSoftmaskCoverage(
        prepared,
        softmask_indexes);

    local_stats.block_count =
        prepared.records().size();
    local_stats.msa_count =
        prepared.records().size();
    local_stats.build_msa_ms = 0;
    RunStorage run_storage;
    auto build_runs_begin = Clock::now();
    auto prepared_runs =
        prepareCommonColumnRuns(
            prepared,
            tree,
            run_storage);
    auto runs = std::move(prepared_runs.runs);
    const auto& preparation =
        prepared_runs.stats;
    logHalMemory(
        prepared_runs.reused_cache
            ? "common-runs-reused"
            : "common-runs-built",
        runs.size(),
        0);
    restoreSelectedRunSoftmask(
        runs,
        run_storage,
        softmask_indexes,
        preparation.source_lengths_valid,
        config.parallel_threads);
    const auto normalization =
        normalizeForConsumer(
            prepared, runs,
            tree);
    FlatLeafSpanStorage flat_spans;
    compactRuns(
        runs,
        run_storage,
        flat_spans,
        prepared.spoolPath().parent_path());
    local_stats.run_count = runs.size();
    for (const auto& run : runs) {
        local_stats.observed_occurrence_count +=
            run.leaf_spans.size();
    }
    spdlog::info(
        "HAL export split {} elementary column runs; selected {}/{} "
        "secondary runs for the coordinate-consistent maximum-support "
        "forest ({} conflicting and {} redundant runs rejected, {} bp), "
        "then normalized to {} runs across {} overlapping homology "
        "components ({} overlap constraints, {} duplicate leaf "
        "occurrences removed)",
        preparation.projected_run_count,
        preparation.secondary_accepted_runs,
        preparation.secondary_candidate_runs,
        preparation.secondary_conflict_rejected_runs,
        preparation.secondary_redundant_runs,
        preparation.secondary_rejected_bases,
        normalization.output_runs,
        normalization.connected_components,
        normalization.overlap_constraints,
        normalization.duplicate_leaf_occurrences);
    checkManagerSequenceLengths(seqpro_managers);
    local_stats.build_runs_ms = static_cast<uint64_t>(
        std::chrono::duration_cast<std::chrono::milliseconds>(Clock::now() - build_runs_begin).count());

    auto infer_presence_begin = Clock::now();
    FlatPresenceStorage run_presence(
        tree.nodes.size());
    std::vector<uint8_t> leaf_presence(
        tree.leaf_ids.size(),
        0);
    for (size_t i = 0; i < runs.size(); ++i) {
        auto& run = runs[i];
        std::fill(
            leaf_presence.begin(),
            leaf_presence.end(),
            0);
        for (const auto& span : run.leaf_spans) {
            const auto node_it =
                tree.name_to_id.find(
                    spanIdentity(
                        span,
                        span.leaf_name));
            if (node_it == tree.name_to_id.end() ||
                !tree.nodes[node_it->second].is_leaf) {
                throw std::runtime_error(
                    "HAL compact presence references an unknown leaf");
            }
            leaf_presence[
                static_cast<size_t>(
                    tree.nodes[node_it->second]
                        .leaf_index)] = 1;
        }
        run.presence_offset =
            run_presence.append(
                inferDescendantUnionPresence(
                    tree,
                    leaf_presence));
        if ((i + 1) % 100000 == 0 ||
            i + 1 == runs.size()) {
            spdlog::info(
                "HAL export inferred binary presence for {}/{} runs",
                i + 1,
                runs.size());
        }
    }
    const size_t compact_hal_bytes =
        runs.capacity() * sizeof(ColumnRun) +
        flat_spans.spans.capacity() *
            sizeof(LeafRunSpan) +
        run_storage.dnaCapacityBytes() +
        run_storage.identityBytes() +
        run_storage.identityCount() *
            (sizeof(std::string) +
             sizeof(std::string_view) +
             sizeof(uint32_t)) +
        run_presence.capacityBytes();
    spdlog::info(
        "HAL compact runs hold {} flat occurrences and {} identities; "
        "approximate resident compact payload/capacity is {} bytes "
        "including {} bytes of presence capacity "
        "({} resident DNA cache capacity bytes, {} external DNA spool bytes)",
        flat_spans.spans.size(),
        run_storage.identityCount(),
        compact_hal_bytes,
        run_presence.capacityBytes(),
        run_storage.dnaCapacityBytes(),
        run_storage.dnaDiskBytes());
    local_stats.infer_presence_ms = static_cast<uint64_t>(
        std::chrono::duration_cast<std::chrono::milliseconds>(Clock::now() - infer_presence_begin).count());
    logHalMemory(
        "run-presence-inferred",
        runs.size(),
        local_stats.observed_occurrence_count);


    auto leaf_paths = buildLeafPaths(runs, run_storage, config.parallel_threads);
    const char* override = std::getenv("RAMAX_HAL_SKELETON_SCAFFOLDING");
    const bool enabled = config.enable_skeleton_scaffolding && (!override || std::string_view(override) != "0");
    const auto threads = enabled ? indexLeafThreads(tree, prepared.managerSequences(), leaf_paths) : LeafThreads{};
    auto build_models_begin = Clock::now();
    DiskNodeModelStore model_store(
        prepared.spoolPath().parent_path());
    buildNodeModelsOnDisk(
        tree,
        runs,
        run_presence,
        leaf_paths,
        config,
        &local_stats,
        model_store,
        threads);
    local_stats.build_models_ms =
        static_cast<uint64_t>(
            std::chrono::duration_cast<
                std::chrono::milliseconds>(
                Clock::now() - build_models_begin)
                .count());
    logHalMemory(
        "models-persisted",
        runs.size(),
        local_stats.ancestor_occurrence_count);

    std::filesystem::path abs_hal_path = std::filesystem::absolute(hal_path);
    if (abs_hal_path.has_parent_path() && !abs_hal_path.parent_path().empty()) {
        std::filesystem::create_directories(abs_hal_path.parent_path());
    }
    std::filesystem::path tmp_hal_path = abs_hal_path;
    tmp_hal_path += ".tmp";
    if (std::filesystem::exists(tmp_hal_path)) {
        std::filesystem::remove(tmp_hal_path);
    }
    struct TemporaryHalGuard {
        std::filesystem::path path;
        bool committed = false;
        ~TemporaryHalGuard() {
            if (!committed) {
                std::error_code error;
                std::filesystem::remove(path, error);
            }
        }
    } temporary_hal_guard{tmp_hal_path};

    // OpenMP's thread-count ICV belongs to the calling task. Limit the private
    // HAL compressor without changing the caller's subsequent parallel work.
    struct RestoreNativeThreadCount {
        int previous = omp_get_max_threads();
        ~RestoreNativeThreadCount() { omp_set_num_threads(previous); }
    } restore_native_thread_count;
    omp_set_num_threads(std::max(1, config.parallel_threads));

    NativeHalWriter writer(
        tmp_hal_path, tree, seqpro_managers, softmask_indexes);
    std::function<void(int)> append_subtree =
        [&](int node_id) {
            std::unordered_map<int, NodeModel> models;
            models.emplace(
                node_id,
                model_store.load(
                    node_id,
                    NodeModelLoadMode::EMISSION_PARENT));
            for (int child_id :
                 tree.nodes[node_id].children) {
                if (tree.nodes[child_id].is_leaf) {
                    continue;
                }
                models.emplace(
                    child_id,
                    model_store.load(
                        child_id,
                        NodeModelLoadMode::PROJECTION_INPUT));
                projectInternalChildContainer(
                    node_id,
                    child_id,
                    models,
                    enabled ? config.scaffold_gap_length : 0,
                    &local_stats);
                auto& projected = models.at(child_id);
                projected.has_materialized_sequence_dna = true;
                std::string{}.swap(projected.run_dna);
                projected.has_materialized_run_dna = false;
                model_store.store(child_id, projected);
            }
#if defined(__GLIBC__)
            ::malloc_trim(0);
#endif
            logHalMemory("subtree-consensus-released", 0, 0);
            const size_t model_runs =
                models.at(node_id).runs.size();
            const size_t model_occurrences =
                models.at(node_id).occurrences.size();
            local_stats.scaffold_count +=
                models.at(node_id).sequences.size();
            {
                const auto emit_begin = Clock::now();
                auto emissions =
                    buildLocalSubtreeEmissions(
                        node_id,
                        tree,
                        models,
                        leaf_paths,
                        runs,
                        run_presence,
                        seqpro_managers);
                const auto emit_ms =
                    static_cast<uint64_t>(
                        std::chrono::duration_cast<
                            std::chrono::milliseconds>(
                            Clock::now() - emit_begin)
                            .count());
                local_stats.emit_subtrees_ms +=
                    emit_ms;
                accumulateEmissionStats(
                    emissions,
                    &local_stats);
                logHalMemory(
                    "subtree-emissions-ready",
                    model_runs,
                    model_occurrences);

                // All routing fields are now owned by the emission records.
                // Only sequence DNA is borrowed. Move its vector ownership,
                // not individual strings: short-string views must stay valid.
                std::vector<std::vector<SequenceModel>> sequence_owners;
                sequence_owners.reserve(models.size());
                for (auto& [id, model] : models) {
                    (void)id;
                    for (auto& sequence : model.sequences) {
                        std::vector<OrientedOccurrence>{}.swap(sequence.path);
                        std::vector<ReferenceJoin>{}.swap(sequence.joins);
                        std::vector<SequenceGap>{}.swap(sequence.gaps);
                    }
                    sequence_owners.push_back(std::move(model.sequences));
                }
                models.clear();
                models.rehash(0);
                // Each leaf's native top records have now consumed its path;
                // internal descendants reload their separate persisted models.
                for (int child_id : tree.nodes[node_id].children) {
                    if (tree.nodes[child_id].is_leaf) {
                        leaf_paths.erase(tree.nodes[child_id].name);
                    }
                }
#if defined(__GLIBC__)
                ::malloc_trim(0);
#endif
                logHalMemory(
                    "subtree-routing-released",
                    model_runs,
                    model_occurrences);

                const auto append_begin = Clock::now();
                writer.appendSubtree(
                    node_id,
                    emissions);
                const auto append_ms =
                    static_cast<uint64_t>(
                        std::chrono::duration_cast<
                            std::chrono::milliseconds>(
                            Clock::now() - append_begin)
                            .count());
                local_stats.hal_append_ms +=
                    append_ms;
                spdlog::info(
                    "HAL export subtree {} native emit={} ms write={} ms",
                    tree.nodes[node_id].name,
                    emit_ms,
                    append_ms);
                logHalMemory(
                    "subtree-appended",
                    model_runs,
                    model_occurrences);
            }
            logHalMemory(
                "subtree-emissions-released",
                model_runs,
                model_occurrences);
#if defined(__GLIBC__)
            ::malloc_trim(0);
#endif
            logHalMemory(
                "subtree-models-released",
                0,
                0);
            for (int child_id :
                 tree.nodes[node_id].children) {
                if (!tree.nodes[child_id].is_leaf) {
                    append_subtree(child_id);
                }
            }
        };
    append_subtree(tree.root_id);
    const auto close_begin = Clock::now();
    writer.close();
    local_stats.hal_append_ms += static_cast<uint64_t>(
        std::chrono::duration_cast<std::chrono::milliseconds>(
            Clock::now() - close_begin).count());


    std::filesystem::path backup_hal_path =
        abs_hal_path;
    backup_hal_path += ".replace-backup";
    if (std::filesystem::exists(backup_hal_path)) {
        if (std::filesystem::exists(abs_hal_path)) {
            std::filesystem::remove(
                backup_hal_path);
        } else {
            std::filesystem::rename(
                backup_hal_path,
                abs_hal_path);
        }
    }
    rejectDirectoryOutput(abs_hal_path);
    const bool had_hal_destination =
        std::filesystem::exists(abs_hal_path);
    if (had_hal_destination) {
        std::filesystem::rename(
            abs_hal_path,
            backup_hal_path);
    }
    try {
        std::filesystem::rename(
            tmp_hal_path,
            abs_hal_path);
    } catch (...) {
        if (had_hal_destination) {
            std::error_code restore_error;
            std::filesystem::rename(
                backup_hal_path,
                abs_hal_path,
                restore_error);
        }
        throw;
    }
    temporary_hal_guard.committed = true;
    if (had_hal_destination) {
        std::error_code remove_error;
        std::filesystem::remove(
            backup_hal_path,
            remove_error);
    }
    spdlog::info("HAL export finished {}", abs_hal_path.string());
    spdlog::info(
        "HAL export stats: {} sequences from {} path vertices "
        "({} supported joins, {} terminal-end candidates, "
        "{} confirmed terminal ends, {} candidate adjacencies); "
        "{} observed and {} ancestral occurrences; "
        "joins direct={}, indirect={}, scaffold={}, gap bases={}; "
        "{} aligned tops, {} paralogous tops, {} paralogy self-adjacencies",
        local_stats.scaffold_count,
        local_stats.path_vertex_count,
        local_stats.supported_join_count,
        local_stats.terminal_end_candidate_count,
        local_stats.confirmed_terminal_end_count,
        local_stats.candidate_adjacency_count,
        local_stats.observed_occurrence_count,
        local_stats.ancestor_occurrence_count,
        local_stats.direct_join_count,
        local_stats.indirect_join_count,
        local_stats.scaffold_join_count,
        local_stats.scaffold_gap_bases,
        local_stats.aligned_top_count,
        local_stats.paralogous_top_count,
        local_stats.paralogy_self_adjacency_count);
    if (stats_out != nullptr) {
        *stats_out = local_stats;
    }
}

} // namespace RaMesh::hal_export
