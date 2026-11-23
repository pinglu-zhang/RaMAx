#ifndef SUFFIX_ARRAY_INDEX_H
#define SUFFIX_ARRAY_INDEX_H

#include "index.h"

#include <cstdlib>
#include <cstdint>
#include <limits>
#include <new>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace RaMAxSuffixDetail {

template<class T>
class UninitializedBuffer {
    static_assert(std::is_trivially_copyable_v<T>);

public:
    UninitializedBuffer() = default;
    UninitializedBuffer(const UninitializedBuffer&) = delete;
    UninitializedBuffer& operator=(const UninitializedBuffer&) = delete;
    UninitializedBuffer(UninitializedBuffer&& other) noexcept
        : data_(std::exchange(other.data_, nullptr)),
          size_(std::exchange(other.size_, 0)) {}
    UninitializedBuffer& operator=(UninitializedBuffer&& other) noexcept {
        if (this != &other) {
            clear();
            data_ = std::exchange(other.data_, nullptr);
            size_ = std::exchange(other.size_, 0);
        }
        return *this;
    }
    ~UninitializedBuffer() { clear(); }

    void allocate(size_t count) {
        clear();
        if (count == 0) return;
        if (count > std::numeric_limits<size_t>::max() / sizeof(T)) {
            throw std::bad_array_new_length();
        }
        data_ = static_cast<T*>(std::malloc(count * sizeof(T)));
        if (data_ == nullptr) throw std::bad_alloc();
        size_ = count;
    }
    void clear() noexcept {
        std::free(data_);
        data_ = nullptr;
        size_ = 0;
    }
    T* data() noexcept { return data_; }
    const T* data() const noexcept { return data_; }
    size_t size() const noexcept { return size_; }
    bool empty() const noexcept { return size_ == 0; }
    T& operator[](size_t index) noexcept { return data_[index]; }
    const T& operator[](size_t index) const noexcept { return data_[index]; }

private:
    T* data_{nullptr};
    size_t size_{0};
};

} // namespace RaMAxSuffixDetail

// Enhanced suffix-array anchor index.  Its public search contract mirrors
// FM_Index so PairRareAligner and every downstream stage can remain unchanged.
class Suffix_Array_Index {
public:
    Suffix_Array_Index(SpeciesName species_name,
        SeqPro::ManagerVariant& fasta_manager,
        uint_t sampling_rate = 1);

    bool buildIndex(FilePath output_path, bool fast_mode, uint_t thread_count);

    MatchVec2DPtr findAnchors(ChrIndex query_chr_index, std::string query,
        SearchMode search_mode, Strand strand, bool allow_MEM,
        uint_t query_offset, uint_t min_anchor_length,
        bool allow_short_mum, uint_t max_anchor_frequency,
        sdsl::int_vector<0>& ref_global_cache,
        SeqPro::Length sampling_interval,
        uint_t accurate_skip_threshold = 0) const;

    MatchVec2DPtr findAnchorsFast(ChrIndex query_chr_index,
        std::string query, Strand strand, bool allow_MEM,
        uint_t query_offset, uint_t min_anchor_length,
        bool allow_short_mum, uint_t max_anchor_frequency,
        sdsl::int_vector<0>& ref_global_cache,
        SeqPro::Length sampling_interval) const;

    MatchVec2DPtr findAnchorsMiddle(ChrIndex query_chr_index,
        std::string query, Strand strand, bool allow_MEM,
        uint_t query_offset, uint_t min_anchor_length,
        bool allow_short_mum, uint_t max_anchor_frequency,
        sdsl::int_vector<0>& ref_global_cache,
        SeqPro::Length sampling_interval) const;

    MatchVec2DPtr findAnchorsAccurate(ChrIndex query_chr_index,
        std::string query, Strand strand, bool allow_MEM,
        uint_t query_offset, uint_t min_anchor_length,
        bool allow_short_mum, uint_t max_anchor_frequency,
        sdsl::int_vector<0>& ref_global_cache,
        SeqPro::Length sampling_interval,
        uint_t accurate_skip_threshold) const;

    struct MUMInfo {
        uint_t pos;
        uint_t len;
        bool is_mum;
    };

    void bisectAnchors(const std::string& query,
        ChrIndex query_chr_index, Strand strand, bool allow_MEM,
        uint_t query_offset, uint_t query_length,
        uint_t min_anchor_length, bool allow_short_mum,
        uint_t max_anchor_frequency, const MUMInfo& left,
        const MUMInfo& right, MatchVec2D& out,
        sdsl::int_vector<0>& ref_global_cache,
        SeqPro::Length sampling_interval) const;

    uint_t findSubSeqAnchors(const char* query, uint_t query_length,
        bool allow_MEM, RegionVec& region_vec,
        uint_t min_anchor_length, bool allow_short_mum,
        uint_t max_anchor_frequency,
        sdsl::int_vector<0>& ref_global_cache,
        SeqPro::Length sampling_interval) const;

    uint_t samplingRate() const noexcept { return sampling_rate; }
    uint_t textSize() const noexcept { return text_size; }
    uint_t storedSuffixCount() const noexcept {
        return stored_suffix_count;
    }

    SpeciesName species_name;
    SeqPro::ManagerVariant& fasta_manager;

private:
    struct SearchCursor {
        SAInterval interval{};
        uint_t raw_match_length{0};
        bool reusable{false};
    };

    struct PrefixMatch {
        SAInterval interval{};
        uint_t length{0};
        uint_t frequency{0};
        bool interval_complete{false};
    };

    MatchVec2DPtr findAnchorsImpl(ChrIndex query_chr_index,
        std::string query, SearchMode search_mode, Strand strand,
        bool allow_MEM, uint_t query_offset,
        uint_t min_anchor_length, bool allow_short_mum,
        uint_t max_anchor_frequency,
        sdsl::int_vector<0>& ref_global_cache,
        SeqPro::Length sampling_interval,
        uint_t accurate_skip_threshold) const;

    uint_t findSubSeqAnchorsWithCursor(const char* query,
        uint_t query_length, uint_t shift_from_previous,
        SearchCursor* cursor, bool allow_MEM, RegionVec& region_vec,
        uint_t min_anchor_length, bool allow_short_mum,
        uint_t max_anchor_frequency,
        sdsl::int_vector<0>& ref_global_cache,
        SeqPro::Length sampling_interval) const;

    uint_t uniqueAccurateAdvance(const SearchCursor& cursor, uint_t minimum) const;
    PrefixMatch longestPrefix(const char* query, uint_t query_length,
        SAInterval search_range, uint_t known_depth,
        uint_t accepted_frequency_limit) const;
    SAInterval suffixLinkInterval(SAInterval previous, uint_t depth,
        uint_t shift) const;
    void buildPrefixDirectory(uint_t thread_count);
    void buildSeedFilter(uint_t thread_count);
    void buildSeedDirectory(uint_t thread_count);
    SAInterval seedInterval(const char* query, SAInterval range) const noexcept;
    bool mayContainSeed(const char* query) const noexcept;

    uint64_t suffixAt(uint64_t row) const noexcept;
    uint64_t inverseAt(uint64_t position) const noexcept;
    uint64_t lcpAt(uint64_t row) const noexcept;
    bool isExcludedReversePosition(uint64_t position) const noexcept;
    bool isExcludedRow(uint64_t row) const noexcept;
    bool originalSuffixLess(uint_t left, uint_t right,
        uint_t shared_prefix) const noexcept;
    void appendRegion(uint_t ref_global_pos, uint_t match_length,
        RegionVec& region_vec,
        sdsl::int_vector<0>& ref_global_cache,
        SeqPro::Length sampling_interval) const;

    std::string reverse_text;
    bool coordinates_are_64_bit{false};
    uint_t text_size{0};
    uint_t stored_suffix_count{0};
    uint_t sampling_rate{1};
    RaMAxSuffixDetail::UninitializedBuffer<uint32_t> suffix_array_32;
    RaMAxSuffixDetail::UninitializedBuffer<uint32_t> inverse_suffix_array_32;
    RaMAxSuffixDetail::UninitializedBuffer<uint32_t> lcp_32;
    RaMAxSuffixDetail::UninitializedBuffer<uint64_t> suffix_array_64;
    RaMAxSuffixDetail::UninitializedBuffer<uint64_t> inverse_suffix_array_64;
    RaMAxSuffixDetail::UninitializedBuffer<uint64_t> lcp_64;
    uint_t total_size{0};
    std::vector<uint64_t> excluded_reverse_positions;
    std::vector<SAInterval> prefix_directory;
    // Rows sharing a canonical head are contiguous. Within a head range the
    // seven-base tail tags follow the same lexicographic order as the SA.
    struct SeedRange { uint32_t begin = 0, end = 0; };
    unsigned seed_head_length = 0;
    std::vector<SeedRange> seed_heads;
    // In directory mode the upper 16 bits of each LCP word hold the tail
    // tag. A saturated low half has its exact LCP stored by row below.
    std::vector<std::pair<uint32_t, uint32_t>> long_lcps;
    std::vector<uint64_t> seed_filter;
    unsigned seed_hash_shift{0};
};

#endif
