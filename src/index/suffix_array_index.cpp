#include "suffix_array_index.h"
#include "CaPS-SA/Suffix_Array.hpp"
#include "parlay/parallel.h"

#include <algorithm>
#include <atomic>
#include <array>
#include <bit>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <sys/resource.h>

#include <omp.h>

#if defined(__SSE2__)
#include <emmintrin.h>
#endif

extern "C" {
#include "divsufsort.h"
#include "divsufsort64.h"
}

namespace {

// The SIMD comparison kernel and generalized suffix-link interval derivation
// are adapted from sufkit (MIT). CaPS constructs the complete SA and LCP arrays
// together; RaMAx keeps only the query/search adapter local.
struct ByteComparison {
    int order{0};
    size_t lcp{0};
};

ByteComparison comparePatternBytes(const uint8_t* text, size_t text_size,
    const uint8_t* pattern, size_t pattern_size, size_t known_lcp = 0) {
    size_t index = std::min(known_lcp, pattern_size);
    const size_t scalar_end =
        std::min(pattern_size, index + static_cast<size_t>(8));
    while (index < scalar_end) {
        if (index >= text_size) return {-1, index};
        const uint8_t left = text[index];
        const uint8_t right = pattern[index];
        if (left != right) return {left < right ? -1 : 1, index};
        ++index;
    }

#if defined(__SSE2__)
    while (index + 16 <= pattern_size && index + 16 <= text_size) {
        const auto left = _mm_loadu_si128(
            reinterpret_cast<const __m128i*>(text + index));
        const auto right = _mm_loadu_si128(
            reinterpret_cast<const __m128i*>(pattern + index));
        const auto equal = _mm_cmpeq_epi8(left, right);
        const unsigned mask = static_cast<unsigned>(_mm_movemask_epi8(equal));
        if (mask != 0xFFFFU) {
            const size_t mismatch = static_cast<size_t>(
                __builtin_ctz(static_cast<unsigned>(~mask) & 0xFFFFU));
            const size_t position = index + mismatch;
            return {text[position] < pattern[position] ? -1 : 1, position};
        }
        index += 16;
    }
#endif

    while (index < pattern_size) {
        if (index >= text_size) return {-1, index};
        const uint8_t left = text[index];
        const uint8_t right = pattern[index];
        if (left != right) return {left < right ? -1 : 1, index};
        ++index;
    }
    return {0, index};
}

size_t longestCommonPrefixBytes(const uint8_t* left, const uint8_t* right,
    size_t length) {
    return comparePatternBytes(left, length, right, length).lcp;
}

constexpr uint_t chooseAccurateSearchAdvance(
    uint_t match_length, size_t accepted_region_count,
    uint_t threshold) noexcept {
    return threshold > 0 && accepted_region_count == 1 &&
            match_length > threshold
        ? match_length
        : 1;
}

static_assert(chooseAccurateSearchAdvance(10000, 1, 10000) == 1);
static_assert(chooseAccurateSearchAdvance(10001, 1, 10000) == 10001);
static_assert(chooseAccurateSearchAdvance(10001, 1, 0) == 1);

constexpr uint_t kSaPrefixLength = 8;
constexpr size_t kSaPrefixCount = 1ULL << (2 * kSaPrefixLength);

constexpr uint_t kFilterSeedLength = 16;

// Bits 1 and 2 distinguish all four upper-case DNA bases. Noncanonical
// reference bytes can set extra bits but cannot remove a canonical seed.
uint32_t seedHash(const char* bases) noexcept {
#if defined(__SSE2__)
    const auto bytes = _mm_loadu_si128(reinterpret_cast<const __m128i*>(bases));
    const uint32_t low = static_cast<uint32_t>(_mm_movemask_epi8(_mm_slli_epi16(bytes, 6)));
    const uint32_t high = static_cast<uint32_t>(_mm_movemask_epi8(_mm_slli_epi16(bytes, 5)));
#else
    uint32_t low = 0;
    uint32_t high = 0;
    for (unsigned i = 0; i < kFilterSeedLength; ++i) {
        const auto base = static_cast<unsigned char>(bases[i]);
        low |= ((base >> 1) & 1U) << i;
        high |= ((base >> 2) & 1U) << i;
    }
#endif
    return (low | (high << 16)) * uint32_t{0x9e3779b1};
}

bool encodeSaPrefix(const char* sequence, uint_t length, size_t& code) {
    if (length < kSaPrefixLength) return false;
    code = 0;
    for (uint_t index = 0; index < kSaPrefixLength; ++index) {
        code <<= 2;
        switch (sequence[index]) {
        case 'A': break;
        case 'C': code |= 1; break;
        case 'G': code |= 2; break;
        case 'T': code |= 3; break;
        default: return false;
        }
    }
    return true;
}

bool isSaCanonicalBase(char base) noexcept {
    return base == 'A' || base == 'C' || base == 'G' || base == 'T';
}

constexpr unsigned kSeedTailLength = 7;

// ASCII bits 1 and 2 give distinct codes for A, C, G and T. Only the tail
// must preserve alphabetic order; the head is a direct addressing key.
uint32_t seedHeadKey(const char* text, unsigned length) noexcept {
    uint32_t key = 0;
    for (unsigned i = 0; i < length; ++i) {
        key = (key << 2) | ((static_cast<unsigned char>(text[i]) >> 1) & 3U);
    }
    return key;
}

uint16_t canonicalTailTag(const char* text) noexcept {
    uint32_t key = 0;
    for (unsigned i = 0; i < kSeedTailLength; ++i) {
        const unsigned bits = (static_cast<unsigned char>(text[i]) >> 1) & 3U;
        key = (key << 2) | (bits ^ (bits >> 1));
    }
    return static_cast<uint16_t>(2 * key + 1);
}

uint16_t referenceTailTag(const char* text, size_t available) noexcept {
    uint32_t key = 0;
    for (unsigned i = 0; i < kSeedTailLength; ++i) {
        const auto c = i < available ? static_cast<unsigned char>(text[i]) : 0U;
        if (!isSaCanonicalBase(static_cast<char>(c))) {
            // Even tags place a short or noncanonical suffix between the two
            // bounding DNA words. No canonical query can match an even tag.
            const unsigned below = (c > 'A') + (c > 'C') + (c > 'G') + (c > 'T');
            return static_cast<uint16_t>(((key * 4 + below) <<
                (2 * (kSeedTailLength - i - 1))) * 2);
        }
        const unsigned bits = (c >> 1) & 3U;
        key = (key << 2) | (bits ^ (bits >> 1));
    }
    return static_cast<uint16_t>(2 * key + 1);
}

template<class Coordinate>
double buildCompleteLcp(const std::string& text,
    const RaMAxSuffixDetail::UninitializedBuffer<Coordinate>& suffix_array,
    const RaMAxSuffixDetail::UninitializedBuffer<Coordinate>& inverse_suffix_array,
    RaMAxSuffixDetail::UninitializedBuffer<Coordinate>& lcp,
    uint_t thread_count) {
    const auto begin = std::chrono::steady_clock::now();
    const uint64_t useful_workers = std::max<uint64_t>(1, suffix_array.size() / (1U << 18));
    const int workers = static_cast<int>(std::min<uint64_t>(thread_count, useful_workers));
    // Static scheduling without a chunk size assigns each worker one
    // contiguous text range. Zero is a valid Kasai lower bound at its first
    // position. ISA is a permutation, so each output row has only one writer.
#pragma omp parallel if(workers > 1) num_threads(workers)
    {
        uint64_t common = 0;
#pragma omp for schedule(static)
        for (uint64_t suffix = 0; suffix < suffix_array.size(); ++suffix) {
            const uint64_t row = inverse_suffix_array[static_cast<size_t>(suffix)];
            if (row == 0) {
                lcp[0] = 0;
                common = 0;
                continue;
            }
            const uint64_t previous = suffix_array[static_cast<size_t>(row - 1)];
            if (suffix + common < text.size() && previous + common < text.size()) {
                const size_t remaining = static_cast<size_t>(std::min<uint64_t>(
                    text.size() - suffix - common,
                    text.size() - previous - common));
                common += longestCommonPrefixBytes(
                    reinterpret_cast<const uint8_t*>(text.data()) + suffix + common,
                    reinterpret_cast<const uint8_t*>(text.data()) + previous + common,
                    remaining);
            }
            lcp[static_cast<size_t>(row)] = static_cast<Coordinate>(common);
            if (common > 0) --common;
        }
    }
    return std::chrono::duration<double>(
        std::chrono::steady_clock::now() - begin).count();
}

template<class Coordinate>
double buildDivsufsortSa(const std::string& text,
    RaMAxSuffixDetail::UninitializedBuffer<Coordinate>& suffix_array,
    const char* orientation) {
    if (text.empty() || suffix_array.size() != text.size()) {
        throw std::invalid_argument("divsufsort requires a complete output buffer");
    }
    const auto begin = std::chrono::steady_clock::now();
    int status = 0;
    if constexpr (std::is_same_v<Coordinate, uint32_t>) {
        if (text.size() > static_cast<size_t>(
                std::numeric_limits<saidx_t>::max())) {
            throw std::runtime_error(
                "Reference text exceeds divsufsort32 coordinate width");
        }
        status = divsufsort(
            reinterpret_cast<const sauchar_t*>(text.data()),
            reinterpret_cast<saidx_t*>(suffix_array.data()),
            static_cast<saidx_t>(text.size()));
    } else {
        status = divsufsort64(
            reinterpret_cast<const sauchar_t*>(text.data()),
            reinterpret_cast<saidx64_t*>(suffix_array.data()),
            static_cast<saidx64_t>(text.size()));
    }
    if (status != 0) {
        throw std::runtime_error(
            std::string("divsufsort failed for ") + orientation);
    }
    const double seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - begin).count();
    spdlog::info(
        "divsufsort SA built: orientation={}, symbols={}, seconds={:.3f}",
        orientation, text.size(), seconds);
    return seconds;
}

template<class Coordinate>
double buildCaPsSaLcp(const std::string& text,
    RaMAxSuffixDetail::UninitializedBuffer<Coordinate>& suffix_array,
    RaMAxSuffixDetail::UninitializedBuffer<Coordinate>& lcp,
    uint_t thread_count, const char* orientation, bool private_scheduler = false) {
    if (text.empty() || suffix_array.size() != text.size() ||
        lcp.size() != text.size()) {
        throw std::invalid_argument("CaPS requires complete output buffers");
    }
    if (text.size() > static_cast<uint64_t>(
            std::numeric_limits<Coordinate>::max())) {
        throw std::runtime_error("Reference text exceeds CaPS coordinate width");
    }

    const auto begin = std::chrono::steady_clock::now();
    auto construct = [&] {
        CaPS_SA::Suffix_Array<Coordinate> builder(text.data(),
            static_cast<Coordinate>(text.size()), 0, 0,
            suffix_array.data(), lcp.data());
        builder.construct();
    };
    const uint_t requested_threads = std::max<uint_t>(1, thread_count);
#ifdef PARLAY_USING_PARLAY_SCHEDULER
    if (private_scheduler) {
        parlay::execute_with_scheduler(static_cast<unsigned>(requested_threads), construct);
    } else
#endif
    {
        const std::string workers = std::to_string(requested_threads);
        if (::setenv("PARLAY_NUM_THREADS", workers.c_str(), 1) != 0)
            throw std::runtime_error("Failed to configure CaPS worker count");
        if (parlay::num_workers() != requested_threads)
            throw std::runtime_error("CaPS worker count does not match the requested count");
        construct();
    }
    const double seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - begin).count();
    spdlog::info(
        "CaPS SA+LCP built: orientation={}, symbols={}, workers={}, seconds={:.3f}",
        orientation, text.size(), requested_threads, seconds);
    return seconds;
}

struct SuffixTopTwo {
    static constexpr uint64_t invalid = std::numeric_limits<uint64_t>::max();
    uint64_t first{invalid};
    uint64_t second{invalid};
    uint64_t compared_bytes{0};
    bool budget_exceeded{false};
};

int compareForwardSuffixes(const std::string& text, uint64_t left,
    uint64_t right, uint64_t& compared_bytes) {
    if (left == right) return 0;
    const size_t left_size = text.size() - static_cast<size_t>(left);
    const size_t right_size = text.size() - static_cast<size_t>(right);
    const size_t common_limit = std::min(left_size, right_size);
    const ByteComparison comparison = comparePatternBytes(
        reinterpret_cast<const uint8_t*>(text.data()) + left, left_size,
        reinterpret_cast<const uint8_t*>(text.data()) + right, common_limit);
    compared_bytes += comparison.lcp +
        static_cast<uint64_t>(comparison.lcp < common_limit);
    if (comparison.order != 0) return comparison.order;
    if (left_size == right_size) return left < right ? -1 : 1;
    return left_size < right_size ? -1 : 1;
}

void considerSuffix(const std::string& text, uint64_t candidate,
    SuffixTopTwo& top) {
    if (top.first == SuffixTopTwo::invalid ||
        compareForwardSuffixes(text, candidate, top.first,
            top.compared_bytes) > 0) {
        if (candidate != top.first) top.second = top.first;
        top.first = candidate;
        return;
    }
    if (candidate != top.first &&
        (top.second == SuffixTopTwo::invalid ||
         compareForwardSuffixes(text, candidate, top.second,
             top.compared_bytes) > 0)) {
        top.second = candidate;
    }
}

SuffixTopTwo findLargestForwardSuffixes(const std::string& text,
    uint_t thread_count) {
    if (text.empty()) throw std::invalid_argument("Cannot rank empty suffix text");
    const size_t workers = static_cast<size_t>(std::max<uint_t>(1, thread_count));
    std::vector<std::array<uint64_t, 256>> byte_counts(workers);
#pragma omp parallel num_threads(static_cast<int>(workers))
    {
        const size_t worker = static_cast<size_t>(omp_get_thread_num());
        auto& counts = byte_counts[worker];
        counts.fill(0);
        const uint64_t begin = text.size() * worker / workers;
        const uint64_t end = text.size() * (worker + 1) / workers;
        for (uint64_t position = begin; position < end; ++position) {
            ++counts[static_cast<uint8_t>(text[static_cast<size_t>(position)])];
        }
    }
    std::array<uint64_t, 256> counts{};
    for (const auto& local : byte_counts) {
        for (size_t byte = 0; byte < counts.size(); ++byte) {
            counts[byte] += local[byte];
        }
    }
    int largest_byte = 255;
    while (largest_byte >= 0 && counts[static_cast<size_t>(largest_byte)] == 0) {
        --largest_byte;
    }
    int second_byte = largest_byte - 1;
    while (second_byte >= 0 && counts[static_cast<size_t>(second_byte)] == 0) {
        --second_byte;
    }
    const bool need_second_byte =
        counts[static_cast<size_t>(largest_byte)] < 2 && second_byte >= 0;
    const uint64_t per_worker_budget =
        (32ULL * static_cast<uint64_t>(text.size())) / workers + text.size();
    std::vector<SuffixTopTwo> local_top(workers);
#pragma omp parallel num_threads(static_cast<int>(workers))
    {
        const size_t worker = static_cast<size_t>(omp_get_thread_num());
        SuffixTopTwo& top = local_top[worker];
        const uint64_t begin = text.size() * worker / workers;
        const uint64_t end = text.size() * (worker + 1) / workers;
        for (uint64_t position = begin; position < end; ++position) {
            const int byte = static_cast<uint8_t>(text[static_cast<size_t>(position)]);
            if (byte != largest_byte && !(need_second_byte && byte == second_byte)) {
                continue;
            }
            considerSuffix(text, position, top);
            if (top.compared_bytes > per_worker_budget) {
                top.budget_exceeded = true;
                break;
            }
        }
    }
    SuffixTopTwo result;
    for (const SuffixTopTwo& local : local_top) {
        result.compared_bytes += local.compared_bytes;
        result.budget_exceeded = result.budget_exceeded || local.budget_exceeded;
        if (result.budget_exceeded) continue;
        if (local.first != SuffixTopTwo::invalid) {
            considerSuffix(text, local.first, result);
        }
        if (local.second != SuffixTopTwo::invalid) {
            considerSuffix(text, local.second, result);
        }
    }
    return result;
}

uint64_t peakResidentBytes() noexcept {
    rusage usage{};
    return getrusage(RUSAGE_SELF, &usage) == 0
        ? static_cast<uint64_t>(usage.ru_maxrss) * 1024ULL
        : 0;
}

constexpr bool requires64BitCoordinates(
    uint64_t text_symbols, bool use_caps_builder) noexcept {
    return use_caps_builder
        ? text_symbols > static_cast<uint64_t>(
              std::numeric_limits<uint32_t>::max())
        : text_symbols > static_cast<uint64_t>(
              std::numeric_limits<saidx_t>::max());
}

static_assert(!requires64BitCoordinates(
    std::numeric_limits<uint32_t>::max(), true));
static_assert(requires64BitCoordinates(
    static_cast<uint64_t>(std::numeric_limits<uint32_t>::max()) + 1, true));
static_assert(!requires64BitCoordinates(
    std::numeric_limits<saidx_t>::max(), false));
static_assert(requires64BitCoordinates(
    static_cast<uint64_t>(std::numeric_limits<saidx_t>::max()) + 1, false));

} // namespace

Suffix_Array_Index::Suffix_Array_Index(SpeciesName species_name,
    SeqPro::ManagerVariant& fasta_manager, uint_t sampling_rate_)
    : species_name(std::move(species_name)), fasta_manager(fasta_manager),
      sampling_rate(sampling_rate_) {
    if (sampling_rate != 1) {
        throw std::invalid_argument(
            "Suffix-array sampling rate must be exactly 1 in the hybrid backend");
    }
}

bool Suffix_Array_Index::buildIndex(FilePath output_path, bool fast_mode,
    uint_t thread_count) {
    (void)output_path;
    const auto total_begin = std::chrono::steady_clock::now();
    const uint_t requested_threads = std::max<uint_t>(1, thread_count);

    const auto concat_begin = std::chrono::steady_clock::now();
    std::string forward_text = std::visit([](auto&& manager_ptr) -> std::string {
        using PtrType = std::decay_t<decltype(manager_ptr)>;
        if (!manager_ptr) {
            throw std::runtime_error("Manager pointer is null inside variant");
        }
        if constexpr (std::is_same_v<PtrType,
                          std::unique_ptr<SeqPro::SequenceManager>>) {
            return manager_ptr->concatAllSequences('\1');
        } else if constexpr (std::is_same_v<PtrType,
                                 std::unique_ptr<SeqPro::MaskedSequenceManager>>) {
            return manager_ptr->concatAllSequencesSeparated('\1');
        } else {
            throw std::runtime_error("Unhandled manager type in variant");
        }
    }, fasta_manager);
    const double concat_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - concat_begin).count();
    if (forward_text.empty()) return false;
    if (forward_text.size() > std::numeric_limits<uint_t>::max()) {
        throw std::runtime_error("Reference is too large for RaMAx coordinates");
    }
    const uint_t logical_size = static_cast<uint_t>(forward_text.size());
    std::string fasta_path;
    std::visit([&](auto&& manager_ptr) {
        using PtrType = std::decay_t<decltype(manager_ptr)>;
        if constexpr (std::is_same_v<PtrType,
                          std::unique_ptr<SeqPro::SequenceManager>>) {
            fasta_path = manager_ptr->getFastaPath();
        } else if constexpr (std::is_same_v<PtrType,
                                 std::unique_ptr<SeqPro::MaskedSequenceManager>>) {
            fasta_path = manager_ptr->getOriginalManager().getFastaPath();
        }
    }, fasta_manager);
    const bool use_caps_builder = !isFileSmallerThan(fasta_path, 1024);
    const bool legacy_caps_layout = fast_mode && use_caps_builder;
    // Choose the parallel constructor independently of the historical
    // sentinel and excluded-suffix convention fixed by the original FASTA.
    bool parallel_medium = false;
#ifdef PARLAY_USING_PARLAY_SCHEDULER
    parallel_medium = !use_caps_builder && requested_threads >= 8 &&
        forward_text.size() >= (size_t{1} << 24);
#endif
    const bool parallel_reverse = use_caps_builder || parallel_medium;
    if (legacy_caps_layout) forward_text.push_back('\0');
    if (forward_text.size() > std::numeric_limits<uint_t>::max()) {
        throw std::runtime_error("Reference is too large for RaMAx coordinates");
    }

    total_size = logical_size;
    text_size = static_cast<uint_t>(forward_text.size());
    const uint64_t excluded_count = text_size - (static_cast<uint64_t>(total_size) - 1);
    if (excluded_count == 0 || excluded_count > 2) {
        throw std::runtime_error("Unexpected FM-compatible suffix exclusion count");
    }

    excluded_reverse_positions.clear();
    suffix_array_32.clear();
    inverse_suffix_array_32.clear();
    lcp_32.clear();
    suffix_array_64.clear();
    inverse_suffix_array_64.clear();
    lcp_64.clear();

    const auto largest_begin = std::chrono::steady_clock::now();
    SuffixTopTwo largest = findLargestForwardSuffixes(
        forward_text, requested_threads);
    bool forward_fallback = largest.budget_exceeded ||
        largest.first == SuffixTopTwo::invalid ||
        (excluded_count == 2 && largest.second == SuffixTopTwo::invalid);
    double forward_fallback_seconds = 0.0;
    std::array<uint64_t, 2> excluded_suffixes{
        largest.first, largest.second};
    if (forward_fallback) {
        const bool forward_64 = requires64BitCoordinates(
            forward_text.size(), use_caps_builder);
        if (forward_64) {
            RaMAxSuffixDetail::UninitializedBuffer<uint64_t> forward_sa;
            RaMAxSuffixDetail::UninitializedBuffer<uint64_t> forward_lcp;
            forward_sa.allocate(forward_text.size());
            if (use_caps_builder) {
                forward_lcp.allocate(forward_text.size());
                forward_fallback_seconds = buildCaPsSaLcp(forward_text,
                    forward_sa, forward_lcp, requested_threads,
                    "forward-fallback");
            } else {
                forward_fallback_seconds = buildDivsufsortSa(forward_text,
                    forward_sa, "forward-fallback");
            }
            excluded_suffixes[0] = forward_sa[forward_sa.size() - 1];
            if (excluded_count == 2) {
                excluded_suffixes[1] = forward_sa[forward_sa.size() - 2];
            }
        } else {
            RaMAxSuffixDetail::UninitializedBuffer<uint32_t> forward_sa;
            RaMAxSuffixDetail::UninitializedBuffer<uint32_t> forward_lcp;
            forward_sa.allocate(forward_text.size());
            if (use_caps_builder) {
                forward_lcp.allocate(forward_text.size());
                forward_fallback_seconds = buildCaPsSaLcp(forward_text,
                    forward_sa, forward_lcp, requested_threads,
                    "forward-fallback");
            } else {
                forward_fallback_seconds = buildDivsufsortSa(forward_text,
                    forward_sa, "forward-fallback");
            }
            excluded_suffixes[0] = forward_sa[forward_sa.size() - 1];
            if (excluded_count == 2) {
                excluded_suffixes[1] = forward_sa[forward_sa.size() - 2];
            }
        }
    }
    for (uint64_t index = 0; index < excluded_count; ++index) {
        const uint64_t suffix = excluded_suffixes[static_cast<size_t>(index)];
        const uint64_t predecessor = (suffix + text_size - 1) % text_size;
        excluded_reverse_positions.push_back(text_size - 1 - predecessor);
    }
    std::sort(excluded_reverse_positions.begin(),
        excluded_reverse_positions.end());
    excluded_reverse_positions.erase(std::unique(excluded_reverse_positions.begin(),
        excluded_reverse_positions.end()), excluded_reverse_positions.end());
    const double largest_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - largest_begin).count();

    const auto reverse_begin = std::chrono::steady_clock::now();
    std::reverse(forward_text.begin(), forward_text.end());
    reverse_text = std::move(forward_text);
    const double reverse_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - reverse_begin).count();

    coordinates_are_64_bit = requires64BitCoordinates(
        reverse_text.size(), parallel_reverse);
    const auto allocation_begin = std::chrono::steady_clock::now();
    if (coordinates_are_64_bit) {
        suffix_array_64.allocate(reverse_text.size());
        inverse_suffix_array_64.allocate(reverse_text.size());
        lcp_64.allocate(reverse_text.size());
    } else {
        suffix_array_32.allocate(reverse_text.size());
        inverse_suffix_array_32.allocate(reverse_text.size());
        lcp_32.allocate(reverse_text.size());
    }
    const double allocation_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - allocation_begin).count();

    double builder_seconds = 0.0;
    double lcp_seconds = 0.0;
    double isa_seconds = 0.0;
    std::atomic<bool> invalid_suffix{false};
    if (coordinates_are_64_bit) {
        if (parallel_reverse) {
            builder_seconds = buildCaPsSaLcp(reverse_text,
                suffix_array_64, lcp_64, requested_threads,
                "reverse-search", parallel_medium);
        } else {
            builder_seconds = buildDivsufsortSa(reverse_text,
                suffix_array_64, "reverse-search");
        }
        stored_suffix_count = static_cast<uint_t>(suffix_array_64.size());
        const auto isa_begin = std::chrono::steady_clock::now();
#pragma omp parallel for schedule(static) num_threads(static_cast<int>(requested_threads))
        for (long long row = 0;
             row < static_cast<long long>(stored_suffix_count); ++row) {
            const uint64_t suffix = suffix_array_64[static_cast<size_t>(row)];
            if (suffix >= text_size) {
                invalid_suffix.store(true, std::memory_order_relaxed);
            } else {
                inverse_suffix_array_64[static_cast<size_t>(suffix)] =
                    static_cast<uint64_t>(row);
            }
        }
        isa_seconds = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - isa_begin).count();
        if (!parallel_reverse) {
            lcp_seconds = buildCompleteLcp(reverse_text, suffix_array_64,
                inverse_suffix_array_64, lcp_64, requested_threads);
        }
    } else {
        if (parallel_reverse) {
            builder_seconds = buildCaPsSaLcp(reverse_text,
                suffix_array_32, lcp_32, requested_threads,
                "reverse-search", parallel_medium);
        } else {
            builder_seconds = buildDivsufsortSa(reverse_text,
                suffix_array_32, "reverse-search");
        }
        stored_suffix_count = static_cast<uint_t>(suffix_array_32.size());
        const auto isa_begin = std::chrono::steady_clock::now();
#pragma omp parallel for schedule(static) num_threads(static_cast<int>(requested_threads))
        for (long long row = 0;
             row < static_cast<long long>(stored_suffix_count); ++row) {
            const uint32_t suffix = suffix_array_32[static_cast<size_t>(row)];
            if (static_cast<uint64_t>(suffix) >= text_size) {
                invalid_suffix.store(true, std::memory_order_relaxed);
            } else {
                inverse_suffix_array_32[static_cast<size_t>(suffix)] =
                    static_cast<uint32_t>(row);
            }
        }
        isa_seconds = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - isa_begin).count();
        if (!parallel_reverse) {
            lcp_seconds = buildCompleteLcp(reverse_text, suffix_array_32,
                inverse_suffix_array_32, lcp_32, requested_threads);
        }
    }
    if (invalid_suffix.load(std::memory_order_relaxed) ||
        stored_suffix_count != text_size ||
        (coordinates_are_64_bit ? lcp_64[0] : lcp_32[0]) != 0) {
        throw std::runtime_error("Suffix-array builder returned invalid dimensions");
    }

    const auto prefix_begin = std::chrono::steady_clock::now();
    buildPrefixDirectory(requested_threads);
    buildSeedDirectory(requested_threads);
    buildSeedFilter(requested_threads);
    const double prefix_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - prefix_begin).count();
    const double total_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - total_begin).count();
    const uint64_t coordinate_bytes = coordinates_are_64_bit ? 8 : 4;
    const uint64_t component_bytes =
        static_cast<uint64_t>(stored_suffix_count) * coordinate_bytes;
    const uint64_t caps_workspace_estimate = parallel_reverse
        ? 2 * component_bytes : 0;
    spdlog::info(
        "Suffix-array index built for {}: storage=memory-only, disk-cache=disabled, "
        "disk-bytes=0, builder={}, legacy-layout-threshold=1024MiB, logical-symbols={}, "
        "text-symbols={}, stored-rows={}, sampling-rate=1, coordinates={} bit, "
        "SA-bytes={}, ISA-bytes={}, LCP-bytes={}, caps-workspace-estimate={}, "
        "LCP-source={}, suffix-links=enabled, prefix-k={}, SIMD-search={}, "
        "text-concat-seconds={:.3f}, largest-suffix-seconds={:.3f}, "
        "largest-suffix-compared-bytes={}, forward-fallback={}, "
        "forward-fallback-seconds={:.3f}, text-reverse-seconds={:.3f}, "
        "buffer-allocation-seconds={:.3f}, reverse-builder-seconds={:.3f}, "
        "lcp-seconds={:.3f}, isa-seconds={:.3f}, prefix-directory-seconds={:.3f}, "
        "total-index-build-seconds={:.3f}, peak-rss-bytes={}",
        species_name, parallel_reverse ? "CaPS" : "divsufsort",
        total_size, text_size, stored_suffix_count,
        coordinates_are_64_bit ? 64 : 32, component_bytes, component_bytes,
        component_bytes, caps_workspace_estimate,
        parallel_reverse ? "CaPS-joint" : "complete-Kasai",
        kSaPrefixLength,
#if defined(__SSE2__)
        "SSE2",
#else
        "scalar",
#endif
        concat_seconds, largest_seconds, largest.compared_bytes,
        forward_fallback ? "yes" : "no", forward_fallback_seconds,
        reverse_seconds, allocation_seconds, builder_seconds, lcp_seconds,
        isa_seconds, prefix_seconds, total_seconds, peakResidentBytes());
    return true;
}

uint64_t Suffix_Array_Index::suffixAt(uint64_t row) const noexcept {
    return coordinates_are_64_bit
        ? suffix_array_64[static_cast<size_t>(row)]
        : suffix_array_32[static_cast<size_t>(row)];
}

uint64_t Suffix_Array_Index::inverseAt(uint64_t position) const noexcept {
    return coordinates_are_64_bit
        ? inverse_suffix_array_64[static_cast<size_t>(position)]
        : inverse_suffix_array_32[static_cast<size_t>(position)];
}

uint64_t Suffix_Array_Index::lcpAt(uint64_t row) const noexcept {
    if (coordinates_are_64_bit) return lcp_64[static_cast<size_t>(row)];
    const uint32_t value = lcp_32[static_cast<size_t>(row)];
    if (!seed_head_length) return value;
    const auto length = static_cast<uint16_t>(value);
    if (length != std::numeric_limits<uint16_t>::max()) return length;
    return std::lower_bound(long_lcps.begin(), long_lcps.end(), row,
        [](const auto& entry, uint64_t key) { return entry.first < key; })->second;
}

bool Suffix_Array_Index::isExcludedReversePosition(
    uint64_t position) const noexcept {
    return std::binary_search(excluded_reverse_positions.begin(),
        excluded_reverse_positions.end(), position);
}

bool Suffix_Array_Index::isExcludedRow(uint64_t row) const noexcept {
    return isExcludedReversePosition(suffixAt(row));
}

void Suffix_Array_Index::buildSeedFilter(uint_t thread_count) {
    seed_filter.clear();
    if (reverse_text.size() < (1U << 15)) return;

    // Up to one byte per reference symbol, capped at the full 16-mer
    // universe (512 MiB). Smaller tables may collide, which only costs a
    // normal suffix-array lookup. All positions are inserted, on every build.
    const uint64_t symbols = std::min<uint64_t>(reverse_text.size(), uint64_t{1} << 29);
    const unsigned bits = static_cast<unsigned>(std::bit_width(symbols * 8) - 1);
    seed_hash_shift = 32 - bits;
    seed_filter.assign((uint64_t{1} << bits) / 64, 0);
    const auto count = static_cast<long long>(reverse_text.size() - kFilterSeedLength + 1);
#pragma omp parallel for schedule(static) num_threads(static_cast<int>(thread_count))
    for (long long pos = 0; pos < count; ++pos) {
        const uint32_t bit = seedHash(reverse_text.data() + pos) >> seed_hash_shift;
        const uint64_t mask = uint64_t{1} << (bit % 64);
        std::atomic_ref<uint64_t> word(seed_filter[bit / 64]);
        if ((word.load(std::memory_order_relaxed) & mask) == 0) {
            word.fetch_or(mask, std::memory_order_relaxed);
        }
    }
}

bool Suffix_Array_Index::mayContainSeed(const char* query) const noexcept {
    const uint32_t bit = seedHash(query) >> seed_hash_shift;
    return (seed_filter[bit / 64] & (uint64_t{1} << (bit % 64))) != 0;
}

void Suffix_Array_Index::buildSeedDirectory(uint_t threads) {
    seed_head_length = 0;
    seed_heads.clear();
    long_lcps.clear();
    const uint64_t rows = stored_suffix_count;
    if (rows < (1U << 19) || coordinates_are_64_bit ||
        rows > std::numeric_limits<uint32_t>::max()) return;

    unsigned head = 8;
    while (head < 13 && (uint64_t{1} << (2 * (head + 1))) <= rows / 8) ++head;
    constexpr uint64_t shard_size = 1U << 17;
    const auto shards = static_cast<long long>((rows + shard_size - 1) / shard_size);
    constexpr uint32_t saturated = std::numeric_limits<uint16_t>::max();
    std::vector<size_t> exception_offsets(shards + 1, 0);
    std::vector<uint8_t> starts_group(shards + 1, true);
#pragma omp parallel for schedule(static) num_threads(static_cast<int>(threads))
    for (long long shard = 0; shard < shards; ++shard) {
        const uint64_t first = static_cast<uint64_t>(shard) * shard_size;
        const uint64_t stop = std::min(rows, first + shard_size);
        starts_group[shard] = first == 0 || lcp_32[first] < head;
        exception_offsets[shard + 1] = std::count_if(
            lcp_32.data() + first, lcp_32.data() + stop,
            [](uint32_t length) { return length >= saturated; });
    }
    for (size_t i = 1; i < exception_offsets.size(); ++i)
        exception_offsets[i] += exception_offsets[i - 1];
    // For extremely repetitive references the raw LCP/ordinary search takes
    // less space than maintaining an extensive overflow table.
    if (exception_offsets.back() > rows / 128) return;
    try {
        seed_heads.resize(size_t{1} << (2 * head));
        long_lcps.resize(exception_offsets.back());
    } catch (const std::bad_alloc&) {
        decltype(seed_heads){}.swap(seed_heads);
        decltype(long_lcps){}.swap(long_lcps);
        return;
    }
#pragma omp parallel for schedule(static) num_threads(static_cast<int>(threads))
    for (long long shard = 0; shard < shards; ++shard) {
        const uint64_t first = static_cast<uint64_t>(shard) * shard_size;
        const uint64_t stop = std::min(rows, first + shard_size);
        size_t next_exception = exception_offsets[shard];
        for (uint64_t begin = first; begin < stop;) {
            uint64_t end = begin + 1;
            while (end < stop && lcp_32[end] >= head) ++end;
            const uint64_t suffix = suffixAt(begin);
            const char* prefix = reverse_text.data() + suffix;
            const bool canonical = reverse_text.size() - suffix >= head &&
                std::all_of(prefix, prefix + head, isSaCanonicalBase);
            if (canonical) {
                auto& bucket = seed_heads[seedHeadKey(prefix, head)];
                // No reads of a neighbor shard during in-place packing. The
                // global start and end of a bucket each have one writer.
                if (begin != first || starts_group[shard]) bucket.begin = static_cast<uint32_t>(begin);
                if (end != stop || starts_group[shard + 1]) bucket.end = static_cast<uint32_t>(end);
            }
            uint32_t tag = 0;
            for (uint64_t row = begin; row < end; ++row) {
                const uint32_t length = lcp_32[row];
                if (canonical && (row == begin || length < head + kSeedTailLength)) {
                    const uint64_t tail = suffixAt(row) + head;
                    tag = referenceTailTag(reverse_text.data() + tail, reverse_text.size() - tail);
                }
                if (length >= saturated)
                    long_lcps[next_exception++] = {static_cast<uint32_t>(row), length};
                lcp_32[row] = (tag << 16) | std::min(length, saturated);
            }
            begin = end;
        }
    }
    seed_head_length = head;
}

SAInterval Suffix_Array_Index::seedInterval(const char* query, SAInterval range) const noexcept {
    const auto bucket = seed_heads[seedHeadKey(query, seed_head_length)];
    const uint64_t first = std::max<uint64_t>(range.l, bucket.begin);
    const uint64_t stop = std::min<uint64_t>(range.r, bucket.end);
    if (first >= stop) return {};
    const uint32_t tag = canonicalTailTag(query + seed_head_length);
    const auto* words = lcp_32.data();
    // Full words need not be sorted within a tag. The two tag boundaries
    // partition the range regardless of the low (LCP) bits.
    auto low = std::lower_bound(words + first, words + stop, tag << 16);
    if (low == words + stop || (*low >> 16) != tag) return {};
    auto high = std::lower_bound(low + 1, words + stop, (tag + 1) << 16);
    return {static_cast<uint_t>(low - words), static_cast<uint_t>(high - words)};
}

void Suffix_Array_Index::buildPrefixDirectory(uint_t thread_count) {
    prefix_directory.assign(kSaPrefixCount, SAInterval{});
    const auto decode = [](size_t code) {
        std::array<char, kSaPrefixLength> pattern{};
        static constexpr std::array<char, 4> bases{'A', 'C', 'G', 'T'};
        for (size_t index = kSaPrefixLength; index-- > 0;) {
            pattern[index] = bases[code & 3U];
            code >>= 2;
        }
        return pattern;
    };
    const auto compare = [&](uint64_t row,
                             const std::array<char, kSaPrefixLength>& pattern) {
        const uint64_t suffix = suffixAt(row);
        const uint64_t available = text_size - suffix;
        const size_t length = static_cast<size_t>(
            std::min<uint64_t>(available, kSaPrefixLength));
        const auto* text = reinterpret_cast<const uint8_t*>(
            reverse_text.data() + suffix);
        for (size_t index = 0; index < length; ++index) {
            const uint8_t left = text[index];
            const uint8_t right = static_cast<uint8_t>(pattern[index]);
            if (left != right) return left < right ? -1 : 1;
        }
        return length < kSaPrefixLength ? -1 : 0;
    };
#pragma omp parallel for schedule(static) num_threads(static_cast<int>(std::max<uint_t>(1, thread_count)))
    for (long long raw_code = 0;
         raw_code < static_cast<long long>(kSaPrefixCount); ++raw_code) {
        const size_t code = static_cast<size_t>(raw_code);
        const auto pattern = decode(code);
        uint64_t lower = 0;
        uint64_t upper = stored_suffix_count;
        while (lower < upper) {
            const uint64_t middle = lower + (upper - lower) / 2;
            if (compare(middle, pattern) < 0) lower = middle + 1;
            else upper = middle;
        }
        const uint64_t begin = lower;
        upper = stored_suffix_count;
        while (lower < upper) {
            const uint64_t middle = lower + (upper - lower) / 2;
            if (compare(middle, pattern) <= 0) lower = middle + 1;
            else upper = middle;
        }
        if (begin != lower) {
            prefix_directory[code] = {
                static_cast<uint_t>(begin), static_cast<uint_t>(lower)};
        }
    }
}

SAInterval Suffix_Array_Index::suffixLinkInterval(SAInterval previous,
    uint_t depth, uint_t shift) const {
    if (previous.empty() || shift == 0 || depth <= shift) {
        return {};
    }

    uint64_t first = previous.l;
    uint64_t last = previous.r;
    while (first < previous.r && isExcludedRow(first)) ++first;
    while (last > first && isExcludedRow(last - 1)) --last;
    if (first == last) return {};

    const uint64_t left_suffix = suffixAt(first);
    const uint64_t right_suffix = suffixAt(last - 1);
    const uint64_t link_limit = total_size;
    if (left_suffix + shift >= link_limit ||
        right_suffix + shift >= link_limit) {
        return {};
    }

    uint64_t left = std::min(inverseAt(left_suffix + shift),
        inverseAt(right_suffix + shift));
    uint64_t right = std::max(inverseAt(left_suffix + shift),
        inverseAt(right_suffix + shift)) + 1;
    const uint64_t target_depth = depth - shift;

    while (left > 0 && lcpAt(left) >= target_depth) --left;
    while (right < stored_suffix_count && lcpAt(right) >= target_depth) ++right;
    return {static_cast<uint_t>(left), static_cast<uint_t>(right)};
}

Suffix_Array_Index::PrefixMatch Suffix_Array_Index::longestPrefix(
    const char* query, uint_t query_length, SAInterval search_range,
    uint_t known_depth, uint_t accepted_frequency_limit) const {
    PrefixMatch result;
    if (query == nullptr || query_length == 0 || search_range.empty()) {
        return result;
    }

    const uint_t searchable_length = query_length;
    if (searchable_length == 0 || known_depth > searchable_length) return result;

    const auto* pattern = reinterpret_cast<const uint8_t*>(query);
    auto compare_row = [&](uint64_t row, uint_t known) {
        const uint64_t suffix = suffixAt(row);
        return comparePatternBytes(
            reinterpret_cast<const uint8_t*>(reverse_text.data()) + suffix,
            reverse_text.size() - static_cast<size_t>(suffix), pattern,
            searchable_length, known);
    };

    uint64_t lower = search_range.l;
    uint64_t upper = search_range.r;
    uint_t left_lcp = known_depth;
    uint_t right_lcp = known_depth;
    while (lower < upper) {
        const uint64_t middle = lower + (upper - lower) / 2;
        const uint_t known = std::min(left_lcp, right_lcp);
        const ByteComparison comparison = compare_row(middle, known);
        if (comparison.order < 0) {
            lower = middle + 1;
            left_lcp = static_cast<uint_t>(comparison.lcp);
        } else {
            upper = middle;
            right_lcp = static_cast<uint_t>(comparison.lcp);
        }
    }

    bool have_best = false;
    uint64_t best_row = 0;
    uint_t best_length = 0;
    // lower and lower - 1 were already compared by lower_bound whenever
    // they are inside this range. Recompare only if exclusions move past them.
    uint64_t row = lower;
    while (row < search_range.r && isExcludedRow(row)) ++row;
    if (row < search_range.r) {
        best_row = row;
        best_length = row == lower ? right_lcp : compare_row(row, known_depth).lcp;
        have_best = true;
    }
    row = lower;
    while (row > search_range.l) {
        if (!isExcludedRow(--row)) {
            const uint_t length = row + 1 == lower ? left_lcp : compare_row(row, known_depth).lcp;
            if (!have_best || length >= best_length) {
                best_row = row;
                best_length = length;
                have_best = true;
            }
            break;
        }
    }
    if (!have_best || best_length == 0) return result;

    result.length = best_length;
    uint64_t left = best_row;
    uint64_t right = best_row + 1;
    uint64_t frequency = 1;
    if (frequency > accepted_frequency_limit) return result;

    while (left > search_range.l && lcpAt(left) >= best_length) {
        --left;
        if (!isExcludedRow(left) &&
            ++frequency > accepted_frequency_limit) return result;
    }
    while (right < search_range.r && lcpAt(right) >= best_length) {
        if (!isExcludedRow(right) &&
            ++frequency > accepted_frequency_limit) return result;
        ++right;
    }

    result.interval = {
        static_cast<uint_t>(left), static_cast<uint_t>(right)};
    result.frequency = static_cast<uint_t>(frequency);
    result.interval_complete = true;
    return result;
}

bool Suffix_Array_Index::originalSuffixLess(uint_t left, uint_t right,
    uint_t shared_prefix) const noexcept {
    if (left == right) return false;
    uint64_t left_pos = left + shared_prefix;
    uint64_t right_pos = right + shared_prefix;
    while (left_pos < text_size && right_pos < text_size) {
        const uint8_t left_byte = static_cast<uint8_t>(
            reverse_text[static_cast<size_t>(text_size - 1 - left_pos)]);
        const uint8_t right_byte = static_cast<uint8_t>(
            reverse_text[static_cast<size_t>(text_size - 1 - right_pos)]);
        if (left_byte != right_byte) return left_byte < right_byte;
        ++left_pos;
        ++right_pos;
    }
    if (left_pos == text_size && right_pos != text_size) return true;
    if (right_pos == text_size && left_pos != text_size) return false;
    return left < right;
}

void Suffix_Array_Index::appendRegion(uint_t ref_global_pos,
    uint_t match_length, RegionVec& region_vec,
    sdsl::int_vector<0>& ref_global_cache,
    SeqPro::Length sampling_interval) const {
    const auto cache_size = ref_global_cache.size();
    std::visit([&](auto&& manager_ptr) {
        using PtrType = std::decay_t<decltype(manager_ptr)>;
        SeqPro::SequenceId seq_id = SeqPro::SequenceIndex::INVALID_ID;

        if (cache_size > 0) {
            const auto cache_index = ref_global_pos / sampling_interval + 1;
            if (cache_index < cache_size) {
                const auto candidate_seq_id = ref_global_cache[cache_index];
                if (candidate_seq_id != SeqPro::SequenceIndex::INVALID_ID) {
                    const SeqPro::SequenceInfo* candidate_info = nullptr;
                    if constexpr (std::is_same_v<PtrType,
                                      std::unique_ptr<SeqPro::SequenceManager>>) {
                        candidate_info = manager_ptr->getIndex()
                            .getSequenceInfo(candidate_seq_id);
                    } else if constexpr (std::is_same_v<PtrType,
                                             std::unique_ptr<SeqPro::MaskedSequenceManager>>) {
                        candidate_info = manager_ptr->getOriginalManager()
                            .getIndex().getSequenceInfo(candidate_seq_id);
                    }
                    if (candidate_info &&
                        ref_global_pos >= candidate_info->masked_global_start_pos &&
                        ref_global_pos < candidate_info->masked_global_start_pos +
                            candidate_info->masked_length) {
                        seq_id = candidate_seq_id;
                        if constexpr (std::is_same_v<PtrType,
                                          std::unique_ptr<SeqPro::SequenceManager>>) {
                            const auto [id, local_pos] =
                                manager_ptr->globalToLocal(ref_global_pos);
                            region_vec.emplace_back(id, local_pos, match_length);
                        } else if constexpr (std::is_same_v<PtrType,
                                                 std::unique_ptr<SeqPro::MaskedSequenceManager>>) {
                            auto local_pos = ref_global_pos -
                                candidate_info->masked_global_start_pos;
                            local_pos = manager_ptr->toOriginalPositionSeparated(
                                seq_id, local_pos);
                            region_vec.emplace_back(seq_id, local_pos, match_length);
                        }
                    }
                }
            }
        }

        if (seq_id == SeqPro::SequenceIndex::INVALID_ID) {
            if constexpr (std::is_same_v<PtrType,
                              std::unique_ptr<SeqPro::SequenceManager>>) {
                const auto [fallback_seq_id, fallback_local_pos] =
                    manager_ptr->globalToLocal(ref_global_pos);
                region_vec.emplace_back(
                    fallback_seq_id, fallback_local_pos, match_length);
            } else if constexpr (std::is_same_v<PtrType,
                                     std::unique_ptr<SeqPro::MaskedSequenceManager>>) {
                const auto [fallback_seq_id, fallback_local_pos] =
                    manager_ptr->globalToLocalSeparated(ref_global_pos);
                region_vec.emplace_back(
                    fallback_seq_id, fallback_local_pos, match_length);
            }
        }
    }, fasta_manager);
}


uint_t Suffix_Array_Index::findSubSeqAnchorsWithCursor(const char* query,
    uint_t query_length, uint_t shift_from_previous,
    SearchCursor* cursor, bool allow_MEM, RegionVec& region_vec,
    uint_t min_anchor_length, bool allow_short_mum,
    uint_t max_anchor_frequency, sdsl::int_vector<0>& ref_global_cache,
    SeqPro::Length sampling_interval) const {
    (void)allow_short_mum;

    uint_t accepted_frequency_limit = max_anchor_frequency;
    if (!allow_MEM) {
        accepted_frequency_limit =
            std::min<uint_t>(accepted_frequency_limit, 1);
    }

    SAInterval search_range{0, stored_suffix_count};
    uint_t known_depth = 0;
    if (cursor != nullptr && cursor->reusable && shift_from_previous > 0 &&
        cursor->raw_match_length > shift_from_previous) {
        const SAInterval linked = suffixLinkInterval(cursor->interval,
            cursor->raw_match_length, shift_from_previous);
        if (!linked.empty()) {
            search_range = linked;
            known_depth = cursor->raw_match_length - shift_from_previous;
        }
    }
    if (cursor != nullptr) *cursor = SearchCursor{};

    if (known_depth < kFilterSeedLength && min_anchor_length >= kFilterSeedLength &&
        !seed_filter.empty() &&
        (query_length < kFilterSeedLength || !mayContainSeed(query))) {
        return 1;
    }

    const unsigned seed_length = seed_head_length + kSeedTailLength;
    if (seed_head_length && min_anchor_length >= seed_length && known_depth < seed_length) {
        if (query_length < seed_length) return 1;
        search_range = seedInterval(query, search_range);
        if (search_range.empty()) return 1;
        known_depth = seed_length;
    } else if (known_depth == 0 && min_anchor_length >= kSaPrefixLength) {
        size_t prefix_code = 0;
        if (!encodeSaPrefix(query, query_length, prefix_code)) return 1;
        const SAInterval prefix_range = prefix_directory[prefix_code];
        if (prefix_range.empty()) return 1;
        search_range = prefix_range;
        known_depth = kSaPrefixLength;
    }

    PrefixMatch prefix = longestPrefix(query, query_length, search_range,
        known_depth, accepted_frequency_limit);
    if (prefix.length < min_anchor_length || !prefix.interval_complete) {
        return 1;
    }

    const uint_t frequency = prefix.frequency;
    if (frequency > max_anchor_frequency || (!allow_MEM && frequency > 1)) {
        return 1;
    }

    if (cursor != nullptr) {
        cursor->interval = prefix.interval;
        cursor->raw_match_length = prefix.length;
        cursor->reusable = true;
    }

    std::vector<uint_t> global_positions;
    global_positions.reserve(frequency);
    for (uint_t row = prefix.interval.l; row < prefix.interval.r; ++row) {
        const uint64_t reverse_position = suffixAt(row);
        if (isExcludedReversePosition(reverse_position)) continue;
        if (reverse_position + prefix.length > text_size) {
            throw std::runtime_error("Suffix-array match exceeds reference text");
        }
        global_positions.push_back(static_cast<uint_t>(
            text_size - reverse_position - prefix.length));
    }
    if (global_positions.size() > 1) {
        std::sort(global_positions.begin(), global_positions.end(),
            [&](uint_t left, uint_t right) {
                return originalSuffixLess(left, right, prefix.length);
            });
    }

    region_vec.reserve(region_vec.size() + global_positions.size());
    for (const uint_t position : global_positions) {
        appendRegion(position, prefix.length, region_vec,
            ref_global_cache, sampling_interval);
    }
    return prefix.length;
}

uint_t Suffix_Array_Index::findSubSeqAnchors(const char* query,
    uint_t query_length, bool allow_MEM, RegionVec& region_vec,
    uint_t min_anchor_length, bool allow_short_mum,
    uint_t max_anchor_frequency, sdsl::int_vector<0>& ref_global_cache,
    SeqPro::Length sampling_interval) const {
    uint_t searchable_length = 0;
    while (searchable_length < query_length &&
           isSaCanonicalBase(query[searchable_length])) ++searchable_length;
    return findSubSeqAnchorsWithCursor(query, searchable_length, 0, nullptr,
        allow_MEM, region_vec, min_anchor_length, allow_short_mum,
        max_anchor_frequency, ref_global_cache, sampling_interval);
}

uint_t Suffix_Array_Index::uniqueAccurateAdvance(
    const SearchCursor& cursor, uint_t minimum) const {
    const uint_t length = cursor.raw_match_length;
    minimum = std::max<uint_t>(1, minimum);
    if (!cursor.reusable || cursor.interval.r - cursor.interval.l != 1 ||
        length <= minimum || length - minimum <= 1) return 1;

    const uint64_t position = suffixAt(cursor.interval.l);
    uint_t shift = length - minimum;
    const auto excluded = std::upper_bound(excluded_reverse_positions.begin(),
        excluded_reverse_positions.end(), position);
    if (excluded != excluded_reverse_positions.end() && *excluded - position <= shift) {
        shift = static_cast<uint_t>(*excluded - position - 1);
    }
    if (position >= total_size || shift >= total_size - position) return 1;

    // A unique suffix of this match makes every longer substring ending
    // there unique too. Its right mismatch (or query end) stays fixed, so
    // all those one-base probes would report the same original start. Test
    // the full SA, including excluded rows; a tie takes the ordinary path.
    while (shift > 1) {
        const uint64_t row = inverseAt(position + shift);
        const uint_t remaining = length - shift;
        if ((row == 0 || lcpAt(row) < remaining) &&
            (row + 1 == stored_suffix_count || lcpAt(row + 1) < remaining)) {
            return shift;
        }
        // A shorter jump is often unique even when the tail is repetitive.
        shift /= 2;
    }
    return 1;
}

MatchVec2DPtr Suffix_Array_Index::findAnchorsImpl(
    ChrIndex query_chr_index, std::string query, SearchMode search_mode,
    Strand strand, bool allow_MEM, uint_t query_offset,
    uint_t min_anchor_length, bool allow_short_mum,
    uint_t max_anchor_frequency, sdsl::int_vector<0>& ref_global_cache,
    SeqPro::Length sampling_interval,
    uint_t accurate_skip_threshold) const {
    if (strand == Strand::FORWARD) {
        std::reverse(query.begin(), query.end());
    } else {
        for (char& ch : query) {
            ch = BASE_COMPLEMENT[static_cast<unsigned char>(ch)];
        }
    }

    auto anchors = std::make_shared<MatchVec2D>();
    const uint_t query_length = query.length();
    uint_t total_length = 0;
    uint_t last_pos = 0;
    uint_t shift_from_previous = 0;
    uint_t searchable_end = 0;
    SearchCursor cursor;

    RegionVec regions;
    while (total_length < query_length) {
        if (total_length >= searchable_end) {
            searchable_end = total_length;
            while (searchable_end < query_length &&
                   isSaCanonicalBase(query[searchable_end])) ++searchable_end;
        }
        regions.clear();
        const uint_t available = searchable_end - total_length;
        if (search_mode != FAST_SEARCH && !cursor.reusable && !seed_filter.empty() &&
            min_anchor_length > kFilterSeedLength && available >= min_anchor_length) {
            // A missing 16-mer at offset d is part of every minimum-length
            // window starting from 0 through d, provided d + 16 <= minimum.
            const uint_t offset = std::min<uint_t>(min_anchor_length - kFilterSeedLength, 32);
            if (!mayContainSeed(query.data() + total_length + offset)) {
                total_length += offset + 1;
                shift_from_previous = 0;
                continue;
            }
        }
        const uint_t match_length = findSubSeqAnchorsWithCursor(
            query.c_str() + total_length, searchable_end - total_length,
            shift_from_previous, &cursor, allow_MEM, regions,
            min_anchor_length, allow_short_mum, max_anchor_frequency,
            ref_global_cache, sampling_interval);

        const Coord_t query_start = strand == Strand::FORWARD
            ? query_length - match_length - total_length + query_offset
            : total_length + query_offset;

        if (!regions.empty()) {
            bool append = true;
            if (search_mode == FAST_SEARCH) {
                const uint_t ref_end_pos = regions[0].start + match_length;
                append = ref_end_pos != last_pos;
                last_pos = ref_end_pos;
            } else if (search_mode == ACCURATE_SEARCH) {
                const uint_t ref_end_pos = regions[0].start;
                append = ref_end_pos != last_pos;
                last_pos = ref_end_pos;
            }

            if (append) {
                MatchVec matches;
                matches.reserve(regions.size());
                for (const auto& region : regions) {
                    matches.emplace_back(region.chr_index, region.start,
                        query_chr_index, query_start, match_length, strand);
                }
                if (!matches.empty()) anchors->emplace_back(std::move(matches));
            }
        }

        uint_t advance = match_length;
        if (search_mode == FAST_SEARCH) {
            advance = std::min(min_anchor_length,
                match_length == 1 ? min_anchor_length : match_length);
        } else if (search_mode == ACCURATE_SEARCH) {
            advance = chooseAccurateSearchAdvance(match_length,
                regions.size(), accurate_skip_threshold);
            if (advance == 1 && regions.size() == 1) {
                advance = uniqueAccurateAdvance(cursor, min_anchor_length);
            }
        }
        shift_from_previous = advance;
        total_length += advance;
    }

    anchors->shrink_to_fit();
    return anchors;
}

MatchVec2DPtr Suffix_Array_Index::findAnchors(ChrIndex query_chr_index,
    std::string query, SearchMode search_mode, Strand strand,
    bool allow_MEM, uint_t query_offset, uint_t min_anchor_length,
    bool allow_short_mum, uint_t max_anchor_frequency,
    sdsl::int_vector<0>& ref_global_cache,
    SeqPro::Length sampling_interval,
    uint_t accurate_skip_threshold) const {
    if (search_mode != FAST_SEARCH && search_mode != MIDDLE_SEARCH &&
        search_mode != ACCURATE_SEARCH) {
        throw std::invalid_argument("Invalid search mode");
    }
    return findAnchorsImpl(query_chr_index, std::move(query), search_mode,
        strand, allow_MEM, query_offset, min_anchor_length,
        allow_short_mum, max_anchor_frequency, ref_global_cache,
        sampling_interval, accurate_skip_threshold);
}

MatchVec2DPtr Suffix_Array_Index::findAnchorsFast(
    ChrIndex query_chr_index, std::string query, Strand strand,
    bool allow_MEM, uint_t query_offset, uint_t min_anchor_length,
    bool allow_short_mum, uint_t max_anchor_frequency,
    sdsl::int_vector<0>& ref_global_cache,
    SeqPro::Length sampling_interval) const {
    return findAnchorsImpl(query_chr_index, std::move(query), FAST_SEARCH,
        strand, allow_MEM, query_offset, min_anchor_length,
        allow_short_mum, max_anchor_frequency, ref_global_cache,
        sampling_interval, 0);
}

MatchVec2DPtr Suffix_Array_Index::findAnchorsMiddle(
    ChrIndex query_chr_index, std::string query, Strand strand,
    bool allow_MEM, uint_t query_offset, uint_t min_anchor_length,
    bool allow_short_mum, uint_t max_anchor_frequency,
    sdsl::int_vector<0>& ref_global_cache,
    SeqPro::Length sampling_interval) const {
    return findAnchorsImpl(query_chr_index, std::move(query), MIDDLE_SEARCH,
        strand, allow_MEM, query_offset, min_anchor_length,
        allow_short_mum, max_anchor_frequency, ref_global_cache,
        sampling_interval, 0);
}

MatchVec2DPtr Suffix_Array_Index::findAnchorsAccurate(
    ChrIndex query_chr_index, std::string query, Strand strand,
    bool allow_MEM, uint_t query_offset, uint_t min_anchor_length,
    bool allow_short_mum, uint_t max_anchor_frequency,
    sdsl::int_vector<0>& ref_global_cache,
    SeqPro::Length sampling_interval,
    uint_t accurate_skip_threshold) const {
    return findAnchorsImpl(query_chr_index, std::move(query), ACCURATE_SEARCH,
        strand, allow_MEM, query_offset, min_anchor_length,
        allow_short_mum, max_anchor_frequency, ref_global_cache,
        sampling_interval, accurate_skip_threshold);
}

void Suffix_Array_Index::bisectAnchors(const std::string& query,
    ChrIndex query_chr_index, Strand strand, bool allow_MEM,
    uint_t query_offset, uint_t query_length, uint_t min_anchor_length,
    bool allow_short_mum, uint_t max_anchor_frequency,
    const MUMInfo& left, const MUMInfo& right, MatchVec2D& out,
    sdsl::int_vector<0>& ref_global_cache,
    SeqPro::Length sampling_interval) const {
    if (right.pos <= left.pos + 1) return;
    const uint_t mid = left.pos + (right.pos - left.pos) / 2;
    RegionVec regions;
    const uint_t mid_length = findSubSeqAnchors(
        query.c_str() + mid, query_length - mid, allow_MEM, regions,
        min_anchor_length, allow_short_mum, max_anchor_frequency,
        ref_global_cache, sampling_interval);
    const bool mid_is_mum = regions.size() == 1;
    const bool same_as_left = left.pos + left.len == mid + mid_length;
    const bool same_as_right = right.pos + right.len == mid + mid_length;

    if (((regions.size() == 1 || allow_MEM) && !mid_is_mum) ||
        (!same_as_left && !same_as_right)) {
        const Coord_t query_start = strand == Strand::FORWARD
            ? query_length - mid_length - mid + query_offset
            : query_offset + mid;
        MatchVec matches;
        matches.reserve(regions.size());
        for (const auto& region : regions) {
            matches.emplace_back(region.chr_index, region.start,
                query_chr_index, query_start, mid_length, strand);
        }
        if (!matches.empty()) out.emplace_back(std::move(matches));
    }

    if (!(left.is_mum && same_as_left)) {
        bisectAnchors(query, query_chr_index, strand, allow_MEM, query_offset,
            query_length, min_anchor_length, allow_short_mum,
            max_anchor_frequency, left,
            {mid, mid_length, mid_is_mum}, out, ref_global_cache,
            sampling_interval);
    }
    if (!(right.is_mum && same_as_right)) {
        bisectAnchors(query, query_chr_index, strand, allow_MEM, query_offset,
            query_length, min_anchor_length, allow_short_mum,
            max_anchor_frequency, {mid, mid_length, mid_is_mum}, right,
            out, ref_global_cache, sampling_interval);
    }
}
