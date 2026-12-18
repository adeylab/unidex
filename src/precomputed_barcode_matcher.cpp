#include "unidex/precomputed_barcode_matcher.hpp"

#include "unidex/barcode_neighborhood.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <utility>

namespace unidex {

namespace {

struct LookupEntry {

    std::uint32_t barcode_index = 0;

    std::uint16_t candidate_count = 0;

    std::uint8_t distance = 0;

    std::uint8_t reserved = 0;
};


static_assert(sizeof(LookupEntry) == 8);


std::vector<std::string> matching_sequences(
    const BarcodeSet& barcodes
)
{
    std::vector<std::string> sequences;

    sequences.reserve(barcodes.entries.size());

    for (const auto& entry : barcodes.entries) {

        sequences.push_back(
            entry.matching_sequence
        );
    }

    return sequences;
}


void update_entry(
    LookupEntry& entry,
    std::uint32_t index,
    std::uint8_t distance
)
{
    if (
        entry.candidate_count == 0
        || distance < entry.distance
    ) {

        entry.barcode_index = index;

        entry.distance = distance;

        entry.candidate_count = 1;

    } else if (distance == entry.distance) {

        if (
            entry.candidate_count
            == std::numeric_limits<std::uint16_t>::max()
        ) {

            throw std::runtime_error(
                "Lookup candidate count overflow"
            );
        }

        ++entry.candidate_count;
    }
}


BarcodeMatch convert_entry(
    const LookupEntry& entry,
    std::size_t observed_length,
    const BarcodeMatcher& reference
)
{
    BarcodeMatch result;

    result.observed_length = observed_length;

    if (entry.candidate_count == 0) {

        return result;
    }

    result.distance = entry.distance;

    result.candidate_count = entry.candidate_count;

    if (entry.candidate_count > 1) {

        result.status = BarcodeMatchStatus::Ambiguous;

        return result;
    }

    result.status =
        entry.distance == 0
        ? BarcodeMatchStatus::Exact
        : BarcodeMatchStatus::Corrected;

    result.barcode_index = entry.barcode_index;

    result.matched_length =
        reference.sequence(entry.barcode_index).size();

    return result;
}


}  // anonymous namespace


struct PrecomputedBarcodeMatcher::Impl {

    PrecomputedMatcherOptions options;

    BarcodeMatcher reference;

    std::unordered_map<
        PackedSequence,
        LookupEntry,
        PackedSequenceHash
    > sparse;

    std::array<
        std::vector<LookupEntry>,
        33
    > dense;

    BarcodeLookupStatistics stats;


    Impl(
        std::vector<std::string> sequences,
        const PrecomputedMatcherOptions& opts
    )
        : options(opts),
          reference(
              std::move(sequences),
              opts.matching
          )
    {
    }


    void allocate_dense(
        const std::set<unsigned int>& lengths
    )
    {
        std::size_t bytes = 0;

        // Check the complete allocation before
        // constructing any dense table.

        for (const auto length : lengths) {

            if (
                2 * length
                >= std::numeric_limits<std::size_t>::digits
            ) {

                throw std::runtime_error(
                    "Dense lookup length exceeds addressable range"
                );
            }

            const std::size_t entries =
                std::size_t{1} << (2 * length);

            if (
                entries
                > (options.maximum_dense_bytes - bytes)
                    / sizeof(LookupEntry)
            ) {

                throw std::runtime_error(
                    "Dense lookup exceeds configured memory limit"
                );
            }

            bytes += entries * sizeof(LookupEntry);
        }

        for (const auto length : lengths) {

            dense.at(length).resize(
                std::size_t{1} << (2 * length)
            );
        }

        stats.allocated_dense_bytes = bytes;
    }


    void add(
        const BarcodeNeighbor& neighbor,
        std::uint32_t barcode_index
    )
    {
        if (neighbor.sequence.length == 0) {

            // Empty observations are invalid by
            // the common matcher contract.

            return;
        }

        if (options.backend == BarcodeLookupBackend::Sparse) {

            update_entry(
                sparse[neighbor.sequence],
                barcode_index,
                neighbor.distance
            );

        } else {

            update_entry(
                dense.at(neighbor.sequence.length).at(
                    neighbor.sequence.bits
                ),
                barcode_index,
                neighbor.distance
            );
        }
    }


    void count_entry(const LookupEntry& entry)
    {
        if (!entry.candidate_count) {
            return;
        }

        ++stats.entries;

        if (entry.candidate_count > 1) {

            ++stats.ambiguous;

        } else if (entry.distance == 0) {

            ++stats.exact;

        } else {

            ++stats.corrected;
        }
    }


    void build()
    {
        const auto metric =
            options.matching.metric;

        const auto radius =
            options.matching.maximum_distance;

        if (radius > 2) {

            throw std::invalid_argument(
                "Precomputed matcher supports radius 0-2"
            );
        }

        if (
            reference.size()
            > std::numeric_limits<std::uint16_t>::max()
        ) {

            throw std::invalid_argument(
                "Precomputed matcher exceeds candidate capacity"
            );
        }

        std::vector<PackedSequence> packed;

        packed.reserve(reference.size());

        std::set<unsigned int> lengths;

        for (std::size_t i = 0; i < reference.size(); ++i) {

            const auto sequence = pack_sequence(
                reference.sequence(
                    static_cast<std::uint32_t>(i)
                )
            );

            if (!sequence) {

                throw std::invalid_argument(
                    "Precomputed matching requires packed ACGT references"
                );
            }

            if (
                metric == BarcodeDistanceMetric::Edit
                && sequence->length + radius > 32
            ) {

                throw std::invalid_argument(
                    "Edit neighborhood exceeds packed length"
                );
            }

            packed.push_back(*sequence);

            const unsigned int length =
                sequence->length;

            if (metric == BarcodeDistanceMetric::Edit) {

                const auto minimum = std::max<std::size_t>(
                    1,
                    length > radius ? length - radius : 0
                );

                const auto maximum =
                    length + radius;

                for (
                    auto n = minimum;
                    n <= maximum;
                    ++n
                ) {

                    lengths.insert(
                        static_cast<unsigned int>(n)
                    );
                }

            } else {

                lengths.insert(length);
            }
        }

        if (options.backend == BarcodeLookupBackend::Dense) {

            allocate_dense(lengths);
        }

        for (std::size_t i = 0; i < packed.size(); ++i) {

            const auto neighborhood =
                barcode_neighborhood(
                    packed[i],
                    metric,
                    radius
                );

            for (const auto& neighbor : neighborhood) {

                add(
                    neighbor,
                    static_cast<std::uint32_t>(i)
                );
            }
        }

        if (options.backend == BarcodeLookupBackend::Sparse) {

            stats.sparse_buckets = sparse.bucket_count();

            for (const auto& [key, entry] : sparse) {

                count_entry(entry);
            }

        } else {

            for (const auto& table : dense) {

                for (const auto& entry : table) {

                    count_entry(entry);
                }
            }
        }
    }
};


PrecomputedBarcodeMatcher::PrecomputedBarcodeMatcher(
    const BarcodeSet& barcodes,
    const PrecomputedMatcherOptions& options
)
    : PrecomputedBarcodeMatcher(
        matching_sequences(barcodes),
        options
    )
{
}


PrecomputedBarcodeMatcher::PrecomputedBarcodeMatcher(
    std::vector<std::string> sequences,
    const PrecomputedMatcherOptions& options
)
    : impl_(
        std::make_unique<Impl>(
            std::move(sequences),
            options
        )
    )
{
    impl_->build();
}


PrecomputedBarcodeMatcher::~PrecomputedBarcodeMatcher()
    = default;


BarcodeMatch PrecomputedBarcodeMatcher::match(
    std::string_view observation
) const
{
    if (observation.empty()) {

        return impl_->reference.match(observation);
    }

    const auto packed =
        pack_sequence(observation);

    if (!packed) {

        // N-containing or otherwise nonpackable
        // observations retain reference semantics.

        return impl_->reference.match(observation);
    }

    return match_packed(*packed);
}


BarcodeMatch PrecomputedBarcodeMatcher::match_packed(
    PackedSequence packed
) const
{
    BarcodeMatch unmatched;

    unmatched.observed_length =
        packed.length;

    if (
        impl_->options.backend
        == BarcodeLookupBackend::Sparse
    ) {

        const auto it =
            impl_->sparse.find(packed);

        if (it == impl_->sparse.end()) {
            return unmatched;
        }

        return convert_entry(
            it->second,
            packed.length,
            impl_->reference
        );
    }

    const auto& table =
        impl_->dense.at(packed.length);

    if (table.empty()) {
        return unmatched;
    }

    return convert_entry(
        table[packed.bits],
        packed.length,
        impl_->reference
    );
}


const std::string& PrecomputedBarcodeMatcher::sequence(
    std::uint32_t barcode_index
) const
{
    return impl_->reference.sequence(barcode_index);
}


std::size_t
PrecomputedBarcodeMatcher::size() const noexcept
{
    return impl_->reference.size();
}


const BarcodeLookupStatistics&
PrecomputedBarcodeMatcher::statistics() const noexcept
{
    return impl_->stats;
}

}  // namespace unidex
