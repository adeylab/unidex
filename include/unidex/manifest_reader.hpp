#pragma once

#include "unidex/input_discovery.hpp"

#include <memory>
#include <stdexcept>
#include <utility>

namespace unidex {

struct ManifestBundle {

    SequencingBundle bundle;

    std::string input_group_id;

    std::size_t input_group_index = 0;

    std::uint64_t group_ordinal = 0;

    std::uint64_t global_ordinal = 0;
};


class ManifestReader {

public:

    explicit ManifestReader(
        InputManifest manifest,
        const BundleReaderOptions& options = {},
        std::uint64_t max_records_per_group = 0
    )
        : manifest_(std::move(manifest)),
          options_(options),
          max_records_per_group_(max_records_per_group),
          group_completion_(
              manifest_.groups.size(),
              "not_started"
          )
    {
    }


    bool next(ManifestBundle& output)
    {
        while (group_index_ < manifest_.groups.size()) {

            const auto& group =
                manifest_.groups.at(group_index_);

            try {

                if (
                    reader_
                    && max_records_per_group_
                    && reader_->bundles_read()
                        >= max_records_per_group_
                ) {

                    group_completion_.at(group_index_) =
                        "limit_reached";

                    ++capped_groups_;

                    reader_.reset();

                    ++group_index_;

                    continue;
                }

                if (!reader_) {

                    group_completion_.at(group_index_) =
                        "reading";

                    reader_ =
                        std::make_unique<BundleReader>(
                            group.stream_specs(),
                            options_
                        );
                }

                if (reader_->next(output.bundle)) {

                    output.input_group_id =
                        group.id;

                    output.input_group_index =
                        group_index_;

                    output.group_ordinal =
                        output.bundle.ordinal;

                    output.global_ordinal =
                        ++count_;

                    output.bundle.ordinal =
                        count_;

                    return true;
                }

                // Release the completed physical inputs
                // before opening the next group.

                group_completion_.at(group_index_) =
                    "eof";

                ++exhausted_groups_;

                reader_.reset();

                ++group_index_;

            } catch (const std::exception& error) {

                throw std::runtime_error(
                    "Input group "
                    + group.id
                    + ": "
                    + error.what()
                );
            }
        }

        output = ManifestBundle{};

        return false;
    }


    std::uint64_t bundles_read() const noexcept
    {
        return count_;
    }


    std::size_t completed_groups() const noexcept
    {
        return group_index_;
    }


    const std::vector<std::string>&
    group_completion() const noexcept
    {
        return group_completion_;
    }

    std::size_t capped_groups() const noexcept
    {
        return capped_groups_;
    }

    std::size_t exhausted_groups() const noexcept
    {
        return exhausted_groups_;
    }

private:

    InputManifest manifest_;

    BundleReaderOptions options_;

    std::unique_ptr<BundleReader> reader_;

    std::size_t group_index_ = 0;

    std::uint64_t count_ = 0;

    std::uint64_t max_records_per_group_ = 0;

    std::vector<std::string> group_completion_;

    std::size_t capped_groups_ = 0;

    std::size_t exhausted_groups_ = 0;
};

}  // namespace unidex
