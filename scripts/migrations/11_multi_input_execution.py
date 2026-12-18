from pathlib import Path

pending = {}


def replace(text, old, new):

    assert text.count(old) == 1, old[:200]

    return text.replace(old, new, 1)


# ============================================================
# ManifestReader: optional per-group record limit
# ============================================================

path = Path("include/unidex/manifest_reader.hpp")

text = path.read_text()

text = replace(
    text,
    """        const BundleReaderOptions& options = {}
    )""",
    """        const BundleReaderOptions& options = {},
        std::uint64_t max_records_per_group = 0
    )"""
)

text = replace(
    text,
    """          options_(options)
    {
    }""",
    """          options_(options),
          max_records_per_group_(max_records_per_group),
          group_completion_(
              manifest_.groups.size(),
              "not_started"
          )
    {
    }"""
)

text = replace(
    text,
    """            try {

                if (!reader_) {""",
    """            try {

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
                        "reading";"""
)

text = replace(
    text,
    """                reader_.reset();

                ++group_index_;

            } catch""",
    """                group_completion_.at(group_index_) =
                    "eof";

                ++exhausted_groups_;

                reader_.reset();

                ++group_index_;

            } catch"""
)

text = replace(
    text,
    """private:

    InputManifest manifest_;""",
    """    const std::vector<std::string>&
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

    InputManifest manifest_;"""
)

text = replace(
    text,
    """    std::uint64_t count_ = 0;""",
    """    std::uint64_t count_ = 0;

    std::uint64_t max_records_per_group_ = 0;

    std::vector<std::string> group_completion_;

    std::size_t capped_groups_ = 0;

    std::size_t exhausted_groups_ = 0;"""
)

pending[path] = text


# ============================================================
# Extend the serial execution interface
# ============================================================

path = Path("include/unidex/serial_execution.hpp")

text = path.read_text()

text = replace(
    text,
    '#include "unidex/configuration.hpp"',
    '''#include "unidex/configuration.hpp"

#include <cstdint>'''
)

text = replace(
    text,
    """    const MergedRun& merged
);""",
    """    const MergedRun& merged,
    std::uint64_t max_records_per_group = 0
);"""
)

pending[path] = text


# ============================================================
# Execution controller
# ============================================================

path = Path("src/serial_execution.cpp")

text = path.read_text()

text = replace(
    text,
    """Json execute_serial(
    const MergedRun& merged
)""",
    """Json execute_serial(
    const MergedRun& merged,
    std::uint64_t max_records_per_group
)"""
)

text = replace(
    text,
    """    ManifestReader reader(
        manifest,
        reader_options
    );""",
    """    ManifestReader reader(
        manifest,
        reader_options,
        max_records_per_group
    );"""
)

anchor = """    const auto close_start = Clock::now();"""

addition = """    // Distinguish complete physical inputs from
    // inputs intentionally truncated for development.

    for (
        std::size_t i = 0;
        i < group_statistics.size();
        ++i
    ) {

        auto& stats = group_statistics.at(i);

        auto completion =
            reader.group_completion().at(i);

        if (completion == "reading") {

            completion = "global_limit_reached";
        }

        stats["completion"] = completion;

        const auto& metadata =
            manifest.groups.at(i).ultima_metadata;

        const auto vendor_count =
            metadata.value(
                "vendor_total_reads",
                Json(nullptr)
            );

        stats["vendor_total_reads"] = vendor_count;

        stats["read_count_validation"] =
            "not_available";

        if (!vendor_count.is_null()) {

            if (completion == "eof") {

                if (
                    stats.at("physical_records")
                    != vendor_count
                ) {

                    throw std::runtime_error(
                        "Complete physical record count "
                        "disagrees with vendor metadata: "
                        + manifest.groups.at(i).id
                    );
                }

                stats["read_count_validation"] =
                    "exact_match";

            } else {

                if (
                    stats.at("physical_records")
                        .get<std::uint64_t>()
                    > vendor_count.get<std::uint64_t>()
                ) {

                    throw std::runtime_error(
                        "Processed record count exceeds "
                        "vendor metadata"
                    );
                }

                stats["read_count_validation"] =
                    "partial_input";
            }
        }
    }

"""

text = replace(text, anchor, addition + anchor)

text = replace(
    text,
    '        {"max_reads", limit},',
    '''        {"max_reads", limit},

        {"max_records_per_group",
            max_records_per_group},

        {"development_record_limit",
            limit > 0 || max_records_per_group > 0},'''
)

text = replace(
    text,
    '        {"reached_input_eof", reached_eof},',
    '''        {"reached_input_eof",
            reached_eof && reader.capped_groups() == 0},

        {"traversed_all_input_groups", reached_eof},'''
)

text = replace(
    text,
    '''        {"completed_input_groups",
            reader.completed_groups()},''',
    '''        {"completed_input_groups",
            reader.exhausted_groups()},

        {"capped_input_groups",
            reader.capped_groups()},

        {"traversed_input_groups",
            reader.completed_groups()},'''
)

pending[path] = text


# ============================================================
# Explicit development-only CLI control
# ============================================================

path = Path("src/main.cpp")

text = path.read_text()

text = replace(
    text,
    "    bool execute = false;",
    """    bool execute = false;

    std::uint64_t max_records_per_group = 0;"""
)

anchor = """    app.add_option(
        "--preflight-records","""

addition = """    app.add_option(
        "--max-reads-per-group",
        max_records_per_group,
        "Development only: limit records per physical input group"
    )->check(CLI::PositiveNumber)->needs(execute_option);

"""

text = replace(text, anchor, addition + anchor)

text = replace(
    text,
    "unidex::execute_serial(merged);",
    """unidex::execute_serial(
                        merged,
                        max_records_per_group
                    );"""
)

pending[path] = text


# Apply only after all anchors have been checked.

for path, text in pending.items():

    path.write_text(text)

    print("Updated:", path)

print("MULTI_INPUT_EXECUTION_PATCH=PASS")
