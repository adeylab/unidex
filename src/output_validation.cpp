#include "unidex/output_validation.hpp"

#include "unidex/alignment_reader.hpp"
#include "unidex/fastq_reader.hpp"

#include <stdexcept>

namespace unidex {

namespace fs = std::filesystem;

PhysicalOutputValidation validate_physical_output(
    const std::vector<fs::path>& paths,
    OutputFormat format,
    OutputLayout layout,
    std::uint64_t expected_bundles
)
{
    PhysicalOutputValidation result;

    const bool paired =
        layout == OutputLayout::PairedEnd;

    const bool fastq =
        format == OutputFormat::Fastq;

    const std::size_t expected_files =
        paired && fastq ? 2 : 1;

    if (paths.size() != expected_files) {

        throw std::invalid_argument(
            "Unexpected physical output file count"
        );
    }

    for (const auto& path : paths) {

        if (
            !fs::is_regular_file(path)
            || fs::is_symlink(path)
        ) {

            throw std::runtime_error(
                "Missing or unsafe output file: "
                + path.string()
            );
        }

        result.bytes += fs::file_size(path);
    }

    if (fastq) {

        FastqReader first(paths.at(0));

        SequencingRecord a;
        SequencingRecord b;

        if (paired) {

            FastqReader second(paths.at(1));

            while (true) {

                const bool have_a =
                    first.next(a);

                const bool have_b =
                    second.next(b);

                if (have_a != have_b) {

                    throw std::runtime_error(
                        "FASTQ mate count mismatch"
                    );
                }

                if (!have_a) {
                    break;
                }

                if (a.name != b.name) {

                    throw std::runtime_error(
                        "FASTQ mate identity mismatch"
                    );
                }

                ++result.bundles;

                result.records += 2;

                result.bases +=
                    a.sequence.size()
                    + b.sequence.size();
            }

        } else {

            while (first.next(a)) {

                ++result.bundles;

                ++result.records;

                result.bases += a.sequence.size();
            }
        }

    } else {

        AlignmentReader reader(paths.at(0));

        SequencingRecord a;
        SequencingRecord b;

        while (reader.next(a)) {

            if (paired) {

                if (!reader.next(b)) {

                    throw std::runtime_error(
                        "Incomplete alignment pair"
                    );
                }

                if (
                    a.name != b.name
                    || a.read_group != b.read_group
                    || a.alignment_flags != 77
                    || b.alignment_flags != 141
                ) {

                    throw std::runtime_error(
                        "Invalid unaligned output pair"
                    );
                }

                result.records += 2;

                result.bases +=
                    a.sequence.size()
                    + b.sequence.size();

            } else {

                if (a.alignment_flags != 4) {

                    throw std::runtime_error(
                        "Invalid single-end alignment flags"
                    );
                }

                ++result.records;

                result.bases += a.sequence.size();
            }

            ++result.bundles;
        }
    }

    if (result.bundles != expected_bundles) {

        throw std::runtime_error(
            "Decoded output bundle count mismatch"
        );
    }

    return result;
}

} // namespace unidex
