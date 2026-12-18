#include "unidex/barcode_matcher.hpp"
#include "unidex/precomputed_barcode_matcher.hpp"

#include <nlohmann/json.hpp>

#include <sys/resource.h>

#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <optional>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace unidex;

using Json = nlohmann::json;

using Clock = std::chrono::steady_clock;

namespace fs = std::filesystem;


struct Observation {

    std::string sequence;

    std::optional<std::uint32_t> source;
};


using Population = std::vector<Observation>;

using Queries = std::map<std::string, Population>;


std::vector<std::string> load_indexes(
    int argc,
    char** argv,
    int first
)
{
    std::vector<std::string> result;

    std::set<std::string> seen;

    for (int i = first; i < argc; ++i) {

        std::ifstream input(argv[i]);

        if (!input) {

            throw std::runtime_error(
                "Cannot open index file: "
                + std::string(argv[i])
            );
        }

        std::string line;

        while (std::getline(input, line)) {

            if (
                line.empty()
                || line.starts_with("#")
            ) {
                continue;
            }

            std::istringstream fields(line);

            std::string id, sequence, extra;

            if (!(fields >> id >> sequence) || fields >> extra) {

                throw std::runtime_error(
                    "Invalid index row: " + line
                );
            }

            if (seen.insert(sequence).second) {

                result.push_back(sequence);
            }
        }
    }

    if (result.empty()) {

        throw std::runtime_error(
            "Empty benchmark whitelist"
        );
    }

    return result;
}


std::size_t choose(
    std::mt19937_64& rng,
    std::size_t count
)
{
    return std::uniform_int_distribution<std::size_t>(
        0, count - 1
    )(rng);
}


void substitute(
    std::string& sequence,
    std::mt19937_64& rng
)
{
    const auto pos =
        choose(rng, sequence.size());

    char base;

    do {

        base = "ACGT"[choose(rng, 4)];

    } while (base == sequence[pos]);

    sequence[pos] = base;
}


void indel(
    std::string& sequence,
    std::mt19937_64& rng
)
{
    if (sequence.size() > 1 && choose(rng, 2) == 0) {

        sequence.erase(
            choose(rng, sequence.size()),
            1
        );

    } else {

        sequence.insert(
            choose(rng, sequence.size() + 1),
            1,
            "ACGT"[choose(rng, 4)]
        );
    }
}


Queries make_queries(
    const std::vector<std::string>& references,
    std::size_t count,
    BarcodeDistanceMetric metric
)
{
    std::mt19937_64 rng(20261208);

    Queries result;

    for (const auto* name : {

        "exact",
        "substitution",
        "indel",
        "two_edits",
        "random",
        "contains_N"
    }) {

        auto& queries = result[name];

        queries.reserve(count);

        for (std::size_t i = 0; i < count; ++i) {

            const auto index =
                choose(rng, references.size());

            Observation observation;

            observation.sequence =
                references[index];

            observation.source =
                static_cast<std::uint32_t>(index);

            auto& sequence =
                observation.sequence;

            const std::string category(name);

            if (category == "substitution") {

                substitute(sequence, rng);

            } else if (category == "indel") {

                indel(sequence, rng);

            } else if (category == "two_edits") {

                if (metric == BarcodeDistanceMetric::Hamming) {

                    substitute(sequence, rng);

                    // Two substitution operations may
                    // partially or fully cancel.
                    substitute(sequence, rng);

                } else {

                    for (int j = 0; j < 2; ++j) {

                        if (choose(rng, 2) == 0) {

                            substitute(sequence, rng);

                        } else {

                            indel(sequence, rng);
                        }
                    }
                }

            } else if (category == "random") {

                for (auto& base : sequence) {

                    base = "ACGT"[choose(rng, 4)];
                }

                observation.source.reset();

            } else if (category == "contains_N") {

                sequence[choose(rng, sequence.size())] = 'N';
            }

            queries.push_back(
                std::move(observation)
            );
        }
    }

    return result;
}


template<class Matcher>
Json benchmark(
    const Matcher& matcher,
    const Queries& queries
)
{
    Json result = Json::object();

    for (const auto& [category, population] : queries) {

        // Preallocate output storage so reporting and
        // outcome aggregation are outside the timer.

        std::vector<BarcodeMatch> outcomes(
            population.size()
        );

        const auto start = Clock::now();

        for (std::size_t i = 0; i < population.size(); ++i) {

            outcomes[i] =
                matcher.match(population[i].sequence);
        }

        const auto seconds =
            std::chrono::duration<double>(
                Clock::now() - start
            ).count();

        std::map<std::string, std::uint64_t> counts;

        std::uint64_t correct = 0;
        std::uint64_t incorrect = 0;
        std::uint64_t source_known = 0;

        for (std::size_t i = 0; i < outcomes.size(); ++i) {

            const auto& match = outcomes[i];

            ++counts[
                barcode_match_status_name(match.status)
            ];

            if (population[i].source) {

                ++source_known;

                if (match.assigned()) {

                    if (match.barcode_index == population[i].source) {

                        ++correct;

                    } else {

                        ++incorrect;
                    }
                }
            }
        }

        result[category] = {

            {"observations", population.size()},

            {"seconds", seconds},

            {"observations_per_second",
                population.size() / seconds},

            {"outcomes", counts},

            {"source_known", source_known},

            {"correct_assignments", correct},

            {"incorrect_assignments", incorrect}
        };
    }

    return result;
}


template<class A, class B>
std::uint64_t validate(
    const A& reference,
    const B& candidate,
    const Queries& queries,
    std::size_t max_per_category
)
{
    std::uint64_t tested = 0;

    for (const auto& [category, population] : queries) {

        const auto limit =
            std::min(max_per_category, population.size());

        for (std::size_t i = 0; i < limit; ++i) {

            const auto& query =
                population[i].sequence;

            if (
                reference.match(query)
                != candidate.match(query)
            ) {

                throw std::runtime_error(
                    "Backend mismatch: "
                    + category
                    + ": "
                    + query
                );
            }

            ++tested;
        }
    }

    return tested;
}


Json lookup_statistics(
    const BarcodeLookupStatistics& stats
)
{
    return {

        {"entries", stats.entries},

        {"exact", stats.exact},

        {"corrected", stats.corrected},

        {"ambiguous", stats.ambiguous},

        {"allocated_dense_bytes",
            stats.allocated_dense_bytes},

        {"sparse_buckets",
            stats.sparse_buckets}
    };
}


int main(int argc, char** argv)
{
    if (argc < 6) {

        std::cerr
            << "Usage: barcode_matcher_benchmark "
            << "BACKEND METRIC RADIUS QUERIES INDEX.tsv...\n";

        return 1;
    }

    try {

        const std::string backend = argv[1];

        const std::string metric_name = argv[2];

        const auto radius = std::stoull(argv[3]);

        const auto count = std::stoull(argv[4]);

        if (!count) {

            throw std::runtime_error(
                "Query count must be positive"
            );
        }

        BarcodeDistanceMetric metric;

        if (metric_name == "hamming") {

            metric = BarcodeDistanceMetric::Hamming;

        } else if (metric_name == "edit") {

            metric = BarcodeDistanceMetric::Edit;

        } else {

            throw std::runtime_error(
                "Unsupported benchmark metric"
            );
        }

        const auto sequences =
            load_indexes(argc, argv, 5);

        const auto queries =
            make_queries(
                sequences,
                count,
                metric
            );

        Json result = {

            {"backend", backend},

            {"metric", metric_name},

            {"radius", radius},

            {"reference_count", sequences.size()},

            {"queries_per_category", count}
        };

        if (backend == "direct") {

            const auto start = Clock::now();

            BarcodeMatcher matcher(
                sequences,
                {metric, radius}
            );

            result["build_seconds"] =
                std::chrono::duration<double>(
                    Clock::now() - start
                ).count();

            result["results"] =
                benchmark(matcher, queries);

        } else if (
            backend == "sparse"
            || backend == "dense"
        ) {

            PrecomputedMatcherOptions options;

            options.matching = {metric, radius};

            options.backend =
                backend == "sparse"
                ? BarcodeLookupBackend::Sparse
                : BarcodeLookupBackend::Dense;

            const auto start = Clock::now();

            PrecomputedBarcodeMatcher matcher(
                sequences,
                options
            );

            result["build_seconds"] =
                std::chrono::duration<double>(
                    Clock::now() - start
                ).count();

            result["lookup"] =
                lookup_statistics(matcher.statistics());

            BarcodeMatcher reference(
                sequences,
                options.matching
            );

            result["validated_observations"] =
                validate(
                    reference,
                    matcher,
                    queries,
                    5000
                );

            result["results"] =
                benchmark(matcher, queries);

        } else {

            throw std::runtime_error(
                "Unsupported benchmark backend"
            );
        }

        struct rusage usage {};

        if (getrusage(RUSAGE_SELF, &usage) == 0) {

            // Linux reports peak RSS in KiB.

            result["peak_rss_kib"] =
                usage.ru_maxrss;
        }

        std::cout
            << result.dump(4)
            << '\n';

        return 0;

    } catch (const std::exception& error) {

        std::cerr
            << "ERROR: "
            << error.what()
            << '\n';

        return 1;
    }
}
