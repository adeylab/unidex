#define main barcode_single_thread_benchmark_main

#include "barcode_matcher_benchmark.cpp"

#undef main

#include "unidex/adaptive_barcode_matcher.hpp"

#include <barrier>
#include <thread>
#include <numeric>


struct WorkerResult {

    std::uint64_t assigned = 0;

    std::uint64_t ambiguous = 0;

    std::uint64_t unmatched = 0;

    std::uint64_t invalid = 0;

    std::uint64_t checksum = 0;
};


int main(int argc, char** argv)
{
    if (argc < 7) {

        std::cerr
            << "Usage: barcode_parallel_benchmark "
            << "BACKEND THREADS QUERIES N_FRACTION "
            << "RADIUS INDEX.tsv...\n";

        return 1;
    }

    try {

        const std::string backend = argv[1];

        const int threads = std::stoi(argv[2]);

        const auto count = std::stoull(argv[3]);

        const double n_fraction = std::stod(argv[4]);

        const auto radius = std::stoull(argv[5]);

        if (
            threads < 1
            || count == 0
            || threads > count
            || !(n_fraction >= 0.0 && n_fraction <= 1.0)
        ) {

            throw std::runtime_error(
                "Invalid benchmark settings"
            );
        }

        auto references =
            load_indexes(argc, argv, 6);

        AdaptiveMatcherOptions options;

        options.matching = {
            BarcodeDistanceMetric::Edit,
            radius
        };

        if (backend == "dense") {

            options.strategy =
                MatcherStrategy::Dense;

        } else if (backend == "sparse") {

            options.strategy =
                MatcherStrategy::Sparse;

        } else if (backend != "auto") {

            throw std::runtime_error(
                "Unsupported backend"
            );
        }

        // Allow explicit radius-two dense testing.

        options.maximum_dense_bytes =
            256ULL * 1024 * 1024;

        const auto build_start = Clock::now();

        AdaptiveBarcodeMatcher matcher(
            references, options
        );

        const double build_seconds =
            std::chrono::duration<double>(
                Clock::now() - build_start
            ).count();

        // Use a finite shuffled query pool and repeat it
        // to isolate matcher scaling from enormous
        // allocation and query-generation requirements.

        const auto pool_size =
            std::min<std::size_t>(
                count,
                1000000
            );

        std::vector<std::string> observations;

        observations.reserve(pool_size);

        std::mt19937_64 rng(20261208);

        std::uniform_real_distribution<double>
            uniform(0.0, 1.0);

        std::map<std::string, std::uint64_t>
            query_categories;

        for (
            std::size_t i = 0;
            i < pool_size;
            ++i
        ) {

            auto sequence =
                references[
                    choose(rng, references.size())
                ];

            if (uniform(rng) < n_fraction) {

                sequence[
                    choose(rng, sequence.size())
                ] = 'N';

                ++query_categories["contains_N"];

            } else {

                const auto draw = uniform(rng);

                if (draw < 0.90) {

                    ++query_categories["exact"];

                } else if (draw < 0.95) {

                    substitute(sequence, rng);

                    ++query_categories["substitution"];

                } else if (draw < 0.98) {

                    indel(sequence, rng);

                    ++query_categories["indel"];

                } else {

                    for (auto& base : sequence) {

                        base = "ACGT"[choose(rng, 4)];
                    }

                    ++query_categories["random"];
                }
            }

            observations.push_back(
                std::move(sequence)
            );
        }

        std::vector<WorkerResult>
            results(threads);

        std::barrier start_barrier(threads + 1);

        std::vector<std::jthread> workers;

        workers.reserve(threads);

        for (int worker = 0; worker < threads; ++worker) {

            const auto begin =
                count * worker / threads;

            const auto end =
                count * (worker + 1) / threads;

            workers.emplace_back(
                [&, worker, begin, end]() {

                    WorkerResult local;

                    start_barrier.arrive_and_wait();

                    for (
                        auto i = begin;
                        i < end;
                        ++i
                    ) {

                        const auto& query =
                            observations[i % pool_size];

                        const auto match =
                            matcher.match(query);

                        if (match.assigned()) {

                            ++local.assigned;

                        } else if (
                            match.status
                                == BarcodeMatchStatus::Ambiguous
                        ) {

                            ++local.ambiguous;

                        } else if (
                            match.status
                                == BarcodeMatchStatus::Unmatched
                        ) {

                            ++local.unmatched;

                        } else {

                            ++local.invalid;
                        }

                        local.checksum +=
                            static_cast<std::uint64_t>(
                                match.status
                            )
                            + 7ULL
                                * match.barcode_index.value_or(0)
                            + 1009ULL
                                * match.distance.value_or(0)
                            + 65537ULL
                                * match.candidate_count;
                    }

                    results[worker] = local;
                }
            );
        }

        const auto start = Clock::now();

        start_barrier.arrive_and_wait();

        for (auto& worker : workers) {

            worker.join();
        }

        const double seconds =
            std::chrono::duration<double>(
                Clock::now() - start
            ).count();

        WorkerResult total;

        for (const auto& r : results) {

            total.assigned += r.assigned;

            total.ambiguous += r.ambiguous;

            total.unmatched += r.unmatched;

            total.invalid += r.invalid;

            total.checksum += r.checksum;
        }

        if (
            total.assigned
            + total.ambiguous
            + total.unmatched
            + total.invalid
            != count
        ) {

            throw std::runtime_error(
                "Benchmark outcome count mismatch"
            );
        }

        Json result = {

            {"backend",
                matcher_strategy_name(
                    matcher.selection().strategy
                )},

            {"threads", threads},

            {"radius", radius},

            {"observations", count},

            {"query_pool_size", pool_size},

            {"query_pool_categories", query_categories},

            {"n_fraction", n_fraction},

            {"reference_count", references.size()},

            {"build_seconds", build_seconds},

            {"seconds", seconds},

            {"observations_per_second", count / seconds},

            {"assigned", total.assigned},

            {"ambiguous", total.ambiguous},

            {"unmatched", total.unmatched},

            {"invalid", total.invalid},

            {"checksum", total.checksum}
        };

        struct rusage usage {};

        if (getrusage(RUSAGE_SELF, &usage) == 0) {

            result["peak_rss_kib"] =
                usage.ru_maxrss;
        }

        std::cout << result.dump(4) << '\n';

        return 0;

    } catch (const std::exception& error) {

        std::cerr
            << "ERROR: "
            << error.what()
            << '\n';

        return 1;
    }
}
