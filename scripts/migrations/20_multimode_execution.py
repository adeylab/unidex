from pathlib import Path

path = Path("src/serial_execution.cpp")
text = path.read_text()

marker = "// Multimode execution contexts."

if marker in text:
    print("MULTIMODE_EXECUTION=ALREADY_APPLIED")
    raise SystemExit(0)


def replace(old, new):

    global text

    count = text.count(old)

    if count != 1:
        raise RuntimeError(
            f"Expected one anchor, found {count}:\n{old}"
        )

    text = text.replace(old, new, 1)


def region(start, end, replacement):

    global text

    if text.count(start) != 1:
        raise RuntimeError(
            f"Invalid start anchor:\n{start}"
        )

    a = text.index(start)
    b = text.index(end, a + len(start))

    text = text[:a] + replacement + text[b:]


# ============================================================
# 1. Validate individual execution profiles.
# ============================================================

replace(
    '''void check_execution_scope(
    const ResolvedRun& run
)
{
    if (run.modes.size() != 1) {

        throw std::runtime_error(
            "Initial serial execution requires one mode"
        );
    }

    const auto& mode = run.modes.front();''',

    '''void check_mode_execution_scope(
    const ResolvedMode& mode
)
{'''
)


# ============================================================
# 2. Validate run-wide compatibility and define mode contexts.
# ============================================================

replace(
    '''} // anonymous namespace


Json execute_serial(''',

    '''void check_execution_scope(
    const ResolvedRun& run
)
{
    if (run.modes.empty()) {

        throw std::runtime_error(
            "No executable assay modes"
        );
    }

    const auto& first =
        run.modes.front().configuration;

    for (const auto& mode : run.modes) {

        check_mode_execution_scope(mode);

        const auto& cfg = mode.configuration;

        // Physical stream requirements can differ.
        // Discovery constructs their union.

        auto input = cfg.at("input");

        auto baseline = first.at("input");

        input.erase("required_streams");
        baseline.erase("required_streams");

        if (input != baseline) {

            throw std::runtime_error(
                "Incompatible shared input settings in "
                + mode.name
            );
        }

        if (
            cfg.at("processing")
            != first.at("processing")
        ) {

            throw std::runtime_error(
                "Incompatible shared processing settings"
            );
        }

        for (const auto* key : {
            "directory",
            "max_open_files",
            "writer_management"
        }) {

            if (
                cfg.at("output").value(
                    key, Json(nullptr)
                )
                != first.at("output").value(
                    key, Json(nullptr)
                )
            ) {

                throw std::runtime_error(
                    std::string(
                        "Incompatible shared output setting: "
                    ) + key
                );
            }
        }
    }
}


// Multimode execution contexts.

struct ModeContext {

    std::string name;

    ExecutableAssay assay;

    OutputAssembler assembler;

    PartitionRouter router;

    UnifiedOutputOptions writer_options;

    bool retire_by_pcr = false;

    std::uint64_t matched = 0;

    std::uint64_t emitted = 0;

    std::uint64_t written_records = 0;

    std::uint64_t retained_bases = 0;

    std::map<std::string, std::uint64_t>
        outcomes;

    std::map<
        BarcodeCombinationKey,
        std::uint64_t
    > cell_counts;

    ModeContext(
        const std::string& run,
        const ResolvedMode& mode,
        const AssayCompilerOptions& compiler,
        const OutputCompilerOptions& output,
        bool ultima
    )
        : name(mode.name),
          assay(compile_assay(mode, compiler)),
          assembler(run, mode),
          router(run, mode),
          writer_options(
              compile_output_options(mode, output)
          )
    {
        if (!ultima) {
            return;
        }

        for (const auto& role :
            assembler.partition_roles()
        ) {

            if (role != "PCR") {
                continue;
            }

            const auto source =
                mode.barcodes.at(role)
                    .configuration.value(
                        "source", Json::object()
                    );

            retire_by_pcr =
                source.value(
                    "type", std::string("")
                ) == "alignment_tag"

                && source.value(
                    "tag", std::string("")
                ) == "RG"

                && source.value(
                    "validate_against_manifest", false
                );
        }
    }
};


} // anonymous namespace


Json execute_serial('''
)


# ============================================================
# 3. Compile every selected mode.
# ============================================================

region(
    '''    ExecutableAssay assay(
        compile_assay(''',

    '''    PartitionManagerOptions partition_options;''',

    '''    OutputCompilerOptions output_options;

    output_options.writer_threads = 1;

    if (ultima) {

        output_options.metadata_values["PCR"] =
            read_groups;
    }

    std::vector<std::unique_ptr<ModeContext>> contexts;

    for (const auto& selected : resolved.modes) {

        contexts.push_back(
            std::make_unique<ModeContext>(
                resolved.name,
                selected,
                compiler_options,
                output_options,
                ultima
            )
        );
    }

    const bool multimode = contexts.size() > 1;

    const auto assignment_policy =
        processing.value(
            "mode_assignment", std::string("all")
        );

    const auto& assembler =
        contexts.front()->assembler;

    const auto& writer_options =
        contexts.front()->writer_options;

'''
)

replace(
    '''    partitions.register_mode(
        mode.name,
        writer_options
    );''',

    '''    for (const auto& context : contexts) {

        partitions.register_mode(
            context->name,
            context->writer_options
        );
    }'''
)


# ============================================================
# 4. Archive compiled assay definitions.
# ============================================================

replace(
    '''    write_json(
        partitions.staging_directory()
            / "_unidex_compiled_assay.json",
        describe_compiled_assay(
            assay.definition()
        )
    );''',

    '''    Json compiled_assays = Json::object();

    for (const auto& context : contexts) {

        compiled_assays[context->name] =
            describe_compiled_assay(
                context->assay.definition()
            );
    }

    write_json(
        partitions.staging_directory()
            / "_unidex_compiled_assay.json",
        multimode
        ? compiled_assays
        : compiled_assays.at(mode.name)
    );'''
)


# ============================================================
# 5. Preserve safe PCR retirement across all modes.
# ============================================================

region(
    '''    bool retire_by_pcr = false;

    if (ultima) {''',

    '''    std::map<std::string, std::size_t>
        last_group_by_pcr;''',

    '''    bool retire_by_pcr = false;

    for (const auto& context : contexts) {

        retire_by_pcr |= context->retire_by_pcr;
    }

'''
)


# ============================================================
# 6. Add multimode accounting.
# ============================================================

replace(
    '''    std::uint64_t assigned = 0;

    std::uint64_t retained_bases = 0;''',

    '''    std::uint64_t assigned = 0;

    std::uint64_t emitted = 0;

    std::uint64_t written_records_total = 0;

    std::uint64_t retained_bases = 0;

    std::uint64_t matched_none = 0;

    std::uint64_t matched_one = 0;

    std::uint64_t matched_multiple = 0;

    std::uint64_t policy_rejected = 0;

    std::vector<std::vector<std::uint64_t>>
        overlap(
            contexts.size(),
            std::vector<std::uint64_t>(
                contexts.size(), 0
            )
        );'''
)

replace(
    '''        auto count_outcome =
            [&](const std::string& status)''',

    '''        auto count_outcome =
            [&](const std::string& status)'''
)


# ============================================================
# 7. Evaluate every assay against the same physical input.
# ============================================================

region(
    '''        const auto assay_start = Clock::now();

        const auto result =
            assay.process(input.bundle);''',

    '''        const auto assembly_start =
            Clock::now();''',

    '''        const auto assay_start = Clock::now();

        std::vector<AssayResult> results;

        std::vector<std::size_t> matching;

        results.reserve(contexts.size());

        for (
            std::size_t i = 0;
            i < contexts.size();
            ++i
        ) {

            auto& context = *contexts[i];

            results.push_back(
                context.assay.process(input.bundle)
            );

            const auto& result = results.back();

            ++context.outcomes[
                assay_status_name(result.status)
            ];

            if (result.assigned()) {

                ++context.matched;

                matching.push_back(i);
            }
        }

        assay_seconds += elapsed(assay_start);

        for (const auto i : matching) {

            for (const auto j : matching) {

                ++overlap[i][j];
            }
        }

        if (matching.empty()) {

            ++matched_none;

            count_outcome(
                multimode
                ? "no_matching_mode"
                : assay_status_name(
                    results.front().status
                )
            );

            continue;
        }

        if (matching.size() == 1) {

            ++matched_one;

        } else {

            ++matched_multiple;
        }

        if (
            assignment_policy == "unique"
            && matching.size() > 1
        ) {

            ++policy_rejected;

            count_outcome("ambiguous_mode");

            continue;
        }

        if (assignment_policy == "first") {

            matching.resize(1);
        }

        count_outcome("assigned");

        ++assigned;

        increment(stats, "assigned");

        for (const auto i : matching) {

        auto& context = *contexts[i];

        const auto& result = results[i];

        const auto& assembler = context.assembler;

        const auto& router = context.router;

        const auto& writer_options =
            context.writer_options;

'''
)


# Retirement eligibility is mode-specific.

replace(
    '''        if (retire_by_pcr) {

            // Verify the assay's PCR assignment against''',

    '''        if (context.retire_by_pcr) {

            // Verify the assay's PCR assignment against'''
)


# Cell identity is mode-scoped for multimode runs.

replace(
    '''        ++cell_counts[
            assembled.barcode_identity
        ];''',

    '''        ++context.cell_counts[
            assembled.barcode_identity
        ];

        auto cell_identity =
            assembled.barcode_identity;

        if (multimode) {

            cell_identity.insert(
                cell_identity.begin(),
                context.name
            );
        }

        ++cell_counts[cell_identity];'''
)

replace(
    '''        ++assigned;

        const auto bases =''',

    '''        ++emitted;

        ++context.emitted;

        const auto records =
            assembled.bundle.second
            ? std::uint64_t{2}
            : std::uint64_t{1};

        written_records_total += records;

        context.written_records += records;

        const auto bases ='''
)

replace(
    '''        retained_bases += bases;

        increment(stats, "assigned");

        stats["retained_bases"] =''',

    '''        retained_bases += bases;

        context.retained_bases += bases;

        increment(stats, "emitted_bundles");

        stats["retained_bases"] ='''
)

replace(
    '''        if (physical % 1000000 == 0) {''',

    '''        } // selected mode outputs

        if (physical % 1000000 == 0) {'''
)


# ============================================================
# 8. Correct physical output and cell-count reconciliation.
# ============================================================

replace(
    '''    const auto written_records =
        assigned * records_per_bundle;''',

    '''    const auto written_records =
        written_records_total;'''
)

replace(
    '''        output_summary.at("bundles_written") != assigned''',

    '''        output_summary.at("bundles_written") != emitted'''
)

replace(
    '''    if (cell_total != assigned) {''',

    '''    if (cell_total != emitted) {'''
)

replace(
    '''        {"written", assigned},''',

    '''        {"written", emitted},'''
)

replace(
    '''        {"written_bundles", assigned},''',

    '''        {"written_bundles", emitted},'''
)


# ============================================================
# 9. Multimode reporting.
# ============================================================

replace(
    '''    report["status"] = "complete";''',

    '''    if (multimode) {

        report["schema_version"] = 2;

        report["mode"] = nullptr;

        report["output_format"] = "per_mode";

        report["output_layout"] = "per_mode";

        report["partition_roles"] = nullptr;

        report["mode_assignment"] =
            assignment_policy;

        report["mode_count"] = contexts.size();

        report["mode_order"] = Json::array();

        report["modes"] = Json::object();

        std::uint64_t emitted_check = 0;

        std::uint64_t record_check = 0;

        std::uint64_t base_check = 0;

        for (const auto& context : contexts) {

            report["mode_order"].push_back(
                context->name
            );

            emitted_check += context->emitted;

            record_check +=
                context->written_records;

            base_check += context->retained_bases;

            report["modes"][context->name] = {

                {"matched_bundles",
                    context->matched},

                {"emitted_bundles",
                    context->emitted},

                {"written_records",
                    context->written_records},

                {"retained_bases",
                    context->retained_bases},

                {"unique_barcode_combinations",
                    context->cell_counts.size()},

                {"outcomes",
                    context->outcomes},

                {"partition_roles",
                    context->assembler.partition_roles()},

                {"retirement_policy",
                    context->retire_by_pcr
                    ? "manifest_pcr"
                    : "finalize_only"}
            };
        }

        if (
            emitted_check != emitted
            || record_check != written_records
            || base_check != retained_bases
        ) {

            throw std::runtime_error(
                "Multimode output accounting mismatch"
            );
        }

        report["mode_matching"] = {

            {"zero_matches", matched_none},

            {"one_match", matched_one},

            {"multiple_matches", matched_multiple},

            {"policy_rejected", policy_rejected},

            {"not_evaluated",
                physical
                - matched_none
                - matched_one
                - matched_multiple},

            {"pairwise_overlap", overlap}
        };

        report["cell_identity_scope"] = "mode";

        report["partition_retirement_policy"] =
            "per_mode";
    }

    report["status"] = "complete";'''
)

path.write_text(text)

print("MULTIMODE_EXECUTION=PASS")
