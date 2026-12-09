#!/usr/bin/env python3

from pathlib import Path

path = Path("src/ultima_discovery.cpp")

text = path.read_text()


def replace(old, new):

    global text

    count = text.count(old)

    if count != 1:

        raise RuntimeError(
            f"Expected one anchor, found {count}:\n"
            f"{old[:200]}"
        )

    text = text.replace(old, new, 1)


# ============================================================
# Load eligible Ultima PCR index sets.
#
# Retain multiple matches explicitly rather than choosing
# an arbitrary plate when identical sequences are reused.
# ============================================================

anchor = """Json pcr_identity_summary(
    const PCRIdentity& identity
)"""

addition = r'''
using PCRAnnotationMap =
    std::map<
        std::string,
        std::vector<PCRIdentity>
    >;


PCRAnnotationMap load_automatic_pcr_annotations(
    const MergedRun& run,
    const std::string& identifier_column,
    Json& recognized_sets
)
{
    const auto& config =
        run.modes.front().configuration;

    const auto registry_settings =
        config.value(
            "index_registry",
            Json::object()
        );

    fs::path directory =
        config.at("paths").value(
            "indexes",
            std::string("indexes")
        );

    if (directory.is_relative()) {

        directory =
            run.installation_root / directory;
    }

    PCRAnnotationMap result;

    if (!fs::exists(directory)) {

        return result;
    }

    if (!fs::is_directory(directory)) {

        throw std::runtime_error(
            "Index registry is not a directory: "
            + directory.string()
        );
    }

    auto extensions =
        registry_settings.value(
            "extensions",
            std::vector<std::string>{
                ".tsv", ".txt"
            }
        );

    for (auto& extension : extensions) {

        if (extension.empty()) {

            throw std::runtime_error(
                "Empty index registry extension"
            );
        }

        if (extension.front() != '.') {

            extension = "." + extension;
        }
    }

    std::set<std::string> names;

    for (
        const auto& entry
        : fs::directory_iterator(directory)
    ) {

        if (!entry.is_regular_file()) {

            continue;
        }

        const auto extension =
            entry.path().extension().string();

        if (
            std::find(
                extensions.begin(),
                extensions.end(),
                extension
            ) == extensions.end()
        ) {

            continue;
        }

        const auto name =
            entry.path().stem().string();

        if (!name.starts_with("pcr_ultima_")) {

            continue;
        }

        if (!names.insert(name).second) {

            throw std::runtime_error(
                "Multiple registry files for "
                "Ultima PCR index set: " + name
            );
        }
    }

    for (const auto& name : names) {

        const Json selection = {

            {"indexes", Json::array({name})}
        };

        const auto identities =
            load_pcr_selection(
                run,
                selection,
                identifier_column
            );

        recognized_sets.push_back({

            {"name", name},

            {"wells", identities.size()}
        });

        for (
            const auto& [sequence, identity]
            : identities
        ) {

            result[sequence].push_back(
                identity
            );
        }
    }

    return result;
}


'''

replace(anchor, addition + anchor)


# ============================================================
# Initialize automatic registry recognition.
# ============================================================

anchor = """    std::vector<InputGroup> selected;"""

addition = """    Json recognized_sets = Json::array();

    PCRAnnotationMap annotations;

    if (!explicit_selection) {

        annotations =
            load_automatic_pcr_annotations(
                run,
                identifier_column,
                recognized_sets
            );
    }

    std::size_t annotated_crams = 0;

    std::size_t unannotated_crams = 0;

    std::size_t ambiguous_annotation_crams = 0;

    std::map<std::string, std::size_t>
        annotated_plate_counts;

"""

replace(anchor, addition + anchor)


# ============================================================
# Annotate automatically discovered PCR sequences.
# ============================================================

anchor = """            // When a collection is explicitly selected,"""

addition = """            if (!explicit_selection) {

                const auto annotation =
                    annotations.find(
                        identity->sequence
                    );

                if (
                    annotation == annotations.end()
                ) {

                    row["annotation_status"] =
                        "unknown";

                    ++unannotated_crams;

                } else if (
                    annotation->second.size() != 1
                ) {

                    row["annotation_status"] =
                        "ambiguous";

                    row["annotation_candidates"] =
                        Json::array();

                    for (
                        const auto& candidate
                        : annotation->second
                    ) {

                        row["annotation_candidates"]
                            .push_back(
                                pcr_identity_summary(
                                    candidate
                                )
                            );
                    }

                    ++ambiguous_annotation_crams;

                    warnings.push_back(
                        "Ambiguous PCR plate identity: "
                        + filename
                    );

                } else {

                    const auto& annotation_identity =
                        annotation->second.front();

                    row.update(
                        pcr_identity_summary(
                            annotation_identity
                        )
                    );

                    row["annotation_status"] =
                        "matched";

                    ++annotated_crams;

                    ++annotated_plate_counts[
                        annotation_identity.index_set
                    ];

                    if (
                        annotation_identity.expected_id
                        && *annotation_identity.expected_id
                            != identity->ultima_id
                    ) {

                        warnings.push_back(
                            "Run-specific Ultima identifier "
                            "differs from automatic registry "
                            "annotation: " + filename
                        );
                    }
                }

            } else {

                row["annotation_status"] =
                    pcr_matches
                    ? "explicit_match"
                    : "not_selected";
            }

"""

replace(anchor, addition + anchor)


# ============================================================
# Account for filenames without recognizable PCR identities.
# ============================================================

anchor = """        std::string representation_status;"""

addition = """        if (!identity) {

            row["annotation_status"] =
                "unrecognized_filename";

            if (!explicit_selection) {

                ++unannotated_crams;
            }
        }

"""

replace(anchor, addition + anchor)


# ============================================================
# Expose annotation statistics.
# ============================================================

anchor = """        {"warnings", warnings},"""

addition = """        {"automatic_annotation_enabled",
            !explicit_selection},

        {"automatic_registry_sets",
            recognized_sets},

        {"automatically_annotated_crams",
            annotated_crams},

        {"unannotated_crams",
            unannotated_crams},

        {"ambiguous_annotation_crams",
            ambiguous_annotation_crams},

        {"annotated_plate_counts",
            annotated_plate_counts},

"""

replace(anchor, addition + anchor)

path.write_text(text)

print("AUTOMATIC_PCR_ANNOTATION_PATCH=PASS")
