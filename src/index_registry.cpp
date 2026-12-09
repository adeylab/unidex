#include "unidex/index_registry.hpp"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <utility>

namespace unidex {

namespace {

std::string trim(const std::string& value)
{
    const auto first = value.find_first_not_of(
        " \t\r\n"
    );

    if (first == std::string::npos) {
        return {};
    }

    const auto last = value.find_last_not_of(
        " \t\r\n"
    );

    return value.substr(
        first,
        last - first + 1
    );
}


bool valid_identifier(const std::string& id)
{
    if (id.empty()) {
        return false;
    }

    return std::all_of(
        id.begin(),
        id.end(),
        [](unsigned char c) {
            return std::isalnum(c)
                || c == '_'
                || c == '-'
                || c == '.';
        }
    );
}


bool explicit_path(const std::string& value)
{
    const fs::path path(value);

    return path.is_absolute()
        || path.has_parent_path();
}


std::string qualified_id(
    const IndexOrigin& origin
)
{
    return origin.source
        + ":"
        + origin.id.value_or("");
}


struct RawIndexEntry {
    std::string sequence;
    IndexOrigin origin;
};



std::vector<std::string> split_index_fields(
    const std::string& line
)
{
    std::vector<std::string> fields;

    std::size_t start = 0;

    while (true) {

        const auto end =
            line.find('\t', start);

        if (end == std::string::npos) {

            fields.push_back(
                trim(line.substr(start))
            );

            break;
        }

        fields.push_back(
            trim(
                line.substr(
                    start,
                    end - start
                )
            )
        );

        start = end + 1;
    }

    return fields;
}


std::vector<RawIndexEntry> read_index_file(
    const fs::path& path,
    const std::string& source,
    const IndexColumnNames& columns
)
{
    if (
        columns.id.empty()
        || columns.sequence.empty()
        || columns.id == columns.sequence
    ) {

        throw std::invalid_argument(
            "Invalid index column names"
        );
    }

    std::ifstream input(path);

    if (!input) {

        throw std::runtime_error(
            "Cannot open index file: "
            + path.string()
        );
    }

    std::vector<RawIndexEntry> entries;

    std::vector<std::string> headers;

    std::optional<std::size_t> id_column;

    std::optional<std::size_t> sequence_column;

    std::string line;

    std::size_t line_number = 0;

    while (std::getline(input, line)) {

        ++line_number;

        if (
            line_number == 1
            && line.starts_with("\xEF\xBB\xBF")
        ) {

            line.erase(0, 3);
        }

        const auto cleaned = trim(line);

        if (
            cleaned.empty()
            || cleaned.starts_with('#')
        ) {

            continue;
        }

        const auto fields =
            split_index_fields(line);

        const auto location =
            path.string()
            + ":"
            + std::to_string(line_number);

        if (headers.empty()) {

            headers = fields;

            std::set<std::string> seen;

            for (
                std::size_t i = 0;
                i < headers.size();
                ++i
            ) {

                const auto& header = headers[i];

                if (!valid_identifier(header)) {

                    throw std::runtime_error(
                        location
                        + ": invalid index column name: "
                        + header
                    );
                }

                if (!seen.insert(header).second) {

                    throw std::runtime_error(
                        location
                        + ": duplicate index column: "
                        + header
                    );
                }

                if (header == columns.id) {

                    id_column = i;
                }

                if (header == columns.sequence) {

                    sequence_column = i;
                }
            }

            if (!sequence_column) {

                throw std::runtime_error(
                    location
                    + ": required sequence column missing: "
                    + columns.sequence
                );
            }

            continue;
        }

        if (fields.size() != headers.size()) {

            throw std::runtime_error(
                location
                + ": inconsistent number of columns"
            );
        }

        RawIndexEntry entry;

        entry.origin.source = source;

        entry.origin.line_number = line_number;

        if (id_column) {

            const auto& id =
                fields[*id_column];

            if (!valid_identifier(id)) {

                throw std::runtime_error(
                    location
                    + ": invalid barcode identifier: "
                    + id
                );
            }

            entry.origin.id = id;
        }

        try {

            entry.sequence =
                normalize_sequence(
                    fields[*sequence_column]
                );

        } catch (const std::exception& error) {

            throw std::runtime_error(
                location
                + ": "
                + error.what()
            );
        }

        for (
            std::size_t i = 0;
            i < headers.size();
            ++i
        ) {

            if (
                i == *sequence_column
                || (id_column && i == *id_column)
            ) {

                continue;
            }

            entry.origin.metadata.emplace(

                headers[i],

                fields[i]
            );
        }

        entries.push_back(
            std::move(entry)
        );
    }

    if (input.bad()) {

        throw std::runtime_error(
            "Error reading index file: "
            + path.string()
        );
    }

    if (entries.empty()) {

        throw std::runtime_error(
            "Empty index file: "
            + path.string()
        );
    }

    return entries;
}


}  // anonymous namespace


// ============================================================
// Sequence utilities
// ============================================================

std::string normalize_sequence(
    const std::string& sequence
)
{
    if (sequence.empty()) {
        throw std::runtime_error(
            "Empty barcode sequence"
        );
    }

    std::string result;

    result.reserve(sequence.size());

    for (unsigned char base : sequence) {

        const char normalized =
            static_cast<char>(std::toupper(base));

        switch (normalized) {

            case 'A':
            case 'C':
            case 'G':
            case 'T':
            case 'N':

                result.push_back(normalized);
                break;

            default:

                throw std::runtime_error(
                    "Invalid nucleotide in barcode: "
                    + sequence
                );
        }
    }

    return result;
}


std::string reverse_complement(
    const std::string& sequence
)
{
    const auto normalized =
        normalize_sequence(sequence);

    std::string result;

    result.reserve(normalized.size());

    for (
        auto it = normalized.rbegin();
        it != normalized.rend();
        ++it
    ) {

        switch (*it) {

            case 'A':
                result.push_back('T');
                break;

            case 'C':
                result.push_back('G');
                break;

            case 'G':
                result.push_back('C');
                break;

            case 'T':
                result.push_back('A');
                break;

            case 'N':
                result.push_back('N');
                break;
        }
    }

    return result;
}


// ============================================================
// Barcode set identity validation
// ============================================================

bool BarcodeSet::has_complete_ids() const
{
    return !entries.empty()
        && std::all_of(
            entries.begin(),
            entries.end(),
            [](const BarcodeEntry& entry) {

                return std::any_of(
                    entry.origins.begin(),
                    entry.origins.end(),
                    [](const IndexOrigin& origin) {
                        return origin.id.has_value();
                    }
                );
            }
        );
}


bool BarcodeSet::has_unique_local_ids() const
{
    if (!has_complete_ids()) {
        return false;
    }

    std::set<std::string> seen;

    for (const auto& entry : entries) {

        std::set<std::string> ids;

        for (const auto& origin : entry.origins) {

            if (origin.id) {
                ids.insert(*origin.id);
            }
        }

        if (ids.size() != 1) {
            return false;
        }

        if (!seen.insert(*ids.begin()).second) {
            return false;
        }
    }

    return true;
}


bool BarcodeSet::has_unique_qualified_ids() const
{
    if (!has_complete_ids()) {
        return false;
    }

    std::set<std::string> seen;

    for (const auto& entry : entries) {

        std::set<std::string> ids;

        for (const auto& origin : entry.origins) {

            if (origin.id) {
                ids.insert(
                    qualified_id(origin)
                );
            }
        }

        if (ids.size() != 1) {
            return false;
        }

        if (!seen.insert(*ids.begin()).second) {
            return false;
        }
    }

    return true;
}


void BarcodeSet::validate_representation(
    const std::string& representation
) const
{
    if (
        representation == "sequence"
        || representation == "canonical_sequence"
        || representation == "observed_sequence"
    ) {
        return;
    }

    if (representation == "id") {

        if (!has_unique_local_ids()) {

            throw std::runtime_error(
                "Barcode ID output requires complete and "
                "unambiguous local identifiers. Consider "
                "qualified_id or sequence output."
            );
        }

        return;
    }

    if (representation == "qualified_id") {

        if (!has_unique_qualified_ids()) {

            throw std::runtime_error(
                "Qualified barcode ID output requires "
                "an unambiguous source identifier for "
                "every corrected sequence."
            );
        }

        return;
    }

    throw std::runtime_error(
        "Unsupported barcode representation: "
        + representation
    );
}


// ============================================================
// Barcode set summaries
// ============================================================

nlohmann::json BarcodeSet::summary() const
{
    nlohmann::json lengths =
        nlohmann::json::object();

    for (
        const auto& [length, count]
        : length_counts
    ) {

        lengths[
            std::to_string(length)
        ] = count;
    }

    std::size_t total_bases = 0;
    std::size_t gc_bases = 0;
    std::size_t n_bases = 0;

    for (const auto& entry : entries) {

        total_bases +=
            entry.canonical_sequence.size();

        for (char base : entry.canonical_sequence) {

            if (base == 'G' || base == 'C') {
                ++gc_bases;
            }

            if (base == 'N') {
                ++n_bases;
            }
        }
    }

    const auto informative_bases =
        total_bases - n_bases;

    nlohmann::json gc_fraction = nullptr;

    if (informative_bases > 0) {

        gc_fraction =
            static_cast<double>(gc_bases)
            / informative_bases;
    }

    nlohmann::json selection_details =
        nlohmann::json::array();

    for (const auto& selection : selections) {

        nlohmann::json selected_ids = nullptr;

        if (selection.selected_ids) {

            selected_ids = *selection.selected_ids;
        }

        selection_details.push_back({

            {"source", selection.source},

            {"available_entries",
                selection.available_entries},

            {"selected_entries",
                selection.selected_entries},

            {"selected_ids", selected_ids}
        });
    }

    return {

        {"sources", sources},

        {"selections", selection_details},

        {"input_entries", input_entries},

        {"unique_sequences", entries.size()},

        {"duplicate_entries", duplicate_entries},

        {"barcode_lengths", lengths},

        {"variable_lengths",
            length_counts.size() > 1},

        {"reverse_complemented",
            reverse_complemented},

        {"complete_ids",
            has_complete_ids()},

        {"unique_local_ids",
            has_unique_local_ids()},

        {"unique_qualified_ids",
            has_unique_qualified_ids()},

        {"gc_fraction", gc_fraction},

        {"ambiguous_base_count", n_bases}
    };
}


// ============================================================
// Registry lookup
// ============================================================

IndexRegistry::IndexRegistry(
    fs::path directory,
    std::vector<std::string> extensions
)
    : directory_(
        fs::absolute(std::move(directory))
          .lexically_normal()
      ),
      extensions_(std::move(extensions))
{
}


const fs::path&
IndexRegistry::directory() const noexcept
{
    return directory_;
}


std::vector<std::string>
IndexRegistry::list_indexes() const
{
    if (!fs::is_directory(directory_)) {

        throw std::runtime_error(
            "Index directory not found: "
            + directory_.string()
        );
    }

    std::map<std::string, fs::path> names;

    for (
        const auto& entry
        : fs::directory_iterator(directory_)
    ) {

        if (!entry.is_regular_file()) {
            continue;
        }

        const auto extension =
            entry.path().extension().string();

        if (
            std::find(
                extensions_.begin(),
                extensions_.end(),
                extension
            ) == extensions_.end()
        ) {
            continue;
        }

        const auto name =
            entry.path().stem().string();

        if (!names.emplace(
                name,
                entry.path()
            ).second) {

            throw std::runtime_error(
                "Multiple registry files share index name: "
                + name
            );
        }
    }

    std::vector<std::string> result;

    for (const auto& [name, path] : names) {
        result.push_back(name);
    }

    return result;
}


fs::path IndexRegistry::resolve(
    const std::string& name,
    bool allow_custom_paths
) const
{
    if (explicit_path(name)) {

        if (!allow_custom_paths) {

            throw std::runtime_error(
                "Custom index paths are disabled: "
                + name
            );
        }

        const auto path =
            fs::absolute(name).lexically_normal();

        if (!fs::is_regular_file(path)) {

            throw std::runtime_error(
                "Custom index file not found: "
                + path.string()
            );
        }

        return fs::canonical(path);
    }

    std::vector<fs::path> matches;

    for (const auto& extension : extensions_) {

        const auto candidate =
            directory_ / (name + extension);

        if (fs::is_regular_file(candidate)) {

            matches.push_back(candidate);
        }
    }

    if (matches.empty()) {

        throw std::runtime_error(
            "Unknown index set: "
            + name
            + " (searched "
            + directory_.string()
            + ")"
        );
    }

    if (matches.size() > 1) {

        throw std::runtime_error(
            "Ambiguous registry index name: "
            + name
        );
    }

    return fs::canonical(matches.front());
}


// ============================================================
// Construct a combined barcode whitelist
// ============================================================

BarcodeSet IndexRegistry::load(
    const IndexLoadOptions& options
) const
{
    BarcodeSet result;

    result.reverse_complemented =
        options.reverse_complement;

    if (
        !options.allow_multiple_sets
        && options.indexes.size() > 1
    ) {

        throw std::runtime_error(
            "Multiple index sets are disabled"
        );
    }

    // Sequence to unique whitelist entry.

    std::unordered_map<
        std::string,
        std::size_t
    > sequence_lookup;

    // Qualified ID to canonical sequence.

    std::unordered_map<
        std::string,
        std::string
    > identity_lookup;

    std::set<std::string> loaded_sources;
    // Cache each parsed file so multiple selections do not
    // require repeatedly reading the same source.
    std::map<
        fs::path,
        std::vector<RawIndexEntry>
    > file_cache;

    // Preserve the source namespace for each physical file.
    std::map<fs::path, std::string> source_names;

    // Avoid loading the same physical row repeatedly when
    // multiple selections overlap.
    std::map<
        fs::path,
        std::set<std::size_t>
    > selected_rows;

    auto add_entry =
        [&](RawIndexEntry raw) {

            ++result.input_entries;

            if (raw.origin.id) {

                const auto key =
                    qualified_id(raw.origin);

                const auto [it, inserted] =
                    identity_lookup.emplace(
                        key,
                        raw.sequence
                    );

                if (
                    !inserted
                    && it->second != raw.sequence
                ) {

                    throw std::runtime_error(
                        "Conflicting barcode identifier: "
                        + key
                    );
                }
            }

            const auto existing =
                sequence_lookup.find(raw.sequence);

            if (existing != sequence_lookup.end()) {

                ++result.duplicate_entries;

                auto& origins =
                    result.entries[
                        existing->second
                    ].origins;

                const auto duplicate_origin =
                    std::find_if(
                        origins.begin(),
                        origins.end(),
                        [&](const IndexOrigin& origin) {

                            return
                                origin.source
                                    == raw.origin.source
                                && origin.id
                                    == raw.origin.id
                                && origin.metadata
                                    == raw.origin.metadata;
                        }
                    );

                if (
                    duplicate_origin
                    == origins.end()
                ) {

                    origins.push_back(
                        std::move(raw.origin)
                    );
                }

                return;
            }

            BarcodeEntry entry;

            entry.canonical_sequence =
                raw.sequence;

            entry.matching_sequence =
                options.reverse_complement
                ? unidex::reverse_complement(
                    raw.sequence
                  )
                : raw.sequence;

            entry.origins.push_back(
                std::move(raw.origin)
            );

            sequence_lookup.emplace(
                raw.sequence,
                result.entries.size()
            );

            ++result.length_counts[
                raw.sequence.size()
            ];

            result.entries.push_back(
                std::move(entry)
            );
        };


    // Load registry sets and custom files.

    for (const auto& selection : options.indexes) {

        const auto& name = selection.set;

        const auto path = resolve(
            name,
            options.allow_custom_paths
        );

        const auto proposed_source =
            explicit_path(name)
            ? path.string()
            : name;

        const auto [source_it, source_inserted] =
            source_names.emplace(
                path,
                proposed_source
            );

        const auto& source = source_it->second;

        if (loaded_sources.insert(source).second) {
            result.sources.push_back(source);
        }

        // Parse and validate the complete file once.

        if (!file_cache.contains(path)) {

            auto entries =
                read_index_file(path, source, options.columns);

            std::map<
                std::string,
                std::string
            > source_ids;

            std::map<
                std::string,
                std::map<std::string, std::string>
            > source_metadata;

            for (const auto& entry : entries) {

                if (!entry.origin.id) {
                    continue;
                }

                const auto [it, inserted] =
                    source_ids.emplace(
                        *entry.origin.id,
                        entry.sequence
                    );

                if (
                    !inserted
                    && it->second != entry.sequence
                ) {
                    throw std::runtime_error(
                        "Conflicting barcode identifier: "
                        + source
                        + ":"
                        + *entry.origin.id
                    );
                }
            }


            for (const auto& entry : entries) {

                if (!entry.origin.id) {
                    continue;
                }

                const auto [it, inserted] =
                    source_metadata.emplace(
                        *entry.origin.id,
                        entry.origin.metadata
                    );

                if (
                    !inserted
                    && it->second
                        != entry.origin.metadata
                ) {

                    throw std::runtime_error(
                        "Conflicting index metadata: "
                        + source
                        + ":"
                        + *entry.origin.id
                    );
                }
            }

            file_cache.emplace(
                path,
                std::move(entries)
            );
        }

        const auto& entries = file_cache.at(path);

        IndexSelectionSummary selection_summary;

        selection_summary.source = source;

        selection_summary.available_entries =
            entries.size();

        selection_summary.selected_ids =
            selection.ids;

        std::set<std::string> requested_ids;
        std::set<std::string> found_ids;

        if (selection.ids) {

            if (selection.ids->empty()) {

                throw std::runtime_error(
                    "Empty barcode ID selection: "
                    + source
                );
            }

            for (const auto& id : *selection.ids) {

                if (!requested_ids.insert(id).second) {

                    throw std::runtime_error(
                        "Repeated selected barcode ID: "
                        + source
                        + ":"
                        + id
                    );
                }
            }

            const bool has_ids = std::any_of(
                entries.begin(),
                entries.end(),
                [](const RawIndexEntry& entry) {
                    return entry.origin.id.has_value();
                }
            );

            if (!has_ids) {

                throw std::runtime_error(
                    "Cannot select barcode IDs from "
                    "sequence-only index set: "
                    + source
                );
            }
        }

        for (const auto& entry : entries) {

            if (selection.ids) {

                if (
                    !entry.origin.id
                    || !requested_ids.contains(
                        *entry.origin.id
                    )
                ) {
                    continue;
                }

                found_ids.insert(*entry.origin.id);
            }

            ++selection_summary.selected_entries;

            if (
                !selected_rows[path].insert(
                    entry.origin.line_number
                ).second
            ) {
                continue;
            }

            add_entry(entry);
        }

        // Never silently ignore misspelled or missing IDs.

        for (const auto& id : requested_ids) {

            if (!found_ids.contains(id)) {

                throw std::runtime_error(
                    "Unknown selected barcode ID: "
                    + source
                    + ":"
                    + id
                );
            }
        }

        result.selections.push_back(
            std::move(selection_summary)
        );
    }


    // Load inline sequence arrays or named objects.

    const auto& sequences = options.sequences;

    if (
        !sequences.is_null()
        && !sequences.empty()
    ) {

        const std::string source = "inline";

        bool added_inline = false;

        auto add_inline =
            [&](const nlohmann::json& value,
                std::optional<std::string> id) {

                if (!value.is_string()) {

                    throw std::runtime_error(
                        "Inline barcode must be a string"
                    );
                }

                if (
                    id
                    && !valid_identifier(*id)
                ) {

                    throw std::runtime_error(
                        "Invalid inline barcode identifier: "
                        + *id
                    );
                }

                RawIndexEntry entry;

                entry.sequence =
                    normalize_sequence(
                        value.get<std::string>()
                    );

                entry.origin.source = source;

                entry.origin.id = std::move(id);

                add_entry(std::move(entry));

                added_inline = true;
            };

        if (sequences.is_array()) {

            for (const auto& value : sequences) {

                add_inline(value, std::nullopt);
            }

        } else if (sequences.is_object()) {

            for (
                const auto& [id, value]
                : sequences.items()
            ) {

                if (id.starts_with("_comment")) {
                    continue;
                }

                add_inline(value, id);
            }

        } else {

            throw std::runtime_error(
                "Inline barcodes must be an array "
                "or an identifier/sequence object"
            );
        }

        if (
            added_inline
            && loaded_sources.insert(source).second
        ) {

            result.sources.push_back(source);
        }
    }

    if (result.entries.empty()) {

        throw std::runtime_error(
            "Resolved barcode whitelist is empty"
        );
    }

    return result;
}

}  // namespace unidex
