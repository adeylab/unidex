#pragma once

#include <filesystem>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

namespace unidex {

namespace fs = std::filesystem;


// Original identity and provenance of a barcode.

struct IndexOrigin {
    std::string source;
    std::optional<std::string> id;
    std::size_t line_number = 0;

    std::map<std::string, std::string> metadata;

    bool operator==(const IndexOrigin&) const = default;
};


// A unique barcode sequence with its source identities.

struct BarcodeEntry {
    std::string canonical_sequence;
    std::string matching_sequence;

    std::vector<IndexOrigin> origins;
};


// A complete index set or a subset selected by local IDs.

struct IndexSelection {
    std::string set;

    std::optional<std::vector<std::string>> ids;

    IndexSelection() = default;

    IndexSelection(const char* name)
        : set(name)
    {
    }

    IndexSelection(const std::string& name)
        : set(name)
    {
    }

    IndexSelection(
        const std::string& name,
        const std::vector<std::string>& selected_ids
    )
        : set(name),
          ids(selected_ids)
    {
    }
};


// Statistics describing selection from each source.

struct IndexSelectionSummary {
    std::string source;

    std::size_t available_entries = 0;
    std::size_t selected_entries = 0;

    std::optional<std::vector<std::string>> selected_ids;
};


// Options for loading and combining index sets.

struct IndexColumnNames {

    std::string id = "id";

    std::string sequence = "sequence";
};


struct IndexLoadOptions {
    std::vector<IndexSelection> indexes;

    nlohmann::json sequences = nullptr;

    bool reverse_complement = false;

    bool allow_custom_paths = true;
    bool allow_multiple_sets = true;

    IndexColumnNames columns;
};


// A complete whitelist for one barcode role.

struct BarcodeSet {
    std::vector<BarcodeEntry> entries;

    std::map<std::size_t, std::size_t> length_counts;

    std::vector<std::string> sources;

    std::vector<IndexSelectionSummary> selections;

    std::size_t input_entries = 0;
    std::size_t duplicate_entries = 0;

    bool reverse_complemented = false;

    bool has_complete_ids() const;
    bool has_unique_local_ids() const;
    bool has_unique_qualified_ids() const;

    void validate_representation(
        const std::string& representation
    ) const;

    nlohmann::json summary() const;
};


// Locate index files and construct validated barcode sets.

class IndexRegistry {
public:

    explicit IndexRegistry(
        fs::path directory,
        std::vector<std::string> extensions = {
            ".tsv", ".txt"
        }
    );

    std::vector<std::string> list_indexes() const;

    fs::path resolve(
        const std::string& name,
        bool allow_custom_paths = true
    ) const;

    BarcodeSet load(
        const IndexLoadOptions& options
    ) const;

    const fs::path& directory() const noexcept;

private:

    fs::path directory_;

    std::vector<std::string> extensions_;
};


// Sequence utilities.

std::string normalize_sequence(
    const std::string& sequence
);

std::string reverse_complement(
    const std::string& sequence
);

}  // namespace unidex
