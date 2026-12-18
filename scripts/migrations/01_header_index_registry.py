#!/usr/bin/env python3

import json
import re

from pathlib import Path

ROOT = Path.cwd()
pending = {}

DNA = re.compile(r"^[ACGTNacgtn]+$")
IDENTIFIER = re.compile(r"^[A-Za-z0-9_.-]+$")


def read(path):

    path = ROOT / path

    if path in pending:
        return pending[path]

    return path.read_text()


def stage(path, text):

    pending[ROOT / path] = text


def replace_once(text, old, new, context):

    count = text.count(old)

    if count != 1:

        raise RuntimeError(
            f"{context}: expected one source anchor, found {count}"
        )

    return text.replace(old, new, 1)


# ============================================================
# 1. Index registry interface
# ============================================================

path = "include/unidex/index_registry.hpp"

text = read(path)

text = replace_once(

    text,

    "    std::size_t line_number = 0;",

    """    std::size_t line_number = 0;

    std::map<std::string, std::string> metadata;""",

    "IndexOrigin metadata"
)

anchor = "struct IndexLoadOptions {"

text = replace_once(

    text,

    anchor,

    """struct IndexColumnNames {

    std::string id = "id";

    std::string sequence = "sequence";
};


""" + anchor,

    "IndexColumnNames definition"
)

# Keep existing aggregate field ordering intact by
# appending the new setting after existing fields.

text = replace_once(

    text,

    "    bool allow_multiple_sets = true;",

    """    bool allow_multiple_sets = true;

    IndexColumnNames columns;""",

    "IndexLoadOptions column settings"
)

stage(path, text)


# ============================================================
# 2. Header-based registry parsing
# ============================================================

path = "src/index_registry.cpp"

text = read(path)

start = text.index(
    "std::vector<RawIndexEntry> read_index_file("
)

end = text.index(
    "}  // anonymous namespace",
    start
)

implementation = r'''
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


'''

text = (
    text[:start]
    + implementation
    + text[end:]
)

text = replace_once(

    text,

    "read_index_file(path, source);",

    "read_index_file(path, source, options.columns);",

    "Index parser invocation"
)

# Preserve distinct metadata associated with otherwise
# identical source identifiers.

text = replace_once(

    text,

    """&& origin.id
                                    == raw.origin.id;""",

    """&& origin.id
                                    == raw.origin.id
                                && origin.metadata
                                    == raw.origin.metadata;""",

    "Origin metadata preservation"
)

# Validate metadata consistency for a repeated well ID
# throughout an entire source, including unselected rows.

text = replace_once(

    text,

    """            for (const auto& entry : entries) {

                if (!entry.origin.id)""",

    """            std::map<
                std::string,
                std::map<std::string, std::string>
            > source_metadata;

            for (const auto& entry : entries) {

                if (!entry.origin.id)""",

    "Source metadata validation map"
)

anchor = """            file_cache.emplace(
                path,
                std::move(entries)
            );"""

validation = r'''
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

'''

text = replace_once(

    text,

    anchor,

    validation + anchor,

    "Complete source metadata validation"
)

stage(path, text)


# ============================================================
# 3. Configuration resolver
# ============================================================

path = "src/resolved_configuration.cpp"

text = read(path)

# Include extra metadata in resolved configuration output.

text = replace_once(

    text,

    """{"line_number",
                    origin.line_number}""",

    """{"line_number",
                    origin.line_number},

                {"metadata",
                    origin.metadata}""",

    "Origin metadata serialization"
)

anchor = "    if (barcode.contains(\"indexes\")) {"

text = replace_once(

    text,

    anchor,

    """    const auto columns =
        object_or_empty(
            registry_settings,
            "columns"
        );

    options.columns.id =
        columns.value(
            "id",
            std::string("id")
        );

    options.columns.sequence =
        columns.value(
            "sequence",
            std::string("sequence")
        );

    if (
        options.columns.id.empty()
        || options.columns.sequence.empty()
        || options.columns.id == options.columns.sequence
    ) {

        throw std::runtime_error(
            "Invalid index registry column mappings"
        );
    }

""" + anchor,

    "Global index column mappings"
)

# Replace the object-based index selection parser.

start = text.index(
    "            } else if (selection.is_object()) {"
)

end = text.index(
    "            } else {",
    start
)

implementation = r'''
            } else if (selection.is_object()) {

                const auto name =
                    require_string(selection, "name");

                for (
                    const auto& [key, value]
                    : selection.items()
                ) {

                    if (
                        key != "name"
                        && key != "ids"
                        && !key.starts_with("_comment")
                    ) {

                        throw std::runtime_error(
                            "Unknown index selection field: "
                            + key
                        );
                    }
                }

                if (!selection.contains("ids")) {

                    options.indexes.emplace_back(name);

                } else {

                    if (!selection.at("ids").is_array()) {

                        throw std::runtime_error(
                            "Index selection ids must be an array"
                        );
                    }

                    auto ids =
                        selection.at("ids")
                            .get<std::vector<std::string>>();

                    options.indexes.emplace_back(
                        name,
                        ids
                    );
                }

'''

text = (
    text[:start]
    + implementation
    + text[end:]
)

stage(path, text)


# ============================================================
# 4. Schema generator
# ============================================================

path = "scripts/generate_schemas.py"

text = read(path)

text = replace_once(

    text,

    'define("index_registry", obj({',

    '''define("index_registry", obj({
    "columns": obj({
        "id": S,
        "sequence": S
    }),''',

    "Registry column schema"
)

text = replace_once(

    text,

    '''            "set": S,
            "ids": array(S, minimum=1, unique=True)
        }, required=("set", "ids"))''',

    '''            "name": S,
            "ids": array(S, minimum=1, unique=True)
        }, required=("name",))''',

    "Index selection schema"
)

stage(path, text)


# ============================================================
# 5. Global configuration
# ============================================================

path = "unidex.json"

config = json.loads(read(path))

config["index_registry"]["columns"] = {

    "id": "id",

    "sequence": "sequence"
}

config["index_registry"]["_comment"] = (

    "Index files require named tab-delimited column headers. "

    "Named index sets resolve against the indexes directory. "

    "Custom sets use explicit paths. Additional columns "

    "are retained as index metadata."
)

stage(

    path,

    json.dumps(config, indent=4) + "\n"
)


# ============================================================
# 6. Active JSON configuration migration
# ============================================================

changed_json = []


def migrate_config(value):

    if isinstance(value, dict):

        for key, child in list(value.items()):

            if key == "indexes" and isinstance(child, list):

                for selection in child:

                    if (
                        isinstance(selection, dict)
                        and "set" in selection
                    ):

                        if "name" in selection:

                            raise RuntimeError(
                                "Conflicting name and set fields"
                            )

                        selection["name"] = selection.pop("set")

            migrate_config(child)

    elif isinstance(value, list):

        for child in value:

            migrate_config(child)


for directory in ["modes", "examples", "tests"]:

    for path in sorted(
        (ROOT / directory).rglob("*.json")
    ):

        config = json.loads(path.read_text())

        original = json.dumps(config, sort_keys=True)

        migrate_config(config)

        updated = json.dumps(config, sort_keys=True)

        if updated != original:

            stage(

                path.relative_to(ROOT),

                json.dumps(config, indent=4) + "\n"
            )

            changed_json.append(path.relative_to(ROOT))


# ============================================================
# 7. Active index file migration
# ============================================================

index_counts = {}

for path in sorted((ROOT / "indexes").iterdir()):

    if (
        not path.is_file()
        or path.suffix not in {".tsv", ".txt"}
    ):

        continue

    records = []

    comments = []

    for line in path.read_text(
        encoding="utf-8-sig"
    ).splitlines():

        line = line.strip()

        if not line:
            continue

        if line.startswith("#"):

            comments.append(line)

            continue

        fields = line.split()

        records.append(fields)

    if not records:

        raise RuntimeError(
            f"Empty active index file: {path}"
        )

    # Do not rewrite already migrated or extended files.

    if "sequence" in records[0]:

        print("Already header-based:", path.name)

        continue

    widths = {len(row) for row in records}

    if widths == {1}:

        header = ["sequence"]

    elif widths == {2}:

        header = ["id", "sequence"]

    else:

        raise RuntimeError(
            f"Unexpected legacy index layout: {path}"
        )

    for row in records:

        if not DNA.fullmatch(row[-1]):

            raise RuntimeError(
                f"Invalid sequence in {path}: {row}"
            )

        if (
            len(row) == 2
            and not IDENTIFIER.fullmatch(row[0])
        ):

            raise RuntimeError(
                f"Invalid ID in {path}: {row}"
            )

    lines = [

        *comments,

        "\t".join(header),

        *("\t".join(row) for row in records)
    ]

    stage(

        path.relative_to(ROOT),

        "\n".join(lines) + "\n"
    )

    index_counts[path.name] = len(records)


# ============================================================
# 8. Write only after preparation succeeds
# ============================================================

print("\n=== Prepared source and configuration changes ===")

for path in pending:

    print(path.relative_to(ROOT))

print("\n=== Migrated index files ===")

for name, count in index_counts.items():

    print(f"{name:40s} {count:6,d}")

print("\nIndex files:", len(index_counts))

print("Total index entries:", sum(index_counts.values()))

print("\nJSON selection migrations:")

for path in changed_json:

    print(path)

for path, contents in pending.items():

    path.write_text(contents)

print("\nHEADER_INDEX_REGISTRY_MIGRATION=PASS")
