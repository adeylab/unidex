#include "unidex/read_architecture.hpp"

#include <algorithm>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>

namespace unidex {

namespace {

using Json = nlohmann::json;


Json field(
    const Json& object,
    const std::string& key
)
{
    if (
        object.is_object()
        && object.contains(key)
    ) {
        return object.at(key);
    }

    return nullptr;
}


Json object_field(
    const Json& object,
    const std::string& key
)
{
    const auto value = field(object, key);

    if (value.is_null()) {
        return Json::object();
    }

    if (!value.is_object()) {
        throw std::runtime_error(
            key + " must be an object"
        );
    }

    return value;
}


std::vector<std::string> stream_order(
    const Json& structure
)
{
    std::vector<std::string> names;

    // Conventional sequencing stream order.

    for (
        const auto* name
        : {"R1", "I1", "I2", "R2"}
    ) {

        if (structure.contains(name)) {
            names.emplace_back(name);
        }
    }

    // Preserve support for other logical streams.

    for (const auto& [name, value] : structure.items()) {

        if (
            std::find(
                names.begin(),
                names.end(),
                name
            ) == names.end()
        ) {
            names.push_back(name);
        }
    }

    return names;
}


Json adapter_lengths(
    const Json& definition
)
{
    std::set<std::size_t> lengths;

    auto sequences = field(
        definition, "sequences"
    );

    if (
        sequences.is_null()
        && definition.contains("sequence")
    ) {
        sequences = Json::array({
            definition.at("sequence")
        });
    }

    if (sequences.is_array()) {

        for (const auto& sequence : sequences) {

            if (!sequence.is_string()) {
                continue;
            }

            lengths.insert(
                sequence.get<std::string>().size()
            );
        }
    }

    return lengths;
}


Json describe_mode(
    const std::string& name,
    const Json& configuration,
    const ResolvedMode* resolved
)
{
    const auto structure = object_field(
        configuration,
        "read_structure"
    );

    const auto barcodes = object_field(
        configuration,
        "barcodes"
    );

    const auto adapters = object_field(
        configuration,
        "adapters"
    );

    const auto outputs = object_field(
        configuration,
        "output_reads"
    );

    Json barcode_details = Json::object();

    Json metadata_roles = Json::array();

    for (
        const auto& [role, definition]
        : barcodes.items()
    ) {

        Json detail = {
            {"definition", definition},
            {"whitelist", nullptr}
        };

        const auto source = field(
            definition, "source"
        );

        const auto type = source.is_object()
            ? source.value(
                "type",
                std::string("sequence")
              )
            : std::string("sequence");

        detail["source_type"] = type;

        if (resolved) {

            const auto it =
                resolved->barcodes.find(role);

            if (
                it != resolved->barcodes.end()
                && it->second.whitelist
            ) {

                detail["whitelist"] =
                    it->second.whitelist->summary();
            }
        }

        barcode_details[role] = detail;

        if (type != "sequence") {

            metadata_roles.push_back({
                {"role", role},
                {"source", source},
                {"definition", definition}
            });
        }
    }

    Json adapter_details = Json::object();

    for (
        const auto& [adapter, definition]
        : adapters.items()
    ) {

        adapter_details[adapter] = {

            {"definition", definition},

            {"sequence_lengths",
                adapter_lengths(definition)}
        };
    }

    // Track which components contribute to output reads.

    std::map<
        std::string,
        std::vector<std::string>
    > output_membership;

    for (
        const auto& [read, definition]
        : outputs.items()
    ) {

        const auto components =
            field(definition, "components");

        if (!components.is_array()) {
            continue;
        }

        for (const auto& component : components) {

            if (component.is_string()) {

                output_membership[
                    component.get<std::string>()
                ].push_back(read);
            }
        }
    }

    Json streams = Json::array();

    for (const auto& stream : stream_order(structure)) {

        const auto& definitions =
            structure.at(stream);

        if (!definitions.is_array()) {

            throw std::runtime_error(
                "Invalid component array for stream "
                + stream
            );
        }

        Json components = Json::array();

        for (
            std::size_t i = 0;
            i < definitions.size();
            ++i
        ) {

            const auto& definition =
                definitions.at(i);

            if (!definition.is_object()) {

                throw std::runtime_error(
                    "Invalid component in stream "
                    + stream
                );
            }

            const auto id = definition.value(
                "id",
                std::string("")
            );

            const auto type = definition.value(
                "type",
                std::string("unknown")
            );

            components.push_back({

                {"ordinal", i},

                {"id", id},

                {"type", type},

                {"definition", definition},

                {"output_membership",
                    output_membership[id]}
            });
        }

        streams.push_back({

            {"name", stream},

            {"components", components}
        });
    }

    return {

        {"name", name},

        {"description",
            field(configuration, "description")},

        {"input",
            field(configuration, "input")},

        {"streams", streams},

        {"metadata_roles", metadata_roles},

        {"barcodes", barcode_details},

        {"adapters", adapter_details},

        {"output_reads", outputs},

        {"trimming",
            field(configuration, "trimming")},

        {"names",
            field(configuration, "names")},

        {"indexes_resolved",
            resolved != nullptr}
    };
}


}  // anonymous namespace


nlohmann::json describe_architecture(
    const MergedRun& run
)
{
    Json modes = Json::array();

    for (const auto& mode : run.modes) {

        const auto materialized =
            materialize_defaults(
                mode.configuration
            );

        modes.push_back(
            describe_mode(
                mode.name,
                materialized,
                nullptr
            )
        );
    }

    return {

        {"architecture_schema_version", 1},

        {"run", run.name},

        {"indexes_resolved", false},

        {"execution_ready", false},

        {"modes", modes}
    };
}


nlohmann::json describe_architecture(
    const ResolvedRun& run
)
{
    Json modes = Json::array();

    for (const auto& mode : run.modes) {

        modes.push_back(
            describe_mode(
                mode.name,
                mode.configuration,
                &mode
            )
        );
    }

    return {

        {"architecture_schema_version", 1},

        {"run", run.name},

        {"indexes_resolved", true},

        {"execution_ready", false},

        {"modes", modes}
    };
}

}  // namespace unidex
