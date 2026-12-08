#include "unidex/run_paths.hpp"

#include <stdexcept>

namespace unidex {

namespace {

namespace fs = std::filesystem;

using Json = nlohmann::json;


Json get_object(
    const Json& document,
    const std::string& key
)
{
    if (!document.contains(key)) {
        return Json::object();
    }

    const auto& value = document.at(key);

    if (!value.is_object()) {

        throw std::runtime_error(
            key + " must be an object"
        );
    }

    return value;
}


std::string get_string(
    const Json& document,
    const std::string& key
)
{
    const auto& value = document.at(key);

    if (
        !value.is_string()
        || value.get<std::string>().empty()
    ) {

        throw std::runtime_error(
            key + " must be a nonempty string"
        );
    }

    return value.get<std::string>();
}


void validate_run_name(
    const std::string& name
)
{
    if (
        name.empty()
        || name == "."
        || name == ".."
        || name.find('/') != std::string::npos
        || name.find('\\') != std::string::npos
    ) {

        throw std::runtime_error(
            "Invalid run directory name: " + name
        );
    }
}


fs::path absolute_base(
    const fs::path& installation_root,
    const fs::path& base
)
{
    if (base.is_absolute()) {
        return base.lexically_normal();
    }

    return fs::absolute(
        installation_root / base
    ).lexically_normal();
}


fs::path resolve_directory(
    const fs::path& base,
    const fs::path& directory
)
{
    if (directory.is_absolute()) {
        return directory.lexically_normal();
    }

    return (base / directory).lexically_normal();
}


}  // anonymous namespace


RunPaths resolve_run_paths(
    const nlohmann::json& configuration,
    const std::string& run_name,
    const std::filesystem::path& installation_root
)
{
    validate_run_name(run_name);

    const auto paths =
        get_object(configuration, "paths");

    const auto input =
        get_object(configuration, "input");

    const auto output =
        get_object(configuration, "output");

    const auto input_base =
        absolute_base(
            installation_root,
            get_string(paths, "input")
        );

    const auto output_base =
        absolute_base(
            installation_root,
            get_string(paths, "output")
        );

    RunPaths result;

    const bool has_input_directory =
        input.contains("directory")
        && !input.at("directory").is_null();

    const bool has_input_run_name =
        input.contains("run_name")
        && !input.at("run_name").is_null();

    if (
        has_input_directory
        && has_input_run_name
    ) {

        throw std::runtime_error(
            "Specify either input.directory "
            "or input.run_name, not both"
        );
    }

    if (has_input_directory) {

        result.input_directory =
            resolve_directory(
                input_base,
                get_string(input, "directory")
            );

    } else {

        const auto input_run_name =
            has_input_run_name
            ? get_string(input, "run_name")
            : run_name;

        validate_run_name(input_run_name);

        result.input_directory =
            resolve_directory(
                input_base,
                input_run_name
            );
    }

    if (
        output.contains("directory")
        && !output.at("directory").is_null()
    ) {

        result.output_directory =
            resolve_directory(
                output_base,
                get_string(output, "directory")
            );

    } else {

        result.output_directory =
            resolve_directory(
                output_base,
                run_name
            );
    }

    if (
        result.input_directory
        == result.output_directory
    ) {

        throw std::runtime_error(
            "Input and output directories must differ"
        );
    }

    return result;
}


nlohmann::json RunPaths::summary() const
{
    return {

        {"input_directory",
            input_directory.string()},

        {"output_directory",
            output_directory.string()}
    };
}

}  // namespace unidex
