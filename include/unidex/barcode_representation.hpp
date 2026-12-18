#pragma once

#include "unidex/executable_assay.hpp"
#include "unidex/resolved_configuration.hpp"

#include <map>
#include <optional>
#include <string>
#include <unordered_map>

namespace unidex {

enum class BarcodeRepresentation {

    Sequence,

    CanonicalSequence,

    ObservedSequence,

    Id,

    QualifiedId
};


BarcodeRepresentation parse_barcode_representation(
    const std::string& value
);


const char* barcode_representation_name(
    BarcodeRepresentation representation
) noexcept;


class BarcodeRepresentationResolver {

public:

    explicit BarcodeRepresentationResolver(
        const ResolvedMode& mode
    );


    bool has_role(
        const std::string& role
    ) const;


    BarcodeRepresentation default_representation(
        const std::string& role
    ) const;


    void validate_representation(
        const std::string& role,
        BarcodeRepresentation representation
    ) const;


    std::string represent(
        const AssignedBarcode& barcode
    ) const;


    std::string represent(
        const AssignedBarcode& barcode,
        BarcodeRepresentation representation
    ) const;


    // Stable corrected identity, independent of
    // configured display representation.

    std::string identity(
        const AssignedBarcode& barcode
    ) const;


private:

    struct Entry {

        std::string canonical_sequence;

        std::string matching_sequence;

        std::optional<std::string> id;

        std::optional<std::string> qualified_id;
    };


    struct Role {

        bool metadata = false;

        bool reverse_complemented = false;

        BarcodeRepresentation default_representation =
            BarcodeRepresentation::Sequence;

        bool supports_id = false;

        bool supports_qualified_id = false;

        std::unordered_map<std::string, Entry>
            entries;
    };


    std::map<std::string, Role> roles_;
};


} // namespace unidex
