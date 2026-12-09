#include "unidex/barcode_representation.hpp"

#include <set>
#include <stdexcept>
#include <utility>

namespace unidex {


BarcodeRepresentation parse_barcode_representation(
    const std::string& value
)
{
    if (value == "sequence") {
        return BarcodeRepresentation::Sequence;
    }

    if (value == "canonical_sequence") {
        return BarcodeRepresentation::CanonicalSequence;
    }

    if (value == "observed_sequence") {
        return BarcodeRepresentation::ObservedSequence;
    }

    if (value == "id") {
        return BarcodeRepresentation::Id;
    }

    if (value == "qualified_id") {
        return BarcodeRepresentation::QualifiedId;
    }

    throw std::invalid_argument(
        "Unknown barcode representation: " + value
    );
}


const char* barcode_representation_name(
    BarcodeRepresentation representation
) noexcept
{
    switch (representation) {

        case BarcodeRepresentation::Sequence:
            return "sequence";

        case BarcodeRepresentation::CanonicalSequence:
            return "canonical_sequence";

        case BarcodeRepresentation::ObservedSequence:
            return "observed_sequence";

        case BarcodeRepresentation::Id:
            return "id";

        case BarcodeRepresentation::QualifiedId:
            return "qualified_id";
    }

    return "unknown";
}


BarcodeRepresentationResolver::
BarcodeRepresentationResolver(
    const ResolvedMode& mode
)
{
    for (
        const auto& [name, resolved]
        : mode.barcodes
    ) {

        Role role;

        role.metadata =
            resolved.source_type != "sequence";

        role.default_representation =
            parse_barcode_representation(
                resolved.configuration.value(
                    "output_representation",
                    std::string(
                        role.metadata
                        ? "id"
                        : "sequence"
                    )
                )
            );

        if (role.metadata) {

            role.supports_id = true;

            if (resolved.whitelist) {

                throw std::invalid_argument(
                    "Unexpected metadata whitelist: "
                    + name
                );
            }

        } else {

            if (!resolved.whitelist) {

                throw std::invalid_argument(
                    "Missing sequence whitelist: "
                    + name
                );
            }

            const auto& whitelist =
                *resolved.whitelist;

            role.reverse_complemented =
                whitelist.reverse_complemented;

            role.supports_id =
                whitelist.has_complete_ids()
                && whitelist.has_unique_local_ids();

            role.supports_qualified_id =
                whitelist.has_complete_ids()
                && whitelist.has_unique_qualified_ids();

            role.entries.reserve(
                whitelist.entries.size()
            );

            for (
                const auto& barcode
                : whitelist.entries
            ) {

                Entry entry;

                entry.canonical_sequence =
                    barcode.canonical_sequence;

                entry.matching_sequence =
                    barcode.matching_sequence;

                std::set<std::string> ids;

                std::set<std::string> qualified;

                bool missing_id = false;

                for (
                    const auto& origin
                    : barcode.origins
                ) {

                    if (!origin.id) {

                        missing_id = true;
                        continue;
                    }

                    ids.insert(*origin.id);

                    qualified.insert(
                        origin.source
                        + ":"
                        + *origin.id
                    );
                }

                if (
                    !missing_id
                    && ids.size() == 1
                ) {

                    entry.id = *ids.begin();
                }

                if (
                    !missing_id
                    && qualified.size() == 1
                ) {

                    entry.qualified_id =
                        *qualified.begin();
                }

                // Identifier representations must
                // resolve uniquely for every entry.

                if (!entry.id) {
                    role.supports_id = false;
                }

                if (!entry.qualified_id) {
                    role.supports_qualified_id = false;
                }

                const auto key =
                    entry.matching_sequence;

                if (
                    !role.entries.emplace(
                        key,
                        std::move(entry)
                    ).second
                ) {

                    throw std::invalid_argument(
                        "Duplicate matching sequence: "
                        + name + ":" + key
                    );
                }
            }
        }

        roles_.emplace(
            name,
            std::move(role)
        );

        validate_representation(
            name,
            roles_.at(name).default_representation
        );
    }
}


bool BarcodeRepresentationResolver::has_role(
    const std::string& role
) const
{
    return roles_.contains(role);
}


BarcodeRepresentation
BarcodeRepresentationResolver::default_representation(
    const std::string& role
) const
{
    return roles_.at(role).default_representation;
}


void BarcodeRepresentationResolver::
validate_representation(
    const std::string& name,
    BarcodeRepresentation representation
) const
{
    const auto& role = roles_.at(name);

    if (role.metadata) {

        // Metadata-derived roles contain identifiers,
        // not nucleotide sequences.

        if (
            representation
            != BarcodeRepresentation::Id
        ) {

            throw std::invalid_argument(
                "Metadata barcode role requires id "
                "representation: " + name
            );
        }

        return;
    }

    if (
        representation == BarcodeRepresentation::Id
        && !role.supports_id
    ) {

        throw std::invalid_argument(
            "Barcode IDs are not complete and unique: "
            + name
        );
    }

    if (
        representation
        == BarcodeRepresentation::QualifiedId
        && !role.supports_qualified_id
    ) {

        throw std::invalid_argument(
            "Qualified barcode IDs are ambiguous "
            "or incomplete: " + name
        );
    }
}


std::string BarcodeRepresentationResolver::represent(
    const AssignedBarcode& barcode
) const
{
    return represent(
        barcode,
        default_representation(barcode.role)
    );
}


std::string BarcodeRepresentationResolver::represent(
    const AssignedBarcode& barcode,
    BarcodeRepresentation representation
) const
{
    validate_representation(
        barcode.role,
        representation
    );

    const auto& role =
        roles_.at(barcode.role);

    if (role.metadata != barcode.metadata) {

        throw std::invalid_argument(
            "Barcode source type mismatch: "
            + barcode.role
        );
    }

    if (barcode.matching_sequence.empty()) {

        throw std::invalid_argument(
            "Empty assigned barcode identity: "
            + barcode.role
        );
    }

    if (role.metadata) {

        return barcode.matching_sequence;
    }

    const auto& entry =
        role.entries.at(
            barcode.matching_sequence
        );

    switch (representation) {

        case BarcodeRepresentation::Sequence:

            return entry.matching_sequence;

        case BarcodeRepresentation::CanonicalSequence:

            return entry.canonical_sequence;

        case BarcodeRepresentation::ObservedSequence:

            if (barcode.observed_sequence.empty()) {

                throw std::invalid_argument(
                    "Missing observed barcode sequence: "
                    + barcode.role
                );
            }

            return barcode.observed_sequence;

        case BarcodeRepresentation::Id:

            return entry.id.value();

        case BarcodeRepresentation::QualifiedId:

            return entry.qualified_id.value();
    }

    throw std::logic_error(
        "Invalid barcode representation"
    );
}


std::string BarcodeRepresentationResolver::identity(
    const AssignedBarcode& barcode
) const
{
    const auto& role =
        roles_.at(barcode.role);

    if (role.metadata) {

        return represent(
            barcode,
            BarcodeRepresentation::Id
        );
    }

    return represent(
        barcode,
        BarcodeRepresentation::CanonicalSequence
    );
}


} // namespace unidex
