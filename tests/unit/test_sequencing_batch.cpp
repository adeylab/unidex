#include "unidex/sequencing_batch.hpp"

#include <catch2/catch_test_macros.hpp>

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

using namespace unidex;

namespace {

SequencingRecord make_record(
    std::uint64_t ordinal,
    const std::string& stream
)
{
    SequencingRecord record;

    record.ordinal = ordinal;

    record.name =
        "cluster_" + std::to_string(ordinal);

    record.header_comment = stream + ":comment";

    record.sequence = "ACGTNACGT";

    record.qualities =
        std::vector<std::uint8_t>{
            37, 37, 25, 11, 2,
            37, 37, 37, 25
        };

    record.read_group = "RG001";

    record.alignment_flags = 4;

    return record;
}


void require_equal(
    const SequencingRecord& a,
    const SequencingRecord& b
)
{
    REQUIRE(a.ordinal == b.ordinal);
    REQUIRE(a.name == b.name);
    REQUIRE(a.header_comment == b.header_comment);
    REQUIRE(a.sequence == b.sequence);
    REQUIRE(a.qualities == b.qualities);
    REQUIRE(a.read_group == b.read_group);
    REQUIRE(a.alignment_flags == b.alignment_flags);
}

} // namespace


TEST_CASE(
    "Batch stream layouts are generic and immutable",
    "[batch][input]"
)
{
    BatchStreamLayout layout(
        {"genomic", "barcode", "custom"}
    );

    REQUIRE(layout.size() == 3);

    REQUIRE(layout.require("genomic") == 0);
    REQUIRE(layout.require("barcode") == 1);
    REQUIRE(layout.require("custom") == 2);

    REQUIRE(layout.name(1) == "barcode");

    REQUIRE_FALSE(layout.find("missing").has_value());

    REQUIRE_THROWS(layout.require("missing"));

    REQUIRE_THROWS(
        BatchStreamLayout(
            std::vector<std::string>{}
        )
    );

    REQUIRE_THROWS(
        BatchStreamLayout({"R1", "R1"})
    );

    REQUIRE_THROWS(
        BatchStreamLayout({"R1", ""})
    );
}


TEST_CASE(
    "Batch views preserve complete physical records",
    "[batch][input][differential]"
)
{
    const auto layout =
        std::make_shared<const BatchStreamLayout>(
            std::vector<std::string>{
                "R1", "R2", "I1", "I2"
            }
        );

    SequencingBatch batch(layout, 32);

    SequencingBatchPosition position;

    position.input_group_index = 3;
    position.batch_ordinal = 7;
    position.first_group_ordinal = 101;
    position.first_global_ordinal = 10001;

    batch.reset(position);

    for (std::size_t i = 0; i < 17; ++i) {

        batch.identity_slot(i) =
            "cluster_" + std::to_string(101 + i);

        for (
            StreamId stream = 0;
            stream < layout->size();
            ++stream
        ) {

            batch.slot(stream, i) =
                make_record(
                    101 + i,
                    layout->name(stream)
                );
        }
    }

    batch.seal(17);

    REQUIRE(batch.size() == 17);
    REQUIRE(batch.capacity() == 32);
    REQUIRE(batch.sealed());

    for (std::size_t i = 0; i < batch.size(); ++i) {

        const auto view = batch.view(i);

        REQUIRE(view.input_group_index() == 3);

        REQUIRE(view.group_ordinal() == 101 + i);

        REQUIRE(
            view.global_ordinal().value()
                == 10001 + i
        );

        auto bundle = view.materialize();

        REQUIRE(bundle.ordinal == 10001 + i);

        REQUIRE(bundle.identity == view.identity());

        REQUIRE(bundle.streams.size() == 4);

        for (
            StreamId stream = 0;
            stream < layout->size();
            ++stream
        ) {

            const auto expected =
                make_record(
                    101 + i,
                    layout->name(stream)
                );

            require_equal(
                view.record(stream),
                expected
            );

            require_equal(
                bundle.streams.at(
                    layout->name(stream)
                ),
                expected
            );

            REQUIRE(
                view.find(layout->name(stream))
                == &view.record(stream)
            );
        }

        REQUIRE(view.find("missing") == nullptr);
    }

    REQUIRE_THROWS(batch.view(17));

    REQUIRE_THROWS(batch.slot(0, 0));

    REQUIRE_THROWS(batch.identity_slot(0));

    REQUIRE_THROWS(batch.seal(17));
}


TEST_CASE(
    "Batch reuse supports partial final batches",
    "[batch][input]"
)
{
    const auto layout =
        std::make_shared<const BatchStreamLayout>(
            std::vector<std::string>{"R1"}
        );

    SequencingBatch batch(layout, 8);

    REQUIRE_THROWS(batch.view(0));

    SequencingBatchPosition position;

    batch.reset(position);

    auto* original_slot = &batch.slot(0, 0);

    for (std::size_t i = 0; i < 8; ++i) {

        batch.slot(0, i) = make_record(i + 1, "R1");

        batch.identity_slot(i) =
            batch.slot(0, i).name;
    }

    batch.seal(8);

    REQUIRE(batch.size() == 8);

    position.batch_ordinal = 1;
    position.first_group_ordinal = 9;

    batch.reset(position);

    REQUIRE(batch.size() == 0);
    REQUIRE_FALSE(batch.sealed());

    REQUIRE(&batch.slot(0, 0) == original_slot);

    for (std::size_t i = 0; i < 3; ++i) {

        batch.slot(0, i) = make_record(i + 9, "R1");

        batch.slot(0, i).qualities.reset();
        batch.slot(0, i).read_group.reset();

        batch.identity_slot(i) =
            batch.slot(0, i).name;
    }

    batch.seal(3);

    REQUIRE(batch.size() == 3);
    REQUIRE(batch.capacity() == 8);

    REQUIRE(batch.view(0).group_ordinal() == 9);

    REQUIRE_FALSE(
        batch.view(0).global_ordinal().has_value()
    );

    REQUIRE_FALSE(
        batch.view(0).record(0).qualities.has_value()
    );

    REQUIRE_FALSE(
        batch.view(0).record(0).read_group.has_value()
    );

    REQUIRE(batch.view(0).materialize().ordinal == 9);

    REQUIRE_THROWS(batch.view(3));

    batch.reset(position);

    REQUIRE_THROWS(batch.seal(9));

    batch.seal(0);

    REQUIRE(batch.size() == 0);

    REQUIRE_THROWS(batch.view(0));
}
