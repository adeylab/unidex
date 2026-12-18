#pragma once

#include "unidex/input_discovery.hpp"

namespace unidex {

// Reconcile physical Ultima input groups against PCR
// identities and vendor-reported sequencing metrics.
//
// No sequencing records are decoded by this function.

void reconcile_ultima_inputs(
    const MergedRun& run,
    InputManifest& manifest
);

void load_ultima_input_manifest(
    const MergedRun& run,
    InputManifest& manifest,
    const std::filesystem::path& supplied_path
);

} // namespace unidex
