# Installation and release

## Dependencies

The development build uses C++20, GCC 11.4, CMake/Ninja, HTSlib, libdeflate, zlib, nlohmann/json, CLI11 and Catch2. Python supports configuration aggregation, workbook conversion, validation and reporting. The current environment includes Python 3.12, openpyxl, jsonschema, NumPy, pandas, matplotlib, Pillow, rapidfuzz and pytest. Use the repository's build/environment definitions for compatible dependency versions. The cluster development environment is `/home/groups/ravnica/env/unidex`.

## Development checkout

On the Adey cluster, the checkout is `/home/groups/ravnica/src/unidex`, branch `development/cpp-rewrite`. The existing Perl installations are separate. Activate the development environment according to local module/Conda policy, then:

```bash
cd /home/groups/ravnica/src/unidex
BUILD_JOBS=8 bash scripts/build.sh
unidex --build-info
unidex --help
unidex --list-modes
unidex --list-indexes
```

The build script configures and builds with CMake/Ninja, runs the C++ tests, and installs the development executable only after tests pass. Check the output and exit status. Use the documented environment and avoid editing production dependencies in place. Pure JSON, index, documentation and workbook-generator changes do not require recompilation, but configuration smoke checks still matter.

The development module is `unidex/cpp-dev`; it must expose the correct executable, installation root and Python environment. The default `unidex` module is still Perl 0.2. Always check `which unidex` and `unidex --build-info` after changing modules.

## Proposed candidate deployment

Target release: `2.0.0-rc1`, not yet tagged or published. Before tagging:

- Confirm Git working-tree changes and review the deletion of `tn5_ult_plate1` and all references to that name. Retain historical configurations outside active registry definitions; do not silently change archived evidence.
- Validate syntax for global and mode JSON. Reconcile run schema with native path override support if still outstanding. Confirm the new workbook layout generates correctly and that the custom partition cell in Advanced Settings imports correctly. Check representative native configuration resolution and a limited execution where necessary.
- Verify documentation against the installed CLI, and distinguish revised defaults from archived reference runs.
- Verify recommendation application safeguards before promoting any automated application feature. Do not advertise unverified native application support.
- Commit reviewed changes and run the existing build/acceptance suite. Review outputs before tagging.

Install the candidate into a distinct versioned prefix and create a version-specific module that points to that prefix (binary, configuration, modes, indexes, schemas, Python helpers and reporting assets). Set the module's installation root/environment variables according to the tested development module. Do not point a versioned module at a mutable development checkout. The precise packaging and modulefile commands must be verified against the cluster's installation conventions before deployment.

Keep Perl 0.2 as the default until the candidate has been accepted. A version-specific module permits side-by-side use and straightforward rollback. Do not overwrite the old Perl README/configuration in its separate checkout. Back up local settings before installation or upgrade.

## Configuration administration

The installation-wide `unidex.json` supplies parent paths, processing defaults and reporting settings. On the lab cluster, routine paths are `/home/groups/ravnica/fastq/` and `/home/groups/ravnica/demultiplex/`. The intended global partitioning default is `[]`; assay-specific defaults may override it. Configure Slack credentials through environment variables, never committed files. Site-specific global settings can be overridden with `--global-config`.

Use Git to manage canonical registry and mode definitions. Verify mode/index fingerprints and regenerate workbooks after changes. Global defaults are inherited at execution time, so archive resolved configurations with every run. A separately versioned installation is preferable to relying on mutable global defaults for historical reproducibility.
