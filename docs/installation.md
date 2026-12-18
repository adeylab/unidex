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

## RC3 candidate installation and qualification

The candidate is `2.0.0-rc3`. Build from its recorded release commit, not a mutable development checkout. Use GCC 11.4 and the compatible UniDex dependency environment on the Adey cluster. `environment.yml` describes dependencies; workbook generation/import also requires openpyxl, and qualification helpers may require rapidfuzz. Confirm these imports in the selected Python environment. Use the existing CMake/Ninja build infrastructure and run CTest before installation.

CMake installs the executable into `bin/`; a complete runtime installation must additionally contain the tracked global configuration (`unidex.json`), `configuration/` (including platform profiles and workbook templates), `indexes/`, `modes/`, `schemas/`, `qualification/`, `reporting/`, examples and user documentation. The package manifest is reviewed and tested during release qualification. Do not distribute benchmark binaries, development build products, or private run data in the normal runtime package.

On Ravnica, the proposed versioned prefix is `/home/groups/ravnica/src/unidex-2.0.0-rc3` and the proposed module is `unidex/2.0.0-rc3`. These are release deployment targets, not assertions that installation has occurred. Following successful deployment:

```bash
module unload unidex
module load unidex/2.0.0-rc3
command -v unidex
unidex --version
unidex --build-info
unidex --list-modes
unidex --list-indexes
```

The module must select the versioned executable and set `UNIDEX_ROOT`, `UNIDEX_ENV`, and `UNIDEX_PYTHON` appropriately. Test dependency resolution from an ordinary shell without an inherited `LD_LIBRARY_PATH`. Prefer verified embedded runtime paths or process-local dependency setup rather than modifying library search paths globally (which can interfere with unrelated tools such as SSH).

Keep the Perl 0.2 default and earlier versioned installations intact during RC3 verification. Roll back by unloading RC3 and loading the prior module; no in-place replacement of previous release resources is required. Back up local settings before any upgrade. Release qualification includes CLI/version checks, runtime resource discovery, representative Illumina and Ultima execution, output integrity, calibration, progress and scratch cleanup.

## Configuration administration

The installation-wide `unidex.json` supplies parent paths, processing defaults and reporting settings. On the lab cluster, routine paths are `/home/groups/ravnica/fastq/` and `/home/groups/ravnica/demultiplex/`. The intended global partitioning default is `[]`; assay-specific defaults may override it. Configure Slack credentials through environment variables, never committed files. Site-specific global settings can be overridden with `--global-config`.

Use Git to manage canonical registry and mode definitions. Verify mode/index fingerprints and regenerate workbooks after changes. Global defaults are inherited at execution time, so archive resolved configurations with every run. A separately versioned installation is preferable to relying on mutable global defaults for historical reproducibility.
