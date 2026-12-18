# Installation and release

## Routine use on Ravnica

```bash
module unload unidex
module load unidex/2.0.0-rc3
unidex --version
```

The versioned module is already installed. No Conda activation, compiler setup or manual library-path changes are required. The sections below are for developers and installation administrators.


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

On Ravnica, the versioned RC3 prefix is `/home/groups/ravnica/src/unidex-2.0.0-rc3` and the module is `unidex/2.0.0-rc3`. Select it explicitly:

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

## Qualified Ravnica RC3 build and runtime

RC3 was built with `/usr/bin/g++` (GCC 11.4.0), CMake/Ninja and the shared UniDex dependency prefix (`/home/groups/ravnica/env/unidex`). HTSlib 1.24, libdeflate 1.26 and zlib 1.3.2 were used. The system GCC runtime alone is too old for the installed Catch2 library. Use an isolated build shell, clear inherited compiler/linker flags, and explicitly select the dependency prefix at link time. For a fresh build on Ravnica:

```bash
(
  set -e
  U=/home/groups/ravnica/env/unidex
  unset CFLAGS CXXFLAGS CPPFLAGS LDFLAGS CPATH C_INCLUDE_PATH CPLUS_INCLUDE_PATH
  unset LIBRARY_PATH LD_RUN_PATH LD_PRELOAD PYTHONHOME PYTHONPATH
  unset CMAKE_TOOLCHAIN_FILE CONDA_BUILD_SYSROOT COMPILER_PATH GCC_EXEC_PREFIX
  unset PKG_CONFIG_LIBDIR CMAKE_ARGS CMAKE_GENERATOR
  export PATH="$U/bin:/usr/bin:/bin" CC=/usr/bin/gcc CXX=/usr/bin/g++
  export LD_LIBRARY_PATH="$U/lib" LIBRARY_PATH="$U/lib"
  export PKG_CONFIG_PATH="$U/lib/pkgconfig:$U/share/pkgconfig"
  L="-L$U/lib -Wl,-rpath-link,$U/lib -Wl,--enable-new-dtags"
  cmake -S . -B build-rc3 -G Ninja -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_PREFIX_PATH="$U" -DCMAKE_CXX_COMPILER=/usr/bin/g++ \
    -DCMAKE_EXE_LINKER_FLAGS="$L" -DCMAKE_SHARED_LINKER_FLAGS="$L" \
    -DCMAKE_BUILD_RPATH="$U/lib" -DCMAKE_INSTALL_RPATH="$U/lib"
  cmake --build build-rc3 --target unidex unidex_tests --parallel 8
  ctest --test-dir build-rc3 --output-on-failure
)
```

Use a new build directory when changing toolchains. The Ravnica package uses a process-local launcher (`bin/unidex`) that sets the runtime library and Python paths only for UniDex and executes `bin/unidex.real`. Normal users do not need to activate the dependency environment. The versioned module does not modify `LD_LIBRARY_PATH`. This package is cluster-specific, not a portable standalone Linux binary. See `scripts/release/package_rc3.sh` for the package assembly procedure. The qualified native binary SHA256 is `5301bc35f7fbe1599b4797bf5763f6644977a8e36fbc8f0ee0e6f2daaee5f6d3`. Rebuilds can differ in checksum; qualify them independently.
