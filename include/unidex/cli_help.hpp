#pragma once
#include <iostream>
#include <string>
#include <map>

namespace unidex::cli_help {
inline const std::string overview = R"HELP(UniDex — Universal sequencing demultiplexing

USAGE
  unidex COMMAND [OPTIONS]

QUICK START
  unidex --generate-config sciMETv3_Illumina --output run.xlsx
  Complete the Excel workbook and save it.
  unidex --run-config run.xlsx --execute
  No separate validation or preflight command is required.

RUN CONFIGURATION & DEMULTIPLEXING
  Configure and process sequencing datasets.
  --generate-config MODE    Create a run configuration workbook
  --convert-config FILE     Convert between Excel and JSON
  --run-config FILE [...]   Validate, inspect or execute a run

ASSAY DESIGN & QUALIFICATION
  Develop, modify and evaluate assay modes.
  --export-mode [MODE]      Create an Excel mode designer
  --build-mode FILE         Build and validate an assay mode
  --qualify-mode MODE       Evaluate barcode and molecular recognition

MODE & INDEX MANAGEMENT
  Explore available assays and barcode resources.
  --list-modes              List available assay modes
  --mode-info MODE          Inspect an assay definition
  --list-indexes            List registered index sets
  --index-info INDEX        Inspect an index set or file

SEQUENCING DATA INSPECTION
  Examine sequencing data without demultiplexing.
  --inspect-alignment FILE  Inspect BAM or CRAM records
  --inspect-fastq STREAM=FILE [...]  Inspect FASTQ read streams

EXECUTION MONITORING
  Monitor a running or completed UniDex execution.
  --progress DIR            Display execution progress
  --watch                   Continuously monitor progress
  --interval N              Monitoring refresh interval in seconds

GENERAL INFORMATION
  --version                 Display installed version
  --build-info              Display build information
  --help, -h                Display this overview

COMMAND-SPECIFIC HELP
  unidex COMMAND --help
  Example: unidex --run-config --help
)HELP";
inline const std::string sources = R"HELP(  --modes-dir DIR       Add a mode search directory
  --global-config FILE  Use alternative global defaults
)HELP";
inline const std::string indexes = "  --index-dir DIR       Use an alternative index registry\n";
inline const std::map<std::string,std::string> pages = {
{"--export-mode", R"HELP(EXPORT MODE
Create an Excel designer, preferably from an existing assay.

USAGE
  unidex --export-mode [MODE] [OPTIONS]

ARGUMENTS
  MODE                  Existing mode name or JSON path; platform inferred.
                        Omit MODE and specify --platform for a blank designer.

OPTIONS
  --platform PLATFORM   illumina or ultima; required for blank designers only.
  --output FILE         Excel workbook (.xlsx); default MODE.designer.xlsx
                        or unidex_mode_designer.xlsx for a blank designer.
)HELP" + sources + indexes + R"HELP(  Alternate index registries are supported for blank designers only.

EXAMPLES
  unidex --export-mode sciMET_ultima_UG100 --output myAssay.xlsx
  unidex --export-mode --platform illumina --output blank.xlsx

NEXT STEP
  Edit the workbook, including the mode name, then use --build-mode.
)HELP"},
{"--build-mode", R"HELP(BUILD MODE
Validate and compile an Excel assay designer before publishing a mode JSON.

USAGE
  unidex --build-mode FILE.xlsx [OPTIONS]

OPTIONS
  --output FILE         JSON path; default ~/unidex_modes/NAME.json.
                        Filename must match the workbook mode name.
)HELP" + sources + indexes + R"HELP(  Alternate index registries are not supported for exported modes.
  Existing output files are never overwritten.
  New modes belong in personal or project directories.
  Building into the official registry is prohibited.

EXAMPLE
  unidex --build-mode myAssay.xlsx --output ~/unidex_modes/myAssay.json

NEXT STEP
  unidex --qualify-mode myAssay
  unidex --generate-config myAssay
)HELP"},
{"--generate-config", R"HELP(GENERATE RUN CONFIGURATION
Create a routine run workbook from an assay name or explicit mode JSON path.

USAGE
  unidex --generate-config MODE [OPTIONS]

OPTIONS
  --output FILE         Excel output path; default MODE.run_config.xlsx.
)HELP" + sources + indexes + "\nEXAMPLE\n  unidex --generate-config sciMET_ultima_UG100 --output run.xlsx\n  Complete and save the workbook, then execute:\n  unidex --run-config run.xlsx --execute\n  Validation, discovery and preflight are automatic.\n"},
{"--convert-config", R"HELP(CONVERT RUN CONFIGURATION
Convert between JSON and XLSX run configurations (one mode per workbook).

USAGE
  unidex --convert-config FILE [OPTIONS]

OPTIONS
  --output FILE         Output path; default input name with opposite extension.
)HELP" + sources + indexes + "\nEXAMPLE\n  unidex --convert-config run.xlsx --output run.json\n"},
{"--run-config", R"HELP(RUN CONFIGURATION
Execute one or more JSON/XLSX run configurations. Optional inspection is available.

ROUTINE EXECUTION
  unidex --run-config run.xlsx --execute
  Configuration validation, input discovery and preflight are automatic.
  Eligible workflows calibrate automatically before processing.

USAGE
  unidex --run-config FILE [FILE ...] ACTION [OPTIONS]

ACTIONS (choose one, except architecture may be combined with resolution)
  --execute             Demultiplex (automatic calibration when eligible)
  (Other actions below are optional diagnostics; not prerequisites.)
  --show-config         Display merged configuration
  --resolve-config      Materialize defaults and resolve barcode whitelists
  --validate            Resolve and check semantic validity
  --compile-mode        Compile assay, output assembler and router without input
  --show-architecture   Display machine-readable architecture
  --discover-input      Discover sequencing files and construct manifest
  --preflight-input     Inspect discovered input groups

ADVANCED EXECUTION OPTIONS (require --execute; mutually exclusive)
  --skip-calibration    Use deterministic allocation without sampling
  --calibration-only    Report recommended allocation; no sequencing output
  --allocation R,C,A,W  Manual reader teams, BGZF codecs, application workers, writers

PROCESSING OPTIONS
  --threads N           Override total thread budget
  --max-reads-per-group N  Limit records per physical group (execute only)

INSPECTION OPTIONS
  --include-index-sequences  Include sequences (requires --resolve-config)
  --synthetic-molecules N    Synthetic molecules per scenario (compile only)
  --preflight-records N      Sampled bundles per group (default 1000)
  --preflight-workers N      Concurrent inspection workers (default 4)
  --preflight-max-groups N   Limit groups (default 0, all)
  Preflight options require --preflight-input.

MULTIPLE CONFIGURATIONS
  --combined-run-name NAME   Override aggregated run name

CONFIGURATION SOURCES
)HELP" + sources + indexes + R"HELP(  For execution, configure the index directory in the run configuration instead.

EXAMPLES
  unidex --run-config run.xlsx --execute
  unidex --run-config run.xlsx --execute --threads 8
  unidex --run-config sample1.xlsx sample2.xlsx --execute
)HELP"},
{"--qualify-mode", R"HELP(QUALIFY MODE
Evaluate barcode matching and molecular recognition using synthetic tests.

USAGE
  unidex --qualify-mode MODE [OPTIONS]
  MODE may be a registered name or explicit JSON path.

OPTIONS
  --qualification-output DIR   Output directory (default MODE.qualification)
  --qualification-samples N    Simulations per barcode error model (default 20000)
)HELP" + sources + "\nEXAMPLE\n  unidex --qualify-mode myAssay --qualification-output qualification\n"},
{"--list-modes", "LIST MODES\nList official and custom modes; official names take precedence.\n\nUSAGE\n  unidex --list-modes [OPTIONS]\n\nOPTIONS\n  --json                Machine-readable result\n" + sources + "\nEXAMPLE\n  unidex --list-modes --modes-dir ./modes\n"},
{"--mode-info", "MODE INFO\nInspect a mode definition by name or explicit JSON path.\n\nUSAGE\n  unidex --mode-info MODE [OPTIONS]\n\nOPTIONS\n" + sources + "  Output is JSON.\n\nEXAMPLE\n  unidex --mode-info sciMET_ultima_UG100\n"},
{"--list-indexes", "LIST INDEXES\nList registered barcode index sets.\n\nUSAGE\n  unidex --list-indexes [OPTIONS]\n\nOPTIONS\n  --json                Machine-readable result\n" + indexes},
{"--index-info", "INDEX INFO\nInspect a registered barcode set or custom index file.\n\nUSAGE\n  unidex --index-info INDEX [OPTIONS]\n\nOPTIONS\n  --index-ids ID [...]  Restrict inspection to specific barcode IDs\n  --json                Machine-readable result\n" + indexes + "\nEXAMPLE\n  unidex --index-info tn5_scale_plate1 --index-ids A01 A02\n"},
{"--inspect-alignment", "INSPECT ALIGNMENT\nInspect BAM or CRAM records without demultiplexing.\n\nUSAGE\n  unidex --inspect-alignment FILE [OPTIONS]\n\nOPTIONS\n  --inspect-records N    Maximum records (default 10000)\n  --inspect-threads N    Reader threads (default 1)\n  --inspect-reference FILE  Optional reference for CRAM decoding\n"},
{"--inspect-fastq", "INSPECT FASTQ\nInspect synchronized FASTQ streams without demultiplexing.\n\nUSAGE\n  unidex --inspect-fastq STREAM=FILE [...] [OPTIONS]\n\nOPTIONS\n  --fastq-records N     Maximum bundles (default 10000)\n\nEXAMPLE\n  unidex --inspect-fastq R1=reads_R1.fastq.gz I1=reads_I1.fastq.gz\n"},
{"--progress", R"HELP(EXECUTION PROGRESS
Monitor a running or completed UniDex execution.

USAGE
  unidex --progress OUTPUT_DIRECTORY [OPTIONS]

OPTIONS
  --watch               Continuously refresh until completion or failure
  --interval N          Refresh interval in seconds (default 60)

Progress reporting is enabled by default during execution.
Live snapshots are stored beside the intended output directory.
Completed runs also contain _unidex_progress.json.

EXAMPLES
  unidex --progress ./results
  unidex --progress ./results --watch
  unidex --progress ./results --watch --interval 10
)HELP"},
{"--version", "VERSION\n  unidex --version\nDisplay the installed UniDex version.\n"},
{"--build-info", "BUILD INFO\n  unidex --build-info\nDisplay compiler and dependency information as JSON.\n"}
};
// Return -1 when normal parsing should proceed.
inline int dispatch(int argc, char** argv) {
    bool help = argc == 1;
    std::string command;
    bool multiple = false;
    for (int i=1; i<argc; ++i) {
        std::string arg(argv[i]);
        if (arg == "--") break;
        if (arg == "--help" || arg == "-h") help = true;
        auto key = arg.substr(0,arg.find('='));
        if (pages.count(key)) {
            if (!command.empty() && command != key) multiple = true;
            command = key;
        }
    }
    if (!help) return -1;
    if (multiple) { std::cerr << "ERROR: request help for one command at a time\n"; return 1; }
    std::cout << (command.empty() ? overview : pages.at(command));
    return 0;
}
} // namespace unidex::cli_help
