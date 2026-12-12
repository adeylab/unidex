from pathlib import Path

header = Path("include/unidex/partition_manager.hpp")
source = Path("src/partition_manager.cpp")
execution = Path("src/serial_execution.cpp")

h = header.read_text()
s = source.read_text()
e = execution.read_text()


def replace(text, old, new):

    assert text.count(old) == 1, old[:200]

    return text.replace(old, new, 1)


# ============================================================
# Publication backend definitions
# ============================================================

h = replace(
    h,
    "struct PartitionManagerOptions {",
    """enum class PublicationBackend {
    NativeNoReplace,
    ReservedDirectory
};

struct PartitionManagerOptions {"""
)

h = replace(
    h,
    "    std::size_t maximum_open_files = 128;",
    """    std::size_t maximum_open_files = 128;

    // Development/testing override. The default automatically
    // selects the appropriate filesystem backend.
    bool force_reserved_directory_publication = false;"""
)

h = replace(
    h,
    "    bool validated_ = false;",
    """    PublicationBackend publication_backend_ =
        PublicationBackend::NativeNoReplace;

    bool validated_ = false;"""
)

h = replace(
    h,
    "    bool published() const noexcept;",
    """    bool published() const noexcept;

    const char* publication_backend_name() const noexcept;"""
)


# ============================================================
# Filesystem capability probe
# ============================================================

anchor = "} // anonymous namespace"

addition = r'''
int rename_no_replace(
    const fs::path& source,
    const fs::path& destination
)
{
    const auto status = ::syscall(
        SYS_renameat2,
        AT_FDCWD,
        source.c_str(),
        AT_FDCWD,
        destination.c_str(),
        RENAME_NOREPLACE
    );

    return status == 0 ? 0 : errno;
}


bool unsupported_rename_flag(int error)
{
    return error == EINVAL
        || error == ENOSYS
        || error == EOPNOTSUPP;
}


PublicationBackend probe_publication_backend(
    const fs::path& staging,
    bool force_reserved
)
{
    const auto probe =
        staging / ".publication_probe";

    fs::create_directory(probe);

    try {

        const auto from = probe / "source";
        const auto to = probe / "destination";

        fs::create_directory(from);

        const auto sentinel = from / "sentinel.txt";

        {
            std::ofstream stream(sentinel);

            stream.exceptions(
                std::ios::badbit | std::ios::failbit
            );

            stream << "UniDex publication probe\n";
            stream.close();
        }

        if (!force_reserved) {

            const int result =
                rename_no_replace(from, to);

            if (result == 0) {

                // Verify that the backend actually honors
                // no-replace semantics.

                fs::create_directory(from);

                const int collision =
                    rename_no_replace(from, to);

                if (collision != EEXIST) {

                    throw std::runtime_error(
                        "Filesystem did not honor "
                        "RENAME_NOREPLACE"
                    );
                }

                fs::remove_all(probe);

                return PublicationBackend::NativeNoReplace;
            }

            if (!unsupported_rename_flag(result)) {

                throw std::runtime_error(
                    std::string("Publication probe failed: ")
                    + std::strerror(result)
                );
            }
        }

        // Test the alternative backend on the same filesystem.

        if (!fs::create_directory(to)) {

            throw std::runtime_error(
                "Cannot reserve publication probe directory"
            );
        }

        if (fs::create_directory(to)) {

            throw std::runtime_error(
                "Publication directory reservation "
                "did not detect an existing directory"
            );
        }

        const auto linked =
            to / "sentinel.txt";

        fs::create_hard_link(
            sentinel,
            linked
        );

        if (!fs::equivalent(sentinel, linked)) {

            throw std::runtime_error(
                "Publication hard-link verification failed"
            );
        }

        // Confirm that hard-link creation cannot replace
        // an existing file.

        std::error_code collision;

        fs::create_hard_link(
            sentinel,
            linked,
            collision
        );

        if (collision != std::errc::file_exists) {

            throw std::runtime_error(
                "Filesystem did not honor "
                "exclusive hard-link creation"
            );
        }

        fs::remove_all(probe);

        return PublicationBackend::ReservedDirectory;

    } catch (...) {

        std::error_code cleanup_error;

        fs::remove_all(
            probe,
            cleanup_error
        );

        throw;
    }
}


// Reserve the destination atomically and install files
// without replacement. The completion manifest is linked last.
//
// All staged files are retained if any operation fails.

void publish_reserved_directory(
    const fs::path& staging,
    const fs::path& destination
)
{
    const auto marker_name =
        "_unidex_output_manifest.json";

    const auto marker =
        staging / marker_name;

    std::vector<fs::path> files;

    for (
        const auto& entry :
        fs::directory_iterator(staging)
    ) {

        const auto status =
            entry.symlink_status();

        if (!fs::is_regular_file(status)) {

            throw std::runtime_error(
                "Unsupported staged publication entry: "
                + entry.path().string()
            );
        }

        if (entry.path().filename() != marker_name) {

            files.push_back(entry.path());
        }
    }

    if (
        !fs::is_regular_file(
            fs::symlink_status(marker)
        )
    ) {

        throw std::runtime_error(
            "Missing staged completion manifest"
        );
    }

    // mkdir provides exclusive destination reservation.
    // Never reuse an existing directory, even if empty.

    if (!fs::create_directory(destination)) {

        throw std::runtime_error(
            "Output directory already exists: "
            + destination.string()
        );
    }

    // Match the existing private staging-directory policy.
    fs::permissions(
        destination,
        fs::status(staging).permissions(),
        fs::perm_options::replace
    );

    for (const auto& path : files) {

        fs::create_hard_link(
            path,
            destination / path.filename()
        );
    }

    // Publication commit point. Do not perform potentially
    // throwing operations after this succeeds.

    fs::create_hard_link(
        marker,
        destination / marker_name
    );
}

'''

s = replace(
    s,
    anchor,
    addition + "\n" + anchor
)


# ============================================================
# Detect the backend before writing any sequencing output
# ============================================================

old = """    staging_ = create_staging_directory(
        options_.output_directory
    );"""

new = old + """

    try {

        publication_backend_ =
            probe_publication_backend(
                staging_,
                options_.force_reserved_directory_publication
            );

    } catch (...) {

        std::error_code cleanup_error;

        fs::remove_all(
            staging_,
            cleanup_error
        );

        throw;
    }"""

s = replace(s, old, new)


# ============================================================
# Replace the publication syscall block
# ============================================================

start = s.index(
    "        // Atomic no-replace directory publication."
)

end = s.index(
    "        published_ = true;",
    start
)

s = s[:start] + r'''        if (
            publication_backend_
            == PublicationBackend::NativeNoReplace
        ) {

            const int error =
                rename_no_replace(
                    staging_,
                    options_.output_directory
                );

            if (error != 0) {

                throw std::runtime_error(
                    std::string("Atomic publication failed: ")
                    + std::strerror(error)
                );
            }

        } else {

            publish_reserved_directory(
                staging_,
                options_.output_directory
            );
        }

''' + s[end:]

s = replace(
    s,
    "        published_ = true;",
    """        published_ = true;

        // Hard-linked destination files remain intact
        // when the staged directory entries are removed.
        //
        // Cleanup failure must not invalidate a committed
        // output publication.

        if (
            publication_backend_
            == PublicationBackend::ReservedDirectory
        ) {

            std::error_code cleanup_error;

            fs::remove_all(
                staging_,
                cleanup_error
            );
        }"""
)


# ============================================================
# Publication backend reporting
# ============================================================

anchor = "bool PartitionManager::published()"

addition = """const char*
PartitionManager::publication_backend_name() const noexcept
{
    return publication_backend_
        == PublicationBackend::NativeNoReplace
        ? "native_no_replace"
        : "reserved_directory_hardlinks";
}


"""

s = replace(
    s,
    anchor,
    addition + anchor
)

s = replace(
    s,
    '        {"validated", validated_},',
    '''        {"validated", validated_},

        {"publication_backend",
            publication_backend_name()},'''
)


# ============================================================
# Execution provenance
# ============================================================

e = replace(
    e,
    '''    partitions.register_mode(
        mode.name,
        writer_options
    );''',

    '''    partitions.register_mode(
        mode.name,
        writer_options
    );

    std::cerr
        << "UniDex: publication backend: "
        << partitions.publication_backend_name()
        << '\\n';'''
)

e = replace(
    e,
    '        {"execution_engine", "serial"},',
    '''        {"execution_engine", "serial"},

        {"publication_backend",
            partitions.publication_backend_name()},'''
)

e = replace(
    e,
    '"Complete only when present in final output directory"',
    '"Complete only with a validated, published output manifest"'
)


header.write_text(h)
source.write_text(s)
execution.write_text(e)

print("FILESYSTEM_PUBLICATION_PATCH=PASS")
