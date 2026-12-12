from pathlib import Path

header = Path("include/unidex/partition_manager.hpp")
source = Path("src/partition_manager.cpp")

h = header.read_text()
s = source.read_text()


def replace(text, old, new):

    assert text.count(old) == 1, old[:200]

    return text.replace(old, new, 1)


# ============================================================
# Public interface
# ============================================================

h = replace(
    h,
    "    void finalize();",
    """    // Permanently close an existing output partition.
    // Its files and statistics remain available for validation.
    void retire(const PartitionIdentity& identity);

    std::size_t retired_partition_count() const noexcept;

    std::size_t peak_open_files() const noexcept;

    void finalize();"""
)

h = replace(
    h,
    "        std::unique_ptr<PartitionWriter> writer;",
    """        std::unique_ptr<PartitionWriter> writer;

        bool retired = false;"""
)

h = replace(
    h,
    "    std::size_t open_files_ = 0;",
    """    std::size_t open_files_ = 0;

    std::size_t peak_open_files_ = 0;

    std::size_t retired_partitions_ = 0;"""
)


# ============================================================
# Reject writes to retired partitions
# ============================================================

s = replace(
    s,
    """            open_files_ += required;
        }

        it->second.writer->write(bundle);""",

    """            open_files_ += required;

            if (open_files_ > peak_open_files_) {

                peak_open_files_ = open_files_;
            }
        }

        if (it->second.retired) {

            throw std::logic_error(
                "Cannot write to a retired output partition"
            );
        }

        it->second.writer->write(bundle);"""
)


# ============================================================
# Permanent retirement
# ============================================================

anchor = "void PartitionManager::finalize()"

addition = r'''void PartitionManager::retire(
    const PartitionIdentity& identity
)
{
    if (finalized_ || failed_) {

        throw std::logic_error(
            "Partition manager cannot retire outputs"
        );
    }

    try {

        const auto it = partitions_.find(identity);

        if (it == partitions_.end()) {

            throw std::invalid_argument(
                "Cannot retire unknown output partition"
            );
        }

        auto& partition = it->second;

        if (partition.retired) {

            return;
        }

        const auto file_count =
            partition.staged_paths.size();

        if (file_count > open_files_) {

            throw std::logic_error(
                "Output file accounting underflow"
            );
        }

        partition.writer->close();

        partition.retired = true;

        open_files_ -= file_count;

        ++retired_partitions_;

    } catch (...) {

        failed_ = true;

        throw;
    }
}


std::size_t
PartitionManager::retired_partition_count() const noexcept
{
    return retired_partitions_;
}


std::size_t
PartitionManager::peak_open_files() const noexcept
{
    return peak_open_files_;
}


'''

s = replace(s, anchor, addition + anchor)


# ============================================================
# Do not close an already retired writer again
# ============================================================

s = replace(
    s,
    """            (void)key;

            partition.writer->close();""",

    """            (void)key;

            if (!partition.retired) {

                partition.writer->close();
            }"""
)


# ============================================================
# Expose retirement information in output provenance
# ============================================================

s = replace(
    s,
    '''            {"writer_closed",
                partition.writer->closed()},''',

    '''            {"writer_closed",
                partition.writer->closed()},

            {"retired", partition.retired},'''
)

s = replace(
    s,
    '        {"open_files", open_files_},',

    '''        {"open_files", open_files_},

        {"peak_open_files", peak_open_files_},

        {"retired_partition_count",
            retired_partitions_},'''
)


# Write only after all replacements have been verified.

header.write_text(h)
source.write_text(s)

print("PARTITION_RETIREMENT_PATCH=PASS")
