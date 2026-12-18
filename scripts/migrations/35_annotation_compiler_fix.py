from pathlib import Path

# Remove the obsolete annotation restriction from
# the molecular assay compiler.

path = Path("src/assay_compiler.cpp")
text = path.read_text()

old = '''    require(
        !config.value(
            "annotations", Json::object()
        ).value("enabled", false),

        "Annotations are not yet supported "
        "by executable assay compilation"
    );

'''

assert text.count(old) == 1

path.write_text(
    text.replace(old, "", 1)
)

print("ASSAY_ANNOTATION_GUARD_REMOVED=PASS")


# Correct the two malformed newline literals
# introduced by migration 34.

path = Path("src/main.cpp")
text = path.read_text()

old = r"'\\n'"
new = r"'\n'"

assert text.count(old) == 2

path.write_text(
    text.replace(old, new)
)

print("CLI_NEWLINE_FIX=PASS")
