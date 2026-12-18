#!/usr/bin/env python3

import re

from pathlib import Path

path = Path("tests/unit/test_resolved_configuration.cpp")

text = path.read_text()

# ============================================================
# 1. Replace the previous index selection keyword.
# ============================================================

text, selection_count = re.subn(
    r'"set"',
    '"name"',
    text
)

# Also handle JSON stored within escaped C++ strings.

text, escaped_count = re.subn(
    r'\\"set\\"',
    r'\\"name\\"',
    text
)

# ============================================================
# 2. Identify adjacent C++ string literals containing
#    complete headerless index records.
# ============================================================

pattern = re.compile(
    r'(?:"(?:[^"\\]|\\.)*"\s*)+'
)

dna = re.compile(r"^[ACGTNacgtn]+$")

identifier = re.compile(r"^[A-Za-z0-9_.-]+$")

migrated = 0


def migrate(match):

    global migrated

    literals = match.group(0)

    strings = re.findall(
        r'"((?:[^"\\]|\\.)*)"',
        literals
    )

    # Only consider string literals containing explicit
    # newline escapes, as used in synthetic index files.

    if not any(r"\n" in value for value in strings):
        return literals

    try:

        contents = "".join(
            bytes(value, "utf-8").decode("unicode_escape")
            for value in strings
        )

    except UnicodeError:

        return literals

    rows = [
        line.split()
        for line in contents.splitlines()
        if line.strip()
        and not line.lstrip().startswith("#")
    ]

    if not rows:
        return literals

    widths = {len(row) for row in rows}

    if not all(
        dna.fullmatch(row[-1])
        for row in rows
    ):
        return literals

    if widths == {1}:

        header = "sequence"

    elif widths == {2}:

        if not all(
            identifier.fullmatch(row[0])
            for row in rows
        ):
            return literals

        header = r"id\tsequence"

    else:

        return literals

    migrated += 1

    print(
        "Migrating fixture:",
        repr(contents[:100])
    )

    return (
        '"' + header + r'\n" '
        + literals
    )


text = pattern.sub(migrate, text)

path.write_text(text)

print("\n=== C++ fixture migration ===")

print("Selection keyword replacements:", selection_count)

print("Escaped keyword replacements:", escaped_count)

print("Index fixture migrations:", migrated)

# ============================================================
# 3. Update Python schema test selection syntax.
# ============================================================

for path in sorted(
    Path("tests/configuration").rglob("*.py")
):

    text = path.read_text()

    updated, count = re.subn(
        r'(["\'])set\1\s*:',
        lambda m: m.group(1) + "name" + m.group(1) + ":",
        text
    )

    if count:

        path.write_text(updated)

        print(path, "selection updates:", count)

print("\nRESOLVED_TEST_FIXTURE_MIGRATION=PASS")
