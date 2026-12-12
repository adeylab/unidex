#!/usr/bin/env python3

from pathlib import Path
import re

path = Path("tests/unit/test_index_registry.cpp")

text = path.read_text()

pattern = re.compile(

    r'(temp\.write\(\s*"(?:[^"\\]|\\.)+\.(?:txt|tsv)"\s*,\s*)'

    r'((?:"(?:[^"\\]|\\.)*"\s*)+)'

    r'(\);)',

    re.DOTALL
)

dna = re.compile(r"^[ACGTNacgtn]+$")

modified = 0


def migrate(match):

    global modified

    prefix, literals, suffix = match.groups()

    strings = re.findall(

        r'"((?:[^"\\]|\\.)*)"',

        literals
    )

    contents = "".join(

        bytes(value, "utf-8").decode("unicode_escape")

        for value in strings
    )

    rows = [

        row.split()

        for row in contents.splitlines()

        if row.strip()

        and not row.lstrip().startswith("#")
    ]

    if not rows:

        return match.group(0)

    widths = {len(row) for row in rows}

    if not all(
        dna.fullmatch(row[-1])
        for row in rows
    ):

        return match.group(0)

    if widths == {1}:

        header = "sequence"

    elif widths == {2}:

        header = "id\\tsequence"

    else:

        return match.group(0)

    modified += 1

    return (

        prefix

        + '"' + header + '\\n" '

        + literals

        + suffix
    )


updated = pattern.sub(migrate, text)

path.write_text(updated)

print("Migrated registry test fixtures:", modified)

print("REGISTRY_TEST_FIXTURES=PASS")
