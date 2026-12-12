from pathlib import Path

path = Path("configuration/annotations.py")
text = path.read_text()

old = "def sequences_for_role(resolved, role):"

new = '''def named_assignments(path):

    import csv

    rules = []

    with Path(path).open(newline="") as handle:

        reader = csv.DictReader(
            handle,
            delimiter="\\\\t"
        )

        fields = reader.fieldnames

        if not fields or "sample_id" not in fields:

            raise ValueError(
                "Named annotation requires sample_id column"
            )

        if len(fields) != len(set(fields)):

            raise ValueError(
                "Duplicate named annotation columns"
            )

        roles = [
            field for field in fields
            if field != "sample_id"
        ]

        if not roles:

            raise ValueError(
                "No barcode roles in named annotation"
            )

        for number, row in enumerate(reader, 2):

            if (
                None in row
                or any(value is None for value in row.values())
            ):

                raise ValueError(
                    f"{path}:{number}: malformed annotation row"
                )

            sample = row["sample_id"]

            validate_sample_id(sample)

            if any(not row[role] for role in roles):

                raise ValueError(
                    f"{path}:{number}: empty barcode identity"
                )

            rules.append({
                "sample_id": sample,
                "barcodes": {
                    role: [row[role]]
                    for role in roles
                }
            })

    if not rules:

        raise ValueError(
            "No named annotation rows"
        )

    return rules


def sequences_for_role(resolved, role):'''

assert text.count(old) == 1

text = text.replace(old, new, 1)

old = '''            annotations["legacy_assignments"] = (
                legacy_assignments(
                    annotations["file"]
                )
            )'''

new = '''            path = Path(annotations["file"])

            with path.open() as handle:

                first = handle.readline().rstrip(
                    "\\\\r\\\\n"
                ).split("\\\\t")

            if "sample_id" in first:

                annotations["rules"] = named_assignments(
                    path
                )

                annotations.pop("file", None)

            else:

                annotations["legacy_assignments"] = (
                    legacy_assignments(path)
                )'''

assert text.count(old) == 1

text = text.replace(old, new, 1)

path.write_text(text)

print("NAMED_ANNOTATION_IMPORT=PASS")
