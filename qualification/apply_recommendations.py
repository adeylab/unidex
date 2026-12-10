"""Explicitly apply qualified barcode matching recommendations."""

import argparse
import hashlib
import json
import os
import shutil
import tempfile

from datetime import datetime
from pathlib import Path


def fingerprint(path):

    return hashlib.sha256(
        path.read_bytes()
    ).hexdigest()


def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument(
        "report",
        type=Path
    )

    parser.add_argument(
        "--apply",
        action="store_true"
    )

    args = parser.parse_args()

    report = json.loads(
        args.report.read_text()
    )

    if report.get("status") != "qualification_complete":

        raise RuntimeError(
            "Only a fully completed molecular qualification "
            "can be applied"
        )

    mode_path = Path(
        report["mode_source"]
    ).resolve()

    expected = report.get(
        "mode_source_sha256"
    )

    if (
        expected is None
        or fingerprint(mode_path) != expected
    ):

        raise RuntimeError(
            "Mode has changed since qualification"
        )

    mode = json.loads(
        mode_path.read_text()
    )

    if mode["name"] != report["mode"]:

        raise RuntimeError(
            "Qualification mode name mismatch"
        )

    recommendations = report["recommendations"]

    changes = []

    for role, definition in recommendations.items():

        matching = mode["barcodes"][role].setdefault(
            "matching", {}
        )

        for key, value in definition["matching"].items():

            previous = matching.get(key)

            if previous != value:

                changes.append(
                    (role, key, previous, value)
                )

                matching[key] = value

    for role, key, previous, value in changes:

        print(
            f"{role}.{key}: "
            f"{previous} -> {value}"
        )

    if not changes:

        print("No parameter changes required")
        return

    if not args.apply:

        print("Preview only; use --apply to modify mode")
        return

    stamp = datetime.now().strftime(
        "%Y%m%d_%H%M%S_%f"
    )

    backup = mode_path.with_name(
        mode_path.name + "." + stamp + ".bak"
    )

    shutil.copy2(
        mode_path, backup
    )

    with tempfile.NamedTemporaryFile(
        mode="w",
        dir=mode_path.parent,
        delete=False
    ) as handle:

        json.dump(
            mode, handle, indent=2
        )

        handle.write("\n")

        temporary = Path(handle.name)

    os.chmod(
        temporary,
        mode_path.stat().st_mode & 0o777
    )

    os.replace(
        temporary, mode_path
    )

    print("Backup:", backup)
    print("QUALIFICATION_RECOMMENDATIONS_APPLIED=PASS")


if __name__ == "__main__":
    main()
