from pathlib import Path

path = Path("qualification/qualify_mode.py")
text = path.read_text()


def replace(old, new):

    global text

    assert text.count(old) == 1, old

    text = text.replace(old, new, 1)


replace(
    "import argparse",
    """import argparse
import hashlib"""
)

replace(
    '    mode = load(mode_path)',
    '''    mode = load(mode_path)

    mode_fingerprint = hashlib.sha256(
        mode_path.read_bytes()
    ).hexdigest()'''
)

replace(
    '        "mode_source": str(mode_path),',
    '''        "mode_source": str(mode_path),

        "mode_source_sha256": mode_fingerprint,'''
)

replace(
    '''                "--compile-mode"
            ]''',
    '''                "--compile-mode",
                "--synthetic-molecules", "256"
            ]'''
)

replace(
    '''    report["status"] = "barcode_analysis_complete"''',
    '''        # Qualify the recommended parameters using the
        # complete compatible molecular population.

        recommended = copy.deepcopy(defaults)

        for role, settings in report["recommendations"].items():

            recommended.setdefault(role, {}).update(
                settings
            )

        write_run(recommended)

        tested = invoke(
            command + [
                "--run-config", str(run_path),
                "--compile-mode",
                "--synthetic-molecules", "256"
            ]
        )

        save(
            root / "recommended_compiled_assay.json",
            tested
        )

        configured_results = [
            detail["molecular_qualification"]
            for detail in compiled["modes"]
        ]

        recommended_results = [
            detail["molecular_qualification"]
            for detail in tested["modes"]
        ]

        report["molecular_qualification"] = {
            "configured": configured_results,
            "recommended": recommended_results,
            "passed": all(
                detail["passed"]
                for detail in recommended_results
            )
        }

    complete = (
        report["molecular_qualification"]["passed"]
        and len(report["recommendations"])
            == len(role_populations)
    )

    report["status"] = (
        "qualification_complete"
        if complete
        else "qualification_requires_review"
    )

    report["scope"] = (
        "configuration_isolated_barcode_decoding_"
        "and_native_synthetic_molecules"
    )'''
)

replace(
    '''    lines.extend(report["warnings"])''',
    '''    lines.extend([
        "Native molecular qualification:",
        json.dumps(
            report["molecular_qualification"],
            indent=2
        ),
        "",
        "Qualification status: " + report["status"],
        ""
    ])

    lines.extend(report["warnings"])'''
)


assert text.count("BARCODE_QUALIFICATION=PASS") == 1

text = text.replace(
    "BARCODE_QUALIFICATION=PASS",
    'BARCODE_QUALIFICATION=" + '
    '("PASS" if complete else "REQUIRES_REVIEW") + "',
    1
)

path.write_text(text)

print("FINAL_QUALIFICATION_DRIVER=PASS")
