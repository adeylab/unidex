"""Post-publication reporting and optional Slack delivery."""

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path


def warning(message):

    print(
        f"UniDex reporting warning: {message}",
        file=sys.stderr
    )


def invoke(command, *, env=None, timeout=300):

    try:

        result = subprocess.run(
            command,
            env=env,
            stdout=sys.stderr,
            stderr=sys.stderr,
            timeout=timeout,
            check=False
        )

        if result.returncode:

            warning(
                f"{Path(command[0]).name} returned "
                f"{result.returncode}"
            )

        return result.returncode == 0

    except (OSError, subprocess.TimeoutExpired) as exc:

        warning(str(exc))

        return False


def main():

    parser = argparse.ArgumentParser(
        description=__doc__
    )

    parser.add_argument(
        "directory",
        type=Path
    )

    args = parser.parse_args()

    root = args.directory.resolve()

    def load(name):

        return json.loads(
            (root / name).read_text()
        )

    manifest = load(
        "_unidex_output_manifest.json"
    )

    if not (
        manifest["published"]
        and manifest["validated"]
    ):

        raise RuntimeError(
            "Cannot report unpublished molecular outputs"
        )

    report = load(
        "_unidex_execution_summary.json"
    )

    resolved = load(
        "_unidex_resolved_config.json"
    )

    config = resolved["modes"][0]["configuration"]

    status = {
        "schema_version": 1,
        "dashboard": "not_requested",
        "slack": "not_requested"
    }

    qc = config.get("qc", {})
    dashboard = config.get("dashboard", {})

    if (
        dashboard.get("enabled", True)
        or qc.get("text_report", True)
    ):

        success = invoke([

            sys.executable,

            str(
                Path(__file__).with_name(
                    "run_dashboard.py"
                )
            ),

            str(root)
        ])

        status["dashboard"] = (
            "complete" if success else "failed"
        )

    slack = config.get("slack", {})

    if (
        slack.get("enabled", False)
        and slack.get("notify_completion", True)
    ):

        channel = os.environ.get(
            slack.get(
                "channel_environment_variable",
                "SLACK_CHANNEL"
            )
        )

        token = os.environ.get(
            slack.get(
                "token_environment_variable",
                "SLACK_BOT_TOKEN"
            )
        )

        if not channel or not token:

            warning(
                "Slack authentication environment "
                "is incomplete"
            )

            status["slack"] = "missing_environment"

        else:

            env = os.environ.copy()

            env["SLACK_CHANNEL"] = channel

            env["SLACK_BOT_TOKEN"] = token

            physical = report["physical_bundles"]

            assigned = report["assigned_bundles"]

            rate = (
                assigned / physical * 100
                if physical else 0
            )

            scope = (
                " (limited input)"
                if report.get("development_record_limit")
                else ""
            )

            message = (
                f'*UniDex complete: {report["run"]}{scope}*\\n'
                f'Input molecules: {physical:,}\\n'
                f'Assigned molecules: {assigned:,} '
                f'({rate:.2f}%)\\n'
                f'Emitted molecules: '
                f'{report["written_bundles"]:,}\\n'
                f'Barcode combinations: '
                f'{report["unique_barcode_combinations"]:,}\\n'
                f'Throughput: '
                f'{report["timing"]["physical_reads_per_second"]:,.0f}/s\\n'
                f'Output: {root}\\n'
                'Output validation: PASS'
            ).replace("\\n", "\n")

            command = slack.get(
                "command", "slack"
            )

            success = invoke(
                [
                    command,
                    "-m",
                    message
                ],
                env=env
            )

            status["slack"] = (
                "complete" if success else "failed"
            )

            if (
                success
                and slack.get(
                    "attach_dashboard", True
                )
            ):

                extension = slack.get(
                    "dashboard_format", "png"
                )

                attachment = (
                    root
                    / f"_unidex_dashboard.{extension}"
                )

                if (
                    status["dashboard"] == "complete"
                    and attachment.is_file()
                ):

                    attached = invoke(
                        [
                            command,
                            "-F",
                            str(attachment),
                            "-T",
                            f'UniDex | {report["run"]}'
                        ],
                        env=env
                    )

                    status["slack_attachment"] = (
                        "complete"
                        if attached
                        else "failed"
                    )

                else:

                    status["slack_attachment"] = (
                        "unavailable"
                    )

    (root / "_unidex_reporting_status.json").write_text(
        json.dumps(status, indent=2) + "\n"
    )

    print(
        "UniDex reporting: "
        + json.dumps(status),
        file=sys.stderr
    )


if __name__ == "__main__":

    main()
