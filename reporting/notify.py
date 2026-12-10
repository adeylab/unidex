"""Optional UniDex execution lifecycle notifications."""

import json
import os
import subprocess
import sys


def main():

    settings = json.loads(sys.argv[1])
    message = sys.argv[2]

    if not settings.get("enabled", False):
        return

    env = os.environ.copy()

    for destination, key in [
        ("SLACK_CHANNEL", "channel_environment_variable"),
        ("SLACK_BOT_TOKEN", "token_environment_variable")
    ]:

        source = settings.get(key, destination)

        value = env.get(source)

        if not value:
            print(
                f"UniDex Slack warning: {source} is not set",
                file=sys.stderr
            )
            return

        env[destination] = value

    try:

        result = subprocess.run(
            [
                settings.get("command", "slack"),
                "-m",
                message
            ],
            env=env,
            stdout=sys.stderr,
            stderr=sys.stderr,
            timeout=15,
            check=False
        )

        if result.returncode:
            print(
                f"UniDex Slack warning: exit status "
                f"{result.returncode}",
                file=sys.stderr
            )

    except (OSError, subprocess.TimeoutExpired) as exc:

        print(
            f"UniDex Slack warning: {exc}",
            file=sys.stderr
        )


if __name__ == "__main__":
    main()
