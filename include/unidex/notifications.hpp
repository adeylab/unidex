#pragma once

#include <nlohmann/json.hpp>

#include <cerrno>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <spawn.h>
#include <string>
#include <sys/wait.h>
#include <vector>

extern char** environ;

namespace unidex {

inline void notify_slack(
    const std::filesystem::path& root,
    const nlohmann::json& configuration,
    const std::string& event,
    const std::string& message
) noexcept
{
    try {

        const auto settings =
            configuration.value(
                "slack",
                nlohmann::json::object()
            );

        if (!settings.value("enabled", false)) {
            return;
        }

        if (!settings.value(
                "notify_" + event,
                event != "progress"
            )) {
            return;
        }

        const auto directory =
            configuration.value(
                "paths",
                nlohmann::json::object()
            ).value(
                "reporting",
                std::string("reporting")
            );

        const auto script =
            root / directory / "notify.py";

        const char* configured_python =
            std::getenv("UNIDEX_PYTHON");

        std::vector<std::string> arguments = {

            configured_python && *configured_python
                ? configured_python
                : "python3",

            script.string(),

            settings.dump(),

            message
        };

        std::vector<char*> argv;

        for (auto& argument : arguments) {

            argv.push_back(argument.data());
        }

        argv.push_back(nullptr);

        posix_spawn_file_actions_t actions;

        const int initialized =
            posix_spawn_file_actions_init(&actions);

        if (initialized != 0) {

            throw std::runtime_error(
                "Unable to initialize Slack process"
            );
        }

        const int redirected =
            posix_spawn_file_actions_adddup2(
                &actions, 2, 1
            );

        if (redirected != 0) {

            posix_spawn_file_actions_destroy(
                &actions
            );

            throw std::runtime_error(
                "Unable to redirect Slack output"
            );
        }

        pid_t child = 0;

        const int spawned = posix_spawnp(
            &child,
            argv[0],
            &actions,
            nullptr,
            argv.data(),
            environ
        );

        posix_spawn_file_actions_destroy(
            &actions
        );

        if (spawned != 0) {

            throw std::runtime_error(
                "Unable to launch Slack notifier"
            );
        }

        int status = 0;

        while (waitpid(child, &status, 0) < 0) {

            if (errno != EINTR) {

                throw std::runtime_error(
                    "Unable to wait for Slack notifier"
                );
            }
        }

        if (
            !WIFEXITED(status)
            || WEXITSTATUS(status) != 0
        ) {

            std::cerr
                << "WARNING: Slack notification failed\n";
        }

    } catch (...) {

        std::cerr
            << "WARNING: Unable to deliver Slack notification\n";
    }
}

} // namespace unidex
