from pathlib import Path

path = Path("src/main.cpp")
text = path.read_text()

marker = "// Run post-publication reporting."

if marker in text:

    print("REPORTING_INTEGRATION=ALREADY_APPLIED")
    raise SystemExit(0)


def replace(old, new):

    global text

    assert text.count(old) == 1, (
        "Unexpected source anchor", old
    )

    text = text.replace(old, new, 1)


replace(
    "#include <thread>",

    '''#include <thread>

#include <cerrno>
#include <spawn.h>
#include <sys/wait.h>

extern char** environ;'''
)


replace(
    "int main(int argc, char** argv)",

    '''namespace {

int execute_reporting_process(
    const std::string& executable,
    const std::string& script,
    const std::string& directory
)
{
    std::vector<std::string> arguments = {
        executable,
        script,
        directory
    };

    std::vector<char*> argv;

    for (auto& argument : arguments) {

        argv.push_back(argument.data());
    }

    argv.push_back(nullptr);

    pid_t child = 0;

    posix_spawn_file_actions_t actions;

    const auto initialized =
        posix_spawn_file_actions_init(&actions);

    if (initialized) {

        return initialized;
    }

    // Reporting must not write to the execution
    // summary's machine-readable stdout.

    const auto redirected =
        posix_spawn_file_actions_adddup2(
            &actions, 2, 1
        );

    if (redirected) {

        posix_spawn_file_actions_destroy(
            &actions
        );

        return redirected;
    }

    const auto spawned = posix_spawnp(
        &child,
        executable.c_str(),
        &actions,
        nullptr,
        argv.data(),
        environ
    );

    posix_spawn_file_actions_destroy(
        &actions
    );

    if (spawned) {

        return spawned;
    }

    int status = 0;

    while (waitpid(child, &status, 0) < 0) {

        if (errno != EINTR) {

            return -1;
        }
    }

    if (WIFEXITED(status)) {

        return WEXITSTATUS(status);
    }

    return -1;
}

} // anonymous namespace


int main(int argc, char** argv)'''
)


replace(
    '''                const auto report =
                    unidex::execute_serial(
                        merged,
                        max_records_per_group
                    );''',

    '''                auto report =
                    unidex::execute_serial(
                        merged,
                        max_records_per_group
                    );

                // Run post-publication reporting.

                try {

                    const char* configured_python =
                        std::getenv("UNIDEX_PYTHON");

                    const std::string python =
                        configured_python
                        && *configured_python
                        ? configured_python
                        : "python3";

                    const auto script =
                        paths.installation_root
                        / "reporting"
                        / "post_execution.py";

                    const int status =
                        execute_reporting_process(
                            python,
                            script.string(),
                            report.at(
                                "output_directory"
                            ).get<std::string>()
                        );

                    report["post_execution"] = {

                        {"exit_status", status},

                        {"status",
                            status == 0
                            ? "finished"
                            : "warning"}
                    };

                    if (status != 0) {

                        std::cerr
                            << "WARNING: UniDex reporting "
                            << "did not complete successfully; "
                            << "molecular outputs remain valid"
                            << '\\\\n';
                    }

                } catch (
                    const std::exception& error
                ) {

                    std::cerr
                        << "WARNING: Reporting failure: "
                        << error.what()
                        << '\\\\n';

                    report["post_execution"] = {

                        {"status", "warning"}
                    };
                }'''
)

replace(
    '"Execute the validated serial demultiplexing pipeline"',

    '"Execute demultiplexing and configured reporting"'
)

path.write_text(text)

print("REPORTING_INTEGRATION=PASS")
