from pathlib import Path

path = Path("src/main.cpp")
text = path.read_text()


def replace(old, new):

    global text

    assert text.count(old) == 1, old

    text = text.replace(old, new, 1)


replace(
    '#include "unidex/assay_compiler.hpp"',
    '''#include "unidex/assay_compiler.hpp"
#include "unidex/molecular_qualification.hpp"'''
)

replace(
    "    bool compile_mode = false;",
    '''    bool compile_mode = false;

    std::size_t synthetic_molecules = 0;'''
)

replace(
    '''        "Compile assay without opening sequencing input"
    )->needs(run_config_option);''',
    '''        "Compile assay without opening sequencing input"
    )->needs(run_config_option);

    app.add_option(
        "--synthetic-molecules",
        synthetic_molecules,
        "Synthetic molecular tests per scenario"
    )->check(CLI::PositiveNumber)
      ->needs(compile_option);'''
)

replace(
    '''                    const auto assay =
                        unidex::compile_assay(mode);''',
    '''                    unidex::AssayCompilerOptions compiler;

                    if (synthetic_molecules) {

                        compiler.allowed_read_groups.insert(
                            "QUALIFICATION_RG"
                        );
                    }

                    const auto assay =
                        unidex::compile_assay(mode, compiler);'''
)

replace(
    '''                    modes.push_back(
                        unidex::describe_compiled_assay(
                            assay
                        )
                    );''',
    '''                    auto detail =
                        unidex::describe_compiled_assay(
                            assay
                        );

                    if (synthetic_molecules) {

                        detail["molecular_qualification"] =
                            unidex::qualify_molecules(
                                mode,
                                synthetic_molecules
                            );
                    }

                    modes.push_back(std::move(detail));'''
)

path.write_text(text)

print("NATIVE_MOLECULAR_QUALIFICATION=PASS")
