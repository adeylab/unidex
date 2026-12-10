from pathlib import Path

path = Path("src/assay_compiler.cpp")
text = path.read_text()


def replace(old, new):

    global text

    assert text.count(old) == 1, old

    text = text.replace(old, new, 1)


replace(
    '''            } else if (type == "insert") {

                supported.insert("end");
            }''',

    '''            } else if (type == "insert") {

                supported.insert("end");

                supported.insert("length");
            }'''
)


replace(
    '''            } else if (type == "insert") {

                entry.type =
                    ReadComponentType::Insert;''',

    '''            } else if (type == "insert") {

                require(
                    !component.contains("length")
                    || component.at("length") == "remaining",

                    "Executable insert length must be remaining"
                );

                entry.type =
                    ReadComponentType::Insert;'''
)

path.write_text(text)

print("INSERT_LENGTH_COMPATIBILITY=PASS")
