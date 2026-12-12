from pathlib import Path

path = Path("scripts/generate_schemas.py")
text = path.read_text()

old = '''define("barcode", obj({
    "source": ref("barcode_source"),
    "indexes": array('''

new = '''define("barcode", obj({
    "source": ref("barcode_source"),

    "compatible_indexes": array(
        ref("index_selection"),
        unique=True
    ),

    "indexes": array('''

if '"compatible_indexes": array(' in text:

    print("QUALIFICATION_SCHEMA=ALREADY_APPLIED")

else:

    assert text.count(old) == 1

    path.write_text(text.replace(old, new, 1))

    print("QUALIFICATION_SCHEMA=PASS")
