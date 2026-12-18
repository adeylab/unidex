"""Native acceptance tests for additive custom mode discovery."""
import argparse
import copy
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
from openpyxl import load_workbook

p = argparse.ArgumentParser()
p.add_argument("--output-dir", type=Path, required=True)
p.add_argument("--unidex", default="unidex")
a = p.parse_args()
a.output_dir.mkdir(parents=True, exist_ok=True)
root = Path(tempfile.mkdtemp(prefix="custom_modes_", dir=a.output_dir)).resolve()
env = os.environ.copy()
env.pop("UNIDEX_MODE_PATH", None)

def run(*args, environment=None, fail=None):
    r = subprocess.run([a.unidex, *map(str,args)], cwd=root,
                       env=environment or env, capture_output=True, text=True)
    if fail:
        assert r.returncode and fail.lower() in (r.stderr+r.stdout).lower(), (r.returncode,r.stderr,r.stdout)
        return
    if r.returncode:
        raise RuntimeError(r.stderr+r.stdout)
    return r.stdout

def save(path, doc):
    path.write_text(json.dumps(doc,indent=2)+"\n")
    return path

def load(path):
    return json.loads(path.read_text())

standard = "sciMETv3_Illumina"
base = json.loads(run("--mode-info",standard))
name = "custom_mode_acceptance"
one, two, configs = [root/x for x in ("one","two","configs")]
for d in (one,two,configs): d.mkdir()
custom = copy.deepcopy(base)
custom["name"]=name
mode_file=save(one/(name+".json"),custom)
other=copy.deepcopy(base); other["name"]="second_custom_mode"
save(two/(other["name"]+".json"),other)
personal=env.copy()
personal["UNIDEX_MODE_PATH"]=str(one)+":"+str(two)

names=json.loads(run("--list-modes","--json",environment=personal))["modes"]
assert {standard,name,other["name"]}<=set(names)
names=json.loads(run("--list-modes","--json","--modes-dir",one))["modes"]
assert {standard,name}<=set(names)
assert json.loads(run("--mode-info",name,environment=personal))["name"]==name
assert json.loads(run("--mode-info",mode_file))["name"]==name
print("ADDITIVE_DISCOVERY=PASS")

probe=save(configs/"relative.json",{"run":"mode_test","mode":name,"mode_file":"../one/"+mode_file.name})
resolved=json.loads(run("--run-config",probe,"--resolve-config"))
assert Path(resolved["modes"][0]["mode_source"])==mode_file
run("--run-config",probe,"--compile-mode")
print("EXPLICIT_RELATIVE_MODE_AND_COMPILATION=PASS")

mixed=save(configs/"mixed.json",{"run":"mode_test","modes":[
    {"name":standard},{"name":name,"mode_file":"../one/"+mode_file.name}]})
resolved=json.loads(run("--run-config",mixed,"--resolve-config"))
assert [x["name"] for x in resolved["modes"]]==[standard,name]
run("--run-config",mixed,"--validate")
print("MIXED_NATIVE_MODE_SELECTION=PASS")

book=root/"custom.xlsx"
run("--generate-config",name,"--output",book,environment=personal)
wb=load_workbook(book)
meta=json.loads("".join(row[0] for row in wb["_UniDex"].iter_rows(values_only=True) if row[0]))
assert Path(meta["mode_file"])==mode_file
for sheet,row,path,kind in meta["fields"]:
    if path==["run"]: wb[sheet].cell(row,2,"mode_test")
wb.save(book); wb.close()
run("--run-config",book,"--validate")  # no search environment
converted=root/"custom.json"
run("--convert-config",book,"--output",converted)
assert Path(load(converted)["mode_file"])==mode_file
reverse=root/"reverse.xlsx"
run("--convert-config",probe,"--output",reverse)
back=root/"reverse.json"
run("--convert-config",reverse,"--output",back)
assert Path(load(back)["mode_file"])==mode_file
print("CUSTOM_WORKBOOK_PORTABILITY_AND_RELATIVE_JSON=PASS")

std_run=save(configs/"standard.json",{"run":"mode_test","mode":standard})
merged=json.loads(run("--run-config",book,std_run,"--show-config"))
assert [m["name"] for m in merged["modes"]]==[name,standard]
assert Path(merged["modes"][0]["mode_source"])==mode_file
print("MIXED_XLSX_JSON_AGGREGATION=PASS")

# Official mode names take precedence over custom copies; explicit paths still win.
shadow=copy.deepcopy(base); shadow["description"]="custom shadow"
shadow_file=save(one/(standard+".json"),shadow)
assert json.loads(run("--mode-info",standard,environment=personal))==base
assert json.loads(run("--mode-info",standard,"--modes-dir",one))==base
assert json.loads(run("--mode-info",shadow_file,environment=personal))==shadow
assert json.loads(run("--list-modes","--json",environment=personal))["modes"].count(standard)==1
shadow_book=root/"shadow.xlsx"
run("--generate-config",shadow_file,"--output",shadow_book,environment=personal)
w=load_workbook(shadow_book)
m=json.loads("".join(row[0] for row in w["_UniDex"].iter_rows(values_only=True) if row[0]))
assert Path(m["mode_file"])==shadow_file
w.close()
print("OFFICIAL_MODE_PRECEDENCE=PASS")

# Duplicate custom mode name: exact path remains usable, discovery by name rejects.
duplicate=save(two/mode_file.name,custom)
run("--mode-info",name,environment=personal,fail="Ambiguous mode")
run("--list-modes",environment=personal,fail="Ambiguous mode")
run("--run-config",probe,"--validate",environment=personal)
run("--run-config",book,"--validate",environment=personal)
conflict=save(configs/"conflict.json",{"run":"mode_test","mode":name,
                                    "mode_file":str(duplicate),"sample_id":"B"})
run("--run-config",book,conflict,"--show-config",fail="aggregation failed")
print("DUPLICATE_NAME_AND_SOURCE_CONFLICT=PASS")

# A workbook must not silently switch to changed mode content.
modified=copy.deepcopy(custom); modified["description"]="changed for test"
save(mode_file,modified)
run("--run-config",book,"--validate",fail="aggregation failed")
save(mode_file,custom)
print("WORKBOOK_MODE_FINGERPRINT=PASS")

# External absolute index paths remain compatible with custom modes.
registry=json.loads(run("--list-indexes","--json"))
external=root/"external_index.tsv"
shutil.copyfile(Path(registry["directory"])/"i7_TruLig_plate1.tsv",external)
external_mode=copy.deepcopy(custom); external_mode["name"]="external_index_assay"
external_mode["barcodes"]["index1"]["indexes"]=[str(external)]
external_mode["barcodes"]["index1"]["compatible_indexes"]=[str(external)]
external_file=save(one/"external_index_assay.json",external_mode)
external_run=save(configs/"external.json",{"run":"mode_test","mode":"external_index_assay","mode_file":str(external_file)})
run("--run-config",external_run,"--compile-mode")
run("--generate-config",external_file,"--output",root/"external.xlsx")
print("EXTERNAL_INDEX_FILE=PASS")
print("CUSTOM_MODE_ACCEPTANCE=PASS")
print("Artifacts:",root)
