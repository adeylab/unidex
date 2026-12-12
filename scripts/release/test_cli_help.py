"""Test the public CLI help independently of sequencing inputs."""
import argparse
import subprocess
p=argparse.ArgumentParser(); p.add_argument('--unidex',default='unidex'); a=p.parse_args()
def run(*args,ok=True):
    r=subprocess.run([a.unidex,*args],capture_output=True,text=True)
    assert (r.returncode==0)==ok,(args,r.returncode,r.stdout,r.stderr)
    return r.stdout+r.stderr
main=run('--help')
assert main==run('-h')==run()
for heading in ['RUN CONFIGURATION & DEMULTIPLEXING','ASSAY DESIGN & QUALIFICATION','MODE & INDEX MANAGEMENT','SEQUENCING DATA INSPECTION','GENERAL INFORMATION']:
    assert heading in main
assert '--generate-mode-designer' not in main and 'Excludes:' not in main
pages={
'--export-mode':['[MODE]','--output','--index-dir','--platform'],
'--build-mode':['FILE.xlsx','--output'],
'--generate-config':['MODE','--output'],
'--convert-config':['FILE','--output'],
'--run-config':['--execute','--validate','--compile-mode','--synthetic-molecules','--preflight-workers','--combined-run-name','--threads','--index-dir'],
'--qualify-mode':['--qualification-output','--qualification-samples'],
'--list-modes':['--json','--modes-dir'],
'--mode-info':['--global-config'],
'--list-indexes':['--json','--index-dir'],
'--index-info':['--index-ids','--index-dir'],
'--inspect-alignment':['--inspect-records','--inspect-threads','--inspect-reference'],
'--inspect-fastq':['--fastq-records','STREAM=FILE'],
'--version':['VERSION'], '--build-info':['BUILD INFO']}
for cmd,terms in pages.items():
    assert cmd in main
    help=run(cmd,'--help')
    assert help!=main and help==run('--help',cmd) and 'Excludes:' not in help
    for term in terms: assert term in help,(cmd,term)
run('--export-mode','--build-mode','--help',ok=False)
run('--generate-mode-designer',ok=False)
run('--build-mode',ok=False)
run('--run-config','missing.json','--execute','--validate',ok=False)
print('GROUPED_OVERVIEW_AND_14_COMMAND_HELP_PAGES=PASS')
print('CLI_VALIDATION_RETAINED=PASS')
