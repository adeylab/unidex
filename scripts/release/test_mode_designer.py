"""Cluster acceptance tests for the native Mode Designer CLI."""
import argparse
import copy
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
from openpyxl import load_workbook

p=argparse.ArgumentParser()
p.add_argument('--output-dir',type=Path,required=True)
p.add_argument('--unidex',default='unidex')
a=p.parse_args(); a.output_dir.mkdir(parents=True,exist_ok=True)
root=Path(tempfile.mkdtemp(prefix='designer_',dir=a.output_dir)).resolve()
env=os.environ.copy(); env.pop('UNIDEX_MODE_PATH',None)
def run(*args,fail=None):
    r=subprocess.run([a.unidex,*map(str,args)],cwd=root,env=env,capture_output=True,text=True)
    if fail is not None:
        assert r.returncode and fail.lower() in (r.stdout+r.stderr).lower(),(args,r.returncode,r.stdout,r.stderr)
        return
    if r.returncode: raise RuntimeError(str(args)+'\n'+r.stdout+r.stderr)
    return r.stdout

def load(path): return json.loads(path.read_text())
def clean(doc):
    if isinstance(doc,dict): return {k:clean(v) for k,v in doc.items() if not k.startswith('_comment')}
    if isinstance(doc,list): return [clean(v) for v in doc]
    return doc

def save(path,doc): path.write_text(json.dumps(doc,indent=2)+'\n'); return path

def compile_check(mode_file,synthetic=False):
    config=save(root/'probe.json',{'run':'designer_test','mode':mode_file.stem,'mode_file':str(mode_file)})
    args=['--run-config',config,'--compile-mode']
    if synthetic: args+=['--synthetic-molecules','8']
    result=json.loads(run(*args)); assert result['passed']; return result

blank=root/'blank.xlsx'; run('--export-mode','--platform','illumina','--output',blank)
w=load_workbook(blank); s=w['Mode Designer']; assert len([r for r in range(13,59) if s.cell(r,1).value in ('R1','R2','I1','I2') and isinstance(s.cell(r,2).value,int)])==40
assert {'Mode Designer','Component Options','Alignment Tags','_Designer'}<=set(w.sheetnames)
assert w['_Designer'].sheet_state=='veryHidden'; assert s['C13'].border.left.style=='thin'
assert any('AA$' in str(d.formula1) for d in s.data_validations.dataValidation)
w.close(); print('BLANK_DESIGNER_AND_INDEX_CHOICES=PASS')

for name in ('sciMETv3_Illumina','sciMET_ultima_UG100','s3'):
    original=json.loads(run('--mode-info',name))
    book=root/(name+'.xlsx'); run('--export-mode',name,'--output',book)
    folder=root/'roundtrip'; folder.mkdir(exist_ok=True); mode=folder/(name+'.json')
    run('--build-mode',book,'--output',mode)
    rebuilt=load(mode); assert clean(rebuilt)==clean(original),(name,clean(rebuilt),clean(original))
    compile_check(mode,synthetic=name=='sciMET_ultima_UG100')
    # Change a single visible trim setting and mode name; preserve all other settings.
    w=load_workbook(book); s=w['Mode Designer']; s['B5']=name+'_variant'; old=s['G69'].value or 0; s['G69']=old+1
    variant_book=root/(name+'_variant.xlsx'); w.save(variant_book); w.close()
    variant=folder/(name+'_variant.json'); run('--build-mode',variant_book,'--output',variant)
    expected=copy.deepcopy(original); expected['name']=variant.stem; expected.setdefault('trimming',{}).setdefault('R1',{})['trim_5prime']=old+1
    assert clean(load(variant))==clean(expected),(name,'unexpected changes in targeted edit')
    print(name+': EXPORT / ROUND TRIP / TARGETED EDIT / COMPILE PASS')

# Primary user workflow: export an installed mode and modify the architecture.
book=root/'sciMETv3_Illumina.xlsx'
w=load_workbook(book); s=w['Mode Designer']; options=w['Component Options']
s['B5']='modified_assay'
# R2: index3, new adapter, new fixed discard, genomic insert.
assert s['D49'].value=='index3' and s['D50'].value=='insert_R2'
assert s['D51'].value is None
assert s['G70'].value == 20

s['F49']='tn5_scale_plate2'

# Move the existing insert to make room for a new adapter and spacer.
for col in 'CDEFGHIJK':
    s[f'{col}52']=s[f'{col}50'].value
    s[f'{col}50']=None

s['C50']='Adapter'; s['D50']='new_adapter'
s['F50']='ACGTGTCAGTACGATCGTA'
s['G50']='Exact'; s['H50']=0; s['K50']='Required'

s['C51']='Discard'; s['D51']='spacer'; s['E51']=3

# The new adapter and spacer replace the original fixed trim.
s['G70']=0

for row in range(5,45):
    if options.cell(row,1).value=='index3': options.cell(row,3,'tn5_scale_plate2')
modified_book=root/'modified.xlsx'; w.save(modified_book); w.close()
personal=root/'personal_modes'; personal.mkdir()
modified=personal/'modified_assay.json'
run('--build-mode',modified_book,'--output',modified)
doc=load(modified)
assert doc['name']=='modified_assay'
assert 'mosaic_end' not in doc['adapters']
assert doc['adapters']['new_adapter']['sequences']==['ACGTGTCAGTACGATCGTA']
assert doc['barcodes']['index3']['indexes']==['tn5_scale_plate2']
assert doc['barcodes']['index3']['compatible_indexes']==['tn5_scale_plate2']
assert [c['id'] for c in doc['read_structure']['R2']]==['index3','new_adapter','spacer','insert_R2']
assert doc['read_structure']['R2'][2]['length']==3
save(root/'modified_synthetic_compilation.json',compile_check(modified,True))
env['UNIDEX_MODE_PATH']=str(personal)
assert 'modified_assay' in json.loads(run('--list-modes','--json'))['modes']
assert clean(json.loads(run('--mode-info','modified_assay')))==clean(doc)
run('--export-mode',modified,'--output',root/'modified_reexport.xlsx')
run('--generate-config','modified_assay','--output',root/'modified_run.xlsx')
w=load_workbook(root/'modified_run.xlsx')
meta=json.loads(''.join(row[0] for row in w['_UniDex'].iter_rows(values_only=True) if row[0]))
assert Path(meta['mode_file'])==modified
for sheet,row,path,kind in meta['fields']:
    if path==['run']: w[sheet].cell(row,2,'modified_run')
w.save(root/'modified_run.xlsx'); w.close()
env.pop('UNIDEX_MODE_PATH')
run('--run-config',root/'modified_run.xlsx','--validate')
print('EXPORT_MODIFY_BUILD_DISCOVER_RUN_WORKBOOK=PASS')

# Novel single-end mode with both registered and external barcode sources.
idx=json.loads(run('--list-indexes','--json')); external=root/'external.tsv'
shutil.copyfile(Path(idx['directory'])/'i7_TruLig_plate1.tsv',external)
w=load_workbook(blank); s=w['Mode Designer']
for cell,value in {
 'B5':'designer_novel','B6':'Illumina','B7':'Single-end','B8':'FASTQ',
 'C13':'Barcode','D13':'BC1','E13':'Auto','F13':'./external.tsv','G13':'Exact',
 'C14':'Discard','D14':'spacer','E14':3,
 'C15':'Barcode','D15':'BC2','E15':'Auto','F15':'tn5_scale_plate1','G15':'Exact',
 'C16':'Adapter','D16':'ME','F16':'AGATGTGTATAAGAGACAG','G16':'Exact',
 'C17':'Insert','D17':'insert_R1','E17':'Remaining','F69':'insert_R1','I69':20,
 'F62':'BC1,BC2'}.items(): s[cell]=value
options=w['Component Options']; options['A5']='ME'; options['B5']=19
new_book=root/'novel.xlsx'; w.save(new_book); w.close()
new_mode=root/'custom'/'designer_novel.json'; run('--build-mode',new_book,'--output',new_mode)
doc=load(new_mode); assert doc['barcodes']['BC1']['indexes']==[str(external)]; assert doc['barcodes']['BC2']['indexes']==['tn5_scale_plate1']; assert doc['adapters']['ME']['matching']['minimum_overlap']==19
report=compile_check(new_mode,True); save(root/'novel_synthetic_compilation.json',report)
run('--generate-config',new_mode,'--output',root/'novel_run.xlsx')
w=load_workbook(root/'novel_run.xlsx'); meta=json.loads(''.join(row[0] for row in w['_UniDex'].iter_rows(values_only=True) if row[0])); assert Path(meta['mode_file'])==new_mode
for sheet,row,path,kind in meta['fields']:
    if path==['run']: w[sheet].cell(row,2,'designer_novel_run')
w.save(root/'novel_run.xlsx'); w.close(); run('--run-config',root/'novel_run.xlsx','--validate')
print('NOVEL_ASSAY_EXTERNAL_INDEX_NATIVE_COMPILE_RUN_WORKBOOK=PASS')

w=load_workbook(new_book); w['Mode Designer']['F13']='./nonexistent.tsv'; w['Mode Designer']['B5']='invalid_design'; invalid=root/'invalid.xlsx'; w.save(invalid); w.close()
invalid_mode=root/'invalid_design.json'; run('--build-mode',invalid,'--output',invalid_mode,fail='F13'); assert not invalid_mode.exists()
w=load_workbook(new_book); w['Mode Designer']['B5']='bad_output'; w['Mode Designer']['F69']='insert_R1,BC1'; invalid=root/'invalid_output.xlsx'; w.save(invalid); w.close()
run('--build-mode',invalid,'--output',root/'bad_output.json',fail='F69'); assert not (root/'bad_output.json').exists()
print('INVALID_DESIGN_REJECTION=PASS')
print('MODE_DESIGNER_ACCEPTANCE=PASS')
print('Artifacts:',root)
