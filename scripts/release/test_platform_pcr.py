"""Native CLI acceptance: platform-specific designers and generalized PCR inputs."""
import argparse
import copy
import csv
import json
import os
from pathlib import Path
import subprocess
import tempfile
from openpyxl import load_workbook

p=argparse.ArgumentParser(); p.add_argument('--output-dir',type=Path,required=True); p.add_argument('--unidex',default='unidex')
a=p.parse_args(); a.output_dir.mkdir(parents=True,exist_ok=True)
root=Path(tempfile.mkdtemp(prefix='platform_pcr_',dir=a.output_dir)).resolve()

def run(*args,fail=None):
    q=subprocess.run([a.unidex,*map(str,args)],cwd=root,capture_output=True,text=True)
    if fail is not None:
        assert q.returncode and fail.lower() in (q.stderr+q.stdout).lower(),(args,q.returncode,q.stderr,q.stdout)
        return
    if q.returncode: raise RuntimeError(str(args)+'\n'+q.stderr+q.stdout)
    return q.stdout

def save(path,doc): path.write_text(json.dumps(doc,indent=2)+'\n'); return path

def load(path): return json.loads(path.read_text())

def metadata(w): return json.loads(''.join(row[0] for row in w['_UniDex'].iter_rows(values_only=True) if row[0]))

def set_run(w,m):
    for sheet,row,path,kind in m['fields']:
        if path==['run']: w[sheet].cell(row,2,'platform_pcr_test')

def designer(platform,path):
    run('--export-mode','--platform',platform,'--output',path)
    w=load_workbook(path); s=w['Mode Designer']
    assert s['B6'].value.lower()==platform and s['B6'].protection.locked and s['B7'].protection.locked
    assert s.protection.sheet and not s['C13'].protection.locked
    assert ('Ultima PCR' in w.sheetnames)==(platform=='ultima')
    for row in (25,37,49):
        assert bool(s.row_dimensions[row].hidden)==(platform=='ultima')
        assert s[f'C{row}'].protection.locked==(platform=='ultima')
    return w

run('--export-mode','--output',root/'no_platform.xlsx',fail='platform')
run('--export-mode','sciMET_ultima_UG100','--platform','illumina','--output',root/'bad_platform.xlsx',fail='only for blank')
run('--export-mode','--platform','nanopore','--output',root/'unknown_platform.xlsx',fail='platform')
for platform in ('illumina','ultima'):
    w=designer(platform,root/(platform+'_blank.xlsx')); w.close()
print('BLANK_PLATFORM_SELECTION_AND_PROTECTION=PASS',flush=True)

# All eight combinations of optional Illumina reads. Each is natively compiled.
# R1 contains the primary barcode and a genomic insert; optional index reads
# are fixed discard streams, and R2 is an optional genomic insert.
for mask in range(8):
    w=load_workbook(root/'illumina_blank.xlsx'); s=w['Mode Designer']; name='illumina_streams_'+str(mask)
    for c,v in {'B5':name,'B8':'FASTQ','C13':'Barcode','D13':'BC','F13':'i7_TruLig_plate1','G13':'Exact','C14':'Insert','D14':'insert_R1','E14':'Remaining','F69':'insert_R1'}.items(): s[c]=v
    streams=['R1']
    for bit,stream,row in [(1,'I1',25),(2,'I2',37),(4,'R2',49)]:
        if not mask&bit: continue
        streams.append(stream)
        s[f'C{row}']='Insert' if stream=='R2' else 'Discard'; s[f'D{row}']='insert_R2' if stream=='R2' else 'discard_'+stream
        s[f'E{row}']='Remaining' if stream=='R2' else 10
        if stream=='R2': s['F70']='insert_R2'
    book=root/(name+'.xlsx'); w.save(book); w.close(); path=root/(name+'.json')
    run('--build-mode',book,'--output',path); doc=load(path)
    assert doc['input']['required_streams']==streams
    assert doc['input']['layout']==('paired_end' if mask&4 else 'single_end')
    run('--run-config',save(root/(name+'.run.json'),{'run':'platform_pcr_test','mode':name,'mode_file':str(path)}),'--compile-mode')
print('ILLUMINA_EIGHT_OPTIONAL_STREAM_COMBINATIONS=PASS',flush=True)

# Existing-mode export detects the platform, including explicit personal JSON.
for name,platform in [('sciMETv3_Illumina','illumina'),('sciMET_ultima_UG100','ultima')]:
    book=root/(name+'.xlsx'); run('--export-mode',name,'--output',book)
    w=load_workbook(book); s=w['Mode Designer']; assert s['B6'].value.lower()==platform
    assert s.row_dimensions[49].hidden==(platform=='ultima'); assert ('Ultima PCR' in w.sheetnames)==(platform=='ultima')
    w.close()
# Remove a populated R2 and its dependent references from an exported mode.
w=load_workbook(root/'sciMETv3_Illumina.xlsx'); s=w['Mode Designer']; s['B5']='converted_single'
for row in range(49,59):
    for col in 'CDEFGHIJK': s[f'{col}{row}']=None
for col in 'FGHIJ': s[f'{col}70']=None
s['F62']='index1,index2'
for row in range(5,45):
    if w['Component Options'].cell(row,1).value in ('index3','mosaic_end'):
        for col in 'ABCD': w['Component Options'][f'{col}{row}']=None
for row in range(5,25):
    if w['Alignment Tags'].cell(row,1).value=='bb':
        for col in 'ABCDE': w['Alignment Tags'][f'{col}{row}']=None
book=root/'converted_single.xlsx'; w.save(book); w.close(); single=root/'converted_single.json'
run('--build-mode',book,'--output',single)
assert load(single)['input']['required_streams']==['R1','I1','I2'] and load(single)['input']['layout']=='single_end'
# Re-export this explicit personal mode; add a new R2 insert without changing platform.
book=root/'single_export.xlsx'; run('--export-mode',single,'--output',book); w=load_workbook(book); s=w['Mode Designer']; s['B5']='converted_paired'; s['C49']='Insert'; s['D49']='insert_R2_new'; s['E49']='Remaining'; s['F70']='insert_R2_new'; w.save(book); w.close()
paired=root/'converted_paired.json'; run('--build-mode',book,'--output',paired); assert load(paired)['input']['required_streams']==['R1','I1','I2','R2'] and load(paired)['input']['layout']=='paired_end'
print('EXISTING_EXPORT_AND_LAYOUT_TRANSITIONS=PASS',flush=True)
# Extra streams from a different group must be ignored, not create empty groups.
fastq=root/'fastq'; fastq.mkdir()
for stream in ['R1','I1','I2']:
    (fastq/f'Undetermined_S0_L001_{stream}_001.fastq').write_text('@test\nACGT\n+\nIIII\n')
(fastq/'Undetermined_S0_L002_R2_001.fastq').write_text('@unused\nACGT\n+\nIIII\n')
conf=save(root/'single_discovery.json',{'run':'single_discovery','mode':single.stem,'mode_file':str(single),'input':{'directory':str(fastq)},'output':{'directory':str(root/'single_output')}})
report=json.loads(run('--run-config',conf,'--discover-input')); assert report['group_count']==1 and report['required_streams']==['R1','I1','I2']
assert any(x['reason']=='stream_not_required' for x in report['excluded_files'])
print('ILLUMINA_UNUSED_STREAM_DISCOVERY=PASS',flush=True)

# Ultima R2 cannot be enabled by unhiding and editing the cells.
w=load_workbook(root/'sciMET_ultima_UG100.xlsx'); s=w['Mode Designer']; s['B5']='invalid_ultima'; s.row_dimensions[49].hidden=False; s['C49']='Insert'; s['D49']='invalid_R2'; s['E49']='Remaining'; s['F70']='invalid_R2'; book=root/'invalid_ultima.xlsx'; w.save(book); w.close()
run('--build-mode',book,'--output',root/'invalid_ultima.json',fail='R1 only')
print('ULTIMA_UNSUPPORTED_STREAM_REJECTION=PASS',flush=True)

# Actual registry and a synthetic second set (no changes to the official registry).
registry=json.loads(run('--list-indexes','--json')); registry_dir=Path(registry['directory']); official=registry_dir/'pcr_ultima_plate1.tsv'
with official.open() as f: original=list(csv.DictReader(f,delimiter='\t'))
known=original[0]; occupied={r['sequence'] for r in original}; candidates=['AACCGGTTAACCGGTT','TTGGCCAATTGGCCAA','AGCTAGCTAGCTAGCT','CGATCGATCGATCGAT']; seq=[v for v in candidates if v not in occupied]; assert len(seq)>=3
ext=root/'pcr_ultima_test_external.tsv'; ext.write_text('id\tsequence\tultima_id\nA01\t'+seq[0]+'\tZ9001\nB02\t'+seq[1]+'\tZ9002\n')
w=load_workbook(root/'sciMET_ultima_UG100.xlsx'); w['Mode Designer']['B5']='multi_pcr'; pcr=w['Ultima PCR']; pcr['B5']='pcr_ultima_plate1, '+str(ext); pcr['B6']='Automatic'; pcr['B7']=1000000; pcr['B8']='ultima_id'
book=root/'multi_pcr.xlsx'; w.save(book); w.close(); mode=root/'multi_pcr.json'; run('--build-mode',book,'--output',mode)
mode_doc=load(mode); settings=mode_doc['input']['ultima']; assert settings['compatible_indexes']==['pcr_ultima_plate1',str(ext)] and settings['pcr_selection'] is None
assert str(ext) in mode_doc['_comment_mode_designer']['index_sha256']
run('--export-mode',mode,'--output',root/'multi_reexport.xlsx'); w=load_workbook(root/'multi_reexport.xlsx'); assert str(ext) in w['Ultima PCR']['B5'].value; w.close()
# Generate one workbook per mode, plate choices are independent, wells are set-qualified.
book=root/'multi_run.xlsx'; run('--generate-config',mode,'--output',book); w=load_workbook(book); m=metadata(w); set_run(w,m); s=w['Barcode Selection']; settings=m['pcr_selection']; assert len(settings['plates'])==2
first,second=settings['plates']; assert first['registry']=='pcr_ultima_plate1' and second['registry']==str(ext) and len(first['cells'])==96 and len(second['cells'])==2
s[settings['choice']]='Selected sets'; s[first['choice']]='Subset'; s[second['choice']]='All'
for well,coord in first['cells']:
    if well==known['id']: s[coord]='All'
w.save(book); w.close(); config=root/'multi_run.json'; run('--convert-config',book,'--output',config); result=load(config); explicit={'indexes':[{'name':'pcr_ultima_plate1','ids':[known['id']]},str(ext)]}
assert result['input']['ultima']['pcr_selection']==explicit
run('--run-config',book,'--validate'); reverse=root/'multi_reverse.xlsx'; back=root/'multi_reverse.json'; run('--convert-config',config,'--output',reverse); run('--convert-config',reverse,'--output',back)
expected=load(config); actual=load(back); expected.pop('_comment_excel',None); actual.pop('_comment_excel',None); assert expected==actual,(expected,actual)
print('MULTI_PCR_WORKBOOK_NATIVE_VALIDATION_AND_ROUNDTRIP=PASS',flush=True)
# Both sets support well subsets, including the same local well ID in two sets.
w=load_workbook(book); m=metadata(w); s=w['Barcode Selection']; settings=m['pcr_selection']; first,second=settings['plates']; s[second['choice']]='Subset'
for well,coord in second['cells']:
    if well=='A01': s[coord]='All'
subbook=root/'multi_subset.xlsx'; w.save(subbook); w.close(); subjson=root/'multi_subset.json'; run('--convert-config',subbook,'--output',subjson); assert load(subjson)['input']['ultima']['pcr_selection']['indexes'][1]=={'name':str(ext),'ids':['A01']}; run('--run-config',subbook,'--validate')
print('MULTI_PCR_SUBSET=PASS',flush=True)

# Discovery fixtures are intentionally dummy files: discovery opens/stat()s but
# does not decode them. No preflight or execution is performed on these files.
crams=root/'crams'; crams.mkdir()
for label,identifier,sequence,reads in [('known',known['ultima_id'],known['sequence'],2000000),('external','Z9001',seq[0],2000000),('unknown','Z9999',seq[2],2000000),('low','Z9002',seq[1],100)]:
    f=crams/f'test-{identifier}-{sequence}.cram'; f.write_bytes(b'DISCOVERY_TEST_ONLY'); f.with_suffix('.json').write_text(json.dumps({'total_reads':reads,'pf_reads':reads,'extra_information':{'barcode':identifier}}))
base={'run':'pcr_discovery_test','mode':mode.stem,'mode_file':str(mode),'input':{'directory':str(crams)},'output':{'directory':str(root/'pcr_output')}}
report=json.loads(run('--run-config',save(root/'auto.json',base),'--discover-input')); d=report['ultima_discovery']
assert d['selected_crams']==3 and d['automatically_annotated_crams']==3 and d['unannotated_crams']==1 and d['low_representation_crams']==1,d
assert any(row['observed_ultima_id']=='Z9999' and row['selected'] and row['annotation_status']=='unknown' for row in d['pcr_representation'])
selected=copy.deepcopy(base); selected['input']['ultima']={'pcr_selection':explicit}; report=json.loads(run('--run-config',save(root/'explicit.json',selected),'--discover-input')); d=report['ultima_discovery']; assert d['selected_crams']==3 and d['expected_pcr_wells']==3,d
print('PCR_NATIVE_AUTOMATIC_ANNOTATION_AND_EXPLICIT_THRESHOLD_OVERRIDE=PASS',flush=True)
# Outside compatible sets: rejected by validate and discovery, not silently filtered.
other=root/'outside.tsv'; other.write_text('id\tsequence\tultima_id\nA01\t'+seq[2]+'\tZ9999\n'); selected['input']['ultima']={'pcr_selection':{'indexes':[str(other)]}}; conf=save(root/'outside.json',selected); run('--run-config',conf,'--validate',fail='outside compatible'); run('--run-config',conf,'--discover-input',fail='outside compatible')
print('PCR_INCOMPATIBLE_EXPLICIT_SELECTION_REJECTION=PASS',flush=True)
# Fingerprint changes invalidate generated workbooks, not the native JSON mode.
ext.write_text(ext.read_text()+'C03\t'+seq[2]+'\tZ9003\n'); run('--run-config',book,'--validate',fail='Index set changed')
print('PCR_INDEX_FINGERPRINT=PASS',flush=True)
print('PLATFORM_AND_PCR_ACCEPTANCE=PASS',flush=True); print('Artifacts:',root)
