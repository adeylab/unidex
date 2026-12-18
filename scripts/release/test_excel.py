"""Run a small native CLI acceptance test against the installed UniDex checkout."""
import argparse,hashlib,json,subprocess,tempfile
from pathlib import Path
from openpyxl import load_workbook
p=argparse.ArgumentParser(); p.add_argument('--unidex',default='unidex'); p.add_argument('--output-dir',type=Path,required=True); p.add_argument('--fixture-root',type=Path); a=p.parse_args(); a.output_dir.mkdir(parents=True,exist_ok=True)
root=Path(tempfile.mkdtemp(prefix='excel_acceptance_',dir=a.output_dir)); command=[a.unidex]
def run(*args):
    p=subprocess.run([*command,*map(str,args)],capture_output=True,text=True)
    if p.returncode: raise RuntimeError(p.stderr+'\n'+p.stdout)
    return p.stdout

def metadata(wb): return json.loads(''.join(row[0] for row in wb['_UniDex'].iter_rows(values_only=True) if row[0]))
for mode,sets in [('sciMETv3_Illumina',{'index1':'i7_TruLig_plate1','index2':'i5_Nex_plate1','index3':'tn5_s3_plateA'}),('sciMET_ultima_UG100',{'LIG':'i7_TruLig_plate1','TN5':'tn5_scale_plate1'})]:
    workbook=root/(mode+'.xlsx'); run('--generate-config',mode,'--output',workbook)
    wb=load_workbook(workbook); meta=metadata(wb)
    assert set(meta['roles'])==set(sets)
    for sheet,row,path,kind in meta['fields']:
        if path==['run']: wb[sheet].cell(row,2,'excel_acceptance')
    selected={}
    for b in meta['blocks']:
        if sets.get(b['role'])!=b['name']: continue
        ws=wb['Barcode Selection']
        if b['role']==next(iter(sets)) and len(b['cells'])>=2:
            ws[b['choice']]='Subset'; selected[b['role']]={'indexes':[{'name':b['name'],'ids':[x[0] for x in b['cells'][:2]]}]}
            for ident,coord in b['cells'][:2]: ws[coord]='All'
        else:
            ws[b['choice']]='All'; selected[b['role']]={'indexes':[b['name']]}
    assert set(selected)==set(sets); wb.save(workbook); wb.close()
    run('--run-config',workbook,'--validate')
    config=root/(mode+'.json'); run('--convert-config',workbook,'--output',config); data=json.loads(config.read_text()); assert data['run']=='excel_acceptance'; assert data['barcodes']==selected,(data['barcodes'],selected)
    reverse=root/(mode+'.reverse.xlsx'); run('--convert-config',config,'--output',reverse)
    back=root/(mode+'.reverse.json'); run('--convert-config',reverse,'--output',back)
    actual=json.loads(back.read_text()); data.pop('_comment_excel',None); actual.pop('_comment_excel',None); assert actual==data,(actual,data)
    # Structured sample rules on the real registry. No sequencing input is accessed.
    wb=load_workbook(workbook); meta=metadata(wb); first=next(iter(sets)); block=next(b for b in meta['blocks'] if b['role']==first and b['name']==sets[first]); col=meta['roles'].index(first)+2
    if len(block['cells'])>=2:
        for row,(ident,coord) in enumerate(block['cells'][:2],5):
            wb['Advanced Sample Rules'].cell(row,1,'Sample_'+str(row)); wb['Advanced Sample Rules'].cell(row,col,block['name']+'['+ident+']')
        samplebook=root/(mode+'.samples.xlsx'); wb.save(samplebook); run('--run-config',samplebook,'--validate')
        samplejson=root/(mode+'.samples.json'); run('--convert-config',samplebook,'--output',samplejson); samples=json.loads(samplejson.read_text()); assert len(samples['annotations']['rules'])==2
    wb.close(); print(mode+': GENERATION / DIRECT VALIDATION / CONVERSION / ROUND TRIP / SAMPLE RULES PASS')
if a.fixture_root:
    fixture=a.fixture_root.resolve(); modes=fixture/'modes'
    # Existing known-truth fixture: direct XLSX execution and exact workbook archive.
    source=fixture/'configs/sample_rules.json'; data=json.loads(source.read_text())
    out=root/'fixture_xlsx_output'; data.setdefault('output',{})['directory']=str(out)
    data['dashboard']={'enabled':False}; data['slack']={'enabled':False}
    config=root/'fixture.json'; config.write_text(json.dumps(data,indent=2))
    book=root/'fixture.xlsx'; run('--convert-config',config,'--modes-dir',modes,'--output',book)
    run('--run-config',book,'--modes-dir',modes,'--validate')
    run('--run-config',book,'--modes-dir',modes,'--execute')
    qc=json.loads((out/'_unidex_qc.json').read_text()); counts=qc['modes']['independent_inline_assay']['sample_statistics']['sample_counts']
    assert counts=={'Sample_A':36,'Sample_B':36,'unassigned':219},counts
    archived=out/'_unidex_run_config.xlsx'; assert archived.read_bytes()==book.read_bytes()
    assert (out/'_unidex_run_config.json').is_file() and (out/'_unidex_resolved_config.json').is_file()
    print('DIRECT_XLSX_EXECUTION_AND_PROVENANCE=PASS')
    # Mixed formats, same-mode sample aggregation through the existing native path.
    paths=[]; out=root/'fixture_mixed_output'
    for name in ('sample_A','sample_B'):
        data=json.loads((fixture/'configs/aggregation'/f'{name}.json').read_text()); data.setdefault('output',{})['directory']=str(out); data['dashboard']={'enabled':False}; data['slack']={'enabled':False}
        target=root/f'{name}.json'; target.write_text(json.dumps(data,indent=2)); paths.append(target)
    first=root/'sample_A.xlsx'; run('--convert-config',paths[0],'--modes-dir',modes,'--output',first)
    run('--run-config',first,paths[1],'--modes-dir',modes,'--execute')
    qc=json.loads((out/'_unidex_qc.json').read_text()); counts=qc['modes']['independent_inline_assay']['sample_statistics']['sample_counts']
    expected=json.loads((fixture/'configs/aggregation/truth.json').read_text()); assert counts==expected,(counts,expected)
    assert (out/'_unidex_run_config.xlsx').read_bytes()==first.read_bytes()
    print('MIXED_JSON_XLSX_AGGREGATION=PASS')
print('EXCEL_CONFIG_ACCEPTANCE=PASS')
print('Acceptance artifacts:',root)
