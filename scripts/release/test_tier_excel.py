#!/usr/bin/env python3
"""Native CLI acceptance tests for role-specific Excel grids (no sequencing input)."""
import argparse
import copy
import json
import subprocess
import tempfile
from pathlib import Path
from openpyxl import load_workbook


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--unidex',default='unidex')
    p.add_argument('--output-dir',type=Path,required=True)
    a=p.parse_args(); a.output_dir.mkdir(parents=True,exist_ok=True)
    root=Path(tempfile.mkdtemp(prefix='tier_excel_',dir=a.output_dir.resolve()))
    def cli(*args, fail=False):
        proc=subprocess.run([a.unidex,*map(str,args)],capture_output=True,text=True)
        if fail:
            assert proc.returncode!=0, ('unexpected success',args)
            return proc.stderr+proc.stdout
        if proc.returncode: raise RuntimeError(f'{args}\n{proc.stderr}\n{proc.stdout}')
        return proc.stdout
    def metadata(w):
        return json.loads(''.join(r[0] for r in w['_UniDex'].iter_rows(values_only=True) if r[0]))
    def run_name(w,m,name):
        for sheet,row,path,kind in m['fields']:
            if path==['run']: w[sheet].cell(row,2,name)
    def clean(doc): return {k:v for k,v in doc.items() if not k.startswith('_comment')}
    def json_file(path,doc): path.write_text(json.dumps(doc,indent=2)); return path
    def convert(book,label):
        dest=root/(label+'.json');cli('--convert-config',book,'--output',dest)
        return dest,json.loads(dest.read_text())
    def reverse(source,doc,label):
        book=root/(label+'.xlsx');cli('--convert-config',source,'--output',book)
        back,actual=convert(book,label+'_back')
        assert clean(actual)==clean(doc),(actual,doc)
        return book
    # Official mode: choose one plate for each role, then independently label
    # two sequence roles. Use the same sample name on both tiers.
    mode='sciMETv3_Illumina'; book=root/'illumina.xlsx'
    cli('--generate-config',mode,'--output',book)
    w=load_workbook(book);m=metadata(w);run_name(w,m,'tier_excel_illumina')
    roles=m['annotation_roles']; assert set(roles)==set(m['roles'])
    samples=w['Sample Assignment']; bs=w['Barcode Selection']
    assert not any(bs[c].comment for b in m['blocks'] for _,c in b['cells'])
    assert w['Run Setup']['E3'].comment is not None
    assert m['tier_grid'] and w['_TierLists'].sheet_state=='veryHidden'
    assert not samples['A5'].protection.locked and not samples['B5'].protection.locked
    assert not w['Advanced Sample Rules']['B5'].protection.locked
    assert 'UD_TierRoles' in w.defined_names
    blocks=[]
    for role in roles:
        b=next(b for b in m['blocks'] if b['role']==role and len(b['cells'])>=2)
        blocks.append(b); bs[b['choice']]='Subset'
        for _,c in b['cells'][:2]: bs[c]='All'
    expected={}
    for r,b in enumerate(blocks[:2],5):
        role=b['role']; samples.cell(r,1,role);samples.cell(r,2,'Shared')
        ident,c=b['cells'][0];bs[c]='Shared'
        expected[role]={'Shared':[f"{b['name']}[{ident}]"]}
        dvs=[dv for dv in bs.data_validations.dataValidation if c in dv]
        assert len(dvs)==1 and dvs[0].formula1==f'UD_Tier_{roles.index(role)}'
        assert 'Yes' not in dvs[0].formula1 and 'No' not in dvs[0].formula1
    for sheet,row,path,kind in m['fields']:
        if path==['output','partition_by']: w[sheet].cell(row,2,'Custom')
    custom=m['partition_dropdown'];w[custom['custom_sheet']][custom['custom_cell']]=json.dumps(['sample.'+b['role'] for b in blocks[:2]])
    controls=m['read_annotation_controls'];setup=w['Run Setup'];setup[controls['policy']]='Custom'
    assert len(controls['slots'])==len(roles)
    order=['sample.'+blocks[1]['role'],'sample.'+blocks[0]['role']]
    for coord,value in zip(controls['slots'],order):
        setup[coord]=value
        assert any(coord in dv and dv.formula1=='UD_OutputAnnotationRoles' for dv in setup.data_validations.dataValidation)
    setup[controls['separator']]='|'
    tags=w['Alignment Tags']; tags['A5']='bs';tags['B5']=order[0];tags['A6']='lc';tags['B6']=order[1]
    w.save(book);w.close();cli('--run-config',book,'--validate')
    source,doc=convert(book,'illumina_converted');assert doc['annotations']=={'enabled':True,'tiers':expected}
    assert doc['read_names']=={'annotation_order':order,'annotation_separator':'|'}
    assert doc['output']['alignment_tags']=={'bs':{'source':order[0]},'lc':{'source':order[1]}}
    for b in blocks: assert doc['barcodes'][b['role']]['indexes']==[{'name':b['name'],'ids':[x[0] for x in b['cells'][:2]]}]
    rbook=reverse(source,doc,'illumina_reverse');w=load_workbook(rbook);assert metadata(w)['projected_annotations']==doc['annotations'];w.close()
    print('ROLE_SPECIFIC_DROPDOWNS_AND_MULTI_TIER_ROUNDTRIP=PASS',flush=True)
    # Reject invalid pasted labels, blanks and reserved names in converter, not just Excel validation.
    for label,edit in [('wrong_tier',lambda w: setattr(w['Barcode Selection'][blocks[0]['cells'][0][1]],'value','NotDefined')),
                       ('reserved',lambda w: setattr(w['Sample Assignment']['B5'],'value','All')),
                       ('formula',lambda w: setattr(w['Barcode Selection'][blocks[0]['cells'][0][1]],'value','="Shared"')),
                       ('exclude',lambda w: setattr(w['Barcode Selection'][blocks[0]['choice']],'value','Exclude'))]:
        w=load_workbook(book);edit(w);target=root/(label+'.xlsx');w.save(target);w.close();cli('--convert-config',target,'--output',root/(label+'.json'),fail=True)
    print('INVALID_WELL_ASSIGNMENTS_REJECTED=PASS',flush=True)
    for label,modify in [
        ('duplicate_suffix_role',lambda w: setattr(w['Run Setup'][controls['slots'][1]],'value',order[0])),
        ('duplicate_tag',lambda w: setattr(w['Alignment Tags']['A6'],'value','bs')),
        ('rg_tag',lambda w: setattr(w['Alignment Tags']['A5'],'value','RG')),
        ('bad_separator',lambda w: setattr(w['Run Setup'][controls['separator']],'value','::'))]:
        w=load_workbook(book);modify(w);target=root/(label+'.xlsx');w.save(target);w.close();cli('--convert-config',target,'--output',root/(label+'.json'),fail=True)
    print('ORDERED_READ_NAME_AND_ALIGNMENT_TAG_EXCEL_ROUNDTRIP=PASS',flush=True)
    print('INVALID_OUTPUT_ANNOTATION_CONTROLS_REJECTED=PASS',flush=True)

    # Official Ultima: labels on an automatic physical PCR population must
    # not force explicit library selection or override the read threshold.
    book=root/'ultima.xlsx';cli('--generate-config','sciMET_ultima_UG100','--output',book)
    w=load_workbook(book);m=metadata(w);run_name(w,m,'tier_excel_ultima');bs=w['Barcode Selection'];samples=w['Sample Assignment'];pcr=m['pcr_selection'];role=m['pcr_annotation_role']
    assert role in m['annotation_roles'];assert bs[pcr['choice']].value=='Automatic'
    assert not any(bs[c].comment for b in pcr['plates'] for _,c in b['cells'])
    for r,brole in enumerate(m['roles'],5):
        b=next(b for b in m['blocks'] if b['role']==brole and len(b['cells'])>=1)
        bs[b['choice']]='All'
    samples['A5']=role;samples['B5']='PCR_condition';plate=pcr['plates'][0];well,coord=plate['cells'][0];bs[coord]='PCR_condition';bs[pcr['threshold']]=2000000
    for sheet,row,path,kind in m['fields']:
        if path==['output','partition_by']: w[sheet].cell(row,2,'By sample.'+role)
    w.save(book);w.close();cli('--run-config',book,'--validate');source,doc=convert(book,'ultima_converted')
    assert doc['input']['ultima'].get('pcr_selection') is None
    assert doc['input']['ultima']['minimum_reads']==2000000
    assert doc['annotations']['tiers']=={role:{'PCR_condition':[f"{plate['registry']}[{well}]"]}}
    reverse(source,doc,'ultima_reverse')
    print('AUTOMATIC_PCR_ANNOTATIONS_AND_THRESHOLD_PRESERVED=PASS',flush=True)
    # Arbitrary role with 384 wells. Native column-range selectors project
    # onto the grid without changing the inherited full-plate population.
    def dna(n):return ''.join('ACGT'[(n>>(2*i))&3] for i in range(7,-1,-1))
    registry=root/'custom384.tsv';registry.write_text('id\tsequence\n'+''.join(f'{r}{c:02d}\t{dna(1000+i*24+c)}\n' for i,r in enumerate('ABCDEFGHIJKLMNOP') for c in range(1,25)))
    role='CaptureCustom'; mode='tier_excel_custom'
    mode_doc={'schema_version':1,'name':mode,'input':{'platform':'illumina','format':'fastq','layout':'single_end','required_streams':['R1']},'barcodes':{role:{'indexes':[str(registry)],'matching':{'distance_metric':'exact','max_distance':0}}},'adapters':{},'read_structure':{'R1':[{'type':'barcode','id':role,'length':8},{'type':'insert','id':'insert_R1','length':'remaining'}]},'output_reads':{'R1':{'components':['insert_R1']}},'read_names':{'style':'legacy','barcode_order':[role]},'output':{'format':'fastq','partition_by':[],'filename_template':'{run}.{partition}.{read}.{extension}'}}
    mode_file=json_file(root/(mode+'.json'),mode_doc)
    doc={'run':'tier_excel_custom_run','mode':mode,'mode_file':str(mode_file),'annotations':{'enabled':True,'tiers':{role:{'Column':[str(registry)+'[A01:P01]']}}},'output':{'partition_by':['sample.'+role]}}
    source=json_file(root/'custom_column.json',doc);cli('--run-config',source,'--validate')
    rbook=reverse(source,doc,'custom_column_reverse');w=load_workbook(rbook);m=metadata(w);b=m['blocks'][0];bs=w['Barcode Selection'];assert len(b['cells'])==384
    assert {ident for ident,c in b['cells'] if bs[c].value=='Column'}=={r+'01' for r in 'ABCDEFGHIJKLMNOP'}
    assert bs[b['choice']].value in ('',None);assert m['projected_annotations']==doc['annotations']
    # Edit a rectangular region beyond the original column; compact output
    # must retain every selected well and no additional wells.
    for ident,c in b['cells']:
        if ident in {r+f'{col:02d}' for r in 'ABCDEFGHIJKLMNOP' for col in (2,3)}: bs[c]='Column'
    changed=root/'custom_rectangle.xlsx';w.save(changed);w.close()
    _,compact=convert(changed,'custom_rectangle_converted')
    assert compact['annotations']['tiers']=={role:{'Column':[str(registry)+'[A01:P03]']}}
    print('NOTE_FREE_PLATES_AND_RECTANGULAR_JSON_COMPRESSION=PASS',flush=True)
    # Direct sequence selectors are retained in advanced settings, not discarded.
    direct=copy.deepcopy(doc);direct['annotations']['tiers'][role]={'Direct':['sequence:'+dna(1001)]}
    source=json_file(root/'custom_direct.json',direct);rbook=reverse(source,direct,'custom_direct_reverse');w=load_workbook(rbook);assert metadata(w)['projected_annotations'] is None;w.close()
    print('CUSTOM_ROLE_384_WELL_GRID_AND_ADVANCED_FALLBACK=PASS',flush=True)
    print('TIER_EXCEL_ACCEPTANCE=PASS',flush=True);print('Artifacts:',root)

if __name__=='__main__': main()
