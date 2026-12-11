"""Macro-free UniDex workbook interface. JSON remains the execution contract."""
from __future__ import annotations
import argparse, copy, hashlib, io, json, os, re, subprocess, tempfile
from pathlib import Path
from itertools import product

FORMAT = 1
SHEETS = ('Run Setup','Barcode Selection','Sample Assignment','Assay Settings','Advanced Settings','Index Reference')
ROUTINE = [
    ('run',), ('paths','input'), ('input','directory'),
    ('paths','output'), ('output','directory'), ('sample_id',),
    ('input','manifest'), ('output','format'), ('output','partition_by'),
    ('processing','threads'), ('dashboard','enabled'), ('slack','enabled')
]

ASSAY = {'barcodes','adapters','read_structure','assignment','output_reads','trimming','read_names','barcode_defaults','adapter_defaults','trimming_defaults'}
MISSING = object()

def digest(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def invoke(command,*args):
    p=subprocess.run([*command,*map(str,args)],capture_output=True,text=True)
    if p.returncode: raise ValueError(p.stderr.strip() or p.stdout.strip())
    return json.loads(p.stdout)
def get(obj,path,default=MISSING):
    for k in path:
        if not isinstance(obj,dict) or k not in obj: return default
        obj=obj[k]
    return obj
def put(obj,path,value):
    for k in path[:-1]:
        if k not in obj: obj[k]={}
        if not isinstance(obj[k],dict): raise ValueError('Conflicting configuration paths: '+str(path))
        obj=obj[k]
    if path[-1] in obj: raise ValueError('Duplicate override: '+str(path))
    obj[path[-1]]=value

def text(v,kind=None):
    if v is MISSING: return None
    if kind=='json' and v is not None: return json.dumps(v,ensure_ascii=False,separators=(',',':'))
    if isinstance(v,str): return ('@text:'+v) if v.startswith('@') else (v if v else '@empty')
    if v is None: return '@null'
    if isinstance(v,bool): return 'TRUE' if v else 'FALSE'
    if isinstance(v,(dict,list)): return json.dumps(v,ensure_ascii=False,separators=(',',':'))
    return v

def inherited_text(value, kind=None):
    if value is MISSING:
        return "Not configured"
    if value is None:
        return "null"
    if isinstance(value, str):
        return value if value else '"" (empty string)'
    return text(value, kind)


def decode(v,kind):
    if v is None or v=='': return MISSING
    if v=='@null': return None
    if kind=='string':
        if v=='@empty': return ''
        if isinstance(v,str) and v.startswith('@text:'): return v[6:]
        if not isinstance(v,str): raise ValueError('Expected text; enter as text, not a date or number')
        return v
    if kind=='boolean':
        if isinstance(v,bool): return v
        if str(v).upper() in ('TRUE','FALSE'): return str(v).upper()=='TRUE'
        raise ValueError('Expected TRUE or FALSE')
    if kind=='integer':
        if isinstance(v,bool): raise ValueError('Expected integer')
        n=int(v)
        if float(v)!=n: raise ValueError('Expected integer')
        return n
    if kind=='number':
        if isinstance(v,bool): raise ValueError('Expected number')
        n=float(v)
        if not __import__('math').isfinite(n): raise ValueError('Expected finite number')
        return n
    if kind=='json': return json.loads(str(v))
    raise ValueError('Unknown cell type '+kind)

def index_file(root,name):
    p=Path(name)
    if p.is_file() and (p.is_absolute() or p.suffix in ('.tsv','.txt')): return p.resolve()
    hits=[root/(name+e) for e in ('.tsv','.txt') if (root/(name+e)).is_file()]
    if len(hits)!=1: raise ValueError('Missing or ambiguous index set: '+name)
    return hits[0]
def index_rows(p):
    result=[]
    for line in p.read_text(encoding='utf-8-sig').splitlines():
        if not line.strip() or line.lstrip().startswith('#'): continue
        f=line.split()
        if f[0].lower() in ('id','barcode_id') and len(f)>1 and f[1].lower() in ('sequence','barcode'): continue
        if len(f)==1: ident,seq=None,f[0]
        elif len(f)>=2: ident,seq=f[:2]
        else: raise ValueError('Invalid index row: '+str(p))
        if not re.fullmatch('[ACGTNacgtn]+',seq): raise ValueError('Invalid sequence in '+str(p))
        result.append((ident,seq.upper()))
    if not result: raise ValueError('Empty index set: '+str(p))
    return result

def schema_nodes(root,defaults,explicit):
    schema=json.loads((root/'schemas/run.schema.json').read_text())
    defs=json.loads((root/'schemas/common.schema.json').read_text())['$defs']
    def deref(s):
        while '$ref' in s: s=defs[s['$ref'].rsplit('/',1)[-1]]
        if 'anyOf' in s:
            variants=[x for x in s['anyOf'] if x.get('type')!='null']
            if len(variants)==1: return deref(variants[0])
        return s
    def walk(path,s,d,e):
        s=deref(s); t=s.get('type')
        if t=='object' and e!={} and ('properties' in s or isinstance(d,dict) or isinstance(e,dict)) and not (e is not MISSING and not isinstance(e,dict)):
            props=s.get('properties',{}); keys=set(props)|set(d if isinstance(d,dict) else {})|set(e if isinstance(e,dict) else {})
            keys={k for k in keys if not k.startswith('_comment')}
            if keys:
                for k in sorted(keys):
                    subs=props.get(k)
                    if subs is None:
                        subs=next((x for pat,x in s.get('patternProperties',{}).items() if re.search(pat,k)),{})
                    yield from walk(path+(k,),subs,get(d,(k,)),get(e,(k,)))
                return
        enum=s.get('enum',[])
        kind=t if t in ('string','boolean','integer','number') else ('string' if enum and all(isinstance(x,str) for x in enum) else 'json')
        if not s and isinstance(d,str): kind='string'
        if not s and isinstance(e,str): kind='string'
        if kind!='json' and (isinstance(e,(list,dict)) or isinstance(d,(list,dict))): kind='json'
        yield path,kind,enum,d,e,s.get('description','')
    props=schema['properties']
    for key in sorted(set(props)|set(explicit)):
        if key in ('mode','modes','schema_version') or key.startswith('_comment'): continue
        yield from walk((key,),props.get(key,{}),get(defaults,(key,)),get(explicit,(key,)))

def context(command,mode):
    mode_doc=invoke(command,'--mode-info',mode)
    with tempfile.TemporaryDirectory() as td:
        p=Path(td)/'probe.json'; p.write_text(json.dumps({'run':'excel_template','mode':mode}))
        merged=invoke(command,'--run-config',p,'--show-config')
    root=Path(merged['installation_root']); cfg=merged['modes'][0]['configuration']; cfg['run']='excel_template'
    indexes=Path(cfg.get('paths',{}).get('indexes','indexes'))
    if not indexes.is_absolute(): indexes=root/indexes
    # CLI --index-dir is an explicit override when supplied.
    if '--index-dir' in command: indexes=Path(command[command.index('--index-dir')+1]).resolve()
    return mode_doc,merged,cfg,root,indexes

def save_new(wb,path):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    if path.exists(): raise FileExistsError(str(path))
    # Exclusive create prevents accidental replacement.
    with path.open('xb') as f:
        try: wb.save(f)
        except Exception:
            f.close(); path.unlink(missing_ok=True); raise

def generate(command,mode,out,explicit=None):
    from openpyxl import Workbook
    from openpyxl.styles import Font,PatternFill,Alignment,Protection
    from openpyxl.worksheet.datavalidation import DataValidation
    from openpyxl.formatting.rule import CellIsRule
    from openpyxl.utils import get_column_letter
    from openpyxl.comments import Comment
    explicit=copy.deepcopy(explicit or {})
    if 'modes' in explicit: raise ValueError('Generate one workbook per mode; multimode JSON reverse conversion is not supported')
    md,merged,cfg,root,idx=context(command,mode)
    wb=Workbook(); wb.remove(wb.active)
    dark='174C43'; pale='E5F2E6'; gray='E9EDF1'
    def sheet(name,subtitle,widths):
        s=wb.create_sheet(name); s.sheet_view.showGridLines=False; s.freeze_panes='A5'; s.sheet_properties.pageSetUpPr.fitToPage=True
        s.append([name]); s.merge_cells(start_row=1,start_column=1,end_row=1,end_column=len(widths)); s['A1'].font=Font(size=19,bold=True,color='FFFFFF'); s['A1'].fill=PatternFill('solid',fgColor=dark); s.row_dimensions[1].height=32
        s.append([subtitle]); s.merge_cells(start_row=2,start_column=1,end_row=2,end_column=len(widths)); s['A2'].alignment=Alignment(wrap_text=True,vertical='center'); s.row_dimensions[2].height=34
        for i,w in enumerate(widths,1): s.column_dimensions[get_column_letter(i)].width=w
        return s
    def header(s,row,values):
        for i,v in enumerate(values,1):
            c=s.cell(row,i,v); c.font=Font(bold=True,color='FFFFFF'); c.fill=PatternFill('solid',fgColor=dark); c.alignment=Alignment(wrap_text=True,vertical='center')
        s.row_dimensions[row].height=25
    def literal(c,v):
        if v is not None:
            if isinstance(v,str) and len(v)>32767: raise ValueError('Value exceeds Excel cell length; use JSON for this configuration: '+c.coordinate)
            c.value=v
            if isinstance(v,str): c.data_type='s'
    def editable(c,v=None,kind='string'):
        literal(c,v); c.fill=PatternFill('solid',fgColor=pale); c.protection=Protection(locked=False); c.alignment=Alignment(wrap_text=True,vertical='top')
        if kind in ('string','json'): c.number_format='@'
    def dropdown(s,c,opts):
        if not opts: return
        val='"'+','.join(map(str,opts))+'"'
        if len(val)>255 or any(',' in str(x) or '"' in str(x) for x in opts): return
        dv=DataValidation(type='list',formula1=val,allow_blank=True); dv.showErrorMessage=True; dv.errorTitle='Invalid choice'; dv.error='Choose a listed value.'; s.add_data_validation(dv); dv.add(c)
    setup=sheet(SHEETS[0],'Enter the required run name in yellow. Green cells are optional overrides. Blank = inherit. Start here and on Barcode Selection.',[35,42,42,62,15,48]);
    bs=sheet(SHEETS[1],'Choose All or Subset for each set. Mark Yes for subset wells. Leaving every set blank preserves inherited selection.',[22]+[12]*12)
    samples=sheet(SHEETS[2],'Optional: one row per sample rule. Blank role = unrestricted within active run whitelist. Use set names or set[A01,A02] / set[A01:A12].',[24]+[40]*max(1,len(cfg.get('barcodes',{}))))
    assay=sheet(SHEETS[3],'Advanced assay overrides only. Blank = inherit. Arrays and complex objects use JSON; @null explicitly clears a value.',[43,48,48,62,16,48])
    adv=sheet(SHEETS[4],'Core overrides only. Blank = inherit. Additional paths can be supplied in the extra JSON override row.',[43,48,48,62,16,48])
    ref=sheet(SHEETS[5],'Reference only: index set, registered ID and canonical sequence. Actual selection is on Barcode Selection.',[22,36,20,32])
    for s in (setup,assay,adv): header(s,4,['Parameter','Override (edit)','Inherited value','Help / choices','Type','JSON path']); s.column_dimensions['F'].hidden=True
    setup['A3']='Assay mode'; setup['B3']=mode; setup['B3'].font=Font(bold=True,color=dark)
    meta={'format':FORMAT,'mode':mode,'mode_sha256':digest(merged['modes'][0]['mode_source']),'global_sha256':digest(merged['global_source']),'indices':{},'fields':[],'blocks':[],'roles':[],'original_comments':{k:v for k,v in explicit.items() if k.startswith('_comment')},'schema_version':explicit.get('schema_version',MISSING) is not MISSING}
    header(ref,4,['Role','Index set','ID','Canonical sequence'])
    blockrow=4; refrow=5; covered=set(); roles=[]
    for role,definition in cfg.get('barcodes',{}).items():
        if definition.get('source',{}).get('type','sequence')!='sequence': continue
        roles.append(role); current=get(explicit,('barcodes',role,'indexes')); inherited=definition.get('indexes',[])
        names=[]
        for item in [*(current if isinstance(current,list) else []),*definition.get('compatible_indexes',[]),*inherited]:
            name=item if isinstance(item,str) else item.get('name') if isinstance(item,dict) else None
            if name and name not in names: names.append(name)
        chosen={}; representable=isinstance(current,list) and bool(current)
        if representable:
            for item in current:
                if isinstance(item,str): chosen[item]=None
                elif isinstance(item,dict) and set(item)=={'name','ids'} and isinstance(item['ids'],list): chosen[item['name']]=set(item['ids'])
                else: representable=False; break
        available=set()
        for name in names:
            p=index_file(idx,name); rows=index_rows(p); ids=[a for a,b in rows]; unique_ids=all(ids) and len(set(ids))==len(ids)
            meta['indices'][name]=digest(p); available.add(name)
            if representable and name in chosen and chosen[name] is not None and (not unique_ids or not chosen[name]<=set(ids)): representable=False
            header(bs,blockrow,[role,name,'Selection','Selected count','Inherited selection']); bs.cell(blockrow,5).value='Inherited selection'
            bs.cell(blockrow+1,1,role); bs.cell(blockrow+1,2,name); bs.cell(blockrow+1,2).alignment=Alignment(wrap_text=True); bs.row_dimensions[blockrow+1].height=35
            choice=bs.cell(blockrow+1,3); editable(choice); dropdown(bs,choice,['All','Subset','Exclude'] if unique_ids else ['All','Exclude'])
            literal(bs.cell(blockrow+1,5),text([x for x in inherited if (x if isinstance(x,str) else x.get('name'))==name]))
            cells=[]
            if unique_ids and all(re.fullmatch('[A-H](0[1-9]|1[0-2])',a) for a in ids):
                for col in range(1,13): bs.cell(blockrow+2,col+1,col)
                for r,letter in enumerate('ABCDEFGH',blockrow+3):
                    bs.cell(r,1,letter)
                    for col in range(1,13):
                        ident=f'{letter}{col:02d}'
                        if ident in ids:
                            c=bs.cell(r,col+1); editable(c); dropdown(bs,c,['Yes','No']); c.comment=Comment(ident,'UniDex'); cells.append([ident,c.coordinate])
                end=blockrow+10; count_range=f'B{blockrow+3}:M{end}'
            elif unique_ids:
                for n,ident in enumerate(ids):
                    r=blockrow+2+n; bs.cell(r,1,ident); c=bs.cell(r,2); editable(c); dropdown(bs,c,['Yes','No']); cells.append([ident,c.coordinate])
                end=blockrow+1+len(ids); count_range=f'B{blockrow+2}:B{end}'
            else: end=blockrow+2; count_range=None; bs.cell(end,1,'Whole-set only (no unique IDs)')
            formula=f'=IF(C{blockrow+1}="All",{len(rows)},'+(f'IF(C{blockrow+1}="Subset",COUNTIF({count_range},"Yes"),0)' if count_range else '0')+')'
            bs.cell(blockrow+1,4,formula)
            if count_range: bs.conditional_formatting.add(count_range,CellIsRule(operator='equal',formula=['"Yes"'],fill=PatternFill('solid',fgColor='A9D18E')))
            inherited_count=0
            for item in inherited:
                if isinstance(item,str) and item==name: inherited_count=len(rows)
                elif isinstance(item,dict) and item.get('name')==name: inherited_count=max(inherited_count,len(item.get('ids',rows)))
            meta['blocks'].append({'role':role,'name':name,'choice':choice.coordinate,'cells':cells,'count':len(rows),'inherited_count':inherited_count,'count_cell':bs.cell(blockrow+1,4).coordinate})
            for ident,seq in rows:
                for col,v in enumerate((role,name,ident or '',seq),1): literal(ref.cell(refrow,col),v)
                refrow+=1
            blockrow=end+3
        if representable and set(chosen)<=available:
            for block in meta['blocks']:
                if block['role']!=role or block['name'] not in chosen: continue
                selected=chosen[block['name']]; bs[block['choice']]='All' if selected is None else 'Subset'
                for ident,coord in block['cells']:
                    if selected is not None and ident in selected: bs[coord]='Yes'
            covered.add(('barcodes',role,'indexes'))
        elif current is MISSING: covered.add(('barcodes',role,'indexes'))
    meta['roles']=roles
    if not roles: samples['A3']='No sequence-derived roles; use advanced annotation rules for metadata.'
    header(samples,4,['Sample ID',*roles]);
    for r in range(5,105):
        for c in range(1,len(roles)+2): editable(samples.cell(r,c))
    for i,role in enumerate(roles,2):
        opts=[b['name'] for b in meta['blocks'] if b['role']==role]
        if opts and len(','.join(opts))<253 and not any(',' in x for x in opts):
            dv=DataValidation(type='list',formula1='"'+','.join(opts)+'"',allow_blank=True); dv.showErrorMessage=False; samples.add_data_validation(dv); dv.add(f'{get_column_letter(i)}5:{get_column_letter(i)}104')
    # Reverse conversion preserves complex annotation definitions verbatim in advanced fields.
    # Structured sample sheet is for new rules, not silently rewriting existing rules.
    nodes=list(schema_nodes(root,cfg,explicit))
    # Some older run schemas omit paths, although native run merging accepts them.
    # Expose the two routine path fields without creating a conflicting parent row.
    if not any(n[0][0]=='paths' and len(n[0])>1 for n in nodes):
        nodes=[n for n in nodes if n[0]!=('paths',)]
        keys=set(get(cfg,('paths',),{})) | set(get(explicit,('paths',),{})) | {'input','output'}
        for key in sorted(keys):
            if key.startswith('_comment'): continue
            path=('paths',key)
            nodes.append((path,'string',[],get(cfg,path),get(explicit,path),''))
    for path in [('input','directory'),('output','directory'),('paths','input'),('paths','output')]:
        if not any(n[0]==path for n in nodes):
            nodes.append((path,'string',[],get(cfg,path),get(explicit,path),''))
    if not any(n[0]==('sample_id',) for n in nodes): nodes.append((('sample_id',),'string',[],MISSING,get(explicit,('sample_id',)),'Optional biological sample identifier'))
    if not any(n[0]==('run',) for n in nodes): nodes.append((('run',),'string',[],MISSING,get(explicit,('run',)),'Required sequencing run identifier'))
    nodes.sort(key=lambda n:(ROUTINE.index(n[0]) if n[0] in ROUTINE else len(ROUTINE),n[0]))
    for path,kind,opts,d,e,desc in nodes:
        if path in covered: e=MISSING  # still expose a raw advanced override for custom index selections
        if path==('run',): d=MISSING
        if path == ('output', 'partition_by'):
            examples = [
                '["mode"] = by assay',
                '["sample"] = by biological sample',
                '["mode","sample"] = by assay and sample'
            ]
            examples.extend(
                json.dumps([role]) + ' = by ' + role
                for role in cfg.get('barcodes', {})
            )
            desc = (
                "Examples: " + "; ".join(examples) + ". "
                "Sample partitioning requires sample annotations "
                "from the Sample Assignment sheet, an annotation "
                "file or JSON rules. If the Sample Assignment "
                "sheet is populated, a blank override defaults "
                "to sample partitioning. Otherwise blank inherits "
                "the configured default. Unassigned samples are retained."
            )

        if path[0]=='annotations' and get(explicit,('annotations',)) is MISSING and path[-1] in ('rules','samples'): pass
        s=setup if path in ROUTINE else assay if path[0] in ASSAY else adv
        r=max(5,s.max_row+1); label=' / '.join(path); literal(s.cell(r,1),label); editable(s.cell(r,2),text(e,kind),kind); literal(s.cell(r,3),("Not applicable - required" if path == ("run",) else inherited_text(d, kind))); literal(s.cell(r,4),desc or ('Choices: '+', '.join(map(str,opts)) if opts else 'Blank = inherit')); literal(s.cell(r,5),kind); literal(s.cell(r,6),json.dumps(path)); s.cell(r,3).fill=PatternFill('solid',fgColor=gray); s.cell(r,3).alignment=Alignment(wrap_text=True,vertical='top'); s.cell(r,4).alignment=Alignment(wrap_text=True,vertical='top'); s.row_dimensions[r].height=30
        if path == ('output', 'partition_by'):
            s.row_dimensions[r].height = 150
        if kind=='boolean': dropdown(s,s.cell(r,2),['TRUE','FALSE'])
        elif opts: dropdown(s,s.cell(r,2),opts)
        meta['fields'].append([s.title,r,list(path),kind])

    # Human-readable output partitioning controls.
    choices = {
        "Automatic": None,
        "Single output per read type": [],
        "By sample": ["sample"],
        "By assay": ["mode"],
        "By assay and sample": ["mode", "sample"]
    }

    for role in cfg.get("barcodes", {}):
        choices[f"By {role}"] = [role]
        choices[f"By sample and {role}"] = ["sample", role]

    for sheet_name, row, key, kind in meta["fields"]:
        if key != ["output", "partition_by"]:
            continue

        s = wb[sheet_name]
        current = get(explicit, tuple(key))
        selected = "Automatic"

        if current is not MISSING:
            selected = next(
                (name for name, value in choices.items()
                 if value == current),
                "Custom"
            )

        # Remove any previous validation on this cell.
        for dv in list(s.data_validations.dataValidation):
            if f"B{row}" in dv:
                s.data_validations.dataValidation.remove(dv)

        s.cell(row, 1).value = "Output partitioning"
        s.cell(row, 2).value = selected
        s.cell(row, 5).value = "Selection"

        s.cell(row, 4).value = (
            "Automatic uses inherited partitioning, or partitions "
            "by sample when the Sample Assignment sheet is populated. "
            "Sample partitioning requires sample annotations. "
            "Unassigned samples are retained. Choose Custom for "
            "other combinations of partition dimensions."
        )
        s.row_dimensions[row].height = 100

        # Use a hidden cell range rather than an inline list,
        # avoiding Excel's 255-character dropdown limit.
        labels = list(choices) + ["Custom"]

        for i, label in enumerate(labels, 1):
            s.cell(i, 8).value = label

        s.column_dimensions["H"].hidden = True

        dv = DataValidation(
            type="list",
            formula1=f"$H$1:$H${len(labels)}",
            allow_blank=True
        )
        dv.showErrorMessage = True
        dv.errorTitle = "Invalid partitioning option"
        dv.error = "Choose a listed partitioning option."
        s.add_data_validation(dv)
        dv.add(s.cell(row, 2))

        custom_row = s.max_row + 1

        literal(s.cell(custom_row, 1), "Custom partitioning")
        editable(
            s.cell(custom_row, 2),
            text(current, "json") if selected == "Custom" else None,
            "json"
        )
        literal(
            s.cell(custom_row, 4),
            'Only used when Custom is selected. '
            'Example: ["mode","sample","index1"]'
        )
        s.cell(custom_row, 4).alignment = Alignment(
            wrap_text=True, vertical="top"
        )
        s.row_dimensions[custom_row].height = 45

        meta["partition_dropdown"] = {
            "choices": choices,
            "custom_cell": f"B{custom_row}"
        }

        break

    # Routine path controls. Only override cells are imported; inherited formulas
    # are informational and intentionally never used as configuration input.
    setup_fields={tuple(key):row for sheet_name,row,key,kind in meta['fields'] if sheet_name==setup.title}
    run_row=setup_fields[('run',)]
    setup.cell(run_row,1).value='Run name (REQUIRED)'
    setup.cell(run_row,3).value='Not applicable — required'
    setup.cell(run_row,4).value='Enter the sequencing run identifier. It also supplies the default input and output directory names.'
    setup.cell(run_row,2).fill=PatternFill('solid',fgColor='FFF2CC')
    setup.row_dimensions[run_row].height=45
    dv=DataValidation(type='custom',formula1=f'AND(ISTEXT(B{run_row}),LEN(TRIM(B{run_row}))>0)',allow_blank=False)
    dv.showErrorMessage=True; dv.errorTitle='Run name required'; dv.error='Enter a nonblank run name as text.'
    setup.add_data_validation(dv); dv.add(setup.cell(run_row,2))
    path_help={
        ('paths','input'):('Input path','Parent path containing sequencing run directories. Blank uses the inherited path.'),
        ('paths','output'):('Output path','Parent path containing demultiplexed run directories. Blank uses the inherited path.'),
        ('input','directory'):('Input directory','Directory within Input path. Blank defaults to the run name unless an explicit inherited directory or input.run_name is configured. An absolute directory bypasses Input path.'),
        ('output','directory'):('Output directory','Directory within Output path. Blank defaults to the run name unless an explicit inherited directory is configured. An absolute directory bypasses Output path.')
    }
    for key,(label,help_text) in path_help.items():
        row=setup_fields[key]
        setup.cell(row,1).value=label; setup.cell(row,4).value=help_text
        setup.row_dimensions[row].height=70 if key[1]=='directory' else 45
        default=get(cfg,key)
        if key[1]=='directory' and (default is MISSING or default is None):
            if key[0]=='input':
                alternate=get(cfg,('input','run_name'))
                if alternate is not MISSING and alternate is not None:
                    setup.cell(row,3).value=alternate
                    continue
            setup.cell(row,3).value=f'=IF(B{run_row}="","(Run name)",B{run_row})'
    # Display-only capacity summary: counts of selected entries, not deduplicated sequences.
    sr=setup.max_row+3; header(setup,sr,['Registered barcode selection summary','Entry count','Interpretation']); count_cells=[]
    for role in roles:
        blocks=[b for b in meta['blocks'] if b['role']==role]
        if not blocks: continue
        sr+=1; setup.cell(sr,1,role); choices=','.join("'Barcode Selection'!"+b['choice'] for b in blocks); counts=','.join("'Barcode Selection'!"+b['count_cell'] for b in blocks); inherited_count=sum(b['inherited_count'] for b in blocks); setup.cell(sr,2,f'=IF(COUNTA({choices})=0,{inherited_count},SUM({counts}))'); setup.cell(sr,3,'Selected or inherited registry entries; not deduplicated'); count_cells.append(f'B{sr}')
    if count_cells:
        sr+=1; setup.cell(sr,1,'Nominal sequence combinations'); setup.cell(sr,2,'=PRODUCT('+','.join(count_cells)+')'); setup.cell(sr,3,'Registry only; excludes metadata, inline/custom overrides and deduplication')
        setup.cell(sr,2).number_format='#,##0'
    r=adv.max_row+2; literal(adv.cell(r,1),'Additional JSON overrides'); editable(adv.cell(r,2),None,'json'); literal(adv.cell(r,4),'Optional JSON object for uncommon mapping keys. Cannot duplicate other overrides.'); meta['extra']=[adv.title,r]
    # All metadata in small rows avoids Excel's per-cell 32767-character limit.
    ms=wb.create_sheet('_UniDex'); ms.sheet_state='veryHidden'
    encoded=json.dumps(meta,ensure_ascii=False); 
    for i in range(0,len(encoded),20000): literal(ms.cell(i//20000+1,1),encoded[i:i+20000])
    for s in wb.worksheets:
        if s.title!='_UniDex': s.protection.sheet=True; s.protection.selectLockedCells=False; s.protection.selectUnlockedCells=False

    from openpyxl.styles import Border, Side

    edge = Side(style="thin", color="A3ADB5")
    strong = Side(style="medium", color="64748B")

    standard_border = Border(
        left=edge, right=edge,
        top=edge, bottom=edge
    )

    # Configuration worksheets
    for name in (
        "Run Setup",
        "Assay Settings",
        "Advanced Settings"
    ):
        ws = wb[name]

        for row in range(4, ws.max_row + 1):

            if not any(
                ws.cell(row, col).value is not None
                for col in range(1, 7)
            ):
                continue

            for col in range(1, 7):
                ws.cell(row, col).border = standard_border

            if row > 4:
                label = ws.cell(row, 1)

                if not label.fill.patternType:
                    label.fill = PatternFill(
                        "solid",
                        fgColor=(
                            "F3F5F7" if row % 2
                            else "FFFFFF"
                        )
                    )

            if ws.cell(row, 1).value in (
                "Input path",
                "Output path"
            ):
                for col in range(1, 7):
                    ws.cell(row, col).border = Border(
                        left=edge, right=edge,
                        top=strong, bottom=edge
                    )

    # Sample assignment and index reference tables
    for name in ("Sample Assignment", "Index Reference"):
        ws = wb[name]

        for row in ws.iter_rows(min_row=4):
            for cell in row:
                cell.border = standard_border

    # Barcode plate grids
    ws = wb["Barcode Selection"]

    for row in ws.iter_rows(min_row=4):
        for cell in row:
            if (
                cell.value is not None
                or not cell.protection.locked
            ):
                cell.border = standard_border

    wb.active=0; save_new(wb,out)


def cell_value(s,coord):
    c=s[coord]
    if c.data_type=='f': raise ValueError(f'{s.title}!{coord}: formulas are not allowed in configuration input')
    return c.value

def parse_selection(value,available):
    if not isinstance(value,str): raise ValueError('Sample selection must be text')
    result=[]
    for token in value.split(';'):
        token=token.strip(); m=re.fullmatch(r'([^\[\]]+)(?:\[([^\]]+)\])?',token)
        if not m: raise ValueError('Invalid barcode selection: '+token)
        name=m[1].strip(); ids=available.get(name)
        if ids is None: raise ValueError('Unknown sample index set: '+name)
        if m[2] is None: result.append(name); continue
        chosen=[]
        for segment in m[2].split(','):
            segment=segment.strip()
            if ':' in segment:
                a,b=segment.split(':',1)
                ma=re.fullmatch(r'([A-Za-z]+)(\d+)',a); mb=re.fullmatch(r'([A-Za-z]+)(\d+)',b)
                if not ma or not mb or ma[1]!=mb[1] or len(ma[2])!=len(mb[2]) or int(ma[2])>int(mb[2]) or int(mb[2])-int(ma[2])>10000: raise ValueError('Use same-row well ranges, e.g. A01:A12')
                chosen.extend(ma[1]+str(i).zfill(len(ma[2])) for i in range(int(ma[2]),int(mb[2])+1))
            else: chosen.append(segment)
        if not set(chosen)<=set(ids): raise ValueError('Unknown well(s) in '+name+': '+str(set(chosen)-set(ids)))
        result.append({'name':name,'ids':list(dict.fromkeys(chosen))})
    return result

def import_workbook(path,command):
    from openpyxl import load_workbook
    from annotations import compile_samples, validate_sample_id
    path=Path(path).resolve(); original_bytes=path.read_bytes(); original_sha=hashlib.sha256(original_bytes).hexdigest(); wb=load_workbook(io.BytesIO(original_bytes),data_only=False,read_only=False)
    try:
        meta=json.loads(''.join(row[0] for row in wb['_UniDex'].iter_rows(values_only=True) if row[0]))
        if meta['format']!=FORMAT: raise ValueError('Unsupported UniDex workbook format')
        mode=meta['mode']; md,merged,cfg,root,idx=context(command,mode)
        if digest(merged['modes'][0]['mode_source'])!=meta['mode_sha256']: raise ValueError('Assay definition changed; regenerate the workbook')
        if digest(merged['global_source'])!=meta['global_sha256']: print('UniDex WARNING: global defaults changed since workbook generation; current defaults apply',file=__import__('sys').stderr)
        for name,sha in meta['indices'].items():
            if digest(index_file(idx,name))!=sha: raise ValueError('Index set changed; regenerate workbook: '+name)
        result={'mode':mode,**meta.get('original_comments',{})}
        if meta.get('schema_version'): result['schema_version']=1
        for sheet,row,p,kind in meta['fields']:
            s=wb[sheet]; raw=cell_value(s,f'B{row}')
            if cell_value(s,f'F{row}')!=json.dumps(p): raise ValueError(f'{sheet}!F{row}: configuration key was modified')
            try:
                if (
                    p == ["output", "partition_by"]
                    and "partition_dropdown" in meta
                ):
                    settings = meta["partition_dropdown"]
                    custom = cell_value(s, settings["custom_cell"])

                    if raw == "Custom":
                        value = decode(custom, "json")
                        if value is MISSING:
                            raise ValueError("Enter custom partition dimensions")
                        if not isinstance(value, list) or not all(
                            isinstance(v, str) for v in value
                        ):
                            raise ValueError("Expected a JSON list of partition dimensions")
                    else:
                        if custom not in (None, ""):
                            raise ValueError(
                                "Clear Custom partitioning or select Custom"
                            )
                        if raw in (None, "", "Automatic"):
                            value = MISSING
                        elif raw in settings["choices"]:
                            value = settings["choices"][raw]
                        else:
                            raise ValueError("Unknown partitioning option")
                else:
                    value = decode(raw,kind)
            except Exception as ex: raise ValueError(f'{sheet}!B{row} ({".".join(p)}): {ex}') from ex
            if value is not MISSING: put(result,p,value)
        if not isinstance(result.get('run'),str) or not result['run'].strip(): raise ValueError('Run Setup: enter a nonblank sequencing run name')
        active={}; touched=set(); available={}
        for b in meta['blocks']:
            role,name=b['role'],b['name']; available.setdefault(role,{})[name]=[x[0] for x in b['cells']]
            s=wb['Barcode Selection']; choice=cell_value(s,b['choice']); selected=[]
            for ident,coord in b['cells']:
                v=cell_value(s,coord)
                if v not in (None,'','Yes','No'): raise ValueError(f'Barcode Selection!{coord}: expected Yes or No')
                if v=='Yes': selected.append(ident)
            if choice in (None,''):
                if selected: raise ValueError(f'{role}/{name}: choose Subset or All')
                continue
            touched.add(role)
            if choice=='Exclude':
                if selected: raise ValueError(f'{role}/{name}: Exclude conflicts with selected wells')
                continue
            if choice=='All': item=name
            elif choice=='Subset' and selected: item={'name':name,'ids':selected}
            else: raise ValueError(f'{role}/{name}: invalid or empty subset')
            active.setdefault(role,[]).append(item)
        for role in touched: put(result,('barcodes',role,'indexes'),active.get(role,[]))
        sheet,row=meta['extra']; extra=cell_value(wb[sheet],f'B{row}')
        def merge_extra(target,source):
            for k,v in source.items():
                if k not in target: target[k]=v
                elif isinstance(v,dict) and isinstance(target[k],dict): merge_extra(target[k],v)
                else: raise ValueError('Additional JSON duplicates existing setting: '+k)
        if extra not in (None,''):
            extra=json.loads(str(extra))
            if not isinstance(extra,dict) or set(extra)&{'run','mode','modes','schema_version'}: raise ValueError('Additional overrides must be an object without run/mode selectors')
            merge_extra(result,extra)
        rules=[]; s=wb['Sample Assignment']
        for row in range(5,s.max_row+1):
            sample=cell_value(s,f'A{row}'); values=[cell_value(s,f'{__import__("openpyxl").utils.get_column_letter(i+2)}{row}') for i in range(len(meta['roles']))]
            if not sample and not any(v not in (None,'') for v in values): continue
            if not isinstance(sample,str): raise ValueError(f'Sample Assignment row {row}: enter sample ID as text')
            validate_sample_id(sample)
            selected={role:{'indexes':parse_selection(v,available.get(role,{}))} for role,v in zip(meta['roles'],values) if v not in (None,'')}
            if not selected: raise ValueError(f'Sample Assignment row {row}: at least one role must be specified')
            rules.append((sample,selected))
        if rules:
            if result.get('annotations') or result.get('sample_id'): raise ValueError('Sample Assignment conflicts with explicit annotations/sample_id')
            # Require run-wide populations, never infer a restricted whitelist from wildcard samples.
            for role in meta['roles']:
                definition=get(result,('barcodes',role),{})
                inherited=cfg.get('barcodes',{}).get(role,{})
                if not definition.get('indexes',inherited.get('indexes')) and not definition.get('sequences',inherited.get('sequences')): raise ValueError('Select run-wide barcodes before assigning samples: '+role)
            compiled=[]
            for sample,selected in rules:
                probe=copy.deepcopy(result); probe['annotations']={'enabled':True,'samples':{sample:selected}}
                compiled.extend(compile_samples(probe,command)['annotations']['rules'])
            result['annotations']={'enabled':True,'rules':compiled,'unassigned_sample_name':'unassigned'}
            result.setdefault('output',{}).setdefault('partition_by',['sample'])
        if digest(path)!=original_sha: raise ValueError('Workbook changed during import; retry with a saved copy')
        result['_comment_excel']={'source':str(path),'sha256':original_sha,'template_format':FORMAT}
        return result
    finally: wb.close()


def main():
    p=argparse.ArgumentParser(description=__doc__); g=p.add_mutually_exclusive_group(required=True); g.add_argument('--generate'); g.add_argument('--convert',type=Path); p.add_argument('--output',type=Path); p.add_argument('--unidex',default='unidex'); p.add_argument('--modes-dir'); p.add_argument('--global-config'); p.add_argument('--index-dir'); a=p.parse_args()
    command=[a.unidex]
    for key in ('modes_dir','global_config','index_dir'):
        v=getattr(a,key)
        if v: command.extend(['--'+key.replace('_','-'),v])
    if a.generate:
        out=a.output or Path(a.generate+'.run_config.xlsx'); generate(command,a.generate,out)
    elif a.convert.suffix.lower()=='.xlsx':
        out=a.output or a.convert.with_suffix('.json'); data=import_workbook(a.convert,command)
        # Native validation before creating the final JSON. Use the source directory for relative annotation paths.
        from aggregate_runs import absolute_paths
        data=absolute_paths(data,a.convert.resolve())
        with tempfile.NamedTemporaryFile(mode='w',suffix='.json',dir=a.convert.resolve().parent,delete=False) as f:
            json.dump(data,f); tmp=Path(f.name)
        try: invoke(command,'--run-config',tmp,'--validate')
        finally: tmp.unlink(missing_ok=True)
        with out.open('x') as f: json.dump(data,f,indent=2); f.write('\n')
    elif a.convert.suffix.lower()=='.json':
        out=a.output or a.convert.with_suffix('.xlsx'); data=json.loads(a.convert.read_text()); generate(command,data['mode'],out,data)
    else: p.error('Only .json and .xlsx are supported')
    print('UniDex configuration written: '+str(out.resolve()))
if __name__=='__main__':
    try: main()
    except Exception as e: raise SystemExit('ERROR: '+str(e))
