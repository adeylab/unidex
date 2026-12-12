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
    ('output','format'), ('output','partition_by'),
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


def pcr_registry(path, identifier_column="ultima_id"):
    import csv

    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))

    required = {"id", "sequence"}

    if not rows or not required <= set(rows[0]):
        raise ValueError("Invalid PCR registry: " + str(path))

    wells = {}
    identities = set()
    sequences = set()

    for row in rows:
        well = row["id"]
        identity = row.get(identifier_column) or ""
        row[identifier_column] = identity
        sequence = row["sequence"].upper()

        if not well or any(c.isspace() for c in well):
            raise ValueError("Invalid PCR well: " + well)

        if not re.fullmatch(r"[ACGT]+", sequence):
            raise ValueError("Invalid PCR identity or sequence: " + well)

        if well in wells or (identity and identity in identities) or sequence in sequences:
            raise ValueError("Duplicate PCR registry entry: " + well)

        wells[well] = row
        identities.add(identity)
        sequences.add(sequence)

    return wells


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
        if key in ('mode','modes','mode_file','schema_version') or key.startswith('_comment'): continue
        yield from walk((key,),props.get(key,{}),get(defaults,(key,)),get(explicit,(key,)))

def context(command,mode,mode_file=None):
    probe={'run':'excel_template','mode':mode}
    if mode_file is not None:
        probe['mode_file']=str(Path(mode_file).resolve())
    with tempfile.TemporaryDirectory() as td:
        p=Path(td)/'probe.json'; p.write_text(json.dumps(probe))
        merged=invoke(command,'--run-config',p,'--show-config')
    mode_doc=json.loads(Path(merged['modes'][0]['mode_source']).read_text())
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


def plate_dimensions(ids):
    if not ids: return None
    if all(re.fullmatch(r'[A-H](0[1-9]|1[0-2])',x) for x in ids):
        return 'ABCDEFGH',12
    if all(re.fullmatch(r'[A-P](0[1-9]|1[0-9]|2[0-4])',x) for x in ids):
        return 'ABCDEFGHIJKLMNOP',24
    return None


TIER_SAMPLE_ROWS = 100
TIER_COLORS = ('A9D18E','BDD7EE','F8CBAD','D9C2E9','B7DEE8','FFE699',
               'C4D79B','E6B8AF','D0E0E3','C9DAF8','F4CCCC','D9EAD3')


def tier_blocks(meta):
    """Return grids keyed by mode role, not by sequencing or assay name."""
    blocks=[dict(b, pcr=False) for b in meta['blocks']]
    if 'pcr_selection' in meta:
        settings=meta['pcr_selection']
        for b in settings['plates']:
            blocks.append(dict(role=meta['pcr_annotation_role'], name=b['registry'],
                               choice=b['choice'], cells=b['cells'], count_cell=b.get('count_cell'), pcr=True))
    return blocks



def tier_selector_items(selector, available):
    """Interpret native single-plate selectors for reverse projection."""
    m=re.fullmatch(r'([^\[\]]+)(?:\[([^\[\]]+)\])?',selector.strip())
    if not m: raise ValueError('Invalid tier selector')
    name=m[1].strip()
    if name not in available: raise ValueError('Unknown grid index set: '+name)
    if m[2] is None: return [name]
    selected=[]
    def row_number(label):
        n=0
        for c in label.upper(): n=n*26+ord(c)-64
        return n
    def row_label(n):
        out=''
        while n: n,r=divmod(n-1,26); out=chr(65+r)+out
        return out
    for token in m[2].split(','):
        token=token.strip()
        if ':' not in token: selected.append(token); continue
        a,b=token.split(':',1)
        x=re.fullmatch(r'([A-Za-z]{1,3})([0-9]{1,6})',a.strip())
        y=re.fullmatch(r'([A-Za-z]{1,3})([0-9]{1,6})',b.strip())
        if not x or not y or len(x[2])!=len(y[2]): raise ValueError('Invalid tier range')
        r1,r2=row_number(x[1]),row_number(y[1]); c1,c2=int(x[2]),int(y[2])
        if r1>r2 or c1<1 or c1>c2 or (r2-r1+1)*(c2-c1+1)>10000: raise ValueError('Invalid tier range')
        selected.extend(row_label(r)+str(c).zfill(len(x[2])) for r in range(r1,r2+1) for c in range(c1,c2+1))
    if not selected or not set(selected)<=set(available[name]): raise ValueError('Tier selector outside grid')
    return [{'name':name,'ids':list(dict.fromkeys(selected))}]


def tier_sample_name(name):
    if (not isinstance(name,str) or not re.fullmatch(r'[A-Za-z0-9_.-]+',name)
            or name in ('.','..') or name.lower() in ('all','unassigned')):
        raise ValueError('Invalid or reserved tier sample name: '+str(name))
    return name


def project_tier_grid(wb, bs, legacy, cfg, explicit, meta, sheet, header, editable, literal, dropdown):
    from openpyxl.styles import PatternFill, Alignment, Font
    from openpyxl.worksheet.datavalidation import DataValidation
    from openpyxl.formatting.rule import FormulaRule
    from openpyxl.workbook.defined_name import DefinedName
    from openpyxl.utils import get_column_letter, range_boundaries
    roles=list(cfg.get('barcodes',{}))
    if 'pcr_selection' in meta:
        rg_roles=[r for r,b in cfg.get('barcodes',{}).items()
                  if b.get('source',{}).get('type')=='alignment_tag'
                  and b.get('source',{}).get('tag')=='RG']
        # One grid can represent one role. A mode with multiple RG roles must
        # use explicit id:/plate selectors for secondary roles.
        meta['pcr_annotation_role']=rg_roles[0] if len(rg_roles)==1 else None
    blocks=tier_blocks(meta)
    meta['tier_grid']=True
    meta['legacy_sample_sheet']=legacy.title
    meta['annotation_roles']=roles
    meta['projected_annotations']=None
    legacy['A2']='Legacy combined sample rules only. Enter index sets or well ranges as text. Do not combine with tier-specific sample assignments.'
    legacy.sheet_properties.tabColor='9CA3AF'
    legacy.data_validations.dataValidation=[]  # free-text ranges, not a restrictive dropdown
    wb.move_sheet(legacy,offset=wb.index(wb['Advanced Settings'])-wb.index(legacy))
    samples=sheet('Sample Assignment','Define sample names separately for each index tier. Select the names in Barcode Selection; different tiers are independent. Use Advanced Sample Rules only for legacy combinations.',[25,30,48,18])
    wb.move_sheet(samples,offset=2-wb.index(samples))
    header(samples,4,['Barcode role','Sample name','Description (optional)','Labeled wells'])
    samples.sheet_properties.tabColor='174C43'
    samples.row_dimensions[2].height=48
    for r in range(5,5+TIER_SAMPLE_ROWS):
        for col in range(1,4): editable(samples.cell(r,col))
    lists=wb.create_sheet('_TierLists'); lists.sheet_state='veryHidden'
    # Defined names reference a compact helper list, populated by ordinary
    # Excel formulas (no macros, no dynamic-array requirements).
    def named(name,formula):
        dn=DefinedName(name,attr_text=formula)
        if hasattr(wb.defined_names,'add'): wb.defined_names.add(dn)
        else: wb.defined_names.append(dn)
    if roles:
        role_col=get_column_letter(2*len(roles)+1)
        for i,role in enumerate(roles,1): literal(lists.cell(i,2*len(roles)+1),role)
        named('UD_TierRoles',f"'_TierLists'!${role_col}$1:${role_col}${len(roles)}")
        dv=DataValidation(type='list',formula1='UD_TierRoles',allow_blank=True,showErrorMessage=True)
        samples.add_data_validation(dv); dv.add(f'A5:A{4+TIER_SAMPLE_ROWS}')
    end=4+TIER_SAMPLE_ROWS
    for i,role in enumerate(roles):
        h=get_column_letter(2*i+1); v=get_column_letter(2*i+2)
        literal(lists.cell(1,2*i+1),role); literal(lists.cell(1,2*i+2),'All')
        for r in range(5,end+1):
            lists[f'{h}{r}']=f'=IF(AND(EXACT(\'Sample Assignment\'!A{r},${h}$1),\'Sample Assignment\'!B{r}<>""),SUMPRODUCT(--EXACT(\'Sample Assignment\'!$A$5:A{r},${h}$1),--(\'Sample Assignment\'!$B$5:B{r}<>"")),0)'
        for n in range(1,TIER_SAMPLE_ROWS+1):
            lists[f'{v}{n+1}']=f'=IFERROR(INDEX(\'Sample Assignment\'!$B$5:$B${end},MATCH({n},${h}$5:${h}${end},0)),"")'
        named(f'UD_Tier_{i}',f"'_TierLists'!${v}$1:INDEX('_TierLists'!${v}$1:${v}${TIER_SAMPLE_ROWS+1},1+COUNTIF('_TierLists'!${h}$5:${h}${end},\">0\"))")
    # Only replace the old Yes/No validation and fill rules; plate-level
    # controls and threshold validation are retained unchanged.
    for dv in list(bs.data_validations.dataValidation):
        if dv.formula1=='"Yes,No"': bs.data_validations.dataValidation.remove(dv)
    for key in list(bs.conditional_formatting):
        rules=bs.conditional_formatting[key]
        if any(r.formula==['"Yes"'] for r in rules): del bs.conditional_formatting[str(key.sqref)]
    bs['A2']='Choose All, Subset or Exclude per plate. Subset: blank excludes, All includes without a label, or choose a sample name. All/inherited/Automatic: blank retains default inclusion; names annotate only. No macros.'
    bs.row_dimensions[2].height=58
    for row in bs.iter_rows():
        for c in row:
            if c.data_type=='f' and 'COUNTIF' in c.value and '"Yes"' in c.value:
                c.value=re.sub(r'COUNTIF\(([^,]+),"Yes"\)',r'COUNTA(\1)',c.value)
            elif isinstance(c.value,str) and 'mark Yes for individual wells' in c.value:
                c.value=c.value.replace('mark Yes for individual wells','choose All or a sample name for individual wells')
    ranges={role:[] for role in roles}
    for b in blocks:
        cells=b['cells']; role=b['role']
        if not cells: continue
        # Use exact cells for validation and counts; the bounding range is
        # used only for conditional formatting and may include locked gaps.
        for _,coord in cells:
            c=bs[coord]
            if c.value=='Yes': literal(c,'All')
            elif c.value=='No': c.value=None
            c.alignment=Alignment(horizontal='center',vertical='center',wrap_text=True)
            bs.row_dimensions[c.row].height=max(bs.row_dimensions[c.row].height or 15,30)
            bs.column_dimensions[c.column_letter].width=max(bs.column_dimensions[c.column_letter].width,19)
        if role in roles:
            i=roles.index(role); formula=f'UD_Tier_{i}'
        else: formula='"All"'
        dv=DataValidation(type='list',formula1=formula,allow_blank=True,showErrorMessage=True,errorTitle='Invalid well assignment',error='Choose All or a sample name defined for this tier, or clear the cell.')
        bs.add_data_validation(dv)
        for _,coord in cells: dv.add(coord)
        rr=[bs[c].row for _,c in cells]; cc=[bs[c].column for _,c in cells]
        start=f'{get_column_letter(min(cc))}{min(rr)}'; stop=f'{get_column_letter(max(cc))}{max(rr)}'; region=f'{start}:{stop}'
        if role in ranges: ranges[role].append(region)
        if b.get('count_cell'):
            count=bs[b['count_cell']]; r=count.row
            literal(bs.cell(r,6),'Excluded (explicit)')
            control=b['choice'] or meta['pcr_selection']['choice']
            if b['pcr']:
                policy=meta['pcr_selection']['choice']
                bs.cell(r,7,f'=IF(OR({policy}="Automatic",{policy}=""),"",{len(cells)}-IF(ISNUMBER({count.coordinate}),{count.coordinate},0))')
            else:
                bs.cell(r,7,f'=IF({control}="","",{len(cells)}-{count.coordinate})')
        bs.conditional_formatting.add(region,FormulaRule(formula=[f'{start}="All"'],fill=PatternFill('solid',fgColor='DCE6F1'),stopIfTrue=True))
        if role in roles:
            for n in range(1,TIER_SAMPLE_ROWS+1):
                bs.conditional_formatting.add(region,FormulaRule(formula=[f'IFERROR(AND({start}<>"",{start}=INDEX({formula},{n+1})),FALSE)'],fill=PatternFill('solid',fgColor=TIER_COLORS[(n-1)%len(TIER_COLORS)]),stopIfTrue=True))
    for i,role in enumerate(roles):
        h=get_column_letter(2*i+1)
        for n in range(1,TIER_SAMPLE_ROWS+1):
            samples.conditional_formatting.add(f'B5:B{end}',FormulaRule(formula=[f'IFERROR(AND(EXACT($A5,INDEX(UD_TierRoles,{i+1})),$B5<>"",EXACT($B5,INDEX(UD_Tier_{i},{n+1}))),FALSE)'],fill=PatternFill('solid',fgColor=TIER_COLORS[(n-1)%len(TIER_COLORS)]),stopIfTrue=True))
    # Per-sample count and color legend. COUNTIF is display-only; imported
    # data are always read directly from literal cells.
    for r in range(5,end+1):
        terms=[]
        for role,regions in ranges.items():
            if not regions: continue
            role_ref=f"'_TierLists'!${get_column_letter(2*roles.index(role)+1)}$1"
            counts='+'.join(f'COUNTIF(\'Barcode Selection\'!{rg},B{r})' for rg in regions)
            terms.append(f'IF(EXACT(A{r},{role_ref}),{counts},0)')
        samples[f'D{r}']=f'=IF(OR(A{r}="",B{r}=""),"",'+('+'.join(terms) if terms else '0')+')'
        samples[f'D{r}'].number_format='0'
    # Reverse conversion projects only fully representable physical selectors.
    # Other native definitions remain verbatim in Advanced Settings.
    annotations=explicit.get('annotations')
    if not isinstance(annotations,dict) or annotations.get('enabled') is not True or not annotations.get('tiers'): return
    if any(annotations.get(k) for k in ('rules','samples','file','legacy_assignments')): return
    available={}; coordinates={}
    for b in blocks:
        if b['role'] is None: continue
        available.setdefault(b['role'],{})[b['name']]=[x[0] for x in b['cells']]
        for ident,coord in b['cells']: coordinates[(b['role'],b['name'],ident)]=coord
    original_grid_values={coord:bs[coord].value for b in blocks for _,coord in b['cells']}
    block_by_coord={coord:b for b in blocks for _,coord in b['cells']}
    planned={}; definitions=[]
    try:
        for role,sample_map in annotations['tiers'].items():
            for name,selectors in sample_map.items():
                tier_sample_name(name); definitions.append((role,name))
                for selector in selectors:
                    if selector.startswith(('sequence:','id:')): raise ValueError('Non-grid selector')
                    for item in tier_selector_items(selector,available.get(role,{})):
                        index=item if isinstance(item,str) else item['name']
                        ids=available[role][index] if isinstance(item,str) else item['ids']
                        if not ids: raise ValueError('No grid wells')
                        for ident in ids:
                            coord=coordinates[(role,index,ident)]
                            choice=tier_block_choice(bs,meta,block_by_coord[coord])
                            if choice=='Exclude' or (choice=='Subset' and original_grid_values[coord]!='All'):
                                raise ValueError('Annotation not in selected subset')
                            if coord in planned and planned[coord]!=name: raise ValueError('Conflicting grid labels')
                            planned[coord]=name
        if len(definitions)>TIER_SAMPLE_ROWS: raise ValueError('Too many sample names for grid')
        for r,(role,name) in enumerate(definitions,5):
            literal(samples.cell(r,1),role); literal(samples.cell(r,2),name)
        for coord,name in planned.items(): literal(bs[coord],name)
        meta['projected_annotations']=copy.deepcopy(annotations)
        # Capture the canonical grid representation without altering the saved workbook.
        meta['projected_grid']=collect_tier_grid(wb,meta,normalize=False)
    except (ValueError,KeyError,TypeError,AttributeError):
        for r in range(5,end+1): samples.cell(r,1).value=None; samples.cell(r,2).value=None
        # restore grid from original selection (not labels) if projection failed
        for coord in planned:
            # Only mutated after all selector expressions were accepted.
            if bs[coord].value==planned[coord]: bs[coord].value='All' if original_grid_values.get(coord)=='All' else None
        meta['projected_annotations']=None
        meta.pop('projected_grid',None)
        samples['A3']='Native annotations cannot be represented entirely by physical grid wells; retained in Advanced Settings.'


def tier_block_choice(bs,meta,b):
    choice=cell_value(bs,b['choice']) if b['choice'] else None
    if b['pcr']:
        policy=cell_value(bs,meta['pcr_selection']['choice'])
        if policy in ('Automatic','All',None,''): choice=policy
        elif policy=='Subset' and b['choice'] is None: choice='Subset'
        elif policy=='Selected sets' and choice in (None,''): choice='Exclude'
    return choice


def collect_tier_grid(wb,meta,normalize=False):
    samples=wb['Sample Assignment']; bs=wb['Barcode Selection']
    names={role:set() for role in meta['annotation_roles']}
    for row in range(5,5+TIER_SAMPLE_ROWS):
        role=cell_value(samples,f'A{row}'); name=cell_value(samples,f'B{row}')
        if role in (None,'') and name in (None,''): continue
        if role not in names: raise ValueError(f'Sample Assignment row {row}: unknown barcode role {role}')
        tier_sample_name(name)
        if name.casefold() in {n.casefold() for n in names[role]}:
            raise ValueError(f'Duplicate sample name in {role}: {name}')
        names[role].add(name)
    collected={}
    for b in tier_blocks(meta):
        role,name=b['role'],b['name']
        choice=tier_block_choice(bs,meta,b)
        for ident,coord in b['cells']:
            value=cell_value(bs,coord)
            if value in (None,''): continue
            if value!='All' and value not in names.get(role,set()):
                raise ValueError(f'Barcode Selection!{coord}: invalid sample for {role}: {value}')
            if choice=='Exclude': raise ValueError(f'{role}/{name}: excluded plate contains assignments')
            if value!='All':
                collected.setdefault(role,{}).setdefault(value,{}).setdefault(name,[]).append(ident)
            # The existing selection importer handles only Yes/No. Feed it
            # literal Yes only for subset inclusion, leaving annotation-only
            # cells blank under automatic, inherited or all-plate selection.
            if normalize: bs[coord].value='Yes' if choice=='Subset' else None
    return {role:{sample:[f'{name}[{compact_wells(ids)}]' for name,ids in plates.items()]
                  for sample,plates in values.items()} for role,values in collected.items()}


def read_tier_grid(wb,meta):
    return collect_tier_grid(wb,meta,normalize=True)


# These helpers keep the workbook inputs independent of the output partition policy.
ANNOTATION_SEPARATORS = (':', '_', '|', '-', '.')


def compact_wells(ids):
    """Exact, deterministic rectangular cover; never include an unselected well."""
    groups = {}
    irregular = set()
    for ident in ids:
        m = re.fullmatch(r'([A-Z]{1,3})([0-9]{1,6})', ident)
        if not m or int(m[2]) < 1:
            irregular.add(ident)
            continue
        row = 0
        for letter in m[1]:
            row = row * 26 + ord(letter) - 64
        groups.setdefault(len(m[2]), {})[(row, int(m[2]))] = ident
    result = []
    for width, mapping in sorted(groups.items()):
        remaining = set(mapping)
        while remaining:
            r, c = min(remaining)
            # Largest all-selected rectangle anchored at the first remaining well.
            # Bound the candidate width by the contiguous first-row run.
            max_c = c
            while (r, max_c+1) in remaining:
                max_c += 1
            best = (1, 1)
            for right in range(c, max_c+1):
                bottom = r
                while all((bottom+1, col) in remaining for col in range(c,right+1)):
                    bottom += 1
                candidate = (bottom-r+1, right-c+1)
                if (candidate[0]*candidate[1], candidate[0], candidate[1]) > (best[0]*best[1], best[0], best[1]):
                    best = candidate
            h, w = best
            if h*w >= 2:
                result.append(mapping[(r,c)]+':'+mapping[(r+h-1,c+w-1)])
            else:
                result.append(mapping[(r,c)])
            remaining.difference_update((rr,cc) for rr in range(r,r+h) for cc in range(c,c+w))
    return ','.join(result+sorted(irregular))


def tier_grid_signature(grid, meta):
    """Compare old enumerated and new compact projected grid metadata exactly."""
    available = {}
    for b in tier_blocks(meta):
        if b['role'] is not None:
            available.setdefault(b['role'], {})[b['name']] = [x[0] for x in b['cells']]
    result = {}
    for role, samples in grid.items():
        for sample, selectors in samples.items():
            values = set()
            for selector in selectors:
                for item in tier_selector_items(selector, available.get(role, {})):
                    if isinstance(item, str):
                        values.update((item, ident) for ident in available[role][item])
                    else:
                        values.update((item['name'], ident) for ident in item['ids'])
            result[(role,sample)] = values
    return result


def project_output_annotation_controls(wb, setup, cfg, explicit, meta, sheet, header, editable, literal, dropdown):
    """Use one ordered slot per mode role, not a hard-coded number of tiers."""
    from openpyxl.worksheet.datavalidation import DataValidation
    from openpyxl.workbook.defined_name import DefinedName
    from openpyxl.styles import Font, Alignment, PatternFill
    choices = ['sample.'+role for role in meta['annotation_roles']]
    fields = wb.create_sheet('_OutputAnnotationLists')
    fields.sheet_state = 'veryHidden'
    for i, value in enumerate(choices, 1): literal(fields.cell(i,1), value)
    if choices:
        dn = DefinedName('UD_OutputAnnotationRoles', attr_text=f"'_OutputAnnotationLists'!$A$1:$A${len(choices)}")
        if hasattr(wb.defined_names,'add'): wb.defined_names.add(dn)
        else: wb.defined_names.append(dn)
    def role_dropdown(ws, cell):
        if choices:
            dv=DataValidation(type='list',formula1='UD_OutputAnnotationRoles',allow_blank=True,showErrorMessage=True,errorTitle='Invalid annotation role',error='Choose a mode-defined sample role or clear the cell.')
            ws.add_data_validation(dv); dv.add(cell)
    def entry(ws, r, title, value, inherited, explanation):
        literal(ws.cell(r,1),title); editable(ws.cell(r,2),value)
        literal(ws.cell(r,3),inherited); literal(ws.cell(r,4),explanation)
        ws.cell(r,3).fill=PatternFill('solid',fgColor='E9EDF1')
        ws.cell(r,4).alignment=Alignment(wrap_text=True,vertical='top')
        ws.row_dimensions[r].height=40
    # This block is installed immediately after the routine output partitioning row.
    start=setup.max_row+1
    header(setup,start,['Read-name annotations','Override (edit)','Inherited value','Help / choices'])
    order=get(explicit,('read_names','annotation_order'))
    default_order=get(cfg,('read_names','annotation_order'),[])
    if order is not MISSING and (not isinstance(order,list) or len(order)>len(choices) or len(set(order))!=len(order) or any(v not in choices for v in order)):
        raise ValueError('Read-name annotation order is not valid for this mode')
    policy='Automatic' if order is MISSING else 'Custom' if order else 'None'
    r=start+1
    entry(setup,r,'Append annotations',policy,', '.join(default_order) or 'None','Automatic inherits the mode. None explicitly disables suffixes. Custom appends the selected fields in order.')
    dropdown(setup,setup.cell(r,2),['Automatic','None','Custom'])
    control={'policy':f'B{r}','slots':[],'choices':choices}
    for i in range(len(choices)):
        r+=1
        inherited=default_order[i] if i<len(default_order) else None
        value=order[i] if isinstance(order,list) and i<len(order) else None
        entry(setup,r,f'Append annotation {i+1}',value,inherited,'Select a sample tier. Leave unused trailing slots blank.')
        role_dropdown(setup,setup.cell(r,2)); control['slots'].append(f'B{r}')
    r+=1
    inherited_sep=get(cfg,('read_names','annotation_separator'),':')
    sep=get(explicit,('read_names','annotation_separator'))
    entry(setup,r,'Annotation separator',None if sep is MISSING else sep,inherited_sep,'Blank inherits. Separator must not occur inside an appended sample ID.')
    dropdown(setup,setup.cell(r,2),list(ANNOTATION_SEPARATORS));control['separator']=f'B{r}'
    # Display-only preview uses literal role placeholders, not sample identities.
    r+=1
    literal(setup.cell(r,1),'Read-name structure (example)')
    sep_expr=f'IF({control["separator"]}="",{json.dumps(inherited_sep)},{control["separator"]})'
    terms='&'.join(f'IF({coord}="","",{sep_expr}&"{{"&{coord}&"}}")' for coord in control['slots']) or '""'
    inherited_terms='&'.join(f'{sep_expr}&"{{{v}}}"' for v in default_order) or '""'
    setup.cell(r,2,f'="BARCODES:COUNTER"&IF({control["policy"]}="Custom",{terms},IF({control["policy"]}="None","",{inherited_terms}))')
    setup.cell(r,2).alignment=Alignment(wrap_text=True,vertical='center'); setup.row_dimensions[r].height=45
    literal(setup.cell(r,4),'Illustrative structure only; actual mode naming and sample values are used at execution.')
    meta['read_annotation_controls']=control
    # Alignment tags are configured independently of read-name suffixes and partitioning.
    ws=sheet('Alignment Tags','Optional SAM string tags for BAM and CRAM. Existing molecular tags are reserved. Blank rows add nothing; inherited tags remain in effect.',[19,34,22,40,55])
    ws.row_dimensions[2].height=45
    wb.move_sheet(ws,offset=wb.index(wb['Assay Settings'])+1-wb.index(ws))
    header(ws,4,['SAM tag (edit)','Annotation source (edit)','Inherited tag','Inherited source','Notes'])
    inherited=get(cfg,('output','alignment_tags'),{})
    explicit_tags=get(explicit,('output','alignment_tags'),{})
    projected={tag:definition for tag,definition in explicit_tags.items()
               if isinstance(definition,dict) and definition.get('source') in choices
               and not any(k!='source' and not k.startswith('_comment') for k in definition)}
    inherited_items=sorted(inherited.items())
    rows=max(len(choices),len(projected))+len(inherited_items)+1
    for i in range(rows):
        r=5+i; editable(ws.cell(r,1)); editable(ws.cell(r,2));role_dropdown(ws,ws.cell(r,2))
        if i<len(inherited_items):
            tag,definition=inherited_items[i]
            literal(ws.cell(r,3),tag);literal(ws.cell(r,4),definition.get('source',''))
            literal(ws.cell(r,5),'Existing tag — cannot replace a molecular tag here.')
    for i,(tag,definition) in enumerate(projected.items(),5):
        literal(ws.cell(i,1),tag);literal(ws.cell(i,2),definition['source'])
    ws.sheet_properties.tabColor='174C43'
    meta['alignment_annotation_controls']={'sheet':ws.title,'first_row':5,'last_row':4+rows,'choices':choices,'original':projected}
    return set(projected)


def import_output_annotation_controls(wb, meta, result, cfg):
    controls=meta.get('read_annotation_controls')
    if controls:
        ws=wb['Run Setup']; policy=cell_value(ws,controls['policy'])
        order=[cell_value(ws,coord) for coord in controls['slots']]
        selected=[v for v in order if v not in (None,'')]
        if policy not in (None,'','Automatic','None','Custom'):
            raise ValueError('Invalid read-name annotation policy')
        if policy=='Custom':
            if not selected or selected!=order[:len(selected)] or any(v not in controls['choices'] for v in selected) or len(set(selected))!=len(selected):
                raise ValueError('Custom read-name annotations require unique, contiguous mode-defined roles')
            put(result,('read_names','annotation_order'),selected)
        elif selected:
            raise ValueError('Select Custom before entering read-name annotation roles')
        elif policy=='None':
            put(result,('read_names','annotation_order'),[])
        separator=cell_value(ws,controls['separator'])
        if separator not in (None,''):
            if separator not in ANNOTATION_SEPARATORS: raise ValueError('Invalid read-name annotation separator')
            put(result,('read_names','annotation_separator'),separator)
    controls=meta.get('alignment_annotation_controls')
    if controls:
        ws=wb[controls['sheet']]; seen=set()
        inherited=get(cfg,('output','alignment_tags'),{})
        for row in range(controls['first_row'],controls['last_row']+1):
            tag=cell_value(ws,f'A{row}'); source=cell_value(ws,f'B{row}')
            if tag in (None,'') and source in (None,''): continue
            if not isinstance(tag,str) or not re.fullmatch(r'[A-Za-z][A-Za-z0-9]',tag) or tag=='RG':
                raise ValueError(f'Alignment Tags row {row}: enter a two-character SAM tag other than RG')
            if tag in seen: raise ValueError('Duplicate annotation alignment tag: '+tag)
            seen.add(tag)
            if source not in controls['choices']: raise ValueError(f'Alignment Tags row {row}: invalid annotation source')
            if tag in inherited and inherited[tag].get('source') not in controls['choices']:
                raise ValueError('Annotation tag conflicts with inherited molecular tag: '+tag)
            if get(result,('output','alignment_tags',tag)) is not MISSING:
                raise ValueError('Annotation tag conflicts with advanced tag override: '+tag)
            original=controls['original'].get(tag,{})
            definition=original if original.get('source')==source else {'source':source}
            put(result,('output','alignment_tags',tag),definition)



def generate(command,mode,out,explicit=None):
    from openpyxl import Workbook
    from openpyxl.styles import Font,PatternFill,Alignment,Protection
    from openpyxl.worksheet.datavalidation import DataValidation
    from openpyxl.formatting.rule import CellIsRule
    from openpyxl.utils import get_column_letter
    from openpyxl.comments import Comment
    explicit=copy.deepcopy(explicit or {})
    if 'modes' in explicit: raise ValueError('Generate one workbook per mode; multimode JSON reverse conversion is not supported')
    if Path(mode).suffix == '.json':
        if 'mode_file' in explicit:
            raise ValueError('Conflicting explicit mode files')
        explicit['mode_file']=str(Path(mode).resolve())
        mode=Path(mode).stem
    md,merged,cfg,root,idx=context(command,mode,explicit.get('mode_file'))
    wb=Workbook(); wb.remove(wb.active)
    wb.calculation.calcMode='auto'; wb.calculation.fullCalcOnLoad=True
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
    bs=sheet(SHEETS[1],'Choose All or Subset for each set. Mark Yes for subset wells. Leaving every set blank preserves inherited selection.',[22]+[19]*12)
    samples=sheet('Advanced Sample Rules','Optional: one row per sample rule. Blank role = unrestricted within active run whitelist. Use set names or set[A01,A02] / set[A01:A12].',[24]+[40]*max(1,len(cfg.get('barcodes',{}))))
    assay=sheet(SHEETS[3],'Advanced assay overrides only. Blank = inherit. Arrays and complex objects use JSON; @null explicitly clears a value.',[43,48,48,62,16,48])
    adv=sheet(SHEETS[4],'Core overrides only. Blank = inherit. Additional paths can be supplied in the extra JSON override row.',[43,48,48,62,16,48])
    ref=sheet(SHEETS[5],'Reference only: index set, registered ID and canonical sequence. Actual selection is on Barcode Selection.',[22,36,20,32])
    for s in (setup,assay,adv): header(s,4,['Parameter','Override (edit)','Inherited value','Help / choices','Type','JSON path']); s.column_dimensions['F'].hidden=True
    setup['A3']='Assay mode'; setup['B3']=mode; setup['B3'].font=Font(bold=True,color=dark)
    meta={'format':FORMAT,'mode':mode,'mode_sha256':digest(merged['modes'][0]['mode_source']),'global_sha256':digest(merged['global_source']),'indices':{},'fields':[],'blocks':[],'roles':[],'original_comments':{k:v for k,v in explicit.items() if k.startswith('_comment')},'schema_version':explicit.get('schema_version',MISSING) is not MISSING}
    source=Path(merged['modes'][0]['mode_source']).resolve()
    global_doc=json.loads(Path(merged['global_source']).read_text())
    installed=Path(global_doc.get('paths',{}).get('modes','modes'))
    if not installed.is_absolute(): installed=root/installed
    meta['mode_source']=str(source)
    if explicit.get('mode_file') or source.parent != installed.resolve():
        meta['mode_file']=str(source)
    setup['D3']='Mode source'
    literal(setup['E3'],str(source))
    setup['E3'].comment=Comment(str(source),'UniDex')
    header(ref,4,['Role','Index set','ID','Canonical sequence'])
    blockrow=4; refrow=5; covered=set(); roles=[]

    # Metadata-derived PCR input selection for Ultima.
    pcr_key = ("input", "ultima", "pcr_selection")
    threshold_key = ("input", "ultima", "minimum_reads")

    if cfg.get("input", {}).get("platform") == "ultima":
        compatible_key = ("input", "ultima", "compatible_indexes")
        inherited_selection = get(cfg, pcr_key)
        explicit_selection = get(explicit, pcr_key)
        compatible = get(explicit, compatible_key, get(cfg, compatible_key))
        identifier_column = get(explicit, ("input", "ultima", "identifier_column"),
                                get(cfg, ("input", "ultima", "identifier_column"), "ultima_id"))
        if compatible is MISSING:
            # Legacy modes: reflect the native automatic registry convention.
            names = sorted({p.stem for p in idx.iterdir() if p.is_file()
                            and p.suffix in ('.tsv','.txt') and p.stem.startswith('pcr_ultima_')})
        else:
            if not isinstance(compatible, list) or not compatible or not all(isinstance(x,str) and x for x in compatible) or len(set(compatible))!=len(compatible):
                raise ValueError('Ultima compatible_indexes must be a nonempty list of unique names or paths')
            names = list(compatible)
        selected = {}
        representable = True
        # An inherited explicit selection is displayed as inherited, not copied
        # into the run override unless the user changes the policy.
        if explicit_selection not in (MISSING, None):
            if not isinstance(explicit_selection,dict) or set(explicit_selection)!={'indexes'} or not isinstance(explicit_selection['indexes'],list) or not explicit_selection['indexes']:
                representable=False
            else:
                for item in explicit_selection['indexes']:
                    if isinstance(item,str): name,ids=item,None
                    elif isinstance(item,dict) and set(item)=={'name','ids'} and isinstance(item['name'],str) and isinstance(item['ids'],list) and item['ids'] and all(isinstance(x,str) for x in item['ids']) and len(set(item['ids']))==len(item['ids']): name,ids=item['name'],set(item['ids'])
                    else: representable=False; break
                    if name in selected: representable=False; break
                    if name not in names:
                        if compatible is not MISSING: raise ValueError('PCR selection outside compatible sets: '+name)
                        names.append(name)
                    selected[name]=ids
        # Also show inherited external sets in legacy modes.
        if compatible is MISSING and isinstance(inherited_selection,dict):
            for item in inherited_selection.get('indexes',[]):
                name=item if isinstance(item,str) else item.get('name') if isinstance(item,dict) else None
                if name and name not in names: names.append(name)
        paths=[index_file(idx,name).resolve() for name in names]
        if len(paths)!=len(set(paths)): raise ValueError('Duplicate physical PCR registry files')
        populations={name:pcr_registry(path,identifier_column) for name,path in zip(names,paths)}
        if representable:
            for name,ids in selected.items():
                if ids is not None and not ids<=set(populations[name]): raise ValueError('Unknown PCR well in '+name)
        if representable and names:
            # Preserve the original one-plate metadata shape for old clients;
            # multiple plates have independent All/Subset/Exclude controls.
            header(bs,blockrow,['Ultima PCR input','Policy','Selection','Selected count','Inherited policy'])
            choice=bs.cell(blockrow+1,3)
            default_policy=('Automatic' if inherited_selection in (MISSING,None) else None) if explicit_selection is MISSING else 'Automatic' if explicit_selection is None else 'All' if all(n in selected and selected[n] is None for n in names) else 'Subset'
            editable(choice,default_policy)
            dropdown(bs,choice,['Automatic','All','Subset'] if len(names)==1 else ['Automatic','All','Selected sets'])
            if len(names)>1 and default_policy=='Subset': choice.value='Selected sets'
            literal(bs.cell(blockrow+1,1),'PCR'); literal(bs.cell(blockrow+1,2),'All compatible sets')
            literal(bs.cell(blockrow+1,5),inherited_text(inherited_selection) if inherited_selection not in (MISSING,None) else 'Automatic')
            bs.row_dimensions[blockrow+1].height=40
            threshold_row=blockrow+2; threshold_cell=bs.cell(threshold_row,2)
            literal(bs.cell(threshold_row,1),'Minimum PCR reads'); editable(threshold_cell,text(get(explicit,threshold_key),'integer'),'integer')
            literal(bs.cell(threshold_row,3),get(cfg,threshold_key,1000000)); literal(bs.cell(threshold_row,4),'Inherited threshold')
            dv=DataValidation(type='whole',operator='greaterThanOrEqual',formula1=0,allow_blank=True); dv.showErrorMessage=True; bs.add_data_validation(dv); dv.add(threshold_cell)
            bs.merge_cells(start_row=threshold_row+1,start_column=1,end_row=threshold_row+1,end_column=13)
            bs.cell(threshold_row+1,1,'Automatic uses observed libraries and threshold. All requests every compatible well. '+('Subset: mark Yes for individual wells.' if len(names)==1 else 'Selected sets: choose All or Subset per plate; leave unused sets blank or Exclude.'))
            bs.cell(threshold_row+1,1).alignment=Alignment(wrap_text=True,vertical='center'); bs.row_dimensions[threshold_row+1].height=34
            settings={'choice':choice.coordinate,'threshold':threshold_cell.coordinate,'explicit_null':explicit_selection is None,'plates':[], 'compatible': None if compatible is MISSING else compatible, 'identifier_column':identifier_column, 'original_selection': None if explicit_selection is MISSING else explicit_selection}
            blockrow+=4
            for name,wells in populations.items():
                meta['indices'][name]=digest(index_file(idx,name))
                header(bs,blockrow,['PCR index set',name])
                bs.merge_cells(start_row=blockrow,start_column=2,end_row=blockrow,end_column=13)
                bs.cell(blockrow,2).alignment=Alignment(wrap_text=True,vertical='center'); bs.row_dimensions[blockrow].height=34
                literal(bs.cell(blockrow+1,1),'Plate selection'); literal(bs.cell(blockrow+1,2),'Selected count')
                plate_choice=None
                if len(names)>1:
                    plate_choice=bs.cell(blockrow+1,3); editable(plate_choice,('All' if selected[name] is None else 'Subset') if name in selected and choice.value=='Selected sets' else None); dropdown(bs,plate_choice,['All','Subset','Exclude'])
                cells=[]; chosen=selected.get(name) or set()
                grid_header=blockrow+2
                if (dimensions:=plate_dimensions(wells)):
                    letters,ncols=dimensions
                    for col in range(1,ncols+1): bs.cell(grid_header,col+1,col)
                    coords=[(f'{letter}{col:02d}',row,col+1) for row,letter in enumerate(letters,grid_header+1) for col in range(1,ncols+1)]
                    for row,letter in enumerate(letters,grid_header+1): bs.cell(row,1,letter)
                    end=grid_header+len(letters); count_range=f'B{grid_header+1}:{get_column_letter(ncols+1)}{end}'
                else:
                    coords=[(well,row,2) for row,well in enumerate(wells,grid_header+1)]
                    for well,row,col in coords: bs.cell(row,1,well)
                    end=grid_header+len(wells); count_range=f'B{grid_header+1}:B{end}'
                for well,row,col in coords:
                    if well not in wells: continue
                    entry=wells[well]; c=bs.cell(row,col); editable(c,'Yes' if well in chosen else None); dropdown(bs,c,['Yes','No'])
                    cells.append([well,c.coordinate])
                for col,label in [(5,'Ultima identity'),(6,'Primer name')]:
                    literal(ref.cell(4,col),label); ref.cell(4,col).font=Font(bold=True,color='FFFFFF'); ref.cell(4,col).fill=PatternFill('solid',fgColor=dark)
                ref.column_dimensions['E'].width=22; ref.column_dimensions['F'].width=34
                for well,entry in wells.items():
                    for col,value in enumerate(('PCR',name,well,entry['sequence'],entry[identifier_column],entry.get('primer_name','')),1): literal(ref.cell(refrow,col),value)
                    refrow+=1
                active=plate_choice.coordinate if plate_choice else choice.coordinate
                bs.cell(blockrow+1,4,f'=IF({choice.coordinate}="Automatic","Auto",IF(OR({choice.coordinate}="All",{active}="All"),{len(wells)},IF({active}="Subset",COUNTIF({count_range},"Yes"),0)))')
                bs.conditional_formatting.add(count_range,CellIsRule(operator='equal',formula=['"Yes"'],fill=PatternFill('solid',fgColor='A9D18E')))
                settings['plates'].append({'registry':name,'choice':plate_choice.coordinate if plate_choice else None,'cells':cells,'count_cell':bs.cell(blockrow+1,4).coordinate})
                blockrow=end+3
            if len(names)==1: settings.update(registry=names[0],cells=settings['plates'][0]['cells'])
            meta['pcr_selection']=settings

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
            if unique_ids and (dimensions:=plate_dimensions(ids)):
                letters,ncols=dimensions
                for col in range(1,ncols+1): bs.cell(blockrow+2,col+1,col)
                for r,letter in enumerate(letters,blockrow+3):
                    bs.cell(r,1,letter)
                    for col in range(1,ncols+1):
                        ident=f'{letter}{col:02d}'
                        if ident in ids:
                            c=bs.cell(r,col+1); editable(c); dropdown(bs,c,['Yes','No']); cells.append([ident,c.coordinate])
                end=blockrow+2+len(letters); count_range=f'B{blockrow+3}:{get_column_letter(ncols+1)}{end}'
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
    # Install the tier-based interface before exposing schema overrides.
    project_tier_grid(wb, bs, samples, cfg, explicit, meta, sheet, header, editable, literal, dropdown)
    # Reverse conversion preserves complex annotation definitions verbatim in advanced fields.
    # Structured sample sheet is for new rules, not silently rewriting existing rules.
    nodes=list(schema_nodes(root,cfg,explicit))
    # Dedicated controls own these paths; all unrelated advanced settings remain intact.
    projected_tags={tag for tag,definition in get(explicit,('output','alignment_tags'),{}).items()
                    if isinstance(definition,dict) and definition.get('source') in ['sample.'+r for r in meta['annotation_roles']]
                    and not any(k!='source' and not k.startswith('_comment') for k in definition)}
    nodes=[n for n in nodes if n[0] not in (('read_names','annotation_order'),('read_names','annotation_separator'))
           and not (len(n[0])>=3 and n[0][:2]==('output','alignment_tags') and n[0][2] in projected_tags)]
    if meta.get('projected_annotations') is not None:
        nodes=[(path,kind,opts,d,MISSING if path[0]=='annotations' else e,desc)
               for path,kind,opts,d,e,desc in nodes]

    if "pcr_selection" in meta:
        nodes = [
            n for n in nodes
            if n[0] != threshold_key
            and n[0][:len(pcr_key)] != pcr_key
        ]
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
                "from Advanced Sample Rules, an annotation "
                "file or JSON rules. If the Advanced Sample Rules "
                "sheet is populated, a blank override defaults "
                "to legacy sample partitioning. Tier labels alone do not change "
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
        if path==('output','partition_by'):
            actual=project_output_annotation_controls(wb,setup,cfg,explicit,meta,sheet,header,editable,literal,dropdown)
            if actual!=projected_tags: raise RuntimeError('Inconsistent projected alignment tags')

    # Human-readable output partitioning controls.
    choices = {
        "Automatic": None,
        "Single output per read type": [],
        "By sample": ["sample"],
        "By assay": ["mode"],
        "By assay and sample": ["mode", "sample"]
    }

    for role in cfg.get("barcodes", {}):
        choices[f"By sample.{role}"] = [f"sample.{role}"]
        choices[f"By assay and sample.{role}"] = ["mode", f"sample.{role}"]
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
            "Automatic inherits partitioning for tier annotations; legacy rules default to sample partitioning. "
            "Choose By sample.<role> for a tier, or Custom for combinations. "
            "Unassigned samples are retained. Choose Custom and use "
            "Custom partitioning in Advanced Settings."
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

        custom_row = adv.max_row + 1

        literal(adv.cell(custom_row, 1), "Custom partitioning")
        editable(
            adv.cell(custom_row, 2),
            text(current, "json") if selected == "Custom" else None,
            "json"
        )
        literal(
            adv.cell(custom_row, 4),
            'Only used when Custom is selected. '
            'Example: ["sample.index1","sample.index2"] or ["mode","sample","index1"]'
        )
        adv.cell(custom_row, 4).alignment = Alignment(
            wrap_text=True, vertical="top"
        )
        adv.row_dimensions[custom_row].height = 45

        meta["partition_dropdown"] = {
            "choices": choices,
            "custom_sheet": adv.title,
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
    for name in ("Sample Assignment", "Advanced Sample Rules", "Index Reference", "Alignment Tags"):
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

def parse_selection(value, available):
    """Resolve individual wells and inclusive rectangular plate ranges."""

    if not isinstance(value, str):
        raise ValueError("Sample selection must be text")

    def row_number(label):
        result = 0
        for char in label.upper():
            result = result * 26 + ord(char) - ord("A") + 1
        return result

    def row_label(number):
        result = ""
        while number:
            number, remainder = divmod(number - 1, 26)
            result = chr(ord("A") + remainder) + result
        return result

    def expand(segment):
        segment = segment.strip()

        if ":" not in segment:
            return [segment]

        a, b = (x.strip() for x in segment.split(":", 1))

        ma = re.fullmatch(r"([A-Za-z]+)(\d+)", a)
        mb = re.fullmatch(r"([A-Za-z]+)(\d+)", b)

        if not ma or not mb:
            raise ValueError("Invalid well range: " + segment)

        r1, r2 = row_number(ma[1]), row_number(mb[1])
        c1, c2 = int(ma[2]), int(mb[2])

        if r1 > r2 or c1 > c2 or c1 < 1:
            raise ValueError("Invalid range orientation: " + segment)

        if len(ma[2]) != len(mb[2]):
            raise ValueError("Inconsistent well numbering: " + segment)

        if (r2-r1+1) * (c2-c1+1) > 10000:
            raise ValueError("Well range exceeds supported size")

        width = len(ma[2])

        return [
            row_label(row) + str(col).zfill(width)
            for row in range(r1, r2+1)
            for col in range(c1, c2+1)
        ]

    result = []

    for token in value.split(";"):
        token = token.strip()

        m = re.fullmatch(
            r"([^\[\]]+)(?:\[([^\]]+)\])?", token
        )

        if not m:
            raise ValueError("Invalid barcode selection: " + token)

        name = m[1].strip()
        ids = available.get(name)

        if ids is None:
            raise ValueError("Unknown sample index set: " + name)

        if m[2] is None:
            result.append(name)
            continue

        chosen = []

        for segment in m[2].split(","):
            chosen.extend(expand(segment))

        unknown = set(chosen) - set(ids)

        if unknown:
            raise ValueError(
                "Unknown well(s) in " + name
                + ": " + ", ".join(sorted(unknown))
            )

        result.append({
            "name": name,
            "ids": list(dict.fromkeys(chosen))
        })

    return result


def import_workbook(path,command):
    from openpyxl import load_workbook
    from annotations import compile_samples, validate_sample_id
    path=Path(path).resolve(); original_bytes=path.read_bytes(); original_sha=hashlib.sha256(original_bytes).hexdigest(); wb=load_workbook(io.BytesIO(original_bytes),data_only=False,read_only=False)
    try:
        meta=json.loads(''.join(row[0] for row in wb['_UniDex'].iter_rows(values_only=True) if row[0]))
        if meta['format']!=FORMAT: raise ValueError('Unsupported UniDex workbook format')
        mode=meta['mode']; md,merged,cfg,root,idx=context(command,mode,meta.get('mode_file'))
        if digest(merged['modes'][0]['mode_source'])!=meta['mode_sha256']: raise ValueError('Assay definition changed; regenerate the workbook')
        if digest(merged['global_source'])!=meta['global_sha256']: print('UniDex WARNING: global defaults changed since workbook generation; current defaults apply',file=__import__('sys').stderr)
        for name,sha in meta['indices'].items():
            if digest(index_file(idx,name))!=sha: raise ValueError('Index set changed; regenerate workbook: '+name)
        result={'mode':mode,**meta.get('original_comments',{})}
        if 'mode_file' in meta: result['mode_file']=meta['mode_file']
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
                    custom = cell_value(
                        wb[settings.get("custom_sheet", sheet)],
                        settings["custom_cell"]
                    )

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

        tier_annotations = read_tier_grid(wb, meta) if meta.get('tier_grid') else {}
        if "pcr_selection" in meta:
            settings=meta['pcr_selection']; ws=wb['Barcode Selection']
            choice=cell_value(ws,settings['choice'])
            pcr_key=('input','ultima','pcr_selection'); threshold_key=('input','ultima','minimum_reads')
            threshold=decode(cell_value(ws,settings['threshold']),'integer')
            if threshold is not MISSING:
                if threshold is None or threshold<0: raise ValueError('Minimum PCR reads must be nonnegative')
                put(result,threshold_key,threshold)
            plates=settings.get('plates') or [{'registry':settings['registry'],'choice':None,'cells':settings['cells']}]
            chosen=[]
            for plate in plates:
                wells=[]
                for well,coord in plate['cells']:
                    v=cell_value(ws,coord)
                    if v not in (None,'','Yes','No'): raise ValueError('PCR well '+well+': expected Yes or No')
                    if v=='Yes': wells.append(well)
                plate_choice=cell_value(ws,plate['choice']) if plate['choice'] else choice
                if choice in (None,'','Automatic','All'):
                    if wells or (plate['choice'] and plate_choice not in (None,'')): raise ValueError('PCR: clear plate selections or choose Subset / Selected sets')
                    if choice=='All': chosen.append(plate['registry'])
                elif choice in ('Subset','Selected sets'):
                    if plate_choice in (None,'','Exclude'):
                        if wells: raise ValueError('PCR: choose Subset for marked wells')
                    elif plate_choice=='All':
                        if wells: raise ValueError('PCR: clear marked wells when choosing All')
                        chosen.append(plate['registry'])
                    elif plate_choice=='Subset':
                        if not wells: raise ValueError('PCR: select at least one well')
                        chosen.append({'name':plate['registry'],'ids':wells})
                    else: raise ValueError('PCR: invalid plate selection')
                else: raise ValueError('PCR: invalid selection policy')
            if choice=='Automatic':
                if settings.get('explicit_null') or get(cfg,pcr_key) not in (MISSING,None): put(result,pcr_key,None)
            elif choice in ('All','Subset','Selected sets'):
                if not chosen: raise ValueError('PCR: select at least one well or plate')
                selection={'indexes':chosen}
                # Preserve an unchanged native selection's order on reverse conversion.
                original=settings.get('original_selection')
                def normalized(obj):
                    return {item if isinstance(item,str) else item['name']: None if isinstance(item,str) else set(item['ids']) for item in obj['indexes']}
                if isinstance(original,dict) and normalized(original)==normalized(selection): selection=original
                put(result,pcr_key,selection)
            elif choice in (None,''):
                # Blank preserves the mode's inherited policy.
                pass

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
            if not isinstance(extra,dict) or set(extra)&{'run','mode','modes','mode_file','schema_version'}: raise ValueError('Additional overrides must be an object without run/mode selectors')
            merge_extra(result,extra)
        import_output_annotation_controls(wb,meta,result,cfg)
        if 'pcr_selection' in meta:
            settings=meta['pcr_selection']
            if 'compatible' in settings:
                effective=get(result,('input','ultima','compatible_indexes'),get(cfg,('input','ultima','compatible_indexes'),None))
                if effective!=settings['compatible']: raise ValueError('PCR compatible sets changed; regenerate the workbook from the revised mode or JSON')
                identifier=get(result,('input','ultima','identifier_column'),get(cfg,('input','ultima','identifier_column'),'ultima_id'))
                if identifier!=settings['identifier_column']: raise ValueError('PCR identifier column changed; regenerate the workbook from the revised mode or JSON')
        rules=[]; s=wb[meta.get('legacy_sample_sheet','Sample Assignment')]
        for row in range(5,s.max_row+1):
            sample=cell_value(s,f'A{row}'); values=[cell_value(s,f'{__import__("openpyxl").utils.get_column_letter(i+2)}{row}') for i in range(len(meta['roles']))]
            if not sample and not any(v not in (None,'') for v in values): continue
            if not isinstance(sample,str): raise ValueError(f'Sample Assignment row {row}: enter sample ID as text')
            validate_sample_id(sample)
            selected={role:{'indexes':parse_selection(v,available.get(role,{}))} for role,v in zip(meta['roles'],values) if v not in (None,'')}
            if not selected: raise ValueError(f'Sample Assignment row {row}: at least one role must be specified')
            rules.append((sample,selected))
        if rules:
            if tier_annotations: raise ValueError('Cannot combine tier annotations and Advanced Sample Rules')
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
        if tier_annotations:
            if result.get('annotations') or result.get('sample_id'):
                raise ValueError('Tier grid conflicts with explicit annotations/sample_id; clear advanced annotations first')
            if get(cfg,('annotations','enabled'),False) and get(cfg,('annotations','tiers'),{}):
                raise ValueError('Inherited tier annotations are not editable in the grid; use explicit native overrides')
            original=meta.get('projected_annotations')
            if original is not None and tier_grid_signature(tier_annotations,meta)==tier_grid_signature(meta.get('projected_grid',{}),meta):
                result['annotations']=original
            else:
                result['annotations']={**(original or {}),'enabled':True,'tiers':tier_annotations}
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
        out=a.output or a.convert.with_suffix('.xlsx'); data=json.loads(a.convert.read_text())
        from aggregate_runs import absolute_paths
        data=absolute_paths(data,a.convert.resolve())
        generate(command,data['mode'],out,data)
    else: p.error('Only .json and .xlsx are supported')
    print('UniDex configuration written: '+str(out.resolve()))
if __name__=='__main__':
    try: main()
    except Exception as e: raise SystemExit('ERROR: '+str(e))
