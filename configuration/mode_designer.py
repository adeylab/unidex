"""UniDex Excel assay designer: template, native build, and safe mode export."""
from __future__ import annotations
import argparse, copy, hashlib, json, os, re, subprocess, sys, tempfile
from pathlib import Path
from openpyxl import load_workbook
from openpyxl.styles import Font, PatternFill, Border, Side, Alignment, Protection
from excel_config import pcr_registry
from openpyxl.worksheet.datavalidation import DataValidation
from common import load

ROOT = Path(__file__).resolve().parent.parent
TEMPLATE = ROOT / 'configuration/templates/mode_designer.xlsx'
ROWS = {'R1':range(13,23), 'I1':range(25,35), 'I2':range(37,47), 'R2':range(49,59)}
MISSING = object()

def invoke(command, *args):
    p = subprocess.run([*command, *map(str,args)], capture_output=True, text=True)
    if p.returncode:
        raise ValueError(p.stderr.strip()+'\n'+p.stdout.strip())
    return json.loads(p.stdout)

def read(s, coord):
    c = s[coord]
    if c.data_type == 'f': raise ValueError(f'{s.title}!{coord}: formula not allowed')
    v = c.value
    return v.strip() if isinstance(v,str) else v

def fail(s, coord, msg):
    raise ValueError(f'{s.title}!{coord}: {msg}')

def string(s,c,required=False):
    v=read(s,c)
    if v in (None,''):
        if required: fail(s,c,'required text')
        return None
    if not isinstance(v,str): fail(s,c,'expected text')
    return v

def ident(s,c):
    v=string(s,c,True)
    if not re.fullmatch(r'[A-Za-z0-9_.-]+',v) or v in ('.','..') or v.startswith('_comment'):
        fail(s,c,'use a non-reserved name containing letters, numbers, _, . or -')
    return v

def integer(s,c,minimum=0):
    v=read(s,c)
    if v in (None,''): return None
    if isinstance(v,bool) or not re.fullmatch(r'[0-9]+',str(v)) or int(v)<minimum:
        fail(s,c,f'expected integer >= {minimum}')
    return int(v)

def choice(s,c,allowed,default=None):
    v=string(s,c)
    if v is None: return default
    options={x.lower():x for x in allowed}
    if v.lower() not in options: fail(s,c,'expected '+', '.join(allowed))
    return options[v.lower()]

def yes(s,c,default=None):
    v=choice(s,c,['Yes','No'],None)
    return default if v is None else v=='Yes'

def tokens(s,c,required=False):
    v=string(s,c,required)
    if v is None: return []
    out=[x.strip() for x in v.split(',')]
    if not all(out) or len(out)!=len(set(out)): fail(s,c,'empty or duplicate list entry')
    return out

def seqs(s,c):
    out=[x.upper() for x in tokens(s,c,True)]
    if not all(re.fullmatch('[ACGTN]+',x) for x in out) or len(set(out))!=len(out):
        fail(s,c,'expected unique DNA sequences separated by commas')
    return out

def optional(obj,key,value):
    if value is not None: obj[key]=value

def write(s,c,v):
    if v is None: return
    if isinstance(v,str) and len(v)>32767: fail(s,c,'value exceeds Excel cell length')
    s[c]=v
    if isinstance(v,str): s[c].data_type='s'

def list_text(v): return ','.join(v) if v else None

def strip_comments(obj):
    if isinstance(obj,dict): return {k:strip_comments(v) for k,v in obj.items() if not k.startswith('_comment')}
    if isinstance(obj,list): return [strip_comments(v) for v in obj]
    return obj

def digest(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def registry_context(command,global_path,index_dir):
    global_doc=load(global_path)
    root=Path(global_doc.get('paths',{}).get('indexes','indexes'))
    if not root.is_absolute(): root=ROOT/root
    idx=Path(index_dir).resolve() if index_dir else root.resolve()
    summary=invoke(command[:1],'--list-indexes','--json','--index-dir',idx)
    return idx, set(summary['index_sets']), bool(index_dir and idx!=root.resolve())

class Indexes:
    def __init__(self,command,idx,names,explicit,workbook):
        self.command=command; self.idx=idx; self.names=names; self.explicit=explicit
        self.parent=Path(workbook).resolve().parent; self.hashes={}
    def resolve(self,s,c):
        return self.resolve_tokens(s,c,tokens(s,c,True))
    def resolve_tokens(self,s,c,items):
        out=[]; paths=set()
        for token in items:
            if not isinstance(token,str) or not token: fail(s,c,'expected nonempty index name or path')
            if token in self.names:
                hits=[self.idx/(token+e) for e in ('.tsv','.txt') if (self.idx/(token+e)).is_file()]
                if len(hits)!=1: fail(s,c,'ambiguous or missing registry index '+token)
                path=hits[0].resolve(); name=str(path) if self.explicit else token
            else:
                path=Path(token).expanduser()
                if not path.is_absolute(): path=self.parent/path
                path=path.resolve(); name=str(path)
                if not path.is_file(): fail(s,c,'unknown registered index or missing file: '+token)
            try: invoke(self.command[:1],'--index-info',name,'--index-dir',self.idx,'--json')
            except ValueError as e: fail(s,c,str(e))
            if path in paths: fail(s,c,'duplicate physical index source: '+str(path))
            paths.add(path); self.hashes[str(path)]=digest(path); out.append(name)
        if len(set(out))!=len(out): fail(s,c,'duplicate resolved index source')
        return out


def personal_mode_directory():
    return Path.home() / "unidex_modes"


def official_mode_directories(global_path):
    """Protect both the installation registry and active configured registry."""
    directories = {ROOT / "modes"}

    for config in {ROOT / "unidex.json", Path(global_path).resolve()}:
        if config.is_file():
            doc = load(config)
            path = Path(doc.get("paths", {}).get("modes", "modes"))
            if not path.is_absolute():
                path = ROOT / path
            directories.add(path)

    return {path.resolve() for path in directories}


def mode_destination(name, requested, global_path):
    personal = personal_mode_directory()

    out = (
        Path(requested).expanduser()
        if requested is not None
        else personal / (name + ".json")
    )

    if out.suffix != ".json" or out.stem != name:
        raise ValueError(
            "Output JSON filename must match mode name: "
            + name + ".json"
        )

    resolved = out.resolve()
    official_dirs = official_mode_directories(global_path)

    # Check both the specified location and its resolved location.
    for directory in official_dirs:
        if (
            resolved.is_relative_to(directory)
            or out.absolute().is_relative_to(directory)
        ):
            raise ValueError(
                "Cannot build into the official UniDex mode registry: "
                + str(directory)
                + ". Build into your personal or project mode directory."
            )

    if out.exists() or out.is_symlink():
        raise FileExistsError(str(out))

    for directory in official_dirs:
        if (directory / (name + ".json")).is_file():
            print(
                "UniDex WARNING: " + name
                + " is already an official mode. "
                "Name-based selection will use the official mode. "
                "Choose a distinct experimental name or use an "
                "explicit JSON path.",
                file=sys.stderr
            )
            break

    configured = {
        Path(item).expanduser().resolve()
        for item in os.environ.get("UNIDEX_MODE_PATH", "").split(":")
        if item
    }

    if resolved.parent not in configured:
        print(
            "UniDex WARNING: output directory is not in UNIDEX_MODE_PATH: "
            + str(resolved.parent)
            + ". Use an explicit mode file path or add this directory "
            "to UNIDEX_MODE_PATH.",
            file=sys.stderr
        )

    return out


def personal_mode_notice(sheet):
    sheet["A2"] = (
        "PERSONAL MODE DEVELOPMENT: Build new and modified assays "
        "into ~/unidex_modes or your own project mode directory. "
        "The official UniDex registry is maintained centrally. "
        "New modes require qualification, empirical validation "
        "and maintainer approval before promotion."
    )

    sheet["A2"].fill = PatternFill("solid", fgColor="FFF2CC")
    sheet["A2"].font = Font(
        bold=True, color="624A15", size=11
    )
    sheet["A2"].alignment = Alignment(
        wrap_text=True, vertical="center"
    )
    sheet.row_dimensions[2].height = 48

    sheet.merge_cells("A3:K3")
    sheet["A3"] = (
        '=IF(B5="","Recommended destination: ~/unidex_modes/",'
        '"Recommended destination: ~/unidex_modes/"&B5&".json")'
    )
    sheet["A3"].font = Font(
        italic=True, color="64748B", size=11
    )
    sheet["A3"].fill = PatternFill("solid", fgColor="F3F5F7")
    sheet["A3"].alignment = Alignment(vertical="center")
    sheet.row_dimensions[3].height = 24


def platform_layout(wb, platform, names):
    s=wb['Mode Designer']
    write(s,'B6',platform.title())
    s['B7']='=IF(COUNTA(C49:C58)>0,"Paired-end","Single-end")' if platform=='illumina' else 'Single-end'
    s['B6'].fill=s['B7'].fill=PatternFill('solid',fgColor='E9EDF1')
    for c in ('B6','B7'): s[c].protection=Protection(locked=True)
    for dv in list(s.data_validations.dataValidation):
        if str(dv.sqref) in ('B6','B7'): s.data_validations.dataValidation.remove(dv)
    s['A84']='Blank sections are not expected inputs. R1 is required; input layout follows populated R2. Discard consumes a fixed number of bases; trim acts on assembled output.' if platform=='illumina' else 'Current Ultima input supports R1 only. PCR settings are on the Ultima PCR sheet. Blank slots are unused.'
    # Only editable inputs are unlocked. Fixed stream/order labels remain locked.
    editable=['B5','B8','H5','F62','G62','H62','B72','B73']
    allowed=ROWS if platform=='illumina' else {'R1':ROWS['R1']}
    for rows in allowed.values():
        editable += [f'{c}{row}' for row in rows for c in 'CDEFGHIJK']
    if platform=='ultima':
        editable += [f'{c}{row}' for row in range(62,65) for c in 'ABCDE']
        for row in [*range(23,60),70,80,81,82]: s.row_dimensions[row].hidden=True
    else:
        for row in range(62,65):
            for col in 'ABCDE': s[f'{col}{row}'].fill=PatternFill('solid',fgColor='E9EDF1')
        wb['Component Options'].row_dimensions[50].hidden=True
    for row in ([69] if platform=='ultima' else [69,70]):
        editable += [f'{c}{row}' for c in 'FGHIJ']
    for row in (range(77,80) if platform=='ultima' else range(77,83)):
        editable += [f'{c}{row}' for c in 'DEFGHIK']
    for coord in editable: s[coord].protection=Protection(locked=False)
    s.protection.sheet=True
    s.protection.selectLockedCells=False; s.protection.selectUnlockedCells=False
    if platform!='ultima':
        s['A60']='03  /  Read naming'
        for col in 'ABCDE': s[f'{col}61']=None
        for row in (63,64): s.row_dimensions[row].hidden=True
        return
    s['A65']='PCR metadata roles do not occupy read slots. Define compatible PCR index sets and defaults on the Ultima PCR sheet. Naming order may reference sequence and metadata roles.'
    s['A65'].alignment=Alignment(wrap_text=True,vertical='center'); s.row_dimensions[65].height=30
    p=wb.create_sheet('Ultima PCR',1); p.sheet_view.showGridLines=False
    p.merge_cells('A1:D1'); p['A1']='UNIDEX / ULTIMA PCR INPUT POPULATIONS'
    p['A1'].fill=PatternFill('solid',fgColor='174C43'); p['A1'].font=Font(bold=True,color='FFFFFF',size=16); p.row_dimensions[1].height=32
    p.merge_cells('A2:D2'); p['A2']='PCR identities are vendor metadata, not inline sequence reads. Choose compatible sets here; select individual wells in the run configuration.'
    p['A2'].alignment=Alignment(wrap_text=True,vertical='center'); p.row_dimensions[2].height=38
    for col,width in zip('ABCD',(30,64,38,23)): p.column_dimensions[col].width=width
    fields=[(5,'Compatible PCR index sets','Comma-separated registered names or external TSV paths. Blank uses legacy automatic registry discovery.'),(6,'Default selection policy','Blank inherits; Automatic discovers libraries; All explicitly requests all compatible wells; Custom preserves an explicit JSON selection.'),(7,'Minimum reads','Automatic discovery only; blank inherits the installation threshold.'),(8,'Identifier metadata column','Blank inherits ultima_id.'),(9,'Custom PCR selection (JSON)','Only for Custom policy. Advanced native selection object; normally choose wells in the run workbook.')]
    for row,label,helptext in fields:
        p.cell(row,1,label); p.cell(row,3,helptext); p.merge_cells(start_row=row,start_column=3,end_row=row,end_column=4)
        p.cell(row,3).alignment=Alignment(wrap_text=True,vertical='center'); p.row_dimensions[row].height=48
        c=p.cell(row,2); c.fill=PatternFill('solid',fgColor='E5F2E6'); c.alignment=Alignment(wrap_text=True,vertical='center'); c.protection=Protection(locked=False)
    # Match the primary Mode Designer worksheet aesthetics.
    from copy import copy as copy_style

    p.sheet_view.showGridLines = False
    p.sheet_properties.tabColor = '174C43'

    # Consistent section header.
    for col in 'ABCD':
        p[f'{col}4']._style = copy_style(s['A12']._style)

    p['A4'] = 'Parameter'
    p['B4'] = 'Configuration'
    p.merge_cells('C4:D4')
    p['C4'] = 'Description / guidance'
    p.row_dimensions[4].height = 25

    # Reuse the established template styles.
    for row in range(5, 10):
        p[f'A{row}']._style = copy_style(s['A13']._style)
        p[f'B{row}']._style = copy_style(s['C13']._style)

        p[f'A{row}'].protection = Protection(locked=True)
        p[f'B{row}'].protection = Protection(locked=False)

        for col in 'ABCD':
            c = p[f'{col}{row}']
            c.border = Border(
                left=Side(style='thin', color='D5DDD9'),
                right=Side(style='thin', color='D5DDD9'),
                top=Side(style='thin', color='D5DDD9'),
                bottom=Side(style='thin', color='D5DDD9')
            )

        p[f'A{row}'].font = Font(
            name='Calibri', size=11, bold=True, color='174C43'
        )
        p[f'A{row}'].alignment = Alignment(
            wrap_text=True, vertical='center'
        )

        p[f'B{row}'].alignment = Alignment(
            wrap_text=True, vertical='center'
        )

        p[f'C{row}'].font = Font(
            name='Calibri', size=11, color='475569'
        )
        p[f'C{row}'].fill = PatternFill(
            'solid', fgColor='F3F5F7'
        )
        p[f'C{row}'].alignment = Alignment(
            wrap_text=True, vertical='center'
        )

    p['A1']._style = copy_style(s['A1']._style)
    p['A1'].alignment = Alignment(vertical='center')

    p['A2'].font = Font(
        name='Calibri', size=11, color='475569'
    )

    p.freeze_panes = 'B5'
    p.row_dimensions[6].height = 58
    p.row_dimensions[9].height = 58

    names=sorted(n for n in names if n.startswith('pcr_ultima_'))
    for row,name in enumerate(names,1): write(p,f'AA{row}',name)
    p.column_dimensions['AA'].hidden=True
    if names:
        dv=DataValidation(type='list',formula1=f'$AA$1:$AA${len(names)}',allow_blank=True); dv.showErrorMessage=False; p.add_data_validation(dv); dv.add('B5')
    dv=DataValidation(type='list',formula1='"Automatic,All,Custom"',allow_blank=True); dv.showErrorMessage=True; p.add_data_validation(dv); dv.add('B6')
    p.protection.sheet=True; p.protection.selectLockedCells=False; p.protection.selectUnlockedCells=False


def pcr_settings(wb,indexes):
    if 'Ultima PCR' not in wb.sheetnames: return {}
    p=wb['Ultima PCR']; result={}
    identifier=string(p,'B8')
    if identifier: result['identifier_column']=identifier
    threshold=integer(p,'B7')
    if threshold is not None: result['minimum_reads']=threshold
    def validate_population(names,coord):
        populations={}
        for name in names:
            path=(next((indexes.idx/(name+ext) for ext in ('.tsv','.txt') if (indexes.idx/(name+ext)).is_file()),None) if name in indexes.names else Path(name))
            try: populations[name]=pcr_registry(path,identifier or 'ultima_id')
            except Exception as exc: fail(p,coord,str(exc))
        return populations
    if read(p,'B5') not in (None,''):
        names=indexes.resolve(p,'B5'); result['compatible_indexes']=names
        validate_population(names,'B5')
    policy=choice(p,'B6',['Automatic','All','Custom'])
    raw=string(p,'B9')
    if policy=='Automatic': result['pcr_selection']=None
    elif policy=='All':
        if not result.get('compatible_indexes'): fail(p,'B5','All requires compatible PCR sets')
        result['pcr_selection']={'indexes':result['compatible_indexes']}
    elif policy=='Custom':
        if not raw: fail(p,'B9','Custom policy requires selection JSON')
        try: selection=strip_comments(json.loads(raw))
        except ValueError as exc: fail(p,'B9',str(exc))
        if not isinstance(selection,dict) or set(selection)!={'indexes'} or not isinstance(selection['indexes'],list) or not selection['indexes']:
            fail(p,'B9','Expected PCR selection object with indexes')
        raw_names=[]
        for item in selection['indexes']:
            if isinstance(item,str): raw_names.append(item)
            elif isinstance(item,dict) and set(item)=={'name','ids'} and isinstance(item['name'],str) and isinstance(item['ids'],list) and item['ids'] and all(isinstance(x,str) for x in item['ids']) and len(set(item['ids']))==len(item['ids']): raw_names.append(item['name'])
            else: fail(p,'B9','Expected index name or name/ids subset')
        names=indexes.resolve_tokens(p,'B9',raw_names)
        populations=validate_population(names,'B9')
        if result.get('compatible_indexes') and not set(names)<=set(result['compatible_indexes']): fail(p,'B9','PCR selection outside compatible sets')
        entries=[]
        for name,item in zip(names,selection['indexes']):
            if isinstance(item,str): entries.append(name)
            else:
                if not set(item['ids'])<=set(populations[name]): fail(p,'B9','Unknown PCR well in '+name)
                entries.append({'name':name,'ids':item['ids']})
        result['pcr_selection']={'indexes':entries}
    if raw and policy!='Custom': fail(p,'B9','Custom selection requires Custom policy')
    return result


def workbook_template(names, platform=None):
    wb=load_workbook(TEMPLATE)
    s=wb['Design Template']
    for other in list(wb.worksheets):
        if other!=s: wb.remove(other)
    s.title='Mode Designer'
    s['A2']='Green cells = editable. Blank settings inherit defaults. One output read per retained insert; end adapter is a boundary, not a consumed segment.'
    s['A84']='Blank read slots are unused. Insert must consume the remaining read; one insert per output. Optional structural components and required distal adapters are not supported.'
    for dv in s.data_validations.dataValidation:
        if dv.formula1=='"Required,Optional,Start anchored,Read end,Adapter or read end,Adapter required"':
            dv.formula1='"Required,Start anchored,Read end,Adapter or read end"'
        if str(dv.sqref)=='D62:D64': dv.formula1='"Yes"'
        if str(dv.sqref)=='E62:E64': dv.formula1='"ID"'
    for r,n in enumerate(sorted(names),1): write(s,f'AA{r}',n)
    s.column_dimensions['AA'].hidden=True
    if names:
        dv=DataValidation(type='list',formula1=f'$AA$1:$AA${len(names)}',allow_blank=True)
        dv.showErrorMessage=False; dv.promptTitle='Registered index sets'; dv.prompt='Choose a set or type comma-separated sets or paths.'; dv.showInputMessage=True
        s.add_data_validation(dv)
        for rows in ROWS.values(): dv.add(f'F{rows.start}:F{rows.stop-1}')
    adv=wb.create_sheet('Component Options')
    adv.sheet_view.showGridLines=False; adv.freeze_panes='B5'
    adv.merge_cells('A1:D1'); adv['A1']='UNIDEX / OPTIONAL COMPONENT SETTINGS'
    adv['A1'].font=Font(size=16,bold=True,color='FFFFFF'); adv['A1'].fill=PatternFill('solid',fgColor='174C43'); adv.row_dimensions[1].height=30
    adv.merge_cells('A2:D2'); adv['A2']='Use the component ID from Mode Designer. Leave blank to inherit. Compatible indexes list the complete allowed population; minimum overlap applies to adapters.'; adv['A2'].alignment=Alignment(wrap_text=True); adv.row_dimensions[2].height=36
    edge=Side(style='thin',color='A3ADB5'); border=Border(left=edge,right=edge,top=edge,bottom=edge)
    for i,(h,w) in enumerate(zip(['Component ID','Adapter minimum overlap','Compatible index sets / paths','Barcode representation'],[27,25,70,30]),1):
        c=adv.cell(4,i,h); c.font=Font(bold=True,color='FFFFFF'); c.fill=PatternFill('solid',fgColor='174C43'); c.alignment=Alignment(wrap_text=True); c.border=border
        adv.column_dimensions[c.column_letter].width=w
    for row in adv.iter_rows(min_row=5,max_row=44,max_col=4):
        for c in row: c.fill=PatternFill('solid',fgColor='E5F2E6'); c.border=border; c.alignment=Alignment(wrap_text=True,vertical='top')
    dv=DataValidation(type='list',formula1='"sequence,canonical_sequence,observed_sequence,id,qualified_id"',allow_blank=True); dv.showErrorMessage=True; adv.add_data_validation(dv); dv.add('D5:D44')
    adv.merge_cells('A47:D47'); adv['A47']='Optional mode-wide settings'; adv['A47'].fill=PatternFill('solid',fgColor='174C43'); adv['A47'].font=Font(bold=True,color='FFFFFF')
    for r,label,helptext in [(48,'Read-name style','Blank: legacy unless custom naming settings are supplied.'),(49,'Read-name template','Custom example: {barcodes}:{counter}'),(50,'Automatic Ultima PCR','Blank/Yes: add PCR RG metadata when no metadata role is supplied. No: suppress.'),(51,'Write failed reads','Blank inherits global setting.'),(52,'Write unassigned reads','Blank inherits global setting.')]:
        adv.cell(r,1,label); adv.cell(r,3,helptext); adv.cell(r,3).alignment=Alignment(wrap_text=True); adv.row_dimensions[r].height=28
        for c in adv[r][:4]: c.border=border
        adv.cell(r,2).fill=PatternFill('solid',fgColor='E5F2E6')
    for formula,coords in [('"legacy,custom"','B48'),('"Yes,No"','B50:B52')]:
        dv=DataValidation(type='list',formula1=formula,allow_blank=True); dv.showErrorMessage=True; adv.add_data_validation(dv); dv.add(coords)
    tags=wb.create_sheet('Alignment Tags')
    tags.sheet_view.showGridLines=False; tags.freeze_panes='B5'
    tags.merge_cells('A1:E1'); tags['A1']='UNIDEX / OPTIONAL ALIGNMENT TAGS'; tags['A1'].font=Font(size=16,bold=True,color='FFFFFF'); tags['A1'].fill=PatternFill('solid',fgColor='174C43'); tags.row_dimensions[1].height=30
    tags.merge_cells('A2:E2'); tags['A2']='Optional BAM/CRAM tag bindings. Use Barcode, Barcode combination, or Constant. Enter role IDs separated by commas, or the constant value. Read-name settings are independent.'; tags['A2'].alignment=Alignment(wrap_text=True); tags.row_dimensions[2].height=36
    for i,(h,w) in enumerate(zip(['Tag','Source','Roles / constant value','Representation','Separator'],[12,28,65,28,20]),1):
        c=tags.cell(4,i,h); c.font=Font(bold=True,color='FFFFFF'); c.fill=PatternFill('solid',fgColor='174C43'); c.border=border; tags.column_dimensions[c.column_letter].width=w
    for row in tags.iter_rows(min_row=5,max_row=24,max_col=5):
        for c in row: c.fill=PatternFill('solid',fgColor='E5F2E6'); c.border=border; c.alignment=Alignment(wrap_text=True,vertical='top'); c.number_format='@'
    for formula,coords in [('"Barcode,Barcode combination,Constant"','B5:B24'),('"sequence,canonical_sequence,observed_sequence,id,qualified_id"','D5:D24')]:
        dv=DataValidation(type='list',formula1=formula,allow_blank=True); dv.showErrorMessage=True; tags.add_data_validation(dv); dv.add(coords)
    personal_mode_notice(s)
    if platform: platform_layout(wb, platform, names)
    return wb

def parse(wb,indexes,profiles):
    s=wb['Mode Designer']; a=wb['Component Options']
    name=ident(s,'B5'); platform=choice(s,'B6',['Illumina','Ultima'])
    if platform is None: fail(s,'B6','select platform')
    if platform=='Ultima':
        for stream in ('I1','I2','R2'):
            for row in ROWS[stream]:
                if any(read(s,f'{col}{row}') not in (None,'') for col in 'CDEFGHIJK'):
                    fail(s,f'C{row}','current Ultima profile supports R1 only')
    fmt=choice(s,'B8',['FASTQ','BAM','CRAM'])
    mode={'schema_version':1,'name':name,'input':copy.deepcopy(profiles[platform.lower()]['input']), 'barcodes':{},'adapters':{},'read_structure':{},'output_reads':{},'trimming':{},'read_names':{},'output':{}}
    optional(mode,'description',string(s,'H5'))
    bc=mode['barcodes']; ad=mode['adapters']; structure=mode['read_structure']; seen=set(); types={}
    for stream,rows in ROWS.items():
        components=[]; gap=False
        for r in rows:
            c=lambda col:f'{col}{r}'
            typ=choice(s,c('C'),['Barcode','Adapter','Insert','Discard','End adapter','UMI'])
            if typ is None:
                if any(read(s,c(x)) not in (None,'') for x in 'DEFGHIJK'): fail(s,c('C'),'component fields without type')
                gap=True; continue
            if gap: fail(s,c('C'),'unused slots must follow all components in a read')
            if read(s,c('A'))!=stream or read(s,c('B'))!=r-rows.start+1: fail(s,c('A'),'read/order label changed')
            id=ident(s,c('D'))
            if id in seen: fail(s,c('D'),'duplicate component ID')
            seen.add(id); types[id]=typ
            length=read(s,c('E')); policy=choice(s,c('K'),['Required','Start anchored','Read end','Adapter or read end'])
            group=string(s,c('J'))
            metric=choice(s,c('G'),['Exact','Hamming','Edit'])
            dist=integer(s,c('H')); rc=yes(s,c('I'))
            if components and components[-1]['type']=='insert' and typ!='End adapter': fail(s,c('C'),'only End adapter may follow an insert')
            if typ=='End adapter' and (not components or components[-1]['type']!='insert' or components[-1].get('end',{}).get('adapter')): fail(s,c('C'),'End adapter must immediately follow an insert')
            comp={'type':typ.lower(),'id':id}
            if group: comp['joint_group']=group
            if policy=='Start anchored':
                if components: fail(s,c('K'),'start anchoring only applies to first component')
                comp['search']={'method':'anchored','position':'start'}
            if typ in ('Barcode','Adapter','End adapter'):
                match={}
                if metric: match['distance_metric']=metric.lower()
                if metric=='Exact':
                    if dist not in (None,0): fail(s,c('H'),'exact matching requires zero edits')
                    dist=0
                optional(match,'max_distance',dist)
                if typ=='Barcode':
                    d={'indexes':indexes.resolve(s,c('F'))}; optional(d,'reverse_complement',rc)
                    if match: d['matching']=match
                    bc[id]=d
                    if length not in (None,'','Auto','auto'): comp['length']=integer(s,c('E'),1)
                    if policy not in (None,'Required','Start anchored'): fail(s,c('K'),'invalid barcode policy')
                else:
                    if rc is not None: fail(s,c('I'),'adapter sequences must be in sequencing orientation')
                    sequences=seqs(s,c('F'))
                    if length not in (None,'','Auto','auto') and any(len(x)!=integer(s,c('E'),1) for x in sequences): fail(s,c('E'),'adapter length must agree with all sequences; otherwise leave blank')
                    ad[id]={'sequences':sequences}
                    if match: ad[id]['matching']=match
                    if typ=='End adapter':
                        if group or policy: fail(s,c('K'),'end adapter cannot have a structural group or policy')
                        if components[-1].get('end',{}).get('method')=='read_end': fail(s,c('C'),'insert explicitly specifies Read end')
                        components[-1]['end']={'method':'adapter_or_read_end','adapter':id}
                        continue
                    if policy not in (None,'Required','Start anchored'): fail(s,c('K'),'invalid adapter policy')
                    if policy=='Required': comp['required']=True
            else:
                if any(x is not None for x in (metric,dist,rc)) or read(s,c('F')) not in (None,''): fail(s,c('F'),'matching settings only apply to barcodes/adapters')
                if typ=='Insert':
                    if length not in (None,'','Remaining','remaining'): fail(s,c('E'),'insert length must be Remaining')
                    if policy=='Read end': comp['end']={'method':'read_end'}
                    elif policy=='Adapter or read end': comp['end']={'method':'adapter_or_read_end'}
                    elif policy not in (None,'Required','Start anchored'): fail(s,c('K'),'invalid insert policy')
                else:
                    comp['length']=integer(s,c('E'),1)
                    if comp['length'] is None: fail(s,c('E'),'fixed length required')
                    if policy not in (None,'Required','Start anchored'): fail(s,c('K'),'invalid fixed component policy')
            components.append(comp)
        for comp in components:
            if comp.get('end',{}).get('method')=='adapter_or_read_end' and 'adapter' not in comp['end']: fail(s,f'C{rows.start}','insert requires following End adapter')
        if components: structure[stream]=components
    if 'R1' not in structure: fail(s,'C13','R1 architecture is required')
    inferred='Paired-end' if 'R2' in structure else 'Single-end'
    if platform=='Ultima' and set(structure)!={'R1'}: fail(s,'B6','current Ultima profile supports R1 only')
    mode['input']['layout']='paired_end' if inferred=='Paired-end' else 'single_end'
    mode['input']['required_streams']=list(structure)
    if platform=='Ultima':
        settings=pcr_settings(wb,indexes)
        if settings: mode['input']['ultima']=settings
    elif 'Ultima PCR' in wb.sheetnames: fail(s,'B6','Ultima PCR sheet is incompatible with Illumina')
    if fmt: mode['output']['format']=fmt.lower()
    # Metadata roles and read naming are independent, even if sharing a visual table.
    for r in range(62,65):
        role=string(s,f'A{r}')
        if not role:
            if any(read(s,f'{c}{r}') not in (None,'') for c in 'BCDE'): fail(s,f'A{r}','metadata role is required')
            continue
        role=ident(s,f'A{r}')
        if role in seen: fail(s,f'A{r}','duplicate role/component ID')
        seen.add(role)
        if platform!='Ultima': fail(s,f'B{r}','alignment RG metadata requires Ultima profile')
        source=choice(s,f'B{r}',['Alignment tag']); tag=string(s,f'C{r}',True)
        if source!='Alignment tag' or tag!='RG': fail(s,f'B{r}','only alignment tag RG is supported')
        if yes(s,f'D{r}',True) is False: fail(s,f'D{r}','optional metadata roles are not supported')
        if choice(s,f'E{r}',['ID'], 'ID')!='ID': fail(s,f'E{r}','metadata representation must be ID')
        bc[role]={'source':{'type':'alignment_tag','tag':'RG','validate_against_manifest':True},'matching':{'distance_metric':'exact','max_distance':0},'output_representation':'id'}
    if platform=='Ultima' and not any(d.get('source',{}).get('type')=='alignment_tag' for d in bc.values()) and yes(a,'B50',True):
        if 'PCR' in seen: fail(a,'B50','automatic PCR role conflicts with component PCR')
        bc['PCR']={'source':{'type':'alignment_tag','tag':'RG','validate_against_manifest':True},'matching':{'distance_metric':'exact','max_distance':0},'output_representation':'id'}
    if not bc: fail(s,'C13','at least one barcode role is required by the current designer')
    for r in range(63,65):
        if any(read(s,f'{c}{r}') not in (None,'') for c in 'FGH'): fail(s,f'F{r}','read naming settings belong on row 62')
    default_order=[k for k,v in bc.items() if v.get('source',{}).get('type')=='alignment_tag']+[k for k,v in bc.items() if v.get('source',{}).get('type')!='alignment_tag']
    order=tokens(s,'F62') or default_order
    if not set(order)<=set(bc): fail(s,'F62','read-name order contains an unknown barcode role')
    names=mode['read_names']; names['barcode_order']=order
    separator=string(s,'G62'); counter=choice(s,'H62',['mode','run','sample','barcode_combination'])
    template=string(a,'B49'); style=choice(a,'B48',['legacy','custom'])
    if style is None: style='custom' if separator is not None or counter is not None or template else 'legacy'
    names['style']=style; optional(names,'barcode_separator',separator); optional(names,'counter_scope',counter)
    if style=='custom': names['template']=template or '{barcodes}:{counter}'
    elif template: fail(a,'B49','template requires custom naming style')
    mode['assignment']={'required_barcodes':list(bc),'ambiguous_boundary':'reject'}
    insert_ids={id for id,typ in types.items() if typ=='Insert'}; output_ids=[]
    for r,read_name in ((69,'R1'),(70,'R2')):
        members=tokens(s,f'F{r}')
        trims={}
        for col,key in [('G','trim_5prime'),('H','trim_3prime'),('I','minimum_length'),('J','maximum_length')]: optional(trims,key,integer(s,f'{col}{r}'))
        if not members:
            if trims: fail(s,f'F{r}','trimming requires output insert')
            continue
        if len(members)!=1 or members[0] not in insert_ids: fail(s,f'F{r}','one recognized insert is required per output')
        output_ids.extend(members); mode['output_reads'][read_name]={'components':members}
        if trims: mode['trimming'][read_name]=trims
    if 'R1' not in mode['output_reads'] or set(output_ids)!=insert_ids or len(output_ids)!=len(set(output_ids)):
        fail(s,'F69','R1 output required; every insert must appear in exactly one output')
    partition=tokens(s,'B72'); filename=string(s,'B73')
    if partition: mode['output']['partition_by']=partition
    optional(mode['output'],'filename_template',filename)
    for r,key in [(51,'write_failed'),(52,'write_unassigned')]: optional(mode['output'],key,yes(a,f'B{r}'))
    for base,read_name in [(77,'R1'),(80,'R2')]:
        residual={}; policies={}
        for r,end in [(base,'5prime'),(base+1,'3prime')]:
            enabled=yes(s,f'D{r}'); values=tokens(s,f'F{r}'); metric=choice(s,f'E{r}',['Exact','Hamming','Edit']); dist=integer(s,f'G{r}'); rounds=integer(s,f'H{r}',1)
            if read(s,f'I{r}') not in (None,''): fail(s,f'I{r}','minimum overlap not supported for residual cleanup')
            if enabled is None and (any(x is not None for x in (metric,dist,rounds)) or values): fail(s,f'D{r}','set cleanup Enabled')
            if enabled is False and values: fail(s,f'F{r}','disabled cleanup cannot specify sequences')
            if enabled:
                if metric=='Exact':
                    if dist not in (None,0): fail(s,f'G{r}','Exact requires zero edits')
                    dist=0
                if read_name not in mode['output_reads']: fail(s,f'D{r}','cleanup requires an output read')
                residual[end+'_sequences']=seqs(s,f'F{r}')
                for key,val in [('distance_metric',metric.lower() if metric else None),('max_distance',dist),('max_rounds',rounds)]:
                    if val is not None:
                        if key in policies and policies[key]!=val: fail(s,f'E{r}','residual 5′ and 3′ cleanup share matching settings')
                        policies[key]=val
        if residual: mode['trimming'].setdefault(read_name,{})['residual_trimming']={'enabled':True,**residual,**policies}
        r=base+2; enabled=yes(s,f'D{r}'); ids=tokens(s,f'F{r}'); dist=integer(s,f'G{r}'); action=string(s,f'K{r}'); metric=choice(s,f'E{r}',['Exact','Hamming','Edit'])
        if read(s,f'H{r}') not in (None,'') or read(s,f'I{r}') not in (None,''): fail(s,f'H{r}','internal cleanup does not support rounds/overlap overrides')
        if enabled:
            if read_name not in mode['output_reads'] or not ids or not set(ids)<=set(ad): fail(s,f'F{r}','internal cleanup requires output and known adapter IDs')
            if action not in (None,'truncate_at_first_match'): fail(s,f'K{r}','only truncate_at_first_match supported')
            if metric=='Exact':
                if dist not in (None,0): fail(s,f'G{r}','Exact requires zero edits')
                dist=0
            elif metric and any(ad[id].get('matching',{}).get('distance_metric','edit')!=metric.lower() for id in ids): fail(s,f'E{r}','internal cleanup inherits each adapter metric; only Exact can override')
            d={'enabled':True,'adapters':ids,'action':'truncate_at_first_match'}; optional(d,'max_distance',dist)
            mode['trimming'].setdefault(read_name,{})['internal_adapter_cleanup']=d
        elif ids or dist is not None or action or metric: fail(s,f'D{r}','set cleanup Enabled')
    used=set()
    for r in range(5,45):
        id=string(a,f'A{r}')
        if not id:
            if any(read(a,f'{c}{r}') not in (None,'') for c in 'BCD'): fail(a,f'A{r}','component ID required')
            continue
        if id in used or id not in types: fail(a,f'A{r}','duplicate or unknown component')
        used.add(id); overlap=integer(a,f'B{r}',1); rep=choice(a,f'D{r}',['sequence','canonical_sequence','observed_sequence','id','qualified_id'])
        if overlap is not None:
            if id not in ad: fail(a,f'B{r}','only adapters have minimum overlap')
            ad[id].setdefault('matching',{})['minimum_overlap']=overlap
        if read(a,f'C{r}') not in (None,''):
            if id not in bc: fail(a,f'C{r}','only barcodes have compatible index sets')
            bc[id]['compatible_indexes']=indexes.resolve(a,f'C{r}')
        if rep:
            if id not in bc: fail(a,f'D{r}','only barcodes have output representations')
            bc[id]['output_representation']=rep
    if 'Alignment Tags' in wb.sheetnames:
        t=wb['Alignment Tags']; bindings={}
        for r in range(5,25):
            tag=string(t,f'A{r}')
            if not tag:
                if any(read(t,f'{c}{r}') not in (None,'') for c in 'BCDE'): fail(t,f'A{r}','tag name required')
                continue
            if not re.fullmatch('[A-Za-z][A-Za-z0-9]',tag) or tag in bindings: fail(t,f'A{r}','invalid or duplicate two-character tag')
            source=choice(t,f'B{r}',['Barcode','Barcode combination','Constant'])
            if source is None: fail(t,f'B{r}','source required')
            rep=choice(t,f'D{r}',['sequence','canonical_sequence','observed_sequence','id','qualified_id']); sep=string(t,f'E{r}')
            if source=='Constant':
                d={'source':'constant','value':string(t,f'C{r}',True)}
                if rep or sep: fail(t,f'D{r}','constant tags do not use representation or separator')
            else:
                roles=tokens(t,f'C{r}',True)
                if not set(roles)<=set(bc): fail(t,f'C{r}','unknown barcode role')
                if source=='Barcode':
                    if len(roles)!=1 or sep: fail(t,f'C{r}','single barcode tag requires one role and no separator')
                    d={'source':'barcode','id':roles[0]}
                else:
                    d={'source':'barcode_combination','barcodes':roles}; optional(d,'separator',sep)
                optional(d,'representation',rep)
            bindings[tag]=d
        if bindings: mode['output']['alignment_tags']=bindings
    return mode

# An exported workbook carries both original mode and the exact editable projection.
# Apply only changes to exposed fields; untouched native settings remain intact.
def delta(original, before, after, path=()):
    if before==after: return copy.deepcopy(original)
    if isinstance(before,dict) and isinstance(after,dict):
        result=copy.deepcopy(original) if isinstance(original,dict) else {}
        for key in before.keys()-after.keys(): result.pop(key,None)
        for key,value in after.items():
            if key not in before: result[key]=copy.deepcopy(value)
            elif before[key]!=value:
                result[key]=delta(result.get(key),before[key],value,path+(key,))
        return result
    if len(path)==2 and path[0]=='read_structure' and all(isinstance(x,list) for x in (original,before,after)):
        old={x['id']:x for x in original}; baseline={x['id']:x for x in before}
        result=[]
        for c in after:
            id=c['id']
            if id in old and id in baseline and c['type']==baseline[id]['type']:
                result.append(delta(old[id],baseline[id],c,path+(id,)))
            else: result.append(copy.deepcopy(c))
        return result
    return copy.deepcopy(after)

def export_values(wb,doc,source):
    s=wb['Mode Designer']; a=wb['Component Options']; inp=doc['input']; platform=inp.get('platform')
    if platform not in ('illumina','ultima'): raise ValueError('Designer supports Illumina and Ultima only')
    for cell,val in [('B5',doc['name']),('H5',doc.get('description')),('B6',platform.title()),('B8',doc.get('output',{}).get('format','').upper() or None)]: write(s,cell,val)
    if platform=='ultima' and 'Ultima PCR' in wb.sheetnames:
        p=wb['Ultima PCR']; settings=inp.get('ultima',{}); compatible=settings.get('compatible_indexes',[])
        write(p,'B5',list_text(compatible)); write(p,'B7',settings.get('minimum_reads')); write(p,'B8',settings.get('identifier_column'))
        if 'pcr_selection' in settings:
            selection=settings['pcr_selection']
            if selection is None: write(p,'B6','Automatic')
            elif compatible and selection=={'indexes':compatible}: write(p,'B6','All')
            else: write(p,'B6','Custom'); write(p,'B9',json.dumps(selection))
    bcs=doc.get('barcodes',{}); ads=doc.get('adapters',{}); opts=[]; exported=set()
    def selection(items):
        if not all(isinstance(x,str) for x in items): raise ValueError('Export of index-ID subsets requires native JSON for now')
        return list_text(items)
    def adapter_row(r,id,typ):
        d=ads[id]; m=d.get('matching',{}); write(s,f'C{r}',typ); write(s,f'D{r}',id); write(s,f'F{r}',list_text(d['sequences'])); write(s,f'G{r}',m.get('distance_metric','').title() or None); write(s,f'H{r}',m.get('max_distance'))
        if id not in exported and 'minimum_overlap' in m: opts.append((id,m['minimum_overlap'],None,None))
        exported.add(id)
    for stream,components in doc['read_structure'].items():
        if stream not in ROWS: raise ValueError('Unsupported stream '+stream)
        r=ROWS[stream].start
        for comp in components:
            if r>=ROWS[stream].stop: raise ValueError('More than ten designer slots required for '+stream)
            id=comp['id']; typ=comp['type']; write(s,f'C{r}',typ.title()); write(s,f'D{r}',id)
            if typ=='barcode':
                if comp.get('barcode',id)!=id: raise ValueError('Export requires component ID equal to barcode role')
                d=bcs[id]; m=d.get('matching',{}); indexes=d.get('indexes',[])
                if d.get('sequences') or not indexes: raise ValueError('Inline barcode collections require native JSON for now')
                write(s,f'F{r}',selection(indexes)); write(s,f'E{r}',comp.get('length','Auto')); write(s,f'G{r}',m.get('distance_metric','').title() or None); write(s,f'H{r}',m.get('max_distance')); write(s,f'I{r}',('Yes' if d['reverse_complement'] else 'No') if 'reverse_complement' in d else None)
                if 'compatible_indexes' in d or 'output_representation' in d: opts.append((id,None,selection(d.get('compatible_indexes',[])),d.get('output_representation')))
            elif typ=='adapter':
                if comp.get('adapter',id)!=id: raise ValueError('Export requires component ID equal to adapter ID')
                adapter_row(r,id,'Adapter')
                if comp.get('required') is True: write(s,f'K{r}','Required')
            elif typ in ('discard','umi'): write(s,f'E{r}',comp['length'])
            elif typ=='insert':
                write(s,f'E{r}','Remaining')
                end=comp.get('end',{}); method=end.get('method')
                if method=='adapter_or_read_end':
                    write(s,f'K{r}','Adapter or read end')
                    if r+1>=ROWS[stream].stop: raise ValueError('End adapter requires an additional slot for '+stream)
                    adapter_row(r+1,end['adapter'],'End adapter')
                elif method=='read_end': write(s,f'K{r}','Read end')
                elif method: raise ValueError('Unsupported insert boundary '+method)
            else: raise ValueError('Unsupported component type '+typ)
            write(s,f'J{r}',comp.get('joint_group'))
            if comp.get('search',{}).get('position') in ('start',0): write(s,f'K{r}','Start anchored')
            if typ=='insert' and comp.get('end',{}).get('method')=='adapter_or_read_end': r+=1
            r+=1
    rr=62
    for role,d in bcs.items():
        source_def=d.get('source',{}); typ=source_def.get('type','sequence')
        if typ=='sequence': continue
        if rr>64 or typ!='alignment_tag' or source_def.get('tag')!='RG': raise ValueError('Unsupported metadata role in export: '+role)
        for col,v in [('A',role),('B','Alignment tag'),('C','RG'),('D','Yes'),('E','ID')]: write(s,f'{col}{rr}',v)
        rr+=1
    if platform=='ultima' and rr==62: write(a,'B50','No')
    names=doc.get('read_names',{}); output=doc.get('output',{})
    write(s,'F62',list_text(names.get('barcode_order',[]))); write(s,'G62',names.get('barcode_separator')); write(s,'H62',names.get('counter_scope')); write(a,'B48',names.get('style')); write(a,'B49',names.get('template'))
    write(s,'B72',list_text(output.get('partition_by',[]))); write(s,'B73',output.get('filename_template'))
    for r,key in [(51,'write_failed'),(52,'write_unassigned')]:
        if key in output: write(a,f'B{r}','Yes' if output[key] else 'No')
    for r,name in [(69,'R1'),(70,'R2')]:
        if name not in doc['output_reads']: continue
        write(s,f'F{r}',list_text(doc['output_reads'][name]['components']))
        trims=doc.get('trimming',{}).get(name,{})
        for col,key in [('G','trim_5prime'),('H','trim_3prime'),('I','minimum_length'),('J','maximum_length')]: write(s,f'{col}{r}',trims.get(key))
        start=77 if name=='R1' else 80
        residual=trims.get('residual_trimming',{})
        if residual.get('enabled'):
            for i,end in enumerate(('5prime','3prime')):
                vals=residual.get(end+'_sequences',[])
                if vals:
                    rr=start+i
                    for col,val in [('D','Yes'),('E',residual.get('distance_metric','').title() or None),('F',list_text(vals)),('G',residual.get('max_distance')),('H',residual.get('max_rounds'))]: write(s,f'{col}{rr}',val)
        internal=trims.get('internal_adapter_cleanup',{})
        if internal.get('enabled'):
            rr=start+2
            for col,val in [('D','Yes'),('F',list_text(internal['adapters'])),('G',internal.get('max_distance')),('K',internal.get('action'))]: write(s,f'{col}{rr}',val)
    for r,row in enumerate(opts,5):
        if r>44: raise ValueError('Too many component options')
        for col,val in zip('ABCD',row): write(a,f'{col}{r}',val)
    tags=wb['Alignment Tags']
    for r,(tag,d) in enumerate(output.get('alignment_tags',{}).items(),5):
        if tag.startswith('_comment'): continue
        if r>24: raise ValueError('Too many alignment tags to export')
        typ=d.get('source'); label={'barcode':'Barcode','barcode_combination':'Barcode combination','constant':'Constant'}.get(typ)
        if not label: raise ValueError('Unsupported alignment tag source '+str(typ))
        value=d.get('id') if typ=='barcode' else list_text(d.get('barcodes',[])) if typ=='barcode_combination' else d.get('value')
        for col,val in [('A',tag),('B',label),('C',value),('D',d.get('representation')),('E',d.get('separator'))]: write(tags,f'{col}{r}',val)
    # Extra native fields such as quality trimming are retained in the snapshot.
    s.merge_cells('A9:K9')
    s['A9'] = (
        'Exported mode: unshown native settings are retained. '
        'Use a new mode name when developing an experimental variant.'
    )
    s['A9'].font = Font(italic=True, color='64748B')
    s['A9'].alignment = Alignment(wrap_text=True, vertical='center')
    s.row_dimensions[9].height = 25

def save_new(wb,path):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('xb') as f:
        try: wb.save(f)
        except Exception:
            f.close(); path.unlink(missing_ok=True); raise

def set_metadata(wb,meta):
    ws=wb.create_sheet('_Designer'); ws.sheet_state='veryHidden'; data=json.dumps(meta,ensure_ascii=False)
    for i in range(0,len(data),20000): write(ws,f'A{i//20000+1}',data[i:i+20000])

def read_metadata(wb):
    if '_Designer' not in wb.sheetnames: return None
    meta=json.loads(''.join(str(row[0]) for row in wb['_Designer'].iter_rows(values_only=True) if row[0] is not None))
    if meta.get('format')!=1: raise ValueError('Unsupported designer workbook format')
    return meta

def compile_mode(doc,command):
    # Use a temporary explicit file, not the installed registry. RG validation
    # requires permitted read groups; the native synthetic flag supplies one.
    with tempfile.TemporaryDirectory(prefix='unidex_designer_') as td:
        folder=Path(td); (folder/'modes').mkdir(); mode=folder/'modes'/(doc['name']+'.json'); mode.write_text(json.dumps(doc,indent=2)+'\n')
        run=folder/'run.json'; run.write_text(json.dumps({'run':'designer_validation','mode':doc['name'],'mode_file':str(mode)}))
        invoke(command,'--run-config',run,'--validate')
        args=['--run-config',run,'--compile-mode']
        if any(d.get('source',{}).get('validate_against_manifest') for d in doc.get('barcodes',{}).values()): args+=['--synthetic-molecules','1']
        result=invoke(command,*args)
        if not result.get('passed'): raise ValueError('Native compilation failed')
        return result

def main():
    p=argparse.ArgumentParser(description=__doc__); g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--generate',action='store_true'); g.add_argument('--build',type=Path); g.add_argument('--export',type=Path)
    p.add_argument('--platform',type=str.lower,choices=('illumina','ultima')); p.add_argument('--output',type=Path); p.add_argument('--unidex',default='unidex'); p.add_argument('--global-config',type=Path,default=ROOT/'unidex.json'); p.add_argument('--modes-dir'); p.add_argument('--index-dir')
    a=p.parse_args()
    if a.generate and not a.platform: p.error('Blank designer requires --platform')
    if a.platform and not a.generate: p.error('--platform is only for blank designers')
    command=[a.unidex,'--global-config',str(a.global_config.resolve())]
    if a.modes_dir: command+=['--modes-dir',a.modes_dir]
    if a.index_dir: command+=['--index-dir',a.index_dir]
    idx,names,explicit=registry_context(command,a.global_config,a.index_dir)
    profiles={x:load(ROOT/'configuration/platform_profiles'/f'{x}.json') for x in ('illumina','ultima')}
    if a.generate:
        out=a.output or Path('unidex_mode_designer.xlsx'); wb=workbook_template(names,a.platform)
        set_metadata(wb,{'format':1,'platform':a.platform}); save_new(wb,out); wb.close()
    elif a.export:
        if explicit: raise ValueError('Export with an alternate index registry is not supported; use absolute custom index paths in the mode')
        doc=load(a.export); out=a.output or Path(doc['name']+'.designer.xlsx'); wb=workbook_template(names,doc['input']['platform'])
        for d in doc.get('barcodes',{}).values():
            for token in [*d.get('indexes',[]),*d.get('compatible_indexes',[])]:
                if isinstance(token,str) and token not in names and not Path(token).is_absolute(): raise ValueError('Export requires registered names or absolute index paths: '+token)
        settings=doc.get('input',{}).get('ultima',{}) if doc['input']['platform']=='ultima' else {}
        selection=settings.get('pcr_selection') or {}
        for token in [*settings.get('compatible_indexes',[]),*selection.get('indexes',[])]:
            name=token if isinstance(token,str) else token.get('name')
            if not isinstance(name,str) or (name not in names and not Path(name).is_absolute()):
                raise ValueError('Export requires registered PCR names or absolute index paths: '+str(name))
        export_values(wb,doc,a.export)
        indexes=Indexes(command,idx,names,explicit,out)
        baseline=parse(wb,indexes,profiles)
        set_metadata(wb,{'format':1,'platform':doc['input']['platform'],'original':doc,'projection':baseline,'source':str(a.export.resolve()),'source_sha256':digest(a.export),'index_sha256':indexes.hashes})
        save_new(wb,out); wb.close()
    else:
        original_sha=digest(a.build); wb=load_workbook(a.build,data_only=False)
        try:
            meta=read_metadata(wb)
            if meta is None: raise ValueError('Generate a supported UniDex designer workbook first')
            indexes=Indexes(command,idx,names,explicit,a.build); current=parse(wb,indexes,profiles)
            if meta.get('platform') and current['input']['platform']!=meta['platform']: raise ValueError('Platform is fixed by designer generation; create a new blank designer')
            if 'original' in meta:
                if explicit: raise ValueError('Rebuilding an exported mode with an alternate index registry is not supported')
                for path,sha in meta.get('index_sha256',{}).items():
                    if path in indexes.hashes and indexes.hashes[path]!=sha: raise ValueError('Index changed since export: '+path)
                if current['input']['platform']!=meta['projection']['input']['platform']: raise ValueError('Changing the platform of an exported mode is not supported; use a blank designer')
                doc=delta(meta['original'],meta['projection'],current)
                if current['input']['required_streams']!=meta['projection']['input']['required_streams']:
                    inp=doc['input']; streams=current['input']['required_streams']
                    inp['required_streams']=streams; inp['layout']=current['input']['layout']
                    for key in ('streams',):
                        if key in inp: inp[key]={k:v for k,v in inp[key].items() if k in streams}
                    if 'reverse_complement_streams' in inp:
                        inp['reverse_complement_streams']=[x for x in inp['reverse_complement_streams'] if x in streams]
            else: doc=current
            if digest(a.build)!=original_sha: raise ValueError('Workbook changed during build; retry with a saved copy')
            doc['_comment_mode_designer']={'workbook':str(a.build.resolve()),'sha256':original_sha,'index_sha256':indexes.hashes}
            if 'source' in meta: doc['_comment_mode_designer']['exported_from']=meta['source']; doc['_comment_mode_designer']['original_sha256']=meta['source_sha256']
            out=mode_destination(
                doc['name'], a.output, a.global_config
            )
            compile_mode(doc,command)
            out.parent.mkdir(parents=True,exist_ok=True)
            with out.open('x') as f: json.dump(doc,f,indent=2); f.write('\n')
            print('Native mode validation and compilation: PASS')
        finally: wb.close()
    print('UniDex mode designer output: '+str(out.resolve()))

if __name__=='__main__':
    try: main()
    except Exception as e: raise SystemExit('ERROR: '+str(e))
