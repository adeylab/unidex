#!/usr/bin/env python3
"""Known-truth native tier annotation acceptance test; no production data needed."""
import argparse
import copy
import itertools
import json
import shutil
import subprocess
import tempfile
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--unidex', default='unidex')
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--samtools', default='samtools')
    parser.add_argument('--skip-pcr', action='store_true', help='Explicitly defer the physical PCR execution test')
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.mkdtemp(prefix='tier_annotations_', dir=args.output_dir.resolve()))
    print('Artifacts:', root, flush=True)

    def save(path, value):
        path.write_text(json.dumps(value, indent=2) + '\n')
        return path

    def cli(document, label, *command, error=None):
        path = save(root / (label + '.json'), document)
        result = subprocess.run([args.unidex, '--run-config', str(path), *command],
                                capture_output=True, text=True)
        (root / (label + '.stdout.txt')).write_text(result.stdout)
        (root / (label + '.stderr.txt')).write_text(result.stderr)
        if error is not None:
            assert result.returncode != 0 and error.lower() in (result.stderr + result.stdout).lower(), (
                label, result.returncode, result.stderr, result.stdout)
            return
        if result.returncode:
            raise RuntimeError(f'{label}: {result.stderr}\n{result.stdout}')
        return json.loads(result.stdout)

    def dna(n):
        return ''.join('ACGT'[(n >> (2*i)) & 3] for i in range(7, -1, -1))

    def plate(name, rows, columns, start):
        path = root / (name + '.tsv')
        wells = {f'{r}{c:02}': dna(start + i * columns + c)
                 for i, r in enumerate(rows) for c in range(1, columns + 1)}
        path.write_text('id\tsequence\n' + ''.join(f'{w}\t{s}\n' for w, s in wells.items()))
        return str(path), wells

    p96, wells = plate('capture96', 'ABCDEFGH', 12, 100)
    p384, wells384 = plate('capture384', 'ABCDEFGHIJKLMNOP', 24, 2000)
    roles = ['Capture', 'Condition', 'Batch', 'Spare']
    other = {
        'Condition': ['AACCGGTT', 'TTGGCCAA'],
        'Batch': ['ACACACAC', 'TGTGTGTG'],
        'Spare': ['AGCTAGCT', 'TCGATCGA'],
    }
    exact = {'distance_metric': 'exact', 'max_distance': 0}
    mode = {
        'schema_version': 1, 'name': 'tier_fixture',
        'input': {'platform': 'illumina', 'format': 'fastq', 'layout': 'single_end',
                  'required_streams': ['R1']},
        'barcodes': {'Capture': {'indexes': [p96], 'reverse_complement': True, 'matching': exact},
                     **{r: {'sequences': seqs, 'matching': exact} for r, seqs in other.items()}},
        'adapters': {},
        'read_structure': {'R1': [{'type': 'barcode', 'id': r, 'length': 8} for r in roles] +
                                   [{'type': 'insert', 'id': 'insert_R1', 'length': 'remaining'}]},
        'output_reads': {'R1': {'components': ['insert_R1']}},
        'read_names': {'style': 'legacy', 'barcode_order': roles, 'barcode_separator':'', 'metadata_separator':':'},
        'output': {'format': 'fastq', 'write_failed': False, 'write_unassigned': False,
                   'write_singletons': False, 'partition_by': [],
                   'filename_template': '{run}.{partition}.{read}.{extension}',
                   'fastq': {'compression': 'none'}},
    }
    mode_file = save(root / 'tier_fixture.json', mode)
    inputs = root / 'input'
    inputs.mkdir()
    output = root / 'unannotated_output'
    base = {'run': 'tier_truth', 'mode': mode['name'], 'mode_file': str(mode_file),
            'input': {'directory': str(inputs)},
            'output': {'directory': str(output)}, 'processing': {'threads': 1},
            'dashboard': {'enabled': False}, 'slack': {'enabled': False}}
    annotated = copy.deepcopy(base)
    annotated['annotations'] = {'enabled': True, 'tiers': {
        'Capture': {'Shared': [p96+'[A01:H01]'], 'Capture_B': [p96+'[A02:H02]']},
        'Condition': {'Shared': ['sequence:'+other['Condition'][0]],
                      'Modified': ['sequence:'+other['Condition'][1]]},
        'Batch': {'Batch_A': ['sequence:'+other['Batch'][0]]},
    }}
    annotated['output']['partition_by'] = ['sample.Capture', 'sample.Condition', 'sample.Batch']
    annotated['output']['filename_template'] = '{run}.{sample.Capture}.{sample.Condition}.{sample.Batch}.{read}.{extension}'
    resolved = cli(annotated, 'resolve_columns', '--resolve-config', '--include-index-sequences')['modes'][0]
    lookup = resolved['tier_annotations']
    assert set(lookup) == {'Capture', 'Condition', 'Batch'}
    assert lookup['Capture'] == {wells[f'{r}01']: 'Shared' for r in 'ABCDEFGH'} | {
        wells[f'{r}02']: 'Capture_B' for r in 'ABCDEFGH'}
    assert lookup['Condition'][other['Condition'][0]] == 'Shared'
    cli(annotated, 'validate_columns', '--validate')
    print('MODE_DRIVEN_TIER_LOOKUPS_AND_COLUMNS=PASS', flush=True)

    ranges = copy.deepcopy(base)
    ranges['annotations'] = {'enabled': True, 'tiers': {'Capture': {
        'Row': [p96+'[A01:A12]'], 'Block': [p96+'[B01:D04]'],
        'Disjoint': [p96+'[E01:H01,E03:H03,H12,E01]'],
    }}}
    found = cli(ranges, 'resolve_ranges', '--resolve-config')['modes'][0]['tier_annotations']['Capture']
    from collections import Counter
    assert Counter(found.values()) == {'Row': 12, 'Block': 12, 'Disjoint': 9}
    ranges['barcodes'] = {'Capture': {'indexes': [p384]}}
    ranges['annotations']['tiers']['Capture'] = {'Column': [p384+'[A01:P01]'],
                                                  'Block': [p384+'[A02:P03]']}
    found = cli(ranges, 'resolve_384', '--resolve-config')['modes'][0]['tier_annotations']['Capture']
    assert Counter(found.values()) == {'Column': 16, 'Block': 32}
    print('RECTANGULAR_DISJOINT_AND_384_WELL_RANGES=PASS', flush=True)

    def reject(label, edit, message):
        document = copy.deepcopy(annotated)
        edit(document)
        cli(document, label, '--validate', error=message)

    reject('unknown_role', lambda d: d['annotations']['tiers'].update(Unknown={'S': [p96+'[A01]']}), 'Unknown tier annotation role')
    reject('overlap', lambda d: d['annotations']['tiers']['Capture'].update(Conflict=[p96+'[A01]']), 'Conflicting tier annotations')
    reject('out_of_population', lambda d: d.update(barcodes={'Capture': {'indexes': [{'name': p96, 'ids': ['A01']}]}}), 'outside selected population')
    reject('unknown_well', lambda d: d['annotations']['tiers']['Capture'].update(Unknown=[p96+'[A01:I01]']), 'Unknown selected barcode ID')
    reject('reverse_range', lambda d: d['annotations']['tiers']['Capture'].update(Reverse=[p96+'[H01:A01]']), 'well range')
    reject('reserved_label', lambda d: d['annotations']['tiers']['Capture'].update(All=[p96+'[A03]']), 'Reserved tier sample ID')
    reject('invalid_partition', lambda d: d['output'].update(partition_by=['sample.Spare']), 'Unknown or disabled tier sample partition')
    reject('disabled_partition', lambda d: d['annotations'].update(enabled=False), 'Unknown or disabled tier sample partition')
    reject('legacy_partition', lambda d: d['output'].update(partition_by=['sample']), 'legacy sample partition')
    reject('mixed_legacy', lambda d: d['annotations'].update(rules=[{'sample_id': 'Legacy', 'barcodes': {'Capture': [wells['A01']]}}]), 'cannot be mixed')
    # A corrected sequence with two physical origins cannot be labeled by only one origin.
    dup = root / 'duplicate.tsv'
    dup.write_text('id\tsequence\nA01\t'+wells['A01']+'\n')
    duplicate = copy.deepcopy(base)
    duplicate['barcodes'] = {'Capture': {'indexes': [p96, str(dup)]}}
    duplicate['annotations'] = {'enabled': True, 'tiers': {'Capture': {'One': [p96+'[A01]']}}}
    cli(duplicate, 'partial_origin', '--validate', error='some physical origins')
    duplicate['annotations']['tiers']['Capture']['One'].append(str(dup)+'[A01]')
    cli(duplicate, 'all_origins', '--validate')
    print('INVALID_ASSIGNMENTS_AND_AMBIGUOUS_ORIGINS_REJECTED=PASS', flush=True)

    # Validate additional mode cardinalities, including a fifth arbitrary role.
    for n in (1, 2, 3, 5):
        variant = copy.deepcopy(mode)
        variant['name'] = 'tier_fixture_' + str(n)
        variant_roles = roles[:n]
        if n == 5:
            variant_roles += ['FifthCustomTier']
            variant['barcodes']['FifthCustomTier'] = {'sequences': ['CAGTCAGT'], 'matching': exact}
        variant['barcodes'] = {r: variant['barcodes'][r] for r in variant_roles}
        variant['read_structure']['R1'] = [{'type': 'barcode', 'id': r, 'length': 8} for r in variant_roles] + [
            {'type': 'insert', 'id': 'insert_R1', 'length': 'remaining'}]
        variant['read_names']['barcode_order'] = variant_roles
        cfg = copy.deepcopy(base)
        cfg['mode'] = variant['name']
        cfg['mode_file'] = str(save(root / (variant['name']+'.json'), variant))
        cfg['annotations'] = {'enabled': True, 'tiers': {'Capture': {'One': [p96+'[A01]']}}}
        if n == 5:
            cfg['annotations']['tiers']['FifthCustomTier'] = {'One': ['sequence:CAGTCAGT']}
        cli(cfg, 'validate_cardinality_'+str(n), '--validate')
    print('ARBITRARY_TIER_CARDINALITIES=PASS', flush=True)

    # Known truth: 3 capture wells x 2 condition x 2 batch x 2 spare x 3 repeats.
    # One Capture well and one Batch barcode are intentionally included but unlabeled.
    rc = lambda s: s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
    insert = 'GACT'*10
    reads = []
    truth = Counter()
    for cap, cond, batch, spare in itertools.product(['A01', 'H02', 'H03'], range(2), range(2), range(2)):
        labels = ({'A01':'Shared', 'H02':'Capture_B', 'H03':'unassigned'}[cap],
                  ['Shared','Modified'][cond], ['Batch_A','unassigned'][batch])
        for _ in range(3):
            reads.append(rc(wells[cap]) + other['Condition'][cond] + other['Batch'][batch] + other['Spare'][spare] + insert)
            truth[labels] += 1
    (inputs/'Undetermined_S0_L001_R1_001.fastq').write_text(''.join(
        f'@read_{i}\n{seq}\n+\n'+('I'*len(seq))+'\n' for i, seq in enumerate(reads)))

    def run_output(document, label):
        result = cli(document, label, '--execute')
        directory = Path(result['output_directory'])
        qc = json.loads((directory/'_unidex_qc.json').read_text())['modes'][document['mode']]
        records = []
        for path in sorted(directory.glob('*.fastq')):
            lines = path.read_text().splitlines()
            assert len(lines) % 4 == 0
            records.extend(tuple(lines[i:i+4]) for i in range(0, len(lines), 4))
        return result, directory, qc, sorted(records)

    b, bd, bq, br = run_output(base, 'baseline_execute')
    assert b['assigned_bundles'] == b['written_bundles'] == b['written_records'] == len(reads) == len(br)
    assert 'tier_sample_statistics' not in bq
    assert b['partition_count'] == 1
    for threads in (1, 4):
        doc = copy.deepcopy(annotated)
        doc['processing']['threads'] = threads
        doc['output']['directory'] = str(root/f'annotated_{threads}_output')
        r, directory, qc, records = run_output(doc, f'annotated_execute_{threads}')
        assert r['assigned_bundles'] == r['written_bundles'] == r['written_records'] == len(reads)
        assert r['partition_count'] == len(truth) == 12 and records == br
        assert json.loads((directory/'_unidex_cell_counts.json').read_text()) == json.loads((bd/'_unidex_cell_counts.json').read_text())
        stats = qc['tier_sample_statistics']
        assert stats['total'] == len(reads)
        for i, role in enumerate(annotated['output']['partition_by']):
            expected = Counter()
            for labels, count in truth.items(): expected[labels[i]] += count
            observed = stats['tiers'][role[7:]]['sample_counts']
            assert {k:v for k,v in observed.items() if v} == dict(expected), (role, observed, expected)
        role_index = {r[7:]:i for i,r in enumerate(annotated['output']['partition_by'])}
        assert len(stats['pairwise']) == 3
        for pair in stats['pairwise']:
            i,j = role_index[pair['first_role']], role_index[pair['second_role']]
            expected = Counter()
            for labels,count in truth.items(): expected[(labels[i], labels[j])] += count
            observed = {(c['first_sample'],c['second_sample']):c['bundles'] for c in pair['counts']}
            assert observed == dict(expected) and pair['total'] == len(reads)
        for labels,count in truth.items():
            file = directory/('tier_truth.'+'.'.join(labels)+'.R1.fastq')
            assert len(file.read_text().splitlines())//4 == count, file
    print('SERIAL_PARALLEL_PARTITION_AND_MOLECULAR_INVARIANCE=PASS', flush=True)
    print('TIER_AND_PAIRWISE_QC_ACCOUNTING=PASS', flush=True)

    # Independent output routing and read-name annotation. Preserve the
    # original barcode/counter prefix, insert sequence, and quality string.
    suffix = copy.deepcopy(annotated)
    suffix['output'].update(directory=str(root/'suffix_output'),
                            partition_by=['sample.Condition'],
                            filename_template='{run}.{sample.Condition}.{read}.{extension}')
    suffix['read_names'] = {'annotation_order':['sample.Capture','sample.Batch'],
                            'annotation_separator':':'}
    expected_capture = {rc(wells['A01']):'Shared',rc(wells['H02']):'Capture_B',rc(wells['H03']):'unassigned'}
    expected_batch = dict(zip(other['Batch'],['Batch_A','unassigned']))
    expected_condition = dict(zip(other['Condition'],['Shared','Modified']))
    def expected_labels(original):
        barcode = original.lstrip('@').split(':')[0]
        assert len(barcode)==32, barcode
        return (expected_capture[barcode[:8]], expected_condition[barcode[8:16]], expected_batch[barcode[16:24]])
    def remove_suffix(record):
        original, cap, batch = record[0].rsplit(':',2)
        expected = expected_labels(original)
        assert (cap,batch)==(expected[0],expected[2]), (record[0],expected)
        return (original,*record[1:])
    sr, sd, sq, srecords = run_output(suffix, 'read_name_suffix')
    assert sr['written_bundles']==72 and sr['partition_count']==2
    assert sorted(remove_suffix(record) for record in srecords)==br
    for condition in expected_condition.values():
        path=sd/f'tier_truth.{condition}.R1.fastq'
        for name in path.read_text().splitlines()[::4]:
            assert expected_labels(name.rsplit(':',2)[0])[1]==condition
    assert json.loads((sd/'_unidex_cell_counts.json').read_text())==json.loads((bd/'_unidex_cell_counts.json').read_text())
    # An explicit empty suffix order must keep read names exactly unchanged.
    none = copy.deepcopy(suffix)
    none['read_names']['annotation_order']=[]
    none['output']['directory']=str(root/'no_suffix_output')
    nr, nd, nq, nrecords=run_output(none,'explicit_no_suffix')
    assert nrecords==br and nr['partition_count']==2
    # Negative tests must fail before execution.
    for label,order,sep,error in [
        ('duplicate_suffix',['sample.Capture','sample.Capture'],':','Duplicate'),
        ('unknown_suffix',['sample.Spare'],':','annotation tier'),
        ('ambiguous_separator',['sample.Capture'],'_','separator occurs'),
        ('invalid_separator',['sample.Capture'],'::','annotation_separator')]:
        bad=copy.deepcopy(suffix); bad['read_names'].update(annotation_order=order,annotation_separator=sep)
        cli(bad,label,'--validate',error=error)
    for label,binding,error in [
        ('unknown_tag',{'bs':{'source':'sample.Spare'}},'Invalid tier sample alignment tag'),
        ('invalid_rg_tag',{'RG':{'source':'sample.Capture'}},'Invalid tier sample alignment tag'),
        ('conflicting_tag',{'bs':{'source':'sample.Capture','id':'Capture'}},'incompatible fields')]:
        bad=copy.deepcopy(suffix);bad['output']['alignment_tags']=binding
        cli(bad,label,'--validate',error=error)
    print('ORDERED_READ_NAME_SUFFIX_AND_PARTITION_INDEPENDENCE=PASS',flush=True)
    print('READ_ANNOTATION_DEFAULT_AND_INVALID_CONFIGURATION=PASS',flush=True)

    # Both mates carry exactly the same suffix; do not change cell identity.
    paired_mode=copy.deepcopy(mode);paired_mode['name']='tier_paired_fixture'
    paired_mode['input'].update(layout='paired_end',required_streams=['R1','R2'])
    paired_mode['read_structure']['R2']=[{'type':'insert','id':'insert_R2','length':'remaining'}]
    paired_mode['output_reads']['R2']={'components':['insert_R2']}
    paired_input=root/'paired_input';paired_input.mkdir()
    shutil.copyfile(inputs/'Undetermined_S0_L001_R1_001.fastq',paired_input/'Undetermined_S0_L001_R1_001.fastq')
    (paired_input/'Undetermined_S0_L001_R2_001.fastq').write_text(''.join(f'@read_{i}\n{insert}\n+\n'+('I'*len(insert))+'\n' for i in range(len(reads))))
    paired=copy.deepcopy(suffix);paired.update(mode=paired_mode['name'],mode_file=str(save(root/'tier_paired_fixture.json',paired_mode)))
    paired['input']['directory']=str(paired_input);paired['output']['directory']=str(root/'paired_suffix_output')
    pr,pd,pq,prec=run_output(paired,'paired_suffix')
    assert pr['written_bundles']==72 and pr['written_records']==144 and pr['partition_count']==2
    for condition in expected_condition.values():
        names=[(pd/f'tier_truth.{condition}.{mate}.fastq').read_text().splitlines()[::4] for mate in ('R1','R2')]
        assert names[0]==names[1] and len(names[0])==36
        for name in names[0]:
            original,cap,batch=name.rsplit(':',2)
            expect=expected_labels(original)
            assert (cap,condition,batch)==expect
    print('PAIRED_MATES_SHARE_ANNOTATION_SUFFIX=PASS',flush=True)

    if not args.skip_pcr:
        if not shutil.which(args.samtools): raise RuntimeError('samtools is required for alignment annotation tests')
        for fmt in ('bam','cram'):
            align=copy.deepcopy(suffix)
            align['output'].update(format=fmt,directory=str(root/(fmt+'_annotation_output')),
                                   alignment_tags={'bs':{'source':'sample.Capture'},'lc':{'source':'sample.Condition'},'bt':{'source':'sample.Batch'}})
            ar=cli(align,fmt+'_annotation_execute','--execute');ad=Path(ar['output_directory'])
            observed=[]
            for path in sorted(ad.glob('*.'+fmt)):
                records=subprocess.check_output([args.samtools,'view',str(path)],text=True).splitlines()
                for record in records:
                    f=record.split('\t'); original,cap,batch=f[0].rsplit(':',2)
                    expected=expected_labels(original);tags=dict((x.split(':',2)[0],x.split(':',2)[2]) for x in f[11:] if x.count(':')>=2)
                    assert (cap,batch)==(expected[0],expected[2])
                    assert (tags['bs'],tags['lc'],tags['bt'])==expected
                    observed.append(('@'+original,f[9],'+',f[10]))
            assert ar['written_records']==72 and sorted(observed)==br
        print('BAM_AND_CRAM_TIER_SAMPLE_TAGS=PASS',flush=True)
    else:
        print('BAM_AND_CRAM_TIER_SAMPLE_TAGS=SKIPPED (explicit --skip-pcr)',flush=True)

    legacy = copy.deepcopy(base)
    legacy['annotations'] = {'enabled': True, 'rules': [{'sample_id':'Legacy_A',
                                                           'barcodes': {'Capture': [wells['A01']]}}]}
    legacy['output'].update(directory=str(root/'legacy_output'), partition_by=['sample'])
    lr, ld, lq, lrecords = run_output(legacy, 'legacy_execute')
    assert lr['partition_count'] == 2 and lrecords == br
    assert lq['sample_statistics']['sample_counts'] == {'Legacy_A':24,'unassigned':48}
    assert 'tier_sample_statistics' not in lq
    print('LEGACY_ANNOTATION_COMPATIBILITY=PASS', flush=True)

    if args.skip_pcr:
        print('ULTIMA_OBSERVED_RG_RECONCILIATION=SKIPPED (explicit --skip-pcr)', flush=True)
    else:
        if not shutil.which(args.samtools):
            raise RuntimeError('samtools is required for the synthetic Ultima test; load it or explicitly use --skip-pcr')
        pcr = root/'pcr_fixture.tsv'
        pcr.write_text('id\tsequence\tultima_id\nA01\tACGTTGCA\tZ0001\nA02\tTGCAACGT\tZ0002\n')
        pcr_inputs = root/'ultima_input'
        pcr_inputs.mkdir()
        manifest = root/'ultima_manifest.tsv'
        lines = ['path\tgroup_id\tstream\tpcr_id\tpcr_sequence\tindex_set\twell']
        for i, sequence in enumerate(['ACGTTGCA','TGCAACGT'],1):
            rg = 'ObservedRG'+str(i)
            sam = pcr_inputs/f'fixture_{i}.sam'
            sam.write_text('@HD\tVN:1.6\tSO:unknown\n@SQ\tSN:dummy\tLN:1000\n@RG\tID:'+rg+'\tSM:fixture\n'+''.join(
                f'raw_{i}_{j}\t4\t*\t0\t0\t*\t*\t0\t0\t'+other['Condition'][0]+insert+'\t'+('I'*(8+len(insert)))+'\tRG:Z:'+rg+'\n'
                for j in range(3)))
            cram = pcr_inputs/f'fixture_{i}.cram'
            subprocess.run([args.samtools,'view','-C','--output-fmt-option','no_ref=1','-o',str(cram),str(sam)],check=True)
            lines.append('\t'.join([str(cram),f'group{i}','R1',rg,sequence,str(pcr),f'A{i:02}']))
        manifest.write_text('\n'.join(lines)+'\n')
        um = copy.deepcopy(mode)
        um['name'] = 'tier_ultima_fixture'
        um['input'] = {'platform':'ultima','format':'cram','layout':'single_end','required_streams':['R1'],
                       'streams':{'R1':{'source':'alignment_sequence'}},'alignment':{'require_unaligned':True},
                       'ultima':{'compatible_indexes':[str(pcr)]}}
        um['barcodes'] = {
            'LibraryBatch':{'source':{'type':'alignment_tag','tag':'RG','validate_against_manifest':True},
                            'output_representation':'id','matching':exact},
            'Condition':{'sequences':other['Condition'],'matching':exact},
        }
        um['read_structure']['R1'] = [{'type':'barcode','id':'Condition','length':8},
                                      {'type':'insert','id':'insert_R1','length':'remaining'}]
        um['read_names']['barcode_order'] = ['LibraryBatch','Condition']
        um['output']['alignment_tags'] = {'RG':{'source':'barcode','id':'LibraryBatch','representation':'id'}}
        uc = copy.deepcopy(base)
        uc.update(mode=um['name'],mode_file=str(save(root/(um['name']+'.json'),um)))
        uc['input'] = {'directory':str(pcr_inputs),'manifest':str(manifest)}
        uc['output'].update(directory=str(root/'ultima_output'),partition_by=['sample.LibraryBatch'])
        uc['annotations'] = {'enabled':True,'tiers':{'LibraryBatch':{
            'PhysicalWell':[str(pcr)+'[A01]'],'DirectRG':['id:ObservedRG2']},
            'Condition':{'Condition_A':['sequence:'+other['Condition'][0]]}}}
        uc['read_names'] = {'annotation_order':['sample.LibraryBatch','sample.Condition']}
        ur, ud, uq, urecords = run_output(uc, 'ultima_execute')
        for record in urecords:
            original, label, condition = record[0].rsplit(':',2)
            assert condition=='Condition_A' and label==('PhysicalWell' if 'ObservedRG1' in original else 'DirectRG')
        assert ur['written_bundles'] == len(urecords) == 6 and ur['partition_count'] == 2
        assert uq['tier_sample_statistics']['tiers']['LibraryBatch']['sample_counts'] == {
            'PhysicalWell':3,'DirectRG':3,'unassigned':0}
        archive = json.loads((ud/'_unidex_resolved_config.json').read_text())['modes'][0]
        assert archive['tier_annotations']['LibraryBatch'] == {'ObservedRG1':'PhysicalWell','ObservedRG2':'DirectRG'}
        assert 'Z0001' not in archive['tier_annotations']['LibraryBatch']
        print('ULTIMA_OBSERVED_RG_RECONCILIATION=PASS', flush=True)
    print('TIER_ANNOTATION_ACCEPTANCE=' + ('PASS_WITH_PCR_DEFERRED' if args.skip_pcr else 'PASS'), flush=True)


if __name__ == '__main__':
    main()
