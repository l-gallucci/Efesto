# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Efesto contributors.
"""Developer genomic evidence for an existing reference search.

Reports reference architectures without changing annotations, rescuing hits or
assigning physiology. Coordinates come from explicit genome/GFF mappings, never
from numeric ORF suffixes. Missing context is not a functional negative.
"""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
from urllib.parse import unquote

ROLES = ('porin', 'periplasmic_cytochrome', 'outer_membrane_cytochrome')


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def table(path, required):
    with Path(path).open(newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)) or not set(required) <= set(fields):
            raise ValueError(f'{path}: missing or duplicated columns')
        rows = list(reader)
    if any(None in row or any(row.get(k) is None for k in required) for row in rows):
        raise ValueError(f'{path}: malformed TSV')
    return rows


def write(path, fields, rows):
    with Path(path).open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: json.dumps(row.get(k), separators=(',', ':'))
                if isinstance(row.get(k), (list, dict)) else row.get(k, '') for k in fields})


def load_gff(path):
    cds, lengths = {}, {}
    with Path(path).open() as handle:
        for line in handle:
            if line.startswith('##FASTA'):
                break
            if line.startswith('##sequence-region'):
                parts = line.split()
                if len(parts) != 4 or int(parts[2]) != 1 or int(parts[3]) < 1:
                    raise ValueError('Invalid GFF sequence-region')
                contig, length = unquote(parts[1]), int(parts[3])
                if contig in lengths and lengths[contig] != length:
                    raise ValueError('Conflicting GFF contig lengths')
                lengths[contig] = length
            if line.startswith('#') or not line.strip():
                continue
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) != 9:
                raise ValueError('Expected nine GFF columns')
            if fields[2] != 'CDS':
                continue
            start, end = int(fields[3]), int(fields[4])
            if start < 1 or end < start or fields[6] not in {'+', '-', '.', '?'} or fields[7] not in {'0','1','2','.'}:
                raise ValueError('Invalid GFF CDS coordinates/strand/phase')
            attrs = {}
            for part in fields[8].split(';'):
                if not part:
                    continue
                key, sep, value = part.partition('=')
                if not sep or key in attrs:
                    raise ValueError('Ambiguous GFF attributes')
                attrs[key] = unquote(value)
            key = attrs.get('ID')
            if not key or key in cds:
                raise ValueError('CDS needs a unique GFF ID; use an unambiguous input')
            cds[key] = dict(gff_id=key, contig=unquote(fields[0]), start=start, end=end,
                strand=fields[6], phase=fields[7], partial=attrs.get('partial', 'unknown'))
    grouped = defaultdict(list)
    for item in cds.values():
        grouped[item['contig']].append(item)
    for contig, features in sorted(grouped.items()):
        members = sorted(features, key=lambda x:(x['start'], x['end'], x['gff_id']))
        for rank, item in enumerate(members):
            if contig in lengths and item['end'] > lengths[contig]:
                raise ValueError('CDS outside declared contig length')
            item.update(rank=rank, contig_length=lengths.get(contig),
                        contig_length_status='exact' if contig in lengths else 'not_available')
    return cds


def collect_candidates(hits, metadata):
    groups = defaultdict(list)
    for hit in hits:
        key = hit['genome'], hit['orf']
        if hit['reference_id'] not in metadata:
            raise ValueError('Search reference missing from metadata')
        if hit['reference_sha256'] != metadata[hit['reference_id']].get('sequence_sha256', hit['reference_sha256']):
            raise ValueError('Reference sequence metadata differs from search')
        score = float(hit['bitscore'])
        if not math.isfinite(score):
            raise ValueError('Invalid search bitscore')
        if hit['sequence_equivalent'] not in {'True','False'}:
            raise ValueError('Invalid sequence-equivalence flag')
        groups[key].append(hit)
    result = []
    for (genome, orf), rows in sorted(groups.items()):
        if len({x['target_sha256'] for x in rows}) != 1 or len({x['target_length'] for x in rows}) != 1:
            raise ValueError('Inconsistent target sequence in search evidence')
        maximum = max(float(x['bitscore']) for x in rows)
        best = [x for x in rows if float(x['bitscore'])==maximum]
        components = sorted({metadata[x['reference_id']].get('component','') for x in best} - {''})
        result.append(dict(genome=genome, orf=orf, target_length=int(rows[0]['target_length']),
            reference_ids=sorted(x['reference_id'] for x in best), roles=sorted({x['reference_role'] for x in best}),
            components=components, component_ambiguity=len(components)>1,
            exact_sequence=any(x['sequence_equivalent']=='True' for x in best),
            reference_evidence_scopes=sorted({x['reference_evidence_scope'] for x in best}),
            primary_references=sorted({x['primary_reference'] for x in best} - {''})))
    return result


def map_candidates(candidates, gffs, id_map):
    result = []
    for candidate in candidates:
        row = dict(candidate)
        key = row['genome'], row['orf']
        gff_id = id_map.get(key, row['orf'])
        coord = gffs.get(row['genome'], {}).get(gff_id)
        row.update(gff_id=gff_id, coordinate_status='gff_not_provided' if row['genome'] not in gffs else 'id_not_found')
        if coord:
            row.update(coord)
            # CDS may include its terminal stop. Nonzero phase/partial features
            # remain explicit, but an unrelated length is never silently used.
            phase = 0 if coord['phase']=='.' else int(coord['phase'])
            translated = (coord['end']-coord['start']+1-phase)//3
            row['coordinate_status'] = 'available' if translated-row['target_length'] in {0,1} else 'length_mismatch'
        result.append(row)
    # Distinct protein identifiers cannot masquerade as separate components
    # by mapping to the same physical feature.
    physical = {}
    for row in result:
        if row['coordinate_status'] != 'available':
            continue
        key = row['genome'], row['contig'], row['start'], row['end'], row['strand']
        if key in physical:
            raise ValueError('Multiple candidate proteins map to the same CDS coordinates')
        physical[key] = row['orf']
    return result


def role_matching(members):
    """Maximum distinct-protein matching; one protein cannot fill two roles."""
    def visit(index, used):
        if index == len(ROLES):
            return 0
        best = visit(index+1, used)
        for item in members:
            if item['orf'] not in used and ROLES[index] in item['roles']:
                best = max(best, 1+visit(index+1, used|{item['orf']}))
        return best
    return visit(0, set())


def neighborhoods(candidates, *, max_gap, max_span):
    by_contig = defaultdict(list)
    for row in candidates:
        if row['coordinate_status']=='available':
            by_contig[row['genome'],row['contig']].append(row)
    result = []
    for (genome,contig), members in sorted(by_contig.items()):
        blocks = []
        for item in sorted(members,key=lambda x:(x['start'],x['end'],x['orf'])):
            if (not blocks or item['start']-max(x['end'] for x in blocks[-1])-1 > max_gap or
                    max(item['end'],max(x['end'] for x in blocks[-1]))-blocks[-1][0]['start']+1 > max_span):
                blocks.append([])
            blocks[-1].append(item)
        for block in blocks:
            matched = role_matching(block)
            result.append(dict(genome=genome, contig=contig, start=min(x['start'] for x in block),
                end=max(x['end'] for x in block), orfs=[x['orf'] for x in block],
                observed_roles=sorted({r for x in block for r in x['roles']}),
                distinct_proteins_matching_pcc_roles=matched,
                pcc_role_status='three_role_candidate' if matched==3 else 'partial_or_other_reference_neighborhood',
                role_ambiguity=any(len(x['roles'])>1 for x in block),
                strands=sorted({x['strand'] for x in block}),
                partial_cds_observed=any(x['partial'] not in {'00','false','unknown'} for x in block),
                interpretation='component_similarity_and_proximity_only; no_operon_or_phenotype_assignment'))
    return result


def template_matches(candidates, rule, *, max_gap, max_span, max_intervening):
    slots = rule['components_in_transcription_order']
    by_contig = defaultdict(list)
    for row in candidates:
        if row['coordinate_status']=='available' and row['strand'] in {'+','-'}:
            by_contig[row['genome'],row['contig'],row['strand']].append(row)
    result = []
    for (genome,contig,strand), members in sorted(by_contig.items()):
        pools = [sorted((x for x in members if component in x['components']),key=lambda x:(x['start'],x['orf'])) for component in slots]
        def visit(chosen):
            if len(chosen)==len(slots):
                ordered = sorted(chosen,key=lambda x:x['start'])
                result.append(dict(genome=genome,contig=contig,strand=strand,rule_id=rule['id'],
                    start=ordered[0]['start'],end=max(x['end'] for x in chosen),
                    orfs_in_transcription_order=[x['orf'] for x in chosen],
                    components_in_transcription_order=slots,
                    intervening_cds=[abs(a['rank']-b['rank'])-1 for a,b in zip(chosen,chosen[1:])],
                    gaps_bp=[b['start']-a['end']-1 for a,b in zip(ordered,ordered[1:])],
                    all_sequence_equivalent=all(x['exact_sequence'] for x in chosen),
                    partial_cds_observed=any(x['partial'] not in {'00','false','unknown'} for x in chosen),
                    status='reference_architecture_observed',primary_reference=rule['primary_reference'],
                    scope_note=rule['scope_note'],physiology_assignment='not_assigned'))
                if len(result)>10000:
                    raise ValueError('Too many architecture alternatives; narrow the declared search window')
                return
            for item in pools[len(chosen)]:
                if any(item['orf']==x['orf'] for x in chosen):
                    continue
                if chosen:
                    prev=chosen[-1]
                    if (strand=='+' and item['start']<=prev['start']) or (strand=='-' and item['start']>=prev['start']):
                        continue
                    left,right=sorted([prev,item],key=lambda x:x['start'])
                    if right['start']-left['end']-1>max_gap or abs(item['rank']-prev['rank'])-1>max_intervening:
                        continue
                    if max(x['end'] for x in chosen+[item])-min(x['start'] for x in chosen+[item])+1>max_span:
                        continue
                visit(chosen+[item])
        visit([])
    return result


def assess_templates(candidates, rules, matches, *, max_span):
    result=[]
    for rule in rules:
        relevant=[x for x in matches if x['rule_id']==rule['id']]
        for anchor in candidates:
            if rule['anchor'] not in anchor['components']:
                continue
            supported=[x for x in relevant if x['genome']==anchor['genome'] and anchor['orf'] in x['orfs_in_transcription_order']]
            nearby=[]
            if anchor['coordinate_status']=='available':
                nearby=[x for x in candidates if x['genome']==anchor['genome'] and x['coordinate_status']=='available'
                    and x['contig']==anchor['contig'] and max(x['end'],anchor['end'])-min(x['start'],anchor['start'])+1<=max_span]
            found={c for x in nearby for c in x['components']}
            result.append(dict(genome=anchor['genome'],orf=anchor['orf'],rule_id=rule['id'],
                coordinate_status=anchor['coordinate_status'],architecture_count=len(supported),
                status='reference_architecture_observed' if supported else 'not_evaluable' if anchor['coordinate_status']!='available' else 'reference_architecture_not_observed',
                required_components=rule['components_in_transcription_order'],
                components_not_observed_in_window=sorted(set(rule['components_in_transcription_order'])-found),
                absence_interpretation='not_a_functional_negative'))
    return result


def validate_rules(config, known_components):
    rules=config.get('templates',[])
    if config.get('schema')!='developer-reference-context-v1' or not isinstance(rules,list):
        raise ValueError('Unsupported reference-context rules')
    seen=set()
    for rule in rules:
        slots=rule.get('components_in_transcription_order',[])
        if not rule.get('id') or rule['id'] in seen or len(slots)<2 or len(set(slots))!=len(slots):
            raise ValueError('Invalid/duplicated template or components')
        seen.add(rule['id'])
        if not set(slots)<=known_components or rule.get('anchor') not in slots or not rule.get('primary_reference') or not rule.get('scope_note'):
            raise ValueError('Template needs known components, anchor and bounded primary evidence')
    return rules


def run(args):
    source=args.search_dir
    manifest=json.loads((source/'reference_search_manifest.json').read_text())
    evidence=source/'Efesto-reference-evidence.tsv'
    if manifest.get('status')!='complete' or digest(evidence)!=manifest.get('output_sha256',{}).get(evidence.name):
        raise ValueError('A complete, checksum-verified reference search is required')
    if digest(args.reference_metadata)!=manifest['source_sha256']['metadata']:
        raise ValueError('Reference metadata differs from the search input')
    metadata_rows=table(args.reference_metadata,('reference_id','role','evidence_scope'))
    metadata={x['reference_id']:x for x in metadata_rows}
    if len(metadata)!=len(metadata_rows):
        raise ValueError('Repeated reference metadata')
    hits=table(evidence,('genome','orf','reference_id','bitscore','reference_role','target_length','target_sha256','reference_sha256','reference_evidence_scope','primary_reference','sequence_equivalent'))
    candidates=collect_candidates(hits,metadata)
    rules_data=json.loads(args.rules.read_text())
    rules=validate_rules(rules_data,{x.get('component','') for x in metadata_rows}-{''})
    gffs={};gff_hashes={}
    for row in table(args.genome_gff_map,('genome','gff_file')):
        genome=row['genome'];path=Path(row['gff_file'])
        if not path.is_absolute():path=args.genome_gff_map.parent/path
        if genome not in manifest['genome_sha256'] or genome in gffs:
            raise ValueError('Unknown or repeated genome/GFF mapping')
        gffs[genome]=load_gff(path);gff_hashes[genome]=digest(path)
    ids={}
    if args.id_map:
        for row in table(args.id_map,('genome','orf','gff_id')):
            key=row['genome'],row['orf']
            if key in ids or not all(key) or not row['gff_id'] or row['genome'] not in manifest['genome_sha256']:
                raise ValueError('Invalid or duplicated explicit identifier mapping')
            ids[key]=row['gff_id']
    candidates=map_candidates(candidates,gffs,ids)
    groups=neighborhoods(candidates,max_gap=args.max_bp_gap,max_span=args.max_span_bp)
    matches=[]
    for rule in rules:matches.extend(template_matches(candidates,rule,max_gap=args.max_bp_gap,max_span=args.max_span_bp,max_intervening=args.max_intervening_cds))
    matches.sort(key=lambda x:(x['genome'],x['contig'],x['start'],x['end'],x['rule_id'],x['orfs_in_transcription_order']))
    for index,match in enumerate(matches,1):match['context_id']=f'refctx_{index:06d}'
    for row in candidates:
        contexts=[x for x in matches if x['genome']==row['genome'] and row['orf'] in x['orfs_in_transcription_order']]
        row['context_ids']=[x['context_id'] for x in contexts]
        row['contextual_component_candidates']=sorted({x['components_in_transcription_order'][x['orfs_in_transcription_order'].index(row['orf'])] for x in contexts})
        row['gene_orthology_assignment']='not_assigned'
    assessments=assess_templates(candidates,rules,matches,max_span=args.max_span_bp)
    pairs=[]
    for left in matches:
        for right in matches:
            if (left['rule_id'],right['rule_id'])!=('NetPdsA','MtrCAB') or (left['genome'],left['contig'])!=(right['genome'],right['contig']):continue
            a,b=sorted([left,right],key=lambda x:x['start']);gap=b['start']-a['end']-1
            if 0<=gap<=args.max_bp_gap:
                pairs.append(dict(genome=a['genome'],contig=a['contig'],context_a=a['context_id'],context_b=b['context_id'],gap_bp=gap,
                    orientation='divergent' if (a['strand'],b['strand'])==('-','+') else 'convergent' if (a['strand'],b['strand'])==('+','-') else 'same_strand',
                    interpretation='reference_locus_arrangement_only; not_iron_specific'))
    if args.out.exists():raise ValueError('Choose a new context output directory')
    if args.out.resolve().is_relative_to(source.resolve()):raise ValueError('Context output must be outside the immutable search directory')
    args.out.mkdir(parents=True)
    # Empty outputs keep their schemas, so an absent architecture remains visible.
    write(args.out/'Efesto-reference-components.tsv',('genome','orf','reference_ids','roles','components','component_ambiguity','exact_sequence','reference_evidence_scopes','primary_references','gff_id','coordinate_status','contig','start','end','strand','phase','partial','contig_length','contig_length_status','context_ids','contextual_component_candidates','gene_orthology_assignment'),candidates)
    write(args.out/'Efesto-reference-neighborhoods.tsv',('genome','contig','start','end','orfs','observed_roles','distinct_proteins_matching_pcc_roles','pcc_role_status','role_ambiguity','strands','partial_cds_observed','interpretation'),groups)
    write(args.out/'Efesto-reference-architectures.tsv',('context_id','genome','contig','rule_id','strand','start','end','orfs_in_transcription_order','components_in_transcription_order','intervening_cds','gaps_bp','all_sequence_equivalent','partial_cds_observed','status','primary_reference','scope_note','physiology_assignment'),matches)
    write(args.out/'Efesto-reference-rule-assessments.tsv',('genome','orf','rule_id','coordinate_status','architecture_count','status','required_components','components_not_observed_in_window','absence_interpretation'),assessments)
    coverage=[dict(genome=genome,rule_id=rule['id'],anchor_candidates=sum(x['genome']==genome and rule['anchor'] in x['components'] for x in candidates),observed_architectures=sum(x['genome']==genome and x['rule_id']==rule['id'] for x in matches),interpretation='zero_is_not_a_functional_negative') for genome in sorted(manifest['genome_sha256']) for rule in rules]
    write(args.out/'Efesto-reference-rule-coverage.tsv',('genome','rule_id','anchor_candidates','observed_architectures','interpretation'),coverage)
    write(args.out/'Efesto-reference-paired-context.tsv',('genome','contig','context_a','context_b','gap_bp','orientation','interpretation'),pairs)
    result=dict(schema='developer-reference-context-v1',assessment_scope='development_reference_architecture_only',modifies_annotations=False,
        independent_accuracy_claim=False,physiology_assignment=False,window_parameters=dict(max_bp_gap=args.max_bp_gap,max_span_bp=args.max_span_bp,max_intervening_cds=args.max_intervening_cds),
        parameter_scope='declared_development_windows; not_validated_functional_thresholds',candidate_proteins=len(candidates),reference_architectures=len(matches),
        gff_sha256=gff_hashes,source_manifest_sha256=digest(source/'reference_search_manifest.json'),metadata_sha256=digest(args.reference_metadata),
        rules_sha256=digest(args.rules),genome_gff_map_sha256=digest(args.genome_gff_map),id_map_sha256=digest(args.id_map) if args.id_map else None,
        script_sha256=digest(__file__),output_sha256={p.name:digest(p) for p in args.out.glob('*.tsv')})
    (args.out/'reference_context_manifest.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('search-dir','reference-metadata','rules','genome-gff-map','out'):parser.add_argument('--'+name,type=Path,required=True)
    parser.add_argument('--id-map',type=Path)
    parser.add_argument('--max-bp-gap',type=int,default=2000)
    parser.add_argument('--max-span-bp',type=int,default=20000)
    parser.add_argument('--max-intervening-cds',type=int,default=1)
    args=parser.parse_args()
    if args.max_bp_gap<0 or args.max_span_bp<1 or args.max_intervening_cds<0:parser.error('Nonnegative gaps/counts and a positive span are required')
    try:result=run(args)
    except (OSError,ValueError,KeyError,TypeError) as exc:parser.exit(2,f'[ERROR] {exc}\n')
    print(f"Recorded {result['reference_architectures']} reference architectures; no annotations changed")


if __name__=='__main__':main()
