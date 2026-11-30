# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Efesto contributors.
"""Private comparison of separate reference, context and HMM evidence.

A reference match is not ground truth. The table reports observations and actual
filter decisions, without rescuing hits, resolving orthology or scoring accuracy.
Only reference candidates are retained in memory while HMM tables are streamed.
"""
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path

from efesto.hmmer import _complete_table, _fingerprint
from efesto._reference_context import digest, table, write
from efesto._reference_workflow import _write_manifest

FIELDS = ('genome', 'original_orf', 'output_orf', 'reference_ids',
          'reference_components', 'reference_component_ambiguity',
          'exact_reference_sequence', 'reference_evidence_scopes', 'primary_references',
          'coordinate_status', 'reference_context_ids', 'reference_architectures',
          'contextual_component_candidates', 'reportable_hmm_matches',
          'selected_hmm', 'selected_category', 'selected_bitscore', 'selected_evalue',
          'final_category', 'hmm_final_decision', 'hmm_filter_reason_codes',
          'observation', 'review_state', 'gene_orthology_assignment', 'annotation_action')


def _array(row, field):
    value = json.loads(row[field])
    if not isinstance(value, list):
        raise ValueError('Expected a JSON array: ' + field)
    return value


def compare_rows(components, architectures, decisions, raw_matches):
    """Exact genome/original-ORF join, retaining all reference ties and HMM pairs."""
    indexed = {}
    for row in decisions:
        key = row['genome'], row['original_orf']
        if not all(key) or key in indexed:
            raise ValueError('Missing or duplicated selected-HMM decision identity')
        if row['final_decision'] not in {'retained', 'rescued', 'excluded'}:
            raise ValueError('Unknown final HMM decision')
        indexed[key] = row
    contexts = {}
    for row in architectures:
        key = row['genome'], row['context_id']
        if key in contexts:
            raise ValueError('Repeated genome/context identifier')
        contexts[key] = row
    result, seen = [], set()
    for row in sorted(components, key=lambda r: (r['genome'], r['orf'])):
        key = row['genome'], row['orf']
        if key in seen:
            raise ValueError('Repeated reference candidate identity')
        seen.add(key)
        decision = indexed.get(key)
        matches = sorted(raw_matches.get(key, []), key=lambda r: (-r['bitscore'], r['model']))
        if bool(decision) != bool(matches):
            raise ValueError('HMM search pairs and selected-candidate decisions disagree')
        if len({m['model'] for m in matches}) != len(matches):
            raise ValueError('Repeated reportable model/target pair')
        if decision:
            selected = next((m for m in matches if m['model'] == decision['hmm_stem']), None)
            if selected is None:
                raise ValueError('Selected HMM is absent from reportable pairs')
            if (float(decision['bitscore']) != selected['bitscore'] or
                    float(decision['evalue']) != selected['evalue'] or
                    selected['bitscore'] != max(m['bitscore'] for m in matches)):
                raise ValueError('Selected HMM scores differ from the searched pairs')
        ids = _array(row, 'context_ids')
        rule_ids = []
        for identifier in ids:
            context = contexts.get((row['genome'], identifier))
            if context is None or row['orf'] not in _array(context, 'orfs_in_transcription_order'):
                raise ValueError('Reference context does not contain the candidate')
            rule_ids.append(context['rule_id'])
        retained = decision and decision['final_decision'] in {'retained', 'rescued'}
        observation = ('hmm_retained' if retained else 'selected_hmm_filtered' if decision
                       else 'no_reportable_hmm_match')
        review = ('co_observed_evidence' if retained and ids else
                  'architecture_observed_hmm_filtered' if ids and decision else
                  'architecture_observed_without_reportable_hmm' if ids else
                  'reference_similarity_only_no_complete_architecture')
        result.append(dict(genome=key[0], original_orf=key[1],
            output_orf=decision['orf'] if decision else key[1],
            reference_ids=_array(row, 'reference_ids'),
            reference_components=_array(row, 'components'),
            reference_component_ambiguity=row['component_ambiguity'],
            exact_reference_sequence=row['exact_sequence'],
            reference_evidence_scopes=_array(row, 'reference_evidence_scopes'),
            primary_references=_array(row, 'primary_references'),
            coordinate_status=row['coordinate_status'], reference_context_ids=ids,
            reference_architectures=sorted(set(rule_ids)),
            contextual_component_candidates=_array(row, 'contextual_component_candidates'),
            reportable_hmm_matches=matches,
            selected_hmm=decision['hmm_stem'] if decision else '',
            selected_category=decision['category_before_filter'] if decision else '',
            selected_bitscore=decision['bitscore'] if decision else '',
            selected_evalue=decision['evalue'] if decision else '',
            final_category=decision['final_category'] if decision else '',
            hmm_final_decision=decision['final_decision'] if decision else 'not_selected',
            hmm_filter_reason_codes=_array(decision, 'reason_codes') if decision else [],
            observation=observation, review_state=review,
            gene_orthology_assignment='not_assigned', annotation_action='no_change'))
    return result


def _candidate_decisions(path, candidates, genomes):
    required = {'genome', 'original_orf', 'orf', 'hmm_stem', 'final_decision',
                'category_before_filter', 'bitscore', 'evalue', 'final_category', 'reason_codes'}
    result = []
    with Path(path).open(newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)) or not required <= set(fields):
            raise ValueError('Missing or duplicated HMM decision columns')
        for row in reader:
            if None in row or any(row.get(k) is None for k in required):
                raise ValueError('Malformed HMM decision row')
            if row['genome'] not in genomes:
                raise ValueError('HMM decision from an unsearched genome')
            if row['original_orf'] in candidates[row['genome']]:
                result.append(row)
    return result


def _read_pairs(path, candidates, model, category, max_evalue):
    """Read reportable pairs; the source runner already applied its score gate."""
    matches = []
    with path.open() as handle:
        for line in handle:
            if line.startswith('#') or not line.strip():
                continue
            parts = line.split()
            if len(parts) < 6:
                raise ValueError('Malformed HMMER table: ' + str(path))
            evalue, score = float(parts[4]), float(parts[5])
            if not math.isfinite(evalue) or not math.isfinite(score) or evalue < 0:
                raise ValueError('Non-finite or invalid HMMER score')
            if parts[0] in candidates and evalue <= max_evalue:
                matches.append((parts[0], dict(model=model, category=category,
                                               bitscore=score, evalue=evalue)))
    return matches


def write_comparison(attempt, *, decisions_path, faa_files, cat_hmms, cutoffs,
                     tblout_dir, max_evalue=1e-5, zero_cutoff_min_bitscore=30):
    """Verify provenance before distinguishing missing searches from no match."""
    attempt = Path(attempt)
    out = attempt / 'comparison'
    if out.exists():
        raise ValueError('Choose a fresh reference comparison destination')
    out.mkdir()
    manifest = dict(schema='developer-reference-hmm-comparison-v1', status='running',
                    modifies_annotations=False, biological_accuracy_claim=False,
                    observation_scope='reference_candidates_only; not_whole_proteome_recall',
                    implementation_sha256=digest(__file__),
                    reportability=dict(max_evalue=max_evalue,
                        no_match_interpretation='no_reportable_pair_in_searched_library; not_functional_absence'))
    path = out / 'reference_comparison_manifest.json'
    _write_manifest(path, manifest)
    try:
        if not math.isfinite(max_evalue) or max_evalue < 0:
            raise ValueError('Finite nonnegative max_evalue required')
        workflow = json.loads((attempt / 'reference_workflow_manifest.json').read_text())
        context_dir = attempt / 'context'
        context_manifest = json.loads((context_dir / 'reference_context_manifest.json').read_text())
        if workflow['status'] != 'complete' or digest(context_dir / 'reference_context_manifest.json') != workflow['context_manifest_sha256']:
            raise ValueError('A complete, verified reference workflow is required')
        for name in ('Efesto-reference-components.tsv', 'Efesto-reference-architectures.tsv'):
            if digest(context_dir / name) != context_manifest['output_sha256'].get(name):
                raise ValueError('Reference output checksum mismatch: ' + name)
        genomes = {p.name: _fingerprint(p)['sha256'] for p in faa_files}
        if len(genomes) != len(faa_files) or genomes != workflow['genome_sha256']:
            raise ValueError('Selected proteomes differ from the reference search')
        components = table(context_dir / 'Efesto-reference-components.tsv',
                           ('genome','orf','reference_ids','context_ids'))
        architectures = table(context_dir / 'Efesto-reference-architectures.tsv',
                              ('genome','context_id','rule_id','orfs_in_transcription_order'))
        candidates = defaultdict(set)
        for row in components:
            if row['genome'] not in genomes:
                raise ValueError('Reference candidate from an unsearched genome')
            candidates[row['genome']].add(row['orf'])
        raw, source_hashes = defaultdict(list), {}
        profile_hashes = {}
        for category, profiles in cat_hmms.items():
            for model, profile in profiles:
                if model in profile_hashes:
                    raise ValueError('Repeated HMM model identifier')
                profile_hashes[model] = _fingerprint(profile)['sha256']
                effective = max(cutoffs.get(model, 0) if cutoffs.get(model, 0) > 0 else zero_cutoff_min_bitscore, 0)
                for genome in genomes:
                    source = Path(tblout_dir) / f'{genome}__{model}.tblout'
                    if not _complete_table(source):
                        raise ValueError('Missing or incomplete HMMER search: ' + source.name)
                    provenance = json.loads(source.with_name(source.name + '.cache.json').read_text())
                    source_sha = _fingerprint(source)['sha256']
                    inputs = provenance['inputs']
                    if (source_sha != provenance['tblout_sha256'] or
                        inputs['faa']['sha256'] != genomes[genome] or
                        inputs['hmm']['sha256'] != profile_hashes[model] or
                        inputs['cutoff'] != effective):
                        raise ValueError('HMMER search provenance mismatch: ' + source.name)
                    source_hashes[source.name] = source_sha
                    for orf, match in _read_pairs(source, candidates[genome], model, category, max_evalue):
                        match['search_bitscore_cutoff'] = effective
                        if match['bitscore'] < effective:
                            raise ValueError('Reported HMM pair is below its search threshold')
                        raw[genome, orf].append(match)
        decisions = _candidate_decisions(decisions_path, candidates, genomes)
        result = compare_rows(components, architectures, decisions, raw)
        output = out / 'Efesto-reference-hmm-comparison.tsv'
        write(output, FIELDS, result)
        manifest.update(status='complete', reference_candidates=len(result),
                        observations=dict(Counter(r['observation'] for r in result)),
                        review_states=dict(Counter(r['review_state'] for r in result)),
                        genome_sha256=genomes, model_sha256=profile_hashes,
                        source_tblout_sha256=source_hashes,
                        decisions_sha256=digest(decisions_path),
                        reference_workflow_sha256=digest(attempt / 'reference_workflow_manifest.json'),
                        output_sha256={output.name:digest(output)})
        _write_manifest(path, manifest)
        return output
    except Exception as error:
        manifest.update(status='failed', error=str(error))
        _write_manifest(path, manifest)
        raise
