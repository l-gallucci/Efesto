# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Efesto contributors.
"""Cross-channel bookkeeping with synthetic data, not biological validation."""
import csv
import json
from pathlib import Path

import pytest

from efesto import _reference_comparison as comparison
from efesto._reference_context import digest, write


def candidate(genome='one.faa', orf='shared', ids=None):
    return dict(genome=genome, orf=orf, reference_ids='["r1","r2"]',
        components='["OmbB","OmbC"]', component_ambiguity='True', exact_sequence='True',
        reference_evidence_scopes='["system_experimental"]', primary_references='["doi:fixture"]',
        coordinate_status='available' if ids else 'gff_not_provided',
        context_ids=json.dumps(ids or []), contextual_component_candidates='["OmbB"]' if ids else '[]')


def decision(genome='one.faa', orf='shared', final='retained'):
    return dict(genome=genome, original_orf=orf, orf='BAKTA_0001', hmm_stem='h1',
        category_before_filter='Iron-Reduction', bitscore='50', evalue='1e-20',
        final_category='Iron-Reduction' if final!='excluded' else '',
        final_decision=final, reason_codes='["rule:excluded"]' if final=='excluded' else '[]')


def architecture(genome='one.faa'):
    return dict(genome=genome, context_id='c1', rule_id='reference_system',
                orfs_in_transcription_order='["shared","other"]')


def pair(model='h1', score=50):
    return dict(model=model, category='Iron-Reduction', bitscore=score, evalue=1e-20)


def test_genome_scoping_original_ids_and_reference_ties_survive():
    components=[candidate(ids=['c1']),candidate(genome='two.faa')]
    decisions=[decision(),decision(genome='two.faa',final='excluded')]
    raw={('one.faa','shared'):[pair('h2',40),pair()],('two.faa','shared'):[pair()]}
    out=comparison.compare_rows(components,[architecture()],decisions,raw)
    assert [r['observation'] for r in out]==['hmm_retained','selected_hmm_filtered']
    assert out[0]['original_orf']=='shared' and out[0]['output_orf']=='BAKTA_0001'
    assert out[0]['reference_components']==['OmbB','OmbC']
    assert out[0]['contextual_component_candidates']==['OmbB']
    assert [r['model'] for r in out[0]['reportable_hmm_matches']]==['h1','h2']
    assert out[1]['hmm_filter_reason_codes']==['rule:excluded']
    assert all(r['gene_orthology_assignment']=='not_assigned' and r['annotation_action']=='no_change' for r in out)


def test_architecture_without_reportable_hmm_is_review_candidate_not_auto_rescue():
    out=comparison.compare_rows([candidate(ids=['c1'])],[architecture()],[],{})[0]
    assert out['observation']=='no_reportable_hmm_match'
    assert out['review_state']=='architecture_observed_without_reportable_hmm'
    assert out['hmm_final_decision']=='not_selected' and out['annotation_action']=='no_change'


def test_partial_or_unavailable_context_is_not_a_functional_negative():
    out=comparison.compare_rows([candidate()],[],[],{})[0]
    assert out['coordinate_status']=='gff_not_provided'
    assert out['review_state']=='reference_similarity_only_no_complete_architecture'
    assert out['reference_architectures']==[]


def test_filtered_architecture_is_not_silently_called_absent():
    out=comparison.compare_rows([candidate(ids=['c1'])],[architecture()],[decision(final='excluded')],
                                {('one.faa','shared'):[pair()]})[0]
    assert out['review_state']=='architecture_observed_hmm_filtered'


@pytest.mark.parametrize('decisions,raw', [([decision()],{}),([],{('one.faa','shared'):[pair()]}),
    ([decision()],{('one.faa','shared'):[pair('different')]})])
def test_missing_or_inconsistent_hmm_evidence_cannot_be_reported_as_no_match(decisions,raw):
    with pytest.raises(ValueError):comparison.compare_rows([candidate()],[],decisions,raw)


def test_context_ids_cannot_cross_genome_boundaries():
    with pytest.raises(ValueError,match='does not contain'):
        comparison.compare_rows([candidate(ids=['c1'])],[architecture(genome='two.faa')],[],{})


@pytest.mark.parametrize('what',['candidate','decision','context'])
def test_ambiguous_duplicate_keys_are_rejected(what):
    components=[candidate(ids=['c1'])];decisions=[decision()];contexts=[architecture()]
    {'candidate':components,'decision':decisions,'context':contexts}[what].append(
        {'candidate':components,'decision':decisions,'context':contexts}[what][0])
    with pytest.raises(ValueError):comparison.compare_rows(components,contexts,decisions,{('one.faa','shared'):[pair()]})


@pytest.fixture
def files(tmp_path):
    attempt=tmp_path/'attempt';context=attempt/'context';context.mkdir(parents=True)
    c=candidate();a=architecture()
    write(context/'Efesto-reference-components.tsv',tuple(c),[c])
    write(context/'Efesto-reference-architectures.tsv',tuple(a),[])
    cm=context/'reference_context_manifest.json'
    cm.write_text(json.dumps(dict(output_sha256={p.name:digest(p) for p in context.glob('*.tsv')})))
    faa=tmp_path/'one.faa';faa.write_text('>shared\nMACDEF\n')
    (attempt/'reference_workflow_manifest.json').write_text(json.dumps(dict(status='complete',
        context_manifest_sha256=digest(cm),genome_sha256={faa.name:digest(faa)})))
    profile=tmp_path/'h1.hmm';profile.write_text('synthetic profile identity')
    cache=tmp_path/'cache';cache.mkdir()
    tblout=cache/'one.faa__h1.tblout';tblout.write_text('shared - h1 - 1e-20 50\n# [ok]\n')
    receipt=dict(inputs=dict(faa=dict(sha256=digest(faa)),hmm=dict(sha256=digest(profile)),cutoff=30),tblout_sha256=digest(tblout))
    (cache/(tblout.name+'.cache.json')).write_text(json.dumps(receipt))
    d=decision();dp=tmp_path/'decisions.tsv';write(dp,tuple(d),[d])
    return dict(attempt=attempt,decisions_path=dp,faa_files=[faa],
        cat_hmms={'Iron-Reduction':[('h1',profile)]},cutoffs={'h1':0},tblout_dir=cache)


def run_files(files):
    args=dict(files);attempt=args.pop('attempt');return comparison.write_comparison(attempt,**args)


def test_verified_comparison_records_search_scope_and_output_hash(files):
    out=run_files(files)
    record=json.loads((out.parent/'reference_comparison_manifest.json').read_text())
    assert record['status']=='complete' and record['observations']=={'hmm_retained':1}
    assert record['biological_accuracy_claim'] is False
    assert record['output_sha256'][out.name]==digest(out)
    assert record['model_sha256']=={'h1':digest(files['cat_hmms']['Iron-Reduction'][0][1])}


@pytest.mark.parametrize('change',['missing','incomplete','tampered','changed_faa','changed_model','changed_cutoff','changed_context'])
def test_stale_or_incomplete_inputs_are_not_no_hit_cases(files,change):
    tblout=files['tblout_dir']/'one.faa__h1.tblout'
    if change=='missing':tblout.unlink()
    if change=='incomplete':tblout.write_text('shared - h1 - 1e-20 50\n')
    if change=='tampered':tblout.write_text('shared - h1 - 1e-20 99\n# [ok]\n')
    if change=='changed_faa':files['faa_files'][0].write_text('>shared\nMQQQ\n')
    if change=='changed_model':files['cat_hmms']['Iron-Reduction'][0][1].write_text('changed profile')
    if change=='changed_cutoff':files['cutoffs']['h1']=40
    if change=='changed_context':(files['attempt']/'context/Efesto-reference-components.tsv').write_text('changed')
    with pytest.raises((ValueError,OSError)):run_files(files)
    record=json.loads((files['attempt']/'comparison/reference_comparison_manifest.json').read_text())
    assert record['status']=='failed'
    assert not (files['attempt']/'comparison/Efesto-reference-hmm-comparison.tsv').exists()


@pytest.mark.parametrize('change', ['score', 'evalue', 'not_highest', 'duplicate'])
def test_stale_selected_scores_or_duplicate_search_pairs_are_rejected(change):
    d=decision();raw=[pair()]
    if change=='score':d['bitscore']='49'
    if change=='evalue':d['evalue']='1e-5'
    if change=='not_highest':raw.append(pair('other',60))
    if change=='duplicate':raw.append(pair())
    with pytest.raises(ValueError):
        comparison.compare_rows([candidate()],[],[d],{('one.faa','shared'):raw})



def test_only_reference_candidates_are_retained_from_decision_stream(tmp_path):
    from collections import defaultdict
    rows=[decision(orf='unrelated_'+str(i)) for i in range(1000)]+[decision()]
    p=tmp_path/'decisions.tsv';write(p,tuple(rows[0]),rows)
    kept=comparison._candidate_decisions(p,defaultdict(set,{'one.faa':{'shared'}}),{'one.faa'})
    assert len(kept)==1 and kept[0]['original_orf']=='shared'


def test_unsearched_genome_in_nonreference_decision_is_rejected(tmp_path):
    from collections import defaultdict
    d=decision(genome='other.faa',orf='unrelated');p=tmp_path/'decisions.tsv';write(p,tuple(d),[d])
    with pytest.raises(ValueError,match='unsearched genome'):
        comparison._candidate_decisions(p,defaultdict(set,{'one.faa':{'shared'}}),{'one.faa'})
