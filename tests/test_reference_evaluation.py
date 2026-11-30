# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Efesto contributors.
"""Benchmark edge cases and exact, scoped, independently reviewed labels."""
import importlib.util
import math
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def script(name):
    spec=importlib.util.spec_from_file_location(name,ROOT/'scripts'/(name+'.py'))
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);return module


@pytest.mark.parametrize('tp,fp,fn,expected',[(0,1,1,0),(0,0,1,0),(0,1,0,0),(1,0,0,1),(2,1,2,4/7)])
def test_legacy_f1_is_defined_from_counts_even_without_true_positives(tp,fp,fn,expected):
    precision,recall,f1=script('benchmark_fegenie').prf(dict(TP=tp,FP=fp,FN=fn,TN=0))
    assert f1==pytest.approx(expected)
    if tp+fp==0:assert math.isnan(precision)
    if tp+fn==0:assert math.isnan(recall)


def test_no_eligible_positives_or_predictions_does_not_become_perfect_f1():
    assert math.isnan(script('benchmark_fegenie').prf(dict(TP=0,FP=0,FN=0,TN=10))[2])


def ref(orf='orf1',label='positive',**updates):
    row=dict(genome='g.faa',orf=orf,target='family:A',label=label,review_status='approved',
             partition='development',level='family',protein_accession='TEST.1',sequence_sha256='a'*64,
             primary_reference='https://example.org/primary',evidence_locator='Figure 2',
             group_id='group1',training_overlap='unknown')
    return dict(row,**updates)


def test_exact_ids_scoped_by_genome_and_unknowns_not_called_negatives():
    evaluator=script('evaluate_reference_panel')
    refs=[ref(),ref(genome='other.faa',label='negative'),ref(orf='unreviewed',label='unknown',review_status='pending')]
    predictions=[dict(genome='g.faa',orf='orf1',target='family:A')]*2
    predictions += [dict(genome='g.faa',orf='unreviewed',target='family:A'),
                    dict(genome='g.faa',orf='orf1_extra',target='family:A')]
    result=evaluator.evaluate(refs,predictions,partition='development',level='family')
    assert result['overall']==dict(TP=1,FP=0,FN=0,TN=1,precision=1,recall=1,f1=1)
    assert result['unassessed_prediction_pairs']==2
    assert result['scored_reference_pairs']==2
    assert result['independent_generalization_claim'] is False


def test_zero_tp_failure_is_zero_f1_in_reference_evaluation():
    evaluator=script('evaluate_reference_panel')
    result=evaluator.evaluate([ref(),ref(orf='alternative',label='negative')],
        [dict(genome='g.faa',orf='alternative',target='family:A')],partition='development',level='family')
    assert result['overall']['f1']==0


@pytest.mark.parametrize('changes',[dict(evidence_locator=''),dict(sequence_sha256=''),
                                  dict(partition='test'),dict(review_status='invalid')])
def test_untraceable_or_training_overlap_unchecked_labels_are_rejected(changes):
    row=ref(**changes);evaluator=script('evaluate_reference_panel')
    with pytest.raises(ValueError):
        evaluator.evaluate([row],[],partition=row['partition'],level='family')


def test_duplicate_identity_is_rejected_even_with_conflicting_labels():
    with pytest.raises(ValueError,match='duplicated'):
        script('evaluate_reference_panel').evaluate([ref(),ref(label='negative')],[],partition='development',level='family')


def test_pending_panel_cannot_generate_accuracy_claims():
    with pytest.raises(ValueError,match='No approved'):
        script('evaluate_reference_panel').evaluate([ref(label='unknown',review_status='pending')],[],partition='development',level='family')


@pytest.mark.parametrize('same_sequence',[True,False])
def test_sequence_and_group_leakage_between_partitions_are_rejected(same_sequence):
    training=ref(orf='train')
    test=ref(orf='test',partition='test',training_overlap='none_detected',
             group_id='different' if same_sequence else 'group1',
             sequence_sha256='a'*64 if same_sequence else 'b'*64)
    with pytest.raises(ValueError,match='crosses dataset partitions'):
        script('evaluate_reference_panel').evaluate([training,test],[],partition='test',level='family')
