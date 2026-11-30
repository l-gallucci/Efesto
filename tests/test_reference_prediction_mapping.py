# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Efesto contributors.
"""Verify bookkeeping, not biological classifier accuracy."""
import importlib.util
from pathlib import Path

import pytest

PATH = Path(__file__).resolve().parents[1] / 'scripts/map_reference_predictions.py'
spec = importlib.util.spec_from_file_location('reference_mapping', PATH)
mapper = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mapper)


def decision(model='MtrA', target='family:MtrA', **updates):
    return dict(dict(tool='efesto', model=model, target=target, level='family',
                     decision='map', rationale='Explicit family scope'), **updates)


def prediction(genome='g.faa', orf='orf1', model='MtrA'):
    return dict(genome=genome, orf=orf, model=model)


def test_exact_model_ids_and_level_scoping_are_required():
    with pytest.raises(ValueError, match='lack explicit mapping'):
        mapper.map_predictions([prediction(model='MtrA-like')], [decision()], tool='efesto', level='family')
    with pytest.raises(ValueError, match='lack explicit mapping'):
        mapper.map_predictions([prediction()], [decision(level='function')], tool='efesto', level='family')


def test_identical_orf_ids_in_different_genomes_stay_separate():
    rows, report = mapper.map_predictions([prediction(), prediction(genome='other.faa'), prediction()],
                                         [decision()], tool='efesto', level='family')
    assert len(rows) == 2
    assert report['input_prediction_rows'] == 3
    assert report['mapped_prediction_pairs'] == 2
    assert report['biological_mapping_validated'] is False


def test_multiple_targets_and_models_can_converge_without_double_counting():
    rows, _ = mapper.map_predictions([prediction(), prediction(model='other')],
        [decision(), decision(target='family:broad'), decision(model='other')], tool='efesto', level='family')
    assert len(rows) == 2


def test_exclusions_are_explicit_and_reported():
    rows, report = mapper.map_predictions([prediction(model='other')],
        [decision(model='other', target='', decision='outside_scope')], tool='efesto', level='family')
    assert rows == []
    assert report['outside_scope_rows'] == {'other': 1}
    with pytest.raises(ValueError, match='Conflicting'):
        mapper.map_predictions([], [decision(), decision(target='', decision='outside_scope')], tool='efesto', level='family')


@pytest.mark.parametrize('change', [dict(rationale=''), dict(decision='drop'), dict(model=' MtrA'),
                                  dict(target=''), dict(target=' family:MtrA'), dict(tool='unknown')])
def test_invalid_mappings_fail_before_evaluation(change):
    with pytest.raises(ValueError):
        mapper.map_predictions([prediction()], [decision(**change)], tool='efesto', level='family')


def test_crosswalk_is_exact_complete_and_rejects_conflation():
    cross = dict(tool='efesto', input_genome='g.faa', input_orf='orf1', genome='reference', orf='protein1')
    rows, _ = mapper.map_predictions([prediction()], [decision()], tool='efesto', level='family', crosswalk=[cross])
    assert rows == [dict(genome='reference', orf='protein1', target='family:MtrA')]
    with pytest.raises(ValueError, match='lacks an exact'):
        mapper.map_predictions([prediction(orf='orf1_extra')], [decision()], tool='efesto', level='family', crosswalk=[cross])
    with pytest.raises(ValueError, match='converging'):
        mapper.map_predictions([], [decision()], tool='efesto', level='family',
                               crosswalk=[cross, dict(cross, input_orf='orf2')])


def test_fegenie_legacy_headers_are_counted_and_model_extension_is_preserved(tmp_path):
    path = tmp_path/'summary.csv'
    path.write_text('category,genome/assembly,orf,HMM,bitscore\n'
                    'category,genome/assembly,orf,HMM,bitscore,cluster,0,0\n'
                    'iron,g.faa,orf1,DFE_0461.hmm,110,1,0,0\n')
    rows, count = mapper.load_predictions(path, 'fegenie')
    assert count == 1
    assert rows == [prediction(model='DFE_0461.hmm')]
    mapped, _ = mapper.map_predictions(rows, [decision(model='DFE_0461.hmm', tool='fegenie')], tool='fegenie', level='family')
    assert len(mapped) == 1


def test_malformed_predictions_are_rejected(tmp_path):
    path = tmp_path/'long.tsv'
    path.write_text('genome\torf\thmm_stem\ng\torf1\tMtrA\textra\n')
    with pytest.raises(ValueError, match='malformed'):
        mapper.load_predictions(path, 'efesto')


def test_mapping_same_model_to_same_target_twice_is_rejected():
    with pytest.raises(ValueError, match='Duplicated'):
        mapper.map_predictions([], [decision(), decision()], tool='efesto', level='family')
