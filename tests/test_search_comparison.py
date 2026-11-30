# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Efesto contributors.
"""Bookkeeping checks for search equivalence, not classifier validation."""
import importlib.util
import json
from pathlib import Path

import pytest

PATH=Path(__file__).resolve().parents[1]/'scripts/compare_hmm_searches.py'
spec=importlib.util.spec_from_file_location('search_comparison',PATH)
comparison=importlib.util.module_from_spec(spec)
spec.loader.exec_module(comparison)


def table(path, records=(), complete=True):
    path.write_text('# synthetic bookkeeping fixture\n'+''.join(
        f'{orf} - model - {evalue} {score} 0 {evalue} {score} 0 1 1 0 1 1 1 1 1\n'
        for orf,score,evalue in records)+('# [ok]\n' if complete else ''))


def test_empty_complete_search_is_not_a_missing_search(tmp_path):
    path=tmp_path/'empty.tblout';table(path)
    assert comparison.read_hits(path,{'orf1'},cutoff=30,max_evalue=0.1)==({},0,0)
    table(path,complete=False)
    with pytest.raises(ValueError,match='incomplete'):
        comparison.read_hits(path,{'orf1'},cutoff=30,max_evalue=0.1)


def test_strict_evalue_boundary_is_visible(tmp_path):
    path=tmp_path/'boundary.tblout';table(path,[('equal',40,0.1),('accepted',41,0.09)])
    hits,reported,boundary=comparison.read_hits(path,{'equal','accepted'},cutoff=30,max_evalue=0.1)
    assert hits=={'accepted':(41,0.09)} and reported==2 and boundary==1


@pytest.mark.parametrize('records,ids',[
    ([('foreign',40,1e-9)],{'orf1'}),
    ([('orf1',29,1e-9)],{'orf1'}),
    ([('orf1',40,'nan')],{'orf1'}),
    ([('orf1',40,1e-9),('orf1',40,1e-9)],{'orf1'}),
])
def test_invalid_or_untraceable_results_are_rejected(tmp_path,records,ids):
    path=tmp_path/'bad.tblout';table(path,records)
    with pytest.raises(ValueError):comparison.read_hits(path,ids,cutoff=30,max_evalue=0.1)


def test_genome_and_model_are_part_of_pair_identity():
    a={('a','orf1','MtrA'):(100,1e-20),('b','orf1','MtrA'):(90,1e-10)}
    b={('a','orf1','MtrA'):(100,1e-20),('b','orf1','MtoA'):(90,1e-10)}
    result=comparison.compare_pairs(a,b)
    assert result['shared_pairs']==1
    assert result['difference_counts']=={'efesto_only':1,'fegenie_only':1}
    assert not result['equal_under_common_gate']


def test_score_disagreement_is_separate_from_missing_hits():
    result=comparison.compare_pairs({('a','orf1','x'):(100,1e-20)},
                                    {('a','orf1','x'):(99,1e-20)})
    assert result['difference_counts']=={'score_or_evalue':1}


def test_faa_identifiers_are_exact_and_unique(tmp_path):
    (tmp_path/'g.faa').write_text('>orf1 description\nMAA\n>orf1 other\nMCC\n')
    with pytest.raises(ValueError,match='duplicated'):comparison.fasta_inputs(tmp_path)


def test_audit_rejects_different_input_sequences(tmp_path):
    a=tmp_path/'a';b=tmp_path/'b';a.mkdir();b.mkdir()
    (a/'g.faa').write_text('>orf1\nMAA\n');(b/'g.faa').write_text('>orf1\nMCC\n')
    manifest=tmp_path/'manifest.json'
    manifest.write_text(json.dumps(dict(mode='developer_original_fegenie_library',model_count=1,
        max_evalue=0.1,models=[dict(stem='x')],library=str(tmp_path))))
    with pytest.raises(ValueError,match='identical FAA'):
        comparison.audit(manifest,tmp_path,tmp_path,a,b)


@pytest.mark.parametrize('target,threshold',[('other.faa',30),('g.faa',29)])
def test_search_footer_rejects_a_swapped_input_or_threshold(tmp_path,target,threshold):
    path=tmp_path/'table'
    path.write_text(f'# Program: hmmsearch\n# Version: 3.4\n# Query file: /lib/x.hmm\n'
                    f'# Target file: /inputs/{target}\n# Option settings: hmmsearch -T {threshold} x.hmm g.faa\n# [ok]\n')
    with pytest.raises(ValueError,match='provenance'):
        comparison.search_provenance(path,genome='g.faa',model_filename='x.hmm',cutoff=30)
