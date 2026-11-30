# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Efesto contributors.
"""Reference evidence bookkeeping, not a biological benchmark."""
import csv
import importlib.util
from pathlib import Path

import pytest

PATH=Path(__file__).resolve().parents[1]/'scripts/dev_reference_search.py'
spec=importlib.util.spec_from_file_location('reference_evidence',PATH)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)


def hit(reference='ref1',genome='g.faa',orf='orf1',score=100,role='porin',exact=False):
    return dict(reference_id=reference,genome=genome,orf=orf,bitscore=score,reference_role=role,
                reference_evidence_scope='upstream_homology',reference_sha256='a'*64,
                sequence_equivalent=exact)


def test_repeated_orf_names_in_different_genomes_remain_separate():
    rows=m.summarize([hit(),hit(genome='other.faa')])
    assert len(rows)==2
    assert all(x['gene_orthology_assignment']=='not_assigned' for x in rows)


def test_equal_best_references_are_preserved_without_order_winner():
    rows=[hit(reference='omcB',role='outer_membrane_cytochrome',exact=True),
          hit(reference='omcC',role='outer_membrane_cytochrome',exact=True)]
    assert m.summarize(rows)==m.summarize(rows[::-1])
    row=m.summarize(rows)[0]
    assert row['best_reference_ids']=='omcB;omcC'
    assert row['equal_best_reference_count']==2
    assert row['distinct_best_reference_sequences']==1
    assert row['sequence_equivalent_best']
    assert not row['best_role_conflict']
    assert row['gene_orthology_assignment']=='not_assigned'


def test_conflicting_equal_best_roles_are_visible():
    row=m.summarize([hit(),hit(reference='cyt',role='periplasmic_cytochrome')])[0]
    assert row['best_role_conflict']


def test_bitscore_controls_summary_not_underflowed_evalue_or_input_order():
    row=m.summarize([hit(reference='first',score=99),hit(reference='second',score=101)])[0]
    assert row['best_reference_ids']=='second'


def decode(lines,**updates):
    args=dict(genome='g.faa',queries={'q1':'ref'},subjects={'t1':'orf'},
              references={'ref':'MABCDE'},targets={'orf':'MABCDEXYZ'},
              annotations={'ref':dict(protein_accession='REF.1',role='porin',evidence_scope='upstream_homology',source='collection',primary_reference='')},max_evalue=1e-10)
    args.update(updates)
    return m.decode_hits(lines,**args)


def test_partial_hsp_coverage_is_not_sequence_equivalence():
    row=decode(['q1\tt1\t100\t6\t1\t6\t1\t6\t1e-20\t100\t6\t9'])[0]
    assert row['reference_hsp_coverage']==1
    assert row['target_hsp_coverage']==pytest.approx(2/3)
    assert not row['sequence_equivalent'] and row['interpretation']=='homology_only'


@pytest.mark.parametrize('line',[
    'q2\tt1\t100\t6\t1\t6\t1\t6\t1e-20\t100\t6\t9',
    'q1\tt1\t100\t6\t1\t6\t1\t6\t1e-20\t100\t7\t9',
    'q1\tt1\t100\t6\t1\t7\t1\t6\t1e-20\t100\t6\t9',
    'q1\tt1\tnan\t6\t1\t6\t1\t6\t1e-20\t100\t6\t9',
    'q1\tt1\t100\t6\t1\t6\t1\t6\t1e-5\t100\t6\t9',
])
def test_untraceable_or_invalid_alignments_are_rejected(line):
    with pytest.raises(ValueError):decode([line])


def test_repeated_hsp_is_not_silently_double_counted():
    line='q1\tt1\t100\t6\t1\t6\t1\t6\t1e-20\t100\t6\t9'
    with pytest.raises(ValueError,match='repeated'):decode([line,line])


def test_translation_stop_is_explicitly_normalized_but_internal_stop_rejected(tmp_path):
    p=tmp_path/'input.faa';p.write_text('>orf\nmacc*\n')
    assert m.read_fasta(p)=={'orf':'MACC'}
    p.write_text('>orf\nMA*CC\n')
    with pytest.raises(ValueError):m.read_fasta(p)


def test_experimental_reference_requires_accession_and_primary_evidence(tmp_path):
    p=tmp_path/'metadata.tsv'
    row=dict(reference_id='ref',protein_accession='',role='porin',evidence_scope='protein_experimental',source='collection',primary_reference='')
    with p.open('w') as h:
        w=csv.DictWriter(h,m.META_FIELDS,delimiter='\t');w.writeheader();w.writerow(row)
    with pytest.raises(ValueError,match='Experimental'):m.metadata(p,{'ref':'MACC'})
