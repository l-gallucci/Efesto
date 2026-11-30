# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Efesto contributors.
"""Technical tests of reference-context evidence, not classifier validation."""
import importlib.util
from pathlib import Path

import pytest

PATH=Path(__file__).resolve().parents[1]/'scripts/dev_reference_context.py'
spec=importlib.util.spec_from_file_location('dev_reference_context',PATH)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)


def item(orf,component,start,*,rank=0,strand='+',genome='g.faa',contig='c',roles=(),status='available'):
    return dict(genome=genome,orf=orf,components=[component],roles=list(roles),start=start,end=start+299,
                rank=rank,strand=strand,contig=contig,coordinate_status=status,exact_sequence=True,partial='unknown')


def rule(slots=('P','C','O')):
    return dict(id='example',components_in_transcription_order=list(slots),anchor=slots[0],primary_reference='doi:example',scope_note='Reference architecture only')


def match(rows,r=None,**kw):
    opts=dict(max_gap=2000,max_span=20000,max_intervening=1);opts.update(kw)
    return m.template_matches(rows,r or rule(),**opts)


def test_numeric_orf_names_do_not_define_genomic_adjacency_or_order():
    rows=[item('orf_999','P',100,rank=0),item('arbitrary','C',410,rank=1),item('orf_1','O',720,rank=2)]
    result=match(rows)
    assert len(result)==1
    assert result[0]['orfs_in_transcription_order']==['orf_999','arbitrary','orf_1']
    assert result[0]['physiology_assignment']=='not_assigned'
    assert result==match(rows[::-1])


def test_reverse_strand_is_read_in_transcription_order():
    rows=[item('p','P',720,rank=2,strand='-'),item('c','C',410,rank=1,strand='-'),item('o','O',100,rank=0,strand='-')]
    assert match(rows)[0]['orfs_in_transcription_order']==['p','c','o']


@pytest.mark.parametrize('change',[{'strand':'-'},{'strand':'.'},{'contig':'other'},{'genome':'other.faa'}])
def test_incompatible_features_do_not_complete_one_reference_architecture(change):
    rows=[item('p','P',100,rank=0),item('c','C',410,rank=1),item('o','O',720,rank=2)]
    rows[1].update(change)
    assert not match(rows)


def test_distinct_orfs_with_repeated_names_across_genomes_are_scoped():
    rows=[]
    for genome in ['one.faa','two.faa']:
        rows += [item('same_p','P',100,genome=genome,rank=0),item('same_c','C',410,genome=genome,rank=1),item('same_o','O',720,genome=genome,rank=2)]
    assert len(match(rows))==2


def test_all_cds_rank_counts_intervening_nonhit_genes():
    rows=[item('p','P',100,rank=0),item('c','C',410,rank=3),item('o','O',720,rank=4)]
    assert not match(rows,max_intervening=1)
    assert len(match(rows,max_intervening=2))==1


def test_distance_windows_and_overlapping_cds_are_explicit():
    rows=[item('p','P',100,rank=0),item('c','C',395,rank=1),item('o','O',690,rank=2)]
    assert match(rows)[0]['gaps_bp']==[-5,-5]
    rows[2]['start']=5000;rows[2]['end']=5299
    assert not match(rows)


def test_one_ambiguous_protein_cannot_fill_two_component_slots():
    p=item('p','P',100,rank=0);p['components']=['P','C']
    assert not match([p,item('o','O',410,rank=1)])


def test_one_ambiguous_cytochrome_cannot_fill_two_pcc_roles():
    p=item('p','P',100,roles=('porin',));c=item('c','C',410,roles=('periplasmic_cytochrome','outer_membrane_cytochrome'))
    assert m.role_matching([p,c])==2
    assert m.role_matching([p,c,item('o','O',720,roles=('outer_membrane_cytochrome',))])==3


def test_missing_architecture_or_coordinates_are_not_functional_negatives():
    rows=[item('p','P',100),item('c','C',410,status='id_not_found')]
    result=m.assess_templates(rows,[rule()],[],max_span=20000)
    assert result[0]['status']=='reference_architecture_not_observed'
    assert result[0]['absence_interpretation']=='not_a_functional_negative'
    rows[0]['coordinate_status']='gff_not_provided'
    assert m.assess_templates(rows,[rule()],[],max_span=20000)[0]['status']=='not_evaluable'


def test_long_hit_chains_are_bounded_and_do_not_merge_genomes():
    rows=[item(str(i),'P',i*1000+1,genome=g,roles=('porin',)) for g in ['one.faa','two.faa'] for i in range(5)]
    blocks=m.neighborhoods(rows,max_gap=2000,max_span=2500)
    assert len(blocks)==4
    assert {x["genome"] for x in blocks}=={"one.faa","two.faa"}
    assert all(x['end']-x['start']+1<=2500 for x in blocks)


def test_gff_percent_escaping_unknown_lengths_and_fasta_boundary(tmp_path):
    p=tmp_path/'x.gff';p.write_text('##gff-version 3\nc\tx\tCDS\t1\t300\t.\t+\t0\tID=escaped%3Bid;partial=10\n##FASTA\n>c\nACGT\n')
    cds=m.load_gff(p)
    assert cds['escaped;id']['partial']=='10'
    assert cds['escaped;id']['contig_length_status']=='not_available'


def test_missing_id_is_not_guessed_and_explicit_map_is_checked_for_length(tmp_path):
    p=tmp_path/'x.gff';p.write_text('c\tx\tCDS\t1\t303\t.\t+\t0\tID=BAKTA_1\n')
    candidate=dict(genome='g.faa',orf='contig_1',target_length=100)
    gffs={'g.faa':m.load_gff(p)}
    assert m.map_candidates([candidate],gffs,{})[0]['coordinate_status']=='id_not_found'
    mapping={('g.faa','contig_1'):'BAKTA_1'}
    assert m.map_candidates([candidate],gffs,mapping)[0]['coordinate_status']=='available'
    candidate['target_length']=10
    assert m.map_candidates([candidate],gffs,mapping)[0]['coordinate_status']=='length_mismatch'


def test_duplicate_physical_features_do_not_count_twice(tmp_path):
    p=tmp_path/'x.gff';p.write_text('c\tx\tCDS\t1\t300\t.\t+\t0\tID=a\nc\tx\tCDS\t1\t300\t.\t+\t0\tID=b\n')
    candidates=[dict(genome='g.faa',orf=k,target_length=100) for k in ['a','b']]
    with pytest.raises(ValueError,match='same CDS'):m.map_candidates(candidates,{'g.faa':m.load_gff(p)},{})


def test_gff_duplicate_ids_or_out_of_bounds_are_rejected(tmp_path):
    p=tmp_path/'x.gff';row='c\tx\tCDS\t1\t300\t.\t+\t0\tID=a\n';p.write_text(row+row)
    with pytest.raises(ValueError,match='unique'):m.load_gff(p)
    p.write_text('##sequence-region c 1 100\n'+row)
    with pytest.raises(ValueError,match='outside'):m.load_gff(p)


def test_reference_rules_cannot_request_missing_components():
    cfg=dict(schema='developer-reference-context-v1',templates=[rule()])
    with pytest.raises(ValueError,match='known components'):m.validate_rules(cfg,{'P','C'})


def test_partial_cds_is_reported_even_when_reference_architecture_is_present():
    rows=[item('p','P',100,rank=0),item('c','C',410,rank=1),item('o','O',720,rank=2)]
    rows[0]['partial']='10'
    assert match(rows)[0]['partial_cds_observed']


def test_role_only_reference_catalog_can_run_without_component_templates():
    assert m.validate_rules(dict(schema='developer-reference-context-v1',templates=[]),set())==[]


def test_equal_best_sequence_candidates_are_preserved_before_context():
    base=dict(genome='g.faa',orf='x',bitscore='100',target_length='100',target_sha256='a'*64,
              reference_sha256='b'*64,reference_role='porin',reference_evidence_scope='system_experimental',
              primary_reference='doi:example',sequence_equivalent='True')
    hits=[dict(base,reference_id='b'),dict(base,reference_id='c')]
    metadata={'b':dict(component='OmbB'),'c':dict(component='OmbC')}
    result=m.collect_candidates(hits,metadata)
    assert result==m.collect_candidates(hits[::-1],metadata)
    assert result[0]['components']==['OmbB','OmbC']
    assert result[0]['component_ambiguity']
