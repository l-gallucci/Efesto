# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Efesto contributors.
"""Integration bookkeeping; synthetic fixtures are not biological validation."""
import argparse
import csv
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import pytest

from efesto import cli, _reference_search as search, _reference_workflow as workflow
from efesto._dev import add_dev_arguments


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


@pytest.fixture
def inputs(tmp_path):
    faa = tmp_path / 'faa'; faa.mkdir()
    for genome in ('one', 'two', 'stale'):
        (faa / (genome + '.protein')).write_text('>shared_id\nMACDEFGHIKLM\n')
    # Deliberately valid-looking but unselected legacy files must not be used.
    (faa / 'old.faa').write_text('>ignored\nMACC\n')
    refs = tmp_path / 'references.faa'; refs.write_text('>ref\nMACDEFGHIKLM\n')
    meta = tmp_path / 'metadata.tsv'
    search.write_tsv(meta, (*search.META_FIELDS, 'component'), [dict(
        reference_id='ref', protein_accession='REF.1', role='porin',
        evidence_scope='unresolved', source='synthetic_fixture', primary_reference='',
        component='P')])
    rules = tmp_path / 'rules.json'
    rules.write_text(json.dumps(dict(schema='developer-reference-context-v1', templates=[])))
    ids = tmp_path / 'ids.tsv'
    search.write_tsv(ids, ('genome', 'orf', 'gff_id'), [
        dict(genome=name + '.protein', orf='shared_id', gff_id='feature')
        for name in ('one', 'two', 'stale')])
    tools = tmp_path / 'tools'; tools.mkdir()
    for name in ('blastp', 'makeblastdb'):
        exe = tools / name; exe.write_text('#!/bin/sh\nexit 0\n'); exe.chmod(0o755)
    config = dict(schema=workflow.SCHEMA, references=refs.name, metadata=meta.name,
                  rules=rules.name, id_map=ids.name, blastp='tools/blastp',
                  makeblastdb='tools/makeblastdb')
    path = tmp_path / 'catalog.json'; path.write_text(json.dumps(config))
    gff = tmp_path / 'gff'; gff.mkdir()
    (gff / 'one.gff').write_text('##gff-version 3\nc\tfixture\tCDS\t1\t39\t.\t+\t0\tID=feature\n')
    return SimpleNamespace(root=tmp_path, faa=faa, path=path, config=config, gff=gff,
                           files=[faa/'one.protein', faa/'two.protein'])


@pytest.fixture
def fake_search(monkeypatch):
    calls = []
    def run(args, *, faa_files):
        calls.append(list(faa_files))
        args.out.mkdir()
        evidence = []
        for faa in faa_files:
            evidence.append(dict(genome=faa.name, orf='shared_id', reference_id='ref',
                bitscore=100, reference_role='porin', target_length=12,
                target_sha256=search.sha(b'MACDEFGHIKLM'), reference_sha256=search.sha(b'MACDEFGHIKLM'),
                reference_evidence_scope='unresolved', primary_reference='', sequence_equivalent=True))
        fields = tuple(evidence[0])
        search.write_tsv(args.out/'Efesto-reference-evidence.tsv', fields, evidence)
        manifest = dict(status='complete', source_sha256=dict(metadata=workflow.context.digest(args.reference_metadata)),
            genome_sha256={p.name:workflow.context.digest(p) for p in faa_files},
            output_sha256={'Efesto-reference-evidence.tsv':workflow.context.digest(args.out/'Efesto-reference-evidence.tsv')})
        (args.out/'reference_search_manifest.json').write_text(json.dumps(manifest))
        return manifest
    monkeypatch.setattr(workflow.search, 'run', run)
    return calls


def execute(inputs):
    return workflow.run_reference_workflow(workflow.load_catalog(inputs.path),
        faa_files=inputs.files, gff_dir=inputs.gff, out_dir=inputs.root/'out', threads=2)


def test_selected_proteomes_only_custom_extension_and_genome_scoped_ids(inputs, fake_search):
    out = execute(inputs)
    assert fake_search == [[p.resolve() for p in inputs.files]]
    components = rows(out/'context/Efesto-reference-components.tsv')
    assert [(r['genome'], r['orf']) for r in components] == [('one.protein','shared_id'),('two.protein','shared_id')]
    assert [r['coordinate_status'] for r in components] == ['available','gff_not_provided']
    assert all(r['gene_orthology_assignment']=='not_assigned' for r in components)
    assert not rows(out/'context/Efesto-reference-architectures.tsv')
    record = json.loads((out/'reference_workflow_manifest.json').read_text())
    assert record['status']=='complete' and record['unavailable_gff_genomes']==['two.protein']
    assert record['modifies_hmm_annotations'] is False
    assert record['independent_accuracy_claim'] is False
    assert len(rows(out/'selected_identifier_map.tsv'))==2
    assert 'stale.protein' not in record['genome_names']


def test_failed_attempt_cannot_leave_old_success_as_current(inputs, fake_search, monkeypatch):
    previous = execute(inputs)
    old = (previous/'reference_workflow_manifest.json').read_bytes()
    def fail(*args, **kwargs):
        raise RuntimeError('deliberate process failure')
    monkeypatch.setattr(workflow.search, 'run', fail)
    with pytest.raises(RuntimeError, match='deliberate'):
        execute(inputs)
    pointer = json.loads((inputs.root/'out/_dev_reference/reference_workflow_manifest.json').read_text())
    assert pointer['status']=='failed' and pointer['attempt']!=previous.name
    assert (previous/'reference_workflow_manifest.json').read_bytes()==old


def test_catalog_changed_after_preflight_is_rejected(inputs, fake_search):
    catalog = workflow.load_catalog(inputs.path)
    (inputs.root/'references.faa').write_text('>ref\nMACC\n')
    with pytest.raises(ValueError, match='changed after preflight'):
        workflow.run_reference_workflow(catalog, faa_files=inputs.files, gff_dir=None,
            out_dir=inputs.root/'out', threads=1)
    assert not fake_search


def test_conflicting_gffs_are_not_silently_selected(inputs, fake_search):
    (inputs.gff/'one.gff3').write_text('##gff-version 3\nc\tx\tCDS\t400\t438\t.\t+\t0\tID=feature\n')
    with pytest.raises(ValueError, match='Conflicting GFF'):
        execute(inputs)
    assert not fake_search


@pytest.mark.parametrize('key,value', [('evalue', float('nan')), ('evalue', True),
    ('max_bp_gap', -1), ('max_span_bp', 0), ('max_intervening_cds', 1.2), ('typo_parameter', 1)])
def test_bad_configuration_is_rejected_before_running(inputs, key, value):
    inputs.config[key] = value; inputs.path.write_text(json.dumps(inputs.config))
    with pytest.raises(ValueError): workflow.load_catalog(inputs.path)


def test_missing_blast_is_specific_to_opt_in_mode(inputs):
    inputs.config['blastp']='/missing/blastp'; inputs.path.write_text(json.dumps(inputs.config))
    with pytest.raises(ValueError, match='requires executable: blastp'):
        workflow.load_catalog(inputs.path)


def test_developer_flag_hidden_and_unavailable_in_normal_cli(monkeypatch, capsys):
    parser=argparse.ArgumentParser(); add_dev_arguments(parser)
    assert 'reference-catalog' not in parser.format_help()
    assert parser.parse_args(['--dev-reference-catalog','/catalog'])._dev_reference_catalog==Path('/catalog')
    monkeypatch.delenv('EFESTO_DEV_MODE', raising=False)
    monkeypatch.setattr(sys, 'argv', ['efesto','--faa_dir','/unused','--dev-reference-catalog','/unused'])
    with pytest.raises(SystemExit) as error: cli.main()
    assert error.value.code==2 and 'unrecognized arguments' in capsys.readouterr().err


def test_cli_preflights_catalog_before_creating_output(tmp_path, monkeypatch, capsys):
    path=tmp_path/'broken.json'; path.write_text('{"schema":"wrong"}')
    monkeypatch.setenv('EFESTO_DEV_MODE','1')
    monkeypatch.setattr(sys,'argv',['efesto','--faa_dir','/unused', '--out',str(tmp_path/'out'),
                                  '--dev-reference-catalog',str(path)])
    with pytest.raises(SystemExit) as error: cli.main()
    assert error.value.code==2 and 'catalog schema' in capsys.readouterr().err
    assert not (tmp_path/'out').exists()


def test_explicit_search_input_list_rejects_duplicate_genome_names(tmp_path):
    refs=tmp_path/'refs.faa'; refs.write_text('>r\nMACC\n')
    meta=tmp_path/'meta.tsv'
    search.write_tsv(meta,search.META_FIELDS,[dict(reference_id='r',protein_accession='',
        role='unresolved',evidence_scope='unresolved',source='fixture',primary_reference='')])
    args=SimpleNamespace(references=refs,reference_metadata=meta,faa_dir=tmp_path)
    with pytest.raises(ValueError, match='uniquely named'):
        search.run(args,faa_files=[tmp_path/'a/x.faa',tmp_path/'b/x.faa'])
