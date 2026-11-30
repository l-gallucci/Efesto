# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Efesto contributors.
"""Private reference evidence on the actual proteomes selected by the CLI.

The supplied catalog is external: no development panel or organism-specific
rules are bundled. Every invocation writes an immutable attempt. The pointer
manifest marks failures so a previous successful attempt cannot appear current.
"""
import json
import math
from pathlib import Path
import shutil
import subprocess
import tempfile
from types import SimpleNamespace

from efesto import _reference_context as context
from efesto import _reference_search as search

SCHEMA = 'developer-reference-catalog-v1'
DEFAULTS = dict(evalue=1e-10, max_bp_gap=2000, max_span_bp=20000,
                max_intervening_cds=1)


def load_catalog(path):
    """Preflight the private configuration, publications, sequences and tools."""
    path = Path(path).expanduser().resolve()
    config = json.loads(path.read_text())
    allowed = {'schema', 'references', 'metadata', 'rules', 'id_map',
               'blastp', 'makeblastdb'} | set(DEFAULTS)
    if not isinstance(config, dict) or config.get('schema') != SCHEMA:
        raise ValueError('Unsupported developer reference catalog schema')
    if set(config) - allowed:
        raise ValueError('Unknown developer reference catalog fields: ' +
                         ', '.join(sorted(set(config) - allowed)))
    files = {}
    for name in ('references', 'metadata', 'rules', 'id_map'):
        value = config.get(name)
        if name == 'id_map' and value is None:
            continue
        if not isinstance(value, str) or not value.strip():
            raise ValueError('Reference catalog needs a file path: ' + name)
        file = Path(value).expanduser()
        files[name] = (file if file.is_absolute() else path.parent / file).resolve()
    references = search.read_fasta(files['references'])
    metadata = search.metadata(files['metadata'], references)
    context.validate_rules(json.loads(files['rules'].read_text()),
                           {row.get('component', '') for row in metadata.values()} - {''})
    if 'id_map' in files:
        context.table(files['id_map'], ('genome', 'orf', 'gff_id'))
    params = {key: config.get(key, default) for key, default in DEFAULTS.items()}
    evalue = params['evalue']
    if (isinstance(evalue, bool) or not isinstance(evalue, (int, float)) or
            not math.isfinite(evalue) or evalue <= 0):
        raise ValueError('Catalog evalue must be finite and positive')
    for key in ('max_bp_gap', 'max_span_bp', 'max_intervening_cds'):
        if (type(params[key]) is not int or
                params[key] < (1 if key == 'max_span_bp' else 0)):
            raise ValueError('Invalid catalog window: ' + key)
    tools = {}
    for key in ('blastp', 'makeblastdb'):
        value = config.get(key, key)
        if not isinstance(value, str) or not value:
            raise ValueError('Invalid executable path: ' + key)
        executable = Path(value).expanduser()
        if executable.parent != Path('.') and not executable.is_absolute():
            value = str(path.parent / executable)
        else:
            value = str(executable)
        found = shutil.which(value)
        if not found:
            raise ValueError('Developer reference mode requires executable: ' + key)
        tools[key] = str(Path(found).resolve())
    return dict(config=path, files=files, parameters=params, tools=tools,
                source_sha256={k: context.digest(v) for k, v in
                               dict(config=path, **files).items()})


def _write_manifest(path, manifest):
    temporary = path.with_suffix('.json.tmp')
    temporary.write_text(json.dumps(manifest, indent=2, allow_nan=False) + '\n')
    temporary.replace(path)


def _gff_mappings(faa_files, gff_dir):
    rows = []
    if gff_dir is None:
        return rows
    for faa in faa_files:
        matches = [Path(gff_dir) / (faa.stem + ext)
                   for ext in ('.gff', '.gff3', '.prodigal.gff')]
        matches = [p.resolve() for p in matches if p.is_file()]
        if len({context.digest(p) for p in matches}) > 1:
            raise ValueError('Conflicting GFF files for ' + faa.name)
        if matches:
            rows.append(dict(genome=faa.name, gff_file=str(matches[0])))
    return rows


def run_reference_workflow(catalog, *, faa_files, gff_dir, out_dir, threads):
    """Run BLAST and declared architectures; never receive or mutate HMM hits."""
    faa_files = sorted(Path(p).resolve() for p in faa_files)
    if not faa_files or len({p.name for p in faa_files}) != len(faa_files):
        raise ValueError('Reference evidence requires uniquely named selected proteomes')
    if type(threads) is not int or threads < 1:
        raise ValueError('Positive reference search thread count is required')
    parent = Path(out_dir).resolve() / '_dev_reference'
    if any(parent.is_relative_to(p.parent) for p in faa_files):
        raise ValueError('Development evidence output must be outside the FAA directory')
    parent.mkdir(parents=True, exist_ok=True)
    attempt = Path(tempfile.mkdtemp(prefix='attempt_', dir=parent))
    pointer = parent / 'reference_workflow_manifest.json'
    record = dict(schema='developer-reference-workflow-v1', status='running',
                  attempt=attempt.name, modifies_hmm_annotations=False,
                  independent_accuracy_claim=False, physiology_assignment=False,
                  genome_names=[p.name for p in faa_files],
                  parameters=dict(catalog['parameters'], threads=threads),
                  source_sha256=catalog['source_sha256'],
                  implementation_sha256={name: context.digest(module.__file__)
                      for name, module in [('search', search), ('context', context)]},
                  workflow_sha256=context.digest(__file__))
    def save():
        _write_manifest(attempt / 'reference_workflow_manifest.json', record)
        _write_manifest(pointer, record)
    save()
    try:
        for name, expected in catalog['source_sha256'].items():
            source = catalog['config'] if name == 'config' else catalog['files'][name]
            if context.digest(source) != expected:
                raise ValueError('Catalog input changed after preflight: ' + name)
        snapshots = {}
        for name, source in catalog['files'].items():
            target = attempt / (name + source.suffix)
            shutil.copyfile(source, target)
            if context.digest(target) != catalog['source_sha256'][name]:
                raise ValueError('Catalog input changed during snapshot: ' + name)
            snapshots[name] = target
        shutil.copyfile(catalog['config'], attempt / 'catalog.original.json')
        source_proteomes = {p.name: context.digest(p) for p in faa_files}
        gff_rows = _gff_mappings(faa_files, gff_dir)
        gff_hashes = {row['genome']: context.digest(row['gff_file']) for row in gff_rows}
        gff_map = attempt / 'genome_gff_map.tsv'
        context.write(gff_map, ('genome', 'gff_file'), gff_rows)
        id_map = None
        if 'id_map' in snapshots:
            # A catalog may cover a larger panel than the selected run. Keep
            # only explicitly declared mappings for the selected proteomes.
            rows = context.table(snapshots['id_map'], ('genome', 'orf', 'gff_id'))
            rows = [r for r in rows if r['genome'] in source_proteomes]
            id_map = attempt / 'selected_identifier_map.tsv'
            context.write(id_map, ('genome', 'orf', 'gff_id'), rows)
        search_result = search.run(SimpleNamespace(
            faa_dir=faa_files[0].parent, references=snapshots['references'],
            reference_metadata=snapshots['metadata'], out=attempt / 'search',
            threads=threads, evalue=catalog['parameters']['evalue'],
            **catalog['tools']), faa_files=faa_files)
        if search_result['genome_sha256'] != source_proteomes:
            raise ValueError('Selected proteomes changed before the reference search')
        params = {key: value for key, value in catalog['parameters'].items() if key != 'evalue'}
        result = context.run(SimpleNamespace(
            search_dir=attempt / 'search', reference_metadata=snapshots['metadata'],
            rules=snapshots['rules'], genome_gff_map=gff_map,
            id_map=id_map, out=attempt / 'context', **params))
        if any(context.digest(p) != source_proteomes[p.name] for p in faa_files):
            raise ValueError('Selected proteomes changed during reference evidence generation')
        if result['gff_sha256'] != gff_hashes or any(
                context.digest(row['gff_file']) != gff_hashes[row['genome']] for row in gff_rows):
            raise ValueError('GFF inputs changed during reference evidence generation')
        record.update(status='complete', candidate_proteins=result['candidate_proteins'],
                      reference_architectures=result['reference_architectures'],
                      genome_sha256=source_proteomes, gff_sha256=gff_hashes,
                      unavailable_gff_genomes=sorted(set(source_proteomes) - set(gff_hashes)),
                      search_manifest_sha256=context.digest(attempt / 'search/reference_search_manifest.json'),
                      context_manifest_sha256=context.digest(attempt / 'context/reference_context_manifest.json'))
        save()
        return attempt
    except Exception as error:
        record.update(status='failed', error=str(error))
        save()
        if isinstance(error, subprocess.CalledProcessError):
            raise RuntimeError(f'{error}; command logs retained in {attempt}') from error
        raise
