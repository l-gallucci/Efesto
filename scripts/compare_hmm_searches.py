#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Efesto contributors.
"""Audit matched-library raw HMM searches, separately from annotation accuracy.

Developer tool for FeGenie/Efesto equivalence experiments. Requires Efesto's
original-FeGenie-library manifest and byte-identical FAA inputs. Every expected
search must have a complete tblout, including searches without hits. Exact
protein/model pairs are compared before best-hit selection or context filtering.
"""
import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import shlex


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def fasta_inputs(directory):
    inputs = {}
    for path in sorted(Path(directory).glob('*.faa')):
        identifiers = set()
        for line in path.read_text().splitlines():
            if not line.startswith('>'):
                continue
            fields = line[1:].split()
            if not fields or fields[0] in identifiers:
                raise ValueError(f'{path}: empty or duplicated protein identifier')
            identifiers.add(fields[0])
        if not identifiers:
            raise ValueError(f'{path}: no protein identifiers')
        inputs[path.name] = dict(sha256=digest(path), identifiers=identifiers)
    if not inputs:
        raise ValueError('No *.faa input files found')
    return inputs


def read_hits(path, identifiers, *, cutoff, max_evalue):
    text = Path(path).read_text()
    if not text.rstrip().endswith('# [ok]'):
        raise ValueError(f'{path}: incomplete HMMER table')
    accepted, boundary, reported = {}, 0, 0
    seen = set()
    for line in text.splitlines():
        if not line.strip() or line.startswith('#'):
            continue
        fields = line.split()
        if len(fields) < 18 or fields[0] not in identifiers:
            raise ValueError(f'{path}: malformed result or protein absent from input')
        orf = fields[0]
        if orf in seen:
            raise ValueError(f'{path}: repeated protein in a single-profile table')
        seen.add(orf)
        evalue, bitscore = float(fields[4]), float(fields[5])
        if not math.isfinite(evalue) or evalue < 0 or not math.isfinite(bitscore):
            raise ValueError(f'{path}: invalid score or E-value')
        if bitscore < cutoff:
            raise ValueError(f'{path}: result below expected effective search threshold')
        reported += 1
        if evalue == max_evalue:
            boundary += 1
        # Common strict gate matches upstream; inclusive-boundary cases are
        # reported explicitly rather than hidden in a claimed equivalence.
        if evalue < max_evalue:
            accepted[orf] = (bitscore, evalue)
    return accepted, reported, boundary


def compare_pairs(efesto, fegenie):
    left, right = set(efesto), set(fegenie)
    differences = []
    for key in sorted(left | right):
        a, b = efesto.get(key), fegenie.get(key)
        if a == b:
            continue
        differences.append(dict(genome=key[0], orf=key[1], model=key[2],
                                efesto=a, fegenie=b,
                                kind='score_or_evalue' if a is not None and b is not None else
                                'efesto_only' if a is not None else 'fegenie_only'))
    return dict(efesto_pairs=len(left), fegenie_pairs=len(right), shared_pairs=len(left & right),
                difference_counts=dict(Counter(x['kind'] for x in differences)),
                equal_under_common_gate=not differences, differences=differences)


def search_provenance(path, *, genome, model_filename, cutoff):
    """Check the HMMER footer against the declared experimental arm."""
    footer = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith('# ') and ':' in line:
            key, value = line[2:].split(':', 1)
            footer[key.strip()] = value.strip()
    options = shlex.split(footer.get('Option settings', ''))
    try:
        recorded_cutoff = float(options[options.index('-T')+1])
    except (ValueError, IndexError):
        raise ValueError(f'{path}: missing/invalid search threshold') from None
    if (footer.get('Program') != 'hmmsearch' or
            Path(footer.get('Query file', '')).name != model_filename or
            Path(footer.get('Target file', '')).name != genome or
            recorded_cutoff != cutoff):
        raise ValueError(f'{path}: search provenance does not match model/input/threshold')
    return footer.get('Version', '')


def audit(manifest_path, efesto_cache, fegenie_out, efesto_faa, fegenie_faa, *, library=None):
    manifest = json.loads(Path(manifest_path).read_text())
    if manifest.get('mode') != 'developer_original_fegenie_library':
        raise ValueError('Expected an original-FeGenie-library developer manifest')
    models = manifest.get('models', [])
    if not models or len({m['stem'] for m in models}) != len(models):
        raise ValueError('Missing or duplicated model identifiers')
    if manifest.get('model_count') != len(models):
        raise ValueError('Inconsistent model count in manifest')
    max_evalue = float(manifest['max_evalue'])
    if not math.isfinite(max_evalue) or max_evalue <= 0:
        raise ValueError('Invalid common E-value threshold')
    left, right = fasta_inputs(efesto_faa), fasta_inputs(fegenie_faa)
    if left != right:
        raise ValueError('Both collections must use identical FAA names, contents and protein IDs')
    root = Path(library if library is not None else manifest['library'])
    if digest(root/'HMM-bitcutoffs.txt') != manifest['cutoff_file_sha256']:
        raise ValueError('Source cutoff metadata changed')
    tables, pairs, reported, boundaries = {}, {'efesto': {}, 'fegenie': {}}, Counter(), Counter()
    expected_paths = {'efesto': set(), 'fegenie': set()}
    versions, binaries = set(), set()
    for model in models:
        stem = model['stem']
        if Path(stem).name != stem:
            raise ValueError('Model stem must not contain a path')
        cutoff = model['effective_search_cutoff']
        if not isinstance(cutoff, int) or cutoff < 1:
            raise ValueError('Matched FeGenie searches require positive integer thresholds')
        source_files = model.get('source_files', [])
        if not source_files:
            raise ValueError(f'Model lacks source files: {stem}')
        for source in source_files:
            path = root/source['path']
            if not path.resolve().is_relative_to(root.resolve()) or digest(path) != source['sha256']:
                raise ValueError(f'Source profile changed or outside library: {stem}')
        # Same-stem DATE-only duplicates share upstream's output filename;
        # the developer loader has already checked scoring equivalence.
        names = {Path(x['path']).name for x in source_files}
        if len(names) != 1:
            raise ValueError(f'Ambiguous upstream output filename: {stem}')
        for genome, data in left.items():
            paths = dict(efesto=Path(efesto_cache)/(genome+'__'+stem+'.tblout'),
                         fegenie=Path(fegenie_out)/'HMM_results'/(genome+'-HMM')/(next(iter(names))+'.tblout'))
            for tool, path in paths.items():
                expected_paths[tool].add(path.resolve())
                versions.add(search_provenance(path, genome=genome, model_filename=next(iter(names)), cutoff=cutoff))
                hits, n, boundary = read_hits(path, data['identifiers'], cutoff=cutoff, max_evalue=max_evalue)
                tables[str(path)] = digest(path)
                if tool == 'efesto':
                    cached = json.loads(path.with_name(path.name+'.cache.json').read_text())
                    signature = cached.get('inputs', {})
                    if (cached.get('tblout_sha256') != digest(path) or
                            signature.get('hmm', {}).get('sha256') != source_files[0]['sha256'] or
                            signature.get('faa', {}).get('sha256') != data['sha256'] or
                            signature.get('cutoff') != cutoff):
                        raise ValueError(f'{path}: cache provenance does not match experiment')
                    binaries.add(signature.get('binary', {}).get('sha256'))
                reported[tool] += n
                boundaries[tool] += boundary
                for orf, values in hits.items():
                    pairs[tool][genome, orf, stem] = values
    actual = dict(efesto={p.resolve() for p in Path(efesto_cache).glob('*.tblout')},
                  fegenie={p.resolve() for p in (Path(fegenie_out)/'HMM_results').glob('*-HMM/*.tblout')})
    if actual != expected_paths:
        raise ValueError('Unexpected result tables outside declared models/inputs')
    if len(versions) != 1 or '' in versions or len(binaries) != 1 or None in binaries:
        raise ValueError('Inconsistent or missing HMMER version/binary provenance')
    result = compare_pairs(pairs['efesto'], pairs['fegenie'])
    return dict(schema='matched-hmm-searches-v1', assessment_scope='raw_protein_model_matches',
                biological_accuracy_claim=False, independent_generalization_claim=False,
                best_hit_selection_assessed=False, context_filtering_assessed=False,
                blast_outputs_assessed=False, common_evalue_gate=dict(operator='<', value=max_evalue),
                boundary_note='Upstream uses < while Efesto collection uses <=; exact boundary rows are reported separately.',
                evalue_boundary_rows=dict(boundaries), reported_rows_before_evalue_gate=dict(reported),
                genomes=len(left), models=len(models), unique_completed_tables_per_tool=len(left)*len(models),
                expected_native_search_invocations=len(left)*sum(len(m['source_files']) for m in models),
                duplicate_note='Upstream DATE-only duplicates overwrite a shared table; the audit compares unique model/genome outputs, not invocation counts.',
                hmmer_version=next(iter(versions)), efesto_search_binary_sha256=next(iter(binaries)),
                input_sha256={genome:data['sha256'] for genome, data in left.items()},
                manifest_sha256=digest(manifest_path), table_sha256=tables, comparison=result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ['manifest', 'efesto-cache', 'fegenie-out', 'efesto-faa', 'fegenie-faa', 'out']:
        parser.add_argument('--'+flag, required=True, type=Path)
    parser.add_argument('--library', type=Path, help='Relocated source library; hashes must still match')
    args = parser.parse_args()
    if args.out.resolve() == args.manifest.resolve():
        parser.error('Report must not overwrite its manifest')
    for directory in [args.efesto_cache, args.fegenie_out, args.efesto_faa, args.fegenie_faa]:
        if args.out.resolve().is_relative_to(directory.resolve()):
            parser.error('Report must be outside the source result and input directories')
    try:
        source = args.library if args.library is not None else Path(json.loads(args.manifest.read_text())['library'])
        if args.out.resolve().is_relative_to(source.resolve()):
            raise ValueError('Report must be outside the source HMM library')
        result = audit(args.manifest, args.efesto_cache, args.fegenie_out,
                       args.efesto_faa, args.fegenie_faa, library=args.library)
    except (OSError, ValueError, KeyError, TypeError) as error:
        parser.exit(2, f'[ERROR] {error}\n')
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps({k:v for k,v in result['comparison'].items() if k!='differences'}))


if __name__ == '__main__':
    main()
