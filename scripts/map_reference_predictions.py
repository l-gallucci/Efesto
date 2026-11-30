#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Efesto contributors.
"""Map developer benchmark outputs to explicitly reviewed reference targets.

Mapping is exact: neither gene-name substrings nor category names establish
functional truth. Every observed model needs a mapping or an explicit
outside_scope decision at the requested level. This adapter does not validate
the biological mapping or establish sequence equivalence between ORF IDs.
"""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path


FORMATS = {
    'efesto': ('\t', ('genome', 'orf', 'hmm_stem')),
    'fegenie': (',', ('genome/assembly', 'orf', 'HMM')),
}
MAPPING_FIELDS = ('tool', 'model', 'level', 'target', 'decision', 'rationale')
CROSSWALK_FIELDS = ('tool', 'input_genome', 'input_orf', 'genome', 'orf')


def table(path, required):
    with Path(path).open(newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)) or not set(required) <= set(fields):
            raise ValueError(f'{path}: required unique columns: {required}')
        rows = list(reader)
    if any(None in row or any(row.get(key) is None for key in required) for row in rows):
        raise ValueError(f'{path}: malformed TSV row')
    return rows


def load_predictions(path, tool):
    delimiter, required = FORMATS[tool]
    rows, repeated_headers = [], 0
    with Path(path).open(newline='') as handle:
        reader = csv.reader(handle, delimiter=delimiter)
        fields = next(reader, [])
        if any(fields.count(key) != 1 for key in required):
            raise ValueError(f'{path}: missing or duplicated {tool} columns')
        for line_number, values in enumerate(reader, 2):
            if not values:
                continue
            # Legacy FeGenie writes repeated headers, with additional columns.
            # Only recognize the exact identifying header prefix, never data
            # containing a gene label that happens to resemble a header.
            if tool == 'fegenie' and values[:4] == ['category', 'genome/assembly', 'orf', 'HMM']:
                if any(values.count(key) != 1 for key in required):
                    raise ValueError(f'{path}:{line_number}: invalid repeated header')
                fields = values
                repeated_headers += 1
                continue
            if len(values) != len(fields):
                raise ValueError(f'{path}:{line_number}: malformed {tool} row')
            record = dict(zip(fields, values))
            identity = tuple(record[key] for key in required)
            if any(not value.strip() or value != value.strip() for value in identity):
                raise ValueError(f'{path}:{line_number}: empty or padded prediction identity')
            rows.append(dict(genome=identity[0], orf=identity[1], model=identity[2]))
    return rows, repeated_headers


def map_predictions(predictions, mappings, *, tool, level, crosswalk=None):
    if tool not in FORMATS or level not in {'family', 'function', 'system'}:
        raise ValueError('Choose a supported tool and declared evaluation level')
    decisions, seen = defaultdict(list), set()
    for row in mappings:
        if row['tool'] not in FORMATS or row['level'] not in {'family', 'function', 'system'}:
            raise ValueError('Invalid tool/level in target mapping')
        if row['decision'] not in {'map', 'outside_scope'} or not row['rationale'].strip():
            raise ValueError('Each mapping needs a decision and rationale')
        if not row['model'].strip() or row['model'] != row['model'].strip():
            raise ValueError('Empty or padded model identifier in mapping')
        if (row['decision'] == 'map') != bool(row['target'].strip()):
            raise ValueError('Only mapped models must have a target')
        if row['target'] != row['target'].strip():
            raise ValueError('Padded target identifier in mapping')
        key = (row['tool'], row['model'], row['level'], row['target'])
        if key in seen:
            raise ValueError(f'Duplicated target mapping: {key}')
        seen.add(key)
        if row['tool'] == tool and row['level'] == level:
            decisions[row['model']].append(row)
    for model, entries in decisions.items():
        if len(entries) > 1 and any(row['decision'] == 'outside_scope' for row in entries):
            raise ValueError(f'Conflicting mapping/scope decisions: {model}')
    identities, destinations = {}, set()
    for row in crosswalk or []:
        if row['tool'] not in FORMATS:
            raise ValueError('Invalid tool in identifier crosswalk')
        if any(not row[key].strip() or row[key] != row[key].strip() for key in CROSSWALK_FIELDS):
            raise ValueError('Empty or padded identifier in crosswalk')
        if row['tool'] != tool:
            continue
        source = (row['input_genome'], row['input_orf'])
        target = (row['genome'], row['orf'])
        if source in identities or target in destinations:
            raise ValueError('Duplicated or converging ORF identities in crosswalk')
        identities[source] = target
        destinations.add(target)
    observed = Counter(row['model'] for row in predictions)
    missing = sorted(set(observed) - set(decisions))
    if missing:
        raise ValueError('Models lack explicit mapping/scope decisions: ' + ', '.join(missing))
    output, outside = set(), Counter()
    for row in predictions:
        identity = (row['genome'], row['orf'])
        if crosswalk is not None:
            if identity not in identities:
                raise ValueError(f'Prediction lacks an exact identifier crosswalk: {identity}')
            identity = identities[identity]
        entries = decisions[row['model']]
        if entries[0]['decision'] == 'outside_scope':
            outside[row['model']] += 1
            continue
        for entry in entries:
            output.add((*identity, entry['target']))
    return ([dict(zip(('genome', 'orf', 'target'), key)) for key in sorted(output)],
            dict(schema='reference-target-map-v1', tool=tool, level=level,
                 input_prediction_rows=len(predictions), observed_models=dict(sorted(observed.items())),
                 outside_scope_rows=dict(sorted(outside.items())), mapped_prediction_pairs=len(output),
                 identity_mapping='explicit_crosswalk' if crosswalk is not None else 'unchanged',
                 biological_mapping_validated=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tool', required=True, choices=sorted(FORMATS))
    parser.add_argument('--input', required=True, type=Path)
    parser.add_argument('--mapping', required=True, type=Path)
    parser.add_argument('--level', required=True, choices=['family', 'function', 'system'])
    parser.add_argument('--crosswalk', type=Path, help='Exact, independently checked ORF ID correspondences')
    parser.add_argument('--out', required=True, type=Path)
    parser.add_argument('--report', required=True, type=Path)
    args = parser.parse_args()
    if args.out.resolve() == args.report.resolve():
        parser.error('Prediction output and mapping report must be different files')
    inputs = {'predictions': args.input, 'mapping': args.mapping}
    if args.crosswalk is not None:
        inputs['crosswalk'] = args.crosswalk
    if any(output.resolve() == path.resolve() for output in (args.out, args.report) for path in inputs.values()):
        parser.error('Outputs must not overwrite input files')
    try:
        predictions, headers = load_predictions(args.input, args.tool)
        mapped, report = map_predictions(predictions, table(args.mapping, MAPPING_FIELDS),
            tool=args.tool, level=args.level,
            crosswalk=table(args.crosswalk, CROSSWALK_FIELDS) if args.crosswalk is not None else None)
        report['repeated_headers_skipped'] = headers
        report['input_sha256'] = {name: hashlib.sha256(path.read_bytes()).hexdigest()
                                  for name, path in inputs.items()}
    except (ValueError, KeyError, OSError, csv.Error) as error:
        parser.exit(2, f'[ERROR] {error}\n')
    for output in (args.out, args.report):
        output.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, ('genome', 'orf', 'target'), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(mapped)
    report['output_sha256'] = hashlib.sha256(args.out.read_bytes()).hexdigest()
    args.report.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    print(f"Mapped {len(mapped)} prediction pairs; {sum(report['outside_scope_rows'].values())} rows explicitly outside scope")


if __name__ == '__main__':
    main()
