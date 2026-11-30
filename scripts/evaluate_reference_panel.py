#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Efesto contributors.
"""Evaluate exact, independently reviewed reference pairs against target predictions.

Developer tool. Predictions must first be mapped explicitly to the same target
ontology. Agreement between tools is not the reference label. Metrics describe
only adjudicated pairs, not all predictions in an unlabelled metagenome.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
from collections import Counter, defaultdict

KEY = ('genome', 'orf', 'target')
REFERENCE_FIELDS = (*KEY, 'label', 'review_status', 'partition', 'level',
                    'protein_accession', 'sequence_sha256', 'primary_reference',
                    'evidence_locator', 'group_id', 'training_overlap')


def read_table(path, required):
    with Path(path).open(newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)) or not set(required) <= set(fields):
            raise ValueError(f'{path}: required unique columns: {", ".join(required)}')
        rows = list(reader)
    for row in rows:
        if None in row or any(row.get(key) is None for key in required):
            raise ValueError(f'{path}: malformed TSV row')
    return rows


def metrics(counts):
    tp, fp, fn, tn = (counts[key] for key in ('TP', 'FP', 'FN', 'TN'))
    denominator = 2 * tp + fp + fn
    return dict(TP=tp, FP=fp, FN=fn, TN=tn,
                precision=tp / (tp + fp) if tp + fp else None,
                recall=tp / (tp + fn) if tp + fn else None,
                f1=2 * tp / denominator if denominator else None)


def evaluate(references, predictions, *, partition, level):
    if partition not in {'development', 'calibration', 'test'} or level not in {'family', 'function', 'system'}:
        raise ValueError('Choose a declared partition and evaluation level')
    seen = set()
    selected = []
    exclusions = Counter()
    group_partitions = defaultdict(set)
    sequence_partitions = defaultdict(set)
    for row in references:
        key = tuple(row[field] for field in KEY)
        if not all(key) or key in seen:
            raise ValueError(f'Empty or duplicated reference identity: {key}')
        seen.add(key)
        if row['label'] not in {'positive', 'negative', 'unknown'}:
            raise ValueError(f'Invalid reference label: {key}')
        if row['review_status'] not in {'approved', 'pending', 'rejected'}:
            raise ValueError(f'Invalid review status: {key}')
        if row['partition'] not in {'development', 'calibration', 'test'} or row['level'] not in {'family', 'function', 'system'}:
            raise ValueError(f'Invalid partition/level: {key}')
        if row['group_id']:
            group_partitions[row['group_id']].add(row['partition'])
        if row['sequence_sha256']:
            sequence_partitions[row['sequence_sha256'].lower()].add(row['partition'])
        if row['partition'] != partition or row['level'] != level:
            exclusions['different_partition_or_level'] += 1
            continue
        if row['review_status'] != 'approved' or row['label'] == 'unknown':
            exclusions['unreviewed_or_unknown'] += 1
            continue
        if any(not row[field].strip() for field in (
                'protein_accession', 'primary_reference', 'evidence_locator', 'group_id')):
            raise ValueError(f'Approved label lacks sequence/evidence provenance: {key}')
        if not re.fullmatch(r'[0-9a-fA-F]{64}', row['sequence_sha256']):
            raise ValueError(f'Approved label lacks a sequence SHA-256: {key}')
        if partition == 'test' and row['training_overlap'] != 'none_detected':
            raise ValueError(f'Independent test requires a documented training-overlap check: {key}')
        selected.append(row)
    if any(len(parts) > 1 for parts in group_partitions.values()) or any(
            len(parts) > 1 for parts in sequence_partitions.values()):
        raise ValueError('Reference group or identical sequence crosses dataset partitions')
    if not selected:
        raise ValueError('No approved positive/negative references for this partition and level')
    predicted = set()
    for row in predictions:
        key = tuple(row[field] for field in KEY)
        if not all(key):
            raise ValueError('Prediction has an empty genome/ORF/target')
        predicted.add(key)
    by_target = defaultdict(Counter)
    details = []
    for row in selected:
        key = tuple(row[field] for field in KEY)
        present = key in predicted
        outcome = ('TP' if present else 'FN') if row['label'] == 'positive' else ('FP' if present else 'TN')
        by_target[row['target']][outcome] += 1
        details.append(dict(genome=key[0], orf=key[1], target=key[2], label=row['label'],
                            reported=present, outcome=outcome))
    total = Counter()
    for counts in by_target.values():
        total.update(counts)
    eligible = {tuple(row[field] for field in KEY) for row in selected}
    return dict(schema='reference-pairs-v1', assessment_scope='adjudicated_reference_pairs_only',
                partition=partition, level=level,
                independent_generalization_claim=False,
                scope_note='External independence requires a frozen dataset and group-disjoint selection; a metadata field alone does not establish it.',
                scored_reference_pairs=len(selected), excluded_reference_rows=dict(exclusions),
                unassessed_prediction_pairs=len(predicted - eligible),
                overall=metrics(total),
                per_target={target:metrics(by_target[target]) for target in sorted(by_target)},
                details=details)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--references', required=True, type=Path)
    parser.add_argument('--predictions', required=True, type=Path,
                        help='TSV with exact genome, orf and explicitly mapped target columns')
    parser.add_argument('--partition', required=True, choices=['development', 'calibration', 'test'])
    parser.add_argument('--level', required=True, choices=['family', 'function', 'system'])
    parser.add_argument('--out', required=True, type=Path)
    args = parser.parse_args()
    try:
        result = evaluate(read_table(args.references, REFERENCE_FIELDS),
                          read_table(args.predictions, KEY), partition=args.partition, level=args.level)
    except (ValueError, KeyError, OSError) as error:
        parser.exit(2, f'[ERROR] {error}\n')
    result["input_sha256"] = {
        "references": hashlib.sha256(args.references.read_bytes()).hexdigest(),
        "predictions": hashlib.sha256(args.predictions.read_bytes()).hexdigest()}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print(f"Scored {result['scored_reference_pairs']} reviewed pairs; "
          f"{result['unassessed_prediction_pairs']} prediction pairs remain unassessed")


if __name__ == '__main__':
    main()
