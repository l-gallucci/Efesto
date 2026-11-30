# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Efesto contributors.
"""Developer reference-search evidence; never modifies Efesto annotations.

Search each genome separately and preserve every reference/target best HSP.
Protein IDs are scoped by genome and replaced with opaque IDs for BLAST.
Homology, exact sequence equivalence and reference evidence scope remain
separate. No phenotype, orthology, HMM score, rescue or confidence is assigned.
"""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys

META_FIELDS = ('reference_id', 'protein_accession', 'role', 'evidence_scope', 'source', 'primary_reference')
HIT_FIELDS = ('genome', 'orf', 'reference_id', 'reference_accession', 'reference_role',
              'reference_evidence_scope', 'source', 'primary_reference', 'bitscore', 'evalue',
              'pident', 'aligned_length', 'reference_length', 'target_length', 'reference_start',
              'reference_end', 'target_start', 'target_end', 'reference_hsp_coverage',
              'target_hsp_coverage', 'sequence_equivalent', 'reference_sha256', 'target_sha256',
              'interpretation')
SUMMARY_FIELDS = ('genome', 'orf', 'matching_references', 'best_bitscore', 'best_reference_ids',
                  'best_reference_roles', 'best_reference_evidence_scopes', 'best_role_conflict',
                  'equal_best_reference_count', 'distinct_best_reference_sequences',
                  'sequence_equivalent_best', 'ambiguity', 'gene_orthology_assignment')


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read_fasta(path):
    records, key = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            parts = line[1:].split()
            if not parts or parts[0] in records:
                raise ValueError(f'{path}: empty or repeated FASTA identifier')
            key = parts[0]
            records[key] = ''
        elif line.strip():
            if key is None:
                raise ValueError(f'{path}: sequence before FASTA header')
            records[key] += line.strip().upper()
    if not records:
        raise ValueError(f'{path}: no FASTA records')
    for key, seq in records.items():
        # A terminal translation stop is not an amino acid. Internal stops,
        # gaps and malformed sequences are rejected rather than silently fixed.
        seq = seq[:-1] if seq.endswith('*') else seq
        if not seq or set(seq) - set('ACDEFGHIKLMNPQRSTVWYBXZJUO'):
            raise ValueError(f'{path}: invalid protein sequence: {key}')
        records[key] = seq
    return records


def metadata(path, sequences):
    with Path(path).open(newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)) or not set(META_FIELDS) <= set(fields):
            raise ValueError('Reference metadata needs unique declared columns')
        result = {}
        for row in reader:
            if None in row or any(row.get(k) is None for k in META_FIELDS):
                raise ValueError('Malformed reference metadata')
            key = row['reference_id']
            if not key.strip() or key != key.strip() or key in result:
                raise ValueError('Empty or repeated reference identifier')
            if row['role'] not in {'outer_membrane_cytochrome', 'periplasmic_cytochrome', 'porin', 'inner_membrane_component', 'other_redox_component', 'unresolved'}:
                raise ValueError(f'Unreviewed reference role: {key}')
            if row['evidence_scope'] not in {'protein_experimental', 'system_experimental', 'upstream_homology', 'unresolved'}:
                raise ValueError(f'Invalid evidence scope: {key}')
            if not row['source'].strip():
                raise ValueError(f'Reference lacks a source: {key}')
            if row['evidence_scope'] in {'protein_experimental', 'system_experimental'} and (
                    not row['primary_reference'].strip() or not row['protein_accession'].strip()):
                raise ValueError(f'Experimental reference lacks accession/publication: {key}')
            if key in sequences and row.get('sequence_sha256') and row['sequence_sha256'] != sha(sequences[key].encode()):
                raise ValueError(f'Reference sequence hash differs from metadata: {key}')
            result[key] = row
    if set(result) != set(sequences):
        raise ValueError('Reference FASTA and metadata identifiers differ')
    return result


def decode_hits(lines, *, genome, queries, subjects, references, targets, annotations, max_evalue):
    rows, seen = [], set()
    for line in lines:
        if not line.strip():
            continue
        fields = line.rstrip('\n').split('\t')
        if len(fields) != 12:
            raise ValueError('Malformed BLAST result: expected 12 columns')
        q, s = fields[:2]
        if q not in queries or s not in subjects or (q, s) in seen:
            raise ValueError('Unknown or repeated BLAST reference/target pair')
        seen.add((q, s))
        ref, orf = queries[q], subjects[s]
        pident, aligned = float(fields[2]), int(fields[3])
        qstart, qend, sstart, send = map(int, fields[4:8])
        evalue, bitscore = map(float, fields[8:10])
        qlen, slen = map(int, fields[10:12])
        if not all(math.isfinite(x) for x in [pident, evalue, bitscore]) or not 0 <= pident <= 100 or not 0 <= evalue <= max_evalue:
            raise ValueError('Invalid BLAST score/identity/E-value')
        if (qlen != len(references[ref]) or slen != len(targets[orf]) or
                not 1 <= qstart <= qend <= qlen or not 1 <= sstart <= send <= slen or
                aligned < max(qend-qstart+1, send-sstart+1)):
            raise ValueError('BLAST coordinates or lengths disagree with source proteins')
        meta = annotations[ref]
        equivalent = references[ref] == targets[orf]
        values = (genome, orf, ref, meta['protein_accession'], meta['role'], meta['evidence_scope'],
                  meta['source'], meta['primary_reference'], bitscore, evalue, pident, aligned,
                  qlen, slen, qstart, qend, sstart, send, (qend-qstart+1)/qlen,
                  (send-sstart+1)/slen, equivalent, sha(references[ref].encode()),
                  sha(targets[orf].encode()), 'sequence_equivalence_only' if equivalent else 'homology_only')
        rows.append(dict(zip(HIT_FIELDS, values)))
    return rows


def summarize(rows):
    grouped = defaultdict(list)
    for row in rows:
        grouped[row['genome'], row['orf']].append(row)
    result = []
    for (genome, orf), hits in sorted(grouped.items()):
        maximum = max(x['bitscore'] for x in hits)
        best = [x for x in hits if x['bitscore'] == maximum]
        roles = sorted({x['reference_role'] for x in best})
        result.append(dict(genome=genome, orf=orf, matching_references=len(hits), best_bitscore=maximum,
            best_reference_ids=';'.join(sorted(x['reference_id'] for x in best)),
            best_reference_roles=';'.join(roles),
            best_reference_evidence_scopes=';'.join(sorted({x['reference_evidence_scope'] for x in best})),
            best_role_conflict=len(roles)>1, equal_best_reference_count=len(best),
            distinct_best_reference_sequences=len({x['reference_sha256'] for x in best}),
            sequence_equivalent_best=any(x['sequence_equivalent'] for x in best),
            ambiguity='equal_best_references' if len(best)>1 else 'single_best_reference',
            gene_orthology_assignment='not_assigned'))
    return result


def write_tsv(path, fields, rows):
    with Path(path).open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def run(args, *, faa_files=None):
    references = read_fasta(args.references)
    annotations = metadata(args.reference_metadata, references)
    paths = sorted(Path(p) for p in (faa_files if faa_files is not None
                                    else args.faa_dir.glob('*.faa')))
    genomes = {p.name: p for p in paths}
    if not genomes or len(genomes) != len(paths):
        raise ValueError('Expected a nonempty list of uniquely named genome FAA files')
    if args.threads < 1 or not math.isfinite(args.evalue) or args.evalue <= 0:
        raise ValueError('Positive threads and a finite positive E-value are required')
    tools = {name: shutil.which(str(getattr(args, name))) for name in ['blastp', 'makeblastdb']}
    if not all(tools.values()):
        raise ValueError('blastp and makeblastdb must be available')
    if args.out.exists() and any(args.out.iterdir()):
        raise ValueError('Choose a fresh or empty output directory')
    if any(args.out.resolve().is_relative_to(p.parent.resolve()) for p in paths):
        raise ValueError('Output must be outside the input FAA directory')
    args.out.mkdir(parents=True, exist_ok=True)
    queries = {f'q{i:07d}': key for i, key in enumerate(sorted(references), 1)}
    query_file = args.out/'references.opaque.faa'
    query_file.write_text(''.join(f'>{opaque}\n{references[key]}\n' for opaque, key in queries.items()))
    write_tsv(args.out/'reference_identifiers.tsv', ('opaque_id', 'reference_id'),
              [dict(opaque_id=k, reference_id=v) for k, v in queries.items()])
    manifest = dict(schema='developer-reference-evidence-v1', status='running',
        evidence_scope='reference_similarity_only', biological_accuracy_claim=False,
        modifies_hmm_annotations=False, evalue=args.evalue, threads=args.threads,
        coverage_scope='single_best_HSP_per_reference_target_pair; no coverage cutoff',
        source_sha256=dict(references=sha(args.references.read_bytes()), metadata=sha(args.reference_metadata.read_bytes())),
        genome_sha256={name:sha(path.read_bytes()) for name,path in genomes.items()},
        binary_sha256={name:sha(Path(path).read_bytes()) for name,path in tools.items()},
        implementation_sha256=sha(Path(__file__).read_bytes()), commands=[])
    manifest_path = args.out/'reference_search_manifest.json'
    def save(): manifest_path.write_text(json.dumps(manifest, indent=2, allow_nan=False)+'\n')
    def execute(command, log):
        manifest['commands'].append(command)
        with log.open('w') as handle:
            subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, check=True)
    save()
    rows, identifiers = [], []
    try:
        for index, (genome, path) in enumerate(genomes.items(), 1):
            targets = read_fasta(path)
            work = args.out/f'genome_{index:05d}'
            work.mkdir()
            subjects = {f't{i:08d}':key for i,key in enumerate(sorted(targets), 1)}
            target_file = work/'targets.opaque.faa'
            target_file.write_text(''.join(f'>{opaque}\n{targets[key]}\n' for opaque,key in subjects.items()))
            identifiers.extend(dict(genome=genome, opaque_id=k, orf=v) for k,v in subjects.items())
            db = work/'proteins'
            execute([tools['makeblastdb'], '-dbtype', 'prot', '-parse_seqids', '-in', str(target_file), '-out', str(db)], work/'makeblastdb.log')
            table = work/'reference_hits.tsv'
            execute([tools['blastp'], '-query', str(query_file), '-db', str(db), '-num_threads', str(args.threads),
                     '-evalue', str(args.evalue), '-max_hsps', '1', '-max_target_seqs', str(len(subjects)),
                     '-outfmt', '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen',
                     '-out', str(table)], work/'blastp.log')
            rows.extend(decode_hits(table.read_text().splitlines(), genome=genome, queries=queries, subjects=subjects,
                        references=references, targets=targets, annotations=annotations, max_evalue=args.evalue))
        rows.sort(key=lambda x:(x['genome'],x['orf'],-x['bitscore'],x['reference_id']))
        write_tsv(args.out/'Efesto-reference-evidence.tsv', HIT_FIELDS, rows)
        summary = summarize(rows)
        write_tsv(args.out/'Efesto-reference-summary.tsv', SUMMARY_FIELDS, summary)
        write_tsv(args.out/'target_identifiers.tsv', ('genome','opaque_id','orf'), identifiers)
        manifest.update(status='complete', reference_count=len(references), genomes=len(genomes),
                        reference_target_pairs=len(rows), candidate_proteins=len(summary),
                        output_sha256={p.name:sha(p.read_bytes()) for p in args.out.glob('*.tsv')})
        save()
        return manifest
    except Exception:
        manifest['status']='failed'
        save()
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ['faa-dir','references','reference-metadata','out']:
        parser.add_argument('--'+option, required=True, type=Path)
    parser.add_argument('--threads', type=int, default=1)
    parser.add_argument('--evalue', type=float, default=1e-10)
    parser.add_argument('--blastp', default='blastp')
    parser.add_argument('--makeblastdb', default='makeblastdb')
    args = parser.parse_args()
    if args.threads < 1 or not math.isfinite(args.evalue) or args.evalue <= 0:
        parser.error('Positive threads and finite positive E-value are required')
    try:
        result = run(args)
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(2, f'[ERROR] {error}\n')
    print(f"Recorded {result['candidate_proteins']} candidate proteins and {result['reference_target_pairs']} reference matches; no annotations changed")


if __name__ == '__main__':
    main()
