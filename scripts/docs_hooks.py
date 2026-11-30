# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Efesto contributors.

"""Build public documentation from maintained code and registry sources."""
from collections import Counter
import csv
import os
from pathlib import Path
import posixpath
import re
import subprocess
import sys
from urllib.parse import quote, unquote, urlsplit, urlunsplit

from mkdocs.structure.files import File

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / 'docs'
GENERATED = {'architecture.md': ROOT / 'ARCHITECTURE.md',
             'third-party-notices.md': ROOT / 'THIRD_PARTY_NOTICES.md'}
LINK = re.compile(r'(!?\[[^\]]*\]\()([^\s)]+)([^)]*\))')
SOURCE_NAMES = {
    'fegenie': 'FeGenie', 'methmmdb': 'MetHMMDB',
    'tabuteau': 'Tabuteau et al.', 'mnoxgenetool': 'MnOxGeneTool',
    'ncbifam': 'NCBI protein families / TIGRFAMs', 'pfam': 'Pfam',
    'interpro': 'InterPro imports', 'curated': 'Efesto-built profiles',
}
LEGACY_PAGES = {
    'hmm_library_curation': 'hmm_library/',
    'hmm_expansion_biological_rationale': 'hmm_library/',
    'siderophores': 'hmm_library/',
    'iron_sulfur_assembly': 'sources/ncbifam/',
    'metal_expansion': 'sources/ncbifam/',
    'comparison': 'benchmarks/',
}


def enabled(row):
    return row['status'] in {'active', 'experimental'}


def table(headers, rows):
    def cell(value):
        return str(value).replace('|', '\\|').replace('\n', ' ')
    return '\n'.join([
        '| ' + ' | '.join(headers) + ' |',
        '| ' + ' | '.join('---' for _ in headers) + ' |',
        *['| ' + ' | '.join(map(cell, row)) + ' |' for row in rows],
    ])


def catalog_fragments():
    with (ROOT / 'hmm_library/hmm_registry.tsv').open(encoding='utf-8', newline='') as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    if not rows or len({r['stem'] for r in rows}) != len(rows):
        raise ValueError('Registry must contain unique model stems')
    for row in rows:
        status = row['status']
        if status not in {'active', 'experimental'} and not status.startswith(('deprecated', 'inactive')):
            raise ValueError('Unrecognized registry status: ' + status)
    counts = Counter(r['status'] for r in rows)
    on = sum(enabled(r) for r in rows)
    summary = (
        f"The registry contains **{len(rows)} profiles**: **{counts['active']} active**, "
        f"**{counts['experimental']} experimental** and **{len(rows) - on} excluded** "
        f"(deprecated/inactive). Ordinary runs search **{on} enabled profiles** before "
        "category selection. Experimental profiles are enabled and require the stated interpretation cautions."
    )
    def count_table(field, title):
        groups = sorted({r[field] for r in rows})
        def label(group):
            if field == 'source':
                return f"[{SOURCE_NAMES[group]}](sources/{group}.md)"
            return group
        return table([title, 'Registered', 'Enabled', 'Experimental', 'Excluded'], [
            (label(group), sum(r[field] == group for r in rows),
             sum(r[field] == group and enabled(r) for r in rows),
             sum(r[field] == group and r['status'] == 'experimental' for r in rows),
             sum(r[field] == group and not enabled(r) for r in rows)) for group in groups
        ])
    with (ROOT / 'hmm_library/siderophore_metadata.tsv').open(newline='') as handle:
        scope = list(csv.DictReader(handle, delimiter='\t'))
    by_stem = {r['stem']: r for r in rows}
    if any(r['category'] != by_stem[r['stem']]['category'] or
           r['status'] != by_stem[r['stem']]['status'] for r in scope):
        raise ValueError('Siderophore metadata differs from registry')
    fragments = {
        'catalog_summary': summary,
        'catalog_headline': f"**{on} enabled HMM profiles across {len({r['category'] for r in rows if enabled(r)})} functional categories**, integrating eight source collections and import channels.",
        'category_table': count_table('category', 'Category'),
        'source_table': count_table('source', 'Source'),
        'curated_table': table(['Profile', 'NSEQ', 'Cutoff (bits)', 'Status'], [
            (f"`{r['stem']}`", r['nseq'], r['cutoff'], r['status'])
            for r in sorted(rows, key=lambda r: r['stem']) if r['source'] == 'curated' and enabled(r)
        ]),
    }
    for source in SOURCE_NAMES:
        group = [r for r in rows if r['source'] == source]
        searched = sum(enabled(r) for r in group)
        experimental = sum(r['status'] == 'experimental' for r in group)
        fragments['source_summary_' + source] = (
            f"**{searched} enabled profiles**, including **{experimental} experimental**. "
            "The list below gives their current Efesto categories."
        )
        model_table = table(['Model', 'Efesto category', 'Cutoff (bits)', 'Status'], [
            (f"`{r['stem']}`", r['category'],
             r['cutoff'] if float(r['cutoff']) > 0 else 'Generic', r['status'])
            for r in sorted(group, key=lambda r: (r['category'], r['stem'])) if enabled(r)
        ])
        fragments['source_models_' + source] = (
            '<details markdown="1">\n<summary>Enabled models and categories</summary>\n\n' +
            model_table + '\n\n</details>'
        )
    readme = (ROOT / 'README.md').read_text(encoding='utf-8')
    recorded = readme.split('<!-- catalog-counts:start -->', 1)[1].split('<!-- catalog-counts:end -->', 1)[0].strip()
    if recorded != fragments['catalog_headline']:
        raise ValueError('README model counts differ from the registry')
    return fragments


def on_files(files, config):
    for uri, source in GENERATED.items():
        files.append(File.generated(config, uri, content=source.read_text(encoding='utf-8')))
    files.append(File.generated(config, 'img/logo.png', content=(ROOT / 'assets/EfestoLogo.png').read_bytes()))
    env = os.environ.copy()
    # Public help must stay public even when a maintainer builds in a dev shell.
    env.pop('EFESTO_DEV_MODE', None)
    env['PYTHONPATH'] = str(ROOT / 'src')
    env['COLUMNS'] = '100'
    env['PYTHONDONTWRITEBYTECODE'] = '1'
    help_text = subprocess.run(
        [sys.executable, '-m', 'efesto.cli', '--help'],
        cwd=ROOT, env=env, check=True, capture_output=True, text=True,
    ).stdout.strip()
    if not help_text.startswith('usage:'):
        raise ValueError('Public CLI reference could not be generated')
    content = (
        '# Command reference\n\n'
        'Run `efesto --help` for annotation options, `efesto plot --help` for figures,\n'
        'or `efesto checkenv` to inspect installed dependencies.\n\n'
        '## Annotation\n\n'
        '```text\n' + help_text + '\n```\n'
    )
    plot_help = subprocess.run(
        [sys.executable, '-m', 'efesto.cli', 'plot', '--help'],
        cwd=ROOT, env=env, check=True, capture_output=True, text=True,
    ).stdout.strip()
    content += '\n## Figures\n\n```text\n' + plot_help + '\n```\n'
    files.append(File.generated(config, 'command-reference.md', content=content))
    return files


def on_page_markdown(markdown, page, config, files):
    fragments = catalog_fragments()
    for key, value in fragments.items():
        markdown = markdown.replace('{{' + key + '}}', value)
    if re.search(r'\{\{\w+\}\}', markdown):
        raise ValueError('Unresolved documentation placeholder in ' + page.file.src_uri)
    source = GENERATED.get(page.file.src_uri, DOCS / page.file.src_uri)
    source_to_page = {path.resolve(): uri for uri, path in GENERATED.items()}
    source_to_page[ROOT / 'README.md'] = 'index.md'

    def rewrite(match):
        target = urlsplit(match.group(2))
        if target.scheme or target.netloc or not target.path or target.path.startswith('/'):
            return match.group(0)
        candidate = (source.parent / unquote(target.path)).resolve()
        destination = source_to_page.get(candidate)
        if destination is None and candidate.is_relative_to(DOCS):
            destination = candidate.relative_to(DOCS).as_posix()
        if destination is not None:
            relative = posixpath.relpath(destination, posixpath.dirname(page.file.src_uri) or '.')
            url = urlunsplit(('', '', relative, target.query, target.fragment))
        elif candidate.is_relative_to(ROOT) and candidate.exists():
            url = 'https://github.com/l-gallucci/Efesto/blob/main/' + quote(candidate.relative_to(ROOT).as_posix())
            if target.fragment:
                url += '#' + target.fragment
        else:
            return match.group(0)
        return match.group(1) + url + match.group(3)

    parts = re.split(r'(^```[^\n]*\n.*?^```\s*$)', markdown, flags=re.MULTILINE | re.DOTALL)
    return ''.join(part if part.startswith('```') else LINK.sub(rewrite, part) for part in parts)


def on_post_build(config):
    """Keep published model-guide URLs working after source-page consolidation."""
    import html
    import json
    for old, destination in LEGACY_PAGES.items():
        target = '../' + destination
        canonical = config['site_url'].rstrip('/') + '/' + destination
        output = Path(config['site_dir']) / old / 'index.html'
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(
            '<!doctype html><html lang="en"><head><meta charset="utf-8">'
            '<title>Efesto documentation</title>'
            f'<link rel="canonical" href="{html.escape(canonical, quote=True)}">'
            f'<meta http-equiv="refresh" content="0;url={html.escape(target, quote=True)}">'
            '</head><body>'
            f'<a href="{html.escape(target, quote=True)}">Open the current documentation</a>'
            f'<script>location.replace({json.dumps(target)} + location.hash);</script>'
            '</body></html>', encoding='utf-8')
