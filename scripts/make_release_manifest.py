#!/usr/bin/env python3
"""Generate a deterministic SHA-256 manifest for paper release artifacts."""
from __future__ import annotations

from collections.abc import Iterable
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PATHS = [
    *sorted((ROOT / 'data').glob('*.tsv')),
    ROOT / 'factorial_benchmark' / 'factorial_long.tsv',
    ROOT / 'factorial_benchmark' / 'factorial_source_contrasts.tsv',
    ROOT / 'factorial_benchmark' / 'factorial_contrasts.tsv',
    ROOT / 'analysis' / 'mixs_crosswalk' / 'sra_mixs_crosswalk.csv',
    ROOT / 'analysis' / 'mixs_crosswalk' / 'sra_mixs_crosswalk.tsv',
    ROOT / 'analysis' / 'mixs_crosswalk' / 'validation_report.json',
    *sorted((ROOT / 'factorial_benchmark').glob('*_summary*.tsv')),
    *sorted((ROOT / 'figures' / 'out').glob('*.png')),
    *sorted((ROOT / 'figures' / 'out').glob('*.pdf')),
    ROOT / 'manuscript' / 'manuscript.md',
    ROOT / 'manuscript' / 'manuscript_full_benchmark_20261027.md',
    ROOT / 'manuscript' / 'submission' / 'sk2bGrow_Microbiome_methodology_submission_draft.docx',
    ROOT / 'manuscript' / 'submission' / 'sk2bGrow_Microbiome_methodology_submission_draft.pdf',
    ROOT / 'manuscript' / 'submission' / 'sk2bGrow_Microbiome_additional_file_1.docx',
    ROOT / 'manuscript' / 'submission' / 'sk2bGrow_Microbiome_additional_file_1.pdf',
]


def digest(path: Path) -> str:
    h = sha256()
    with path.open('rb') as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    missing = [path for path in PATHS if not path.is_file()]
    if missing:
        raise SystemExit('missing artifacts:\n' + '\n'.join(map(str, missing)))
    lines = [f'{digest(path)}  {path.relative_to(ROOT)}' for path in PATHS]
    out = ROOT / 'manuscript' / 'release_manifest.sha256'
    out.write_text('\n'.join(lines) + '\n', encoding='utf-8')
    print(f'wrote {out.relative_to(ROOT)} ({len(lines)} artifacts)')


if __name__ == '__main__':
    main()
