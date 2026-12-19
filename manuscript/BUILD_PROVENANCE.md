# Paper build and provenance record

## Two computational states

The manuscript separates two deliberately distinct environments:

1. **Benchmark state.** The biological benchmarks recorded in Methods §8 were
   produced on their stated hosts (including the internal SLURM cluster and
   laptop runs), with Python 3.12.4 where reported, Rust 1.92.0, SLURM jobs and
   implementation commits listed in the manuscript.
2. **Paper-figure/package state.** All committed figures and this submission
   package were regenerated locally from committed aggregate tables on
   2026-12-19 after author/funding metadata update and conversion the main manuscript to Microbiome
   methodology-article formatting and adding the PTR-mortality
   interpretation boundary, with the versions below. This state does
   **not** rerun sequencing analysis from raw reads.

## Paper-package lock

- OS: macOS 14.7 (Apple M3 Max)
- Python: 3.12.13
- Python packages: see `requirements-paper.txt` (numpy 2.5.2, pandas 3.0.5,
  scipy 1.18.1, matplotlib 3.11.2, tabulate 0.9.0)
- Conda-style environment: `environment-paper.yml`
- Pandoc: 3.10.2
- PDF conversion: LibreOffice 26.8.1.1 (AARCH64)
- Review-friendly DOCX/PDF styling: double spacing, continuous line numbers and page numbers via `manuscript/styles/microbiome_reference.docx`

## Deterministic figure check

Run twice after the repaired source state is in place:

```bash
SOURCE_DATE_EPOCH=0 .venv/bin/python figures/make_figures.py
find figures/out -type f \( -name '*.png' -o -name '*.pdf' \) -print0 \
  | sort -z | xargs -0 shasum -a 256 \
  > manuscript/reviews/figure_determinism_20261114.sha256
SOURCE_DATE_EPOCH=0 .venv/bin/python figures/make_figures.py
find figures/out -type f \( -name '*.png' -o -name '*.pdf' \) -print0 \
  | sort -z | xargs -0 shasum -a 256 \
  > /tmp/figure_determinism_repeat.sha256
diff -u manuscript/reviews/figure_determinism_20261114.sha256 \
  /tmp/figure_determinism_repeat.sha256
```

The second comparison exited 0. All 18 PNG/PDF binaries (nine figures in two
formats) were byte-identical between the two consecutive regenerations.
`SOURCE_DATE_EPOCH=0` removes PDF wall-clock metadata variation.

## Submission build

```bash
scripts/build_submission.sh
shasum -a 256 -c manuscript/release_manifest.sha256
```

The build script verifies Python, Pandoc and LibreOffice versions, regenerates
all figures and factorial visual outputs from committed tables, converts
`manuscript/manuscript.md` to DOCX, converts that DOCX to PDF, and writes
`manuscript/release_manifest.sha256`. The manifest includes 44 core source
tables, final figures, manuscripts, and submission binaries.
