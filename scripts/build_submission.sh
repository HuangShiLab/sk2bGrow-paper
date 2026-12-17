#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PY="${PYTHON:-"$ROOT/.venv/bin/python"}"
PANDOC="${PANDOC:-pandoc}"
SOFFICE="${SOFFICE:-/Applications/LibreOffice.app/Contents/MacOS/soffice}"

expected_python='3.12.13'
expected_pandoc='pandoc 3.10.2'
expected_soffice='LibreOffice 26.8.1.1'
actual_python="$("$PY" -c 'import platform; print(platform.python_version())')"
actual_pandoc="$("$PANDOC" --version | head -1)"
actual_soffice="$("$SOFFICE" --version | head -1)"
[[ "$actual_python" == "$expected_python" ]] || { echo "Python mismatch: $actual_python" >&2; exit 2; }
[[ "$actual_pandoc" == "$expected_pandoc" ]] || { echo "Pandoc mismatch: $actual_pandoc" >&2; exit 2; }
[[ "$actual_soffice" == "$expected_soffice "* ]] || { echo "LibreOffice mismatch: $actual_soffice" >&2; exit 2; }

SOURCE_DATE_EPOCH=0 "$PY" "$ROOT/figures/make_figures.py"
SOURCE_DATE_EPOCH=0 "$PY" "$ROOT/factorial_benchmark/make_factorial_outputs.py"
main_stem='sk2bGrow_Microbiome_methodology_submission_draft'
additional_stem='sk2bGrow_Microbiome_additional_file_1'
out_dir="$ROOT/manuscript/submission"
reference_doc="$ROOT/manuscript/styles/microbiome_reference.docx"

"$PANDOC" "$ROOT/manuscript/manuscript.md" \
  --from markdown+pipe_tables \
  --to docx \
  --standalone \
  --embed-resources \
  --resource-path="$ROOT/manuscript:$ROOT" \
  --reference-doc="$reference_doc" \
  --output="$out_dir/$main_stem.docx"
"$SOFFICE" --headless --convert-to pdf --outdir "$out_dir" \
  "$out_dir/$main_stem.docx" >/dev/null

"$PANDOC" "$ROOT/manuscript/manuscript_full_benchmark_20261027.md" \
  --from markdown+pipe_tables \
  --to docx \
  --standalone \
  --embed-resources \
  --resource-path="$ROOT/manuscript:$ROOT" \
  --reference-doc="$reference_doc" \
  --output="$out_dir/$additional_stem.docx"
"$SOFFICE" --headless --convert-to pdf --outdir "$out_dir" \
  "$out_dir/$additional_stem.docx" >/dev/null
"$PY" "$ROOT/scripts/make_release_manifest.py"
printf 'submission DOCX and PDF rebuilt\n'
