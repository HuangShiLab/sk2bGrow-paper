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
"$PANDOC" "$ROOT/manuscript/manuscript.md" \
  --from markdown+pipe_tables \
  --to docx \
  --standalone \
  --embed-resources \
  --resource-path="$ROOT/manuscript" \
  --output="$ROOT/manuscript/submission/sk2bGrow_Nature_Methods_submission_draft.docx"
out_dir="$ROOT/manuscript/submission"
"$SOFFICE" --headless --convert-to pdf --outdir "$out_dir" \
  "$out_dir/sk2bGrow_Nature_Methods_submission_draft.docx" >/dev/null
"$PY" "$ROOT/scripts/make_release_manifest.py"
printf 'submission DOCX and PDF rebuilt\n'
