#!/usr/bin/env bash
# Anonymized paper and supplement for double-anonymous review:
# paper/jcgs/paper-anonymous.pdf, paper/jcgs/supplement-anonymous.pdf.
set -euo pipefail
cd "$(dirname "$0")/.."
python3 jcgs/build-anon.py
for d in paper supplement; do
  quarto render "$d-anonymous.qmd"
  # no author in the PDF text or metadata
  if pdftotext "$d-anonymous.pdf" - | grep -qiE "uni-muenchen|LMU Munich|MCML|zenodo|fabian-s|Loewinger for"; then echo "identifying text in $d-anonymous.pdf" >&2; exit 1; fi
  if pdfinfo "$d-anonymous.pdf" | grep -iE "^Author:.*[A-Za-z]"; then echo "author in PDF metadata" >&2; exit 1; fi
  mv "$d-anonymous.pdf" jcgs/
  rm -rf "$d-anonymous.qmd" "$d-anonymous.tex" "$d-anonymous_files"
done
