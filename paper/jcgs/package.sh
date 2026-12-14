#!/usr/bin/env bash
# Collect the files to upload in paper/jcgs/submission/. Render paper, supplement and letter first.
set -euo pipefail
cd "$(dirname "$0")/.."
out=jcgs/submission
rm -rf "$out" && mkdir -p "$out"
for f in paper.pdf appendices.pdf supplement.pdf jcgs/cover-letter.pdf paper.tex paper.bib; do
  [[ -s "$f" ]] || { echo "missing: $f" >&2; exit 1; }
done
! grep -q "TODO-" paper.tex || echo "WARNING: paper.tex still contains TODO placeholders" >&2
# the portal accepts only letters, digits and underscores in file names
cp paper.pdf "$out/paper.pdf"
cp supplement.pdf "$out/supplement.pdf"
cp appendices.pdf "$out/appendices.pdf"
cp jcgs/cover-letter.pdf "$out/cover_letter.pdf"
for d in paper appendices supplement; do
  f="jcgs/$d-anonymous.pdf"
  [[ -s "$f" ]] && cp "$f" "$out/${d}_anonymous.pdf" || echo "WARNING: $f missing (run jcgs/build-anon.sh)" >&2
done
zip -qr "$out/latex_source.zip" paper.tex paper.bib paper_files
git -C .. archive --format=zip --prefix=fof-inf/ -o "paper/$out/fof_inf_code.zip" HEAD
if ls "$out" | grep -vE '^[A-Za-z0-9_]+\.[a-z]+$'; then echo "invalid file name for the portal" >&2; exit 1; fi
ls -lh "$out"
