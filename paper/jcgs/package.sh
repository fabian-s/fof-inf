#!/usr/bin/env bash
# Collect the files to upload in paper/jcgs/submission/. Render paper, supplement and letter first.
set -euo pipefail
cd "$(dirname "$0")/.."
out=jcgs/submission
rm -rf "$out" && mkdir -p "$out"
for f in paper.pdf supplement.pdf jcgs/cover-letter.pdf paper.tex paper.bib; do
  [[ -s "$f" ]] || { echo "missing: $f" >&2; exit 1; }
done
! grep -q "TODO-" paper.tex || echo "WARNING: paper.tex still contains TODO placeholders" >&2
cp paper.pdf supplement.pdf jcgs/cover-letter.pdf "$out/"
for f in jcgs/paper-anonymous.pdf jcgs/supplement-anonymous.pdf; do
  [[ -s "$f" ]] && cp "$f" "$out/" || echo "WARNING: $f missing (run jcgs/build-anon.sh)" >&2
done
zip -qr "$out/latex-source.zip" paper.tex paper.bib paper_files
git -C .. archive --format=zip --prefix=fof-inf/ -o "paper/$out/fof-inf-code.zip" HEAD
ls -lh "$out"
