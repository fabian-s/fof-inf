#!/usr/bin/env bash
# JCGS review layout of the paper: 12 pt, double-spaced, 1 inch margins (letter paper).
# Writes paper/jcgs/paper-jcgs.pdf and .tex; paper.qmd itself keeps its layout.
set -euo pipefail
cd "$(dirname "$0")/.."
sed -e 's/^    geometry: margin=2.5cm$/    geometry: margin=1in\n    fontsize: 12pt\n    linestretch: 2/' paper.qmd > paper-jcgs.qmd
grep -q 'linestretch: 2' paper-jcgs.qmd
quarto render paper-jcgs.qmd
mv paper-jcgs.pdf paper-jcgs.tex jcgs/
rm -f paper-jcgs.qmd
