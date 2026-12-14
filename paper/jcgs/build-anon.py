#!/usr/bin/env python3
"""Anonymized versions of paper, appendices and supplement for double-anonymous review.

Writes paper-anonymous.qmd, appendices-anonymous.qmd and supplement-anonymous.qmd next to the originals (deleted again by
build-anon.sh after rendering). Every replacement must match exactly once, so the script fails
when the source text changes.
"""
import re, sys, pathlib

here = pathlib.Path(__file__).resolve().parent.parent
REMOVED = "Removed for anonymous review."

def sub(s, old, new, count=1):
    assert s.count(old) == count, f"expected {count} match(es): {old[:60]!r} ({s.count(old)})"
    return s.replace(old, new)

def section(s, head, body):
    """Replace the body of an unnumbered section by `body`."""
    pat = re.compile(r"(# " + re.escape(head) + r" \{\.unnumbered\}\n\n).*?(?=\n# )", re.S)
    assert len(pat.findall(s)) == 1, head
    return pat.sub(lambda m: m.group(1) + body + "\n", s)

def author_block(s):
    s, n = re.subn(r"author:\n  - name: Fabian Scheipl\n    affiliations:\n(      - name: .*\n)+", "", s)
    assert n == 1
    s, n = re.subn(r"\\AtBeginDocument\{\\author\{Fabian Scheipl.*?\}\}\}\n", r"\\AtBeginDocument{\\author{}\\date{}}\n", s, flags=re.S)
    assert n == 1
    return s

p = author_block((here / "paper.qmd").read_text())
p = sub(p, "lays out the rationale for the defaults we have implemented.", "lays out the rationale for the defaults of its development version.")
p = sub(p, "use curve-blocked NCV, our default, which", "use curve-blocked NCV, which")
p = sub(p, "Simulations by G. Loewinger (personal communication)", "Simulations by the author of that method (personal communication)")
p = sub(p, "simulations by G. Loewinger (@sec-res-other)", "simulations by the author of that method (@sec-res-other)")
p = section(p, "Data availability statement",
    "Code and summary files are supplied with the submission; the links to the public repository and to the "
    "deposit of the per-replicate records are removed for anonymous review. The ECG strain and AF trial datasets "
    "are patient and volunteer\ndata: neither these data nor the per-replicate records derived from them are shared, "
    "and only aggregate\nresults are available for them. The other seven datasets are public (Appendix B.2).")
p = section(p, "Acknowledgments", REMOVED)
p = section(p, "Funding", REMOVED)
(here / "paper-anonymous.qmd").write_text(p)

s = author_block((here / "supplement.qmd").read_text())
s = sub(s, "available at <https://doi.org/10.5281/zenodo.23916388>.", "available in a public deposit (link removed for anonymous review).")
(here / "supplement-anonymous.qmd").write_text(s)

a = author_block((here / "appendices.qmd").read_text())
(here / "appendices-anonymous.qmd").write_text(a)

for name, txt in [("paper", p), ("appendices", a), ("supplement", s)]:
    hits = [w for w in ["Fabian", "fabian", "LMU", "MCML", "Munich", "uni-muenchen", "0000-0001", "zenodo", "fabian-s", "Loewinger ("] if w in txt]
    hits += [m for m in re.findall(r"G\. Loewinger|Gabriel|I thank", txt)]
    if hits:
        sys.exit(f"{name}: identifying text left: {sorted(set(hits))}")
