# JCGS submission

Files for the submission to the *Journal of Computational and Graphical Statistics* (Taylor & Francis
Submission Portal). Requirements follow the instructions for authors as updated 10-06-2026.

| portal item | file | built by |
|---|---|---|
| cover letter | `paper/jcgs/cover-letter.pdf` | `quarto render cover-letter.qmd` |
| manuscript with author details (PDF) | `paper/paper.pdf` | `quarto render paper.qmd` |
| manuscript, anonymous (PDF) | `paper/jcgs/paper-anonymous.pdf` | `bash build-anon.sh` |
| supplement, anonymous (PDF) | `paper/jcgs/supplement-anonymous.pdf` | `bash build-anon.sh` |
| LaTeX source files (zip) | `paper/jcgs/submission/latex_source.zip` | `bash package.sh` |
| supplement (PDF) | `paper/supplement.pdf` | `quarto render supplement.qmd` |
| code and summary files (zip) | `paper/jcgs/submission/fof_inf_code.zip` | `bash package.sh` |

`build-anon.sh` removes the author block, links to the repository and the Zenodo deposit, acknowledgments
and funding, and rewords two first-person references to the software; self-citations stay in the third person.
The code archive and the LaTeX source are not anonymized (README, license and paths name the author).

`package.sh` collects all items, renamed to letters, digits and underscores only (the portal rejects other
characters), in `paper/jcgs/submission/` (not tracked). The code archive is
`git archive` of the current commit, so commit first. `build.sh` renders the paper in the journal's
review layout (12 pt, double-spaced, 1 inch margins) to `paper-jcgs.pdf`; it is not part of the
submission as planned, which keeps the single-spaced layout.

## Before submitting

- Confirm that 01IS18036A is still MCML's current grant number (taken from an older manuscript).
- Check the generative-AI statement against the publisher's current policy on AI tools.
- Decide whether the two non-public datasets need an ethics or data-owner statement.
- In the portal: choose the review mode (the arXiv preprint identifies the author either way); CRediT roles; keywords as in the manuscript.
