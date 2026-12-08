# JCGS submission

Files for the submission to the *Journal of Computational and Graphical Statistics* (Taylor & Francis
Submission Portal). Requirements follow the instructions for authors as updated 10-06-2026.

| portal item | file | built by |
|---|---|---|
| cover letter | `paper/jcgs/cover-letter.pdf` | `quarto render cover-letter.qmd` |
| manuscript with author details (PDF) | `paper/paper.pdf` | `quarto render paper.qmd` |
| LaTeX source files (zip) | `paper/jcgs/submission/latex-source.zip` | `bash package.sh` |
| supplement (PDF) | `paper/supplement.pdf` | `quarto render supplement.qmd` |
| code and summary files (zip) | `paper/jcgs/submission/fof-inf-code.zip` | `bash package.sh` |

`package.sh` collects all five items in `paper/jcgs/submission/` (not tracked). The code archive is
`git archive` of the current commit, so commit first. `build.sh` renders the paper in the journal's
review layout (12 pt, double-spaced, 1 inch margins) to `paper-jcgs.pdf`; it is not part of the
submission as planned, which keeps the single-spaced layout.

## Before submitting

- Replace `TODO-EMAIL` and `TODO-ORCID` in `paper.qmd` and `TODO-EMAIL` in `cover-letter.qmd`.
- Confirm the funding statement ("No funding was obtained for this work.") against MCML's requirements.
- Check the generative-AI statement against the publisher's current policy on AI tools.
- Decide whether the two non-public datasets need an ethics or data-owner statement.
- In the portal: single-anonymous review; CRediT roles; keywords as in the manuscript.
