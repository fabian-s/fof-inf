# JCGS submission (JCGS-26-1319)

Files for the submission to the *Journal of Computational and Graphical Statistics*. Layout as agreed with
the editorial office on 2026-12-11: 12 pt, 1 inch margins, line spacing 1.45; appendices A to C are a
separate supplementary file (`paper/appendices.qmd`, which includes `paper/app/*.qmd`).

| item | file | built by |
|---|---|---|
| cover letter | `paper/jcgs/cover-letter.pdf` | `quarto render cover-letter.qmd` |
| manuscript (PDF) | `paper/paper.pdf` | `quarto render paper.qmd` |
| appendices A to C (PDF) | `paper/appendices.pdf` | `quarto render appendices.qmd` |
| supplement S1 to S7 (PDF) | `paper/supplement.pdf` | `quarto render supplement.qmd` |
| anonymous versions of the three PDFs | `paper/jcgs/*-anonymous.pdf` | `bash build-anon.sh` |
| LaTeX source files (zip) | `paper/jcgs/submission/latex_source.zip` | `bash package.sh` |
| code and summary files (zip) | `paper/jcgs/submission/fof_inf_code.zip` | `bash package.sh` |

`build-anon.sh` removes the author block, links to the repository and the Zenodo deposit, acknowledgments
and funding, and rewords two first-person references to the software; self-citations stay in the third person.
The code archive and the LaTeX source are not anonymized (README, license and paths name the author).

`package.sh` collects all items, renamed to letters, digits and underscores only (the portal rejects other
characters), in `paper/jcgs/submission/` (not tracked). The code archive is `git archive` of the current
commit, so commit first. New PDFs go to the editorial office by email (jcgs.office), not through the portal.

## Before submitting

- Confirm that 01IS18036A is still MCML's current grant number (taken from an older manuscript).
- Check the generative-AI statement against the publisher's current policy on AI tools.
- Decide whether the two non-public datasets need an ethics or data-owner statement.
- In the portal: choose the review mode (the arXiv preprint identifies the author either way); CRediT roles; keywords as in the manuscript.
