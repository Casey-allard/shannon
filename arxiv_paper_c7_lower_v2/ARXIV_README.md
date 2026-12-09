# arXiv Submission Package — Version 2 (`arxiv_paper_c7_lower_v2/`)

Manuscript: **Pure-Kernel Lean-Verified Lower Bounds on the Shannon Capacity of $C_7$ and Its Complement (Version 2)**
Author: **L. Charles Allard** (`casey.allard@r4labs.org`)

## Summary of Version 2 Improvements Over Version 1 (`arxiv_paper_c7_lower/`)

- **$\Theta(C_7)$ Lower Bound (`d = 340`):** Upgraded from `3.258839180620259` ($d = 330$) to **`3.258840066218353`** (`3258840066218353 / 10^15`, $175$-digit witness `m340Card_w26`, sharp to 15 decimal digits) via a compressed $4$-state signature monoid over iterated $\mathrm{s2a}$ chains with zero new lookup tables.
- **$\Theta(\overline{C_7})$ Lower Bound (`d = 6144`):** Upgraded from `2.036699207167477` ($d = 140$) to **`2.056599295491104`** (`2056599295491104 / 10^15`, $1{,}924$-digit witness `champCard6144`, closing `27.18%` of the remaining gap above v1) via a self-complementary $C_5$-quadratic lift (`320` vertices in $\overline{C_7}^{\boxtimes 8}$) and the unified $(\Sigma_7, \perp)$-realization calculus, together with a pure-kernel proof of $\Theta_{\mathrm{lin}}(\overline{C_7}) = 7^{1/3} < \Theta(\overline{C_7})$.
- **Finite-Power & Catalytic Records ($d \le 20$):** Upgraded pure-kernel bounds for $d = 8$ (`12,143`), $d = 9$ (`39,684`), $d = 18$ (`1,643,048,719`), $d = 19$ (`5,359,696,580`), $d = 20$ (`18,184,849,857`), $C_7^{\boxtimes 3} \boxtimes C_5$ (`74`), $C_5 \boxtimes C_7^{\boxtimes 4}$ (`236`), and $(\overline{C_7})^{\boxtimes 2..10}$ (up to `1,280`).

## Contents

- `main.tex` — Publication LaTeX manuscript using standard packages only.
- `main.bbl` — Pre-generated bibliography (`bibtex` output) for arXiv AutoTeX compatibility.
- `refs.bib` — BibTeX bibliography.
- `main.pdf` — Compiled PDF built from `main.tex` + `refs.bib`.
- `verify_paper.py` — Static LaTeX, jargon, reference, Lean-declaration, and arbitrary-precision numeric verifier.
- `Makefile` — Build (`make pdf`), verification (`make verify`), and tarball (`make tar`) targets.
- `arxiv_source.tar.gz` — Minimal arXiv upload archive containing `main.tex`, `main.bbl`, and `refs.bib`.

## Compilation & Verification

```bash
cd arxiv_paper_c7_lower_v2
make verify
make pdf
```

Or using standard `pdflatex` + `bibtex`:

```bash
pdflatex main.tex && bibtex main && pdflatex main.tex && pdflatex main.tex
```
