# arXiv Submission Package (`arxiv_paper_c7_lower/`)

Manuscript: **Pure-Kernel Lean-Verified Lower Bounds on the Shannon Capacity of $C_7$ and Its Complement**
Author: **L. Charles Allard** (`casey.allard@r4labs.org`)

## Contents

- `main.tex` — Publication LaTeX manuscript using standard packages only.
- `main.bbl` — Pre-generated bibliography (`bibtex` output) for arXiv AutoTeX compatibility.
- `refs.bib` — BibTeX bibliography.
- `main.pdf` — Compiled PDF built from `main.tex` + `refs.bib`.
- `verify_paper.py` — Static LaTeX, jargon, reference, Lean-declaration, and arbitrary-precision numeric verifier.
- `Makefile` — Build (`make pdf`), verification (`make verify`), and tarball (`make tar`) targets.
- `arxiv_source.tar.gz` — Minimal arXiv upload archive containing `main.tex`, `main.bbl`, and `refs.bib`.

## Compilation

```bash
cd arxiv_paper_c7_lower
make verify
make pdf
```

Or using standard `pdflatex` + `bibtex`:

```bash
pdflatex main.tex && bibtex main && pdflatex main.tex && pdflatex main.tex
```
