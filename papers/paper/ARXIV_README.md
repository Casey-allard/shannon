# arXiv Source Package (`paper/`)

This directory contains the publication-ready LaTeX source bundle for the paper:

> **Pure-Kernel Certified Lower Bounds, Finite-Power Records, and Universal Obstructions for the Shannon Capacity of $C_7$**

## Files Included

- `main.tex` — Full arXiv LaTeX manuscript (uses standard LaTeX packages only: `amsmath`, `amssymb`, `amsthm`, `mathtools`, `booktabs`, `array`, `longtable`, `enumitem`, `microtype`, `xcolor`, `geometry`, `hyperref`).
- `main.pdf` — Compiled publication PDF built cleanly from `main.tex` + `refs.bib` using `Tectonic 0.17.0` (with TeX package cache stored off-root on `/mnt/nvme2tb/`).
- `refs.bib` — Complete BibTeX bibliography.
- `Makefile` — Build (`make pdf` using `tectonic` or `pdflatex`), static/Lean-cross-reference verification (`make verify`), and reproducible tarball (`make tar`) targets.
- `verify_paper.py` — Standalone Python verifier checking LaTeX brace/environment/math-delimiter balance, `\ref`/`\eqref`/`\cite` resolution, exact existence of every Lean declaration in `/home/callard/shannon/ShannonC7/*.lean`, and exact numeric agreement between `main.tex` and the Lean formalization.
- `arxiv_source.tar.gz` — Reproducible arXiv upload tarball (`main.tex`, `refs.bib`, `Makefile`, `ARXIV_README.md`).

## Compilation Notes

Build locally via `make pdf` (which automatically uses standalone `tectonic` if available on `/mnt/nvme2tb/tectonic_tools/tectonic`, or standard `pdflatex` + `bibtex` on any TeXLive 2022+ environment or arXiv AutoTeX):

```bash
pdflatex main.tex
bibtex main
pdflatex main.tex
pdflatex main.tex
```

For arXiv source upload, `arxiv_source.tar.gz` (or `main.tex` + `refs.bib`, plus generated `main.bbl` if compiling without BibTeX) can be uploaded directly.

## Verification

Run the static LaTeX, bibliography, Lean symbol cross-reference, and numeric consistency verifier:

```bash
cd /home/callard/shannon/paper
/home/callard/shannon/.venv/bin/python -B verify_paper.py
```
