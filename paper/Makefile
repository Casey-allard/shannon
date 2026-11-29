PYTHON := /home/callard/shannon/.venv/bin/python -B
TECTONIC := /mnt/nvme2tb/tectonic_tools/tectonic
PDFLATEX := pdflatex -interaction=nonstopmode -halt-on-error
BIBTEX := bibtex

.PHONY: all pdf verify tar clean

all: verify pdf

pdf: main.tex refs.bib
	@if [ -x "$(TECTONIC)" ]; then \
		XDG_CACHE_HOME=/mnt/nvme2tb/tectonic_tools/cache "$(TECTONIC)" -X compile main.tex; \
	else \
		$(PDFLATEX) main.tex && $(BIBTEX) main && $(PDFLATEX) main.tex && $(PDFLATEX) main.tex; \
	fi

verify:
	OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 $(PYTHON) verify_paper.py

tar: verify
	tar --sort=name --mtime='UTC 2026-11-29' --owner=0 --group=0 --numeric-owner -czf arxiv_source.tar.gz main.tex refs.bib Makefile ARXIV_README.md

clean:
	rm -f main.aux main.bbl main.blg main.log main.out main.toc main.pdf arxiv_source.tar.gz
