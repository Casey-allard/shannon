# Phase 99 submission — `c7-s-w1`: general rank≥2 A=n21 gain-budget/search; no lower found

**Scope:** Phase 99, Pod S. Write scope only this directory.
**Verdict:** Exact gain-budget: E≥R0−δA+cB, c=0.0558860670, δ=.0005953362599, ratio93.87; any beat of gamma Eff*=R0−δp* requires bad-coset mass B<Bmax=.00499564577779. Arbitrary nonlinear constant map ideal Rmin/21=.0450620225670579 (task .0450610701859 off9.5238e−7); not linear F2. Rank≥2: compute hyperplane search exact B=n24new D22755 and n21 D7721: max zero mass .9090810199735 → max outside .0909189800265 ≫ Bmax (coordinate+wt2 exhaustive+200 random+4×500 SA; annihilator bug fixed). Rank2 pair search objective F=δA−cB target Ftarget+.000313175: n24new best F=−.00491726059(A.2752,B.09092),7156 evals; n21 best F=−.00629440054(A.28149,B.11563),7772 evals; coordinate pairs worse; no rank2 candidate/rate lower; rank≥3 same rank2 quotient bound; if t* not in image A=0. Partial rigorous hyperplane certificate forces weights≤6 zero (spanrank12/14 and11/13) but weight7 robustness fails → certificate incomplete; no rigorous all-β proof; search-only evidence. No new record/Decimal candidate triggered; no Θ overclaim.

## 1. Files

`scripts/{01_rank2_bounds.py,02_hyperplane_certificate.py}`; outputs `{01_rank2_bounds.json,02_hyperplane_certificate.json,certificate.log,summary.json}`; README/submission. No files outside scope; no __pycache__.
