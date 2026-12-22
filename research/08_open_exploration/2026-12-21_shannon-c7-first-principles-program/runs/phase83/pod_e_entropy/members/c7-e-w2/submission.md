# Phase 83 Pod E — member c7-e-w2 (independent deep fresh n27 structural search)

**Generated:** 2026-12-22 04:30:21. **Verdict:** NO strict improvement below the exact K27 D84931 baseline `R_phi = 1.2437452145094772…` and NO `R_phi ≤ 0` in our audited outputs; baseline verified exact; corridor unchanged.

## Task

Independent deep FRESH random-gauge structural / column-replacement / shear / row-mixing / multi-column-kick search on the CURRENT n27 = n21 D7721 ⊕ n6best (rank9, D84931, pivots [0,1,2,3,4,7,11,21,22], hitting bad0/40,353,606). Allow D change freely; maintain rank9 + hitting bad0/40,353,606; seek `R_phi < 1.24374521450947723254…` or `R_phi ≤ 0`; exact-validate any new best (rank9, hitting, D, Rphi/R2 Decimal). Write only under `runs/phase83/pod_e_entropy/members/c7-e-w2/`.

## Baseline verified exact

- K27 built as blockdiag(K21 D7721 (7×21), K6best (2×6)); note the Phase83 brief rows0–6 were printed with only 24 entries (missing 3 trailing zeros); right-padded to 27 columns recovers the canonical RREF. Verified by `01_verify_baseline.py`.

- rank 9, pivots [0, 1, 2, 3, 4, 7, 11, 21, 22], RREF canonical = True; nonzero codewords = 40353606.

- hitting bad = 0 (pivot-reduced exact enumeration of `a ∈ S^9\{0}`, S={0,1,2,5,6}) and 0 (independent full 7^9−1 odometer enumeration in C++), both 0.

- D = 84931 signed kernel rows by independent RREF-nonpivot split 13+5 MITM; all rows satisfy `d K^T = 0 mod 7` (True); unique rows 84931; factorization 84931 = 7721×11 (True, D6=11); support+weights equal Phase81 saved `D27_baseline.npy` (True).

- float: `R_phi = 1.2437452145092847` (numpy) = 1.2437452145092847 (C++ order_eval, Kahan), vs brief pin 1.2437452145094772.

- Decimal R_phi = `1.243745214509477232543404229723707019466946209262027716714898409249060606802516878102006967`; matches brief 60-digit prefix for R_phi/R2/R_J/R_full/E_a/target/C_full/Z: {'R_phi': True, 'R2': True, 'R_J': True, 'R_full': True, 'E_a': True, 'target': True}.

- baseline checks: {'rank9': True, 'pivots_expected': True, 'rref_canonical': True, 'hitting_bad0_pivot': True, 'hitting_bad0_full': True, 'D84931': True, 'D_kernel': True, 'D_dedup': True, 'D_matches_phase81': True, 'factorization': True, 'decimal_matches_brief': True}

## Method / implementation

- `n27fast.cpp` → `libn27fast.dylib`: (a) exact hitting bad-word count by pivot-coefficient reduction over S^9 minus 0 and full 7^9−1 enumeration; (b) exact signed kernel D by RREF-nonpivot split 13+5 MITM using a base-7 hash on F7^9 syndromes; (c) exact prefix-trie `order_eval` for R_phi/R2 (phi two-valued extremizer on [1/7,1], Kahan-compensated summation).

- `n27_lib.py`: F7 RREF, C++ wrappers, float stats from D, FastOrder, baseline definitions.

- `n27_search_lib.py`: exhaustive unique-hit constraint sets `E_j` for all 27 columns (nonpivot coefficients in S^9 minus 0; pivot coefficients a_j∈{3,4}, others in S; exact; for baseline `|E_j|` = [22,6,24,4,116,4,4,46,48,180,44,2,202,92,6,94,2,2,48,6,22,6,2,4,2,2,6], matching peer w3 independently) and complete feasible delta structure: `{v∈F7^9 : a·(K_j+v)∈{3,4} ∀a∈E_j}` = union over patterns `y∈Y` of affine cosets (`nviz = |Y|·7^{9-r}`). For baseline: r=[4,2,5,2,7,2,2,5,6,7,5,1,7,6,2,6,1,1,4,2,4,2,1,2,1,1,2], |Y|=[6,2,12,4,4,4,4,2,4,4,8,2,2,4,2,2,2,2,2,2,6,2,2,4,2,2,2], nviz=[100842,1647086,28812,3294172,196,3294172,3294172,4802,1372,196,19208,11529602,98,1372,1647086,686,11529602,11529602,33614,1647086,100842,1647086,11529602,3294172,11529602,11529602,1647086] (columns 4,9,12 are tiny: 196,196,98 → exhaustive; col15 686; col7 4802; col8/13 1372).

