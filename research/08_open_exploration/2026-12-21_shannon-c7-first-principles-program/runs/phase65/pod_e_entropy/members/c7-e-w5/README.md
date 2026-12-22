# c7-e-w5 — Phase 65 independent PTC audit: K15_0 = D153 ⊕ line PASS; w1 best candidates = baseline-equivalent, no genuine new record; w2 search outputs missing

**Member:** `c7-e-w5` (Pod E), Phase 65, task-254, timeline `tree-6be26c8968d658d3`.
**Final status: PASS** — 25/25 baseline checks (independent harness) and 21/21 final aggregate checks (`outputs/ptc_phase65_report.json/.txt`).

## Method (written from scratch; no prior pod code imported)
`scripts/audit_lib.py`: F7 RREF/rank; hitting by enumerating all 7^5 words of rowspace(K) and testing for a coordinate in {3,4}; D = K^perp ∩ {-1,0,1}^15 built two ways — meet-in-the-middle split 7+8 and direct brute enumeration of all 3^15 = 14,348,907 box vectors; sequential prefix-trie statistics with p(d) ∝ u1^wt(d), u1=1/(2cos(π/7)); φ(C) computed as the exact two-valued-extremizer minimum over m≤7 atoms. Natural logs.

## Baseline K15_0 = D153 ⊕ line — verified (outputs/ptc_phase65_baseline_audit.json)
- **rank 5**, RREF pivots `[0,1,2,3,12]`; rows as given in PHASE65_BRIEF (D153 newest rows padded, row5 `(0^12,1,2,3)`).
- **hitting**: every one of the **16,806** nonzero codewords of rowspace(K) contains a coordinate in {3,4}; bad_nonzero = **0** (zero word excluded; bad_including_zero=1; total 16,807).
- **D = 459**; MITM and direct 3^15 enumeration agree (`D_methods_agree=true`, identical sets); structure check `D = D153 × Dline` exact (153×3=459).
- **R_phi = 0.7115789432432762** (brief range .7115789432432664–.7115789432432695; Δ to lower endpoint 9.8e-15, pure float/summation order).
- **R2 = 0.4153175780676253**; R_J = 0.3330457785412877; R_full = −0.0631534692015490; H−L = 1.4701731768522612 = ln Z (Z=4.349988393135243, Ea=4.793284846562088, target=2.8225862049045234, C_full=0.06332768170534317).
- Factor checks exact: D153 factor rank4, bad0/2400, D153, Rφ .5590882802896164, R2 .3340663669789716; line factor rank1, bad0/6, D3, Rφ .1524906629536505, R2 .0812512110886530. R_phi/R2 additive along the contiguous block order (≤1e-12); D = D153×Dline.

## w1/w2 outputs audited (snapshot 2026-12-21T23:37:56-05:00)
- **w1 `verify_baseline.json`**: rank5, bad0, D459, Rφ .7115789432432673, R2 .4153175780676190, RJ .3330457785413024, Rfull −.0631534692015490, H−L 1.4701731768522621 — all agree with independent values <1e-9; its phase63 checks all True; φ check pass (4001 pts).
- **w2 `01_verify_baseline.json`**: rank5, bad0, D459, Rφ .7115789432432673, R2 .4153175780676190, RJ .3330457785412726, Rfull −.0631534692015507, H−L 1.4701731768522621, `full_3^15_D_check: true` — all agree <1e-9. **No w2 search/candidate JSON existed at snapshot** (w2 outputs only baseline verification; scripts `03_components.py`, `fast_eval.py`, `fast_hit.py` in progress). **w2 candidate audit missing — noted, not a failure of baseline.**
- **w1 `explore_landscape.json`**: stored best single-edit K = (row1,col2,new4), Rφ independent .7115789432432749 (claimed .7115789432432651, Δ −9.8e-15), D459, R2 .4153175780676244; best column shear independent same value, D459; both rank5/hitting bad0, `below_baseline=0`. **All 105 baseline coordinate swaps independently recomputed**: min Rφ .7115789432432753 (claimed min .7115789432432664, best swap [2,8]; same value within float noise), below-baseline count 0. Order SA best = identity order, improved=false. Random subspaces 0/200 hitting.
- **w1 `probe_mutations.json`**: 13 mutation families; each reported `best` K independently audited — all rank5/hitting bad0; D values 459,571,601,623,609,587,605,579,579,661 etc. Overall independent minimum Rφ **.7115789432432749** (= baseline within 1.3e-15); all reported `below_baseline_1e-10/1e-9` counts are 0.
- **Candidate matrices across all w1/w2 JSON**: 60 occurrences → **34 distinct rowspaces**; 33 are rank5 + hitting bad0 (the one non-hitting matrix, bad=32/D435, is w1's deliberate evaluator mutant); **300 numeric claim comparisons, 0 disagreements** (`bad_claims=[]`).
- **Best independent candidate: Rφ = 0.7115789432432749, R2 = 0.4153175780676244, D = 459** — equal to baseline within 1.3e-14 and **above** the `0.711578943243` threshold (Δ +2.75e-13). `genuine_new_record = false`; no candidate below baseline − 1e-12.

## Verdict
**PASS.** Baseline rank5 / hitting bad0 over 16,806 nonzero words / D459 / Rφ / R2 / RJ / Rfull / H−L all independently confirmed. w1 output claims all consistent; w2 baseline verification consistent. No genuine improvement (Rφ below .711578943243) and no Rφ≤0 candidate among available outputs. w2 search/candidate outputs not available at finalize time. Stochastic searches do not constitute a global optimum or a Θ(C7) claim; EOH out of scope.

## Reproduce
```
cd scripts
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -u -B -W error 01_baseline_audit.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -u -B -W error 02_candidate_audit.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -u -B -W error 03_final_report.py
```
Outputs: `outputs/ptc_phase65_baseline_audit.json`, `outputs/ptc_phase65_candidates_audit.json`, `outputs/ptc_phase65_report.json`, `outputs/ptc_phase65_report.txt` (+ logs).
