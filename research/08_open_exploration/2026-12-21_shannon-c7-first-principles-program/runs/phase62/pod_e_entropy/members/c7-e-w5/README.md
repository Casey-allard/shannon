# c7-e-w5 — Phase 62: newest D153 baseline .5590882802896 independently verified; w4 alternate row space exactly tied; no lower candidate available; w2 absent/w1 running snapshot

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-245`. **Harness PASS 2/2** (`outputs/ptc_phase62_report.json/.txt`) at snapshot.

## Newest D153 baseline verified (own exact evaluator)
Newest K rows:
`[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]`.
Independent exact recompute: **rank4, pivots[0,1,2,3], hitting bad0/2400, D=153**, Z3.241831803464918, Ea4.029036883450888, target2.372549157898807, Cfull.107728136768389; **R2=.334066366978971**, **Rφ=.5590882802896195**, RJ=.25179456745263584, Rfull=−.14440468029020392. Matches w3/w1/w4; positive and above n9 `.429682791149`; no Rφ≤0/negative R2. New D153 row space weight histogram differs old D153; D/Z same.

## Available candidate audit — no lower candidate
- **w3 `01_verify_newD153.json`:** baseline exactly matches independent; weight_hist recorded (new row space differs phase60); edits total288, **rank_drops0, hitting_failures165, feasible123**; no new candidate claim; theory only.
- **w4 `deep_search.json` complete (42.06s):** baseline matches; swaps66, edits `{feasible123,rankfail0,hitfail165}` match w3; hill iters0 identity; SA960 trials best identity; evo **59 generations,pop28,proposed3418,rankfail249,hitfail2012,evaluated2229,cache_hits322**. Its grid Rφ is biased +~8.9e−6: base_grid `.559097191660364`, swaps/edits/evo grid min `.559097191660363` vs exact baseline `.5590882802896195`. It reports `best_exact` K with row1 col7=2 (rest baseline), Rφ `.5590882802896151`, R2 `.334066366978965`. Independent exact recompute of that K: **rank4, bad0/2400, D153, Rφ=.5590882802896187, R2=.3340663669789703, RJ=.25179456745263584, Rfull=−.14440468029020392** — **exactly tied with baseline to ~8e−16** (same D/R2/Rφ/RJ/Rfull within floating rounding), not below. w4 found no lower value; grid numbers flagged artifact.
- **w1 `n12_deep_search.json` snapshot status `running`:** 2 chains attempts3500+1560, accepted170+80, hits1048+458; sub_exact1400, sub_proposals5060; best `.5590882802896151` = baseline; order_sa_best identity `.559088280289616` baseline; top20 first baseline K; wall30.63s at snapshot. No lower/new best; incomplete stochastic at capture.
- **w2:** no output files at audit snapshot; pending/no candidate to audit.
- **No lower candidate than `.5590882802896195` available; no Rφ≤0, no new negative R2.**

**Conclusion:** newest D153 record independently verified; w4 alternate row space is an exact tie, not improvement; w1 snapshot and w4 explored neighborhoods/evolution with no lower candidate; w2 pending. Search is finite stochastic/local, not a global n12 optimum proof; no all-n proof; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase62_harness.py`.
