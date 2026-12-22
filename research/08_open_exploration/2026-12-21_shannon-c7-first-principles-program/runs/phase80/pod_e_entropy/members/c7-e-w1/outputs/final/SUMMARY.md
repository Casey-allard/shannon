# Phase80 Pod E w1 — final concise summary

Generated 2026-12-22 03:36:03; **no strict improvement** over D7721 baseline; **no R_phi ≤ 0**; corridor unchanged.

## Baseline / best exact rows

- **Baseline D7721**: rank7, pivots [0,1,2,3,4,7,11], hit_bad 0/823542, D=7721; float R_phi=0.9468978101681209, R2=0.6035790071966929, R_J=0.4161688672918826, R_full=-0.46817531913866617; Decimal80 R_phi=0.9468978101681192084840799038566473868923996867782800273216202237524624, R2=0.6035790071966915026059550303387601813681540874876171683895709524225976. Validation **31/31 PASS**; independent zero-shared crosscheck **9/9 PASS**.
- **Noise-level exact ties**: 4 distinct K within 1e-8 of best archived float, all checked with zero-shared Decimal110 trie: n_strictly_below=0, all_equal_within_1e-80=True, delta R_phi range [-2E-109, 2E-109], delta R2 range [-3E-109, 0E-109].
- **Order-mix state bests**: 27 states, 27 feasible reconstructed K; exact strictly-below-baseline=0.
- **Representative noise-level tie**: rank7, pivots [0, 1, 2, 3, 4, 7, 11], D=7721, hit_bad 0/823542, validation **31/31 PASS**, independent crosscheck **9/9 PASS**.
- **Next best distinct objective**: R_phi=0.9497163868949281 (D=7569, delta +0.002818576727 vs baseline), then 0.9512211882 (D7609), 0.9513058275 (D7609), 0.9513058275 (D7609), 0.9520804349 (D7537), 0.9525336422 (D7561).

## Search counts (wave1 only, 300 s wall, 12 worker launches; wave2 not launched per FINALIZE NOW)

- Order evals: **289117** = pure order workers 284686 + structural order polish 4431 + colfull polish 0.
- Structural: 5204 anneal/column-SA proposals (2599 feasible exact, 2566 rejected), 3497 phase80 single-column replacement candidates (3497 feasible).
- Wide order super-neighbourhood: 23367 neighbours audited, 0 improving.
- Column replacement coverage incl. Phase78: total tested 9128, complete columns [0, 2, 4, 7, 8, 9, 10, 12, 13, 15, 18, 20] (5948 feasible candidates).
- Archive: 6096 queue records, 6040 unique K across states/queues/histories; 12 state files.
- Fresh seeds: 801001-801012 executed (wave1); gauge check seeds 801901-801908/801950-801952 executed; 802001-802012 planned for wave2 but not launched (all distinct from Phase77/78).
- Gauge orbit check: all_pass=True, all_covariant=True, all_hit_bad0=True, max_stat_diff=4.440892098500626e-15.

## Files

- `README.md`; `submission.json`; `scripts/`; `outputs/final/{COUNT_SUMMARY.json,BEST_ROWS.json,FINAL_REPORT.json,baseline_validation.json,baseline_independent_crosscheck.json,exact_top_final.json,order_state_exact.json,SUMMARY.md}`.

Finite stochastic/neighbourhood search only; no global optimality or Θ(C7) claim.
