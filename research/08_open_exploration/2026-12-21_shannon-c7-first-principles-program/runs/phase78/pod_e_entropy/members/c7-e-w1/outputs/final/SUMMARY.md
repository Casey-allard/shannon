# Phase78 Pod E w1 — final concise summary

Generated 2026-12-22 03:08:13; **no strict improvement** over D7721 baseline; **no R_phi ≤ 0**; corridor unchanged.

## Baseline / best exact rows

- **Baseline D7721**: rank7, pivots [0,1,2,3,4,7,11], hit_bad 0/823542, D=7721; float R_phi=0.9468978101681209, R2=0.6035790071966929, R_J=0.4161688672918826, R_full=-0.46817531913866617; exact Decimal80 R_phi=0.9468978101681192084840799038566473868923996867782800273216202237524624, R2=0.6035790071966915026059550303387601813681540874876171683895709524225976. Validation **31/31 PASS**.
- **Noise-level exact ties**: 26 distinct K within 1e-14 float all equal baseline to <1e-80 at Decimal100 (0 lower). A representative non-sign-gauge exact statistical twin (rank7, pivots [0,1,2,3,4,7,11], D=7721, hit 0/823542) validates **31/31 PASS** and independent crosscheck **9/9 PASS**; its float .9468978101681191 vs baseline .9468978101681209 is summation noise, exact Decimal80 identical.
- **Next best distinct objective**: R_phi=0.9500975489620229 (D=7577, +0.003199738793902 vs baseline), then 0.9500975490 (D7577), 0.9513058275 (D7609), 0.9513105898 (D7609), 0.9513105898 (D7609), 0.9515559319 (D7015).

## Search counts (two waves, 480 s wall, 19 worker launches)

- Order evals: **264000** total = pure order workers 234082 (evolution 49,385; SA 46,855; LAHC 43,879; ILS 45,896; wide-audit+ILS 48,067) + structural order polish 29918.
- Structural: 4136 anneal/column SA proposals (2036 feasible exact, 2077 rejected), 5631 exhaustive column-replacement candidates (5631 feasible), 987 single-entry+shear sweep proposals (464 feasible, 523 infeasible); total proposals **10754**, feasible exact evals **8131**.
- Single-entry sweep: complete 882/882 proposals (406 feasible). Column shear: partial 105/2520.
- Wide order super-neighbourhood audit (D7721): 23,367 neighbours (210 swap, 420 insertion, 190 reversal, 1,932 block, 2,660 3-cycle, 17,955 double transposition), **0 improving**.
- Exhaustive single-column replacement coverage: complete columns [0, 2, 4, 7, 8, 9, 10, 12, 13, 15, 20] (5263 feasible candidates all tested), partial col18 368/685; total 5631 tested, 0 strict improving.
- Archive: 8,131 exact queue records, 7,762 unique K across states/queues/histories; all checkpointed under `outputs/states/`, `outputs/queue/`, `outputs/history/`.

## Files

- `README.md`; `submission.json`; `scripts/`; `outputs/final/{COUNT_SUMMARY.json,BEST_ROWS.json,FINAL_REPORT.json,baseline_validation.json,twin_validation.json,twin_independent_crosscheck.json,exact_top_final.json}`.

Finite stochastic/neighbourhood search only; no global optimality or Θ(C7) claim.
