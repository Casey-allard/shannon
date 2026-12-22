# c7-e-w5 — Phase 40: independent Pod S G verification; local searches lower general G but remain far above n9/n21 minima

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-188`. **Harness PASS 2/2** (`outputs/ptc_phase40_report.json/.txt`).

## Independent verification of Pod S general G=[I7|C14]
G from `runs/phase39/pod_s_spectral/lead/outputs/w1_new_G.json`: rank **7**, pivots 0..6; full hitting check over all **823542** nonzero coefficient vectors: **bad=0**. Independent MITM10+11 D enumeration → **D=9533**; D-trie:
- `E[a]=8.334282935661`, `C_full=.018688330382717`, `target=4.907747566648`
- **R2=1.082317860028780**, **R_phi=1.594580738672727**, **R_J=.786685063193962**, **R_full=−.927891573025337**; `m=θ^−21` error <1e−11.
All Pod V values reproduced to <1e−9; timings hit~0.9s, MITM~0.9s, trie~0.5s.

## Audit
- **w2 `01_n21_local_search.json`:** 12 planes; coverage 196 single-entry edits (94 hitting,8 evaluated), 2 column permutations, 40 generator attempts (1 hitting eval). **Best `colperm_0` independently verified: hitting bad=0, D=9533, R2=.917220074911468, R_phi=1.564869568628519, R_J=.644405568027, R_full=−.927891573025**; matches w2 `.917220074911/.1.564869568628`. Improves original G R2 1.08232/Rφ1.59458 but still far above n21 direct minima `.050201623218/1.011856245252` and n9 `.006290758767/.429682791149`; `any_R2_le_0=False`, `any_Rphi_le_0=False`, `below_n9_R2=False`, `below_n9_Rphi=False`; D range9277–9567; limited search.
- **w4 `G_search.json`:** 9 trials,3 hitting hits,4 evaluated; systematic C14 edits only, no permutations/shears. `G_original` best R2 1.0823178600285; `edit_t9` best Rphi 1.584913430889 (D9237); independently re-evaluated edit_t9: **D=9237,R2=1.099140879977,Rphi=1.584913372057,RJ=.804321846588**, R2 matches; **FLAG w4 R_J=0.0 for all rows is wrong/missing** (true original RJ .786685; edit_t9 .804322); w4 Rphi values differ from independent by ~4–6e−8 (phi tolerance); `negative_R2=[]`,`negative_Rphi=[]`,`below_n9_R2=[]`,`below_n9_Rphi=[]`; no R2/Rφ drop below n21/n9.
- **w3 `01_systematic_theory.json`:** rank7, systematic, `C_nonzero=49`, free entries98, bad systematic universe **78124=5^7−1**, systematic auto-covered745418, total823542, uncovered_bad0; per-bad-vector coverage count hist **1:1678,2:7528,3:15696,4:19488,5:16700,6:10030,7:4658,8:1662,9:542,10:124,11:16,12:2** (min1,max12,mean4.322282525216322) independently recomputed exactly; per-column bad coverage matches; theory systematic reduction correct; no overclaim.
- **w1 `trie21.json`:** n21 direct-sum baselines verified (n12best+n9best R2 .050201623218 etc; n9/n12/n15/n18), no general-G local-search candidate output; no w1 best claim.
- **No drop/negative/counterexample:** w2 best .917220 still > n21 direct .050201623; w4 best R2 original1.082318, Rphi1.584913 > n21 direct1.011856; no R2/Rφ≤0 or below n9; coverage small (12 w2 planes,4 w4 evals); no global/all-n proof; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase40_harness.py`.
