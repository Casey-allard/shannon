# p90-w1 submission (c7-e-w1) — Phase 90

**Verdict: NO candidate strictly below n9 R_phi baseline `.41896528721671097840497...`; NO
R_phi≤0; baseline-only best. NEW structural finding: 345 distinct exact-tie RREFs (49 old +
296 new via optimal coordinate order); all 296 new ties have exact-tie exhaustive local
neighborhoods with 0 lower. n30/n48/n51 unchanged.**

- **Baseline PASS**: `K_ORDER`, rank3, piv[0,2,4], hitting bad 0/342 (mask+brute+own9), D47,
  hist{0:1,3:2,4:2,5:4,6:10,7:18,8:10}; Decimal80/160/200 converged; R_phi
  `.418965287216710978404973951786552010057955954587119094621847036944813251045241393729518323535792169556815964342266626769591495350733069489255808788898049106552344504466129749071720`;
  R2 `.14275656579235101056...`>0, R_J `.08720945371309407824...`>0, R_full
  `-.12452324283567854874...`; exact all-9! order DP identity optimum, 120 optimal orders.
- **8 full-budget deep workers** (fresh seeds 907101, 907202, 907303, 907404, 907505, 907606,
  907707, 907808; tags wA_gs gauge_sa, wB_wi wide_ils, wC_be beam_evo, wD_cs col_sa, wE_pi
  polish_ils, wF_oi order_ils, wG_cs2 col_sa, wH_dm new deep_mix): every one complete at
  **430 s**; total **1,578,005 proposals, 1,156,770 exact feasible rank-3 hitting evals,
  77,839 hitting rejections, 343,396 cache hits, 0 rank failures, 14,923 accepted moves,
  309 chains**, D∈{27,33,35,37,39,41,43,45,47,49,51,53,55}; all bests = baseline D47; 0 strict
  improvements.
- **Exhaustive local K_ORDER**: single-col 3,087→286; two-col exhaustive 70,640 hitting/feasible
  (68,560 distinct RREF keys); single-entry 162→46; two-entry 12,636→1,045 hitting/1,007
  feasible; shears 432→130; scalings 45→9; swaps 36; row-gauge 54 identical; sign flips 512;
  sparse row adds 58,482→7,446; replaces 58,482→432; constructive 3-col/4-col (fresh seeds
  907001/907002) 25,000+25,000 evals; deeper constructive k=3..8 seeds 907011..907016:
  14,619 / 10,413 / 7,932 / 8,447 / 5,637 / 4,722 evals. **All 0 below.**
- **NEW order-tie plateau**: order-DP scan of all 1,068 Phase-89 w5 RREFs → 167 exact ties
  after optimal ordering (118 new RREFs beyond 49 known identity ties; all D47; max
  |Decimal160 delta| 2.53e-168); 0 strictly lower. Example: source RREF 68eea2ca1a1400e6
  (identity R_phi .44082541601271275) with optimal order [0,7,2,4,1,3,5,6,8] → canonical
  RREF **Ko=[[1,4,0,2,0,4,3,4,6],[0,0,1,0,0,3,6,0,2],[0,0,0,0,1,5,2,4,3]]**, piv[0,2,4],
  hitting 0/342, D47, exact baseline R_phi/R2/R_J, all validator checks PASS,
  `06_validate_newtie_Ko.json`.
- **Archive order-DP scan**: 1,052 Phase-90 worker archive RREFs → 197 exact ties after
  ordering (181 not in Phase-89 inventory), 0 strictly lower. Union: **345 distinct exact-tie
  RREFs = 49 old + 296 new**.
- **Exhaustive neighborhoods around all 345 ties** (single-col + single-entry + two-entry):
  99,360 + 15,923 + 513,954 evals, **0 below**; top-70 Phase-90 archive polish:
  21,746 + 3,477 + 117,434 evals, **0 below**.
- **Propagation**: not triggered; n30/n48/n51 unchanged (exact ties yield identical additive
  R_phi, no strict gain). No global proof; corridor unchanged; EOH out of scope.
- **Deliverables**: `README.md`, `submission.json`, `submission.md`, `scripts/` (20 scripts),
  `outputs/` (76 files incl. `04_summary.json`, full logs/JSONs).
