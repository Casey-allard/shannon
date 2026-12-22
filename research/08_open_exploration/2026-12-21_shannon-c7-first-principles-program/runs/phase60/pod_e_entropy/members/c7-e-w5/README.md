# c7-e-w5 — Phase 60: audit of available w1/w4 general rank4 n12 searches; no candidate below D141 record .569253308209; w2 pending

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-239`. **Harness PASS 3/3** (`outputs/ptc_phase60_report.json/.txt`) at audit snapshot.

## Independent evaluator / known D141 record
Own exact n12 rank4 evaluator: RREF mod7, **brute hitting over all 2400 nonzero codewords** (`bad`=words with no coordinate ±3), D = K⊥∩{0,±1}¹² enumerated 3¹²=531441, exact scalar φ trie n12.
- Known D141 record rows `[[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,6,2,2,1,2,4,0,3,6]]`: **rank4, pivots [0,1,2,5], hitting bad0/2400, D=141**, Z3.241831803465, Ea3.812281431596, target2.244909977707, **R2=.341589235681169**, **Rφ=.569253308209123**, RJ=.268343230513133, Rfull=.−.0473018493392723. Matches record.

## Available candidates audit — no new best
- **w1 `n12_evolution.json` (snapshot still running; gen46, exact_evals736, attempts~?, repairs/repair_success evolving):** best K = RREF rowspace of D141 record; reported Rφ `.5692533082091185`, R2 `.34158923568116`, D141. Independent recompute: rank4, bad0/2400, D141, Rφ `.569253308209123` (diff `4.44e−15`), R2 `.341589235681169` (diff `5.33e−15`), RJ `.268343230513133`, Rfull `−.0473018493392723`. No improvement; top15 all same baseline Rφ/R2/D141 (order/basis equivalents). w1 is incomplete/running at audit time — no new candidate; stochastic not proof.
- **w4 `evo_n12.json` complete:** generations80, population28, proposed5202, rankfail255, hitfail3010, evaluated1559, cache_hits381, elapsed30.45s. Best_evo=best_final K (RREF):
  `[[1,0,0,3,1,5,0,1,0,0,1,1],[0,1,0,5,4,6,0,6,0,1,5,4],[0,0,1,1,5,4,2,4,0,3,5,3],[0,0,0,0,0,0,0,0,1,0,2,3]]`.
  Independent: **rank4, bad0/2400, D141**, R2 `.341589235681170`, **Rφ `.569253308209124`**, Rfull `−.047301849339271`; RJ `.267450070232530` differs from record RJ due order-dependent sequential terms (same D/R2/Rφ/Rfull). **w4 reported grid Rφ `.569258290646327` is +4.98e−6 above exact** (φ-grid artifact; R2 matches). No new subspace/candidate below record.
- **w4 seeds:** D141 record independent exact baseline above; D171 witness K independent rank4,bad0,D171,R2 `−.091654324888154`, Rφ `.631184166760452` (reported `.631184137586` differs 2.9e−8 grid); D149 witness independent rank4,bad0,D149,R2 `−.012314902274761`, Rφ `.658238108060680` (reported `.658238081028` differs 2.7e−8 grid). Both negative-R2 witnesses remain positive Rφ (no Rφ≤0).
- **w2:** output JSON **absent** at audit snapshot; no candidate available to audit; pending.
- **w3:** theory output exists (`01_search_theory.json`: pivot_sets/edges/gaussian_binomial/hitting/moves); no numerical candidate claim; not relied on for candidate validation.

**Conclusion (available):** No candidate beats n12 D141 Rφ `.569253308209`; no Rφ≤0; R2-negative witnesses positive Rφ. w4 grid Rφ error flagged; w1/w4 stochastic searches are finite/incomplete samples, cannot prove global minimality. No all-n proof; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase60_harness.py`.
