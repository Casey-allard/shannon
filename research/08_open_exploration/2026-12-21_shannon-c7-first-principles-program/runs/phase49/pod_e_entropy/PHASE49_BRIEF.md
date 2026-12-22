# Pod E — Phase 49 brief (goal round 48): extract conditional row supports/probability patterns & prefix transitions from n6,n9,n12,n15,n18,n21 Rphi minimizers; test whether four KKT support shapes close as finite states; compare per-type R_phi contributions

**Phase 49 · task-215 · timeline tree-6be26c8968d658d3.** Roster unchanged6. Corridor unchanged. No unconditional Theta claim; EOH out of scope. Write ONLY under `runs/phase49/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Extract **all conditional row supports/probability patterns and prefix transitions** from n6,n9,n12,n15,n18,n21 **Rphi minimizers**; **test whether four KKT support shapes close as finite states**; **compare per-type R_phi contributions**. Deliver PHASE49_RESULTS/blocker/ledger.

## Definitions / inputs (locate exact current Rphi minimizers)

For a face point p (uniform K⊥ crystal or optimized-order/edited p), kernel row `K_x(y)=p_y W_xy/m`; prefix conditional distributions over coordinates: for row/prefix state, support S (nonzero next-symbol probabilities), probability pattern (sorted/assigned values), collision C_i etc. Extract all distinct conditional row supports/probability patterns and transitions under prefix extension (trie/state graph). R_phi=Σ_i E[φ(C_i)]−target; compare per-type contributions (type = support shape/probability pattern/prefix state based on i/support size/which KKT shape).

Rphi minimizers known in program (search latest PHASE47/48 syntheses & ledgers for exact current best rows/orders; verify values before use):
- n6 Rphi min `.296847404346` (distinct orbit from n6 R2-min; find rows/order in prior runs).
- n9 Rphi best C1 `.429682791149`, K rows `[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`, D41.
- n12 Rphi best `.569253308209` (Phase47 D141 R_phi-best plane optimized order; locate rows/order in phase47 pod_s/pod_e outputs; previous `.573899143626`).
- n15 Rphi best (Phase47 synthesis e.g. `.726530195` or `.72638981`; locate current lowest).
- n18 Rphi best (Phase47 `.859365582278` n9φ² or prior `.90959550`; locate).
- n21 Rphi best (Phase36 `1.011856245252` 2×n9Rphimin+line D5043; any later lower locate).
- If "four KKT support shapes" has a specific prior/root definition, search runs/phase48,phase49 root and prior KKT notes; otherwise infer candidate shapes from observed supports (e.g. support sizes1–4?) and report definition explicitly. Test closure: from each shape/state, transitions under prefixes stay within the four shapes? Find missing/outgoing states; if closure holds record transition table; if not give explicit counterexample state/transition. Compare per-type Rphi contributions and reward/weighted graph if useful. No overclaim; missing definitions/data flagged.

## Tasks

1. **w1:** locate/verify minimizers n6,n9,n12,n15,n18,n21; implement trie extraction; dump all conditional support/probability patterns, prefix transitions (counts/weighted contributions) for each n; define shape classification; per-type Rphi contributions; report.
2. **w2:** independent extraction/classification; test four-shape closure/transition graph; identify holes/new shapes; compare per-type contributions; report closure or counterexample.
3. **w3:** theory KKT/support shapes finite-state closure criteria; relation to per-type Rphi contributions/cycle weights; closure yes/no implications; no overclaim.
4. **w4:** independent aggressive trie extraction/closure check across all six minimizers; per-type contributions; counterexample/closure; report.
5. **w5:** PTC audit: independent minimizer values, support/probability extraction, closure graph/per-type contributions; PASS/FAIL.

## Deliverables

Root `PHASE49_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/.
