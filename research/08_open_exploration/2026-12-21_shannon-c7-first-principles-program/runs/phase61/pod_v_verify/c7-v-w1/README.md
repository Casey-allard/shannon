# c7-v-w1 — Phase-61 independent exact verifier

Worker c7-v-w1 (Pod V, lead c7-pod-v), Phase 61 (goal round 60), shared task-244, tree tree-6be26c8968d658d3. Write scope only runs/phase61/pod_v_verify/c7-v-w1/; phase0–60 read-only. Pinned env as assigned. Baseline docs README_phase60_baseline.md, submission_phase60_baseline.md; phase60 hash baseline outputs/phase60_hashes_baseline.json.

## Answer — CURRENT NEW n12 R_phi record `.5590882802896151`

**Current new n12 rank4 hitting R_phi record `.5590882802896151`** (Pod S w1_anneal_D153 archive best `.5590882802896218`, validate03 `.5590882802896164`), **D153, rank4, RREF pivots [0,1,2,3], hitting bad0/2400**. Own from-scratch exact recompute confirms. It beats Phase60 baseline `.565016543052443` by **`.005928262763`** and the w2 permutation record `.564248133089241` by **`.005159852800`**; still positive and **ABOVE n9 `.429682791149` by `.129405489140`** — not below n9, not R_phi≤0, no counterexample/no Θ proof.

Exact K_rows/order from `runs/phase61/pod_s_spectral/w1_anneal_D153/outputs/02_anneal_state.json` best.K:
```
[[1,0,0,0,2,2,0,0,0,3,0,0],
 [0,1,0,0,0,0,2,5,4,0,0,4],
 [0,0,1,0,0,0,4,0,5,0,0,0],
 [0,0,0,1,0,4,6,5,6,0,2,0]]
```
Own exact: rank4,pivots[0,1,2,3], hitting bad0/2400, **D153, R_phi `.5590882802896151`, R2 `.33406636697896497`, R_J `.2517945674526265`, R_full `−.14440468029020348`, Z3.241831803464918, Ea4.029036883450888, target2.3725491578988067, Cfull.10772813676838934**; EC `[0.541818704187,0.556821182853,0.592125826196,0.550606317717,0.780160964863,0.974934586534,1,0.968896464983,1,1,1,1]`. Archive values `.5590882802896218/.3340663669789743/.2517945674526487/−.14440468029020392` and validate03 `.5590882802896164` match own ~e−14. This is another D153 subspace (validate `matches_D153 false`), not merely an order permutation of Phase60 D153. **New positive n12 R2 low `.334066366979` also below old D141 `.341589` and permutation `.339274`; still positive, not negative.**

w1 anneal state later reached complete=True with the SAME best .5590882802896218 (earlier snapshot incomplete/running: step568,chain21,proposals54001,valid13197,unique12917,107.1s,archive300). Archive candidate is exact and validated; **stochastic search, not exhaustive/global optimality proof**. If archive updates lower, use latest validated.

## Permutation record (superseded but validated)
Permutation `[0,1,2,4,5,9,3,8,11,6,7,10]` of Phase60 D153 gives K rows `[[1,0,0,4,0,0,0,3,1,3,2,0],[0,1,0,2,0,2,0,6,4,3,1,0],[0,0,1,0,2,0,0,0,0,0,2,3],[0,0,0,0,0,0,1,3,0,5,0,0]]`, rank4,pivots[0,1,2,6],hitting bad0/2400,D153. Own R_phi `.564248133089241`, R2 `.3392741907888168`, R_J `.25570378195422583`, R_full `−.14757344989641386`; matches independent w5 analytic `.5642481330892415`; lead T.phi `.5642481330958686` grid-high ~6.6e−12. Below Phase60 baseline `.565016543052443` by `.000768409963`, **now superseded by w1 `.559088280289615`**. Order changes R2/RJ/Rphi; D/Z/Ea/target/Cfull/Rfull invariant.

## Neighborhood / hillclimb / SA audits
- **All66 coordinate swaps** of Phase60 D153: own independent all66 (77s) best R_phi ties baseline `.565016543052443` at pair(3,6); no swap below baseline. E w1:66 exact, wall.55s,best ties baseline,below0; E w5:66,best pair[3,6],below0; Pod S w2:66, best baseline. No new record from single swaps.
- **All288 single-entry edits**: E w1 total288, **rankfail0, hitfail183, feasible105**, unique rowspaces105, wall.71s, below_baseline0; best R_phi ties baseline (e.g. row0 col0 1→6 same rowspace,D153). E w5: rankfail0,hitfail183,feasible105,best ties baseline,below0. Pod S w2: rank_ok288,hitting_tested105, no Rphi improve; best-R2 feasible edit E w1 r1c3 0→6,D123,R2 `.333540683652` positive,Rphi `.570915584357` >record. No editt lowers R_phi.
- **Permutation hillclimb/SA**: E w1 hillclimb from identity steps0;8 R_phi random restarts best `.5642481330892419` (perm record);8 R2 restarts best R2 `.066686042848` at R_phi `.681887632082`; SA multi-restart not completed/claimed. Pod S w2 order-opt:16337 evals/29.9s (cache_unique16337), multistart+greedy+anneal found perm `.5642481330958686`; best_R2 `.066686042848` at perm[2,10,4,7,0,9,5,3,6,11,1,8],R_phi `.681887632081`; 66 swaps no improve; edits105 no improve. Pod S w1 anneal_diverse: incomplete running, found `.5590882802896218` D153 at step568; archive300; stochastic. Pod S w4 independent local evolution:562 valid hitting (549 unique orders), best only D153 seed `.5650165`, no lower; best_R2 deep-negative witness D173 R2 `−.091859078475`,Rphi `+.626351127633` positive. E w1 swaps/edits/hillclimb completed; SA incomplete no stats. E w5 PASS4 baseline/all66/all288/w2 perm candidate/inventory (run before w1 lower archive; own+w1 validate03+lead validate `.559088`).
- **New finite negative-R2 witness (not Rphi record):** Pod S w4 D173 R2 `−.09185907847529462`,R_phi `+.6263511276327378`,R_full `−.2079607924803506`, rank4/hitbad0; w5 independently verifies R2 `−.09185907847529506`. Beats prior finite n12 negative R2 low `−.091654324888` by `.000204754`; R_phi positive; no Rphi≤0.

## Theory/scope
GL4 row operations invariant row space/Kperp/D/all metrics. Coordinate permutations change sequential R_phi/R2/RJ but preserve hitting,D multiset,Z/Ea/target/Cfull/R_full. Duplicate counting: w2 cache_unique=total16337; no unverified lower. Own exact φ vs density-grid: w1 archive matches own ~e−14; lead T.phi diff~3e−12 grid. Stochastic search cannot prove global optimum; no proof no better n12; no all-n positivity/no Θ.

Carried: current n12 R_phi record `.559088280289615` (D153 subspace) supersedes perm `.564248133089241` and Phase60 `.565016543052`; old D141 `.569253308209`; n21 additive `.99893609935825`; n18 `.8593655822982713`; n15 `.7217439711627711`; n9 `.429682791149`; n6 `.296847404346`; n3H `.152490662954`; new finite negative-R2 witness D173 `−.091859078475` R_phi+.626351 positive; prior D149 DP order R2 `−.098152577055`,R_phi+.643255619926 remains more negative R2 than D173; swap6,11 `−.0916543`,R_phi+.631184; R2 positivity refuted finite n12; R_phi actual tested positive but unproved. Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`; `α(C7⁴)=108 never upper` (authority108–112,Lean114).

## Receipts
outputs/selftest_phase61.json, outputs/phase61_claim_audit.json, outputs/d153search_phase61_audit.json, outputs/own_d153_neighborhood.txt, outputs/new_candidate_w1_anneal.json, outputs/new_candidate_perm_w2.json, outputs/weak_trmi_conditional_audit.json, outputs/weak_trmi_linear_K_audit.json, outputs/hashes.json, outputs/check_hashes.txt; submission.json mirrors hashes.
