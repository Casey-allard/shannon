# Phase 97 / W4 — exact Phase96 nested tower audit + alternative nested search (corrected against closure)

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase97, tree-6be26c8968d658d3)
**Write scope:** `runs/phase97/pod_s_spectral/w4_independent_tower_search/` only.

## 0. Bottom line — NO new lower vs authoritative Phase96 closure

- **Correction:** Phase96 `PHASE96_RESULTS.json new_nested_records.n66=2.992577093132652`
  is the stale first-wave value. Authoritative current is w1
  `05_nested_closure.json` **n66=2.992425431624634** (exact replay
  `2.992425431624652987…`). Our initial comparison against the stale
  first-eight flagged a false new lower; corrected to compare against closure
  current. **No Phase97 new lower vs current closure.**
- Independent audit of current closure records n45,n54,n57,n60,n63,n66,n69,n72:
  our closure values match exact nested records to ≤1.7e−14 float rounding
  (except stale n66 first-wave difference .00015166, resolved in favor of
  closure).
- Alternative single-column F2 nested decompositions from closure best states
  for A∈{n21,n12}: for every target, min predicted alternative equals closure
  current within ≤~1e−14; **no alternative below closure**. (n66 corrected
  value2.992425431624641 vs closure2.992425431624634 diff+7e−15 rounding tie.)
- w3 independently reproduced N300 max_dR `0.0` and extended N900 with **no
  improvements beyond300** (lead update); our search shows no new
  single-column/nested alternative.
- **Multi-column U/multi-coset:** we computed ideal lower bounds
  `Bbest + R_Acoset_min` for A=n21/n12; gaps below current closure remain
  small (e.g. n66 bound−current≈−.000436, n45≈−.000300) so ideal bound does
  not prove impossibility. Phase96 w1 `07_pairwise_generalU` tested exact
  pairwise/general U for n39,n42,n33,n45,n48,n51 and found no improvement;
  **our independent full multi-column U search on large nested B records was
  not completed** (huge D) — coverage limitation honest, no claim of
  impossibility.
- Swapped/or other A factors n3,n6,n9,n15,n18 multi-coset spectra not
  evaluated; multi-step nested recursion current closure already authoritative
  from w1 DP; no new lower found.
- No Rphi≤0/counterexample; finite candidates not global proof; no
  finite-only Θ(C7) claim.

## 1. Current closure records audited

| n | closure/exact current Rphi | min alt predicted | diff | new lower? |
|---:|---:|---:|---:|---|
|45|2.0458388268806996|2.045838826880694|~0|no|
|54|2.4507313918908054|2.450731391890813|~0|no|
|57|2.5806834795243088|2.580683479524304|~0|no|
|60|2.713337323670911|2.713337323670901|~0|no|
|63|2.8400864301790019|2.840086430179008|~0|no|
|66|2.992425431624653|2.992425431624641|+7e−15|no (corrected; first-wave 2.992577 stale)|
|69|3.132302610887622|3.132302610887612|~0|no|
|72|3.258812999753183|3.258812999753171|~0|no|

(All differences are evaluator float rounding; no strict genuine lower.)

## 2. Files

- [scripts/01_tower_audit.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase97/pod_s_spectral/w4_independent_tower_search/scripts/01_tower_audit.py>)
- [outputs/01_tower_audit.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase97/pod_s_spectral/w4_independent_tower_search/outputs/01_tower_audit.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase97/pod_s_spectral/w4_independent_tower_search/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase97/pod_s_spectral/w4_independent_tower_search/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
