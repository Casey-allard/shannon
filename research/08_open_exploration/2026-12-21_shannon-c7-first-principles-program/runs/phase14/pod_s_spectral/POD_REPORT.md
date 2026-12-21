# Pod S — POD_REPORT (Phase 14)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-113` |
| Phase | 14 — m=4 quotient square code search |
| Write scope | `runs/phase14/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-14 complete |

## Verdict
**No independent set ≥226 found in G²=Q_H(1,1,2,3)² (117649 vertices); best
remains product 15×15=225**, zero conflicts (25,200 pairs checked), lifting to
11025-word H²-invariant code in C7^8. Targets 226→11074 and 248→12152 not
reached. Upper θ(G²)=θ′(G²)=θ(G)²=299.548039152, α≤299; inertia/Hoffman
useless. Row-fibre clique model: 14798 maximal cliques (clique number16),
LP upper321.5625, MILP120s incumbent310/dual320 — above225 and299, not tight.
Structural: 46 sampled max independent sets; private-neighbor independent
subset≤1; single-row reduction gain≤0; no >225 construction. Exact
α(G²)∈[225,299] open; no proof product optimal. w5 audit pass true core.

## Key results
- w1: all maximal cliques14798 size distribution; row-fibre LP321.5625/MILP
  dual320; no proof product optimal.
- w2: G verified; product225 witness saved zero conflicts; ILS ~110s no gain;
  all225 single-removal refills none>225; baseline saturated/maximal.
- w3: 46 max sets; private rows clique property; private independent≤1;
  single-row reduction gain≤0; no >225.
- w4: corrected θ=θ′=17.307456 tight; θ′(G²)=θ(G²)=θ²=299.548039152 via
  X_G⊗X_G; inertia(43705,73944,0)/Hoffman20048 useless; α(C7^8) ceiling /49
  same299; lower225.
- w5: audit pass core; reconstruction exact, α15 zero conflicts, product225
  zero conflicts, lift11025 independent, θ match; w4 S_size typo81 flagged.
- Lead: coordination/synthesis.

## Blockers
Find ≥226/≥248; upper<299/exact α(G²); exhaustive max sets/multi-row trades;
w4 S_size typo note; no Θ claim.

Files: PHASE14_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_rowfibre_cover/, w2_code_search/,
w3_structural_codes/, w4_upper_bounds/, w5_phase14_audit/.
