# c7-pod-e — Phase 37 lead (convex mixtures of n9 crystals: PARTIAL search; 2 pair scans interiors above endpoints, no drop/≤0; full simplex/SLSQP incomplete)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-179` · **Phase:** 37 (goal round 36). Roster unchanged 6. Corridor unchanged; no unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-179; created phase-37 dir + `PHASE37_BRIEF.md`; reactivated same five workers for convex mixtures of n9 hitting crystals.
2. w2 12 crystals, only2/66 pairs scanned exact t-grid: n9best–n9Rphimin and n9best–n9scan_greedy_1; interiors strongly above endpoints; minima at vertices R2 .006290758767 t=0, Rphi .429682791149 t=1; no below n9/≤0. No multiweight/SLSQP completed.
3. w3 mixture theory/row law: p∈P9, m=θ^-9, Z0=Nθ^-9=2.415977352616, μ_{k,x}=W_d1_{x+d∈H_k}/Z0, mixture row Σλμ; K1/K2 rank5 intersection dim4 size2401; no general convexity/concavity theorem; no proof mixtures cannot beat vertices.
4. w1 later completed docs present: 3 crystals all pairs rank5/mult2401/97 support classes; pair grids21/11/11 all minima at endpoints, interiors higher, no pair below minima/negative; primary n9best↔n9Rphimin R2 range .006290759–.954053671, Rphi .429682791–1.256931243, mid .939978/1.256520; M≥3 not in w1. w4 endpoints only4 crystals zero mixture evals; w5 PTC PASS2/2 docs present independently audited coset-reduced evaluator K1/K2, union97 cosets cweight1/49, t.25/.5/.75 far above endpoints; all w1–w5 docs present.
5. Synthesized PHASE37_RESULTS.md/json, BLOCKER.md, LEDGER.md, ROSTER.json, POD_REPORT.md/json, outputs/lead_phase37_summary.json.

## Outcome

- **Partial search only: no mixture drop below n9 minima/≤0 in 2 pair scans; interiors above endpoints; full requested M≥3 multi-weight optimization NOT completed; w1 complete for2-crystal/3 crystals; results not negative evidence; no R2/Rphi counterexample; no all-n proof; no invalid support-E L; no unconditional Theta bound; corridor unchanged.**

## Files

`README.md`, `submission.json`, `outputs/lead_phase37_summary.json`. Root: `PHASE37_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, `PHASE37_BRIEF.md`.
