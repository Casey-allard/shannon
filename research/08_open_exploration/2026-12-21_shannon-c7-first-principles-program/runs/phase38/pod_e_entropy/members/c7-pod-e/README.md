# c7-pod-e — Phase 38 lead (M≥3 n9 convex-hull optimization PARTIAL; w1 exact triple endpoints/slices/uniform + w2 7 weights on 7057-coset triple + w5 15-point triple grid mins endpoints; no drop/≤0; full continuous search incomplete)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-182` · **Phase:** 38 (goal round 37). Roster unchanged 6. Corridor unchanged; no unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-182; created phase-38 dir + `PHASE38_BRIEF.md`; reactivated same five workers for M≥3 convex-hull weight optimization.
2. w1 exact M=3 coset evaluator triple(n9best,n9Rphimin,n9localRphi): R7,L dim2 size49,823543 cosets,7057 classes,coef1/2401,build1.82s; endpoints exact; pair slices mid01 .939978155608/1.256519525908,target; quarter01 .650018827861/1.035452667144; mid02 .892412264793/1.228821174304; mid12 1.006450260102/1.273856526771; uniform3 exact39.17s 1.380745966/1.6946899; best remaining endpoints; full interior loop stopped39s/eval; no lower/negative.
3. w2 exact partial M=3 subset[n9best,n9Rphimin,n9scan_greedy_100], Ksum rank7,L dim2 size49,7057 cosets; 7 weights~13–16s each; pair slice matches; min both (.6,.2,.2) R2 1.105033601774/Rphi1.464866039325; all far above n9 endpoints; no continuous sweep.
4. w5 exact triple K1/K2/K3 inside span(K1+K2),139 cosets; endpoints/grid15 weights multiples.25 minima at endpoints .006290758767/.429682791149; no drop/≤0; PTC PASS3/3 docs present.
5. w3 geometry/theory: 12 crystals, triples220 rS{7:9,8:91,9:120}, classes min7057/max351919; quads495 min65197/max468595; no general convexity/quasiconcavity; Carathéodory no vertex force; no theoretical obstruction. w4 endpoints-only inventory (zero M≥3 evals). All w1–w5 docs present.
6. Synthesized PHASE38_RESULTS.md/json, BLOCKER.md, LEDGER.md, ROSTER.json, POD_REPORT.md/json, outputs/lead_phase38_summary.json.

## Outcome

- **Partial M≥3 search: no R2/Rphi≤0/drop below n9 in completed w1/w2/w5 evaluations; interiors high; minima endpoints. Full continuous multi-weight optimization NOT completed; results not negative evidence; no proof mixtures cannot beat vertices; no R2/Rphi counterexample; no invalid support-E L; no unconditional Theta bound; corridor unchanged.**

## Files

`README.md`, `submission.json`, `outputs/lead_phase38_summary.json`. Root: `PHASE38_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, `PHASE38_BRIEF.md`.
