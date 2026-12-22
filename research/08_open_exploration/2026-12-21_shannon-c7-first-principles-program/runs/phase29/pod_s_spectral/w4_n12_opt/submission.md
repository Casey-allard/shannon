# Submission — c7-pod-s/c7-s-w4, Phase 29 (task-156)

**Scope:** `runs/phase29/pod_s_spectral/w4_n12_opt/` only. Prior dirs read-only.

## Results

- Fast n12 D-trie evaluator (4 constraints, D12 implicit531441; suffix syndrome pruning). Validated n9 known values exactly: bestR2 K9 R2=.006290758767102833,Rphi=.516431574789006; bestRphi K9 R2=.26145148765148174,Rphi=.429682791149131.
- n12 minima: **best R2=.087541969856** (baseline n9bestR2⊕line, A117,Rphi=.6689222377,RJ=.060428641,Rfull=+.084426996); **best R_phi=.573899143626** (coordinate-permutation candidate, A141,R2=.3485998724,RJ=.2722024795,Rfull=−.0473018493). Both above n9 minima (.006290758767/.429682791149); no R2/Rphi≤0.
- Other baselines: n9bestRphi⊕line R2=.3427026987,Rphi=.5821734541,RJ=.2838807842,Rfull=.0341067686; K6lead⊕K6lead R2=.3805069461,Rphi=.6576401011,RJ=.2112975338,Rfull=−.1306940016.
- Search 5559 evals: rank-1 shears span((K9 rows,0),(u,h3)) random u (2×1200), K6lead+random K6 sheared direct sums (759), coordinate permutations (1200 each objective). No negative R2/Rphi; some negative Rfull/RJ. Not exhaustive over all4D hitting K12; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_n12_search.py`; `outputs/01_n12_search.json`.
