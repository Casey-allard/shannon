# Submission — c7-pod-s/c7-s-w4, Phase 28 (task-153)

**Scope:** `runs/phase28/pod_s_spectral/w4_n9_search_opt/` only. Prior dirs read-only.

## Results

- Shear family: n6 hitting K6=span(v1,v2), append h3=(1,2,3), φ:3×2 arbitrary; K9 rows `(v1,φ1),(v2,φ2),(0,h3)` always hitting.
- Search 101 n6 bases (40 low R2,40 low Rphi,25 random,lead) ×25 shears + 300 hill-climb mutations each objective =3125 n9 evaluations; +6000 local mutations. Row-normalized evaluator, order coords0..8.
- **Best R2 = +.006290758767** (below n6 min .021955432225, positive): base v1=(4,5,0,2,5,1),v2=(5,3,4,5,5,6), φ=[[1,6],[0,1],[0,1]], A39; R_phi=.5164315748,R_J=−.0208225701,R_full=+.0031757849.
- **Best R_phi = +.429682791149**, above n6 min .296847404341 (not improved): base v1=(6,4,4,4,2,1),v2=(6,6,1,4,2,2),φ=[[3,0],[6,3],[0,4]],A41; R2=.2614514877,R_J=.2026295731,R_full=−.0471444425.
- Baseline lead K9 K6lead⊕K3: R2=.2715046841,R_phi=.4813107135,R_J=.1868999780,R_full=+.0159042103; three lines R2=.2437536333,R_phi=.4574719889,Rfull/RJ=.2437536333.
- No R2≤0 or R_phi≤0 found; 1874 evaluations had some R_J/R_full nonpositive, R2/Rphi always positive. Shear family not exhaustive; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_shear_search.py`, `scripts/02_more_local.py`; `outputs/01_shear_search.json`, `outputs/02_more_local.json`.
