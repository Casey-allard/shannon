# W3 Phase-22 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-135, tree-6be26c8968d658d3). **Scope:** only `runs/phase22/pod_s_spectral/w3_extreme_faces/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## Results at C0*=.4048817698891116

1. **Low-Q hyperplane family:** all 8 allowed hyperplane directions have identical C_full=.587847182779,target=.450037047006,Rfull=.081251211089,Q=**.002224761133**. All7 coset translates per direction give **56 distinct supports** (size49), all Q∈[.0022247611334105,.0022247611336326] — same tied value; H is one. No lower hyperplane/coset point.
2. **n6 hyperplane products:** all8×8 pairs have C_full=.345564310301,target=.900074094011,Q=**.150591718695** (identical, no lower than H×H); p_outer tie .002224761133.
3. **LP vertex/support scan:** 40 random LP vertices with varied objectives (Gaussian/exponential/uniform/sparse ±): all **support125**; min Q=**.405652633** (Rfull=.407263385). Reweighted-L1 sparsification 5 starts×4 eps: all final support125; min Q=**.380595123**. No support<125 vertex found. Known special supports: H49 (Q=.002224761), p1⊗p2 105 (.463269), p1³125 (.607571); smallest observed remains49; no proof of minimal support.
4. **200 random Dirichlet mixtures of the 56 low-Q coset vectors:** min **Q=.05629744**, max .78762, all strictly above H .002224761; no negative.
5. **Local:** Phase20 gradient LP at H min directional derivative **+2.51462666>0**, H first-order local min; Phase21 SLSQP H stays .002224761, uniform stationary .856718, random vertex1 descends .492947→.270833 (>H). No new SLSQP in Phase22; no Q<0.
6. n6: H×H .1505917; all hyperplane products .1505917; p_outer .002224761; lead p_t positive; general nonproduct n6 C_full not stored (gap). No n6 negative.

## Candidate/verdict

**No Q_{C0*}<0 candidate; no value below H/p_outer .002224761133; no separating direction; no p/candidate to save for w5.** All numeric; no proof Q≥0 on P3.

## Files

- `scripts/01_scan.py` → `outputs/01_phase22_scan.json`
- `README.md`, `submission.md`

## Gaps

Exhaustive min-support vertex enumeration/MILP; more SLSQP low-face starts; n6 C_full for general nonproduct mixtures; any explicit Q<0/separating direction. No finite-only Θ claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.
