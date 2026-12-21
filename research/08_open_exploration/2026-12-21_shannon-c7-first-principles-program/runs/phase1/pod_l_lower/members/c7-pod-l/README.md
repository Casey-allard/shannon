# c7-pod-l — Phase 1 lead member (theta-tight block-system search)

**Role:** lead of Pod L (`c7-pod-l`), same roster as Phase 0: lead + `c7-l-w1`..`c7-l-w5`.
**Tree/task:** `tree-6be26c8968d658d3`, `task-56` (`solve-p1-l`).
**Phase-1 dir:** `runs/phase1/pod_l_lower/`; Phase-0 reference: `runs/phase0/pod_l_lower/`.

## Objective

Turn VBP / L* into a concrete test: search for theta-tight or near-tight
small-width block systems via exact codes and weighted-theta SDP; test
structural constructions (orthonormal representation, recursive products,
noninteger weights); prove no-go classes where possible. Finite candidates stay
finite.

## Lead results

1. **Weighted-theta calculus.** Vertex-weighted theta
   `θ_λ(G)=max{Σ_{a,b}√(λ_aλ_b)X_ab : X≽0, TrX=1, X_ab=0 for ab∈E(G)}`
   implemented with cvxpy+CLARABEL (`scripts/weighted_theta.py`, basis SDP);
   calibrated C5=√5, C7=θ, K2=max weights, edgeless=sum weights. The
   independent-blow-up formulation agrees on all tested cases.
2. **Compression / weighted-theta ceiling (proved).** For any block system
   `A=(A_1..A_s)` of pairwise disjoint independent sets in `C7^m`,
   `θ_w(G_A)≤θ(C7)^m`, hence `R_m(A)≤θ_w(G_A)^{1/m}≤θ(C7)`. Proof:
   `W_{v,a}=1_{v∈A_a}/√w_a` has orthonormal columns; `Z=W X W^T` is feasible
   for the theta SDP of `C7^m` with `<J,Z>=` weighted objective. (Also proved
   independently by `c7-l-w3` via the flat orthonormal representation.)
3. **`m=1` equality classification (proved + exhaustive).** `θ_w(G_A)=θ`
   iff `A` is the 7-singleton system. All `1317` families of disjoint
   independent subsets of `C7` enumerated; unique maximum at the singleton
   system; second best `1+√5=3.2360679777` (`scripts/m1_all_families.py`,
   `outputs/m1_all_families.json`). Analytic proof uses uniqueness of the
   optimal primal `X*` and block-constancy `Z_vu=X_aa/w_a`.
4. **`m=2` screen (numerical, labelled).** Singletons: `θ_w=θ²`.
   Merging one separated pair into a weight-2 version keeps `θ_w≈θ²`
   (`11.00691572`, optimal-face block-constancy SDP value `11.006915697` vs
   `θ²=11.006915699`; `scripts/merge_diag.py`, `optimal_face_m2.py`).
   One full 10-code merged: `θ_w=10.883620`; one independent line (7-code)
   merged: `11.005058`. Random pair partition: `θ_w=9.012767` (dense
   conflicts). Random small systems: `θ_w≤8`. So `θ_w=θ²` equality is not
   confined to singletons at `m=2`, but weighted theta is necessary only.
5. **Exact catalog / induced subsets.** All maximum 10-codes in `C7^2`
   enumerated: `980` sets (`scripts/m2_codes.py`, `outputs/m2_max_codes.json`);
   maximal counts `{7:28, 8:9016, 9:73157, 10:980}`. (w4 independently
   confirmed and split the 980 into 3 Aut orbits 392,392,196.)
6. **Synthesis.** Phase-1 results in `runs/phase1/pod_l_lower/PHASE1_RESULTS.md`,
   `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`.

## Files

| path | purpose |
|---|---|
| `scripts/weighted_theta.py` | θ SDP, basis weighted theta, blow-up weighted theta |
| `scripts/m2_codes.py` | exact enumeration of all maximum 10-codes in C7^2 |
| `scripts/merge_diag.py` | single-merge θ_w + compression Z feasibility diagnostics |
| `scripts/optimal_face_m2.py` | optimal-face block-constancy SDP for merged pairs |
| `scripts/m1_all_families.py` | exhaustive m=1 block-system weighted-theta screen |
| `scripts/compression_check.py` | numerical check of `Z=W X W^T` feasibility/value |
| `scripts/pair_partition.py` | pair-partition block system (θ_w, N=1 MILP, N=2 attempt) |
| `outputs/` | captured JSON/text outputs |

All runs CPU-only: `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
No installs, no git, no protected/old paths; only this member dir and pod root
files written.

## Status

Phase 1 complete. **No θ-tight block system found; L★ remains open.** The
weighted-theta ceiling and perfect-graph no-go sharply limit candidates; the
most concrete new finite target is w5's 49-vertex quotient `Q_H` with
`θ(Q_H)=θ³/7` (theta-tightness open).
