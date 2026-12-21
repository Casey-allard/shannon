# Pod S — POD_REPORT (Phase 25)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-143` |
| Phase | 25 — higher-level/degree P2 certificate attempt |
| Write scope | `runs/phase25/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-25 complete |

## Verdict
**No certificate obtained.** Level2/multiplier SOS extension assembled (50 PSD blocks25×25,16,250 Gram vars+1,176 c_ij=17,426 vars,2,925 constraints,A_aug2925×17426 nnz764,070) but **SCS timed out ~120 s killed; no status/objective/Gram/eig/residual/dual/cert**. Degree5 Handelman orbit data generated (**7,639 orbits,2,869,685 raw members**, sizes verified; saved npz/meta), but **LP assembly/solver did not return a result before finalization** (80+20 sample matrix heavy; no matrix/status/objective/Farkas/dual/cert). No exact/rational/interval cert or Farkas dual. **New alternative evidence (w3):** corrected cubic L tangent Hessian `BᵀH_L(p)B` strictly negative at all **104 sampled true-P2 points** (4 known+100 random vertices; random min eig−66.280,max−3.765,0/100 positive; known uniform[−36.73,−22.11],p2[−59.91,−5.94],p1²[−66.51,−4.17],w4[−63.23,−4.22]). Hessian affine in p; if NSD at all vertices ⇒ L concave on P2 and global min at vertex. Strong evidence, **not proof** (no all-vertex Hessian cert/exhaustive vertex list). w5 re-audit pass true,audit_complete true; corrected P2 base verified p2 .161684456,p1² .384305579,uniform .959181065,w4 vertex .159996678; all positive, no Q<0. No finite-only Θ claim.

## Key results
- w4: G2 orbits exact d0..6 [1,1,10,73,808,7639,67224]; cumulative cols d5=8532,d6=75,756; raw5=2,869,685,raw6=25,827,165; u1 minpoly u³−2u²−u+1=0 discr49; coefficients cubic field, ln intervals; margin .16 vs coeff range[−59.69,65.95].
- w1: d5 orbits7639/raw2,869,685 saved; assembly script80+20 sample SVD/linprog/Farkas; no result saved by finalization (memory-heavy; pending/timeout). No degree5 Handelman feasibility claim.
- w2: level2-truncated SOS L=σ0+Σp_iσ_i+Σ_{i<j}c_ij p_i p_j,c≥0;17,426 vars,2,925 constraints,A_aug nnz764,070; cvxpy built; SCS eps1e−7 max_iters100000 timeout~120s killed; no solver status/Gram/dual.
- w3: verified w1/w4 A identical (diff0), L maxdiff2.06e−11, random poly error1.79e−13; tangent Hessian negative at104 sampled points; concavity evidence only not proof; alternative route certify NSD all vertices or enumerate vertices.
- w5: re-audit pass true,audit_complete true (early false superseded), discrepancies empty with no-cert/timeout/concavity caveats; no Phase25 cert/Farkas/Q<0.
- Lead: synthesis; no cert.

## Blockers
No higher-degree cert solved (d5 LP pending/no status; level2 SOS timeout); no exact/rational/interval cert or Farkas dual; concavity route unproved; denominator/multiplier/G2-reduced variants not completed; lift only products P2⊗P1 not nonproduct P3/P6; no finite-only Θ claim; corridor unchanged.

Files: PHASE25_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_handelman_d5/, w2_higher_sos/,
w3_alt_cert/, w4_degree_theory/, w5_phase25_audit/.
