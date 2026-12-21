# w5_phase23_audit — Phase 23 P2 re-audit (w1/w2 final status)

**Worker:** `c7-s-w5` · **task-137** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase23/pod_s_spectral/w5_phase23_audit/`.

## Files
- `scripts/p2_audit.py` — known P2 points Q2/face verification and worker scan; `outputs/p2_audit.json`.
- `outputs/w4_min_vertex_p.npy` — reproduced lower w4 P2 vertex (support23).
- `outputs/verify_phase23_audit.json` — consolidated audit, `pass:true`, audit complete.

## Certified results
- **Known P2 points at C0*=w3 .404881769889:** W²p=θ⁻²1 residuals ≤3.9e−16; p≥0, sum1; target−Ea ln(1/u1)=0.
  - p2: C_full=.612973524595, target=.228518858260, R_full=.260914675613, **Q=.161684483225**.
  - p1²: C_full=.503727011270, target=.275720995159, R_full=.409999806800, **Q=.384305592146**.
  - uniform2: C_full=.131764601021, target=.619539452439, R_full=1.407198821570, **Q=.959181030001**.
- **Key correction — baseline is NOT p2:** w4 random LP vertex (support23) reproduced deterministically from rng seed20261221: p_min0, sum1, support23, W²p residual1.25e−16; C_full=.570917272561, target=.334079562499, R_full=.226431399003>0; **Q=.159996678354 at C0 w4 / .159996699828 at C0 w3**, below p2 .161684456/.161684483. Saved `outputs/w4_min_vertex_p.npy`. Valid P2 point, no Q<0; w3's 300 LP vertices missed it (Q_min .181452).
- **w1 P2 Handelman d3:** 85 cols (orbits [1,1,10,73]), train300/test120, rank12, LP reported infeasible HiGHS status2; Farkas reported min b·y=−.165119, min Aᵀy=−3.64e−17, ‖y‖₂=17.153. **w1 did not save matrix**, signs not independently verified; no exact/rational/interval certificate; no SOS certificate; floating-only. w2 only script, no output at audit time.
- **w3:** known values match; 300 LP vertices Q_min=.18145; 300 mixtures Q_min=.19556; SLSQP random vertex min≈.20833; p2 first-order local min (cone min grad·d=1.697>0) but Hessian 24 negative eigenvalues; no Q<0; local-min evidence doesn't rule lower nonconvex vertices (indeed w4 vertex lower).
- **w4:** N49, rank W2=25, face dim24, symmetry group392, orbits degree0..3 [1,1,10,73]; known points match within1e−12; 300 vertices support23–25, min L=.159996678. No Q<0 or R_full≤0 candidate. No finite-only Θ claim.

## Re-audit additions (w1/w2 final)
- **w1 d4:** n_cols893 (orbit_meta d4 808 additional), train300/test120, rank_train=**81**, HiGHS infeasible status2; reported Farkas min b·y=−.001371775247, min Aᵀy=−1.084e−18, ‖y‖₂=15.920, max_t=−.0128444. Only `farkas_y` saved, no A/q matrix ⇒ signs not independently verifiable; numeric-only, no certificate. d3 max_t reported −.200826.
- **w2 SDP:** only artifacts `A_sos.npz` shape(2925,16250) csr nnz391950 and `Lcoeff.npy` shape2925 finite; **no result JSON, Gram matrices, or solver status** ⇒ SDP pending/unverified; no SOS certificate exists at audit time.
- **w3:** tangent-cone min grad·d=+1.6971559 at p2 confirms first-order local min only; 300-vertex scan Q_min=.18145 missed lower w4 vertex .159996678; Hessian 24 negative eigenvalues. No Q<0.
- **w4:** no P2 lift/new code reported; geometry/vertex scan only. Lowest sampled valid point remains w4 vertex Q=.159996678 (C0w4)/.159996700 (w3) < p2 .161684456/.161684483; R_full=.226431>0. Baseline corrected; no Q<0.
- **Actual P2 certificate exists? NO.** No Handelman identity, no SOS Gram/PSD solution, no exact/rational/interval certificate. w1 reports numeric infeasibility only (matrices absent); w2 pending; w4 no lift. Discrepancies updated accordingly.
