# w5_phase23_audit — Phase 23 submission to lead `c7-pod-s` (RE-AUDIT)

**Worker:** `c7-s-w5` · **task-137** · **tree-6be26c8968d658d3**
**Status:** complete; `pass:true`, audit complete; discrepancies are baseline correction and floating-only certificate gaps. Write scope only this directory.

## Deliverables
`README.md`, `submission.md`, `scripts/p2_audit.py`, outputs `p2_audit.json`, `p2_audit.log`, `w4_min_vertex_p.npy`, `verify_phase23_audit.json`.

## Findings
- **Known P2 (C0* w3=.404881769889):** p2 Q=.161684483225; p1² Q=.384305592146; uniform2 Q=.959181030001; all W²p=θ⁻²1 residual≤3.9e−16, p≥0,sum1, target identity residual0. Values C_full/target/R_full: p2 .612973525/.228518858/.260914676; p1² .503727011/.275720995/.409999807; uniform .131764601/.619539452/1.407198822.
- **Baseline correction — p2 is NOT minimum:** w4 random LP vertex support23 independently reproduced from rng seed20261221: p≥0,sum1,W²p residual1.25e−16; C_full=.570917273,target=.334079562,R_full=.226431399>0; **Q=.159996678354 (C0 w4) / .159996699828 (C0 w3)**, below p2 .161684456/.161684483. Saved `outputs/w4_min_vertex_p.npy`; valid P2 candidate, no Q<0; w3 300-vertex scan missed it (Q_min .181452).
- **w1 Handelman d3:** 85 cols (orbits [1,1,10,73]), train300/test120, rank12, LP reported infeasible status2; Farkas reported min b·y=−.165119, min Aᵀy=−3.64e−17, ‖y‖₂=17.153. **No matrix saved** ⇒ signs not independently verifiable; no exact/rational/interval certificate; floating-only; not an SOS/Handelman proof. w2 only script/no output at audit time.
- **w3:** 300 LP vertices Q_min=.18145; 300 mixtures Q_min=.19556; SLSQP random vertex min≈.20833; p2 first-order local min (cone min grad·d=1.697>0) but Hessian 24 negative eigenvalues; no Q<0; local-min evidence cannot rule lower nonconvex vertices (w4 vertex lower).
- **w4:** N49, rank W2=25, face dim24, symmetry392, orbits degree0..3 [1,1,10,73]; known points match within1e−12; min sampled vertex .159996678. No Q<0/R_full≤0 candidate. No finite-only Θ claim.

## Re-audit additions (w1/w2 final)
- **w1 d4:** 893 cols (d4 adds 808 orbits), train300/test120, **rank81**, HiGHS infeasible; reported Farkas min b·y=−.001371775247, min Aᵀy=−1.084e−18, ‖y‖₂=15.920, max_t=−.0128444. Only farkas_y saved, no A/q ⇒ signs not independently verifiable; numeric-only. d3 max_t=−.200826.
- **w2:** only `A_sos.npz` (2925×16250 csr, nnz391950) and `Lcoeff.npy` (len2925, finite); **no solver result JSON, no Gram matrices, no status** ⇒ SDP pending/unverified; no SOS certificate.
- **w3:** tangent-cone min grad·d=+1.6971559 → first-order local min at p2 only; 300-vertex scan min .18145 missed w4 vertex .159996678; Hessian 24 negative eigenvalues; no Q<0. p2 .161684 is not global sampled min.
- **w4:** no P2 lift/new code; geometry only. Lowest sampled valid point remains w4 support23 vertex Q=.159996678 (C0w4)/.159996700 (w3) < p2 .161684456/.161684483; R_full=.226431>0. Baseline corrected.
- **Does an actual P2 certificate exist? NO.** No Handelman identity, no SOS Gram/PSD, no exact/rational/interval certificate; w1 numeric infeasibility only (matrices absent), w2 pending, w4 no lift. `pass:true`, audit complete, discrepancies as above.
