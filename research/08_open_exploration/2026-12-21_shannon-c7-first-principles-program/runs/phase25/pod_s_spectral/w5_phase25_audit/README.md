# w5_phase25_audit — Phase 25 re-audit (no cert; timeouts; concavity evidence)

**Worker:** `c7-s-w5` · **task-143** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase25/pod_s_spectral/w5_phase25_audit/`.
**Status:** re-audit complete; `pass:true`, `audit_complete:true`; early audit superseded; discrepancies empty with no-cert/timeout caveats.

## Files
- `scripts/phase25_audit.py` — corrected P2 base re-audit; `outputs/phase25_audit.json`.
- `outputs/phase25_audit.log`, `outputs/verify_phase25_audit.json`.

## Re-audit findings
- **Corrected P2 base re-verified (C0=.404881748688):** p2 Q=.161684456312, p1² Q=.384305579362, uniform Q=.959181065323, w4 vertex Q=.159996678354; Wp residual≤3.9e−16,p≥0,sum1,target includes ln(1/u1),A1 indicator; max diff from expected1.3e−15; baseline w4 vertex .159996678 < p2 .161684456; all positive no Q<0.
- **w1 d5:** orbit metadata n_orbits=7639, raw_members=2,869,685, sizes_sum=2,869,685; npz codes len2,869,685 uint32 and lengths len7639 int64 consistent. Only orbit generation; **no assembled degree5 LP matrix, no solver status/objective/dual/certificate** present (assembly/solver pending/timeout).
- **w2 level2 SOS:** ansatz L=σ0+Σp_iσ_i+Σc_ijp_ip_j, G_i PSD25×25, c_ij≥0; 50 blocks, 16,250 Gram vars +1,176 p_i p_j vars =17,426 total; Aaug2925×17426 nnz764070; **SCS timeout ~120s, killed; no status/objective/gap/Gram/eigs/residual/Farkas**; no feasibility/infeasibility claim possible.
- **w3:** A_w1=A_w4 shape2925×16250 nnz391950 diff0; L maxdiff2.06e−11; 10 random P2 points poly identity error1.79e−13. **Tangent Hessian strictly negative at all 104 sampled points** (4 known+100 random): known all num_pos0; random min eig −66.280,max −3.765, 0 positive. **Concavity evidence only, not proof**; no certificate/global claim.
- **w4:** orbit counts degree0..6 [1,1,10,73,808,7639,67224], raw5=2,869,685, raw6=25,827,165; cumulative cols up to6=75,756; d5/d6 ranks not computed. u1 cubic minpoly u³−2u²−u+1 residual0 discr49; cubic-field coefficients but ln terms transcendental; no exact field/interval certificate.
- **Conclusion:** no Phase25 certificate exists. No c≥0/PSD Gram, no polynomial identity solved, no exact Farkas/obstruction, no Q<0 candidate. Timeouts/numerical-only gaps flagged; no finite-only Θ claim.
