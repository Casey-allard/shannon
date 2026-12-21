# w5_phase25_audit — Phase 25 submission to lead `c7-pod-s` (RE-AUDIT)

**Worker:** `c7-s-w5` · **task-143** · **tree-6be26c8968d658d3**
**Status:** re-audit complete; `pass:true`, `audit_complete:true`; early audit superseded; discrepancies empty with no-cert/timeout/concavity-evidence caveats.

## Deliverables
`README.md`, `submission.md`, `scripts/phase25_audit.py`, outputs `phase25_audit.json`, `phase25_audit.log`, `verify_phase25_audit.json`.

## Findings
- **Corrected P2 base:** p2 Q=.161684456312, p1² Q=.384305579362, uniform Q=.959181065323, w4 vertex Q=.159996678354 at C0=.404881748688; face residual≤3.9e−16; target includes ln(1/u1); max diff1.3e−15; baseline w4 vertex<p2; all positive no Q<0.
- **w1 d5:** n_orbits=7639, raw_members=2,869,685, sizes_sum=2,869,685; npz codes len2,869,685,lengths len7639 consistent. **No assembled degree5 LP matrix and no solver status/objective/dual/certificate** present (assembly/solver pending/timeout).
- **w2 level2:** 50 blocks PSD25×25; 16,250 Gram vars +1,176 c_ij vars =17,426; Aaug2925×17426,nnz764070. **SCS timeout ~120s killed; no status/objective/gap/Gram/eig/residual/Farkas** — no feasibility/infeasibility claim.
- **w3:** A_w1=A_w4 diff0; L maxdiff2.06e−11; 10 random P2 poly error1.79e−13. **Tangent Hessian strictly negative at 104 sampled points** (4 known+100 random; random min eig−66.280,max−3.765,0 positive; known all num_pos0). **Concavity evidence only, not proof**; no cert.
- **w4:** orbit counts [1,1,10,73,808,7639,67224] degree0..6; raw5=2,869,685,raw6=25,827,165; cumulative cols up to6=75,756; d5/d6 ranks not computed. u1 minpoly u³−2u²−u+1 residual0,discr49; no exact interval/field certificate (ln terms transcendental).
- **No Phase25 certificate exists.** No PSD Gram/c≥0 solution, no solved identity, no exact Farkas/obstruction, no Q<0 candidate. No finite-only Θ claim.
