# w5_phase24_audit — Phase 24 submission to lead `c7-pod-s` (RE-AUDIT)

**Worker:** `c7-s-w5` · **task-140** · **tree-6be26c8968d658d3**
**Status:** re-audit complete; `pass:true`, `audit_complete:true`; early audit superseded; discrepancies empty with numerical-only/pending caveats.

## Deliverables
`README.md`, `submission.md`, `scripts/phase24_audit.py`, outputs `phase24_audit.json`, `phase24_audit.log`, `verify_phase24_audit.json`.

## Findings
- **Corrected P2 values verified:** p2 Q=.161684456312, p1²=.384305579362, uniform=.959181065323, w4 vertex=.159996678354 at C0=.404881748688; Wp=θ⁻²1 residual≤3.9e−16; p≥0,sum1; target includes ln(1/u1); A1 0/1 indicator. Matches w1/w2/w3/w4 within1e−12; baseline w4 vertex .159996678 < p2 .161684456; all positive no Q<0.
- **Correction accepted:** P2 face was valid/unchanged; prior w5 “wrong face” wording retracted. Old w2 error target-only: A1_old=M7−I=U1*A1_ind; on W-support Aold=U1*Aind → T_old=U1*T_true; L_old=L_true+(1−U1)T_true. Old Q p2=.263384916, p1²=.507012966, uniform=1.234902060, w4=.308676071; old L[0]=1.23490206=old uniform Q, not corrected .959181065. No cert from old artifacts.
- **w1 corrected SDP:** 50×25 blocks,16250 Gram vars,2925 constraints,A nnz391950; L_const=.959181065323; CLARABEL infeasible (145.6s), SCS infeasible (25.3s) per JSON; no Gram/dual files. Independent A/L shapes/nnz/finite and 5 random-point polynomial eval max error1.77e−13. w5 did not rerun SDP; numerical infeasibility plausible, not verified solver proof; no exact dual/certificate.
- **w2 independent SOS:** corrected values match; A/L finite/shape match, random-point polynomial error2.89e−15; **no solver output/Gram/status present at audit time; SCS pending timeout120 per lead; no cert.**
- **w3/w4:** w3 true values/face/B residuals≤7.5e−16; old wrong values match diagnosis. w4 A/L polynomial errors≤1.6e−15, our random eval≤3.55e−15.
- **Actual certificate exists? NO** — no SOS/Handelman certificate, no PSD Gram, no exact rational/interval infeasibility or dual certificate; two-solver numerical infeasibility is evidence only. No finite-only Θ claim.
