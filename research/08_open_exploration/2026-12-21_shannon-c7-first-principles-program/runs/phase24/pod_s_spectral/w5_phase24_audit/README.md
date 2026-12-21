# w5_phase24_audit — Phase 24 re-audit (corrected SOS SDP status)

**Worker:** `c7-s-w5` · **task-140** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase24/pod_s_spectral/w5_phase24_audit/`.
**Status:** re-audit complete; `pass:true`, `audit_complete:true`; early audit superseded; discrepancies empty with numerical-only/pending caveats.

## Files
- `scripts/phase24_audit.py` — corrected P2 face/target values and old-w2 diagnosis; `outputs/phase24_audit.json`.
- `outputs/phase24_audit.log`, `outputs/verify_phase24_audit.json`.

## Corrected P2 values (C0=.404881748688) — verified
- p2 Q=.161684456312; p1² Q=.384305579362; uniform Q=.959181065323; w4 support23 vertex Q=.159996678354; Wp residual≤3.9e−16; p≥0,sum1; target includes ln(1/u1), A1 0/1 indicator. All match w1/w2/w3/w4 within1e−12. Baseline w4 vertex .159996678 < p2 .161684456; all positive, no Q<0.

## Correction accepted (old w2)
- P2 **face was valid and unchanged** (Wp=θ⁻²1, uniform valid interior). Prior w5 wording “wrong face” retracted; lead/w4 correction accepted.
- Old w2 error was target scaling only: `A1_old=M7−I=U1*A1_indicator`, verified on W-support Aold=U1*Aind; T_old=U1*T_true, L_old=L_true+(1−U1)T_true. Old Q: p2 .263384916, p1² .507012966, uniform 1.234902060, w4 .308676071. Old `Lcoeff[0]=1.23490206` equals old uniform Q, not corrected .959181065. Old Phase23 artifacts not valid for corrected target; no certificate.

## SDP audit
- **w1 corrected SDP:** 50 blocks×25, 16250 Gram vars,2925 constraints,A nnz391950; L_const=.9591810653232388; L range[-59.6911,65.9487]. JSON reports **CLARABEL infeasible (145.6s)** and **SCS infeasible (25.3s)**; no Gram matrices or dual/Farkas files. Independent check: A/L shapes/nnz/finite, L[0] correct, 5 random-point polynomial evaluation max error1.77e−13. w5 did not rerun SDP; numerical infeasibility plausible, not independently verified solver proof; no exact/dual certificate.
- **w2 independent SOS:** corrected values match; A_sos_corrected[2925,16250] nnz391950 finite; Lcoeff finite, 5 random-point error2.89e−15. **No solver result/Gram/status output present at audit time; SCS pending under timeout120 per lead; no certificate.**
- **w3:** true values/face/B null residual≤7.5e−16; old wrong values match our diagnosis.
- **w4:** A/L artifacts and corrected polynomial errors≤1.6e−15; independent random eval max3.55e−15; confirms target fix and valid face.
- **Actual P2 certificate exists? NO.** No SOS/Handelman certificate, PSD Gram, or exact rational/interval infeasibility/dual certificate in outputs. Numerical two-solver infeasibility is evidence only. No finite-only Θ claim.
