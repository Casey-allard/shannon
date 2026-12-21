# w5_phase21_audit — Phase 21 submission to lead `c7-pod-s` (RE-AUDIT)

**Worker:** `c7-s-w5` · **task-132** · **tree-6be26c8968d658d3**
**Status:** **re-audit complete; pass:true, audit_complete:true; early incomplete audit superseded.** Write scope only this directory.

## Deliverables
`README.md`, `submission.md`, `scripts/phase21_audit.py`, outputs `phase21_audit.log`, `verify_phase21_audit.json`.

## Re-audit findings
- **w1 full586 LP:** M_train180, rank137, HiGHS infeasible; Farkas min b·y=−.0028355548, y_norm11.8259, min Aᵀy≈−1.73e−18; w1 matrix not persisted, reported signs consistent.
- **w2 Farkas independently verified on saved A140×586,q,y:**
  - rank **137** (tol1e−9 and default); q∈[1.2514463,1.2658223]; y_norm9.8982.
  - Own numpy: **min Aᵀy=−8.67e−19≥−1e−15**, **q·y=−.001307884884<0**.
  - Rounded y/1000: **min Aᵀy=+1.184e−9>0**, **q·y=−.001223983704<0** (strict positive margin).
    y max|y|=1, ||y||1=108.266; sign(y) fails. w2 tolerance eps_q<1.13053e−5, eps_A<1.09397e−11; exact slack t*=−.36149809549; minimax residual s*=2.181555e−05. Samples/q floating, not exact rational certificate.
  - Sign pattern (Aᵀy≥0, q·y<0) is the Farkas certificate of infeasibility for Ac=q,c≥0; the 140 sample evaluations are necessary conditions for any full 586-orbit Handelman identity, so full degree≤3 LP is infeasible.
- **w4 orbit data:** group order16464; orbit counts [1,1,20,564]=**586 variables**; raw monomials [1,343,58996,6784540]; consistent.
- **w3 counterexample audit:** any_Q_negative=false; Q_H=.002224761133; known min at H/p_outer .002224761133; H first-order optimal; SLSQP no negative Q; no Q<0 witness/separating direction.
- **Rigorous vs floating:** independent verification is numerical (float64 matrix/orbit evaluations; y rounded to 1/1000 still positive margin). Both w1 and w2 LP infeasibility are floating-point reports; no exact rational/algebraic reconstruction or interval proof. Thus strong numerical evidence degree≤3 Handelman LP infeasible — **not** rigor-exact; absence of certificate, not Q<0 counterexample; global Q_C0*/R_full positivity open. Discrepancies empty with numerical-only caveat. No finite-only Θ claim.
