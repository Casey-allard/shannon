# w5_phase21_audit — Phase 21 re-audit (Handelman 586-orbit LP infeasibility)

**Worker:** `c7-s-w5` · **task-132** · **tree-6be26c8968d658d3**
**Status:** re-audit complete; `pass:true`, `audit_complete:true`; early incomplete audit superseded. Write scope only this directory.

## Files
- `scripts/phase21_audit.py` — initial scan (superseded; outcome now in JSON).
- `outputs/phase21_audit.log`, `outputs/verify_phase21_audit.json`.

## Re-audit findings
- **w1 full586 LP:** `02_full586_lp.json`: M_train=180, rank_train=137, LP infeasible (HiGHS status2), Farkas min b·y=−0.0028355548, y_norm11.8259, min Aᵀy≈−1.73e−18. w1 did not persist its matrix; reported signs match verified pattern.
- **w2 independently verified on saved 140×586 matrix + q + y:**
  - A shape (140,586), rank **137** (both tol1e−9 and default); q range[1.2514463,1.2658223].
  - Own numpy recomputation: **min Aᵀ y = −8.67e−19 ≥ −1e−15**, **q·y = −0.001307884884 <0**. This is the required Farkas sign pattern for M c=q,c≥0 infeasible.
  - Rounded y/1000: **min Aᵀy = +1.184e−9 >0**, **q·y = −0.001223983704 <0**; strict positive margin.
    y has max|y|=1, ||y||1=108.266; sign(y) fails. w2 reports tolerance bounds eps_q<1.13053e−5, eps_A<1.09397e−11 within which the Farkas certificate remains valid; exact slack t*=−0.36149809549; minimax residual s*=2.181555e−05. Samples/q floating, not exact rational certificate.
  - Since any full polynomial identity Q=Σc_o S_o would satisfy all 140 sample evaluations, infeasibility of the 140-sample system implies the full degree≤3 586-orbit Handelman LP is infeasible.
- **w4 orbit data:** group order16464; orbit counts by degree [1,1,20,564] = **586 variables**; raw monomial counts [1,343,58996,6784540]; sizes sum consistent.
- **w3 counterexample:** `01_phase21_summary.json`: any_Q_negative=false; Q_H=.002224761133; known Q_C0* min=.002224761133 at H/p_outer; H first-order optimal; SLSQP no negative Q. No Q<0 witness or separating direction; consistent with our C0* values.
- **Rigorous vs floating:** Farkas signs/rank are confirmed numerically; both w1 and w2 LP infeasibility are float64 reports. No exact rational/algebraic reconstruction of orbit sums or interval proof of Aᵀy≥0 exists. So: strong independent numerical evidence that degree≤3 Handelman LP is infeasible; **not** a rigorous exact unsatisfiability certificate. This is absence of a Handelman certificate, not a Q<0 counterexample; global Q_C0*/R_full positivity remains open. Discrepancies empty (numerical-only caveat flagged). No finite-only Θ claim.
