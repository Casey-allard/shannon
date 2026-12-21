# w5_phase22_audit — Phase 22 submission to lead `c7-pod-s` (RE-AUDIT)

**Worker:** `c7-s-w5` · **task-135** · **tree-6be26c8968d658d3**
**Status:** re-audit complete with all w1–w4 outputs; `pass:true`, `audit_complete:true`; discrepancies are numerical-artifact/typo flags only. Early audit superseded.

## Deliverables
`README.md`, `submission.md`, `scripts/base_audit.py`, outputs `base_audit.json`, `base_audit.log`, `verify_phase22_audit.json`.

## Re-audit findings
- **Base:** H Q_C0*=.002224761133483; p_outer n6 Q=.002224761133482 (K=(1,2,3,1,2,3), H6 size16807, all multiples hit{3,4}); target identity residual0.
- **w1 multistart:** 134 vertices min L=.0022247374704065 at H support49; 100 mixtures min same; H-ray min .0024297. **Invalid SLSQP flagged/excluded:** slsqp_min=−7.09e31; 'best' L=.002224737436 has min_p=−1.121e−13 negative, support49 → infeasible artifact. No genuine below baseline.
- **w2:** 8 hyperplane orbits min L=.002224811229 (>H); 780 products best L=.03989 all positive; ray positive; K=(1,1,1,2,3,3) pK L=.01746, mixes .1742/.1315. None below H.
- **w3:** 8 hyperplanes Q=H baseline; 56 coset vectors min Q=.0022247611334834; LP40 support125 min L=.40565; reweighted .38060; mixtures200 min .05630; n6 products positive. No Q<0.
- **w4:** H lowest .002224737470 (w4 C0*); uniform3 .856718, p1³ .607571, p1×p2 .463269 (support105; 'check' note resolved); 8 hyperplanes min .002224811. No below H.
- **Conclusion:** no genuine Q_C0*<base or Q<0/R_full≤0 candidate. `pass:true`, discrepancies list the invalid SLSQP points and w4 support-note typo. No finite-only Θ claim.
