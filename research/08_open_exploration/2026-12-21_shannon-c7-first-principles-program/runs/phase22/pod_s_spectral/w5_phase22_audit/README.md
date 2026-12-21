# w5_phase22_audit — Phase 22 re-audit (all w1–w4 outputs)

**Worker:** `c7-s-w5` · **task-135** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase22/pod_s_spectral/w5_phase22_audit/`.

## Files
- `scripts/base_audit.py` — verifies base H/p_outer Q_C0* and scans Phase22 outputs; writes `outputs/base_audit.json`.
- `outputs/verify_phase22_audit.json` — consolidated audit. Pass true, discrepancies empty.

## Re-audit findings
- **Base H n3:** C0* w3=.4048817698891116; C_full=.5878471827791365, target=.45003704700571684, R_full=.08125121108865313; Ea=.7642479631111994; identity residual0; **Q=.002224761133483** (matches base). **p_outer n6:** K=(1,2,3,1,2,3), H6 size16807, all six nonzero multiples hit {3,4}, Q_C0*=.002224761133482 (w4-recorded C_full/target; tie).
- **w1 multistart:** 134 vertices min L=.002224737470406516 at H support49; 100 mixtures min same; H-ray min .0024297; all valid minima equal H baseline. **Invalid SLSQP points flagged:** slsqp_min=−7.09e31; 'best' L=.002224737436 has min_p=−1.121e−13 negative, support49 → infeasible numerical artifact, excluded. No genuine below baseline/Q<0.
- **w2:** 8 hyperplane orbits min L=.002224811229 (>H); 780 product pairs best L=.03989; ray all positive; K=(1,1,1,2,3,3) pK L=.01746, mixes .1742/.1315; all positive, none below H.
- **w3:** 8 hyperplanes Q=H baseline; 56 coset vectors min Q=.0022247611334834; LP40 support125 min L=.40565; reweighted .38060; mixtures200 min .05630; all >H; no Q<0.
- **w4:** H lowest L=.002224737470 (C0* w4); uniform3 .856718, p1³ .607571, p1×p2 .463269 (support105; 'check' note resolved); 8 hyperplanes min .002224811; no below H.
- **Conclusion:** no genuine Q_C0*<base or Q<0/R_full≤0 candidate; invalid w1 SLSQP points excluded; discrepancies note these numerical artifacts and w4 'check' typo. `pass:true`, audit complete. No finite-only Θ claim.
