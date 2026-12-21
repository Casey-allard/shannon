# w5_phase19_audit — Phase 19 submission to lead `c7-pod-s`

**Worker:** `c7-s-w5` · **task-127** · **tree-6be26c8968d658d3**
**Status:** complete; pass true; no discrepancies. Write scope only this directory.

## Deliverables
`README.md`, `submission.md`, `scripts/tangent_audit.py`, outputs `tangent_audit.json`, `tangent_audit.log`, `verify_phase19_audit.json`.

## Findings
- **Correct tangent bound Q_C0(p)=1−lnC0−C_full/C0−target** implemented from independent Phase18 evaluator; target=E_q[a]ln(1/u1) identity residual <1e-12 all cases; Q_C0≤R_full on C0 grid and equality at C0=C_full to <1e-12.
- **H n3:** C=.587847182779,T=.450037047006,Rf=.081251211089; **Q_C0=1=−.037884229785**, **Q_C0=C_full=+.081251211089>0**. Matches expected.
- **p1:** Q1=.152402219146,QC=.204999903400 (Rf=.204999903400). **p2:** Q1=.158507617145,QC=.260914675613. **p1³:** Q1=.228904666771,QC=.614999710200. **p1×p2:** Q1=.198570480095,QC=.465914579012. **uniform n3:** Q1=+.022861069566,QC=2.110798232355.
- **H×H n6:** C=.345564310301,T=.900074094011,Rf=.162502422178; **C_full multiplicative** (C(H)² diff−2.7e−14), **target additive** (diff−2.1e−13), Rfull additive; Q1=−.245638404313,QC=.162502422178.
- **p_outer n6 (w4 record):** C=.017538288828,T=1.858618357316,Rf=2.184750497754; Q1=−.876156646144,QC=2.184750497754 (not independently recomputed by w5, support16807).
- **Workers:** w1 roots match our tangent Q (H [.402909,.905590], uniform [.010293,1.024285], p1³ [.140103,1.389833], p1×p2 [.189324,1.372521]); no counterexample. w4 H/uniform/H×H values match; best single C0 over five known points C0=.40488175, min L=.00222474>0, common interval [.402909,.405824]; known points only, no global proof. w1 outer_stats is a different outer object from w4 p_outer, not conflated.
- **Flagged formula:** w4 notes assigned literal Q=m²(1−lnC0)−(m²/C0)Σ−ln(1/s)Σ_energy differs from correct tangent line; lead's expected H numbers match Q_C0 used here. No finite-only Θ claim.
