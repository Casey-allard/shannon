# w5_phase18_audit — Phase 18 submission to lead `c7-pod-s`

**Worker:** `c7-s-w5` · **task-124** · **tree-6be26c8968d658d3**
**Status:** complete; pass true; no discrepancies. Write scope only this directory.

## Deliverables
`README.md`, `submission.md`, `scripts/rj_audit.py`, outputs `rj_audit.json`, `rj_audit.log`, `verify_phase18_audit.json`.

## Findings
- **Definitions independently implemented:** R_J=Σ_i−ln(E C_i)−target; R_full=−ln C_full−target, C_full=Σ_x p_x Σ_y K_x(y)²; target=nΛln(1/u1); exact sparse q-pair evaluator.
- **H n3:** Rφ=.152490663, R2=.081251211, **R_J=.081251211**, **R_full=.081251211**, target=.450037047, H−L=.294034635, C_full=.587847183.
- **p1 n1:** RJ=Rfull=.204999903. **p2 n2:** RJ=.234696531, Rfull=.260914676 (Rfull−RJ +.02622). **p1³ n3:** both .614999710. **p1×p2 n3:** RJ=.439696435, Rfull=.465914579 (+.02622). **uniform n3:** R2=RJ=Rfull=2.110798232. **H×H n6:** Rφ=.304981326, R2=RJ=Rfull=.162502422 (support2401, q pairs21609).
- **Ordering/hierarchy:** R_J≤R2 and R_full≤H−L all cases; R2≤Rφ≤H−L; R_full=R_J at H,p1,p1³,uniform,H×H; R_full>R_J at p2,p1×p2; no R_full<R_J observed.
- **No candidate below H baseline (.0812512111) or ≤0:** w1 known-point values match ours; w1 SLSQP min RJ=.081251211036 is 5e-11 lower but p_min=−2e−13 negative and p_max≈1/49 → optimizer tolerance around H, not genuine. w4 p_outer H6 R_full=2.184750498 > baseline; ray H→uniform increases monotonically in RJ/Rfull. w2/w3 Phase18 outputs absent at audit time; p_outer/mixture RJ/Rfull not independently computed by w5 (support16807, 1.76M q pairs), w4 reports no descending direction.
- No finite-only Θ claim.
