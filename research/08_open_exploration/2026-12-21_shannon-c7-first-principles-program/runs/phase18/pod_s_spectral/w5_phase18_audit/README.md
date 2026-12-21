# w5_phase18_audit — Phase 18 independent audit of R_J/R_full

**Worker:** `c7-s-w5` · **task-124** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase18/pod_s_spectral/w5_phase18_audit/`.

## Files
- `scripts/rj_audit.py` — own sparse sequential evaluator extended with R_J=Σ−ln(E C_i)−target and R_full=−ln C_full−target; writes `outputs/rj_audit.json`.
- `outputs/rj_audit.log`, `outputs/verify_phase18_audit.json`.

## Certified results (`rj_audit.json`)
- **H n3:** Rφ=.152490663, R2=.081251211, **R_J=.081251211**, **R_full=.081251211**, target=.450037047, H−L=.294034635, C_full=.587847183; Rfull−RJ≈4e-16.
- **p1 n1:** R_J=R_full=.204999903 (R2=.263963026).
- **p2 n2:** R_J=.234696531, **R_full=.260914676** (R2=.311468746); R_full>R_J +.02622.
- **p1³ n3:** R_J=R_full=.614999710.
- **p1×p2 n3:** R_J=.439696435, **R_full=.465914579**; R_full>R_J +.02622.
- **uniform n3:** R2=R_J=R_full=2.110798232 (Rφ=2.219798673).
- **H×H n6:** Rφ=.304981326, R2=R_J=R_full=.162502422; support2401, q pairs21609.
- **Hierarchy verified:** R_J≤R2 and R_full≤H−L all cases; R2≤Rφ≤H−L; R_full=numerically equal R_J at H,p1,p1³,uniform,H×H; R_full>R_J at p2,p1×p2; no R_full<R_J observed.
- **No candidate below H baseline or ≤0:** all R_J≥.0812512110, R_full≥.0812512110. w1 known-point values match ours; w1 SLSQP "lower" R_J=.081251211036 (5e-11 below H) has p_min=−2e−13 negative and p_max≈1/49 — numerically H, not a genuine counterexample. w4 p_outer H6 R_full=2.184750498 (target1.858618357, high); ray H→uniform R_J/R_full increase monotonically. w2/w3 Phase18 JSON outputs absent at audit time; p_outer/mixture R_J/R_full not independently evaluated by w5 (support16807, 1.76M q pairs), w4 reports no descending direction.
- `pass:true`, discrepancies empty; no finite-only Θ claim.
