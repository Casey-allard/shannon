# w5_phase20_audit — Phase 20 submission to lead `c7-pod-s`

**Worker:** `c7-s-w5` · **task-130** · **tree-6be26c8968d658d3**
**Status:** complete core audit; pass true; discrepancies empty with SOS/p_t gaps flagged. Write scope only this directory.

## Deliverables
`README.md`, `submission.md`, `scripts/c0star_audit.py`, outputs `c0star_audit.json`, `c0star_audit.log`, `verify_phase20_audit.json`.

## Findings
- **Normalized Q:** Q_C0(p)=1−lnC0−C_full/C0−target; target=E_q[a]ln(1/u1); identity residual <1e-12.
- **C0*=w3 .404881769889:** H=.002224761133, p_outer=.002224761134 (tie), H×H=.150591718695, uniform3=.856718363490, p1=.013350214758, p2=.161684483224, p1³=.607570691353, p1×p2=.463269210799; min=.0022247611>0; matches lead values.
- **C0*=w4 .4048817487:** H=.002224737484, p_outer=.002224811201, H×H=.150591726362, uniform3=.856718409642, p1=.013350175353, p2=.161684456327, p1³=.607570697476, p1×p2=.463269206900; all positive; min H; p_outer exceeds H by7.4e-8 at printed C0* (not exact tie, negligible).
- **C0=C_H=.587847182779:** H .081251211089, H×H .043366981304, uniform3 .520614818150, p1 .186077782381, p2 .260026417386, p1³ .509531969314, p1×p2 .424835330739, **p_outer −.357164874894** (C0 choice fails; R_full(p_outer)=2.18475>0).
- **SOS/Handelman:** no w1/w2 certificate outputs present (only w1 scripts); Phase19 synthesis confirms no SOS/moment SDP or interval B&B constructed (~59,340 monomials in343 vars, symmetry incomplete, p≥0 multipliers missing). No PSD/rational reconstruction to verify; gap flagged.
- **Counterexamples/p_t:** no Phase20 w3/w4 counterexample outputs present; at C0* all known Q>0, no Q<0 or R_full≤0; p_t mixture C_full values not stored/computed (w3 gap); not verified. No finite-only Θ claim.
