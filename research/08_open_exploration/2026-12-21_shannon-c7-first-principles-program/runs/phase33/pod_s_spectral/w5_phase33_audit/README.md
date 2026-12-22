# w5_phase33_audit — Phase 33 rigorous interval audit (early: certs absent)

**Worker:** `c7-s-w5` · **task-168** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase33/pod_s_spectral/w5_phase33_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Exact u1 isolation verified; no Phase33 w1/w2/w3 interval cert outputs or w4 G4 output present at audit time (only w4 script).

## Files
- `scripts/phase33_audit.py` — exact Fraction u1 cubic isolation/minpoly; `outputs/phase33_audit.json`.
- `outputs/phase33_audit.log`, `outputs/verify_phase33_audit.json` (valid JSON).

## Certified exact u1
- minpoly `x^3−2x^2−x+1`; u1=.5549581320873712.
- Exact rational bracket **[554958132087/10^12, 554958132088/10^12]**, width1e−12: P(a)>0, P(b)<0 (sign change).
- P′(a)<0,P′(b)<0; P″(b)<0 and P′ decreasing, so P′<0 throughout bracket ⇒ unique root in bracket.
- Rational root theorem: monic integer cubic candidates ±1, P(1)=P(−1)=−1≠0; no rational root ⇒ irreducible over Q.
- Exact Fraction arithmetic; no floating rounding used for sign/isolation.

## Pending
Only `w4_4moment_envelope/scripts/01_G4.py` present; no w1/w2/w3 certificate outputs and no w4 output JSON/npy. Cannot audit rational interval arithmetic/log/exp enclosures, outward rounding, widths, G3/barG rational bounds, r>0/c=r/9, G4 attainment vs c0, or all-n overclaim. Pass false pending outputs. No finite-only Θ claim.
