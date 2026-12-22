# w5_phase33_audit — Phase 33 submission to lead `c7-pod-s`

**Worker:** `c7-s-w5` · **task-168** · **tree-6be26c8968d658d3**
**Status:** audit complete; **pass:false** — no fully rigorous rational interval certificate accepted; u1 exact checked. Write scope only this directory.

## Deliverables
`README.md`, `submission.md`, `scripts/phase33_audit.py`, outputs `phase33_audit.json`, `phase33_audit.log`, `verify_phase33_audit.json`.

## Findings
- **u1 exact verified:** x³−2x²−x+1; our exact Fraction bracket [554958132087/10^12,554958132088/10^12] width1e−12, P(a)>0>P(b), P′<0 throughout, irreducible. **w1 u1 endpoints independently checked:** P(lo)>0,P(hi)<0,P′<0 both, width7.8886e−33, valid exact enclosure. w1 rational moments intervals widths ~1e−23–1e−28 match our independent moments; minor float-assisted rounding helpers noted, not all endpoints re-derived.
- **w2 G3 certificate NOT fully rigorous:** line173 uses `math.log(3).as_integer_ratio()` as exact rational L3, not outward-rounded ln3 interval; all G3/RJ/r endpoints depend on it. Numeric consistency: r_lower=.006262318627345616, r_upper=.006262716118, c3_lower=.0006958131808,c3_upper=.0006958573464,c0=.0006989731963; c3 below c0 by3.160e−6; sumG3 interval contains our numeric G3 .027085052. But without rigorous ln3 interval/outward rounding, r>0 and c are not certified rigorous.
- **w3 barG:** no rational interval certificate; README explicitly partial/float only. sum_barG=.027110716433; RJ+sum=.006288146333; c=.000698682926<c0 (~2.90e−7 below); not certified.
- **w4 G4/G5:** numeric on rounded atom/prob inputs; sumG4=.027110549883; residual vs rounded actual gap2.778984e−6; RJ+G4=.006287979784; cG4=.00069866442<c0 by3.09e−7; G4 doesn't reach c0; G5 matches rounded actual; no rigorous certificate, 'certifies R2>0' overclaim.
- **POD_REPORT.json stale/inconsistent:** states no cert/w2 running no output, but w2 output exists; even final w2 flawed.
- Numeric margins G3 .00626248, barG .00628815, c3 .00069583, cbar .00069868, cG4 .000698664; none reaches c0 .000698973. Only finite n9 baseline conditional; no all-n claim; no finite-only Θ claim.
