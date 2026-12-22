# w5_phase33_audit — Phase 33 rigorous interval audit (no fully rigorous certificate)

**Worker:** `c7-s-w5` · **task-168** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase33/pod_s_spectral/w5_phase33_audit/`.
**Status:** audit complete; **pass:false** (claimed rigorous certificates not valid); core numeric/exact u1 checks pass.

## Files
- `scripts/phase33_audit.py` — exact Fraction u1 isolation; `outputs/phase33_audit.json`.
- `outputs/phase33_audit.log`, `outputs/verify_phase33_audit.json`.

## u1 exact
Our exact check: x³−2x²−x+1, bracket [554958132087/10^12,554958132088/10^12], width1e−12; P(a)>0>P(b), P′<0 throughout; unique root; irreducible by rational-root theorem.
**w1 u1 interval independently checked exact:** endpoints Fraction, P(lo)>0, P(hi)<0, P′ negative both; width7.8886e−33; valid exact enclosure. w1 rational moment intervals widths ~1e−23–1e−28 match our independent moments; code has minor float-assisted rounding helpers, not fully audited all moment endpoints.

## Why no rigorous certificate accepted
- **w2 G3 interval invalid as rigorous:** `01_interval_G3.py` line173 builds `L3` from `math.log(3).as_integer_ratio()` — exact float ratio, **not an outward-rounded rational enclosure of ln3**. All downstream G3/RJ/r endpoints depend on it. Numeric consistency: r_lower=391394914209101/62500000000000000=.006262318627345616; r_upper=.006262716118; c3_lower=.0006958131808; c3_upper=.0006958573464; c0=.0006989731963; c3 below c0 by3.160e−6; sumG3 interval [.02708488884,.02708528570] contains our numeric G3. But without replacing L3 by rigorous interval and certified outward rounding, r>0/c are **not rigorous**.
- **w3 barG:** explicitly partial, no rational interval output; only float support/barG: sum_barG=.027110716433; RJ+sum=.006288146333; c=.000698682926<c0 (~2.90e−7 below). Not certified.
- **w4 G4/G5:** numeric LP on rounded atom/prob inputs; sumG4=.027110549883; residual vs rounded actual gap2.778984e−6; RJ+G4=.006287979784; cG4=.00069866442<c0 by3.09e−7; G4 does not reach c0; G5 matches rounded actual. No rational/interval certificate; README "certifies R2>0" is numerical only.
- **POD_REPORT stale/inconsistent:** says no cert and w2 running/no output, but w2 files now exist; even final w2 invalid as rigorous due L3 flaw.
- Numeric margins: G3 ~.00626248, barG~.00628815, c3~.00069583, cbar~.00069868; none reaches c0=.000698973 (barG/G4 close but below). No exact/rational certificate; no all-n claim; only conditional finite n9 baseline; no finite-only Θ claim.
