# p99-w2 submission — n63 structured min/rate + p* map search

**Verdict:** baseline n63 structured coset min/rate reproduced exactly; optimizing all single-column n42/n63 constructions finds **no strict effective-rate beat of γ21** (best effective is exact tie γ21, with smaller ideal rates but `p*=p*21` fixed). Multi-column/rank-1 search found **no map raising effective p>p***; rigorous coordinate-gain threshold `Pout≥0.00530336` cannot beat coordinate.

**Baseline (correct U column j=34, not preliminary j=13):**
- `R63(0)=2.840086430179001913...` matches Phase97 exact record to `3.76e-157`;
- `R63_min=2.839491093919098074...` at `t=±t*,s=u=0`; `δ63=δ21=0.000595336259903839...`;
- `p*_63=p*21=0.526047541800843515...`, `H(p*21)=p*21`, max q0 `=.5256725652747726`;
- ideal rate `0.0450712872050650<γ21` (gap `-4.1716e-6`), **effective at p*** `0.0450757659524275>γ21` (gap `+3.0714e-7`); required p `0.558550226556>p*`.

**Ties (ideal below γ21, effective exactly γ21 to 200 digits):**
- n42 j42=13: ideal `0.0450679793059144`, effective-γ21 `0E-199`, required p=p*;
- n63 z j42=j63=13: ideal `0.0450699648855333`, effective-γ21 `0E-199`;
- n63 x j42=13,j63=34: ideal gap -5.04386e-6, effective-γ21 `0E-199`.

**Scans:** all 21 n42 j, all 231 n63 z-pairs, x-block full minima for top j42 set; all q-vectors give `p*_A=p*21`, `H(p*21)=p*21`; no `p>p*`. n21 zero-coset coordinate gain best `0.000295794901190844`; rank1 ILS and sparse multi-column ILS tie it; best pmax13 `0.5254690016112022<p*`.

**Exact validation:** ranks n42=14, n63=21; D sizes match Phase97 (`58,460,833`; `443,581,757,513`); hit/Z constant (rel ≤4.54e-16; Decimal Z R0/Rt rel 8.2e-160). Scripts/outputs/README in member directory. Recurrence-only; no Θ(C7) claim.
