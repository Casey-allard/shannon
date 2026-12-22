# Phase 33 / Pod S / c7-s-w2 — rational interval certificate for 3-moment G3 at n9 baseline

**Write scope:** this directory only (`runs/phase33/pod_s_spectral/w2_g3_interval/`).
No git/installs/pycache/other-pod writes.

## Certificate (rigorous rational interval arithmetic)

`scripts/01_interval_G3.py` uses **Fraction endpoints everywhere**; every interval
endpoint is outward-rounded to a 1e-18 decimal grid after each operation (keeps
rationals small; total widths ~1e-6 in final sums, far below the .00626 margin).
- `u1` isolated in `[554958132087/10^12, 554958132088/10^12]`: exact
  `p(u)=u^3-2u^2-u+1` has p(L)>0>p(U) and p'=3u^2-4u-1<0 on the bracket, so unique
  root.  No reliance on float u1.
- sqrt via integer `isqrt` with exact squaring certification; exp via Taylor degree12
  with explicit Lagrange remainder bound `|z|^13 * 8/13!` for |z|<=2; log via
  `2 atanh` series degree8 (`ln3` degree14) with explicit tail
  `2|z|^{2n+1}/((2n+1)(1-z^2))`; all bounds rational and outward-rounded.
- Baseline K9 rows `[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]`;
  exact D9=K9⊥∩{0,±1}^9 has39 vectors.  Prefix weights are integer polynomials in u1
  (weight u1^a per d); C_pref=sum_g(P_g/P_pref)^2 and prefix probabilities P_pref/Z
  are evaluated as rational-function intervals.  mu,var,kappa3,EC intervals for every
  level come from these exact polynomials; single-prefix (deterministic) levels have
  var=kappa3=0 enforced exactly.
- Branch checks for every nondegenerate level: p in (0,1), 0<a<b<ln3 strictly
  (interval comparisons); passed for levels1,2,3,5; levels0,4,6,7,8 deterministic
  G3=0.  Hermite two-point sharpness: the cubic Hermite interpolant q through
  (a,e^-a),(b,e^-b) with double contacts satisfies
  `e^-y - q(y) = e^{-xi}/24 (y-a)^2(y-b)^2 >=0` (fourth derivative positive), so
  q<=e^-y globally; the two-point measure attains equality.  Known exact w3 value
  .027085087271928432 lies inside our interval.

## Certified enclosures (Fractions in outputs)

- `R_J` interval **[-10411285105312423/500000000000000000,
  -650705299493459/31250000000000000]** = [-0.020822570210624846,
  -0.02082256958379069].
- `sumG3` interval **[
  13542444418985231/500000000000000000,
  27085285701556239/1000000000000000000]** =
  [0.027084888837970462, 0.027085285701556237].
- `sum_actual_gaps` interval [0.027113328609244265,0.02711332901311886];
  `sumG3 - sum_actual_gaps` interval [-2.8440175e-5, -2.8030126e-5] <0:
  **G3 strictly below actual gaps**, loss ~2.82e-5 (rigorous).
- Per-level G3 intervals:
  i1 [.002319417899,.002319455513]; i2 [.017264675178,.017264849800];
  i3 [.000726439925,.000726601771]; i5 [.006774355835,.006774378618]; others0.
  (Actual EC-level gaps all lie inside/above intervals as expected.)

## Certified positive lower bound / comparison c0

**`R_J + sumG3 ∈ [r_lo, r_hi]` with**
- **r_lo = 391394914209101/62500000000000000 = 0.006262318627345616 >0**
  (explicit rational lower bound; certificate PASS).
- r_hi = 6262716117765551/1000000000000000000 = 0.006262716117765551.
- Certified constant `c3_lo = r_lo/9 = 391394914209101/562500000000000000
  = 0.0006958131808161795`, `c3_hi=0.0006958573464183945`.
- `c0 = R2_baseline/9 = 0.0006989731963447839`; **c3_lo < c0** (shortfall
  3.160e-6), so full baseline R2 is NOT certified; certificate proves
  `R_J+sumG3 >= r_lo >0`, i.e. R2 >= r_lo ~ .0062623 (rigorous).
- `sumG3 >= -R_J` margin lower = r_lo = .006262318627; actual w3 margin .006262517.
  The raw unadjusted LP from Phase32 (.027085378887) is not used; this certificate
  is independent rational interval arithmetic.

## Files
- `scripts/01_interval_G3.py`
- `outputs/01_interval_certificate.json` (full rational endpoints), `run.log`,
  `02_certificate_summary.json` (r_lo,c3_lo,tests,level branches)
