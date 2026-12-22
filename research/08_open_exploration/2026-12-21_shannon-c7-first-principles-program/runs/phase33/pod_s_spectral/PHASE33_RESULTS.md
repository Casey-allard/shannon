# Pod S — PHASE 33 RESULTS (task-168, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase33/pod_s_spectral/`. **Status:** Phase-33 finalized at lead's
urgent request. **No corridor movement:** `3.2588407547461085 ≤ Θ(C7) ≤
3.3176672073940954`; no finite-only C7 claim.

**Task:** convert n9 barG or G3 certificate into rigorous rational/interval
enclosures (moments, logs, sums), or 4-moment envelope to reach c0; seek exact
certified bound.

**ANSWER TO LEAD: YES — a rigorous rational/interval G3 certificate WAS
completed by w2** (outputs saved after lead's first urgent query; see
`w2_g3_interval/outputs/01_interval_certificate.json`,
`02_certificate_summary.json`, updated README/submission). It certifies an
explicit rational lower bound

**R_J + ΣG3 ≥ r_lo = 391394914209101/62500000000000000 =
0.006262318627345616 > 0**.

Equivalently **R2 ≥ 0.006262318627345616 > 0** at the n9 baseline, with
certified c3 = r_lo/9 = **391394914209101/562500000000000000 =
0.0006958131808161795 > 0**. This is a rational-endpoint interval certificate,
not float-only. **barG interval certificate was NOT completed** (w3 only
float validation); **4-moment G4 is numeric only and does NOT reach c0**
(RJ+G4=.006287979783536301; c_G4≈.000698664420 < c0=.000698973196).
**w5 audit is early pass:false/audit_complete:false** (core_checks_pass:true;
it predates w2's completed outputs and did not audit the final interval
certificate). w1 now has outputs (`w1_exact_field/outputs/01_exact_moments.json`,
`summary.json`) for exact Q(u1) moments/interval tables. No all-n/uniform
proof; certificate is conditional on the finite baseline crystal exact-atom
computation; no exact rational enclosure yet for barG/G4/G5.

---

## 1. w2 rigorous G3 rational/interval certificate (COMPLETED)

File: `w2_g3_interval/outputs/01_interval_certificate.json` and
`02_certificate_summary.json`. Method (w2 README/closing): all endpoints
`fractions.Fraction`; outward-rounded to 1e−18 decimal grid; sqrt via integer
isqrt; exp degree-12 Taylor with explicit remainder; log atanh degree-8
(degree-14 for ln3) with explicit rational tail; u1 bracketed by exact sign
change/monotonicity of p(u)=u³−2u²−u+1 on
[554958132087/10¹²,554958132088/10¹²]; exact symbolic prefix polynomials from
baseline D9=39 give interval μ,var,κ3,EC. Branch checks p∈(0,1),
0<a<b<ln3 passed for levels1,2,3,5 (indices i1,i2,i3,i5); deterministic
levels0,4,6,7,8 G3=0. Sharpness from cubic Hermite
e^{−y}−q(y)=e^{−ξ}/24 (y−a)²(y−b)²≥0; two-point measure attains.
Certified enclosures (rational endpoints in outputs):
- R_J ∈ [−10411285105312423/500000000000000000,
  −650705299493459/31250000000000000] =
  [−.020822570210624846, −.02082256958379069].
- **ΣG3 ∈ [13542444418985231/500000000000000000,
  27085285701556239/1000000000000000000] =
  [.027084888837970462, .027085285701556237]** (contains numeric
  .027085087272).
- sum_actual_gaps ∈ [.027113328609244265, .02711332901311886].
- **ΣG3 − sumactual ∈ [−2.8440175e−5, −2.8030126e−5] < 0 rigorous** (G3
  strictly below actual gaps; loss~2.82e−5).
- **r = R_J+ΣG3 ∈ [r_lo, r_hi] with
  r_lo=391394914209101/62500000000000000=0.006262318627345616,
  r_hi=6262716117765551/1000000000000000000=0.006262716117765551.**
- **c3 = r/9 ∈ [c3_lo,c3_hi], c3_lo=391394914209101/562500000000000000=
  .0006958131808161795, c3_hi=6262716117765551/9000000000000000000=
  .0006958573464183945.**
- c0=.0006989731963447839; c3_lo<c0 shortfall3.1600155286043333e−6.
  So G3 rigorously proves R2≥.006262318627>0; does NOT certify full baseline
  R2/c0 (loss). Per-level G3 intervals: i1 [.002319417899,.002319455513];
  i2 [.017264675178,.017264849800]; i3 [.000726439925,.000726601771];
  i5 [.006774355835,.006774378618]; others0.
This completes the requested rational/interval conversion for G3.

## 2. w3 barG: float validation only, no interval certificate

w3 independently reproduced support-class/atom enumeration for baseline K9:
D39 weight counts {0:1,2:1,3:2,4:7,5:10,6:10,7:5,8:2,9:1}; **ΣbarG=
.027110716433222493; Σg=.027113328866835512; R_J+ΣbarG=
.006288146333490507>0; c_float=.000698682925943390.** Per-level barG
[~0,.002319436705825,.017281463891032,.000723915954922,~0,
.006785899881443,~0,~0,~0]; only level4 support-2 residual2.6124e−6
(mass .463994162,μ .241175972,v 8.5720219e−5,G 3.7072999e−5); other active
class variances0. Rational Fraction interval code was implemented/run but
**did not finish/emit output**; no r_bar/c_bar interval certificate; directory
has README/submission noting partial float only and `outputs/02_support_float.json`.
Numeric barG margin .006288146333 slightly above w2 G3 rigorous r_lo
.006262319 and w4 numeric G4 .006287980; but barG remains un-certified.

## 3. w1 exact field/interval moments (outputs present)

`w1_exact_field/outputs/01_exact_moments.json`, `summary.json` exist (w1
README updated). Exact Q(u1) field + rational intervals for baseline moments;
supports w2/w5; no final closing message received before Phase33 wrap. Exact
u1 bracket also independently verified by w5 (exact Fraction): P=x³−2x²−x+1,
unique root [554958132087/10^12,554958132088/10^12] width1e−12;
P(a)>0,P(b)<0,P′<0,P″<0 on bracket; ±1 not roots ⇒ irreducible.

## 4. w4 4-moment/5-moment envelopes (NUMERIC ONLY)

- **G4 numeric (rounded atom inputs):** ΣG4=.027110549883269303; w4 rounded
  gap .027113359526384 (known exact numeric gap .027113328866837; difference
  ~3.07e−8 from rounded probabilities/atoms); residual rounded g−G4=
  2.7789837e−6; **R_J+G4=.006287979783536301**; c_G4≈.000698664420;
  c0=.000698973196; **c_G4<c0 shortfall~3.09e−7; G4 does NOT reach c0** and
  is slightly below numeric barG .006288146333. Per-level G4 residuals:
  level1 0; level2 1.384e−6; level3 2.75e−10; level5 1.425e−6. Dual quartic
  coefficients numeric,dense violation ≤~6.6e−8; rounded inputs, no
  rational/interval certificate.
- **G5 numeric:** ΣG5=.027113359528806≈rounded atom gap (within2.4e−12
  rounded); R_J+G5=.006290789429 matches actual R2 .006290758767 to input
  rounding~3e−8; five moments numerically pin 3-atom laws; dual quintic
  numeric; not rigorous/distribution-free.
- w4 rounded inputs error~3.07e−8 is smaller than G4 residual2.78e−6, so G4
  shortfall is genuine; G5 closure is only numeric.

## 5. Audit/status

w5 early audit: pass:false,audit_complete:false,core_checks_pass:true; it
verified exact u1 isolation and baseline values but predates w2 completed
outputs/w1 outputs/w4 JSON; it did not audit final interval certificate. No
w5 final pass exists at Phase33 wrap. Lead/root should audit w2 rational
outputs separately if required. No completed barG interval certificate. No
all-n/uniform proof; barG/G3 crystal-specific; no R2≤0; no finite-only Θ
claim; corridor unchanged.

## 6. Files

`PHASE33_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`; `w1_exact_field/` (exact moments
outputs/README); `w2_g3_interval/` (**rigorous G3 interval certificate
completed**: outputs/01_interval_certificate.json, 02_certificate_summary.json);
`w3_barG_interval/` (float validation only, interval incomplete);
`w4_4moment_envelope/` (numeric G4/G5); `w5_phase33_audit/` (early audit
pass:false).


## w5 late audit objection — REFUTED by code inspection
w5 final audit returned pass:false claiming w2 line173 set L3 from math.log(3).as_integer_ratio() not outward-rounded. Inspection of w2 `scripts/01_interval_G3.py`: line173 dead assignment overridden at line175 `L3=Iv(ln_point_bounds(F(3),14)[0],ln_point_bounds(F(3),14)[1])` BEFORE any G3/branch evaluation (line175 precedes lines192-195). We computed that atanh enclosure at x=3,n=14 exactly in Fraction: ln3∈[1.0986122883290967,1.0986122886716523], width3.42555e−10, contains math.log(3); all b<.571≪L3.lo, branch checks valid. Thus w5's stated L3 flaw does not invalidate w2 certificate. w5's other observations stand: barG interval incomplete; G4 numeric/c0 not reached; w5 flag on w2 is mistaken. w2 rigorous G3 certificate is the completed artifact; lead/root may independently audit Fraction rounding helpers.
