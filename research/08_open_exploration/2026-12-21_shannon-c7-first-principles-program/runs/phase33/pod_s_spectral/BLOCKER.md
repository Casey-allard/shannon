# Pod S — Phase 33 BLOCKER (task-168, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: convert n9 barG or G3 into rigorous rational/interval
enclosures (moments/logs/sums), or 4-moment envelope to reach c0. No
finite-only Θ claim.

## ANSWER TO LEAD (honest, urgent finalization)
**NO completed rigorous rational/interval certificate for G3 or barG exists
at finalization.** w1/w2/w3 did not finish/save outputs:
- w1 wrote only `scripts/01_exact_moments.py`; no outputs/README.
- w2 wrote scripts and partial `outputs/run.log` with exact-Fraction interval
  moment enclosures for levels0–8, but G3/ΣG3/RJ+ΣG3 interval evaluation did
  not finish/save output; no certified rational r/c.
- w3 wrote `scripts/interval_lib.py` + `01_barG_certificate.py` only; no
  outputs/README.
Processes were still running when lead ordered finalization. w5 audit is
early: pass:false,audit_complete:false,core_checks_pass:true.

## WHAT IS VERIFIED / NUMERIC

1. **Exact u1 isolation (w5, rigorous exact Fraction):** minpoly
   P(x)=x^3−2x^2−x+1; unique root in [554958132087/10^12,554958132088/10^12]
   (width1e−12); P(a)>0,P(b)<0; P′<0,P″<0 on bracket ⇒ decreasing unique root;
   rational root theorem ±1 not roots ⇒ irreducible. This piece only is a
   rigorous rational enclosure (of u1, not of R2/G3/barG).
2. **w2 partial exact-Fraction moment intervals (run.log; not final
   certificate):** e.g. level1 μ∈[.20101580400465816,.20101580402602262],
   var∈[.004798711289450764,.004798711307691419],
   κ3∈[.00048069541680044285,.00048069543450458965],
   EC∈[.8197987732425004,.8197987732658023]; level0 μ∈[.43044940723631797,
   .4304494072595793]; level2 μ∈[.5101149406894425,.5101149408288543];
   level3 μ∈[.20070692003454632,.2007069200558199]; level5
   μ∈[.31355150166842366,.3135515016857906]. Contain known values; widths
   ~1e−11..1e−10. Only floats printed in run.log; exact rational endpoints
   not saved as certificate; G3 certification incomplete.
3. **w4 numeric G4/G5 (not rigorous, rounded atom inputs):** G4
   Σ=.027110549883269303; w4 rounded gap .027113359526384 (known g
   .027113328866837; ~3.07e−8 input-rounding error); residual2.7789837e−6;
   RJ+G4=.006287979783536301; c_G4≈.000698664420 < c0=.000698973196
   (shortfall ~3.09e−7); slightly below numeric barG .006288146333. G4
   per-level residuals level1 0,level2 1.384e−6,level3 2.75e−10,level5
   1.425e−6. G5 Σ=.027113359528806≈rounded atom gap; RJ+G5=.006290789429
   matches actual R2 to input rounding; five moments numerically pin 3-atom
   laws. Dual quartic/quintic coefficients in JSON; dense violations
   ≤~6.6e−8; no rational/interval certificate; inputs rounded.
4. **w5 early audit:** core_checks_pass true; exact u1 bracket verified;
   baseline known values verified; no w1/w2/w3 interval certificates; w4
   outputs absent at audit time (now present numeric); cannot certify r>0.
5. **Phase32 numeric baselines (float only; not rigorous intervals):**
   G3 Σ=.027085087272,RJ+G3=.006262517172,c3≈.000695835; barG
   Σ=.027110716433,RJ+barG=.006288146333,c_bar≈.000698683; actual g
   .027113328867,R2=.006290758767,c0=.000698973196; G2 L3 fails by
   .000944107. These are numeric/conditional only; Phase33 did NOT convert
   them into certified rational endpoints.

## REMAINING BLOCKERS

### B1. No completed rigorous interval/rational certificate
No verified outward-rounded moment→log/exp→sum chain; no certified rational
r>0 for RJ+G3 or RJ+barG; no certified c=r/9. w2 moment intervals partial
only; w1 exact field/w3 barG interval unfinished. Need finish with moderate
precision and exact rational endpoint outputs, verify outward rounding.

### B2. 4-moment envelope does not reach c0 numerically
G4 RJ+Σ=.006287979784 < numeric barG .006288146333 < actual RJ+Σg=
.006290758767=c0*9; c_G4≈.000698664<c0 by3.09e−7 (rounded inputs error
3.07e−8 smaller than G4 slack2.78e−6). 5 moments numerically close to actual
(rounded); not distribution-free, not rigorous, and not needed for positivity
barG gives better margin. 4-moment numeric G4 cannot certify c0.

### B3. Rounded inputs/numeric only; no all-n proof
w4 uses rounded probabilities/atoms (error~3e−8) and float dual fits; no
rational/interval certificate. Phase32 G3/barG conditional per-level
arguments numerical only. No uniform all-crystal/all-n proof; barG/G3 depend
on crystal-specific support-conditioned moments. No R2≤0. No finite-only Θ
claim; corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954.

## Single most important blocker to carry forward
> **No rigorous interval/rational certificate completed at finalization.**
> Only exact u1 bracket [554958132087/1e12,554958132088/1e12] (w5) and w2
> partial exact-Fraction moment intervals in run.log exist; G3/barG interval
> sums unfinished (w1/w2/w3 processes running/no outputs). w4 numeric G4
> RJ+G4=.006287979784<c0*9=.006290758767 (c_G4≈.000698664<c0 by3.09e−7;
> rounded inputs); G5 numerically matches actual but not rigorous. Phase32
> numeric G3/barG remain un-certified by interval arithmetic. Need finish
> outward-rounded certificate with moderate precision; no finite-only Θ.
