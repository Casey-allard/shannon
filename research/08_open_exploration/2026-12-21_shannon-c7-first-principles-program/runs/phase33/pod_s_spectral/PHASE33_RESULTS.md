# Pod S — PHASE 33 RESULTS (task-168, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase33/pod_s_spectral/`. **Status:** Phase-33 finalized at lead's
urgent request. **No corridor movement:** `3.2588407547461085 ≤ Θ(C7) ≤
3.3176672073940954`; no finite-only C7 claim.

**Task:** convert n9 barG or G3 certificate into rigorous rational/interval
enclosures (moments, logs, sums), or 4-moment envelope to reach c0; seek exact
certified bound.

**HONEST ANSWER TO LEAD: NO RIGOROUS RATIONAL/INTERVAL CERTIFICATE FOR G3 OR
barG WAS COMPLETED BY FINALIZATION.** w2 (G3 interval), w3 (barG interval) and
w1 (exact field/interval infrastructure) wrote scripts and partial logs but
were still running / had produced no output JSON, no verified outward-rounded
endpoint chain, and no final certified rational lower bound r>0 when Phase33
was finalized. Therefore the Phase32 numerical certificates
(RJ+G3≈+.0062625, RJ+barG≈+.00628815) remain **numeric/conditional only**;
they are NOT yet rigorous interval/rational certificates. w5's audit is early:
pass:false, audit_complete:false (core_checks_pass:true; exact u1 isolation
verified; interval outputs absent).

## What IS completed / verified

1. **Certified exact u1 isolation (w5, exact Fraction arithmetic):** u1 is
   the unique root of P(x)=x^3−2x^2−x+1 in rational bracket
   **[554958132087/10^12, 554958132088/10^12]**, width1e−12,
   P(a)>0,P(b)<0; P′<0 and P″<0 on bracket ⇒ P strictly decreasing ⇒ unique
   root; rational root theorem ±1 not roots ⇒ irreducible over Q. This piece
   is rigorous.
2. **w2 partial exact-Fraction interval moment enclosures (run.log only; NOT
   a final certificate):** exact rational interval arithmetic with u bracket
   width1e−12 and certified sqrt/exp/ln series (90-bit grid, Taylor/atanh
   remainder bounds) computed per-level intervals for μ,var,κ3,EC. Partial
   log excerpts (decimal prints; exact rational endpoints not yet saved as a
   certificate): level1 μ∈[.20101580400465816,.20101580402602262],
   var∈[.004798711289450764,.004798711307691419],
   κ3∈[.00048069541680044285,.00048069543450458965],
   EC∈[.8197987732425004,.8197987732658023]; level0 μ∈[.43044940723631797,
   .4304494072595793],EC∈[.6502168168926659,.6502168169109657]; level2
   μ∈[.5101149406894425,.5101149408288543]; level3 μ∈[.20070692003454632,
   .2007069200558199]; level5 μ∈[.31355150166842366,.3135515016857906].
   These contain known values and intervals are narrow (~1e−11..1e−10), but
   G3/ΣG3/RJ+ΣG3 interval evaluation did not finish/save output (processes
   still running at finalization). run.log is partial evidence only; no
   certified r/c.
3. **w1/w3 incomplete:** w1 wrote `w1_exact_field/scripts/01_exact_moments.py`
   only (no outputs/README before finalization); w3 wrote
   `w3_barG_interval/scripts{interval_lib.py,01_barG_certificate.py}` only (no
   outputs/README before finalization). Processes were still running; no
   exact rational bound for G3/barG saved. Fallback docs in these dirs flag
   INCOMPLETE/UNVERIFIED.
4. **w4 4-moment/5-moment envelope (NUMERIC ONLY):**
   - G4 on Y∈[0,ln3] using rounded atom inputs: ΣG4=**.027110549883269303**;
     w4's rounded atom gap Σg_rounded=.027113359526384 (known exact numeric
     g=.027113328866837; difference ~3.07e−8 from rounded probabilities/atoms);
     w4 residual g_rounded−G4=2.7789837e−6.
     **RJ+G4=.006287979783536301**; c_G4≈.000698664420 (divide by9);
     c0=.000698973196; **G4 does NOT reach c0** (shortfall c0−c_G4≈3.09e−7)
     and is slightly below numeric barG (RJ+barG=.006288146333).
   - Per-level G4 residuals: level1 0; level2 1.384e−6; level3 2.75e−10;
     level5 1.425e−6.
   - G5 numeric ΣG5=.027113359528806 ≈rounded atom gap (within2.4e−12 of
     rounded inputs); pins the 3-atom laws numerically; RJ+G5=.006290789429
     matches actual R2 to input rounding. G5 is 5-moment/atomic closure, not
     an independently rigorous interval certificate; dual dense violations
     ≤~6.6e−8 (rounded inputs), not rational enclosures.
   - Quartic/quintic dual coefficients in w4 JSON; numeric only; rounded
     atom inputs are not the exact algebraic distribution.
5. **w5 early audit:** pass:false, audit_complete:false,
   core_checks_pass:true. Verified exact u1 isolation, baseline known values;
   no w1/w2/w3 interval certificates and no w4 output at audit time (w4 JSON
   exists now). w5 did not certify any rigorous G3/barG interval bound.
6. **Known numeric baselines carried from Phase32 (not rigorous intervals):**
   G3 Σ=.027085087272,RJ+G3=.006262517172,c3≈.000695835; barG
   Σ=.027110716433,RJ+barG=.006288146333,c_bar≈.000698683; actual gaps
   .027113328867,R2=.006290758767,c0=.000698973196; G2 L3 fails by
   .000944107. These remain float64/numeric and conditional; no exact
   rational/interval endpoint chain completed.

## Status / honest gaps

- **Rigorous rational/interval certificate for G3 or barG: NOT COMPLETED.**
  Only exact u1 isolation (w5) and partial exact-Fraction moment intervals
  (w2 run.log) exist; no completed outward-rounded moment/log/sum chain, no
  certified rational r>0, no certified c=r/9.
- **4-moment envelope:** numeric G4 does not reach c0 (shortfall ~3.09e−7 in c
  / 2.78e−6 in gap vs rounded inputs); 5 moments numerically pin the 3-atom
  laws and match actual R2 within input rounding (3.07e−8), but not rigorous
  and not a distribution-free envelope. barG numeric remains slightly stronger
  than G4 (.006288146 vs .006287980 margin).
- w1/w2/w3 processes/outputs unfinished at abrupt finalization; lead/root
  should not cite Phase33 as an interval certificate. Phase32 numeric
  conditional results stand as numbers only. No all-n proof; no R2≤0; no
  finite-only Θ claim; corridor unchanged.

## Files/status
`PHASE33_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`; `w1_exact_field/` (script only +
fallback INCOMPLETE docs), `w2_g3_interval/` (scripts + partial run.log;
fallback INCOMPLETE docs), `w3_barG_interval/` (scripts only + fallback
INCOMPLETE docs), `w4_4moment_envelope/` (complete numeric G4/G5),
`w5_phase33_audit/` (early audit pass:false).
