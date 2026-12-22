# Pod S — Phase 33 LEDGER (task-168, tree-6be26c8968d658d3)

Statuses: VERIFIED, PARTIAL, NUMERIC, NOT COMPLETED, OPEN, EARLY-AUDIT. All
writes under `runs/phase33/pod_s_spectral/`.

| # | Item | Status | Evidence / reason |
| --- | --- | --- | --- |
| AR1 | Exact u1 rational isolation | VERIFIED (w5) | P(x)=x^3−2x^2−x+1; unique root bracket [554958132087/10^12,554958132088/10^12] width1e−12; P(a)>0,P(b)<0; P′<0,P″<0 on bracket⇒decreasing unique root; rational root theorem ±1 not roots⇒irreducible. Exact Fraction checks. Encloses u1 only, not R2 certificate. |
| AR2 | w1 exact field/interval infrastructure | NOT COMPLETED | Only scripts/01_exact_moments.py; no outputs/README at finalization; process running. Fallback INCOMPLETE docs. |
| AR3 | w2 G3 interval certificate | PARTIAL/NO CERT | scripts/01_interval_G3.py; outputs/run.log partial exact-Fraction moment intervals: level1 μ[.20101580400465816,.20101580402602262],var[.004798711289450764,.004798711307691419],κ3[.00048069541680044285,.00048069543450458965],EC[.8197987732425004,.8197987732658023]; level0 μ[.43044940723631797,.4304494072595793]; level2 μ[.5101149406894425,.5101149408288543]; level3 μ[.20070692003454632,.2007069200558199]; level5 μ[.31355150166842366,.3135515016857906]. Narrow intervals contain known values; no final output JSON/rational endpoints/G3 sum/r>0; process running at finalization. |
| AR4 | w3 barG interval certificate | NOT COMPLETED | Only interval_lib.py +01_barG_certificate.py; no outputs/README; process running. No certified barG rational bound. |
| AR5 | w4 numeric 4-moment G4 | NUMERIC only, does not reach c0 | SumG4 .027110549883269303; w4 rounded gap .027113359526384 (rounded atom/prob inputs; known numeric gap .027113328866837, diff~3.07e−8); residual g−G4 2.7789837e−6; RJ+G4=.006287979783536301; c_G4≈.000698664420<c0=.000698973196 shortfall~3.09e−7; slightly below numeric barG .006288146333. Per-level residuals level1 0,level2 1.384e−6,level3 2.75e−10,level5 1.425e−6. Dual quartic numeric/dense violation≤~6.6e−8; rounded inputs; no rational/interval cert. |
| AR6 | w4 numeric 5-moment G5 | NUMERIC/atomic closure | SumG5 .027113359528806≈rounded atom gap (within2.4e−12 rounded); RJ+G5=.006290789429 matches actual R2 .006290758767 to input rounding ~3e−8; five moments numerically pin 3-atom laws; dual quintic numeric; rounded inputs/no rigorous cert. |
| AR7 | w5 early audit | EARLY, pass:false | pass:false,audit_complete:false,core_checks_pass:true; verified exact u1 isolation, baseline known values; at audit time no w1/w2/w3 interval certs and no w4 JSON; no rigorous r>0 certified. |
| AR8 | Phase32 numeric G3/barG | NOT RIGOROUSLY CERTIFIED | Numeric G3 Σ .027085087272,RJ+G3 .006262517172,c3 .000695835; barG Σ .027110716433,RJ+barG .006288146333,c_bar .000698683; actual g .027113328867,R2 .006290758767,c0 .000698973196; G2 L3 fails .000944107. Float/conditional only; Phase33 did not complete rational/interval enclosure. |
| AR9 | All-n/uniform proof/corridor | OPEN | No uniform all-crystal/all-n proof; barG/G3 crystal-specific; no R2≤0; no finite-only Θ claim; corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954. |

## One-line Phase-33 outcome
NO completed rigorous rational/interval certificate for G3/barG at finalization: only w5 exact u1 bracket + w2 partial exact-Fraction moment intervals (run.log), w1/w2/w3 unfinished/no outputs. w4 numeric G4 RJ+G4=.006287979784<c0*9=.006290758767 (c_G4≈.000698664<c0 by3.09e−7; rounded inputs; residual2.78e−6); G5 numerically matches actual but not rigorous. Phase32 numeric certificates remain un-certified; w5 early pass:false. No finite-only Θ.
